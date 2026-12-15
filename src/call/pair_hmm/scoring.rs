//! The compair side: haplotypes built from a cluster's events, reads with their
//! gap model, and one batched alignment per cluster.
//!
//! Gaps open at a quality that falls with the repetitions of the tandem run
//! a read base sits in ([`gap_open_qual`]), the shape of compair's
//! `PcrIndelModel` but with homopolymers on their own curve, fitted with
//! `rastair stutter`. A gap's further bases extend at GATK's Q10, except in
//! dinucleotide runs, where a further whole unit costs the two-unit over
//! one-unit slip ratio `rastair stutter` measures (`dinucleotide_extension`).
//! In homopolymers the measured ratio falls from Q10 at 11 repetitions to Q5
//! at 16, but compair has one extension track for insertions and deletions,
//! and pricing it there won deletions and lost insertion hets of 10 to 12
//! repetitions; separate tracks would be the way to try it again.
//! [`prepare`] builds the cluster,
//! haplotypes, reads and bands; [`Prepared::align`] runs the CPU kernel and
//! [`Prepared::push`] / [`Prepared::finish_gpu`] the GPU one, both through
//! `rows`. In an all-substitution cluster a haplotype carrying a divergent CpG
//! goes to the kernel twice, once per level (`Levels`), and `rows` writes each
//! score into its array.
//!
//! The kernel aligns reads; what is scored is a [`HaplotypeFragment`], the
//! mates one molecule produced (mates that register arrive joined into one
//! read, [`Mates::Joined`], cut into two rows where it is longer than either
//! mate, see `from_seqair::cluster`). Each mate is its own
//! kernel row with its own band, and `rows` sums the mates' log likelihoods
//! per haplotype, which is the fragment's likelihood under that haplotype:
//! both mates came from the same one. A pair's likelihood then draws the
//! whole fragment from one of its haplotypes, so a fragment whose mates each
//! cover one event links them. A row outside the band on every haplotype is
//! left out of its fragment, which a fragment of one joined read loses
//! whole; joined rows left out are counted on the thread that scores them
//! ([`take_unexplained_joined_rows`]).
//!
//! The CpG profile (`Conversions::at`) reads a row's base at a window index
//! from the row's offset, its own indels ignored; a joined read's bases are
//! read where their mates' alignments place them ([`Placement`]).

use super::{
    Allele, Cluster, Event, EventIdx, HapIdx, HaplotypeScores, MAX_EVENTS, MAX_HAPLOTYPES,
    ReadScores,
};
use crate::{
    call::{phasing::FragmentId, pileup::indels::IndelAllele},
    utils::ByStrand,
    vcf::CpgSide,
};
use compair::{
    Band, Betas, ConversionModel, CpgRole, Haplotype, Log10Likelihood, Probability, Read,
    TapsEmission, Workspace,
};
use seqair_types::{Base, BaseQuality, MappingQuality, Pos0, SmallVec, Strand};
use std::{borrow::Cow, cell::Cell, sync::Arc};

/// Gap-open quality outside any tandem run.
const GAP_OPEN: u8 = 45;
/// Longest tandem unit looked for.
const MAX_UNIT: usize = 8;
/// Repetitions beyond this count as this many.
const MAX_REPEATS: usize = 20;

/// How the gap-open quality falls with a tandem run's repetitions `r`:
/// `GAP_OPEN - exp(r / (rate · ln 2)) + 1`, rounded, at least `floor`.
#[derive(Debug, Clone, Copy, PartialEq)]
struct RepeatCurve {
    floor: u8,
    rate: f64,
}

/// One-unit stutter in homopolymers as `rastair stutter` measures it, the
/// same within 1–2 Phred on five TAPS and 5base libraries (10x to 73x, 1 ng
/// to 100 ng): about Q36 per base at 7 repetitions, Q27 at 9. The curve
/// reaches the floor at 10, where the measured rate is still Q24.5 (Q22.6 at
/// 11), and the floor is below the measured Q21–22 from 12 on: a floor of 22
/// cost 0.01 deletion F1 at 26x, for a reason not yet known; pricing two-unit
/// slips as measured did not stop the loss.
const HOMOPOLYMER: RepeatCurve = RepeatCurve { floor: 20, rate: 4.4 };

/// Deletions of units of two to [`MAX_UNIT`] bases, fitted to dinucleotides:
/// one-unit slips as `rastair stutter` measures them, as the per-base open
/// that the gap's further bases at [`GAP_EXTEND_QUAL`] bring to that rate
/// (Q32.5 at 4 repetitions, Q20 at 6, Q16 from 7). Insertions slip 3–5 Phred
/// less often ([`LONGER_UNIT_INSERTIONS`]). Below the old Q20 floor, these
/// curves removed false whole-unit deletions on seven datasets and made few
/// indels that are not whole units cheaper.
const LONGER_UNIT_DELETIONS: RepeatCurve = RepeatCurve { floor: 17, rate: 2.3 };
const LONGER_UNIT_INSERTIONS: RepeatCurve = RepeatCurve { floor: 21, rate: 2.5 };

/// Which way a read's gap goes against a haplotype.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Gap {
    Insertion,
    Deletion,
}

impl RepeatCurve {
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "rounded and clamped into floor..=GAP_OPEN first"
    )]
    fn at(self, repeats: usize) -> BaseQuality {
        let open = f64::from(GAP_OPEN);
        let repeats = f64::from(u32::try_from(repeats.min(MAX_REPEATS)).unwrap_or(u32::MAX));
        let quality = open - (repeats / (self.rate * std::f64::consts::LN_2)).exp() + 1.0;
        BaseQuality::from_byte(quality.round().max(f64::from(self.floor)).min(open) as u8)
    }
}

/// The gap-open quality at a template base inside `repeats` repetitions of a
/// `unit`-base unit; one repetition is no run.
pub(crate) fn gap_open_qual(gap: Gap, unit: usize, repeats: usize) -> BaseQuality {
    match (unit, gap) {
        (1, _) => HOMOPOLYMER,
        (_, Gap::Insertion) => LONGER_UNIT_INSERTIONS,
        (_, Gap::Deletion) => LONGER_UNIT_DELETIONS,
    }
    .at(repeats)
}

/// Each read base's insertion and deletion gap-open quality and the gap
/// extension of each: the lowest any tandem run through it gives, each run
/// counted at its primitive unit only (twelve `A`s are a homopolymer, not
/// also six `AA`s). A read that needs a deletion against a haplotype is one
/// unit shorter than the template there, and one that needs an insertion one
/// longer, so the deletion track takes the run's repetitions plus one and the
/// insertion track minus one: each slip at the template's length, as
/// `rastair stutter` measures it. A run's extensions
/// ([`two_unit_extension`]) move its opens by [`open_compensation`], each
/// direction by its own.
fn fill_gap_qualities(bases: &[Base], tracks: GapTracks<'_>) {
    let GapTracks { insertion, deletion, insertion_extension, deletion_extension } = tracks;
    insertion.fill(gap_open_qual(Gap::Insertion, MAX_UNIT, 1));
    deletion.fill(gap_open_qual(Gap::Deletion, MAX_UNIT, 1));
    insertion_extension.fill(GAP_EXTEND_QUAL);
    deletion_extension.fill(GAP_EXTEND_QUAL);
    let lower = |track: &mut [BaseQuality], run: &std::ops::Range<usize>, quality: BaseQuality| {
        for slot in track.iter_mut().take(run.end).skip(run.start) {
            if quality.as_byte() < slot.as_byte() {
                *slot = quality;
            }
        }
    };
    for unit in 1..=MAX_UNIT {
        let mut i = unit;
        while i < bases.len() {
            let same = |k: usize| k.checked_sub(unit).and_then(|j| bases.get(j)) == bases.get(k);
            if !same(i) {
                i += 1;
                continue;
            }
            let mut end = i;
            while end + 1 < bases.len() && same(end + 1) {
                end += 1;
            }
            let run = i - unit..end + 1;
            let repeats = run.len() / unit;
            let motif = bases.get(run.start..run.start + unit).unwrap_or_default();
            let primitive = (1..unit)
                .filter(|d| unit % d == 0)
                .all(|d| motif.iter().zip(motif.iter().skip(d)).any(|(a, b)| a != b));
            if repeats > 1 && primitive {
                for (open, extension, gap, template) in [
                    (&mut *insertion, &mut *insertion_extension, Gap::Insertion, repeats - 1),
                    (&mut *deletion, &mut *deletion_extension, Gap::Deletion, repeats + 1),
                ] {
                    let further = two_unit_extension(gap, unit, repeats);
                    let compensation = open_compensation(unit, further);
                    lower(
                        open,
                        &run,
                        compensated(gap_open_qual(gap, unit, template), compensation),
                    );
                    lower(extension, &run, further);
                }
            }
            i = end + 1;
        }
    }
}

/// The tracks [`fill_gap_qualities`] writes, each as long as the read.
struct GapTracks<'a> {
    insertion: &'a mut [BaseQuality],
    deletion: &'a mut [BaseQuality],
    insertion_extension: &'a mut [BaseQuality],
    deletion_extension: &'a mut [BaseQuality],
}

/// The gap extension at a base of a read's run of `repeats` units of `unit`
/// bases, for a gap that goes `gap`. A further whole unit of a slip costs
/// `unit` extensions, and `rastair stutter` measures how much rarer a
/// two-unit slip is than a one-unit one by the template's repetitions. The
/// run is looked up as the template of a read two units off it, shorter for a
/// deletion and longer for an insertion, which is the template exactly where
/// a further unit is priced, in a two-unit slip. Runs of three or more bases
/// a unit keep [`GAP_EXTEND_QUAL`].
fn two_unit_extension(gap: Gap, unit: usize, repeats: usize) -> BaseQuality {
    let template = match gap {
        Gap::Deletion => repeats + 2,
        Gap::Insertion => repeats.saturating_sub(2),
    };
    match unit {
        1 => homopolymer_extension(gap, template),
        2 => dinucleotide_extension(template),
        _ => GAP_EXTEND_QUAL,
    }
}

/// Two-unit over one-unit slips in homopolymers of `template` repetitions,
/// per base: `rastair stutter` measures deletions at Q9.7 of one-unit ones
/// at 11 repetitions, Q8.4 at 12, Q7.2 at 13, Q6.1 at 14 and Q5.5 at 15, and
/// insertions about a Phred rarer (Q10.3, Q9.1, Q8.1, Q6.8, Q6.3; aaf and
/// cc6, 26x; a 1 ng library slips 1–2 Phred more, a 73x 100 ng one 1–3
/// less). The curves fall a Phred a repetition from Q10, deletions from 11
/// repetitions and insertions from 12, to Q5, half a Phred above the
/// measurement.
fn homopolymer_extension(gap: Gap, template: usize) -> BaseQuality {
    let past = match gap {
        Gap::Deletion => 21_usize,
        Gap::Insertion => 22,
    };
    let quality = past.saturating_sub(template).clamp(5, GAP_EXTEND_QUAL.as_byte().into());
    BaseQuality::from_byte(u8::try_from(quality).unwrap_or(GAP_EXTEND_QUAL.as_byte()))
}

/// Two-unit over one-unit slips in dinucleotide runs of `template`
/// repetitions, per base: a further whole unit costs two extensions, and
/// `rastair stutter` measures a two-unit slip at Q10 of a one-unit one at 6
/// and 7 template repetitions, Q8.7 at 8, Q7.4 at 9 and Q5 from 11 (aaf, cc6
/// and a 1 ng library; a 100 ng and a 5base library slip 2–3 Phred less),
/// insertions as deletions within the floor. Shorter runs keep
/// [`GAP_EXTEND_QUAL`].
fn dinucleotide_extension(template: usize) -> BaseQuality {
    BaseQuality::from_byte(match template {
        ..6 => GAP_EXTEND_QUAL.as_byte(),
        6..=7 => 5,
        8..=9 => 4,
        _ => 3,
    })
}

/// Phred added to a run's gap opens so that a one-unit slip (the open, the
/// unit's further bases at `extension` and the exit at `1 - extension`, as
/// compair charges them) keeps the chance the open curves were fitted to with
/// [`GAP_EXTEND_QUAL`].
#[expect(clippy::cast_precision_loss, reason = "a unit is at most MAX_UNIT")]
fn open_compensation(unit: usize, extension: BaseQuality) -> f64 {
    let fitted = f64::from(GAP_EXTEND_QUAL.as_byte());
    let quality = f64::from(extension.as_byte());
    let error = |q: f64| 10_f64.powf(-q / 10.0);
    (unit - 1) as f64 * (fitted - quality)
        - 10.0 * ((1.0 - error(fitted)) / (1.0 - error(quality))).log10()
}

#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "rounded and clamped into 0..=93 first"
)]
fn compensated(open: BaseQuality, compensation: f64) -> BaseQuality {
    BaseQuality::from_byte((f64::from(open.as_byte()) + compensation).round().clamp(0.0, 93.0) as u8)
}

/// Gap extension outside homopolymer and dinucleotide runs (GATK's).
const GAP_EXTEND_QUAL: BaseQuality = BaseQuality::from_byte(10);

/// What a base without a quality (`0xff` in BAM) is scored at.
pub const MISSING_QUAL: BaseQuality = BaseQuality::from_byte(20);

/// The methylation level every CpG is scored at: one half makes a converted
/// and an unconverted read of a CpG cost the same, so the level cancels out
/// of the genotype wherever the haplotypes share the CpG. Where they do not
/// (an indel that creates or destroys one, or a deletion spelled across a
/// methylated CpG) the column's own level would be the right one, and compair
/// can carry it on the haplotype, but on chr12 at 26x and 73x the column
/// estimate, raw or shrunk towards one half with up to sixteen reads of
/// prior, measured below the uniform level on every row. A substitution's
/// `CpG`s are the exception, profiled per pair ([`with_profiled_cpgs`]).
const UNKNOWN_BETA: Probability = Probability::new_panicky(0.5);

/// `haplotype` with `allele` at `anchor`: a base in place of the anchor's,
/// or an indel after it. `None` when it runs past the window.
fn apply(allele: &Allele, haplotype: &Haplotype, anchor: usize) -> Option<Haplotype> {
    match allele {
        Allele::Base(base) => with_substitution(haplotype, anchor, *base),
        Allele::Indel(IndelAllele::Insertion(inserted)) => {
            haplotype.with_insertion(anchor, inserted)
        }
        Allele::Indel(IndelAllele::Deletion(deleted)) => {
            haplotype.with_deletion(anchor, deleted.len())
        }
    }
}

/// `haplotype` with `base` at `at`. compair recomputes the `CpG` roles, so a
/// substitution creates or destroys a `CpG` on this haplotype alone. Built
/// here rather than in compair: levels go on a haplotype only once all its
/// events are applied, so there are none an edit would have to carry over.
fn with_substitution(haplotype: &Haplotype, at: usize, base: Base) -> Option<Haplotype> {
    let mut bases = haplotype.bases().to_vec();
    *bases.get_mut(at)? = base;
    Some(Haplotype::new(bases))
}

/// One read as the pair-HMM sees it, placed on the window.
#[derive(Debug, Clone, PartialEq)]
pub struct HaplotypeRead {
    /// Shared by the clusters of one `ClusterContext` that the read spans.
    read: Arc<Read>,
    /// Window index the read's first base is expected at.
    offset: i32,
    mates: Mates,
}

/// Which reads of a pair one kernel row reads.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Mates {
    /// One read, placed from its first base.
    One,
    /// Two overlapping mates joined into one read, placed from its first base
    /// as the forward mate is, and its bases where the mates' alignments put
    /// them, sorted by window index.
    Joined { placements: Vec<Placement>, indels: MateIndels },
}

/// Whether either mate of a pair has an insertion or deletion in its CIGAR.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MateIndels {
    Gapless,
    Indel,
}

impl MateIndels {
    fn slot(self) -> usize {
        match self {
            Self::Gapless => 0,
            Self::Indel => 1,
        }
    }
}

/// A joined read's base at a window index, as the alignment of a mate that
/// reads it puts it there. Bases a mate aligns as inserted or clipped have
/// none from that mate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Placement {
    pub window: i32,
    pub index: usize,
}

impl HaplotypeRead {
    /// An error for a read whose bases and qualities disagree in length.
    #[cfg(test)]
    pub fn new(
        bases: &[Base],
        quals: &[BaseQuality],
        offset: i32,
        strand: Strand,
    ) -> Result<Self, compair::Error> {
        Ok(Self::placed(Arc::new(Self::build(bases, quals, strand)?), offset))
    }

    /// The row with its gap model, which depends on its bases, qualities and
    /// strand alone. An error for a read whose bases and qualities disagree
    /// in length.
    pub fn build(
        bases: &[Base],
        quals: &[BaseQuality],
        strand: Strand,
    ) -> Result<Read, compair::Error> {
        let quals: Cow<'_, [BaseQuality]> = if quals.contains(&BaseQuality::UNAVAILABLE) {
            quals
                .iter()
                .map(|&q| if q == BaseQuality::UNAVAILABLE { MISSING_QUAL } else { q })
                .collect()
        } else {
            Cow::Borrowed(quals)
        };
        let (mut insertion, mut deletion) = (
            vec![BaseQuality::UNAVAILABLE; bases.len()],
            vec![BaseQuality::UNAVAILABLE; bases.len()],
        );
        let (mut insertion_extension, mut deletion_extension) = (
            vec![BaseQuality::UNAVAILABLE; bases.len()],
            vec![BaseQuality::UNAVAILABLE; bases.len()],
        );
        fill_gap_qualities(
            bases,
            GapTracks {
                insertion: &mut insertion,
                deletion: &mut deletion,
                insertion_extension: &mut insertion_extension,
                deletion_extension: &mut deletion_extension,
            },
        );
        Read::with_split_gaps(
            bases,
            &quals,
            &insertion,
            &deletion,
            &insertion_extension,
            &deletion_extension,
            strand,
        )
    }

    /// `read` ([`Self::build`]) expected at window index `offset`.
    #[must_use]
    pub fn placed(read: Arc<Read>, offset: i32) -> Self {
        Self { read, offset, mates: Mates::One }
    }

    /// This read as two mates joined, its bases at `placements`.
    #[must_use]
    pub fn joined(self, mut placements: Vec<Placement>, indels: MateIndels) -> Self {
        if !placements.is_sorted() {
            placements.sort_unstable();
        }
        placements.dedup();
        Self { mates: Mates::Joined { placements, indels }, ..self }
    }

    /// The base at window index `q`, if the read reaches it. A single read's
    /// own indels are ignored, as the column's count ignores them. A joined
    /// read's is the base its mates' alignments put at `q`, none where they
    /// put different bases there (a mate aligned without the molecule's
    /// indel misplaces the bases past it).
    pub(crate) fn base_at(&self, q: i64) -> Option<Base> {
        let bases = self.read.bases();
        let Mates::Joined { placements, .. } = &self.mates else {
            let i = usize::try_from(q - i64::from(self.offset)).ok()?;
            return bases.get(i).copied();
        };
        let q = i32::try_from(q).ok()?;
        let first = placements.partition_point(|p| p.window < q);
        let mut at = placements.get(first..)?.iter().take_while(|p| p.window == q);
        let index = at.next()?.index;
        if at.next().is_some() {
            return None;
        }
        bases.get(index).copied()
    }
}

/// Mates a fragment has at most: a pair's two.
pub const MAX_MATES: usize = 2;

/// A fragment as the pair-HMM scores it: the mates one molecule produced,
/// each placed on the window, scored together under every haplotype.
#[derive(Debug, Clone, PartialEq)]
pub struct HaplotypeFragment {
    mates: SmallVec<HaplotypeRead, MAX_MATES>,
    fragment: Option<FragmentId>,
    /// The lower of the mates': a pair is mismapped when either mate is.
    mapq: MappingQuality,
}

impl HaplotypeFragment {
    #[must_use]
    pub fn new(
        mates: SmallVec<HaplotypeRead, MAX_MATES>,
        fragment: Option<FragmentId>,
        mapq: MappingQuality,
    ) -> Self {
        Self { mates, fragment, mapq }
    }

    /// A fragment of one read: a read without a mate over the cluster.
    #[cfg(test)]
    #[must_use]
    pub fn single(read: HaplotypeRead, fragment: Option<FragmentId>, mapq: MappingQuality) -> Self {
        Self::new(std::iter::once(read).collect(), fragment, mapq)
    }

    pub fn mates(&self) -> impl Iterator<Item = &HaplotypeRead> {
        self.mates.iter()
    }
}

/// The kernel's buffers, kept for a whole region: they are sized by band width
/// and haplotype length, which barely move from one column to the next.
#[derive(Debug, Default)]
pub struct HaplotypeScratch {
    workspace: Workspace,
    scores: Vec<Log10Likelihood>,
}

/// [`prepare`] and [`Prepared::align`] in one call.
#[cfg(test)]
pub fn score(
    reference: &[Base],
    window_start: Pos0,
    events: impl IntoIterator<Item = Event>,
    fragments: Vec<HaplotypeFragment>,
    scratch: &mut HaplotypeScratch,
) -> Option<HaplotypeScores> {
    let conversion =
        crate::call::variant_calling::VariantCallingParams::default().conversion_model();
    prepare(reference, window_start, events, fragments, conversion)?.align(scratch)
}

/// Which of a haplotype's scores a kernel haplotype gives.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Levels {
    /// No divergent `CpG`: both.
    Shared,
    /// Divergent `CpG`s at the level profiled for the pair's only carrier.
    Alone,
    /// Divergent `CpG`s at the level profiled for both chromosomes.
    Doubled,
}

/// A cluster ready for the kernel: everything scoring needs before the
/// alignment and after it.
#[derive(Debug)]
pub struct Prepared {
    cluster: Cluster,
    /// What the kernel aligns against: each cluster haplotype once, or twice
    /// when it carries a divergent `CpG`.
    haplotypes: Vec<Haplotype>,
    /// By kernel haplotype: whose score it is, and which.
    slots: Vec<(HapIdx, Levels)>,
    fragments: Vec<HaplotypeFragment>,
    /// One per mate, in [`Self::mates`] order.
    bands: Vec<Band>,
    conversion: ConversionModel,
}

/// Score `fragments` against the `reference` window, which starts at genomic
/// `window_start`, and against it with every compatible subset of `events`
/// applied, each at its own genomic anchor, up to the alignment. An event
/// that does not fit the window is left out. `None` when no event fits, the
/// events break [`Cluster::new`]'s limits, or no read can be scored.
pub fn prepare(
    reference: &[Base],
    window_start: Pos0,
    events: impl IntoIterator<Item = Event>,
    fragments: Vec<HaplotypeFragment>,
    conversion: ConversionModel,
) -> Option<Prepared> {
    prepare_with(reference, window_start, events, fragments, conversion, CpgLevels::Profiled)
}

/// The methylation level a divergent `CpG` is scored at.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CpgLevels {
    /// Profiled per pair ([`with_profiled_cpgs`]).
    Profiled,
    /// [`UNKNOWN_BETA`] everywhere, for tests to compare against.
    #[cfg_attr(not(test), expect(dead_code, reason = "only tests compare against it"))]
    Uniform,
}

fn prepare_with(
    reference: &[Base],
    window_start: Pos0,
    events: impl IntoIterator<Item = Event>,
    fragments: Vec<HaplotypeFragment>,
    conversion: ConversionModel,
    levels: CpgLevels,
) -> Option<Prepared> {
    let reference = Haplotype::new(reference);
    let window_anchor = |event: &Event| usize::try_from((event.anchor - window_start).get()).ok();
    let kept: SmallVec<Event, MAX_EVENTS> = events
        .into_iter()
        .take(MAX_EVENTS)
        .filter(|event| {
            let fits = window_anchor(event)
                .is_some_and(|anchor| apply(&event.allele, &reference, anchor).is_some());
            if !fits {
                tracing::debug!(
                    ?event,
                    %window_start,
                    window = reference.len(),
                    "Event runs past the haplotype window; not scored"
                );
            }
            fits
        })
        .collect();
    if kept.is_empty() {
        return None;
    }
    let mut cluster = Cluster::new(kept)?;
    // Later anchors first, so an earlier event's window index still holds
    // after the edit.
    let mut haplotypes: SmallVec<Haplotype, MAX_HAPLOTYPES> = SmallVec::new();
    let mut longest = 0usize;
    for &subset in cluster.haplotypes() {
        let mut carried: SmallVec<&Event, MAX_EVENTS> =
            subset.events().filter_map(|e| cluster.events().get(e.position())).collect();
        carried.sort_by_key(|event| std::cmp::Reverse(event.anchor));
        let mut haplotype = reference.clone();
        for event in &carried {
            haplotype = apply(&event.allele, &haplotype, window_anchor(event)?)?;
        }
        longest = longest.max(carried.iter().map(|event| event.allele.shift()).sum());
        haplotypes.push(haplotype);
    }
    drop_respellings(&mut cluster, &mut haplotypes);
    let width = band_width(longest);
    let substitutions_only =
        cluster.events().iter().all(|event| matches!(event.allele, Allele::Base(_)));
    let anchors: SmallVec<usize, MAX_EVENTS> =
        cluster.events().iter().filter_map(window_anchor).collect();
    // Without conversion no methylation level makes one allele read as
    // another, so every strand tells the events apart.
    if substitutions_only && conversion.efficiency() != Probability::ZERO {
        cluster.confounded = confounded_strands(&cluster, &haplotypes, &anchors);
    }
    // shortcut: indel-made CpGs stay at β ½; extend once SNV-only clusters measure well.
    let (haplotypes, slots) = if levels == CpgLevels::Profiled && substitutions_only {
        let profiled = with_profiled_cpgs(
            cluster.haplotypes(),
            &reference,
            &haplotypes,
            &anchors,
            &fragments,
        )?;
        cluster.divergent_cpgs = profiled.masks;
        (profiled.kernel, profiled.slots)
    } else {
        let slots = cluster.haplotypes().iter().map(|&hap| (hap, Levels::Shared)).collect();
        (haplotypes.into(), slots)
    };

    let bands = fragments
        .iter()
        .flat_map(HaplotypeFragment::mates)
        .map(|read| Band::new(width, read.offset))
        .collect::<Result<Vec<_>, compair::Error>>()
        .inspect_err(|error| {
            tracing::warn!(
                %error,
                width,
                "The pair-HMM band was refused; this cluster is not scored. This is a \
                 bug in rastair, please report it."
            );
        })
        .ok()?;
    if bands.is_empty() {
        return None;
    }
    Some(Prepared { cluster, haplotypes, slots, fragments, bands, conversion })
}

/// By event, the TAPS strands that cannot tell it apart: on which a fragment
/// can read the same under some haplotype carrying the event and some
/// without it, at some methylation level of their `CpG`s. The haplotypes are
/// compared at every event's anchor and its two neighbours, where a
/// substitution changes bases and `CpG` roles. A haplotype's base reads as
/// itself, and also as `T` at a top-strand `CpG` `C` on OT and as `A` at a
/// bottom-strand `CpG` `G` on OB.
///
/// For substitutions only: an indel shifts the positions it is compared at.
fn confounded_strands(
    cluster: &Cluster,
    haplotypes: &[Haplotype],
    anchors: &[usize],
) -> [ByStrand<bool>; MAX_EVENTS] {
    let positions: SmallVec<usize, { 3 * MAX_EVENTS }> =
        anchors.iter().flat_map(|&a| a.saturating_sub(1)..=a.saturating_add(1)).collect();
    let reads_as = |haplotype: &Haplotype, q: usize, strand: Strand| -> SmallVec<Base, 2> {
        let Some(&base) = haplotype.bases().get(q) else { return SmallVec::new() };
        let converted = match (haplotype.site(q).map(|site| site.cpg), strand) {
            (Some(CpgRole::TopC), Strand::OT) => Some(Base::T),
            (Some(CpgRole::BottomG), Strand::OB) => Some(Base::A),
            _ => None,
        };
        std::iter::once(base).chain(converted).collect()
    };
    let alike = |one: &Haplotype, other: &Haplotype, strand: Strand| {
        positions.iter().all(|&q| {
            let theirs = reads_as(other, q, strand);
            reads_as(one, q, strand).iter().any(|base| theirs.contains(base))
        })
    };
    let subsets = || cluster.haplotypes().iter().zip(haplotypes);
    std::array::from_fn(|position| {
        let Some(event) = EventIdx::new(position) else { return ByStrand::default() };
        let confounded = |strand: Strand| {
            subsets().any(|(with, one)| {
                with.carries(event)
                    && subsets().any(|(without, other)| {
                        !without.carries(event) && alike(one, other, strand)
                    })
            })
        };
        ByStrand { ot: confounded(Strand::OT), ob: confounded(Strand::OB) }
    })
}

/// Keeps one haplotype per sequence: the one with the fewest events, the
/// earliest of equals. In a run, events of a cluster can spell one sequence
/// two ways (an insertion of `T` before `TTTTC` and the deletion of its `C`
/// are the `C>T`; an insertion and a deletion in one run are the reference),
/// and two haplotypes the reads cannot tell apart make every pair over them
/// tie: a hom-alt `C>T` would read as a het of the two spellings, its margin
/// zero.
fn drop_respellings(cluster: &mut Cluster, haplotypes: &mut SmallVec<Haplotype, MAX_HAPLOTYPES>) {
    let subsets = cluster.haplotypes.clone();
    let keep: SmallVec<bool, MAX_HAPLOTYPES> = subsets
        .iter()
        .zip(haplotypes.iter())
        .enumerate()
        .map(|(i, (hap, haplotype))| {
            let weight = |h: &HapIdx| h.events().count();
            !subsets.iter().zip(haplotypes.iter()).enumerate().any(|(j, (other, sequence))| {
                j != i
                    && sequence.bases() == haplotype.bases()
                    && (weight(other), j) < (weight(hap), i)
            })
        })
        .collect();
    let mut kept = keep.iter().copied();
    haplotypes.retain(|_| kept.next().unwrap_or(true));
    let mut kept = keep.iter().copied();
    cluster.haplotypes.retain(|_| kept.next().unwrap_or(true));
}

/// An all-substitution cluster's kernel haplotypes with their levels.
struct Profiled {
    /// What the kernel aligns against.
    kernel: Vec<Haplotype>,
    /// By kernel haplotype: whose score it is, and which.
    slots: Vec<(HapIdx, Levels)>,
    /// [`Cluster::divergent_cpgs`].
    masks: [u32; MAX_HAPLOTYPES],
}

/// The kernel haplotypes of an all-substitution cluster, whose haplotypes
/// (`haplotypes`, one per entry of `subsets`) share the window's coordinates:
/// each haplotype carrying a divergent `CpG` (one some haplotypes have at that
/// window index and others not) twice, its levels there profiled from the
/// reads as the pair's only carrier and as both chromosomes, so a hom-alt
/// de-novo `CpG` is not charged for being mostly methylated.
fn with_profiled_cpgs(
    subsets: &[HapIdx],
    reference: &Haplotype,
    haplotypes: &[Haplotype],
    anchors: &[usize],
    fragments: &[HaplotypeFragment],
) -> Option<Profiled> {
    let role_at = |haplotype: &Haplotype, q: usize| haplotype.site(q).map(|site| site.cpg);
    // A substitution changes the roles of its own base and its two neighbours.
    let mut divergent: SmallVec<(usize, CpgRole), 18> = SmallVec::new();
    for q in anchors.iter().flat_map(|&a| a.saturating_sub(1)..=a.saturating_add(1)) {
        for role in [CpgRole::TopC, CpgRole::BottomG] {
            let carriers = haplotypes.iter().filter(|h| role_at(h, q) == Some(role)).count();
            if carriers > 0 && carriers < haplotypes.len() && !divergent.contains(&(q, role)) {
                divergent.push((q, role));
            }
        }
    }

    let mut kernel = Vec::with_capacity(haplotypes.len() * 2);
    let mut slots = Vec::with_capacity(haplotypes.len() * 2);
    let mut masks = [0; MAX_HAPLOTYPES];
    for (&hap, haplotype) in subsets.iter().zip(haplotypes) {
        let mut mask = 0u32;
        let mut alone = vec![None; haplotype.len()];
        let mut doubled = vec![None; haplotype.len()];
        for (bit, &(q, role)) in divergent.iter().enumerate() {
            if role_at(haplotype, q) != Some(role) {
                continue;
            }
            mask |= 1 << bit;
            let counts = Conversions::at(fragments, q, role)?;
            let partner = Partner::at(haplotypes, reference, q, role, &counts);
            if let Some(slot) = alone.get_mut(q) {
                *slot = Probability::new(counts.alone(partner)).ok();
            }
            if let Some(slot) = doubled.get_mut(q) {
                *slot = Probability::new(counts.doubled()).ok();
            }
        }
        if let Some(slot) = masks.get_mut(hap.index()) {
            *slot = mask;
        }
        if mask == 0 {
            kernel.push(haplotype.clone());
            slots.push((hap, Levels::Shared));
            continue;
        }
        for (betas, levels) in [(alone, Levels::Alone), (doubled, Levels::Doubled)] {
            let with = haplotype
                .clone()
                .with_betas(betas)
                .inspect_err(|error| {
                    tracing::warn!(
                        %error,
                        "Methylation levels do not fit their haplotype; this cluster is not \
                         scored. This is a bug in rastair, please report it."
                    );
                })
                .ok()?;
            kernel.push(with);
            slots.push((hap, levels));
        }
    }
    Some(Profiled { kernel, slots, masks })
}

/// What the partner of a divergent `CpG`'s only carrier has at its position,
/// as the converting strand reads it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Partner {
    /// The converted base (a de-novo `T>C` on OT): every unconverted read is
    /// the carrier's.
    Converted,
    /// The unconverted base, outside a `CpG`: every converted read is the
    /// carrier's.
    Unconverted,
    /// Neither: only the carrier's reads show either.
    Other,
}

impl Partner {
    /// The partner's base at window index `q` for the haplotypes with `role`
    /// there. shortcut: a pair-independent guess, the base every haplotype
    /// without the `CpG` agrees on, else the reference's.
    fn at(
        haplotypes: &[Haplotype],
        reference: &Haplotype,
        q: usize,
        role: CpgRole,
        counts: &Conversions,
    ) -> Self {
        let mut others = haplotypes
            .iter()
            .filter(|h| h.site(q).map(|site| site.cpg) != Some(role))
            .map(|h| h.bases().get(q));
        let first = others.next().flatten();
        let base = if others.all(|b| b == first) { first } else { reference.bases().get(q) };
        match base {
            Some(&b) if b == counts.converted_base => Self::Converted,
            Some(&b) if b == counts.unconverted_base => Self::Unconverted,
            _ => Self::Other,
        }
    }
}

/// A divergent `CpG`'s reads on the strand that converts it.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Conversions {
    converted: f64,
    unconverted: f64,
    converted_base: Base,
    unconverted_base: Base,
}

impl Conversions {
    /// Fragments covering window index `q` on the strand that converts
    /// `role`, each once, by the first of its mates reaching `q`, a read's
    /// own indels ignored. `None` for [`CpgRole::None`].
    fn at(fragments: &[HaplotypeFragment], q: usize, role: CpgRole) -> Option<Self> {
        let side = match role {
            CpgRole::TopC => CpgSide::C,
            CpgRole::BottomG => CpgSide::G,
            CpgRole::None => return None,
        };
        let (strand, converted_base, unconverted_base) =
            (side.strand(), side.mod_base(), side.unmod_base());
        let q = i64::try_from(q).ok()?;
        let mut counts =
            Self { converted: 0.0, unconverted: 0.0, converted_base, unconverted_base };
        for fragment in fragments {
            let base = fragment
                .mates()
                .filter(|mate| mate.read.strand() == strand)
                .find_map(|mate| mate.base_at(q));
            match base {
                Some(b) if b == converted_base => counts.converted += 1.0,
                Some(b) if b == unconverted_base => counts.unconverted += 1.0,
                _ => {}
            }
        }
        Some(counts)
    }

    /// The level with both chromosomes carrying the `CpG`: the MAP under a
    /// Beta(2, 2) prior.
    fn doubled(self) -> f64 {
        (self.converted + 1.0) / (self.converted + self.unconverted + 2.0)
    }

    /// The level with the carrier alone: half the reads are its, and what the
    /// partner's base can produce is taken out.
    fn alone(self, partner: Partner) -> f64 {
        let n = self.converted + self.unconverted;
        let (converted, n) = match partner {
            Partner::Converted => ((n / 2.0 - self.unconverted).max(0.0), n / 2.0),
            Partner::Unconverted => (self.converted.min(n / 2.0), n / 2.0),
            Partner::Other => (self.converted, n),
        };
        (converted + 1.0) / (n + 2.0)
    }
}

impl Prepared {
    /// Uniform for haplotypes without levels, which is every haplotype but
    /// those [`with_profiled_cpgs`] built. The CPU kernel, the GPU plan and
    /// its CPU rescore all take this one.
    fn emission(&self) -> TapsEmission<'static> {
        TapsEmission::new(self.conversion, Betas::OfHaplotype(UNKNOWN_BETA))
    }

    /// Every mate of every fragment, in fragment order: the kernel's rows.
    fn mates(&self) -> impl Iterator<Item = &HaplotypeRead> {
        self.fragments.iter().flat_map(HaplotypeFragment::mates)
    }

    fn pairs(&self) -> Vec<(&Read, Band)> {
        self.mates().map(|read| &*read.read).zip(self.bands.iter().copied()).collect()
    }

    /// The scoring from the alignment on, on the CPU.
    pub fn align(self, scratch: &mut HaplotypeScratch) -> Option<HaplotypeScores> {
        scratch.workspace.align_reads(
            &self.haplotypes,
            &self.pairs(),
            &self.emission(),
            &mut scratch.scores,
        );
        self.finish(&scratch.scores)
    }

    fn finish(self, scores: &[Log10Likelihood]) -> Option<HaplotypeScores> {
        let reads = rows(scores, &self.slots, &self.fragments)?;
        HaplotypeScores::new(self.cluster, reads)
    }

    /// Adds this cluster's pairs to a launch, read-major as [`Self::align`]
    /// lays them out; the range is where its scores land.
    pub fn push(
        &self,
        pairs: &mut compair::gpu::GpuPairs,
    ) -> Result<std::ops::Range<usize>, compair::gpu::GpuError> {
        pairs.push_reads(&self.haplotypes, &self.pairs(), &self.emission())
    }

    /// [`Self::align`]'s result from this cluster's scores of a launch,
    /// rescoring on the CPU the pairs the GPU's `f32` cannot vouch for.
    pub fn finish_gpu(self, scores: &[compair::gpu::GpuScore]) -> Option<HaplotypeScores> {
        let emission = &self.emission();
        let rows = scores.chunks_exact(self.haplotypes.len().max(1));
        let likelihoods: Vec<Log10Likelihood> = rows
            .zip(self.mates().zip(&self.bands))
            .flat_map(|(row, (read, &band))| {
                row.iter().zip(&self.haplotypes).map(move |(score, haplotype)| {
                    score.or_rescore(haplotype, &read.read, emission, band)
                })
            })
            .collect();
        self.finish(&likelihoods)
    }
}

/// A band wide enough for a read carrying the longest indel, which sits that
/// many diagonals off the reference. One width for every read of a column, so
/// the kernel can pack their pairs together.
fn band_width(longest_indel: usize) -> u32 {
    let width = longest_indel
        .checked_mul(2)
        .and_then(|w| w.checked_add(32))
        .and_then(|w| u32::try_from(w).ok())
        .unwrap_or(Band::MAX_WIDTH);
    width.max(Band::DEFAULT_WIDTH).next_multiple_of(8).min(Band::MAX_WIDTH)
}

/// One row per fragment from compair's read-major buffer (mate `r` against
/// the `h`th of `slots` at `r * slots.len() + h`, the mates in fragment
/// order): the sum of its mates' rows, without a mate outside the band on
/// every haplotype, and without the fragments with no mate left. `None` when
/// the buffer is not one score per mate and haplotype: it has then lost
/// track of which read is which.
#[expect(clippy::cast_possible_truncation, reason = "likelihoods are stored as f32")]
fn rows(
    scores: &[Log10Likelihood],
    slots: &[(HapIdx, Levels)],
    fragments: &[HaplotypeFragment],
) -> Option<Box<[ReadScores]>> {
    let haplotypes = slots.len();
    let mates: usize = fragments.iter().map(|fragment| fragment.mates.len()).sum();
    if haplotypes == 0
        || haplotypes > 2 * MAX_HAPLOTYPES
        || Some(scores.len()) != mates.checked_mul(haplotypes)
    {
        tracing::warn!(
            mates,
            haplotypes,
            scores = scores.len(),
            "The pair-HMM returned a score buffer of the wrong length; this cluster is not \
             scored. This is a bug in rastair, please report it."
        );
        return None;
    }
    let mut rows = scores.chunks_exact(haplotypes);
    let mut unexplained_joined = [0u64; 2];
    let scored = fragments
        .iter()
        .filter_map(|fragment| {
            let mut scores = ReadScores::new(
                fragment.fragment,
                fragment.mapq,
                [f32::NEG_INFINITY; MAX_HAPLOTYPES],
            );
            // Both mates of a pair read one strand.
            scores.strand = fragment.mates().next().map(|mate| mate.read.strand());
            let mut summed = 0usize;
            // The mates first: `zip` would take a row past the last mate.
            for (mate, row) in fragment.mates.iter().zip(rows.by_ref()) {
                if !row.iter().any(|l| l.get().is_finite()) {
                    if let Mates::Joined { indels, .. } = mate.mates
                        && let Some(count) = unexplained_joined.get_mut(indels.slot())
                    {
                        *count += 1;
                    }
                    continue;
                }
                for (&(hap, levels), l) in slots.iter().zip(row) {
                    let l = l.get() as f32;
                    // The first mate sets the slot; the others add to it.
                    let set = |log10: &mut [f32; MAX_HAPLOTYPES]| {
                        if let Some(slot) = log10.get_mut(hap.index()) {
                            *slot = if summed == 0 { l } else { *slot + l };
                        }
                    };
                    match levels {
                        Levels::Shared => {
                            set(&mut scores.log10_alone);
                            set(&mut scores.log10_doubled);
                        }
                        Levels::Alone => set(&mut scores.log10_alone),
                        Levels::Doubled => set(&mut scores.log10_doubled),
                    }
                }
                summed += 1;
            }
            (summed > 0).then_some(scores)
        })
        .collect();
    UNEXPLAINED_JOINED_ROWS.with(|counts| {
        let mut sum = counts.get();
        for (total, n) in sum.iter_mut().zip(unexplained_joined) {
            *total += n;
        }
        counts.set(sum);
    });
    Some(scored)
}

thread_local! {
    /// Joined rows `rows` left out on this thread because no haplotype
    /// explains them, by [`MateIndels::slot`], since they were last taken.
    static UNEXPLAINED_JOINED_ROWS: Cell<[u64; 2]> = const { Cell::new([0; 2]) };
}

/// The joined rows no haplotype explained on this thread since the last
/// call, by [`MateIndels::slot`]: a joined read whose mates do not fit one
/// haplotype's band, whose fragment is then dropped from the cluster. The
/// thread that scores a cluster, on the CPU or settling a GPU launch, is
/// the worker that reports its pairs.
pub fn take_unexplained_joined_rows() -> [u64; 2] {
    UNEXPLAINED_JOINED_ROWS.take()
}

/// How many joined rows of pairs `indels` no haplotype explained on this
/// thread and are not yet taken.
#[cfg(test)]
pub fn unexplained_joined_rows(indels: MateIndels) -> u64 {
    UNEXPLAINED_JOINED_ROWS.get().get(indels.slot()).copied().unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call::pair_hmm::{EventIdx, HapIdx, HapPair, RecordReads, fixtures::ALT};
    use crate::call::{test_helpers::pos0, variant_calling::VariantCallingParams};

    #[test]
    fn a_homopolymer_takes_its_own_curve_at_the_templates_length() {
        let [insertion, deletion, ..] = gap_qualities(b"CGAAAAAAAAGT");
        assert_eq!(deletion.get(2..10), Some(&[HOMOPOLYMER.at(9); 8][..]));
        assert_eq!(insertion.get(2..10), Some(&[HOMOPOLYMER.at(7); 8][..]));
        assert_eq!(deletion.first(), Some(&BaseQuality::from_byte(GAP_OPEN - 1)));
    }

    #[test]
    fn a_dinucleotide_run_takes_the_longer_units_curve() {
        let [insertion, deletion, ..] = gap_qualities(b"GACACACACACAG");
        let deletion_open = compensated(
            LONGER_UNIT_DELETIONS.at(6),
            open_compensation(2, dinucleotide_extension(7)),
        );
        let insertion_open = compensated(
            LONGER_UNIT_INSERTIONS.at(4),
            open_compensation(2, dinucleotide_extension(3)),
        );
        assert_eq!(deletion.get(1..12), Some(&[deletion_open; 11][..]));
        assert_eq!(insertion.get(1..12), Some(&[insertion_open; 11][..]));
    }

    /// The measured homopolymer curve at the repetitions `rastair stutter`
    /// was fitted on, and the floor beyond.
    #[test]
    fn the_homopolymer_curve_falls_to_its_floor_by_ten_repetitions() {
        let at: Vec<u8> = (5..=11).map(|r| HOMOPOLYMER.at(r).as_byte()).collect();
        assert_eq!(at, [41, 39, 36, 32, 27, 20, 20]);
    }

    /// The insertion and deletion gap opens and extensions of a read.
    fn gap_qualities(read: &[u8]) -> [Vec<BaseQuality>; 4] {
        let bases: Vec<Base> = read.iter().map(|&b| Base::from(b)).collect();
        let mut tracks = [(); 4].map(|()| vec![BaseQuality::UNAVAILABLE; bases.len()]);
        let [insertion, deletion, insertion_extension, deletion_extension] = &mut tracks;
        fill_gap_qualities(
            &bases,
            GapTracks { insertion, deletion, insertion_extension, deletion_extension },
        );
        tracks
    }

    /// Each direction's extension at the first base of runs of `2..=max`
    /// repetitions of `unit`.
    fn extensions(unit: &str, max: usize) -> [Vec<u8>; 2] {
        let at = |r: usize| {
            let read = format!("G{}T", unit.repeat(r));
            let [_, _, insertion, deletion] = gap_qualities(read.as_bytes());
            let first = |track: &[BaseQuality]| track.get(1).expect("a run base").as_byte();
            (first(&insertion), first(&deletion))
        };
        let (insertion, deletion) = (2..=max).map(at).unzip();
        [insertion, deletion]
    }

    /// Two-unit slips in dinucleotide runs as `rastair stutter` measures
    /// them, each direction at the template of a read two units off.
    #[test]
    fn a_dinucleotide_run_extends_at_the_measured_two_unit_ratio() {
        let [insertion, deletion] = extensions("AC", 12);
        assert_eq!(deletion, [10, 10, 5, 5, 4, 4, 3, 3, 3, 3, 3]);
        assert_eq!(insertion, [10, 10, 10, 10, 10, 10, 5, 5, 4, 4, 3]);
    }

    /// Two-unit slips in homopolymers, deletions a repetition before
    /// insertions, each direction at the template of a read two bases off.
    #[test]
    fn a_homopolymer_extends_at_the_measured_two_unit_ratio() {
        let [insertion, deletion] = extensions("C", 20);
        let deletion_want: Vec<u8> =
            (4..=22).map(|t: u8| 21_u8.saturating_sub(t).clamp(5, 10)).collect();
        let insertion_want: Vec<u8> =
            (0..=18).map(|t: u8| 22_u8.saturating_sub(t).clamp(5, 10)).collect();
        assert_eq!(deletion, deletion_want);
        assert_eq!(insertion, insertion_want);
        assert_eq!(&deletion[7..14], [10, 9, 8, 7, 6, 5, 5]);
        assert_eq!(&insertion[12..19], [10, 9, 8, 7, 6, 5, 5]);
        let [_, _, insertion, deletion] = gap_qualities(b"GCACGTACGT");
        assert!(insertion.iter().chain(&deletion).all(|&q| q == GAP_EXTEND_QUAL));
    }

    /// A one-unit slip in a homopolymer or dinucleotide run (open, the
    /// unit's further bases, exit) keeps the chance the open curves were
    /// fitted to with the Q10 extension, in each direction, within the half
    /// Phred that rounding the open leaves. A run's open is never above the
    /// one outside runs.
    #[hegel::test]
    fn a_two_unit_extension_keeps_the_one_unit_slip(tc: hegel::TestCase) {
        use hegel::generators as gs;
        let repeats = tc.draw(gs::integers::<usize>().min_value(2).max_value(MAX_REPEATS));
        let (motif, left, right) = tc.draw(gs::sampled_from(
            [
                ("A", "G", "T"),
                ("C", "A", "G"),
                ("AC", "G", "T"),
                ("CA", "G", "T"),
                ("AG", "C", "T"),
                ("GA", "C", "T"),
                ("CT", "A", "G"),
                ("TG", "A", "C"),
            ]
            .as_slice(),
        ));
        let unit = motif.len();
        let read = format!("{left}{}{right}", motif.repeat(repeats));
        let [insertion, deletion, insertion_extension, deletion_extension] =
            gap_qualities(read.as_bytes());
        let phred = |q: BaseQuality| f64::from(q.as_byte());
        let at = |track: &[BaseQuality]| phred(*track.get(repeats).expect("a run base"));
        let error = |q: f64| 10_f64.powf(-q / 10.0);
        #[expect(clippy::cast_precision_loss, reason = "a unit of one or two bases")]
        let slip = |open: f64, extension: f64| {
            let further = (unit - 1) as f64;
            open - 10.0 * (error(extension).powf(further) * (1.0 - error(extension))).log10()
        };
        for (open, extension, gap, template) in [
            (&insertion, &insertion_extension, Gap::Insertion, repeats - 1),
            (&deletion, &deletion_extension, Gap::Deletion, repeats + 1),
        ] {
            let fitted_open = phred(gap_open_qual(gap, unit, template))
                .min(phred(gap_open_qual(gap, MAX_UNIT, 1)));
            let fitted = slip(fitted_open, phred(GAP_EXTEND_QUAL));
            let priced = slip(at(open), at(extension));
            assert!((fitted - priced).abs() <= 0.5, "{gap:?} at {repeats}: {fitted} vs {priced}");
        }
    }

    const WINDOW: &[u8] = b"ACGTTAGCATCGGATCCATGACTGATCGGCTAGCTTACGGATCCTAGGCTAAGCTTTTTTTTTTTTTGACTAGCATCGGATCGATCAGCTAGCTGATCGATGCTAGCTAGTC";

    /// The base before the window's thirteen-base T run.
    fn anchor() -> usize {
        WINDOW.windows(13).position(|w| w == b"TTTTTTTTTTTTT").expect("the run") - 1
    }

    fn deletion(n: usize) -> IndelAllele {
        IndelAllele::Deletion(std::iter::repeat_n(Base::T, n).collect())
    }

    fn insertion(bases: &str) -> IndelAllele {
        IndelAllele::Insertion(bases.bytes().map(Base::from).collect())
    }

    /// A read copied off `haplotype` from `start`, `len` long, at Q30, its own
    /// fragment.
    fn read_of(haplotype: &[u8], start: usize, len: usize, strand: Strand) -> HaplotypeFragment {
        let fragment = FragmentId::new(u64::try_from(start).expect("fits") + 1);
        HaplotypeFragment::single(mate_of(haplotype, start, len, strand), fragment, MAPQ)
    }

    /// One mate copied off `haplotype` from `start`, `len` long, at Q30.
    fn mate_of(haplotype: &[u8], start: usize, len: usize, strand: Strand) -> HaplotypeRead {
        let slice = &haplotype[start..(start + len).min(haplotype.len())];
        let bases: Vec<Base> = slice.iter().map(|&b| Base::from(b)).collect();
        let quals = vec![BaseQuality::from_byte(30); slice.len()];
        let offset = i32::try_from(start).expect("fits");
        HaplotypeRead::new(&bases, &quals, offset, strand).expect("a read")
    }

    /// `mates` as one fragment.
    fn fragment_of(mates: impl IntoIterator<Item = HaplotypeRead>, id: u64) -> HaplotypeFragment {
        HaplotypeFragment::new(mates.into_iter().collect(), FragmentId::new(id), MAPQ)
    }

    const MAPQ: MappingQuality = MappingQuality::from_byte(60);

    /// The window with `n` bases of the T run deleted.
    fn alt_window(n: usize) -> Vec<u8> {
        let a = anchor();
        let mut w = WINDOW[..=a].to_vec();
        w.extend_from_slice(&WINDOW[a + 1 + n..]);
        w
    }

    fn indels(alleles: &[IndelAllele], reads: &[HaplotypeFragment]) -> Option<HaplotypeScores> {
        let window: Vec<Base> = WINDOW.iter().map(|&b| Base::from(b)).collect();
        let anchor = u32::try_from(anchor()).expect("fits");
        let events = alleles
            .iter()
            .map(|allele| Event { anchor: pos0(anchor), allele: allele.clone().into() });
        score(&window, Pos0::ZERO, events, reads.to_vec(), &mut HaplotypeScratch::default())
    }

    fn best(scores: &HaplotypeScores) -> (usize, usize) {
        let (low, high) = scores.verdict.best.haplotypes();
        (low.index(), high.index())
    }

    #[test]
    fn a_missing_quality_is_scored_at_q20() {
        let read = HaplotypeRead::new(
            &[Base::A, Base::C],
            &[BaseQuality::UNAVAILABLE, BaseQuality::from_byte(30)],
            0,
            Strand::OT,
        )
        .expect("a read");
        assert_eq!(read.read.base_quals(), [MISSING_QUAL, BaseQuality::from_byte(30)]);
        assert!(HaplotypeRead::new(&[Base::A], &[], 0, Strand::OT).is_err());
    }

    /// A fragment's row is the sum of its mates' rows: one molecule produced
    /// both, so a haplotype explains them together.
    #[test]
    fn a_fragment_is_the_sum_of_its_mates() {
        let alt = alt_window(1);
        let (left, right) = (mate_of(&alt, 10, 60, Strand::OT), mate_of(&alt, 40, 60, Strand::OT));
        let apart = [fragment_of([left.clone()], 1), fragment_of([right.clone()], 2)];
        let apart = indels(&[deletion(1)], &apart).expect("scores");
        let together = indels(&[deletion(1)], &[fragment_of([left, right], 3)]).expect("scores");
        assert_eq!(apart.reads.len(), 2);
        assert_eq!(together.reads.len(), 1);
        assert_eq!(together.reads[0].fragment, FragmentId::new(3));
        for hap in [HapIdx::REFERENCE, HapIdx::of_event(EventIdx::new(0).expect("event"))] {
            assert_eq!(
                together.reads[0].log10_alone(hap),
                apart.reads[0].log10_alone(hap) + apart.reads[1].log10_alone(hap)
            );
        }
    }

    /// A mate outside the band on every haplotype says nothing and leaves the
    /// fragment to its other mate; a fragment with no mate left has no row.
    #[test]
    fn a_mate_outside_every_band_leaves_its_fragment_to_the_other() {
        let [reference, alt] =
            [HapIdx::REFERENCE, HapIdx::of_event(EventIdx::new(0).expect("event"))];
        let slots = [reference, alt].map(|hap| (hap, Levels::Shared));
        let fragment = fragment_of(
            [mate_of(WINDOW, 0, 60, Strand::OT), mate_of(WINDOW, 3, 60, Strand::OT)],
            1,
        );
        let scored = |log10: [f64; 4]| {
            let scores = log10.map(Log10Likelihood::new);
            rows(&scores, &slots, std::slice::from_ref(&fragment)).expect("rows")
        };
        let one = scored([f64::NEG_INFINITY, f64::NEG_INFINITY, -1.0, -2.0]);
        assert_eq!(one.len(), 1);
        assert_eq!((one[0].log10_alone(reference), one[0].log10_alone(alt)), (-1.0, -2.0));
        let both = scored([-1.0, -2.0, -3.0, -5.0]);
        assert_eq!((both[0].log10_alone(reference), both[0].log10_alone(alt)), (-4.0, -7.0));
        assert!(scored([f64::NEG_INFINITY; 4]).is_empty());
    }

    /// A joined row outside the band on every haplotype is left out and
    /// counted: the fragment loses the whole joined read.
    #[test]
    fn an_unexplained_joined_row_is_counted() {
        let slots = [HapIdx::REFERENCE, HapIdx::of_event(EventIdx::new(0).expect("event"))]
            .map(|hap| (hap, Levels::Shared));
        let joined = mate_of(WINDOW, 0, 60, Strand::OT).joined(Vec::new(), MateIndels::Indel);
        let fragments =
            [fragment_of([joined], 1), fragment_of([mate_of(WINDOW, 3, 60, Strand::OT)], 2)];
        let before = unexplained_joined_rows(MateIndels::Indel);
        let scores = [f64::NEG_INFINITY, f64::NEG_INFINITY, -1.0, -2.0].map(Log10Likelihood::new);
        let rows = rows(&scores, &slots, &fragments).expect("rows");
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].fragment, FragmentId::new(2));
        assert_eq!(unexplained_joined_rows(MateIndels::Indel), before + 1);
    }

    /// A joined read's base sits where its placements put it, none where no
    /// placement reaches or two put different bases.
    #[test]
    fn a_joined_reads_bases_sit_at_their_placements() {
        let read = mate_of(WINDOW, 0, 20, Strand::OT);
        let at = |window: i32, index: usize| Placement { window, index };
        let mut placements: Vec<Placement> =
            (0..12).map(|i| at(i32::try_from(i).expect("fits"), i)).collect();
        placements.extend((12..20).map(|i| at(i32::try_from(i + 5).expect("fits"), i)));
        placements.extend([at(17, 12), at(30, 3), at(30, 4)]);
        let read = read.joined(placements, MateIndels::Gapless);
        let bases: Vec<Base> = WINDOW[..20].iter().map(|&b| Base::from(b)).collect();
        for q in 0..12 {
            assert_eq!(read.base_at(q), Some(bases[usize::try_from(q).expect("fits")]));
        }
        for q in 12..17 {
            assert_eq!(read.base_at(q), None, "window index {q}");
        }
        for (i, q) in (12..20).zip(17..25) {
            assert_eq!(read.base_at(q), Some(bases[i]), "window index {q}");
        }
        assert_eq!(read.base_at(25), None);
        assert_eq!(read.base_at(30), None, "two bases placed at one index");
        assert_eq!(mate_of(WINDOW, 4, 20, Strand::OT).base_at(23), Some(Base::from(WINDOW[23])));
    }

    /// Two deletions 13 bp apart on one chromosome, the other the reference,
    /// and no read reaching both: every fragment's first mate ends between
    /// them and its second starts there. Read by read, cis `(ref, both)` and
    /// trans `(del1, del2)` tie, since a mate that does not reach a deletion
    /// fits the haplotype carrying it for free; fragment by fragment, trans
    /// has to explain one mate of every carrier fragment with the wrong
    /// haplotype, and cis wins.
    #[test]
    fn mates_each_covering_one_event_link_them() {
        const FIRST: usize = 30;
        const SECOND: usize = FIRST + 13;
        let mut both = WINDOW[..=FIRST].to_vec();
        both.extend_from_slice(&WINDOW[FIRST + 3..=SECOND]);
        both.extend_from_slice(&WINDOW[SECOND + 2..]);
        let window: Vec<Base> = WINDOW.iter().map(|&b| Base::from(b)).collect();
        let at = |anchor: usize, deleted: &[u8]| Event {
            anchor: pos0(u32::try_from(anchor).expect("fits")),
            allele: IndelAllele::Deletion(deleted.iter().map(|&b| Base::from(b)).collect()).into(),
        };
        let events = || {
            [at(FIRST, &WINDOW[FIRST + 1..FIRST + 3]), at(SECOND, &WINDOW[SECOND + 1..SECOND + 2])]
        };
        // The first mate ends before the second deletion, the second mate
        // starts after the first; the carrier's second mate sits two
        // bases earlier in its own coordinates.
        let mates = |haplotype: &[u8], shift: usize, i: usize| {
            let strand = if i.is_multiple_of(2) { Strand::OT } else { Strand::OB };
            [mate_of(haplotype, i, 39 - i, strand), mate_of(haplotype, 42 - shift + i, 60, strand)]
        };
        let id = |i: usize| u64::try_from(i).expect("fits");
        let fragments: Vec<_> = (0..8)
            .flat_map(|i| {
                [
                    fragment_of(mates(&both, 2, i), 1 + id(i)),
                    fragment_of(mates(WINDOW, 0, i), 101 + id(i)),
                ]
            })
            .collect();
        let singles: Vec<_> = fragments
            .iter()
            .enumerate()
            .flat_map(|(i, fragment)| {
                fragment
                    .mates()
                    .cloned()
                    .enumerate()
                    .map(move |(j, mate)| fragment_of([mate], 1000 + id(2 * i + j)))
            })
            .collect();
        let [first, second] = [0, 1].map(|i| EventIdx::new(i).expect("event"));
        let both = HapIdx::of_event(first).index() | HapIdx::of_event(second).index();
        let cis = HapPair::new(HapIdx::REFERENCE, HapIdx(u8::try_from(both).expect("fits")));
        let trans = HapPair::new(HapIdx::of_event(first), HapIdx::of_event(second));
        let pure = |scores: &HaplotypeScores, pair: HapPair| {
            scores
                .verdict
                .pure_scores
                .iter()
                .find(|(p, _)| *p == pair)
                .map(|(_, s)| *s)
                .expect("a pair")
        };

        let scratch = &mut HaplotypeScratch::default();
        let by_read = score(&window, Pos0::ZERO, events(), singles, scratch).expect("scores");
        assert!(
            (pure(&by_read, cis) - pure(&by_read, trans)).abs() < 0.01,
            "{:?}",
            by_read.verdict
        );

        let by_fragment = score(&window, Pos0::ZERO, events(), fragments, scratch).expect("scores");
        assert_eq!(by_fragment.verdict.called_pair(), cis, "{:?}", by_fragment.verdict);
        assert!(
            pure(&by_fragment, cis) - pure(&by_fragment, trans) > 2.0,
            "{:?}",
            by_fragment.verdict
        );
        assert_eq!(by_fragment.verdict.copies_of(first), 1);
        assert_eq!(by_fragment.verdict.copies_of(second), 1);
    }

    /// A reference-length stutter read at a homozygous deletion in a long run
    /// costs a gap at the stutter floor, which is less than the half-mixture
    /// penalty every read pays under a het.
    #[test]
    fn a_stutter_read_does_not_flip_a_homozygote() {
        let alt = alt_window(1);
        let mut reads: Vec<_> = (0..11).map(|i| read_of(&alt, i * 3, 70, Strand::OT)).collect();
        reads.push(read_of(WINDOW, anchor() - 40, 80, Strand::OB));
        let scores = indels(&[deletion(1)], &reads).expect("scores");
        assert_eq!(best(&scores), (1, 1));
    }

    /// Every row names its read's fragment and mapping quality, and has no
    /// score for the haplotype the column does not have.
    #[test]
    fn reference_reads_are_homozygous_reference() {
        let reads: Vec<_> = (0..8).map(|i| read_of(WINDOW, i * 3, 60, Strand::OT)).collect();
        let scores = indels(&[deletion(1)], &reads).expect("scores");
        assert_eq!(best(&scores), (0, 0));
        assert_eq!(scores.reads.len(), 8);
        let fragments: Vec<_> = scores.reads.iter().map(|r| r.fragment).collect();
        let expected: Vec<_> = (0..8u64).map(|i| FragmentId::new(i * 3 + 1)).collect();
        assert_eq!(fragments, expected);
        assert!(scores.reads.iter().all(|r| r.mapq == MappingQuality::from_byte(60)
            && r.log10_alone[2..].iter().all(|l| *l == f32::NEG_INFINITY)));
        let alt = HapIdx::of_event(EventIdx::new(0).expect("the one scored event"));
        let preference: f32 =
            scores.reads.iter().filter_map(|r| r.log10_ratio(HapIdx::REFERENCE, alt)).sum();
        assert!(preference > 0.0, "the reads prefer the reference: {preference}");
    }

    #[test]
    fn a_het_is_a_het() {
        let alt = alt_window(1);
        let mut reads: Vec<_> = (0..6).map(|i| read_of(WINDOW, i * 4, 70, Strand::OT)).collect();
        reads.extend((0..6).map(|i| read_of(&alt, i * 4, 70, Strand::OB)));
        let scores = indels(&[deletion(1)], &reads).expect("scores");
        assert_eq!(
            scores.verdict.called_pair(),
            HapPair::new(HapIdx::REFERENCE, HapIdx::of_event(EventIdx::new(0).expect("event")))
        );
    }

    /// Reads that end inside the tract carry no indel and the column counts
    /// them for the reference; here 4 of 12 do, and the pair-HMM scores them
    /// alike under both haplotypes so they drop out.
    #[test]
    fn reads_ending_in_the_tract_do_not_vote_for_the_reference() {
        let alt = alt_window(1);
        let a = anchor();
        let mut reads: Vec<_> = (0..8).map(|i| read_of(&alt, i * 3, 70, Strand::OT)).collect();
        reads.extend((0..4).map(|i| read_of(WINDOW, i * 2, a + 6 - i * 2, Strand::OB)));
        let scores = indels(&[deletion(1)], &reads).expect("scores");
        assert_eq!(best(&scores), (1, 1));
    }

    #[test]
    fn two_alleles_can_make_a_compound_het() {
        let (one, two) = (alt_window(1), alt_window(2));
        let mut reads: Vec<_> = (0..6).map(|i| read_of(&one, i * 4, 70, Strand::OT)).collect();
        reads.extend((0..6).map(|i| read_of(&two, i * 4, 70, Strand::OB)));
        let scores = indels(&[deletion(1), deletion(2)], &reads).expect("scores");
        assert_eq!(best(&scores), (1, 2));
        let [first, second] = [0, 1].map(|i| EventIdx::new(i).expect("event"));
        assert!(
            scores
                .cluster()
                .haplotypes()
                .iter()
                .all(|hap| !(hap.carries(first) && hap.carries(second))),
            "two events at one anchor are never one haplotype: {:?}",
            scores.cluster().haplotypes()
        );
    }

    /// Two deletions 13 bp apart that every read carries together, as at
    /// chr12:50,733,241 and 50,733,254: the haplotype carrying both explains
    /// the reads, and each event is homozygous. With one event per haplotype
    /// each would lose the reads to the other's mismatches.
    #[test]
    fn two_deletions_on_one_chromosome_are_one_haplotype() {
        const FIRST: usize = 30;
        const SECOND: usize = FIRST + 13;
        let mut both = WINDOW[..=FIRST].to_vec();
        both.extend_from_slice(&WINDOW[FIRST + 3..=SECOND]);
        both.extend_from_slice(&WINDOW[SECOND + 2..]);
        let reads: Vec<_> = (0..10).map(|i| read_of(&both, i * 3, 70, Strand::OT)).collect();
        let window: Vec<Base> = WINDOW.iter().map(|&b| Base::from(b)).collect();
        let at = |anchor: usize, deleted: &[u8]| Event {
            anchor: pos0(u32::try_from(anchor).expect("fits")),
            allele: IndelAllele::Deletion(deleted.iter().map(|&b| Base::from(b)).collect()).into(),
        };
        let events =
            [at(FIRST, &WINDOW[FIRST + 1..FIRST + 3]), at(SECOND, &WINDOW[SECOND + 1..SECOND + 2])];
        let scores =
            score(&window, Pos0::ZERO, events, reads.clone(), &mut HaplotypeScratch::default())
                .expect("scores");
        let [first, second] = [0, 1].map(|i| EventIdx::new(i).expect("event"));
        let both = HapIdx::of_event(first).index() | HapIdx::of_event(second).index();
        assert_eq!(best(&scores), (both, both));
        assert_eq!(scores.verdict.called_pair(), scores.verdict.best);
        assert_eq!(scores.verdict.copies_of(first), 2);
        assert_eq!(scores.verdict.copies_of(second), 2);
    }

    /// An SNV at the base a deletion keeps, on the deletion's chromosome: the
    /// combined haplotype spells the SNV's base and then skips the deleted
    /// bases, and reads carrying both make it homozygous for both.
    #[test]
    fn an_snv_and_an_indel_at_one_anchor_are_one_haplotype() {
        const AT: usize = 30;
        let alt = if WINDOW[AT] == b'A' { b'G' } else { b'A' };
        let mut both = WINDOW[..AT].to_vec();
        both.push(alt);
        both.extend_from_slice(&WINDOW[AT + 3..]);
        let reads: Vec<_> = (0..10).map(|i| read_of(&both, i * 3, 70, Strand::OT)).collect();
        let window: Vec<Base> = WINDOW.iter().map(|&b| Base::from(b)).collect();
        let anchor = u32::try_from(AT).expect("fits");
        let deleted =
            IndelAllele::Deletion(WINDOW[AT + 1..AT + 3].iter().map(|&b| Base::from(b)).collect());
        let events = [
            Event { anchor: pos0(anchor), allele: deleted.into() },
            Event { anchor: pos0(anchor), allele: Allele::Base(Base::from(alt)) },
        ];
        let scores = score(&window, Pos0::ZERO, events, reads, &mut HaplotypeScratch::default())
            .expect("scores");
        let [del, snv] = [0, 1].map(|i| EventIdx::new(i).expect("event"));
        let combined = HapIdx::of_event(del).index() | HapIdx::of_event(snv).index();
        assert_eq!(best(&scores), (combined, combined));
        assert_eq!(scores.verdict.called_pair(), scores.verdict.best);
        assert_eq!(scores.verdict.copies_of(del), 2);
        assert_eq!(scores.verdict.copies_of(snv), 2);
    }

    #[test]
    fn a_deletion_past_the_window_is_not_a_haplotype() {
        let reads = vec![read_of(WINDOW, 0, 60, Strand::OT)];
        assert!(indels(&[deletion(500)], &reads).is_none());
        let scores = indels(&[deletion(500), deletion(1)], &reads).expect("the one that fits");
        assert_eq!(scores.cluster().events().len(), 1);
        assert_eq!(scores.cluster().events()[0].allele, deletion(1).into());
    }

    /// Two insertions equal under a C->T collapse are two haplotypes, and the
    /// emission separates them: reads carrying `TTAC` on the bottom strand,
    /// where no conversion turns a C into a T, pick the unconverted allele.
    #[test]
    fn the_emission_chooses_between_two_conversion_twins() {
        let a = anchor();
        let mut window = WINDOW[..=a].to_vec();
        window.extend_from_slice(b"TTAC");
        window.extend_from_slice(&WINDOW[a + 1..]);
        let reads: Vec<_> = (0..10).map(|i| read_of(&window, i * 3, 70, Strand::OB)).collect();
        let scores = indels(&[insertion("TCAC"), insertion("TTAC")], &reads).expect("scores");
        assert_eq!(best(&scores), (2, 2), "the unconverted twin");
    }

    /// A substitution is the window with one base changed, and reads carrying
    /// it on one chromosome make a het; with every read on the reference the
    /// reference pair wins.
    #[test]
    fn a_substitution_is_a_one_base_haplotype() {
        const AT: usize = 40;
        let mut alt = WINDOW.to_vec();
        alt[AT] = if WINDOW[AT] == b'A' { b'G' } else { b'A' };
        let snv = Event {
            anchor: pos0(u32::try_from(AT).expect("fits")),
            allele: Allele::Base(Base::from(alt[AT])),
        };
        let window: Vec<Base> = WINDOW.iter().map(|&b| Base::from(b)).collect();
        let reference = Haplotype::new(window.as_slice());
        let edited = apply(&snv.allele, &reference, AT).expect("inside the window");
        assert_eq!(edited.len(), reference.len());
        let changed: Vec<usize> =
            (0..edited.len()).filter(|&i| edited.bases()[i] != reference.bases()[i]).collect();
        assert_eq!(changed, [AT]);
        assert!(apply(&snv.allele, &reference, WINDOW.len()).is_none());

        let mut reads: Vec<_> = (0..6).map(|i| read_of(WINDOW, i * 4, 70, Strand::OT)).collect();
        reads.extend((0..6).map(|i| read_of(&alt, 2 + i * 4, 70, Strand::OB)));
        let scores =
            score(&window, Pos0::ZERO, [snv.clone()], reads, &mut HaplotypeScratch::default())
                .expect("scores");
        let event = EventIdx::new(0).expect("event");
        assert_eq!(
            scores.verdict.called_pair(),
            HapPair::new(HapIdx::REFERENCE, HapIdx::of_event(event))
        );
        let [p_ref, p_het, p_hom] = scores.copy_posteriors(event);
        assert!(p_het > 0.99 && p_ref < 0.01 && p_hom < 0.01, "{p_ref} {p_het} {p_hom}");

        let reads: Vec<_> = (0..8).map(|i| read_of(WINDOW, i * 4, 70, Strand::OT)).collect();
        let scores = score(&window, Pos0::ZERO, [snv], reads, &mut HaplotypeScratch::default())
            .expect("scores");
        assert_eq!(
            scores.verdict.called_pair(),
            HapPair::new(HapIdx::REFERENCE, HapIdx::REFERENCE)
        );
        assert!(!scores.verdict.margin(event).expect("scored").is_present());
    }

    /// A `C>T` that destroys a `CpG`: an OT `T` there is what methylation
    /// makes of the reference `C`, so OT reads alone barely move the margin,
    /// while the same reads on OB, where TAPS converts no `C`, call it.
    #[test]
    fn a_cpg_substitution_is_scored_by_the_emission() {
        let cg = WINDOW.windows(2).position(|w| w == b"CG").expect("a CpG");
        let mut alt = WINDOW.to_vec();
        alt[cg] = b'T';
        let snv =
            Event { anchor: pos0(u32::try_from(cg).expect("fits")), allele: Allele::Base(Base::T) };
        let window: Vec<Base> = WINDOW.iter().map(|&b| Base::from(b)).collect();
        let margin = |strand| {
            let reads: Vec<_> =
                (0..6).map(|i| read_of(&alt, cg.saturating_sub(10 + i * 3), 60, strand)).collect();
            let scores =
                score(&window, Pos0::ZERO, [snv.clone()], reads, &mut HaplotypeScratch::default())
                    .expect("scores");
            scores.verdict.margin(EventIdx::new(0).expect("event")).expect("scored").log10()
        };
        let (ot, ob) = (margin(Strand::OT), margin(Strand::OB));
        assert!(ob > 5.0, "unconverted strand: {ob}");
        assert!(ot < ob / 2.0, "a converted read is half explained by methylation: {ot} vs {ob}");
    }

    /// `bases` over the window with the base at `at` replaced by `alt`.
    fn with_base(at: usize, alt: u8) -> Vec<u8> {
        let mut edited = WINDOW.to_vec();
        edited[at] = alt;
        edited
    }

    /// A read of `haplotype` around `at` showing `shown` there, at Q30, its
    /// own fragment.
    fn read_showing(
        haplotype: &[u8],
        at: usize,
        shown: u8,
        i: usize,
        strand: Strand,
    ) -> HaplotypeFragment {
        let mut bases = haplotype.to_vec();
        bases[at] = shown;
        let fragment = 1000 + u64::try_from(i).expect("fits");
        let mut read = read_of(&bases, at - 20 + i % 10, 50, strand);
        read.fragment = FragmentId::new(fragment);
        read
    }

    /// The substitution of `alt` at `at` scored over `reads`, with the
    /// divergent `CpG`s profiled or at one half.
    fn snv(at: usize, alt: u8, reads: &[HaplotypeFragment], levels: CpgLevels) -> HaplotypeScores {
        snv_over(WINDOW, at, alt, reads, levels)
    }

    /// [`snv`] in `window`.
    fn snv_over(
        window: &[u8],
        at: usize,
        alt: u8,
        reads: &[HaplotypeFragment],
        levels: CpgLevels,
    ) -> HaplotypeScores {
        prepared(window, vec![substitution(at, alt)], reads, levels)
            .align(&mut HaplotypeScratch::default())
            .expect("scores")
    }

    /// The substitution of `alt` at `at`.
    fn substitution(at: usize, alt: u8) -> Event {
        Event {
            anchor: pos0(u32::try_from(at).expect("fits")),
            allele: Allele::Base(Base::from(alt)),
        }
    }

    /// `events` in `window` over `reads`, ready for the kernel.
    fn prepared(
        window: &[u8],
        events: Vec<Event>,
        reads: &[HaplotypeFragment],
        levels: CpgLevels,
    ) -> Prepared {
        let efficiency = VariantCallingParams::default().conversion_efficiency;
        prepared_converting(window, events, reads, levels, efficiency)
    }

    /// [`prepared`] with TAPS converting a methylated `C` at `efficiency`.
    fn prepared_converting(
        window: &[u8],
        events: Vec<Event>,
        reads: &[HaplotypeFragment],
        levels: CpgLevels,
        efficiency: Probability,
    ) -> Prepared {
        let window: Vec<Base> = window.iter().map(|&b| Base::from(b)).collect();
        let params =
            VariantCallingParams { conversion_efficiency: efficiency, ..Default::default() };
        let conversion = params.conversion_model();
        prepare_with(&window, Pos0::ZERO, events, reads.to_vec(), conversion, levels)
            .expect("prepared")
    }

    /// `log10` of how much likelier the reads are under the homozygote of the
    /// pair's carrier than under the het.
    fn hom_over_het(scores: &HaplotypeScores, hom: HapIdx) -> f64 {
        let het = HapPair::new(HapIdx::REFERENCE, HapIdx::of_event(EventIdx::new(0).expect("e")));
        let under = |pair| -> f64 {
            scores.reads.iter().map(|read| read.log10_under(scores.cluster(), pair)).sum()
        };
        under(HapPair::new(hom, hom)) - under(het)
    }

    /// A `T` before a `G` in the window, not after a `C`.
    fn tg() -> usize {
        (30..WINDOW.len() - 1)
            .find(|&i| WINDOW[i] == b'T' && WINDOW[i + 1] == b'G' && WINDOW[i - 1] != b'C')
            .expect("a TG")
    }

    /// A homozygous `T>C` making a de-novo `CpG` that is 90 % methylated: on
    /// OT nine of ten reads show the converted `T`, which the reference
    /// explains for free, and a few OB reads show the `C`. At one half every
    /// converted read costs the homozygote 0.3 log10 and the het a third of
    /// that, so the het wins; the level profiled over both chromosomes makes
    /// the converted reads nearly free and the homozygote wins.
    #[test]
    fn a_methylated_hom_alt_denovo_cpg_is_homozygous() {
        let at = tg();
        let alt = with_base(at, b'C');
        let mut reads: Vec<_> = (0..10)
            .map(|i| read_showing(&alt, at, if i < 9 { b'T' } else { b'C' }, i, Strand::OT))
            .collect();
        reads.extend((10..13).map(|i| read_showing(&alt, at, b'C', i, Strand::OB)));
        let hom = HapIdx::of_event(EventIdx::new(0).expect("event"));
        let profiled = snv(at, b'C', &reads, CpgLevels::Profiled);
        let uniform = snv(at, b'C', &reads, CpgLevels::Uniform);
        assert_eq!(profiled.verdict.best, HapPair::new(hom, hom));
        assert_eq!(uniform.verdict.best, HapPair::new(HapIdx::REFERENCE, hom));
        let (p, u) = (hom_over_het(&profiled, hom), hom_over_het(&uniform, hom));
        assert!(p > 0.5 && u < 0.0, "profiled {p}, uniform {u}");

        // With ten OB reads both call the homozygote, the profile by more.
        reads.extend((13..20).map(|i| read_showing(&alt, at, b'C', i, Strand::OB)));
        let (p, u) = (
            hom_over_het(&snv(at, b'C', &reads, CpgLevels::Profiled), hom),
            hom_over_het(&snv(at, b'C', &reads, CpgLevels::Uniform), hom),
        );
        assert!(p > u + 1.0 && u > 0.0, "profiled {p}, uniform {u}");
    }

    /// An unmethylated het `T>C`: the alt's OT reads show the `C`, so the
    /// profile has nothing to explain away.
    #[test]
    fn an_unmethylated_denovo_het_stays_het() {
        let at = tg();
        let alt = with_base(at, b'C');
        let mut reads = Vec::new();
        for (i, strand) in (0..20).zip([Strand::OT, Strand::OB].into_iter().flat_map(|s| [s; 10])) {
            let (haplotype, shown) =
                if i % 2 == 0 { (WINDOW, b'T') } else { (alt.as_slice(), b'C') };
            reads.push(read_showing(haplotype, at, shown, i, strand));
        }
        let het = HapPair::new(HapIdx::REFERENCE, HapIdx::of_event(EventIdx::new(0).expect("e")));
        for levels in [CpgLevels::Profiled, CpgLevels::Uniform] {
            assert_eq!(snv(at, b'C', &reads, levels).verdict.called_pair(), het, "{levels:?}");
        }
    }

    /// A `C>T` destroying a reference `CpG` that is 90 % methylated, on a
    /// homozygous reference: the mirror of the de-novo case.
    #[test]
    fn a_methylated_reference_cpg_is_homozygous_reference() {
        let cg = (30..WINDOW.len() - 1)
            .find(|&i| WINDOW[i] == b'C' && WINDOW[i + 1] == b'G')
            .expect("a CpG");
        let mut reads: Vec<_> = (0..10)
            .map(|i| read_showing(WINDOW, cg, if i < 9 { b'T' } else { b'C' }, i, Strand::OT))
            .collect();
        reads.extend((10..13).map(|i| read_showing(WINDOW, cg, b'C', i, Strand::OB)));
        let reference = HapPair::new(HapIdx::REFERENCE, HapIdx::REFERENCE);
        assert_eq!(snv(cg, b'T', &reads, CpgLevels::Profiled).verdict.best, reference);
        let uniform = snv(cg, b'T', &reads, CpgLevels::Uniform).verdict.best;
        assert_ne!(uniform, reference, "at one half the converted reads make a het");
    }

    /// A de-novo `CpG` made from a `T` leaves the partner the converted base,
    /// one made from an `A` neither, and a `C` whose `G` is destroyed keeps
    /// the unconverted base.
    #[test]
    fn the_partner_is_what_the_haplotypes_without_the_cpg_read() {
        let hap = |bases: &[u8]| Haplotype::from_ascii(bases);
        let counts = |role| Conversions::at(&[], 1, role).expect("a CpG role");
        let partner = |reference: &[u8], alt: &[u8], q, role| {
            let (reference, alt) = (hap(reference), hap(alt));
            Partner::at(&[reference.clone(), alt], &reference, q, role, &counts(role))
        };
        assert_eq!(partner(b"ATGA", b"ACGA", 1, CpgRole::TopC), Partner::Converted);
        assert_eq!(partner(b"AAGA", b"ACGA", 1, CpgRole::TopC), Partner::Other);
        assert_eq!(partner(b"ACGA", b"ACTA", 1, CpgRole::TopC), Partner::Unconverted);
        assert_eq!(partner(b"ACAA", b"ACGA", 2, CpgRole::BottomG), Partner::Converted);
        assert_eq!(partner(b"ACGA", b"ATGA", 2, CpgRole::BottomG), Partner::Unconverted);
    }

    /// At the end of the window's T run, a `G>T` and the pair of an inserted
    /// `T` before the run and the deleted `G` spell one sequence. Hom-alt
    /// reads are two copies of the substitution, decisively; with both
    /// spellings scored every pair over them would tie.
    #[test]
    fn a_respelled_substitution_is_one_haplotype() {
        let g = WINDOW.windows(14).position(|w| w == b"TTTTTTTTTTTTTG").expect("the run") + 13;
        let mut alt = WINDOW.to_vec();
        alt[g] = b'T';
        let window: Vec<Base> = WINDOW.iter().map(|&b| Base::from(b)).collect();
        let at = |anchor: usize, allele: Allele| Event {
            anchor: pos0(u32::try_from(anchor).expect("fits")),
            allele,
        };
        let events = [
            at(g, Allele::Base(Base::T)),
            at(anchor(), insertion("T").into()),
            at(g - 1, IndelAllele::Deletion([Base::G].into_iter().collect()).into()),
        ];
        let mut reads: Vec<_> =
            (0..10).map(|i| read_of(&alt, 20 + i * 3, 60, Strand::OT)).collect();
        reads.extend((0..10).map(|i| read_of(&alt, 21 + i * 3, 60, Strand::OB)));
        let scores = score(&window, Pos0::ZERO, events, reads, &mut HaplotypeScratch::default())
            .expect("scores");
        let snv = EventIdx::new(0).expect("event");
        let verdict = &scores.verdict;
        assert_eq!(verdict.copies_of(snv), 2);
        let gl = verdict
            .genotype_likelihoods(&[snv], |event| verdict.is_called(event))
            .expect("likelihoods");
        assert!(*gl.quality(ALT, ALT) > 30.0, "{:?}", gl.quality(ALT, ALT));
        assert!(scores.verdict.margin(snv).expect("scored").is_present());
        assert_eq!(scores.cluster().haplotypes().len(), 5, "{:?}", scores.cluster().haplotypes());
    }

    #[test]
    fn the_levels_take_out_what_the_partner_can_produce() {
        let counts = Conversions {
            converted: 9.0,
            unconverted: 1.0,
            converted_base: Base::T,
            unconverted_base: Base::C,
        };
        let close = |a: f64, b: f64| (a - b).abs() < 1e-12;
        assert!(close(counts.doubled(), 10.0 / 12.0));
        assert!(close(counts.alone(Partner::Converted), 5.0 / 7.0));
        assert!(close(counts.alone(Partner::Unconverted), 6.0 / 7.0));
        assert!(close(counts.alone(Partner::Other), 10.0 / 12.0));
        let all_unconverted = Conversions { converted: 0.0, unconverted: 10.0, ..counts };
        assert!(close(all_unconverted.alone(Partner::Converted), 1.0 / 7.0));
    }

    fn complement(base: u8) -> u8 {
        match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        }
    }

    fn reverse_complement(bases: &[u8]) -> Vec<u8> {
        bases.iter().rev().map(|&base| complement(base)).collect()
    }

    /// The strands [`confounded_strands`] finds for the substitution of
    /// `alt` at `at` in `window`, at conversion `efficiency`.
    fn confounded_at(window: &[u8], at: usize, alt: u8, efficiency: Probability) -> ByStrand<bool> {
        confounded_converting(window, vec![substitution(at, alt)], efficiency)[0]
    }

    /// The strands [`confounded_strands`] finds for each of `events` in
    /// `window`, in cluster order.
    fn confounded_of(window: &[u8], events: Vec<Event>) -> Vec<ByStrand<bool>> {
        let efficiency = VariantCallingParams::default().conversion_efficiency;
        confounded_converting(window, events, efficiency)
    }

    fn confounded_converting(
        window: &[u8],
        events: Vec<Event>,
        efficiency: Probability,
    ) -> Vec<ByStrand<bool>> {
        let n = events.len();
        let read = read_of(window, 0, window.len(), Strand::OT);
        let prepared = prepared_converting(window, events, &[read], CpgLevels::Uniform, efficiency);
        prepared.cluster.confounded[..n].to_vec()
    }

    /// `(ot, ob)` of each of `strands`.
    fn pairs(strands: &[ByStrand<bool>]) -> Vec<(bool, bool)> {
        strands.iter().map(|by| (by.ot, by.ob)).collect()
    }

    /// Both bases of a reference `CpG` changed, `C>T` and `G>A`: OT confuses
    /// the `C>T` (a methylated `C` reads as its `T`), OB the `G>A`.
    #[test]
    fn both_bases_of_a_cpg_changed_are_each_confounded_on_their_converting_strand() {
        let cg = cg();
        let found = confounded_of(WINDOW, vec![substitution(cg, b'T'), substitution(cg + 1, b'A')]);
        assert_eq!(pairs(&found), [(true, false), (false, true)]);
    }

    /// `T>C` and `A>G` side by side make a `CpG` only together: on OT the
    /// haplotype with both reads its methylated `C` as the one with the `G`
    /// alone, on OB its methylated `G` as the one with the `C` alone.
    #[test]
    fn two_substitutions_making_a_cpg_together_are_each_confounded() {
        let ta = (30..WINDOW.len() - 1)
            .find(|&i| WINDOW[i] == b'T' && WINDOW[i + 1] == b'A' && WINDOW[i - 1] != b'C')
            .expect("a TA");
        let found = confounded_of(WINDOW, vec![substitution(ta, b'C'), substitution(ta + 1, b'G')]);
        assert_eq!(pairs(&found), [(true, false), (false, true)]);
    }

    /// Two alts at an `A` before a `G`, `A>T` and `A>C`: the `A>C` makes a
    /// `CpG` whose methylated `C` OT reads as the `T`, so a rival allele at
    /// the site confounds each of them on OT, though neither turns the
    /// reference into its alt.
    #[test]
    fn a_rival_allele_at_the_site_confounds_an_event() {
        let ag = (30..WINDOW.len() - 1)
            .find(|&i| WINDOW[i] == b'A' && WINDOW[i + 1] == b'G')
            .expect("an AG");
        let found = confounded_of(WINDOW, vec![substitution(ag, b'T'), substitution(ag, b'C')]);
        assert_eq!(pairs(&found), [(true, false), (true, false)]);
    }

    /// A `C>T` at a reference `CpG` clustered with a deletion: no strand is
    /// confounded, and OT reads count for the allele they show.
    #[test]
    fn a_cluster_with_an_indel_confounds_no_strand() {
        let cg = cg();
        let anchor = cg + 3;
        let deleted =
            IndelAllele::Deletion(std::iter::once(Base::from(WINDOW[anchor + 1])).collect());
        let events = vec![
            substitution(cg, b'T'),
            Event { anchor: pos0(u32::try_from(anchor).expect("fits")), allele: deleted.into() },
        ];
        let alt = with_base(cg, b'T');
        let mut reads = Vec::new();
        for (i, (haplotype, shown, strand)) in [
            (WINDOW, b'C', Strand::OT),
            (WINDOW, b'C', Strand::OT),
            (WINDOW, b'C', Strand::OT),
            (WINDOW, b'C', Strand::OB),
            (WINDOW, b'C', Strand::OB),
            (alt.as_slice(), b'T', Strand::OB),
            (alt.as_slice(), b'T', Strand::OB),
        ]
        .into_iter()
        .enumerate()
        {
            reads.push(read_showing(haplotype, cg, shown, i, strand));
        }
        let prepared = prepared(WINDOW, events, &reads, CpgLevels::Profiled);
        assert_eq!(pairs(&prepared.cluster.confounded), [(false, false); MAX_EVENTS]);
        let scores = prepared.align(&mut HaplotypeScratch::default()).expect("scores");
        let event = EventIdx::new(0).expect("event");
        assert_eq!(scores.reads_over(&[event]), RecordReads { ad: [5, 2].into(), depth: 7 });
    }

    /// A substitution leaves a strand unable to tell it apart exactly where
    /// TAPS can turn one allele into the other: a `C` and a `T` before a `G`
    /// on OT, a `G` and an `A` after a `C` on OB, and only where TAPS
    /// converts methylated bases at all. Its strand mirror swaps the two.
    #[hegel::test]
    fn a_strand_is_confounded_where_taps_turns_one_allele_into_the_other(tc: hegel::TestCase) {
        use hegel::generators as gs;
        const ACGT: [u8; 4] = *b"ACGT";
        let converts = tc.draw(gs::booleans());
        let efficiency = if converts {
            VariantCallingParams::default().conversion_efficiency
        } else {
            Probability::ZERO
        };
        let len = tc.draw(gs::integers::<usize>().min_value(3).max_value(12));
        let window: Vec<u8> =
            (0..len).map(|_| tc.draw(gs::sampled_from(ACGT.as_slice()))).collect();
        // Off the window's edges, where a neighbour is missing.
        let at = tc.draw(gs::integers::<usize>().min_value(1).max_value(len - 2));
        let reference = window[at];
        let alt = ACGT
            .into_iter()
            .filter(|&b| b != reference)
            .nth(tc.draw(gs::integers::<usize>().max_value(2)))
            .expect("three other bases");
        let alleles = |x, y| (reference, alt) == (x, y) || (reference, alt) == (y, x);
        let expected = (
            converts && alleles(b'C', b'T') && window[at + 1] == b'G',
            converts && alleles(b'G', b'A') && window[at - 1] == b'C',
        );
        let found = confounded_at(&window, at, alt, efficiency);
        assert_eq!((found.ot, found.ob), expected, "{:?}", String::from_utf8_lossy(&window));
        let mirrored =
            confounded_at(&reverse_complement(&window), len - 1 - at, complement(alt), efficiency);
        assert_eq!((mirrored.ob, mirrored.ot), expected);
    }

    /// A read of `haplotype` from `start`, 50 long, at Q30, as fragment `id`.
    fn fragment_from(haplotype: &[u8], start: usize, strand: Strand, id: u64) -> HaplotypeFragment {
        fragment_of([mate_of(haplotype, start, 50, strand)], id)
    }

    /// The first `CpG` past the window's first thirty bases.
    fn cg() -> usize {
        (30..WINDOW.len() - 1).find(|&i| WINDOW[i] == b'C' && WINDOW[i + 1] == b'G').expect("a CpG")
    }

    /// At a `C>T` in a reference `CpG`, OT reads a methylated reference
    /// fragment as the alt, so its reads count in neither `AD` nor `DP`; OB
    /// reads count for the allele they show. The strand mirror, a `G>A` read
    /// with the strands swapped, counts the same.
    #[hegel::test(test_cases = crate::pinned::cases(100))]
    fn a_cpg_c_to_t_counts_the_reads_of_the_unconverted_strand(tc: hegel::TestCase) {
        use hegel::generators as gs;
        let cg = cg();
        // Strand, whether the fragment carries the alt, and its bases at the
        // `C` and the `G`.
        let classes = [
            (Strand::OT, false, b'C', b'G'),
            (Strand::OT, false, b'T', b'G'),
            (Strand::OT, true, b'T', b'G'),
            (Strand::OB, false, b'C', b'G'),
            (Strand::OB, false, b'C', b'A'),
            (Strand::OB, true, b'T', b'G'),
        ];
        let counts = classes.map(|_| tc.draw(gs::integers::<u32>().max_value(4)));
        tc.assume(counts.iter().sum::<u32>() > 0);
        let start = cg - 20;
        let mirrored_start = WINDOW.len() - start - 50;
        let mut reads = Vec::new();
        let mut mirrored = Vec::new();
        for (&(strand, _, at_c, at_g), &n) in classes.iter().zip(&counts) {
            let mut shown = WINDOW.to_vec();
            shown[cg] = at_c;
            shown[cg + 1] = at_g;
            let other = match strand {
                Strand::OT => Strand::OB,
                Strand::OB => Strand::OT,
            };
            for _ in 0..n {
                let id = u64::try_from(reads.len()).expect("fits") + 1;
                reads.push(fragment_from(&shown, start, strand, id));
                mirrored.push(fragment_from(
                    &reverse_complement(&shown),
                    mirrored_start,
                    other,
                    id,
                ));
            }
        }
        let ob = |alt: bool| -> u32 {
            classes
                .iter()
                .zip(&counts)
                .filter(|((strand, carries, ..), _)| *strand == Strand::OB && *carries == alt)
                .map(|(_, &n)| n)
                .sum()
        };
        let event = EventIdx::new(0).expect("event");
        let counted = snv(cg, b'T', &reads, CpgLevels::Profiled).reads_over(&[event]);
        let expected =
            RecordReads { ad: [ob(false), ob(true)].into(), depth: ob(false) + ob(true) };
        assert_eq!(counted, expected);
        let mirror = reverse_complement(WINDOW);
        let at = mirror.len() - 1 - cg;
        let mirror_counted =
            snv_over(&mirror, at, b'A', &mirrored, CpgLevels::Profiled).reads_over(&[event]);
        assert_eq!(mirror_counted, expected);
    }

    /// Where TAPS converts no methylated `C`, a `C>T` in a reference `CpG`
    /// confounds no strand: both strands' reads count for the allele they
    /// show, and so do the strand mirror's at a `G>A`.
    #[hegel::test(test_cases = crate::pinned::cases(100))]
    fn without_conversion_a_cpg_c_to_t_counts_the_reads_of_both_strands(tc: hegel::TestCase) {
        use hegel::generators as gs;
        let cg = cg();
        // Strand and whether the fragment carries the alt.
        let classes =
            [(Strand::OT, false), (Strand::OT, true), (Strand::OB, false), (Strand::OB, true)];
        let counts = classes.map(|_| tc.draw(gs::integers::<u32>().max_value(4)));
        let start = cg - 20;
        let mirrored_start = WINDOW.len() - start - 50;
        let mut reads = Vec::new();
        let mut mirrored = Vec::new();
        for (&(strand, carries), &n) in classes.iter().zip(&counts) {
            let shown = if carries { with_base(cg, b'T') } else { WINDOW.to_vec() };
            let other = match strand {
                Strand::OT => Strand::OB,
                Strand::OB => Strand::OT,
            };
            for _ in 0..n {
                let id = u64::try_from(reads.len()).expect("fits") + 1;
                reads.push(fragment_from(&shown, start, strand, id));
                mirrored.push(fragment_from(
                    &reverse_complement(&shown),
                    mirrored_start,
                    other,
                    id,
                ));
            }
        }
        // A reference fragment, so that there is always a read to score.
        reads.push(fragment_from(WINDOW, start, Strand::OB, 1000));
        mirrored.push(fragment_from(&reverse_complement(WINDOW), mirrored_start, Strand::OT, 1000));
        let carrying = |alt: bool| -> u32 {
            classes.iter().zip(&counts).filter(|((_, c), _)| *c == alt).map(|(_, &n)| n).sum()
        };
        let expected = RecordReads {
            ad: [carrying(false) + 1, carrying(true)].into(),
            depth: carrying(false) + carrying(true) + 1,
        };
        let event = EventIdx::new(0).expect("event");
        let count = |window: &[u8], at: usize, alt: u8, reads: &[HaplotypeFragment]| {
            let events = vec![substitution(at, alt)];
            prepared_converting(window, events, reads, CpgLevels::Profiled, Probability::ZERO)
                .align(&mut HaplotypeScratch::default())
                .expect("scores")
                .reads_over(&[event])
        };
        assert_eq!(count(WINDOW, cg, b'T', &reads), expected);
        let mirror = reverse_complement(WINDOW);
        assert_eq!(count(&mirror, mirror.len() - 1 - cg, b'A', &mirrored), expected);
    }

    /// A `T>C` that makes a `CpG`: OT reads a methylated alt fragment as the
    /// reference, so OT reads count nowhere and OB reads for what they show.
    #[test]
    fn a_denovo_cpg_counts_the_reads_of_the_unconverted_strand() {
        let at = tg();
        let alt = with_base(at, b'C');
        let mut reads = Vec::new();
        for (i, (haplotype, shown, strand)) in [
            (WINDOW, b'T', Strand::OT),
            (WINDOW, b'T', Strand::OT),
            (alt.as_slice(), b'C', Strand::OT),
            (alt.as_slice(), b'T', Strand::OT),
            (alt.as_slice(), b'T', Strand::OT),
            (WINDOW, b'T', Strand::OB),
            (WINDOW, b'T', Strand::OB),
            (alt.as_slice(), b'C', Strand::OB),
            (alt.as_slice(), b'C', Strand::OB),
            (alt.as_slice(), b'C', Strand::OB),
        ]
        .into_iter()
        .enumerate()
        {
            reads.push(read_showing(haplotype, at, shown, i, strand));
        }
        let event = EventIdx::new(0).expect("event");
        let counted = snv(at, b'C', &reads, CpgLevels::Profiled).reads_over(&[event]);
        assert_eq!(counted, RecordReads { ad: [2, 3].into(), depth: 5 });
    }

    /// An `A>T` changes no `CpG`, so every read counts for the allele it
    /// shows, on either strand.
    #[test]
    fn a_substitution_away_from_cpgs_counts_the_reads_of_both_strands() {
        let at = (30..WINDOW.len() - 30).find(|&i| WINDOW[i] == b'A').expect("an A");
        let alt = with_base(at, b'T');
        let mut reads = Vec::new();
        for (i, (haplotype, shown, strand)) in [
            (WINDOW, b'A', Strand::OT),
            (WINDOW, b'A', Strand::OB),
            (WINDOW, b'A', Strand::OB),
            (alt.as_slice(), b'T', Strand::OT),
            (alt.as_slice(), b'T', Strand::OT),
            (alt.as_slice(), b'T', Strand::OT),
            (alt.as_slice(), b'T', Strand::OB),
        ]
        .into_iter()
        .enumerate()
        {
            reads.push(read_showing(haplotype, at, shown, i, strand));
        }
        let event = EventIdx::new(0).expect("event");
        let scores = snv(at, b'T', &reads, CpgLevels::Profiled);
        assert_eq!(scores.reads_over(&[event]), RecordReads { ad: [3, 4].into(), depth: 7 });
    }

    /// A score buffer that is not one score per read and haplotype has lost
    /// track of which read is which, so it gives no scores.
    #[test]
    fn a_short_score_buffer_gives_no_scores() {
        let scores = [Log10Likelihood::new(-1.0); 3];
        let reads = [read_of(WINDOW, 0, 60, Strand::OT), read_of(WINDOW, 3, 60, Strand::OT)];
        let slots = [HapIdx::REFERENCE, HapIdx::of_event(EventIdx::new(0).expect("event"))]
            .map(|hap| (hap, Levels::Shared));
        assert!(rows(&scores, &slots, &reads).is_none());
        assert_eq!(rows(&[scores[0]; 4], &slots, &reads).map(|r| r.len()), Some(2));
    }

    /// Two mates anywhere on the window, each copied off the reference or
    /// the deletion haplotype, on either strand, scored against an indel.
    #[derive(Debug)]
    struct TwoMates {
        mates: [HaplotypeRead; 2],
        allele: IndelAllele,
    }

    #[hegel::composite]
    fn two_mates(tc: &hegel::TestCase) -> TwoMates {
        use hegel::generators as gs;
        let alt = alt_window(1);
        let mate = || {
            let haplotype: &[u8] = if tc.draw(gs::booleans()) { WINDOW } else { &alt };
            let start = tc.draw(gs::integers::<usize>().max_value(haplotype.len() - 1));
            let len = tc.draw(gs::integers::<usize>().min_value(1).max_value(90));
            let strand = tc.draw(gs::sampled_from([Strand::OT, Strand::OB].as_slice()));
            mate_of(haplotype, start, len, strand)
        };
        let mates = [mate(), mate()];
        let allele = tc.draw(gs::sampled_from(
            [deletion(1), deletion(2), insertion("T"), insertion("TT")].as_slice(),
        ));
        TwoMates { mates, allele }
    }

    /// A fragment of two mates scores the sum of the two scored apart, under
    /// every haplotype; a mate no haplotype explains adds nothing, and with
    /// neither left the fragment has no row.
    #[hegel::test(test_cases = crate::pinned::cases(1000))]
    fn a_fragment_scores_the_sum_of_its_mates_apart(tc: hegel::TestCase) {
        let TwoMates { mates: [a, b], allele } = tc.draw(two_mates());
        let apart = [fragment_of([a.clone()], 1), fragment_of([b.clone()], 2)];
        let apart = indels(std::slice::from_ref(&allele), &apart).expect("scores");
        let together = indels(&[allele], &[fragment_of([a, b], 3)]).expect("scores");
        let haplotypes = [HapIdx::REFERENCE, HapIdx::of_event(EventIdx::new(0).expect("event"))];
        let expected: Option<Vec<f32>> = (!apart.reads.is_empty()).then(|| {
            haplotypes
                .iter()
                .map(|&hap| apart.reads.iter().map(|r| r.log10_alone(hap)).sum())
                .collect()
        });
        let scored: Option<Vec<f32>> = together
            .reads
            .first()
            .map(|r| haplotypes.iter().map(|&hap| r.log10_alone(hap)).collect());
        assert_eq!(scored, expected);
    }
}
