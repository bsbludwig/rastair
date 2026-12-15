//! A cluster scored by the pair-HMM, and its scores handed to its columns.
//!
//! [`score_cluster`] scores a cluster once through the sub-segment's
//! [`ClusterContext`], over the reads `records_overlapping` returns: for an
//! indel cluster over its events ([`events_reach`]), for an SNV cluster over
//! its first to last column. The engine's store stays valid until it is
//! reclaimed. Every column of a cluster shares its `Arc<HaplotypeScores>`.
//!
//! - [`WindowMask`]: positions of the sub-segment's kept columns with at least
//!   `MIN_READS` reads of a base TAPS cannot explain are `Base::Unknown` in the
//!   haplotype window, which compair matches to any base. A `T` over a `C`
//!   counts only on OB and an `A` over a `G` only on OT, so methylation never
//!   masks. Without it a nearby SNV absent from every haplotype is charged to
//!   the reads carrying it, and a stray indel allele that absorbs the mismatch
//!   gets the credit.
//! - The reads are not the column's counted ones: both mates of a pair over
//!   the cluster as one [`HaplotypeFragment`], as seqair's
//!   `RecordStore::register_mate` relates them in read space
//!   ([`PlacedRead::pair`]):
//!
//!   | registration | scored as |
//!   |---|---|
//!   | `Registered` | one read joined at the registered offset, adapter left out |
//!   | `Apart` | two reads of one fragment |
//!   | any other | the mate covering more of the focus, else the one reaching further; two reads if they share no base |
//!
//!   The focus is the span of the cluster's events widened over their tandem
//!   tracts ([`event_span`]), found on the reference before any read is
//!   placed, so that it does not depend on which reads the cluster's columns
//!   reach. Inside a tract the mate reaching further can start in it while
//!   its mate spans it, and only the spanning mate tells one tract length
//!   from another.
//!
//!   A joined read ([`Joined`]) is the forward mate's scored bases and then the
//!   reverse mate's past them, so the molecule is scored once and a tract that
//!   a mate's end falls in is counted whole, which two reads with free ends
//!   cannot do. A joined read longer than either mate goes to the kernel as two
//!   rows ([`PlacedRead::haplotype_rows`]), cut at the overlap's edge further
//!   from the cluster's events: on the GPU a launch takes as long as its
//!   longest row, and on chr12 at 26x uncut joined rows took 55 % more GPU time
//!   for 6 % more cells. A base both mates read takes [`joined_base`]'s
//!   quality: agreeing mates add their evidence up to the agreed-error bound,
//!   Q38, disagreeing ones keep the odds between them. Registration takes the
//!   offset whose bases score best, at least 12 (agreements less three per
//!   disagreement), when no other offset stands beside it: a rival scoring 8 or
//!   more, an offset the alignments imply, or a tandem copy of up to 64 bases
//!   at the overlap, each dismissed only when the reads hold at least 12 more
//!   evidence for the best over the positions both pair. Inside a repeat whose
//!   flanks the overlap does not reach a copy more or fewer fits as well, and a
//!   join would invent the tract's length. A best offset under which a mate's
//!   aligned bases read at least 12 past the other's 5' end makes the pair
//!   `Outward`. Adapter is what lies past the other mate's 5' end
//!   (`Registration::template`); a reverse mate whose 5' end a pipeline trimmed
//!   before alignment makes the forward mate's genomic bases past it look like
//!   adapter, and they are left out. The kernel places the joined read from the
//!   forward mate's first scored base; the CpG profile reads each of its bases
//!   where a mate's alignment puts it ([`pair_hmm::Placement`]), none where the
//!   two mates' alignments put different bases, so an indel either mate's CIGAR
//!   spells moves no base. A base a mate aligned without the molecule's indel
//!   is misplaced as that alignment misplaces it. A pair whose scored bases
//!   leave a gap on the segment (each mate's clips run off it) is its further
//!   mate. `--keep-overlapping-reads` scores both mates whole instead, as the
//!   columns then count them. Mates guessed onto different strands cannot share
//!   one haplotype's score; the mate reaching further stands for such a
//!   fragment.
//! - Reads: MAPQ at least the column minimum, a known strand, soft clips
//!   included where the segment's reference reaches them, from the store
//!   seqair loaded under `--max-coverage`, with no further thinning. A mate
//!   that does not reach the cluster is not in its fragment.
//! - `RASTAIR_LOG=rastair::call::pileup::from_seqair=debug` logs, after each
//!   sub-segment, the run's pairs at clusters by outcome ([`PairCounts`]: a
//!   pair counts once per cluster it reaches), split by whether a mate has an
//!   indel in its CIGAR, and the joined rows no haplotype explained
//!   (`pair_hmm::take_unexplained_joined_rows`), split the same way: such a
//!   fragment is dropped from the cluster, not scored as its further mate.
//!   Lines come from every worker: take the largest value of each field.
//! - [`recounted_support`] scores an allele under its floor alone, on the
//!   same reads and with the same alignment, before its cluster is formed
//!   (`candidates` says when); its pair counts are not logged.

use super::{ClusterPass, ColumnScratch, UnderFloor, gpu};
use crate::call::pileup::indels::{IndelAllele, Scored};
use crate::{
    call::{
        pair_hmm::{
            self, Event, EventIdx, HaplotypeFragment, HaplotypeRead, HaplotypeScores, MAX_EVENTS,
            MAX_MATES, MateIndels, Placement, Prepared,
        },
        phasing::FragmentId,
        process::PileupMappingParams,
    },
    metrics::PileupMetrics,
    sequence::{RastairReadExtras, Segment},
    utils::MappingQualityExt,
    vcf::CpgSide,
};
use compair::Read;
use rustc_hash::{FxHashMap, FxHashSet};
use seqair::bam::{
    MateRegistration, RecordIdx, RecordRef, Registration, RegistrationParams, UnpairedReason,
    record_store::RecordStore,
};
use seqair_types::{Base, BaseQuality, IupacBase, MappingQuality, Offset, Pos0, SmallVec, Strand};
use std::{
    cell::RefCell,
    cmp::Ordering,
    collections::hash_map::Entry,
    ops::{Range, RangeInclusive},
    sync::{
        Arc,
        atomic::{AtomicU64, Ordering::Relaxed},
    },
};
use tracing::{debug, trace, warn};

/// Score `events` of a cluster of neighbouring columns (`indices` into
/// `pileups`) together, against the reads `spanning` the cluster, and give
/// each column its records. One set of haplotypes for the cluster: a column's
/// allele that is only the aligner's other spelling of a neighbour's event
/// then loses to that event's haplotype instead of collecting its reads.
pub(crate) fn score_cluster(
    pileups: &mut [PileupMetrics],
    indices: &[usize],
    events: SmallVec<Event, MAX_EVENTS>,
    pass: ClusterPass,
    spanning: impl Iterator<Item = RecordIdx>,
    context: &ClusterContext<'_>,
    scratch: &mut ColumnScratch,
) {
    let prepared = prepare_cluster(context, spanning, events, &mut scratch.pairs);
    let prepared = match (prepared, gpu::batch(&mut scratch.gpu, context.params.gpu)) {
        (Some(prepared), Some(batch)) => {
            match batch.push(indices, pass, prepared, pileups, &mut scratch.haplotypes) {
                None => return,
                unqueued => unqueued,
            }
        }
        (prepared, _) => prepared,
    };
    let scores = prepared.and_then(|prepared| prepared.align(&mut scratch.haplotypes));
    assign_scores(pileups, indices, pass, scores);
}

/// Scores the clusters [`score_cluster`] queued for the GPU; without a
/// GPU, nothing is queued. `pileups` must be the slice the clusters were
/// queued against. Reports the pairs' outcomes so far.
pub(crate) fn flush_clusters(pileups: &mut [PileupMetrics], scratch: &mut ColumnScratch) {
    if let Some(batch) = scratch.gpu.as_mut() {
        batch.flush(pileups, &mut scratch.haplotypes);
    }
    scratch.pairs.report();
}

pub(super) fn assign_scores(
    pileups: &mut [PileupMetrics],
    indices: &[usize],
    pass: ClusterPass,
    scores: Option<HaplotypeScores>,
) {
    let scores = scores.map(Arc::new);
    for &index in indices {
        let Some(column) = pileups.get_mut(index) else { continue };
        let pos = column.pos;
        match pass {
            ClusterPass::Indels => {
                if let Some(indels) = column.indel_data.as_deref_mut() {
                    indels.scored = scores
                        .as_ref()
                        .filter(|scores| scores.indel_events_at(pos).next().is_some())
                        .map(|scores| Scored::new(Arc::clone(scores), pos));
                }
            }
            ClusterPass::Snvs => {
                if let Some(scores) =
                    scores.as_ref().filter(|s| s.base_events_at(pos).next().is_some())
                {
                    column.snv_scores = Some(Arc::clone(scores));
                }
            }
        }
    }
}

/// What every cluster of one sub-segment is scored against.
pub(crate) struct ClusterContext<'a> {
    pub(super) store: &'a RecordStore<RastairReadExtras>,
    pub(super) segment: &'a Segment,
    pub(super) params: &'a PileupMappingParams,
    pub(super) mask: WindowMask,
    pub(super) rows: RefCell<BuiltRows>,
}

impl<'a> ClusterContext<'a> {
    /// `columns` are the sub-segment's drafted columns, which the mask is built from.
    pub(crate) fn new(
        store: &'a RecordStore<RastairReadExtras>,
        segment: &'a Segment,
        params: &'a PileupMappingParams,
        columns: &[PileupMetrics],
    ) -> Self {
        let mask = WindowMask::new(columns);
        Self { store, segment, params, mask, rows: RefCell::default() }
    }
}

/// The kernel rows the sub-segment's clusters built, with where each read
/// ends. A read spans every cluster over it, and where clusters sit every
/// few bases, building its gap model for each costs more than scoring it.
/// [`prepare_cluster`] drops the rows of reads that end before its window,
/// which bounds this to about the reads over one window while the clusters
/// go up the genome.
#[derive(Default)]
pub(crate) struct BuiltRows(FxHashMap<RowKey, (Pos0, Arc<Read>)>);

/// What a row's bases, qualities and strand follow from: the read's record
/// and the bases scored, its joined mate's record, offset, scored bases and
/// end, and the row's range of the read, joined or not.
type RowKey =
    (RecordIdx, Range<usize>, Option<(RecordIdx, i64, Range<usize>, usize)>, Range<usize>);

/// Positions in a sub-segment where the drafted columns show a base other
/// than the reference on enough reads to be more than sequencing error. A
/// haplotype window scores such a position as unknown, matching any base: a
/// variant missing from every haplotype would otherwise be charged to the
/// reads of the haplotype that carries it, and the indel allele a stray read
/// suggests next to it gets the credit.
#[derive(Debug, Default)]
pub(crate) struct WindowMask(pub(super) Vec<Pos0>);

impl WindowMask {
    /// Reads of an unexplained base a column needs to be masked. Chosen on
    /// chr12 at 26x and 73x over 2, 3, 5 and 8: it is a count rather than a
    /// fraction because the FP it guards against is a handful of reads from
    /// a neighbouring variant, whatever the depth.
    const MIN_READS: u32 = 5;

    /// The masked positions of `columns`, ascending.
    pub(super) fn new(columns: &[PileupMetrics]) -> Self {
        // A `T` over a `C` on the top strand, or an `A` over a `G` on the
        // bottom, is what TAPS makes of a methylated base, not a variant. In
        // any context, not only a reference CpG: a neighbouring alt can
        // create the CpG (a `T>C` before this `G`), and masking its partner
        // hides the CpG from the haplotype, which then reads the converted
        // bases as reference (SNV F1 -0.008 at 26x, -0.017 at 73x).
        let unexplained = |reference: Base, alt: &crate::metrics::Alt| {
            CpgSide::converting(reference, alt.base).map_or(alt.metrics.depth, |side| {
                side.converting_and_plain(alt.metrics.strand_count).plain
            })
        };
        Self(
            columns
                .iter()
                .filter(|p| {
                    p.alts.iter().any(|alt| unexplained(p.reference_base, alt) >= Self::MIN_READS)
                })
                .map(|p| p.pos)
                .collect(),
        )
    }

    fn contains(&self, pos: Pos0) -> bool {
        self.0.binary_search(&pos).is_ok()
    }
}

/// `events`, each at its anchor, scored against the reads spanning the cluster.
/// The window is the reference under those reads, with the masked positions
/// unknown.
#[cfg(test)]
pub(super) fn haplotype_scores(
    context: &ClusterContext<'_>,
    spanning: impl Iterator<Item = RecordIdx>,
    events: SmallVec<Event, MAX_EVENTS>,
    scratch: &mut crate::call::pair_hmm::HaplotypeScratch,
) -> Option<HaplotypeScores> {
    prepare_cluster(context, spanning, events, &mut PairCounts::default())?.align(scratch)
}

/// [`haplotype_scores`] up to the alignment.
fn prepare_cluster(
    context: &ClusterContext<'_>,
    spanning: impl Iterator<Item = RecordIdx>,
    events: SmallVec<Event, MAX_EVENTS>,
    counts: &mut PairCounts,
) -> Option<Prepared> {
    if events.is_empty() {
        return None;
    }
    let ClusterContext { store, segment, params, rows, .. } = context;
    // A substitution scored as an event is no unexplained mismatch.
    let events_here: SmallVec<Pos0, MAX_EVENTS> = events
        .iter()
        .filter(|event| event.allele.as_indel().is_none())
        .map(|event| event.anchor)
        .collect();
    let first = events.iter().map(|event| event.anchor).min()?;
    let last = events.iter().map(|event| event.anchor).max()?;
    let reach = Offset::new(FOCUS_REACH);
    let around = masked_reference(
        context,
        &events_here,
        first.saturating_sub_offset(reach)..=last.saturating_add_offset(reach),
    )?;
    let spans = || events.iter().filter_map(|event| event_span(&around.1, event, around.0));
    let genomic = |i: i32| around.0.checked_add_offset(Offset::new(i64::from(i)));
    let focus = genomic(*spans().min_by_key(|span| *span.start())?.start())?
        ..=genomic(*spans().max_by_key(|span| *span.end())?.end())?;
    let fragments = spanning_reads(store, spanning, segment, Overlaps::of(params), &focus, counts);
    let placed = || fragments.iter().flat_map(|fragment| fragment.reads.iter());
    let window_start = placed().map(|r| r.start).min()?;
    let window_end = placed().map(|r| r.end).max()?;
    let (window_start, window) =
        masked_reference(context, &events_here, window_start..=window_end)?;
    let in_window = |pos: Pos0| i32::try_from((pos - window_start).get()).ok();
    let last_index = i32::try_from(window.len()).ok()?.checked_sub(1)?;
    let focus = in_window(*focus.start())?.max(0)..=in_window(*focus.end())?.min(last_index);
    let rows = &mut *rows.borrow_mut();
    rows.0.retain(|_, (end, _)| *end >= window_start);
    let fragments: Vec<_> = fragments
        .iter()
        .filter_map(|fragment| fragment.haplotype_fragment(window_start, &focus, rows))
        .collect();
    pair_hmm::prepare(
        &window,
        window_start,
        events,
        fragments,
        params.variant_calling.conversion_model(),
    )
}

/// Bases past an allele, on both sides, that a read's alignment may end and
/// still be recounted for it: its soft clip can reach the allele.
const RECOUNT_REACH: i64 = 12;

/// The positions whose reads [`recounted_support`] scores for `event`: its
/// [`event_span`] (the tandem tract it lies in, if any) widened on both sides
/// by the allele's length and [`RECOUNT_REACH`], so that a read whose soft
/// clip holds the allele is in it. In a tract an allele moves the whole tract, so
/// a read's mismatch anywhere in it can be the allele's.
pub(crate) fn recount_span(
    context: &ClusterContext<'_>,
    event: &Event,
) -> Option<RangeInclusive<Pos0>> {
    let reach = Offset::new(FOCUS_REACH);
    let around =
        event.anchor.saturating_sub_offset(reach)..=event.anchor.saturating_add_offset(reach);
    let (start, window) = masked_reference(context, &[], around)?;
    let span = event_span(&window, event, start)?;
    let genomic = |i: i32| start.checked_add_offset(Offset::new(i64::from(i)));
    let len = event.allele.as_indel().map_or(0, IndelAllele::len);
    let widen = Offset::new(RECOUNT_REACH + i64::try_from(len).ok()?);
    Some(
        genomic(*span.start())?.saturating_sub_offset(widen)
            ..=genomic(*span.end())?.checked_add_offset(widen)?,
    )
}

/// The support of `under`'s allele when the fragments of `overlapping` (the
/// reads over its [`recount_span`]) are scored on the reference with and
/// without it, as a cluster of it alone would be scored: TAPS conversions,
/// soft clips and mates as there. A fragment fits when it favours the allele
/// by `min_log10`, and by as much on its MAPQ (its odds of mapping elsewhere
/// at all). Fragments whose CIGAR spells it or another allele count too, as
/// stutter and TAPS readings split one allele's fragments among spellings;
/// the support is the larger of the fitting fragments and `spelled`. It is
/// `spelled` without scores, when fewer fragments could fit than `floor`,
/// and when a rival lies in the span: the rival's fragments
/// fit its stutter and its parts better than the reference too, and the
/// rival's spellings already admit the true allele there more often than not.
///
/// Only fragments that can fit are scored: those with a CIGAR indel, or
/// with a soft clip in the span or bases there TAPS does not explain that
/// cost the reference at least `min_log10` ([`unexplained_in`]). No
/// haplotype explains a gapless read better than its own alignment does by
/// more than what its mismatches cost it there.
pub(crate) fn recounted_support(
    context: &ClusterContext<'_>,
    overlapping: impl Iterator<Item = RecordIdx>,
    span: &RangeInclusive<Pos0>,
    under: &UnderFloor<'_>,
    min_log10: f32,
    scratch: &mut ColumnScratch,
) -> u32 {
    let &UnderFloor { ref event, spelled, floor, rivals } = under;
    let beside = |rival: &Event| {
        genomic_footprint(rival).is_none_or(|f| f.start() <= span.end() && span.start() <= f.end())
    };
    if rivals.iter().any(beside) {
        return spelled;
    }
    let records: Vec<RecordRef<'_, RastairReadExtras>> =
        overlapping.filter_map(|idx| context.store.record(idx)).collect();
    let fragment = |rec: &RecordRef<'_, RastairReadExtras>| rec.qname_hash().map(FragmentId::of);
    let mut gapped = FxHashSet::default();
    let mut unexplained: FxHashMap<FragmentId, f32> = FxHashMap::default();
    for rec in &records {
        let Some(id) = fragment(rec) else { continue };
        if rec.indel_bases > 0 {
            gapped.insert(id);
        } else {
            *unexplained.entry(id).or_default() += unexplained_in(rec, span, context.segment);
        }
    }
    let differing: FxHashSet<FragmentId> = unexplained
        .into_iter()
        .filter(|&(_, log10)| log10 >= min_log10)
        .map(|(id, _)| id)
        .collect();
    let counted = |id: &FragmentId| differing.contains(id) || gapped.contains(id);
    if u32::try_from(differing.union(&gapped).count()).unwrap_or(u32::MAX) < floor {
        return spelled;
    }
    let scored = records.iter().filter(|rec| fragment(rec).is_some_and(|id| counted(&id)));
    let events = std::iter::once(event.clone()).collect();
    let scored = scored.map(RecordRef::idx);
    let scores = prepare_cluster(context, scored, events, &mut PairCounts::default())
        .and_then(|prepared| prepared.align(&mut scratch.haplotypes));
    let Some(scores) = scores.filter(|s| s.cluster().events().first() == Some(event)) else {
        return spelled;
    };
    let Some(allele) = EventIdx::new(0) else { return spelled };
    let fitting = scores
        .reads()
        .iter()
        .filter(|read| read.fragment.is_some_and(|id| counted(&id)))
        .filter(|read| {
            let [without, with] = scores.marginal(read, allele);
            let favour = with - without;
            let mapped = f32::from(read.mapq.or_unique()) / 10.0;
            favour >= min_log10 && mapped >= min_log10
        })
        .count();
    spelled.max(u32::try_from(fitting).unwrap_or(u32::MAX))
}

/// What gapless `rec`'s alignment costs it in `span`, in log10: infinite
/// for a soft clip starting or ending there, else each aligned base that is
/// neither the reference's nor its TAPS conversion at a reference CpG (a `T`
/// over its `C` on OT, an `A` over its `G` on OB) at its error odds, Phred
/// over ten and a half for the three bases an error can be. A read of
/// unknown strand is never scored, so costs nothing.
fn unexplained_in(
    rec: &RecordRef<'_, RastairReadExtras>,
    span: &RangeInclusive<Pos0>,
    segment: &Segment,
) -> f32 {
    let Some(strand) = rec.extra().strand else { return 0.0 };
    if (rec.leading_soft_clip > 0 && span.contains(&rec.pos))
        || (rec.trailing_soft_clip > 0 && span.contains(&rec.end_pos))
    {
        return f32::INFINITY;
    }
    let (seq, qual) = (rec.seq(), rec.qual());
    let reference = |pos: u64| segment.base_at(Pos0::try_from(pos).ok()?);
    let (from, to) =
        ((*span.start()).max(rec.pos).as_u64(), (*span.end()).min(rec.end_pos).as_u64());
    (from..=to)
        .filter_map(|pos| {
            let qpos = usize::try_from(u64::from(rec.leading_soft_clip) + (pos - rec.pos.as_u64()));
            let qpos = qpos.ok()?;
            let (read, base) = (seq.get(qpos)?.to_base(), reference(pos)?);
            let converted = match (strand, base, read) {
                (Strand::OT, Base::C, Base::T) => reference(pos + 1) == Some(Base::G),
                (Strand::OB, Base::G, Base::A) => {
                    pos.checked_sub(1).and_then(reference) == Some(Base::C)
                }
                _ => false,
            };
            let phred = qual.get(qpos)?.get().unwrap_or(pair_hmm::MISSING_QUAL.as_byte());
            (read != base && read != Base::Unknown && !converted)
                .then(|| f32::from(phred) / 10.0 + 0.5)
        })
        .sum()
}

/// How far from its outermost anchors a cluster looks for the tracts its
/// events lie in: past a read's length a tract concerns no read.
const FOCUS_REACH: i64 = 512;

/// The reference over `range`, as much of it as the segment holds, with the
/// masked positions unknown but for `events_here`, and the position it starts at.
fn masked_reference(
    context: &ClusterContext<'_>,
    events_here: &[Pos0],
    range: RangeInclusive<Pos0>,
) -> Option<(Pos0, Vec<Base>)> {
    let ClusterContext { segment, mask, .. } = context;
    let start = (*range.start()).max(Pos0::try_from(segment.region.start).ok()?);
    let from = segment.pos_to_idx(start).ok()?;
    let to = segment.pos_to_idx(*range.end()).ok()?.min(segment.sequence.len().checked_sub(1)?);
    let genomic = |i: usize| start.checked_add_offset(Offset::new(i64::try_from(i).ok()?));
    let bases = segment
        .sequence
        .get(from..=to)?
        .iter()
        .enumerate()
        .map(|(i, &b)| {
            let masked =
                genomic(i).is_some_and(|pos| mask.contains(pos) && !events_here.contains(&pos));
            if masked { Base::Unknown } else { Base::from(b) }
        })
        .collect();
    Some((start, bases))
}

/// The longest tandem-repeat unit [`event_span`] widens over, the gap model's.
const TRACT_MAX_UNIT: i32 = 8;

/// The window indices `event` touches, from its anchor to the base after an
/// indel (both flanks, as its strand mirror spells them too), widened over
/// every tandem run of up to [`TRACT_MAX_UNIT`]-base units, two copies or
/// more, that reaches them: a row cut inside the tract would hold it whole
/// in neither row. Masked positions end a run.
pub(super) fn event_span(
    window: &[Base],
    event: &Event,
    window_start: Pos0,
) -> Option<RangeInclusive<i32>> {
    let footprint = event_footprint(event, window_start)?;
    let runs = tandem_runs(window, &footprint, 2);
    Some(runs.map_or(footprint.clone(), |runs| {
        (*footprint.start()).min(*runs.start())..=(*footprint.end()).max(*runs.end())
    }))
}

/// The window indices `event` touches, from its anchor to the base after an
/// indel.
pub(super) fn event_footprint(event: &Event, window_start: Pos0) -> Option<RangeInclusive<i32>> {
    let footprint = genomic_footprint(event)?;
    let at = |pos: Pos0| i32::try_from((pos - window_start).get()).ok();
    Some(at(*footprint.start())?..=at(*footprint.end())?)
}

/// The positions `event` touches, from its anchor to the base after an indel.
fn genomic_footprint(event: &Event) -> Option<RangeInclusive<Pos0>> {
    let len = match event.allele.as_indel() {
        None => 0,
        Some(IndelAllele::Deletion(deleted)) => deleted.len().checked_add(1)?,
        Some(IndelAllele::Insertion(_)) => 1,
    };
    Some(event.anchor..=event.anchor.checked_add_offset(Offset::new(i64::try_from(len).ok()?))?)
}

/// The positions an indel cluster's reads must overlap: from its lowest
/// anchor to the last base an event changes (a deletion's last deleted
/// base, the base after an insertion, which sits between it and its
/// anchor), however far its chain of columns reaches. In a tract, reads
/// starting beyond those bases start inside it: such a read only bounds the
/// tract's length from below, and often carries the slipped flank as a long
/// soft clip, so it tips a genotype towards a stutter allele (a `1/1`
/// deletion to `1/2` with one unit more, or a `1/2` to the longer allele's
/// `1/1`). A read starting right after an insertion's anchor is kept: its
/// leading clip holds the inserted bases.
pub(crate) fn events_reach(events: &[Event]) -> Option<RangeInclusive<Pos0>> {
    let last_changed = |event: &Event| {
        let len = match event.allele.as_indel() {
            None => 0,
            Some(IndelAllele::Deletion(deleted)) => deleted.len(),
            Some(IndelAllele::Insertion(_)) => 1,
        };
        event.anchor.checked_add_offset(Offset::new(i64::try_from(len).ok()?))
    };
    let first = events.iter().map(|event| event.anchor).min()?;
    Some(first..=events.iter().filter_map(last_changed).max()?)
}

/// The window indices of the tandem runs of up to [`TRACT_MAX_UNIT`]-base
/// units, `min_copies` copies or more, that reach `footprint`; `None` when
/// there is none. Masked positions end a run.
pub(super) fn tandem_runs(
    window: &[Base],
    footprint: &RangeInclusive<i32>,
    min_copies: i32,
) -> Option<RangeInclusive<i32>> {
    let (first, last) = (*footprint.start(), *footprint.end());
    let base = |i: i32| {
        usize::try_from(i).ok().and_then(|i| window.get(i)).filter(|&&b| b != Base::Unknown)
    };
    let mut runs: Option<(i32, i32)> = None;
    for unit in 1..=TRACT_MAX_UNIT {
        // A run is the indices `i` whose base the one `unit` later repeats.
        let same = |i: i32| base(i).is_some_and(|b| base(i + unit) == Some(b));
        let mut i = first - unit;
        while i <= last {
            if same(i) {
                let (mut from, mut to) = (i, i);
                while same(from - 1) {
                    from -= 1;
                }
                while same(to + 1) {
                    to += 1;
                }
                if to - from + 1 >= (min_copies - 1) * unit {
                    let (lo, hi) = runs.unwrap_or((from, to + unit));
                    runs = Some((lo.min(from), hi.max(to + unit)));
                }
                i = to;
            }
            i += 1;
        }
    }
    runs.map(|(lo, hi)| lo..=hi)
}

/// How a cluster scores the two mates of a pair that overlap.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Overlaps {
    /// Joined into one read where registration places them.
    Join,
    /// Both mates whole, as the columns count them under
    /// `--keep-overlapping-reads`.
    ScoreBoth,
}

impl Overlaps {
    fn of(params: &PileupMappingParams) -> Self {
        if params.keep_overlapping_reads { Self::ScoreBoth } else { Self::Join }
    }
}

/// A read spanning the column, placed on the genome: where its first and last
/// scored bases sit, and which of its stored bases are scored, with its
/// reverse mate's bases joined on where the pair overlaps.
#[derive(Clone)]
pub(super) struct PlacedRead<'store> {
    pub(super) rec: RecordRef<'store, RastairReadExtras>,
    strand: Strand,
    pub(super) start: Pos0,
    pub(super) end: Pos0,
    pub(super) bases: Range<usize>,
    pub(super) joined: Option<Joined<'store>>,
    /// The lower of the mates' once joined, an unavailable one read as
    /// unique (`or_unique`): a pair is mismapped when either is.
    mapq: MappingQuality,
}

/// The reverse mate of a registered pair joined onto the forward mate, the
/// read it belongs to. The joined read is the forward mate's scored bases up
/// to its adapter, then the reverse mate's past them; where both read a base,
/// [`joined_base`]. The pair is one molecule, and one sequence counts a tract
/// that a mate's end falls in whole, which two reads with free ends cannot.
#[derive(Clone)]
pub(super) struct Joined<'store> {
    rec: RecordRef<'store, RastairReadExtras>,
    /// `rec`'s base `k` is the template base the forward mate's `k + offset`
    /// reads ([`Registration::offset`]).
    offset: i64,
    /// `rec`'s scored bases, without its adapter or any before the forward
    /// mate's first scored base.
    bases: Range<usize>,
    /// Where the joined read ends, in the forward mate's query coordinates.
    end: usize,
}

/// The quality at or above which both mates of a pair read the same wrong
/// base: on the reference library (NA12878 TAPS, chr12:30-32 Mb), mates
/// agreeing on a base the reference names wrong where both call it at Q40,
/// 1.5e-4. The molecule's own errors (PCR, damage) are read the same by both
/// mates, so two agreeing reads are no surer than this however good each is.
const AGREED_ERROR_QUAL: u8 = 38;

/// The highest quality SAM can store; a joined base is never above it.
const MAX_QUAL: u8 = 93;

/// One template base both mates read, as the joined read scores it, from
/// each mate's base and quality. With `q_hi >= q_lo` the two qualities:
///
/// - The bases agree: `min(q_hi + q_lo + 5, max(q_hi, AGREED_ERROR_QUAL))`.
///   Two independent errors that agree have chance `e_hi * e_lo / 3`, Phred
///   `q_hi + q_lo + 4.8`; both mates also read the molecule's own errors,
///   which bound the pair at [`AGREED_ERROR_QUAL`]. The better mate's quality
///   is a floor, so a joined base is never held below what one read claims.
/// - The bases disagree: the better mate's base at `q_hi - q_lo`, the
///   posterior odds of the two; an unknown base when the qualities are equal.
/// - One mate's base is unknown: the other mate's base and quality.
///
/// A quality BAM does not store (`0xff`) counts as the kernel scores it,
/// [`pair_hmm::MISSING_QUAL`]; every quality is capped at [`MAX_QUAL`].
pub(super) fn joined_base(a: (Base, BaseQuality), b: (Base, BaseQuality)) -> (Base, BaseQuality) {
    let qual = |q: BaseQuality| q.get().unwrap_or(pair_hmm::MISSING_QUAL.as_byte()).min(MAX_QUAL);
    let (a, b) = ((a.0, qual(a.1)), (b.0, qual(b.1)));
    let ((hi, q_hi), (lo, q_lo)) = if a.1 >= b.1 { (a, b) } else { (b, a) };
    let (base, q) = match (hi, lo) {
        (Base::Unknown, Base::Unknown) => (Base::Unknown, q_hi),
        (Base::Unknown, known) => (known, q_lo),
        (known, Base::Unknown) => (known, q_hi),
        _ if hi == lo => (hi, (q_hi + q_lo + 5).min(q_hi.max(AGREED_ERROR_QUAL))),
        _ if q_hi == q_lo => (Base::Unknown, q_hi),
        _ => (hi, q_hi - q_lo),
    };
    (base, BaseQuality::from_byte(q.min(MAX_QUAL)))
}

impl<'store> PlacedRead<'store> {
    /// Soft clips are scored when the segment's reference reaches them, since
    /// a read clipped at a tract is exactly the slipped alignment the pair-HMM
    /// can recover; otherwise the aligned bases alone, if those fit. A read
    /// of unknown strand is not placed: the emission has no strand to score
    /// it on.
    fn place(rec: RecordRef<'store, RastairReadExtras>, segment: &Segment) -> Option<Self> {
        let strand = rec.extra().strand?;
        let (lead, trail) = (u64::from(rec.leading_soft_clip), u64::from(rec.trailing_soft_clip));
        let segment_start = segment.range.region.start;
        let segment_end = segment_start.saturating_add(u64::try_from(segment.sequence.len()).ok()?);
        let inside = |start: u64, end: u64| start >= segment_start && end < segment_end;
        let (start, end) = (rec.pos.as_u64(), rec.end_pos.as_u64());
        let seq_len = u64::from(rec.seq_len);
        let clipped = start.checked_sub(lead).zip(end.checked_add(trail));
        let (start, end, bases) =
            if let Some((start, end)) = clipped.filter(|&(start, end)| inside(start, end)) {
                (start, end, 0..seq_len)
            } else if inside(start, end) {
                (start, end, lead..seq_len.saturating_sub(trail))
            } else {
                trace!(pos = start, "Haplotype read skipped: it leaves the segment");
                return None;
            };
        let bases = usize::try_from(bases.start).ok()?..usize::try_from(bases.end).ok()?;
        let (start, end) = (Pos0::try_from(start).ok()?, Pos0::try_from(end).ok()?);
        Some(PlacedRead { rec, strand, start, end, bases, joined: None, mapq: rec.mapq })
    }

    /// The bases the pair-HMM scores, with their qualities: this read's, and
    /// its reverse mate's joined on where the pair overlaps.
    pub(super) fn bases_and_quals(&self) -> Option<(Vec<Base>, Vec<BaseQuality>)> {
        let (seq, qual) = (self.rec.seq(), self.rec.qual());
        let Some(joined) = &self.joined else {
            let (seq, qual) = (seq.get(self.bases.clone())?, qual.get(self.bases.clone())?);
            return Some((seq.iter().map(|b| b.to_base()).collect(), qual.to_vec()));
        };
        let (mate_seq, mate_qual) = (joined.rec.seq(), joined.rec.qual());
        let read = |seq: &[IupacBase], qual: &[BaseQuality], range: &Range<usize>, i: usize| {
            range.contains(&i).then(|| Some((seq.get(i)?.to_base(), *qual.get(i)?))).flatten()
        };
        let len = joined.end.checked_sub(self.bases.start)?;
        let (mut bases, mut quals) = (Vec::with_capacity(len), Vec::with_capacity(len));
        for i in self.bases.start..joined.end {
            let forward = read(seq, qual, &self.bases, i);
            let k = i64::try_from(i).ok()?.checked_sub(joined.offset);
            let reverse = k
                .and_then(|k| usize::try_from(k).ok())
                .and_then(|k| read(mate_seq, mate_qual, &joined.bases, k));
            let (base, quality) = match (forward, reverse) {
                (Some(forward), Some(reverse)) => joined_base(forward, reverse),
                (Some(one), None) | (None, Some(one)) => one,
                (None, None) => return None,
            };
            bases.push(base);
            quals.push(quality);
        }
        Some((bases, quals))
    }

    /// The kernel rows of this read: one, or two for a joined read longer
    /// than either mate, so that no row is longer than a read; on the GPU a
    /// launch takes as long as its longest row. The cut is where one mate's
    /// bases end or the other's start, whichever lies further from `focus`,
    /// the window span of the cluster's events with their tracts
    /// ([`event_span`]); mates that abut are cut where they meet. The
    /// overlap, scored at the joined qualities, goes to the row beside the
    /// events, and a tract there stays in one row where a mate holds it
    /// whole. Edges as far from the events leave the read whole, so that a
    /// strand's mirror is cut as the strand is.
    pub(super) fn haplotype_rows(
        &self,
        window_start: Pos0,
        focus: &RangeInclusive<i32>,
        built: &mut BuiltRows,
    ) -> SmallVec<HaplotypeRead, MAX_MATES> {
        self.rows(window_start, Some(focus), built).unwrap_or_default()
    }

    /// This read as one kernel row, joined mates uncut.
    #[cfg(test)]
    pub(super) fn haplotype_read(&self, window_start: Pos0) -> Option<HaplotypeRead> {
        self.rows(window_start, None, &mut BuiltRows::default())?.into_iter().next()
    }

    /// [`Self::haplotype_rows`], a joined read cut only with a `focus`; a row
    /// `built` holds is taken from it.
    fn rows(
        &self,
        window_start: Pos0,
        focus: Option<&RangeInclusive<i32>>,
        built: &mut BuiltRows,
    ) -> Option<SmallVec<HaplotypeRead, MAX_MATES>> {
        let (bases, quals) = self.bases_and_quals()?;
        let in_window = |pos: Pos0| i32::try_from((pos - window_start).get()).ok();
        let offset = in_window(self.start).filter(|&offset| offset >= 0)?;
        let joined_key =
            self.joined.as_ref().map(|j| (j.rec.idx(), j.offset, j.bases.clone(), j.end));
        let mut row = |range: Range<usize>, offset: i32| {
            let key = (self.rec.idx(), self.bases.clone(), joined_key.clone(), range);
            let read = match built.0.entry(key) {
                Entry::Occupied(row) => Arc::clone(&row.get().1),
                Entry::Vacant(slot) => {
                    let range = slot.key().3.clone();
                    let read = HaplotypeRead::build(
                        bases.get(range.clone())?,
                        quals.get(range)?,
                        self.strand,
                    )
                    .inspect_err(
                        |error| warn!(%error, pos = %self.start, "Read not scored by the pair-HMM"),
                    )
                    .ok()?;
                    Arc::clone(&slot.insert((self.end, Arc::new(read))).1)
                }
            };
            Some(HaplotypeRead::placed(read, offset))
        };
        let Some(joined) = &self.joined else {
            return Some(row(0..bases.len(), offset).into_iter().collect());
        };
        let placements = self.placements(joined, window_start)?;
        let indels = if self.rec.indel_bases > 0 || joined.rec.indel_bases > 0 {
            MateIndels::Indel
        } else {
            MateIndels::Gapless
        };
        let mut part = |range: Range<usize>, offset: i32| {
            let placements = placements
                .iter()
                .filter(|p| range.contains(&p.index))
                .map(|p| Placement { window: p.window, index: p.index - range.start })
                .collect();
            Some(row(range, offset)?.joined(placements, indels))
        };
        let len = bases.len();
        let Some(focus) = focus.filter(|_| len > self.bases.len().max(joined.bases.len())) else {
            return Some(part(0..len, offset).into_iter().collect());
        };
        // Where the base at joined index `cut` sits: as the first base a mate
        // places at or past it, less the bases between.
        let starts_at = |cut: usize| {
            let placed = placements.iter().filter(|p| p.index >= cut).min_by_key(|p| p.index);
            placed.map_or(offset.checked_add(i32::try_from(cut).ok()?), |p| {
                p.window.checked_sub(i32::try_from(p.index - cut).ok()?)
            })
        };
        // Twice the distance from the cut, between window indices `at - 1`
        // and `at`, to the focus: the same for a cut and its strand mirror.
        let distance =
            |at: i32| (2 * focus.start() - 2 * at + 1).max(2 * at - 1 - 2 * focus.end()).max(0);
        let forward_end = self.bases.len();
        let reverse_start =
            usize::try_from(i64::try_from(joined.bases.start).ok()?.checked_add(joined.offset)?)
                .ok()?
                .checked_sub(self.bases.start)?;
        let cuts = [forward_end, reverse_start]
            .map(|cut| (0 < cut && cut < len).then(|| Some((cut, starts_at(cut)?))).flatten());
        let (cut, at) = match cuts {
            // Mates that abut have one edge.
            [Some(a), Some(b)] if a.0 == b.0 => a,
            [Some(a), Some(b)] => match distance(a.1).cmp(&distance(b.1)) {
                Ordering::Greater => a,
                Ordering::Less => b,
                // Neither edge is the one beside the events.
                Ordering::Equal => return Some(part(0..len, offset).into_iter().collect()),
            },
            [Some(cut), None] | [None, Some(cut)] => cut,
            [None, None] => return Some(part(0..len, offset).into_iter().collect()),
        };
        Some([part(0..cut, offset), part(cut..len, at)].into_iter().flatten().collect())
    }

    /// Where each mate's alignment puts the joined read's bases it reads, as
    /// window indices from `window_start`, in order.
    fn placements(&self, joined: &Joined<'store>, window_start: Pos0) -> Option<Vec<Placement>> {
        let aligned = |rec: RecordRef<'store, RastairReadExtras>| {
            rec.slim()
                .aligned_pairs(rec.store())
                .inspect_err(|error| warn!(?error, "A joined mate's CIGAR could not be read"))
                .ok()
        };
        let in_window = |pos: Pos0| i32::try_from((pos - window_start).get()).ok();
        let mut forward = Vec::with_capacity(self.bases.len());
        for pair in aligned(self.rec)?.matches_only() {
            let i = pair.qpos.as_usize();
            if self.bases.contains(&i) {
                let index = i - self.bases.start;
                forward.push(Placement { window: in_window(pair.rpos)?, index });
            }
        }
        let mut reverse = Vec::with_capacity(joined.bases.len());
        for pair in aligned(joined.rec)?.matches_only() {
            let k = pair.qpos.as_usize();
            if joined.bases.contains(&k) {
                let i = usize::try_from(i64::try_from(k).ok()?.checked_add(joined.offset)?).ok()?;
                let index = i.checked_sub(self.bases.start)?;
                reverse.push(Placement { window: in_window(pair.rpos)?, index });
            }
        }
        // An alignment reads its bases in reference order, so each mate's
        // placements are in order and one merge orders them all.
        let mut placements = Vec::with_capacity(forward.len() + reverse.len());
        let (mut forward, mut reverse) =
            (forward.into_iter().peekable(), reverse.into_iter().peekable());
        while let Some(next) = match (forward.peek(), reverse.peek()) {
            (Some(f), Some(r)) if r < f => reverse.next(),
            (Some(_), _) => forward.next(),
            (None, _) => reverse.next(),
        } {
            placements.push(next);
        }
        Some(placements)
    }

    /// The pair `self` and `mate` as the pair-HMM scores it, by how
    /// [`RecordStore::register_mate`] relates them: joined into one read at
    /// the registered offset, two reads when they are apart, and when their
    /// overlap cannot be registered (in a repeat, too short to check, or
    /// disagreeing) the mate [`standing_in`] for `focus` if their placed
    /// spans share a base, else both.
    fn pair(
        self,
        mate: Self,
        focus: &RangeInclusive<Pos0>,
        counts: &mut PairCounts,
    ) -> SmallVec<Self, MAX_MATES> {
        let store = self.rec.store();
        let params = RegistrationParams::default();
        let registration = store.register_mate(self.rec.idx(), &params);
        let indels = mate_indels(&self, &mate);
        let both = |a: Self, b: Self| -> SmallVec<Self, MAX_MATES> { [a, b].into_iter().collect() };
        let furthest = |a: Self, b: Self| -> SmallVec<Self, MAX_MATES> {
            std::iter::once(standing_in(a, b, focus)).collect()
        };
        let refused = |a: Self, b: Self, outcome| {
            let apart = b.start > a.end || b.end < a.start;
            (outcome, if apart { both(a, b) } else { furthest(a, b) })
        };
        let (outcome, reads) = match &registration {
            MateRegistration::Registered(registration) => {
                let (forward, reverse) = if self.rec.idx() == registration.forward() {
                    (&self, &mate)
                } else {
                    (&mate, &self)
                };
                match forward.joined_with(reverse, registration) {
                    Some(joined) => (PairOutcome::Joined, std::iter::once(joined).collect()),
                    None => (PairOutcome::Unplaced, furthest(self, mate)),
                }
            }
            MateRegistration::Apart => (PairOutcome::Apart, both(self, mate)),
            MateRegistration::Ambiguous => refused(self, mate, PairOutcome::Ambiguous),
            MateRegistration::TooShort => refused(self, mate, PairOutcome::TooShort),
            MateRegistration::Inconsistent => refused(self, mate, PairOutcome::Inconsistent),
            MateRegistration::Outward => refused(self, mate, PairOutcome::Outward),
            MateRegistration::Unpaired(UnpairedReason::SameStrand) => {
                refused(self, mate, PairOutcome::SameStrand)
            }
            MateRegistration::Unpaired(UnpairedReason::HardClipped) => {
                refused(self, mate, PairOutcome::HardClipped)
            }
            MateRegistration::Unpaired(_) => refused(self, mate, PairOutcome::Unpaired),
        };
        counts.add(outcome, indels);
        reads
    }

    /// This read, the forward mate of `registration`, with `reverse` joined
    /// on: the forward mate's scored bases without its adapter, then the
    /// reverse mate's scored bases past them, also without adapter. Placed
    /// from where the forward mate's scored bases start. `None` when the two
    /// leave a gap, as a mate whose clips run off the segment can.
    fn joined_with(&self, reverse: &Self, registration: &Registration) -> Option<Self> {
        let offset = registration.offset();
        let template = |read: &Self| registration.template(read.rec.idx());
        let forward_bases = self.bases.start..self.bases.end.min(template(self)?.end.as_usize());
        if forward_bases.is_empty() {
            return None;
        }
        // Reverse index of the forward mate's first scored base.
        let first = i64::try_from(forward_bases.start).ok()?.checked_sub(offset)?;
        let reverse_start = reverse
            .bases
            .start
            .max(template(reverse)?.start.as_usize())
            .max(usize::try_from(first).unwrap_or(0));
        let reverse_bases = reverse_start..reverse.bases.end;
        let in_forward =
            |k: usize| usize::try_from(i64::try_from(k).ok()?.checked_add(offset)?).ok();
        let end = if reverse_bases.is_empty() {
            forward_bases.end
        } else if in_forward(reverse_bases.start)? > forward_bases.end {
            trace!(pos = %self.start, "Registered mates leave a gap on the segment");
            return None;
        } else {
            forward_bases.end.max(in_forward(reverse_bases.end)?)
        };
        let adapter = Offset::new(i64::try_from(self.bases.end - forward_bases.end).ok()?);
        let forward_last = self.end.checked_sub_offset(adapter)?;
        let mapq = [self.mapq, reverse.mapq].into_iter().min_by_key(|mapq| mapq.or_unique())?;
        Some(Self {
            end: if end > forward_bases.end { forward_last.max(reverse.end) } else { forward_last },
            bases: forward_bases,
            joined: Some(Joined { rec: reverse.rec, offset, bases: reverse_bases, end }),
            mapq,
            ..self.clone()
        })
    }
}

/// A fragment's reads placed on the genome: a read on its own, or both mates
/// of a pair.
pub(super) struct PlacedFragment<'store> {
    pub(super) reads: SmallVec<PlacedRead<'store>, MAX_MATES>,
}

impl<'store> PlacedFragment<'store> {
    /// The reads of one fragment as the pair-HMM scores them: a pair as
    /// [`PlacedRead::pair`] relates it, so every base of the molecule is
    /// scored once, unless overlaps are scored both. Mates of different
    /// strands, which a motif guess can give, cannot share one haplotype's
    /// score: the mate reaching further stands for the fragment.
    fn of(
        reads: SmallVec<PlacedRead<'store>, MAX_MATES>,
        overlaps: Overlaps,
        focus: &RangeInclusive<Pos0>,
        counts: &mut PairCounts,
    ) -> Self {
        let strands_agree = reads.first().map(|r| r.strand) == reads.get(1).map(|r| r.strand);
        if reads.len() != 2 || !strands_agree {
            if reads.len() > 1 {
                trace!(
                    "Mates of different strands, or over two: the one reaching further is scored"
                );
                if let [a, b] = reads.as_ref() {
                    counts.add(PairOutcome::Strands, mate_indels(a, b));
                }
                let furthest = reads.into_iter().reduce(further);
                return Self { reads: furthest.into_iter().collect() };
            }
            return Self { reads };
        }
        if overlaps == Overlaps::ScoreBoth {
            return Self { reads };
        }
        let mut reads = reads.into_iter();
        let (Some(a), Some(b)) = (reads.next(), reads.next()) else {
            return Self { reads: SmallVec::new() };
        };
        Self { reads: a.pair(b, focus, counts) }
    }

    /// The fragment as the kernel scores it: its mates placed on the window,
    /// named by the qname hash, at the lower of its mates' MAPQ. `None` when
    /// no mate can be placed.
    fn haplotype_fragment(
        &self,
        window_start: Pos0,
        focus: &RangeInclusive<i32>,
        built: &mut BuiltRows,
    ) -> Option<HaplotypeFragment> {
        let mates: SmallVec<HaplotypeRead, MAX_MATES> = self
            .reads
            .iter()
            .flat_map(|read| read.haplotype_rows(window_start, focus, built))
            .collect();
        if mates.is_empty() {
            return None;
        }
        let first = self.reads.first()?;
        let mapq = self.reads.iter().map(|read| read.mapq).min_by_key(|mapq| mapq.or_unique())?;
        Some(HaplotypeFragment::new(mates, first.rec.qname_hash().map(FragmentId::of), mapq))
    }
}

/// `a` and `b`, the one reaching further first. Of two ending together the
/// one starting earlier, which contains the other; of two placed on one span
/// `a`: the reads come ordered by store index, so the earlier-placed one.
fn by_reach<'store>(
    a: PlacedRead<'store>,
    b: PlacedRead<'store>,
) -> (PlacedRead<'store>, PlacedRead<'store>) {
    if (b.end, std::cmp::Reverse(b.start)) > (a.end, std::cmp::Reverse(a.start)) {
        (b, a)
    } else {
        (a, b)
    }
}

/// The read of `a` and `b` reaching further ([`by_reach`]).
fn further<'store>(a: PlacedRead<'store>, b: PlacedRead<'store>) -> PlacedRead<'store> {
    by_reach(a, b).0
}

/// The read of `a` and `b` that stands for their fragment: the one covering
/// more of `focus`, the span the cluster's haplotypes differ over with its
/// tracts, then the one reaching further. Inside a tract, the mate reaching
/// further can start in it and tell no allele from another while its mate
/// spans it.
fn standing_in<'store>(
    a: PlacedRead<'store>,
    b: PlacedRead<'store>,
    focus: &RangeInclusive<Pos0>,
) -> PlacedRead<'store> {
    let seen = |read: &PlacedRead<'_>| {
        let (from, to) = (read.start.max(*focus.start()), read.end.min(*focus.end()));
        (to - from).get().max(-1)
    };
    match seen(&a).cmp(&seen(&b)) {
        Ordering::Greater => a,
        Ordering::Less => b,
        Ordering::Equal => further(a, b),
    }
}

/// Whether either of `a` and `b` has an insertion or deletion in its CIGAR.
fn mate_indels(a: &PlacedRead<'_>, b: &PlacedRead<'_>) -> MateIndels {
    if a.rec.indel_bases > 0 || b.rec.indel_bases > 0 {
        MateIndels::Indel
    } else {
        MateIndels::Gapless
    }
}

/// What became of the two mates of a pair at a cluster.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum PairOutcome {
    /// Registered and joined into one read.
    Joined,
    /// Registered, but the mates' scored bases leave a gap on the segment:
    /// the mate reaching further.
    Unplaced,
    /// Apart: two reads.
    Apart,
    /// Not registered, for this reason; the mate reaching further when their
    /// placed spans share a base, else both.
    Ambiguous,
    TooShort,
    Inconsistent,
    Outward,
    SameStrand,
    HardClipped,
    /// Another reason the store gives for not registering them.
    Unpaired,
    /// Mates on different strands: the mate reaching further.
    Strands,
}

impl PairOutcome {
    /// Every outcome, each at its [`slot`](Self::slot).
    pub(super) const ALL: [Self; 11] = [
        Self::Joined,
        Self::Unplaced,
        Self::Apart,
        Self::Ambiguous,
        Self::TooShort,
        Self::Inconsistent,
        Self::Outward,
        Self::SameStrand,
        Self::HardClipped,
        Self::Unpaired,
        Self::Strands,
    ];

    /// Where this outcome is counted, its index in [`ALL`](Self::ALL).
    pub(super) fn slot(self) -> usize {
        match self {
            Self::Joined => 0,
            Self::Unplaced => 1,
            Self::Apart => 2,
            Self::Ambiguous => 3,
            Self::TooShort => 4,
            Self::Inconsistent => 5,
            Self::Outward => 6,
            Self::SameStrand => 7,
            Self::HardClipped => 8,
            Self::Unpaired => 9,
            Self::Strands => 10,
        }
    }
}

/// Pairs at clusters by [`PairOutcome`], with and without an indel in a
/// CIGAR: a worker's since its last [`PairCounts::report`]. A pair counts
/// once at every cluster it reaches.
#[derive(Debug, Default)]
pub(super) struct PairCounts([[u64; PairOutcome::ALL.len()]; 2]);

/// [`PairCounts`] in this process.
static PAIR_TOTALS: [[AtomicU64; PairOutcome::ALL.len()]; 2] =
    [const { [const { AtomicU64::new(0) }; PairOutcome::ALL.len()] }; 2];

/// The joined rows no haplotype explained in this process, as the workers
/// take them ([`pair_hmm::take_unexplained_joined_rows`]), by
/// [`MateIndels`].
static UNEXPLAINED_TOTALS: [AtomicU64; 2] = [const { AtomicU64::new(0) }; 2];

impl PairCounts {
    fn add(&mut self, outcome: PairOutcome, indels: MateIndels) {
        let row = match indels {
            MateIndels::Gapless => 0,
            MateIndels::Indel => 1,
        };
        if let Some(count) = self.0.get_mut(row).and_then(|row| row.get_mut(outcome.slot())) {
            *count += 1;
        }
    }

    /// Adds these counts to the run's and logs the run's so far, with the
    /// joined rows no haplotype explained, at debug level.
    fn report(&mut self) {
        let unexplained = pair_hmm::take_unexplained_joined_rows();
        let unexplained: [u64; 2] = std::array::from_fn(|i| {
            let n = unexplained.get(i).copied().unwrap_or(0);
            UNEXPLAINED_TOTALS.get(i).map_or(0, |total| total.fetch_add(n, Relaxed) + n)
        });
        let counts = std::mem::take(&mut self.0);
        if counts.iter().flatten().all(|&n| n == 0) {
            return;
        }
        for ((indels, unexplained_joined_rows), (counts, totals)) in
            [MateIndels::Gapless, MateIndels::Indel]
                .into_iter()
                .zip(unexplained)
                .zip(counts.iter().zip(&PAIR_TOTALS))
        {
            let [
                joined,
                unplaced,
                apart,
                ambiguous,
                too_short,
                inconsistent,
                outward,
                same_strand,
                hard_clipped,
                unpaired,
                strands,
            ] = std::array::from_fn(|i| {
                let n = counts.get(i).copied().unwrap_or(0);
                totals.get(i).map_or(0, |total| total.fetch_add(n, Relaxed) + n)
            });
            debug!(
                ?indels,
                joined,
                unplaced,
                apart,
                ambiguous,
                too_short,
                inconsistent,
                outward,
                same_strand,
                hard_clipped,
                unpaired,
                strands,
                unexplained_joined_rows,
                "Pair-HMM pairs at clusters by outcome (running totals)"
            );
        }
    }
}

/// The reads covering the column with a bisulfite strand, grouped into
/// fragments by the store's mate links ([`PlacedFragment::of`]). The store
/// holds only reads of the mapping quality the run asks for
/// (`RastairRecordFilter::filter_raw`); a mate the store does not hold over
/// the cluster leaves its read on its own.
pub(super) fn spanning_reads<'store>(
    store: &'store RecordStore<RastairReadExtras>,
    spanning: impl Iterator<Item = RecordIdx>,
    segment: &Segment,
    overlaps: Overlaps,
    focus: &RangeInclusive<Pos0>,
    counts: &mut PairCounts,
) -> Vec<PlacedFragment<'store>> {
    let mut reads: Vec<PlacedRead<'store>> = spanning
        .filter_map(|idx| store.record(idx))
        .filter_map(|rec| PlacedRead::place(rec, segment))
        .collect();
    reads.sort_by_key(|read| (read.rec.fragment_idx(), read.rec.idx()));
    let mut fragments = Vec::with_capacity(reads.len());
    let mut reads = reads.into_iter().peekable();
    while let Some(read) = reads.next() {
        let fragment = read.rec.fragment_idx();
        let mut mates: SmallVec<PlacedRead<'store>, MAX_MATES> = SmallVec::new();
        mates.push(read);
        while let Some(mate) = reads.next_if(|next| next.rec.fragment_idx() == fragment) {
            mates.push(mate);
        }
        fragments.push(PlacedFragment::of(mates, overlaps, focus, counts));
    }
    fragments
}
