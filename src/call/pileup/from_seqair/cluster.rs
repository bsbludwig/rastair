//! A cluster scored by the pair-HMM, and its scores handed to its columns.
//!
//! [`score_cluster`] scores a cluster once through the sub-segment's
//! [`ClusterContext`], over the reads `records_overlapping(first, last)`
//! returns; the engine's store stays valid until it is reclaimed. Every column
//! of a cluster shares its `Arc<HaplotypeScores>`.
//!
//! - [`WindowMask`]: positions of the sub-segment's kept columns with at least
//!   `MIN_READS` reads of a base TAPS cannot explain are `Base::Unknown` in the
//!   haplotype window, which compair matches to any base. A `T` over a `C`
//!   counts only on OB and an `A` over a `G` only on OT, so methylation never
//!   masks. Without it a nearby SNV absent from every haplotype is charged to
//!   the reads carrying it, and a stray indel allele that absorbs the mismatch
//!   gets the credit.
//! - The reads are not the column's counted ones: both mates of a pair as one
//!   [`HaplotypeFragment`]. Where the mates overlap they are one read, read 1
//!   and then read 2's bases outside it, joined at the shift where the two
//!   sequences agree, the better-quality base where they disagree
//!   ([`PlacedRead::join`]), so the molecule is scored once
//!   and a tract that a mate's end falls in is counted whole, which two reads
//!   with free ends cannot do; apart, they are two reads of one fragment.
//!   `--keep-overlapping-reads` scores both mates whole instead, as the
//!   columns then count them. MAPQ at least the
//!   column minimum, a known strand, soft clips included where the segment's
//!   reference reaches them, from the store seqair loaded under
//!   `--max-coverage`, with no further thinning. Mates guessed onto
//!   different strands cannot share one haplotype's score; the mate reaching
//!   further stands for such a fragment.

use super::{ClusterPass, ColumnScratch, gpu};
use crate::call::pileup::indels::Scored;
use crate::{
    call::{
        pair_hmm::{
            self, Event, HaplotypeFragment, HaplotypeRead, HaplotypeScores, MAX_EVENTS, MAX_MATES,
            Prepared,
        },
        phasing::FragmentId,
        process::PileupMappingParams,
    },
    metrics::PileupMetrics,
    sequence::{RastairReadExtras, Segment},
    vcf::CpgSide,
};
use seqair::bam::{RecordIdx, RecordRef, record_store::RecordStore};
use seqair_types::{Base, BaseQuality, MappingQuality, Offset, Pos0, SmallVec, Strand};
use std::{cmp::Ordering, ops::Range, sync::Arc};
use tracing::{trace, warn};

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
    let prepared = prepare_cluster(context, spanning, events);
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
/// queued against.
pub(crate) fn flush_clusters(pileups: &mut [PileupMetrics], scratch: &mut ColumnScratch) {
    if let Some(batch) = scratch.gpu.as_mut() {
        batch.flush(pileups, &mut scratch.haplotypes);
    }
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
}

impl<'a> ClusterContext<'a> {
    /// `columns` are the sub-segment's drafted columns, which the mask is built from.
    pub(crate) fn new(
        store: &'a RecordStore<RastairReadExtras>,
        segment: &'a Segment,
        params: &'a PileupMappingParams,
        columns: &[PileupMetrics],
    ) -> Self {
        Self { store, segment, params, mask: WindowMask::new(columns) }
    }
}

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
    prepare_cluster(context, spanning, events)?.align(scratch)
}

/// [`haplotype_scores`] up to the alignment.
fn prepare_cluster(
    context: &ClusterContext<'_>,
    spanning: impl Iterator<Item = RecordIdx>,
    events: SmallVec<Event, MAX_EVENTS>,
) -> Option<Prepared> {
    if events.is_empty() {
        return None;
    }
    let ClusterContext { store, segment, mask, params } = context;
    // A substitution scored as an event is no unexplained mismatch.
    let events_here: SmallVec<Pos0, MAX_EVENTS> = events
        .iter()
        .filter(|event| event.allele.as_indel().is_none())
        .map(|event| event.anchor)
        .collect();
    let fragments = spanning_reads(store, spanning, segment, params.keep_overlapping_reads);
    let placed = || fragments.iter().flat_map(|fragment| fragment.reads.iter());
    let window_start = placed().map(|r| r.start).min()?;
    let window_end = placed().map(|r| r.end).max()?;
    let reference = segment
        .sequence
        .get(segment.pos_to_idx(window_start).ok()?..=segment.pos_to_idx(window_end).ok()?)?;
    let genomic = |i: usize| window_start.checked_add_offset(Offset::new(i64::try_from(i).ok()?));
    let window: Vec<Base> = reference
        .iter()
        .enumerate()
        .map(|(i, &b)| {
            let masked =
                genomic(i).is_some_and(|pos| mask.contains(pos) && !events_here.contains(&pos));
            if masked { Base::Unknown } else { Base::from(b) }
        })
        .collect();
    let fragments: Vec<_> =
        fragments.iter().filter_map(|fragment| fragment.haplotype_fragment(window_start)).collect();
    pair_hmm::prepare(
        &window,
        window_start,
        events,
        fragments,
        params.variant_calling.conversion_model(),
    )
}

/// A read spanning the column, placed on the genome: where its first and last
/// scored bases sit, and which of its stored bases are scored, with its
/// mate's bases joined on where the pair overlaps.
pub(super) struct PlacedRead<'store> {
    pub(super) rec: RecordRef<'store, RastairReadExtras>,
    strand: Strand,
    pub(super) start: Pos0,
    pub(super) end: Pos0,
    pub(super) bases: Range<usize>,
    joined: Option<Joined<'store>>,
    /// The lower of the mates' once joined: a pair is mismapped when either is.
    mapq: MappingQuality,
}

/// Read 2 joined onto read 1 where the pair overlaps: its bases before read
/// 1's first base and after its last are added, and where both mates read a
/// base and disagree the better-quality one is taken, or neither when they
/// are as good. The pair is one molecule, and one sequence counts a tract
/// that a mate's end falls in whole, which two reads with free ends cannot.
struct Joined<'store> {
    rec: RecordRef<'store, RastairReadExtras>,
    /// Read 1's base that read 2's first stored base sits on.
    shift: i64,
    /// Read 2's stored bases, as [`PlacedRead::bases`].
    bases: Range<usize>,
    head: Range<usize>,
    tail: Range<usize>,
}

/// Shifts tried either side of the aligner's for where read 2 starts on
/// read 1: an indel one mate's alignment places and the other's does not
/// moves it by the indel's length.
const SHIFT_SEARCH: i64 = 8;
/// The fewest bases two mates must share to be joined.
const MIN_OVERLAP: i64 = 10;
/// The share of shared bases that may disagree, sequencing error on either
/// mate, for the mates to be joined.
const MAX_DISAGREEMENT: f64 = 0.1;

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
    /// its mate's joined on where the pair overlaps.
    pub(super) fn bases_and_quals(&self) -> Option<(Vec<Base>, Vec<BaseQuality>)> {
        let own =
            (self.rec.seq().get(self.bases.clone())?, self.rec.qual().get(self.bases.clone())?);
        let Some(joined) = &self.joined else {
            return Some((own.0.iter().map(|b| b.to_base()).collect(), own.1.to_vec()));
        };
        let (other, other_quals) = (joined.rec.seq(), joined.rec.qual());
        let part = |range: &Range<usize>| {
            Some((other.get(range.clone())?, other_quals.get(range.clone())?))
        };
        let (head, tail) = (part(&joined.head)?, part(&joined.tail)?);
        let at = |i: usize| {
            let j = usize::try_from(i64::try_from(i).ok()? - joined.shift).ok()?;
            let j = joined.bases.start.checked_add(j)?;
            // Read 2's bases outside its own range are not its; the join
            // placed only those between head and tail on read 1.
            (joined.bases.contains(&j)).then(|| other.get(j).zip(other_quals.get(j)))?
        };
        let mut bases = Vec::with_capacity(head.0.len() + own.0.len() + tail.0.len());
        let mut quals = Vec::with_capacity(bases.capacity());
        bases.extend(head.0.iter().map(|b| b.to_base()));
        quals.extend_from_slice(head.1);
        for (i, (&base, &qual)) in own.0.iter().zip(own.1).enumerate() {
            let (base, qual) = match at(i) {
                Some((&mate_base, &mate_qual)) if mate_base != base => {
                    match mate_qual.get().cmp(&qual.get()) {
                        Ordering::Greater => (mate_base.to_base(), mate_qual),
                        Ordering::Less => (base.to_base(), qual),
                        Ordering::Equal => (Base::Unknown, qual),
                    }
                }
                _ => (base.to_base(), qual),
            };
            bases.push(base);
            quals.push(qual);
        }
        bases.extend(tail.0.iter().map(|b| b.to_base()));
        quals.extend_from_slice(tail.1);
        Some((bases, quals))
    }

    fn haplotype_read(&self, window_start: Pos0) -> Option<HaplotypeRead> {
        let (bases, quals) = self.bases_and_quals()?;
        HaplotypeRead::new(
            &bases,
            &quals,
            i32::try_from((self.start - window_start).get()).ok().filter(|&offset| offset >= 0)?,
            self.strand,
        )
        .inspect_err(|error| warn!(%error, pos = %self.start, "Read not scored by the pair-HMM"))
        .ok()
    }

    /// This read, read 1, with `second`, read 2, joined on where they
    /// overlap, as one sequence: read 2's bases before read 1 and after it,
    /// and the better-quality base where they disagree, at
    /// the shift where the two sequences agree best, tried
    /// [`SHIFT_SEARCH`] bases either side of the aligner's. The aligner's own
    /// coordinates are not trusted at the junction: a mate's end is where it
    /// spells an indel as mismatches or a clip, and joining there would put
    /// an indel into the molecule that is not in it. Both, apart, when the
    /// mates are disjoint; the mate reaching further alone when no shift
    /// makes them agree.
    fn join(mut self, second: PlacedRead<'store>) -> SmallVec<PlacedRead<'store>, MAX_MATES> {
        let apart = second.start.as_u64() > self.end.as_u64().saturating_add(1)
            || second.end.as_u64().saturating_add(1) < self.start.as_u64();
        if apart {
            return [self, second].into_iter().collect();
        }
        let furthest = |a: Self, b: Self| -> SmallVec<Self, MAX_MATES> {
            [a, b].into_iter().max_by_key(|read| read.end).into_iter().collect()
        };
        let (Some(own), Some(other)) =
            (self.rec.seq().get(self.bases.clone()), second.rec.seq().get(second.bases.clone()))
        else {
            return furthest(self, second);
        };
        let len = |bases: &[seqair_types::IupacBase]| i64::try_from(bases.len()).unwrap_or(0);
        let (len1, len2) = (len(own), len(other));
        let signed = |pos: Pos0| i64::try_from(pos.as_u64()).unwrap_or(i64::MAX);
        let estimate = signed(second.start).saturating_sub(signed(self.start));
        // Where read 2's first base sits on read 1, and how many shared
        // bases disagree there.
        let disagreement = |shift: i64| {
            let (from, to) = (shift.max(0), (shift.saturating_add(len2)).min(len1));
            let overlap = to - from;
            if overlap < MIN_OVERLAP {
                return None;
            }
            let base = |bases: &[seqair_types::IupacBase], i: i64| {
                usize::try_from(i).ok().and_then(|i| bases.get(i)).map(|b| b.to_base())
            };
            let mismatches = (from..to)
                .filter(|&i| {
                    let (a, b) = (base(own, i), base(other, i - shift));
                    a.zip(b).is_none_or(|(a, b)| a != b || a == Base::Unknown)
                })
                .count();
            Some((mismatches, overlap))
        };
        let agreed = (estimate.saturating_sub(SHIFT_SEARCH)
            ..=estimate.saturating_add(SHIFT_SEARCH))
            .filter_map(|shift| {
                disagreement(shift).map(|(mismatches, overlap)| (mismatches, overlap, shift))
            })
            .min_by_key(|&(mismatches, _, shift)| (mismatches, (shift - estimate).abs()))
            .filter(|&(mismatches, overlap, _)| {
                f64::from(u32::try_from(mismatches).unwrap_or(u32::MAX))
                    <= MAX_DISAGREEMENT * f64::from(u32::try_from(overlap).unwrap_or(u32::MAX))
            });
        let Some((_, _, shift)) = agreed else {
            trace!(pos = %self.start, "Mates do not agree where they overlap: the one reaching further is scored");
            return furthest(self, second);
        };
        let stored = |from: i64, to: i64| -> Range<usize> {
            let at =
                |i: i64| usize::try_from(i).map_or(second.bases.start, |i| second.bases.start + i);
            if to > from { at(from)..at(to) } else { 0..0 }
        };
        let head = stored(0, -shift);
        let tail = stored(len1 - shift, len2);
        if second.mapq.as_byte() < self.mapq.as_byte() {
            self.mapq = second.mapq;
        }
        // The added bases are placed by the shift, not by read 2's alignment;
        // its own span still bounds the window, in case they hold a deletion.
        let offset = |by: usize| Offset::new(i64::try_from(by).unwrap_or(i64::MAX));
        self.start = self
            .start
            .checked_sub_offset(offset(head.len()))
            .unwrap_or(self.start)
            .min(second.start);
        self.end =
            self.end.checked_add_offset(offset(tail.len())).unwrap_or(self.end).max(second.end);
        self.joined = Some(Joined { rec: second.rec, shift, head, tail, bases: second.bases });
        std::iter::once(self).collect()
    }
}

/// A fragment's reads placed on the genome: a read on its own, or both mates
/// of a pair.
pub(super) struct PlacedFragment<'store> {
    pub(super) reads: SmallVec<PlacedRead<'store>, MAX_MATES>,
}

impl<'store> PlacedFragment<'store> {
    /// The reads of one fragment as the pair-HMM scores them: a pair joined
    /// where it overlaps ([`PlacedRead::join`]), so every base of the
    /// molecule is scored once, as the columns count it, unless
    /// `keep_overlap`. Mates of different strands, which a motif guess can
    /// give, cannot share one haplotype's score: the mate reaching further
    /// stands for the fragment.
    fn of(reads: SmallVec<PlacedRead<'store>, MAX_MATES>, keep_overlap: bool) -> Self {
        let strands_agree = reads.first().map(|r| r.strand) == reads.get(1).map(|r| r.strand);
        if reads.len() != 2 || !strands_agree {
            if reads.len() > 1 {
                trace!(
                    "Mates of different strands, or over two: the one reaching further is scored"
                );
                let furthest = reads.into_iter().max_by_key(|read| read.end);
                return Self { reads: furthest.into_iter().collect() };
            }
            return Self { reads };
        }
        if keep_overlap {
            return Self { reads };
        }
        let mut reads = reads.into_iter();
        let (Some(a), Some(b)) = (reads.next(), reads.next()) else {
            return Self { reads: SmallVec::new() };
        };
        let (first, second) = if a.rec.flags.is_second_in_template() { (b, a) } else { (a, b) };
        Self { reads: first.join(second) }
    }

    /// The fragment as the kernel scores it: its mates placed on the window,
    /// named by the qname hash, at the lower of its mates' MAPQ. `None` when
    /// no mate can be placed.
    fn haplotype_fragment(&self, window_start: Pos0) -> Option<HaplotypeFragment> {
        let mates: SmallVec<HaplotypeRead, MAX_MATES> =
            self.reads.iter().filter_map(|read| read.haplotype_read(window_start)).collect();
        if mates.is_empty() {
            return None;
        }
        let first = self.reads.first()?;
        let mapq = self.reads.iter().map(|read| read.mapq).min_by_key(|mapq| mapq.as_byte())?;
        Some(HaplotypeFragment::new(mates, first.rec.qname_hash().map(FragmentId::of), mapq))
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
    keep_overlap: bool,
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
        fragments.push(PlacedFragment::of(mates, keep_overlap));
    }
    fragments
}
