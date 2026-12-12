//! Re-score indel chains together when the two strands
//! imply a common genomic edit. The retained chains still supply the SNV
//! cascade with its original neighbours.

mod spellings;

use super::*;
use crate::call::{
    pair_hmm::Cluster,
    pileup::{
        from_seqair::placement::{MAX_PLACEMENT_SPAN, canonical, reconcile},
        indels::{IndelAllele, IndelData, Scored},
    },
};
use color_eyre::eyre::OptionExt as _;
use seqair::bam::RecordRef;
use seqair_types::{IupacBase, Strand};
use std::collections::{BTreeMap, HashMap};

/// Two chains, `first <= last`, joined by the edit both strands imply.
struct Link {
    first: usize,
    last: usize,
    inferred: Event,
}

impl Link {
    /// An event of one chain may lie past the first event of a later chain,
    /// so the leftmost of two events need not belong to the lower chain.
    fn new(a: usize, b: usize, inferred: Event) -> Self {
        Self { first: a.min(b), last: a.max(b), inferred }
    }
}

struct Seed<'a> {
    event: &'a Event,
    chain: usize,
    balance: i64,
    exclusive: bool,
    min_fragments: u32,
}

/// Only a read carrying the nominated insertion, with uninterrupted alignment
/// on both sides, can supply the sequence between these reference flanks.
fn inserted_window<'a>(
    rec: RecordRef<'a, RastairReadExtras>,
    event: &Event,
    left: Pos0,
    right: Pos0,
) -> Option<&'a [IupacBase]> {
    let IndelAllele::Insertion(inserted) = event.allele.as_indel()? else { return None };
    let mut pairs = rec
        .slim()
        .aligned_pairs(rec.store())
        .inspect_err(|error| warn!(?error, "Could not read insertion CIGAR"))
        .ok()?
        .matches_only()
        .skip_while(|p| p.rpos < left);
    let start = pairs.next()?;
    if start.rpos != left {
        return None;
    }
    let q = start.qpos.as_usize();
    for r in left.as_u32() + 1..=right.as_u32() {
        let p = pairs.next()?;
        let delta = usize::try_from(r - left.as_u32()).ok()?;
        let shift = if r > event.anchor.as_u32() { inserted.len() } else { 0 };
        if p.rpos.as_u32() != r || p.qpos.as_usize() != q + delta + shift {
            return None;
        }
    }
    let cut = q + usize::try_from(event.anchor.as_u32() - left.as_u32()).ok()? + 1;
    let seq = rec.seq();
    if !seq.get(cut..cut + inserted.len())?.iter().map(|b| b.to_base()).eq(inserted.iter().copied())
    {
        return None;
    }
    let length = usize::try_from(right.as_u32() - left.as_u32()).ok()? + 1 + inserted.len();
    seq.get(q..q + length)
}

impl Seed<'_> {
    /// A fragment votes for one complete spelling. Disagreeing overlapping
    /// mates abstain, and a tie cannot nominate a haplotype.
    fn spelling(
        &self,
        held: &HeldReads,
        left: Pos0,
        right: Pos0,
        strand: Strand,
    ) -> Option<Vec<Base>> {
        let anchor = self.event.anchor;
        let engine = &held.parts.iter().find(|part| part.columns.contains(&anchor))?.engine;
        let mut fragments = HashMap::new();
        for rec in
            engine.records_overlapping(anchor, anchor).filter_map(|i| engine.store().record(i))
        {
            if rec.extra().strand != Some(strand) {
                continue;
            }
            if let Some(seq) = inserted_window(rec, self.event, left, right) {
                fragments
                    .entry(rec.fragment_idx())
                    .and_modify(|other| {
                        if *other != Some(seq) {
                            *other = None;
                        }
                    })
                    .or_insert(Some(seq));
            }
        }
        let mut counts = HashMap::new();
        let n = fragments.len();
        for seq in fragments.into_values().flatten() {
            *counts.entry(seq).or_insert(0_usize) += 1;
        }
        let (seq, count) = counts.into_iter().max_by_key(|&(_, count)| count)?;
        (count > n / 2 && count >= self.min_fragments as usize)
            .then(|| seq.iter().map(|b| b.to_base()).collect())
    }
}

fn links(
    segment: &Segment,
    columns: &[PileupMetrics],
    chains: &[&IndelChain],
    held: &HeldReads,
    floor: CandidateFloor,
) -> Vec<Link> {
    let mut observations = Vec::new();
    for (chain, data) in chains.iter().enumerate() {
        for event in &data.events {
            let Some(column) = columns
                .binary_search_by_key(&event.anchor, |p| p.pos)
                .ok()
                .and_then(|i| columns.get(i))
            else {
                continue;
            };
            let counts = column.indel_data.as_ref().and_then(|data| {
                data.counts.alleles.iter().find(|a| Some(&a.allele) == event.allele.as_indel())
            });
            if let Some(counts) = counts {
                let balance = i64::from(counts.strands.ot) - i64::from(counts.strands.ob);
                if balance == 0 {
                    continue;
                }
                observations.push(Seed {
                    event,
                    chain,
                    balance,
                    exclusive: balance.abs() == i64::from(counts.total),
                    min_fragments: floor.at(column.pos_metrics.depth),
                });
            }
        }
    }
    observations.sort_by_key(|s| s.event.anchor);
    let mut links = Vec::new();
    for (i, left) in observations.iter().enumerate() {
        for right in observations.iter().skip(i + 1) {
            if right.event.anchor.as_u32() - left.event.anchor.as_u32() > MAX_PLACEMENT_SPAN {
                break;
            }
            if left.balance.signum() == right.balance.signum() {
                continue;
            }
            let (top, bottom) = if left.balance > 0 { (left, right) } else { (right, left) };
            let inferred = reconcile(segment, top.event, bottom.event, |start, end| {
                if !top.exclusive || !bottom.exclusive {
                    return None;
                }
                Some((
                    top.spelling(held, start, end, Strand::OT)?,
                    bottom.spelling(held, start, end, Strand::OB)?,
                ))
            });
            if let Some(inferred) = inferred.and_then(|edit| canonical(segment, &edit)) {
                links.push(Link::new(left.chain, right.chain, inferred));
            }
        }
    }
    links.sort_by_key(|link| (link.first, link.last));
    links
}

struct Region {
    first: Pos0,
    last: Pos0,
    events: SmallVec<Event, MAX_EVENTS>,
}

impl Region {
    fn new(segment: &Segment, chains: &[&IndelChain], links: &[Link]) -> Option<Self> {
        let mut events = SmallVec::new();
        let mut canonical_events = Vec::new();
        let first = *chains.first()?.positions.first()?;
        let last = *chains.last()?.positions.last()?;
        for chain in chains {
            for event in &chain.events {
                if !Cluster::admits(&events, event) {
                    return None;
                }
                canonical_events.push(canonical(segment, event)?);
                events.push(event.clone());
            }
        }
        for link in links {
            if canonical_events.contains(&link.inferred) {
                continue;
            }
            if !(first..=last).contains(&link.inferred.anchor)
                || !Cluster::admits(&events, &link.inferred)
            {
                return None;
            }
            canonical_events.push(link.inferred.clone());
            events.push(link.inferred.clone());
        }
        if last.as_u32() - first.as_u32() > MAX_PLACEMENT_SPAN {
            return None;
        }
        Some(Self { first, last, events })
    }
}

/// Fetch a small window only when a new anchor needs its original pileup, or
/// when a cluster straddles two disjoint seqair sub-segments.
fn fetch(
    reader: &mut SeqairReaders,
    segment: &Segment,
    first: Pos0,
    last: Pos0,
    params: &PileupMappingParams,
) -> Result<PileupEngine<RastairReadExtras>> {
    let reader = reader.inner_mut();
    let opts = SegmentOptions::new(NonZeroU32::MAX).without_byte_budget();
    let range = reader
        .segments((segment.range.region.contig.as_str(), (first..=last).into()), opts)?
        .next()
        .ok_or_eyre("missing placement window")?;
    let mut guard = reader.pileup(&range, params.max_coverage.depth_limit()).run()?;
    if params.rescue_soft_clip_cpg {
        guard.set_soft_clip_overhang(1);
    }
    Ok(guard.into_inner())
}

fn regions(
    segment: &Segment,
    chains: &[&IndelChain],
    links: &[Link],
) -> Result<(Vec<Region>, usize)> {
    let mut remaining = links;
    let mut regions = Vec::new();
    let mut overflow = 0;
    while let Some(link) = remaining.first() {
        let mut last = link.last;
        let count = remaining
            .iter()
            .take_while(|l| {
                if l.first > last {
                    return false;
                }
                last = last.max(l.last);
                true
            })
            .count();
        let (connected, tail) = remaining.split_at(count);
        remaining = tail;
        let component = chains.get(link.first..=last).ok_or_eyre("missing placement chains")?;
        if let Some(region) = Region::new(segment, component, connected) {
            regions.push(region);
        } else {
            overflow += 1;
        }
    }
    Ok((regions, overflow))
}

pub(super) fn rescore(
    readers: &mut SeqairReaders,
    segment: &Rc<Segment>,
    columns: &mut Vec<PileupMetrics>,
    held: &HeldReads,
    params: &PileupMappingParams,
) -> Result<()> {
    let chains: Vec<_> = held.parts.iter().flat_map(|part| &part.placement_chains).collect();
    let links = links(segment, columns, &chains, held, params.indel_floor);
    let (regions, overflow) = regions(segment, &chains, &links)?;
    if regions.is_empty() && overflow == 0 {
        return Ok(());
    }
    let mut scratch = ColumnScratch::default();
    let mut added = BTreeMap::new();
    let mut entropy = SlidingEntropy::new(segment);
    let mut input_records = 0;
    let mut scored_fragments = 0;
    let mut event_count = 0;
    let mut unresolved = 0;
    let mut incomplete_window = 0;
    for region in &regions {
        let Region { first, last, events } = region;
        let lookup = |pos| columns.binary_search_by_key(&pos, |p| p.pos).ok();
        let mut new: BTreeMap<_, Option<PileupMetrics>> = events
            .iter()
            .filter(|e| lookup(e.anchor).is_none())
            .map(|e| (e.anchor, None))
            .collect();
        let Some(reach) = events_reach(events) else { continue };
        let part = held.parts.iter().find(|part| {
            part.columns.contains(reach.start()) && part.columns.contains(reach.end())
        });
        let mut fetched = None;
        if part.is_none() || !new.is_empty() {
            let mut engine = fetch(readers, segment, *reach.start(), *reach.end(), params)?;
            if !new.is_empty() {
                while let Some(col) = engine.pileups() {
                    if let Some(dest) = new.get_mut(&col.pos()) {
                        let draft = ColumnDraft::accumulate(
                            &col,
                            Rc::clone(segment),
                            params,
                            &mut scratch,
                        )?;
                        let h = entropy.entropy_at(draft.idx());
                        *dest = Some(draft.finish(h)?);
                    }
                }
                if new.values().any(Option::is_none) {
                    unresolved += 1;
                    continue;
                }
            }
            fetched = Some(engine);
        }
        let engine = part
            .map(|part| &part.engine)
            .or(fetched.as_ref())
            .ok_or_eyre("missing placement reads")?;
        let store = engine.store();
        let records: Vec<_> = engine.records_overlapping(*reach.start(), *reach.end()).collect();
        // The mask has to cover the full read window, including soft clips.
        let mut lo = first.as_u64();
        let mut hi = last.as_u64();
        for rec in records.iter().filter_map(|&i| store.record(i)) {
            lo = lo.min(rec.pos.as_u64().saturating_sub(u64::from(rec.leading_soft_clip)));
            hi = hi.max(rec.end_pos.as_u64() + u64::from(rec.trailing_soft_clip));
        }
        let left = columns.partition_point(|p| p.pos.as_u64() < lo);
        let right = columns.partition_point(|p| p.pos.as_u64() <= hi);
        let context = ClusterContext::new(
            store,
            segment,
            params,
            columns.get(left..right).ok_or_eyre("invalid placement mask window")?,
        );
        let mut positions: Vec<_> = events.iter().map(|e| e.anchor).collect();
        positions.sort_unstable();
        positions.dedup();
        let mut targets = Vec::with_capacity(positions.len());
        for pos in positions {
            let mut column = lookup(pos)
                .and_then(|i| columns.get(i))
                .cloned()
                .or_else(|| new.remove(&pos).flatten())
                .ok_or_eyre("missing placement column")?;
            // Stage the result locally. A failed alignment or unresolved
            // verdict must preserve every original record of the region.
            column.indel_data.get_or_insert_with(|| Box::new(IndelData::default())).scored = None;
            targets.push(column);
        }
        let indices: Vec<_> = (0..targets.len()).collect();
        event_count += events.len();
        input_records += records.len();
        score_cluster(
            &mut targets,
            &indices,
            events.clone(),
            ClusterPass::Indels,
            records.iter().copied(),
            &context,
            &mut scratch,
        );
        flush_clusters(&mut targets, &mut scratch);
        // All staged columns share this matrix. The standard scorer may
        // omit an edit beyond the reference spanned by usable fragments.
        // A placement verdict is valid only in the original event numbering.
        let Some(scored) =
            targets.first().and_then(|p| p.indel_data.as_ref()).and_then(|d| d.scored.as_ref())
        else {
            unresolved += 1;
            continue;
        };
        if scored.scores.cluster().events() != events.as_ref() {
            incomplete_window += 1;
            continue;
        }
        scored_fragments += scored.scores.reads().len();
        if let Some(resolved) = spellings::resolve(
            &scored.scores,
            segment,
            records.into_iter().filter_map(|idx| store.record(idx)),
            params.variant_calling.conversion_efficiency,
        ) {
            let resolved = Arc::new(resolved);
            for p in &mut targets {
                if let Some(data) = p.indel_data.as_deref_mut() {
                    data.scored = Some(Scored::new(Arc::clone(&resolved), p.pos));
                }
            }
        }
        for column in targets {
            if let Ok(i) = columns.binary_search_by_key(&column.pos, |p| p.pos) {
                columns.get_mut(i).ok_or_eyre("missing placement owner")?.indel_data =
                    column.indel_data;
            } else {
                added.insert(column.pos, column);
            }
        }
    }
    debug!(target: "rastair::indel_placement", regions=regions.len(), overflow, unresolved,
        events=event_count, input_records, scored_fragments, incomplete_window, "placement regions");
    if !added.is_empty() {
        columns.extend(added.into_values());
        columns.sort_unstable_by_key(|p| p.pos);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        call::{pair_hmm::Allele, test_helpers::pos0},
        call_reads::hts_utils::tests::test_segment,
    };
    use color_eyre::Result;

    /// `regions` merges links while their chains overlap, so a link from a
    /// later chain to an earlier one would never be consumed.
    #[test]
    fn a_link_from_a_later_chain_to_an_earlier_one_forms_a_region() -> Result<()> {
        let segment = test_segment(b"ACGTACGTACGTACGTACGT");
        let chain = |pos| IndelChain { positions: vec![pos0(pos)], events: SmallVec::new() };
        let chains = [chain(101), chain(104)];
        let chains: Vec<_> = chains.iter().collect();
        let deletion = IndelAllele::Deletion(std::iter::once(Base::C).collect());
        let inferred = Event { anchor: pos0(102), allele: Allele::Indel(deletion) };
        let (regions, overflow) = regions(&segment, &chains, &[Link::new(1, 0, inferred)])?;
        assert_eq!((regions.len(), overflow), (1, 0));
        Ok(())
    }
}
