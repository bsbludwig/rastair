//! Re-score indel chains together when the two strands
//! imply a common genomic edit. The retained chains still supply the SNV
//! cascade with its original neighbours.

use super::*;
use crate::call::{
    pair_hmm::Cluster,
    pileup::{
        from_seqair::placement::{MAX_PLACEMENT_SPAN, canonical, reconcile},
        indels::IndelData,
    },
};
use color_eyre::eyre::OptionExt as _;
use std::collections::BTreeMap;

struct Link {
    first: usize,
    last: usize,
    inferred: Event,
}

fn links(segment: &Segment, columns: &[PileupMetrics], chains: &[&IndelChain]) -> Vec<Link> {
    let mut observations = Vec::new();
    for (chain, data) in chains.iter().enumerate() {
        for event in &data.events {
            let counts = columns
                .binary_search_by_key(&event.anchor, |p| p.pos)
                .ok()
                .and_then(|i| columns.get(i))
                .and_then(|p| p.indel_data.as_ref())
                .and_then(|data| {
                    data.counts.alleles.iter().find(|a| Some(&a.allele) == event.allele.as_indel())
                });
            let balance = counts.map(|c| i64::from(c.strands.ot) - i64::from(c.strands.ob));
            if let Some(balance) = balance.filter(|&b| b != 0) {
                observations.push((event, chain, balance));
            }
        }
    }
    observations.sort_by_key(|(event, _, _)| event.anchor);
    let mut links = Vec::new();
    for (i, &(left, first, balance)) in observations.iter().enumerate() {
        for &(right, last, other) in observations.iter().skip(i + 1) {
            if right.anchor.as_u32() - left.anchor.as_u32() > MAX_PLACEMENT_SPAN {
                break;
            }
            if balance.signum() == other.signum() {
                continue;
            }
            let (top, bottom) = if balance > 0 { (left, right) } else { (right, left) };
            if let Some(inferred) =
                reconcile(segment, top, bottom).and_then(|edit| canonical(segment, &edit))
            {
                links.push(Link { first, last, inferred });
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
    let chains: Vec<_> = held.parts.iter().flat_map(|part| &part.indel_chains).collect();
    let links = links(segment, columns, &chains);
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
        let part = held
            .parts
            .iter()
            .find(|part| part.columns.contains(first) && part.columns.contains(last));
        let mut fetched = None;
        if part.is_none() || !new.is_empty() {
            let mut engine = fetch(readers, segment, *first, *last, params)?;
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
        let records: Vec<_> = engine.records_overlapping(*first, *last).collect();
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
            records.into_iter(),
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
