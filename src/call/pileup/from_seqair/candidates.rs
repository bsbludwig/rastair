//! Which alleles a cluster scores, and which columns form one.
//!
//! Indel columns are not scored while they are built. After a sub-segment's
//! column loop, kept indel columns within `CLUSTER_GAP` of each other, or
//! whose candidate alleles touch one tandem tract, form a cluster (chained, so
//! it can be longer; [`cluster_chains`]). A segment or sub-segment edge still
//! cuts a cluster, so a tract that crosses one is scored in two pieces; the
//! exposure is the tract's length, no longer `CLUSTER_GAP`.
//!
//! - [`cluster_candidates`]: a cluster's events are its columns' alleles
//!   [`CandidateFloor`] admits (`--min-indel-ao`), ranked by read count, then
//!   anchor, then `allele_order` (insertions first), as many as
//!   `Cluster::admits`: at most `MAX_EVENTS`, and two per anchor, since a
//!   third could not share a pair with the other two and would take a
//!   neighbour's slot without ever being called. That ranking is record
//!   order: `Cluster::events`, `EventIdx`, the calls and the `ALT` column keep
//!   it. An allele not ranked in is never called. An SNV cluster holds
//!   `SNV_CLUSTER_EVENTS` (three): the engine forests were trained on those.
//! - An indel that makes or holds a methylated CpG is spelled differently by
//!   OT and OB reads, often at different anchors, and neither spelling is the
//!   allele. `strand_merged_alleles` adds the allele a pair of an OT-only
//!   and an OB-only candidate merge into, with both their reads; a candidate
//!   is a twin once. Where reads spell that allele too, twins of three reads
//!   or more are dropped as its converted readings; otherwise they stay, as a
//!   merge of single reads in a CpG-rich tract is often wrong. Its anchor may
//!   hold no column, as no read spells it; `process::pileups` then inserts an
//!   empty one to write its record (and drops the event where the anchor
//!   falls outside the sub-segment). That column has no pileup: it is no
//!   CpG-only record, and the phasing depth guard sees depth 0 there. The SNV
//!   pass's indel context sees the spellings, not the merge. Debug lines `strand-merged candidate` under
//!   `RASTAIR_LOG=rastair::pair_hmm::verdict=debug` show each merge.
//! - The merge compares haplotypes of the reference with each spelling's
//!   indel, so a spelling whose reads also need a mismatch beside the gap
//!   never merges: deleting the `A` of `CAG` makes `CG`, which methylated OT
//!   reads show as `TG` and the aligner writes as the `C` deleted beside an
//!   `A>T`. Such a fragment is counted for the indel its bases show under
//!   TAPS, at that indel's anchor (`IndelCounts::readings`, read in
//!   `column.rs`), not for its spelling; the reading is a candidate like any
//!   other, and merges with the other strand's spelling. A fragment counts
//!   once for an allele, as its mates may spell it at two columns, one of
//!   them as a reading, and a reading's floor is the higher of its column's
//!   and that at its anchor.
//! - An allele under a floor of `min_reads`, at its column's depth and at
//!   the run's ([`IndelRecount::in_run`]; at most 40x deep at the default),
//!   is recounted ([`IndelRecount`], `--indel-recount`): a true
//!   indel's second fragment often holds it in a soft clip, as mismatches,
//!   or ends inside its tract, so the aligner writes no indel and the allele
//!   misses the floor by one fragment. `cluster::recounted_support` scores
//!   the fragments with a CIGAR indel there, or whose bases differ from the
//!   reference in the allele's tract widened by its length and
//!   `RECOUNT_REACH` (mismatches weighted by quality, TAPS conversions not
//!   counted, a clip ending there counting in full), on the reference with
//!   and without the allele; its support is the number that fit the allele
//!   better by the threshold, its MAPQ / 10 capping it, when that is more
//!   than its spellings and readings. A fragment with a TAPS reading of it
//!   has a CIGAR indel, so it is scored too, and the pair-HMM explains its
//!   conversion. An allele overlapping one that reached its
//!   floor is not recounted, as that allele's clipped fragments fit its
//!   parts too, and a recounted allele ranks after every allele at its
//!   floor. The recount runs in the column loop on CPU, so a `--gpu` run
//!   admits the same events. The SNV pass's indel context leaves it out:
//!   the engine forests were trained on spelled contexts.
//! - [`cascade_events`] admits an SNV alt to the SNV engine (see
//!   `call::process::pileups`): of the alts the first-stage forest scores at
//!   [`CASCADE_MIN_SCORE`] or more, the two it scores highest. An SNV within
//!   `CLUSTER_GAP` of an indel chain joins the chain's events as context ([`snv_clusters`]); such a cluster
//!   ([`ClusterPass::Snvs`]) fills `snv_scores` and never writes an indel
//!   record.
//! - Each SNV column is scored with its nearest neighbours ([`snv_clusters`]),
//!   so its record does not depend on which side they lie. A record's `GL`
//!   holds the cluster's other events at their calls: an event scored beside
//!   a linked neighbour has `0/0` far less likely than one scored alone
//!   (PL 255 against about 90 at 32x), and a chain cut left to right would
//!   give that to the events on one side of the cut only. Columns with one
//!   neighbourhood share a cluster, so only chains of more events than a
//!   cluster holds cost more.

use super::cluster::{event_footprint, tandem_runs};
use crate::call::phasing::FragmentId;
use crate::call::pileup::indels::{IndelAllele, IndelAlleleCounts, strand_merged};
use crate::sequence::ReferenceWindow;
use crate::{
    call::pair_hmm::{Allele, Cluster, Event, MAX_EVENTS, SNV_CLUSTER_EVENTS},
    metrics::{Alt, PileupMetrics, ml::features::orientation::Orientation},
    utils::ByStrand,
};
use seqair_types::{Base, Pos0, SmallVec, Strand};
use std::{
    cmp::Reverse,
    ops::{Range, RangeInclusive},
};

/// Columns closer than this are one cluster: their alleles are often the
/// aligner's different spellings of one tract event, or two events one
/// allele carries, and either needs them scored together. 6, 12 and 20 bp are alike on chr12 at both depths, 20 a
/// shade better at 73x.
const CLUSTER_GAP: u32 = 20;

/// Which of a column's results a cluster's scores become.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ClusterPass {
    /// The indel records: a cluster of indel events only.
    Indels,
    /// The SNV engine's features: a cluster with substitution events, and any
    /// indel events in it only as context. It never writes an indel record, so
    /// an SNV event cannot change an indel call.
    Snvs,
}

/// Copies of a unit a run needs to be a tract [`cluster_chains`] reaches
/// over. A run of two copies is at most 16 bp, which the position rule
/// covers, and in the random sequence between tracts two-copy runs of short
/// units are common enough that, unioned around a footprint, they would link
/// columns no aligner spelling relates.
const TRACT_MIN_COPIES: i32 = 3;

/// How far a column reaches for others to chain with.
#[derive(Clone, Copy)]
pub(crate) enum Reach<'r> {
    /// Columns within [`CLUSTER_GAP`] of each other.
    Position,
    /// Also columns whose tracts overlap: a column's tract is the tandem runs
    /// of [`TRACT_MIN_COPIES`] or more that its alleles [`CandidateFloor`]
    /// admits touch.
    Tract { reference: &'r ReferenceWindow, floor: CandidateFloor },
}

/// `columns` (indices into `pileups`, ascending) cut into chains, two columns
/// linked when their positions lie within [`CLUSTER_GAP`] or, under
/// [`Reach::Tract`], when their tracts overlap. The spellings of one
/// tandem-tract event then share a chain however long the tract: where TAPS
/// converts the base past a tract, the aligner puts the event at the tract's
/// left end on one strand and at its right end on the other.
pub(crate) fn cluster_chains(
    pileups: &[PileupMetrics],
    columns: &[usize],
    reach: Reach<'_>,
) -> Vec<Vec<usize>> {
    let placed: Vec<(usize, u32, RangeInclusive<u32>)> = columns
        .iter()
        .filter_map(|&i| {
            let column = pileups.get(i)?;
            let pos = column.pos.as_u32();
            let extent = match reach {
                Reach::Position => pos..=pos,
                Reach::Tract { reference, floor } => tract_extent(column, reference, floor),
            };
            Some((i, pos, extent))
        })
        .collect();
    let spans: Vec<(u32, RangeInclusive<u32>)> =
        placed.iter().map(|(_, pos, extent)| (*pos, extent.clone())).collect();
    chain_ranges(&spans)
        .into_iter()
        .map(|range| placed.get(range).unwrap_or_default().iter().map(|(i, ..)| *i).collect())
        .collect()
}

/// The index ranges of `spans` that form chains. Each span is a position and
/// an extent holding it, ascending by position; two are linked when their
/// positions lie within [`CLUSTER_GAP`] or their extents overlap. Since an
/// extent holds its position, a chain is a run of neighbours.
pub(super) fn chain_ranges(spans: &[(u32, RangeInclusive<u32>)]) -> Vec<Range<usize>> {
    // Extents are not ordered like positions, so an extent link crosses a cut
    // when any extent before it reaches any extent after it.
    let mut from: Vec<u32> = spans
        .iter()
        .rev()
        .scan(u32::MAX, |min, (_, extent)| {
            *min = (*min).min(*extent.start());
            Some(*min)
        })
        .collect();
    from.reverse();
    let mut ranges = Vec::new();
    let mut start = 0;
    let mut previous: Option<(u32, u32)> = None;
    for (k, ((pos, extent), &from)) in spans.iter().zip(&from).enumerate() {
        if let Some((previous, reach)) = previous
            && pos.abs_diff(previous) > CLUSTER_GAP
            && reach < from
        {
            ranges.push(start..k);
            start = k;
        }
        let reach = previous.map_or(*extent.end(), |(_, reach)| reach.max(*extent.end()));
        previous = Some((*pos, reach));
    }
    if start < spans.len() {
        ranges.push(start..spans.len());
    }
    ranges
}

/// The column's position and the tandem runs of [`TRACT_MIN_COPIES`] or more
/// that its admitted indel alleles touch; not the alleles' own footprint, so
/// that a long deletion outside a tract reaches no further than its position.
fn tract_extent(
    column: &PileupMetrics,
    reference: &ReferenceWindow,
    floor: CandidateFloor,
) -> RangeInclusive<u32> {
    let pos = column.pos.as_u32();
    let start = i64::from(reference.start.as_u32());
    let genomic = |i: i32| u32::try_from(start + i64::from(i)).ok();
    admitted(column, floor)
        .filter_map(|counted| {
            let event = Event { anchor: column.pos, allele: counted.allele.clone().into() };
            let footprint = event_footprint(&event, reference.start)?;
            let runs = tandem_runs(&reference.bases, &footprint, TRACT_MIN_COPIES)?;
            Some(genomic(*runs.start())?..=genomic(*runs.end())?)
        })
        .fold(pos..=pos, |a, b| (*a.start()).min(*b.start())..=(*a.end()).max(*b.end()))
}

/// An SNV cluster to score: its columns (indices into the pileups,
/// ascending), whose spanning reads it is scored on, the SNV columns that
/// take its scores, and its events in record order, the indel events first.
#[derive(Debug, Default, PartialEq)]
pub(crate) struct SnvCluster {
    pub(crate) columns: Vec<usize>,
    pub(crate) scored: Vec<usize>,
    pub(crate) events: SmallVec<Event, MAX_EVENTS>,
}

/// A column the cascade hands to the engine, by its index, with its events.
#[derive(Debug)]
pub(crate) struct SnvColumn {
    pub(crate) column: usize,
    pub(crate) events: SmallVec<Event, 2>,
}

/// The SNV clusters of a sub-segment, one per SNV column, those of equal
/// events merged. An SNV column within [`CLUSTER_GAP`] of one of the
/// `indel_chains` (chained by [`Reach::Position`], each with its candidate
/// events) whose events
/// it admits takes those as context, the nearest such chain; the other SNV
/// columns chain among themselves. Then each column takes its nearest
/// neighbours among the SNV columns of its chain or indel context while
/// they fit, both of two at one distance or neither, so a column's cluster
/// does not depend on which side its neighbours lie. `snvs` are SNV columns
/// with their events, ascending; a column's events stay together.
pub(crate) fn snv_clusters(
    pileups: &[PileupMetrics],
    indel_chains: Vec<SnvCluster>,
    snvs: &[SnvColumn],
) -> Vec<SnvCluster> {
    let pos = |i: usize| pileups.get(i).map(|p| p.pos.as_u32());
    let distance = |a: usize, b: usize| pos(a).zip(pos(b)).map(|(a, b)| a.abs_diff(b));
    let near = |a: usize, b: usize| distance(a, b).is_some_and(|d| d <= CLUSTER_GAP);
    let fits = |events: &mut SmallVec<Event, MAX_EVENTS>, snv: &SmallVec<Event, 2>| {
        snv.iter().all(|event| {
            let admitted = Cluster::admits_within(events, event, SNV_CLUSTER_EVENTS);
            events.push(event.clone());
            admitted
        })
    };
    let context: Vec<Option<&SnvCluster>> = snvs
        .iter()
        .map(|snv| {
            indel_chains
                .iter()
                .filter(|chain| {
                    let (Some(&first), Some(&last)) = (chain.columns.first(), chain.columns.last())
                    else {
                        return false;
                    };
                    (near(first, snv.column)
                        || near(snv.column, last)
                        || (first..=last).contains(&snv.column))
                        && fits(&mut chain.events.clone(), &snv.events)
                })
                .min_by_key(|chain| {
                    chain.columns.iter().filter_map(|&c| distance(c, snv.column)).min()
                })
        })
        .collect();
    // Columns of one group are each other's neighbours: those of an indel
    // context by its chain, the others by chaining within `CLUSTER_GAP`.
    let mut groups: Vec<(Option<usize>, usize)> = Vec::with_capacity(snvs.len());
    let mut last_free: Option<usize> = None;
    let mut free_chain = 0;
    for (snv, context) in snvs.iter().zip(&context) {
        let group = match context {
            Some(chain) => (chain.columns.first().copied(), 0),
            None => {
                if !last_free.is_some_and(|last| near(last, snv.column)) {
                    free_chain += 1;
                }
                last_free = Some(snv.column);
                (None, free_chain)
            }
        };
        groups.push(group);
    }

    let mut clusters: Vec<SnvCluster> = Vec::new();
    for ((owner, context), group) in snvs.iter().zip(&context).zip(&groups) {
        let mut room = context.map(|chain| chain.events.clone()).unwrap_or_default();
        room.extend(owner.events.iter().cloned());
        let mut neighbours: Vec<&SnvColumn> = snvs
            .iter()
            .zip(&groups)
            .filter(|&(snv, g)| g == group && snv.column != owner.column)
            .map(|(snv, _)| snv)
            .collect();
        let from_owner = |snv: &&SnvColumn| distance(snv.column, owner.column);
        neighbours.sort_by_key(from_owner);
        let mut members = vec![owner];
        for tied in neighbours.chunk_by(|a, b| from_owner(a) == from_owner(b)) {
            let mut trial = room.clone();
            if tied.iter().all(|snv| fits(&mut trial, &snv.events)) {
                room = trial;
                members.extend(tied);
            }
        }
        members.sort_by_key(|snv| snv.column);
        let mut events = context.map(|chain| chain.events.clone()).unwrap_or_default();
        events.extend(members.iter().flat_map(|snv| snv.events.iter().cloned()));
        let mut columns = context.map(|chain| chain.columns.clone()).unwrap_or_default();
        columns.extend(members.iter().map(|snv| snv.column));
        columns.sort_unstable();
        columns.dedup();
        match clusters.iter_mut().find(|c| c.events == events && c.columns == columns) {
            Some(same) => same.scored.push(owner.column),
            None => clusters.push(SnvCluster { columns, scored: vec![owner.column], events }),
        }
    }
    clusters
}

/// The lowest first-stage forest score at which the cascade hands an alt to
/// the engine. The bundled forests put most true SNVs at .995-.999, so there
/// is no upper edge; .005 keeps 70-110 % of the gain of scoring every gated
/// alt for a quarter of its clusters on 26x slices, .01 loses some.
pub(crate) const CASCADE_MIN_SCORE: f64 = 0.005;

/// The events the cascade scores: the alts the first stage scored at
/// [`CASCADE_MIN_SCORE`] or more, whatever their reads, the two it scored
/// highest (a diploid holds no more); none at an unknown reference base.
pub(crate) fn cascade_events(column: &PileupMetrics) -> SmallVec<Event, 2> {
    if column.reference_base.known_index().is_none() {
        return SmallVec::new();
    }
    let score = |alt: &Alt| alt.verdict.ml().map_or(0.0, |ml| *ml);
    let mut admitted: SmallVec<&Alt, 4> = column
        .alts
        .iter()
        .filter(|alt| alt.base.known_index().is_some())
        .filter(|alt| score(alt) >= CASCADE_MIN_SCORE)
        .collect();
    // Ties by the base as a pyrimidine reference reads it, which the strand
    // mirror of the column shares.
    let orientation = Orientation::pyrimidine(column.reference_base);
    let base = |alt: &Alt| *orientation.orient(&alt.base);
    admitted.sort_by(|a, b| score(b).total_cmp(&score(a)).then(base(a).cmp(&base(b))));
    admitted
        .into_iter()
        .take(2)
        .map(|alt| Event { anchor: column.pos, allele: Allele::Base(alt.base) })
        .collect()
}

/// Reads a candidate indel allele needs to become a pair-HMM event:
/// `min_reads`, and 5 % of the column's depth. Two reads of a stutter allele are noise at 73x
/// and the only evidence at 14x, so the floor grows with the column: for
/// indels, 5 % drops a quarter of the candidate events and 17 % of the
/// pair-HMM cells at 73x and changes no column of the chr12 scores at either
/// depth; 2 % drops nothing. The alleles count fragments, not reads, unless
/// `--keep-overlapping-reads`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(transparent)]
pub struct CandidateFloor {
    pub min_reads: u32,
}

impl std::fmt::Display for CandidateFloor {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.min_reads.fmt(f)
    }
}

impl std::str::FromStr for CandidateFloor {
    type Err = std::num::ParseIntError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Ok(Self { min_reads: s.parse()? })
    }
}

impl CandidateFloor {
    pub(crate) fn at(self, depth: u32) -> u32 {
        self.min_reads.max((depth * 5).div_ceil(100))
    }

    /// The deepest column whose floor is still `min_reads`.
    pub(crate) fn deepest_at_min(self) -> u32 {
        self.min_reads.saturating_mul(20)
    }
}

/// How a candidate below its [`CandidateFloor`] is recounted over every
/// fragment near it, not only those whose CIGAR spells it, or `off`. A true allele's second fragment often holds it in a soft
/// clip, as mismatches, or ends in it, where the aligner wrote no indel.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(transparent)]
pub struct IndelRecount(Option<f32>);

impl IndelRecount {
    pub const DEFAULT: Self = Self(Some(3.5));
    pub const OFF: Self = Self(None);

    /// The log10 likelihood a fragment must favour the reference with the
    /// allele over the reference by, its evidence capped at its mismapping
    /// odds (MAPQ / 10), to count; `None` when there is no recount.
    #[must_use]
    pub fn min_log10(self) -> Option<f32> {
        self.0
    }

    /// This recount in a run whose columns are `depth` deep (the median),
    /// off where `floor` there is over its `min_reads`: in a deep run an
    /// allele the aligner spells in fewer fragments than that is rarely one
    /// whose other fragments hide it, and a column as shallow as the floor
    /// allows is more often a repeat the reads map badly in than one the
    /// library covers thinly.
    #[must_use]
    pub fn in_run(self, floor: CandidateFloor, depth: Option<f32>) -> Self {
        let deep = |depth: f32| f64::from(depth) > f64::from(floor.deepest_at_min());
        if depth.is_some_and(deep) { Self::OFF } else { self }
    }
}

impl std::fmt::Display for IndelRecount {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.0 {
            Some(min_log10) => min_log10.fmt(f),
            None => f.write_str("off"),
        }
    }
}

impl std::str::FromStr for IndelRecount {
    type Err = color_eyre::Report;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        if s == "off" {
            return Ok(Self(None));
        }
        let min_log10: f32 = s.parse()?;
        color_eyre::eyre::ensure!(
            min_log10.is_finite() && min_log10 >= 0.0,
            "a recount threshold is a log10 likelihood ratio of 0 or more, or `off`"
        );
        Ok(Self(Some(min_log10)))
    }
}

/// An allele under its floor whose support [`cluster_candidates`] asks for.
pub(crate) struct UnderFloor<'a> {
    pub(crate) event: Event,
    /// Fragments whose CIGARs spell it, or read as it under TAPS.
    pub(crate) spelled: u32,
    pub(crate) floor: u32,
    /// The cluster's alleles at their floors by their spellings: a fragment
    /// of one of them fits a neighbouring spelling of it too, often better
    /// than the reference.
    pub(crate) rivals: &'a [Event],
}

/// The cluster's events: the alleles the most reads carry, of those
/// [`CandidateFloor`] admits, as many as [`Cluster::admits`], in record order. Ties
/// go by the allele itself, so neither the choice nor the order depends on
/// which read the engine yielded first. The alleles include the
/// [`strand_merged_alleles`] of the columns' alleles, `reference` giving the
/// reference base at a position. A TAPS reading's floor is the higher of
/// its column's and that at its anchor, `depth` giving the depth at a
/// position. An allele under its floor takes the support `recount` gives it
/// ([`IndelRecount`]), ranked after every allele at its floor by its
/// spellings; a recount that returns its spelling fragments changes nothing.
pub(crate) fn cluster_candidates<'a>(
    columns: impl Iterator<Item = &'a PileupMetrics>,
    floor: CandidateFloor,
    reference: impl Fn(Pos0) -> Option<Base>,
    depth: impl Fn(Pos0) -> Option<u32>,
    mut recount: impl FnMut(&UnderFloor<'_>) -> u32,
) -> SmallVec<Event, MAX_EVENTS> {
    let columns: SmallVec<&PileupMetrics, 8> = columns.collect();
    let mut observed = Gathered::default();
    for column in &columns {
        let Some(data) = column.indel_data.as_deref() else { continue };
        let floor = floor.at(column.pos_metrics.depth);
        for counted in &data.counts.alleles {
            let Some((candidate, ids)) = observed.slot(column.pos, &counted.allele, floor) else {
                continue;
            };
            candidate.total += counted.total;
            candidate.strands.ot += counted.strands.ot;
            candidate.strands.ob += counted.strands.ob;
            ids.extend(counted.fragments.iter().copied());
        }
    }
    for column in &columns {
        let Some(data) = column.indel_data.as_deref() else { continue };
        for read in &data.counts.readings {
            let (anchor, allele) =
                left_normalised(read.reading.anchor, &read.reading.allele, &reference);
            let here = column.pos_metrics.depth;
            let deepest = depth(anchor).map_or(here, |there| there.max(here));
            let Some((candidate, ids)) = observed.slot(anchor, &allele, floor.at(deepest)) else {
                continue;
            };
            if let Some(fragment) = read.fragment {
                if ids.contains(&fragment) {
                    continue;
                }
                ids.push(fragment);
            }
            candidate.total += 1;
            match read.strand {
                Some(Strand::OT) => candidate.strands.ot += 1,
                Some(Strand::OB) => candidate.strands.ob += 1,
                None => {}
            }
        }
    }
    let observed = observed.0.into_iter().map(|(candidate, _)| candidate).collect();
    let mut alleles = strand_merged_alleles(observed, &reference);
    let rank = |a: &Candidate, b: &Candidate| {
        (Reverse(a.total), a.anchor, allele_order(&a.allele)).cmp(&(
            Reverse(b.total),
            b.anchor,
            allele_order(&b.allele),
        ))
    };
    alleles.sort_by(rank);
    let event = |c: &Candidate| Event { anchor: c.anchor, allele: c.allele.clone().into() };
    let (mut spelled, mut recounted): (SmallVec<Candidate, 8>, SmallVec<Candidate, 8>) =
        alleles.into_iter().partition(|c| c.total >= c.floor);
    let rivals: SmallVec<Event, 8> = spelled.iter().map(event).collect();
    // An unknown base matches any read's, so every fragment there would fit.
    let known = |c: &Candidate| match &c.allele {
        IndelAllele::Insertion(bases) | IndelAllele::Deletion(bases) => {
            bases.iter().all(|b| b.known_index().is_some())
        }
    };
    // Only where the floor is still `min_reads`: where 5 % of the column is
    // more, an allele the aligner spells in fewer fragments is rarely one
    // whose other fragments hide it, and recounting it added more false
    // indels than true ones on full-depth libraries.
    let shallow = |c: &Candidate| c.floor <= floor.min_reads;
    for candidate in recounted.iter_mut().filter(|c| known(c) && shallow(c)) {
        let (spelled, floor) = (candidate.total, candidate.floor);
        let under = UnderFloor { event: event(candidate), spelled, floor, rivals: &rivals };
        candidate.total = recount(&under);
    }
    // After every allele its spellings admit, so that a recount never takes
    // one's slot: the fragments it gains are often another allele's.
    recounted.retain(|candidate| candidate.total >= candidate.floor);
    recounted.sort_by(rank);
    spelled.extend(recounted);
    let mut events: SmallVec<Event, MAX_EVENTS> = SmallVec::new();
    for candidate in spelled {
        let event = Event { anchor: candidate.anchor, allele: candidate.allele.into() };
        if Cluster::admits(&events, &event) {
            events.push(event);
        }
    }
    events
}

/// A cluster's candidates while its columns are read, with the fragments
/// counted for each: a TAPS reading may fall where reads spell its allele,
/// or where another column's reads read as it, and the mates of one fragment
/// are often counted at both.
#[derive(Default)]
struct Gathered(SmallVec<(Candidate, SmallVec<FragmentId, 2>), 8>);

impl Gathered {
    /// The candidate of `allele` at `anchor`, its floor raised to `floor`.
    fn slot(
        &mut self,
        anchor: Pos0,
        allele: &IndelAllele,
        floor: u32,
    ) -> Option<(&mut Candidate, &mut SmallVec<FragmentId, 2>)> {
        let found = self.0.iter().position(|(c, _)| c.anchor == anchor && c.allele == *allele);
        let index = found.unwrap_or_else(|| {
            let strands = ByStrand::default();
            let candidate = Candidate { anchor, allele: allele.clone(), total: 0, strands, floor };
            self.0.push((candidate, SmallVec::new()));
            self.0.len() - 1
        });
        let (candidate, ids) = self.0.get_mut(index)?;
        candidate.floor = candidate.floor.max(floor);
        Some((candidate, ids))
    }
}

/// The indel alleles of `column` with the reads [`CandidateFloor`] asks for.
fn admitted(
    column: &PileupMetrics,
    floor: CandidateFloor,
) -> impl Iterator<Item = &IndelAlleleCounts> {
    let floor = floor.at(column.pos_metrics.depth);
    let alleles = column.indel_data.as_deref().map(|data| data.counts.alleles.as_ref());
    alleles.unwrap_or_default().iter().filter(move |a| a.total >= floor)
}

/// An indel allele of a cluster with the fragments that carry it, by strand,
/// and the reads its column requires of a candidate.
#[derive(Debug, Clone)]
struct Candidate {
    anchor: Pos0,
    allele: IndelAllele,
    total: u32,
    strands: ByStrand<u32>,
    floor: u32,
}

impl Candidate {
    /// Bases the allele adds to the sequence, negative for a deletion.
    fn net_length(&self) -> i64 {
        let len = i64::try_from(self.allele.len()).unwrap_or(i64::MAX);
        match self.allele {
            IndelAllele::Insertion(_) => len,
            IndelAllele::Deletion(_) => -len,
        }
    }
}

/// Reads a twin's allele needs, over all its spellings, to be dropped as the
/// converted reading of the allele it merges into: a real allele's reads all
/// fall on one strand one time in four with two reads, one in eight with
/// three.
const DROP_MIN_READS: u32 = 3;

/// `candidates` and the alleles their strands' spellings merge into.
///
/// An indel that makes or holds a methylated CpG reads differently on the
/// two strands: OT reads show its `C` as `T`, OB reads its `G` as `A`, and
/// the aligner may place the two spellings apart, so neither is the allele.
/// A candidate whose allele (left-normalised, over all its spellings) (nearly)
/// only OT reads carry and one (nearly) only OB reads carry, of the same net
/// length and under their own floors or not, merge when their haplotypes
/// over the pair's window merge into the one sequence both strands' reads
/// show ([`strand_merged`]) and that is one indel against the reference.
/// Each candidate is a twin in one merge at most, with the partner that
/// gives the most reads, so its reads count once. One strand never merges
/// alone, as a CpG one strand and the TAPS prior made up is no allele, nor
/// does a spelling the other strand's reads show too.
///
/// A merged allele no read spells is a candidate with the reads and the
/// highest floor of its twins, and the twins stay: a merge of single reads
/// in a CpG-rich tract is often wrong. Where reads spell it too (often one
/// of the twins), the twins that are not it are its converted readings:
/// their reads are its reads, and they are dropped given [`DROP_MIN_READS`].
fn strand_merged_alleles(
    mut candidates: SmallVec<Candidate, 8>,
    reference: &impl Fn(Pos0) -> Option<Base>,
) -> SmallVec<Candidate, 8> {
    let normalised: SmallVec<(Pos0, IndelAllele), 8> =
        candidates.iter().map(|c| left_normalised(c.anchor, &c.allele, reference)).collect();
    // In a tract the strands often place one allele differently, so a
    // twin's reads are those of every spelling of its allele.
    let pooled: SmallVec<(u32, u32, u32), 8> = normalised
        .iter()
        .map(|allele| {
            let spellings = candidates.iter().zip(&normalised).filter(|(_, n)| *n == allele);
            spellings.fold((0, 0, 0), |(total, ot, ob), (c, _)| {
                (total + c.total, ot + c.strands.ot, ob + c.strands.ob)
            })
        })
        .collect();
    // At most a tenth on the other strand, as a sequence that strand's reads
    // show too is no conversion; reads of unknown strand may be either.
    let confined = |index: usize, strand: Strand| {
        let Some(&(total, ot, ob)) = pooled.get(index) else { return false };
        let own = match strand {
            Strand::OT => ot,
            Strand::OB => ob,
        };
        own > 0 && (total - own) * 9 <= own
    };
    let on =
        |strand: Strand| candidates.iter().enumerate().filter(move |&(i, _)| confined(i, strand));
    let mut pairs: Vec<(Candidate, usize, usize)> = Vec::new();
    for (o, ot) in on(Strand::OT) {
        for (b, ob) in on(Strand::OB) {
            if ot.net_length() != ob.net_length() {
                continue;
            }
            let Some((anchor, allele)) = merge_pair(ot, ob, reference) else { continue };
            let twins = Candidate {
                anchor,
                allele,
                total: ot.total + ob.total,
                strands: ByStrand {
                    ot: ot.strands.ot + ob.strands.ot,
                    ob: ot.strands.ob + ob.strands.ob,
                },
                floor: ot.floor.max(ob.floor),
            };
            pairs.push((twins, o, b));
        }
    }
    pairs.sort_by(|(a, ao, ab), (b, bo, bb)| {
        (Reverse(a.total), a.anchor, allele_order(&a.allele), ao, ab).cmp(&(
            Reverse(b.total),
            b.anchor,
            allele_order(&b.allele),
            bo,
            bb,
        ))
    });
    let mut paired: SmallVec<usize, 8> = SmallVec::new();
    let mut merged: SmallVec<(Candidate, SmallVec<usize, 4>), 2> = SmallVec::new();
    for (twins, o, b) in pairs {
        if paired.contains(&o) || paired.contains(&b) {
            continue;
        }
        paired.extend([o, b]);
        tracing::debug!(
            target: "rastair::pair_hmm::verdict",
            ot = ?candidates.get(o).map(|c| (c.anchor, &c.allele, c.strands.ot, c.strands.ob)),
            ob = ?candidates.get(b).map(|c| (c.anchor, &c.allele, c.strands.ot, c.strands.ob)),
            merged = ?(twins.anchor, &twins.allele),
            total = twins.total,
            "strand-merged candidate"
        );
        let same =
            merged.iter_mut().find(|(m, _)| m.anchor == twins.anchor && m.allele == twins.allele);
        match same {
            Some((same, twin_indices)) => {
                same.total += twins.total;
                same.strands.ot += twins.strands.ot;
                same.strands.ob += twins.strands.ob;
                same.floor = same.floor.max(twins.floor);
                twin_indices.extend([o, b]);
            }
            None => merged.push((twins, [o, b].into_iter().collect())),
        }
    }
    let mut converted: SmallVec<usize, 4> = SmallVec::new();
    for (twins, twin_indices) in merged {
        let key = (twins.anchor, twins.allele.clone());
        let Some(at) = normalised.iter().position(|n| *n == key) else {
            candidates.push(twins);
            continue;
        };
        // The twins' reads are the allele's whether or not the twins stay,
        // as a merged allele no read spells has them too.
        for twin in twin_indices.into_iter().filter(|&twin| normalised.get(twin) != Some(&key)) {
            let reads = candidates.get(twin).map_or(0, |c| c.total);
            if let Some(same) = candidates.get_mut(at) {
                same.total += reads;
                same.floor = same.floor.max(twins.floor);
            }
            if pooled.get(twin).is_some_and(|p| p.0 >= DROP_MIN_READS) {
                converted.push(twin);
            }
        }
    }
    let mut index = 0..;
    candidates.retain(|_| index.next().is_none_or(|i| !converted.contains(&i)));
    candidates
}

/// The one left-normalised indel that `ot`'s and `ob`'s haplotypes merge
/// into, if they merge into an indel.
fn merge_pair(
    ot: &Candidate,
    ob: &Candidate,
    reference: &impl Fn(Pos0) -> Option<Base>,
) -> Option<(Pos0, IndelAllele)> {
    let end = |c: &Candidate| match &c.allele {
        IndelAllele::Deletion(deleted) => {
            Some(c.anchor.as_u64() + u64::try_from(deleted.len()).ok()? + 1)
        }
        IndelAllele::Insertion(_) => Some(c.anchor.as_u64() + 1),
    };
    // A base either side, so a CpG across the window's edge is in it.
    let start = ot.anchor.min(ob.anchor).as_u64().checked_sub(1)?;
    let last = end(ot)?.max(end(ob)?) + 1;
    let window: Vec<Base> =
        (start..=last).map(|pos| reference(Pos0::try_from(pos).ok()?)).collect::<Option<_>>()?;
    let haplotype = |c: &Candidate| -> Option<Vec<Base>> {
        let at = usize::try_from(c.anchor.as_u64() - start).ok()? + 1;
        let (head, tail) = (window.get(..at)?, window.get(at..)?);
        Some(match &c.allele {
            IndelAllele::Insertion(inserted) => [head, inserted, tail].concat(),
            IndelAllele::Deletion(deleted) => [head, tail.get(deleted.len()..)?].concat(),
        })
    };
    let (ot_haplotype, ob_haplotype) = (haplotype(ot)?, haplotype(ob)?);
    let merged = strand_merged(&ot_haplotype, &ob_haplotype)?;
    let (offset, allele) = indel_against(&window, &merged)?;
    let anchor = Pos0::try_from(start + u64::try_from(offset).ok()?).ok()?;
    Some(left_normalised(anchor, &allele, reference))
}

/// The one indel that turns `reference` into `haplotype`, at the window index
/// of its anchor; `None` unless they differ by exactly one indel with an
/// anchor in the window.
fn indel_against(reference: &[Base], haplotype: &[Base]) -> Option<(usize, IndelAllele)> {
    let shorter = reference.len().min(haplotype.len());
    let prefix = reference.iter().zip(haplotype).take_while(|(a, b)| a == b).count();
    let suffix = reference
        .iter()
        .rev()
        .zip(haplotype.iter().rev())
        .take(shorter - prefix)
        .take_while(|(a, b)| a == b)
        .count();
    let anchor = prefix.checked_sub(1)?;
    let removed = reference.get(prefix..reference.len() - suffix)?;
    let added = haplotype.get(prefix..haplotype.len() - suffix)?;
    match (removed.is_empty(), added.is_empty()) {
        (true, false) => Some((anchor, IndelAllele::Insertion(added.iter().copied().collect()))),
        (false, true) => Some((anchor, IndelAllele::Deletion(removed.iter().copied().collect()))),
        _ => None,
    }
}

/// `allele` at `anchor` moved left as far as the reference spells it alike,
/// as aligners place an indel in a run.
fn left_normalised(
    mut anchor: Pos0,
    allele: &IndelAllele,
    reference: &impl Fn(Pos0) -> Option<Base>,
) -> (Pos0, IndelAllele) {
    let (mut bases, insertion) = match allele {
        IndelAllele::Insertion(bases) => (bases.clone(), true),
        IndelAllele::Deletion(bases) => (bases.clone(), false),
    };
    while let (Some(base), Some(&last), Some(before)) = (
        reference(anchor),
        bases.last(),
        anchor.as_u32().checked_sub(1).and_then(|p| Pos0::try_from(p).ok()),
    ) && base == last
    {
        bases.pop();
        bases.insert(0, base);
        anchor = before;
    }
    let allele =
        if insertion { IndelAllele::Insertion(bases) } else { IndelAllele::Deletion(bases) };
    (anchor, allele)
}

fn allele_order(allele: &IndelAllele) -> (u8, SmallVec<u8, 4>) {
    match allele {
        IndelAllele::Insertion(bases) => (0, bases.iter().map(|b| *b as u8).collect()),
        IndelAllele::Deletion(bases) => (1, bases.iter().map(|b| *b as u8).collect()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call::pileup::indels::{
        FragmentReading, IndelAlleleCounts, IndelCounts, IndelData, TapsReading,
    };
    use hegel::{TestCase, generators as gs};

    fn bases(ascii: &[u8]) -> SmallVec<Base, 4> {
        ascii.iter().map(|&b| Base::from(b)).collect()
    }

    fn pos(at: u32) -> Pos0 {
        Pos0::new(at).expect("a position")
    }

    /// `sequence` as the reference from `start`.
    fn reference_of(sequence: &[u8], start: u32) -> impl Fn(Pos0) -> Option<Base> + '_ {
        move |at: Pos0| {
            let index = at.as_u32().checked_sub(start)?;
            sequence.get(usize::try_from(index).ok()?).map(|&b| Base::from(b))
        }
    }

    /// A column at `at` whose fragments carry `allele`, `ot` on OT and `ob`
    /// on OB.
    fn stranded_column(at: u32, allele: IndelAllele, ot: u32, ob: u32) -> PileupMetrics {
        let mut column = crate::call::tests::fixtures::column(at, Base::A, &[], None, &[]);
        let strands = ByStrand { ot, ob };
        let counted =
            IndelAlleleCounts { allele, total: ot + ob, strands, fragments: SmallVec::new() };
        let counts = IndelCounts { alleles: [counted].into_iter().collect(), ..Default::default() };
        column.indel_data = Some(Box::new(IndelData { counts, scored: None }));
        column
    }

    /// One OT fragment, `id` (`0` for none), that reads as `allele` at `at`.
    fn reading_of(at: u32, allele: IndelAllele, id: u64) -> FragmentReading {
        FragmentReading {
            reading: TapsReading { anchor: pos(at), allele },
            strand: Some(Strand::OT),
            fragment: FragmentId::new(id),
        }
    }

    fn events(columns: &[PileupMetrics], reference: &[u8], start: u32) -> Vec<(u32, IndelAllele)> {
        cluster_candidates(
            columns.iter(),
            CandidateFloor { min_reads: 2 },
            reference_of(reference, start),
            |_| None,
            |under| under.spelled,
        )
        .into_iter()
        .filter_map(|e| Some((e.anchor.as_u32(), e.allele.as_indel()?.clone())))
        .collect()
    }

    /// chr4:105258295 (hg38), from 1-based 105258281: deleting `AT` from
    /// `GACATGTG` makes `GACGTG`, a methylated CpG. OT reads show `GATGTG`
    /// (the reference without `AC`), OB reads `GACATG` (without `TG`, under
    /// the floor here); merged, both are the deletion of `AT`, ranked first.
    #[test]
    fn a_deletion_that_makes_a_cpg_is_merged_from_its_strand_spellings() {
        const CHR4: &[u8] = b"CTGCCATTTTTGCTGACATGTGTAAAGTGATCATTTCTAA";
        let columns = [
            stranded_column(1014, IndelAllele::Deletion(bases(b"AC")), 3, 0),
            stranded_column(1017, IndelAllele::Deletion(bases(b"TG")), 0, 1),
        ];
        assert_eq!(
            events(&columns, CHR4, 1000),
            [
                (1016, IndelAllele::Deletion(bases(b"AT"))),
                (1014, IndelAllele::Deletion(bases(b"AC")))
            ]
        );
    }

    /// chr12:95001286 (hg38), from 1-based 95001276: deleting the `A` of
    /// `CAG` makes a CpG. The OT read the aligner wrote as the `C` deleted
    /// beside an `A>T` mismatch reads as the `A` deleted, which merges with
    /// the OB spelling, the `G` deleted, as its converted reading; the OB
    /// spelling is too few reads to drop.
    #[test]
    fn a_reading_is_a_candidate_that_merges_with_the_other_strand() {
        const CHR12: &[u8] = b"AGGCGACAGTGAGACC";
        let deleted = |b: &[u8]| IndelAllele::Deletion(bases(b));
        let mut read_column = stranded_column(1005, deleted(b"C"), 0, 0);
        if let Some(data) = read_column.indel_data.as_deref_mut() {
            data.counts.alleles.clear();
            data.counts.readings.push(reading_of(1006, deleted(b"A"), 1));
        }
        let columns = [read_column, stranded_column(1007, deleted(b"G"), 0, 2)];
        assert_eq!(events(&columns, CHR12, 1000), [(1006, deleted(b"A")), (1007, deleted(b"G"))]);
    }

    /// The `A` of `CAG` deleted, as in the test above, by one fragment
    /// whose mates the aligner wrote differently: one as the `A` deleted, at
    /// its own column, one as the `C` deleted beside an `A>T`, which reads as
    /// the `A` deleted. The fragment counts once, so the allele is under its
    /// floor of two; another fragment's reading lifts it.
    #[test]
    fn a_fragment_counts_once_for_an_allele_its_mates_spell_twice() {
        const CHR12: &[u8] = b"AGGCGACAGTGAGACC";
        let deleted = |b: &[u8]| IndelAllele::Deletion(bases(b));
        let with_reading_of = |id: u64| {
            let mut read_column = stranded_column(1005, deleted(b"C"), 0, 0);
            if let Some(data) = read_column.indel_data.as_deref_mut() {
                data.counts.alleles.clear();
                data.counts.readings.push(reading_of(1006, deleted(b"A"), id));
            }
            let mut spelled_column = stranded_column(1006, deleted(b"A"), 1, 0);
            if let Some(data) = spelled_column.indel_data.as_deref_mut()
                && let Some(counted) = data.counts.alleles.first_mut()
            {
                counted.fragments.extend(FragmentId::new(7));
            }
            events(&[read_column, spelled_column], CHR12, 1000)
        };
        assert_eq!(with_reading_of(7), []);
        assert_eq!(with_reading_of(8), [(1006, deleted(b"A"))]);
        // A read without a qname is its own fragment.
        assert_eq!(with_reading_of(0), [(1006, deleted(b"A"))]);
    }

    /// Two fragments read as the `A` of `CAG` deleted from a column 40 deep,
    /// whose floor is two; at the deletion's anchor 60 are, a floor of three.
    #[test]
    fn a_reading_takes_the_floor_at_its_anchor_where_that_is_higher() {
        const CHR12: &[u8] = b"AGGCGACAGTGAGACC";
        let deleted = |b: &[u8]| IndelAllele::Deletion(bases(b));
        let mut read_column = stranded_column(1005, deleted(b"C"), 0, 0);
        read_column.pos_metrics.depth = 40;
        if let Some(data) = read_column.indel_data.as_deref_mut() {
            data.counts.alleles.clear();
            for id in [1, 2] {
                data.counts.readings.push(reading_of(1006, deleted(b"A"), id));
            }
        }
        let columns = [read_column];
        let floor = CandidateFloor { min_reads: 2 };
        let reference = reference_of(CHR12, 1000);
        let at = |depth: Option<u32>| {
            let depth = |p: Pos0| depth.filter(|_| p == pos(1006));
            cluster_candidates(columns.iter(), floor, &reference, depth, |u| u.spelled).len()
        };
        assert_eq!(at(None), 1);
        assert_eq!(at(Some(20)), 1);
        assert_eq!(at(Some(60)), 0);
    }

    /// chr3:143429763 (hg38), from 1-based 143429741: `GCG` inserted after
    /// the `A` reads as `GTG` there on OT and as `AGC` one base to the left
    /// on OB.
    #[test]
    fn an_insertion_holding_a_cpg_is_merged_from_its_strand_spellings() {
        const CHR3: &[u8] = b"TGTGTGGAGTCCTAGTCCTCAGAGCGTGTGTAGGATGAGG";
        let columns = [
            stranded_column(1021, IndelAllele::Insertion(bases(b"AGC")), 0, 5),
            stranded_column(1022, IndelAllele::Insertion(bases(b"GTG")), 4, 0),
        ];
        let merged = events(&columns, CHR3, 1000);
        assert_eq!(merged.first(), Some(&(1022, IndelAllele::Insertion(bases(b"GCG")))));
        assert_eq!(merged.len(), 3);
    }

    /// chr12:89158987 (hg38), from 1-based 89158980: `CACA` deleted from a
    /// `CA` tract that ends in a methylated CpG. OB reads show the CpG's `G`
    /// as `A`, so the tract one unit longer, and the aligner deletes `CACG`
    /// at its right end. The merge is the OT spelling, which reads spell, so
    /// the OB one is dropped as its converted reading.
    #[test]
    fn a_strand_spelling_of_an_observed_allele_is_dropped() {
        const CHR12: &[u8] = b"TGTTGGATCACACACACACACACACACACACACACACACACACACACACACACACACGCAT";
        let with_ob_reads = |ob: u32| {
            let columns = [
                stranded_column(1007, IndelAllele::Deletion(bases(b"CACA")), 3, 0),
                stranded_column(1053, IndelAllele::Deletion(bases(b"CACG")), 0, ob),
            ];
            events(&columns, CHR12, 1000)
        };
        assert_eq!(with_ob_reads(3), [(1007, IndelAllele::Deletion(bases(b"CACA")))]);
        // A real allele's two reads fall on one strand one time in four.
        assert_eq!(with_ob_reads(2).len(), 2);
    }

    /// One read spells (one base on, as `CGGC`) the allele a one-read OT
    /// twin and a two-read OB twin merge into; the twins are too few to drop,
    /// but their reads are the allele's, which so outranks both (the draws
    /// hegel first failed on).
    #[test]
    fn an_observed_allele_takes_the_reads_of_twins_it_keeps() {
        let insertion = |b: &[u8]| IndelAllele::Insertion(bases(b));
        let columns = [
            stranded_column(1004, insertion(b"CTGG"), 1, 0),
            stranded_column(1004, insertion(b"CCAG"), 0, 2),
            stranded_column(1005, insertion(b"CGGC"), 0, 1),
        ];
        let found = events(&columns, b"NNAAACAAAAAAAA", 1000);
        assert_eq!(found.first(), Some(&(1005, insertion(b"CGGC"))));
        let reference = reference_of(b"NNAAACAAAAAAAA", 1000);
        assert_eq!(
            left_normalised(pos(1005), &insertion(b"CGGC"), &reference),
            (pos(1004), insertion(b"CCGG"))
        );
    }

    fn candidate(at: u32, allele: IndelAllele, total: u32, ot: u32, ob: u32) -> Candidate {
        Candidate { anchor: pos(at), allele, total, strands: ByStrand { ot, ob }, floor: 2 }
    }

    const CHR4: &[u8] = b"CTGCCATTTTTGCTGACATGTGTAAAGTGATCATTTCTAA";

    fn merged_totals(candidates: &[Candidate]) -> Vec<(u32, IndelAllele, u32)> {
        let merged =
            strand_merged_alleles(candidates.iter().cloned().collect(), &reference_of(CHR4, 1000));
        merged.into_iter().map(|c| (c.anchor.as_u32(), c.allele, c.total)).collect()
    }

    /// Each twin merges once, with the partner giving the most reads, and the
    /// allele the merge spells takes the reads of the twins it drops: the
    /// methylated (`AC`) and unmethylated (`AT`) OT readings of deleting `AT`
    /// both merge with the OB reading `TG`.
    #[test]
    fn a_twin_merges_once_and_its_reads_count_once() {
        let at = || IndelAllele::Deletion(bases(b"AT"));
        let candidates = [
            candidate(1014, IndelAllele::Deletion(bases(b"AC")), 3, 3, 0),
            candidate(1016, at(), 2, 2, 0),
            candidate(1017, IndelAllele::Deletion(bases(b"TG")), 4, 0, 4),
        ];
        assert_eq!(merged_totals(&candidates), [(1016, at(), 9)]);
    }

    /// A twin has at most one read on the other strand for nine on its own,
    /// and a read of unknown strand may be on the other.
    #[test]
    fn a_twin_is_confined_to_its_strand() {
        let merges = |total: u32, ot: u32, ob: u32| {
            let candidates = [
                candidate(1014, IndelAllele::Deletion(bases(b"AC")), total, ot, ob),
                candidate(1017, IndelAllele::Deletion(bases(b"TG")), 1, 0, 1),
            ];
            merged_totals(&candidates).iter().any(|(at, _, _)| *at == 1016)
        };
        assert!(merges(10, 9, 1));
        assert!(!merges(9, 8, 1));
        assert!(merges(10, 9, 0));
        assert!(!merges(11, 9, 0));
        assert!(!merges(21, 1, 0));
    }

    /// A random insertion holding a methylated CpG, read on each strand and
    /// left-aligned like an aligner would, among one-read OB spellings of
    /// the same length (each a possible partner of the OT twin), is the
    /// cluster's first event, and the cluster keeps its event limit.
    #[hegel::test]
    fn an_insertion_holding_a_cpg_is_recovered_from_its_strand_readings(tc: TestCase) {
        let base = |from: &[u8]| -> Base { Base::from(tc.draw(gs::sampled_from(from))) };
        // A reference with no CpG, so every CpG a reading converts is the
        // insertion's own; the `N`s stop left-alignment a base into the window.
        let len = tc.draw(gs::integers::<usize>().min_value(8).max_value(40));
        let mut reference = vec![b'N', b'N'];
        for _ in 0..len {
            let after_c = reference.last() == Some(&b'C');
            reference.push(tc.draw(gs::sampled_from(if after_c { &b"ACT"[..] } else { b"ACGT" })));
        }
        let anchor = tc.draw(gs::integers::<usize>().min_value(2).max_value(len - 1));
        // No CpG across either end of the insertion: it would convert a
        // reference base, which no indel spells.
        let mut inserted = vec![base(b"ACT")];
        let middle = |inserted: &mut Vec<Base>| {
            for _ in 0..tc.draw(gs::integers::<usize>().min_value(0).max_value(2)) {
                inserted.push(base(b"ACGT"));
            }
        };
        middle(&mut inserted);
        inserted.extend([Base::C, Base::G]);
        middle(&mut inserted);
        inserted.push(base(b"AGT"));
        let reference_bases: Vec<Base> = reference.iter().map(|&b| Base::from(b)).collect();
        let (head, tail) = reference_bases.split_at(anchor + 1);
        let haplotype = [head, &inserted, tail].concat();
        let reading = |strand: Strand| -> Vec<Base> {
            let at = |i: usize| haplotype.get(i).copied();
            (0..haplotype.len())
                .filter_map(|i| match (at(i)?, strand) {
                    (Base::C, Strand::OT) if at(i + 1) == Some(Base::G) => Some(Base::T),
                    (Base::G, Strand::OB) if i.checked_sub(1).and_then(at) == Some(Base::C) => {
                        Some(Base::A)
                    }
                    (b, _) => Some(b),
                })
                .collect()
        };
        let start = 1000;
        let at = reference_of(&reference, start);
        let spelled = |strand: Strand| {
            let (offset, allele) =
                indel_against(&reference_bases, &reading(strand)).expect("one indel");
            left_normalised(pos(start + u32::try_from(offset).expect("fits")), &allele, &at)
        };
        let (ot, ob) = (spelled(Strand::OT), spelled(Strand::OB));
        let ot_reads = tc.draw(gs::integers::<u32>().min_value(1).max_value(20));
        let ob_reads = tc.draw(gs::integers::<u32>().min_value(2).max_value(20));
        let mut columns = vec![
            stranded_column(ot.0.as_u32(), ot.1, ot_reads, 0),
            stranded_column(ob.0.as_u32(), ob.1, 0, ob_reads),
        ];
        // `T`-free, so never the OT spelling, which converted a `C`.
        for _ in 0..tc.draw(gs::integers::<usize>().min_value(0).max_value(6)) {
            let spelling: SmallVec<Base, 4> = (0..inserted.len()).map(|_| base(b"ACG")).collect();
            let anchor = tc.draw(gs::integers::<usize>().min_value(2).max_value(len - 1));
            let anchor = start + u32::try_from(anchor).expect("fits");
            columns.push(stranded_column(anchor, IndelAllele::Insertion(spelling), 0, 1));
        }
        let anchor = pos(start + u32::try_from(anchor).expect("fits"));
        let truth =
            left_normalised(anchor, &IndelAllele::Insertion(inserted.into_iter().collect()), &at);
        let events = events(&columns, &reference, start);
        assert!(events.len() <= MAX_EVENTS);
        // A distractor may spell the truth elsewhere in its run.
        let first =
            events.first().map(|(anchor, allele)| left_normalised(pos(*anchor), allele, &at));
        assert_eq!(first, Some(truth));
    }

    /// One strand never merges: two OT spellings, or an allele the other
    /// strand's reads carry too, in any of its spellings, add nothing.
    #[test]
    fn spellings_of_one_strand_do_not_merge() {
        const CHR4: &[u8] = b"CTGCCATTTTTGCTGACATGTGTAAAGTGATCATTTCTAA";
        let ot_only = [
            stranded_column(1014, IndelAllele::Deletion(bases(b"AC")), 3, 0),
            stranded_column(1017, IndelAllele::Deletion(bases(b"TG")), 2, 0),
        ];
        assert_eq!(events(&ot_only, CHR4, 1000).len(), 2);
        let balanced = [
            stranded_column(1014, IndelAllele::Deletion(bases(b"AC")), 3, 0),
            stranded_column(1017, IndelAllele::Deletion(bases(b"TG")), 2, 2),
        ];
        assert_eq!(events(&balanced, CHR4, 1000).len(), 2);
        // chr12:3385917 leaned OB on 5 OT and 6 OB reads.
        let leaning = [
            stranded_column(1014, IndelAllele::Deletion(bases(b"AC")), 3, 0),
            stranded_column(1017, IndelAllele::Deletion(bases(b"TG")), 5, 6),
        ];
        assert_eq!(events(&leaning, CHR4, 1000).len(), 2);
        // OT reads place the same deletion one base on, as `GT`.
        let placed_apart = [
            stranded_column(1014, IndelAllele::Deletion(bases(b"AC")), 3, 0),
            stranded_column(1017, IndelAllele::Deletion(bases(b"TG")), 0, 3),
            stranded_column(1018, IndelAllele::Deletion(bases(b"GT")), 3, 0),
        ];
        assert_eq!(events(&placed_apart, CHR4, 1000).len(), 3);
    }

    /// The recount sees only alleles under a floor of `min_reads`, an event
    /// is always an allele some column's reads spell (strandless reads merge
    /// nothing), with its spelling or recounted support at its floor, the
    /// alleles the spellings admit stay first, and a recount that returns the
    /// spelling fragments changes nothing.
    #[hegel::test]
    fn the_recount_only_lifts_spelled_alleles_under_their_floor(tc: TestCase) {
        let n = tc.draw(gs::integers::<u32>().min_value(1).max_value(8));
        let columns: Vec<PileupMetrics> = (0..n)
            .map(|i| {
                let size = tc.draw(gs::integers::<usize>().min_value(1).max_value(3));
                let deleted: SmallVec<Base, 4> = (0..size).map(|_| Base::A).collect();
                let total = tc.draw(gs::integers::<u32>().min_value(1).max_value(4));
                let allele = IndelAllele::Deletion(deleted);
                let mut column = stranded_column(1000 + 3 * i, allele, 0, 0);
                column.pos_metrics.depth = tc.draw(gs::integers::<u32>().max_value(80));
                if let Some(data) = column.indel_data.as_deref_mut()
                    && let Some(counted) = data.counts.alleles.first_mut()
                {
                    counted.total = total;
                }
                column
            })
            .collect();
        let spelled = |event: &Event| {
            columns.iter().find(|c| c.pos == event.anchor).and_then(|c| {
                let data = c.indel_data.as_deref()?;
                let counted = data.counts.alleles.first()?;
                (Some(&counted.allele) == event.allele.as_indel()).then_some(counted.total)
            })
        };
        let lifts: Vec<u32> =
            (0..n).map(|_| tc.draw(gs::integers::<u32>().min_value(0).max_value(3))).collect();
        let lift = |event: &Event| {
            let i = (event.anchor.as_u32() - 1000) / 3;
            lifts.get(usize::try_from(i).expect("fits")).copied().unwrap_or(0)
        };
        let floor = CandidateFloor { min_reads: 2 };
        let mut seen = Vec::new();
        let events = cluster_candidates(
            columns.iter(),
            floor,
            |_| None,
            |_| None,
            |under| {
                assert_eq!(spelled(&under.event), Some(under.spelled));
                assert!(under.spelled < under.floor && under.floor <= floor.min_reads);
                assert!(under.rivals.iter().all(|rival| spelled(rival) >= Some(2)));
                seen.push(under.event.clone());
                under.spelled + lift(&under.event)
            },
        );
        for event in &events {
            let total = spelled(event).expect("an allele the reads spell");
            let support = if seen.contains(event) { total + lift(event) } else { total };
            let column = columns.iter().find(|c| c.pos == event.anchor).expect("its column");
            assert!(support >= floor.at(column.pos_metrics.depth));
        }
        let plain =
            cluster_candidates(columns.iter(), floor, |_| None, |_| None, |under| under.spelled);
        assert_eq!(events.get(..plain.len()), Some(&plain[..]), "a recount displaced an allele");
        let unlifted = cluster_candidates(
            columns.iter(),
            floor,
            |_| None,
            |_| None,
            |under| spelled(&under.event).unwrap_or(0),
        );
        assert_eq!(plain, unlifted);
    }

    /// A column at most `deepest_at_min` deep has a floor of `min_reads`,
    /// one deeper a higher floor; the recount is off in a run deeper than
    /// that and as it was in one at most that deep.
    #[hegel::test]
    fn the_recount_is_off_exactly_where_the_runs_floor_is_over_min_reads(tc: TestCase) {
        let floor =
            CandidateFloor { min_reads: tc.draw(gs::integers::<u32>().min_value(1).max_value(50)) };
        let deepest = floor.deepest_at_min();
        assert_eq!(floor.at(deepest), floor.min_reads);
        assert!(floor.at(deepest + 1) > floor.min_reads);
        let recount: IndelRecount = "3.5".parse().expect("a threshold");
        assert_eq!(recount.in_run(floor, None), recount);
        assert_eq!(
            recount.in_run(floor, Some(f32::from(u16::try_from(deepest).expect("fits")))),
            recount
        );
        assert_eq!(
            recount.in_run(floor, Some(f32::from(u16::try_from(deepest + 1).expect("fits")))),
            IndelRecount::OFF
        );
    }

    /// An allele with a base the read did not call matches every fragment
    /// there, so it is never recounted.
    #[test]
    fn an_allele_with_an_unknown_base_is_not_recounted() {
        let columns = [stranded_column(1000, IndelAllele::Insertion(bases(b"ANA")), 1, 0)];
        let events = cluster_candidates(
            columns.iter(),
            CandidateFloor { min_reads: 2 },
            |_| None,
            |_| None,
            |_| unreachable!("recounted"),
        );
        assert!(events.is_empty());
    }

    /// An indel applied to a reference window and read back off it is the
    /// indel, both left-normalised.
    #[hegel::test]
    fn an_applied_indel_reads_back_as_itself(tc: TestCase) {
        let acgt = [Base::A, Base::C, Base::G, Base::T];
        let len = tc.draw(gs::integers::<usize>().min_value(4).max_value(30));
        let reference: Vec<Base> = (0..len).map(|_| tc.draw(gs::sampled_from(&acgt))).collect();
        let anchor = tc.draw(gs::integers::<usize>().min_value(0).max_value(len - 2));
        let size = tc.draw(gs::integers::<usize>().min_value(1).max_value(len - anchor - 1));
        let (head, tail) = reference.split_at(anchor + 1);
        let (allele, haplotype) = if tc.draw(gs::booleans()) {
            let inserted: SmallVec<Base, 4> =
                (0..size).map(|_| tc.draw(gs::sampled_from(&acgt))).collect();
            let haplotype = [head, &inserted, tail].concat();
            (IndelAllele::Insertion(inserted), haplotype)
        } else {
            let deleted = tail.get(..size).expect("in the window").iter().copied().collect();
            (IndelAllele::Deletion(deleted), [head, tail.get(size..).unwrap_or_default()].concat())
        };
        let at = |p: Pos0| reference.get(p.as_usize()).copied();
        let anchor = pos(u32::try_from(anchor).expect("fits"));
        let expected = left_normalised(anchor, &allele, &at);
        let (offset, found) = indel_against(&reference, &haplotype).expect("one indel");
        let found_anchor = pos(u32::try_from(offset).expect("fits"));
        assert_eq!(left_normalised(found_anchor, &found, &at), expected);
    }
}
