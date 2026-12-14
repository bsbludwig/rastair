//! Reconsider genotypes using the first-pass heterozygotes: a biallelic
//! homozygous SNV's, and every unphased indel column's.
//!
//! A fragment over a candidate that also votes at a trusted marker says which
//! haplotype of the marker's block it came from. Markers whose local haplotypes
//! overlap the candidate's cluster are left out, as they score the same reads
//! against the same events. Leaving out a site can change how the rest of its
//! connected component is cut, so a component holding two or more of the
//! markers a candidate reaches is solved again without it. Only the fragments
//! of that component take part: the solver never joins components, and
//! guarded sites never move unguarded ones.
//!
//! Blocks have independent orientations, so every block reaching at least two
//! of the candidate's fragments contributes to its likelihood ([`Linkage`]).
//! A fragment reaching two blocks counts in the one it votes for most strongly,
//! chosen blind to the candidate's bases. A marker that is the only one of its
//! block a candidate reaches needs no phase, so only its votes weigh the
//! fragment; otherwise a vote is also capped by its site's phase quality.
//!
//! An SNV is revised only from two copies to one, and not at a column more
//! than twice the run's depth: there a collapsed duplication is likelier than
//! a hidden allele, and its paralog's reads would pass as the other copy. An
//! indel column, whose record covers the reference and up to two alleles at
//! one anchor, takes the genotype the linked fragments make tenfold likelier
//! than every other, where that differs from the first pass and the reads
//! alone do not already make it so ([`revised_indels`]): an allele the reads
//! left short of its margin, a het that was stutter, a homozygote that was a
//! het, or two lengths called as one. In a long run two lengths differ by one
//! slip, which costs a read under the wrong length little, so read counts
//! cannot tell PCR stutter from an allele; stutter falls on both chromosomes,
//! an allele on one. A phased indel is left as it is, as its record carries
//! its phase call, and a column with a called SNV is left to the SNV.
//!
//! `RASTAIR_LOG=rastair::phasing::dosage=debug` writes one tab-separated
//! `dosage` row per scored event of each core column (see [`report`]), and
//! `rastair::phasing::indels=debug` an `indels` row per indel column the linked
//! fragments reach (see [`report_indels`]).
use super::{
    Cost, DepthScale, FragmentId, MIN_MAPQ, SiteKind,
    problem::{self, AlleleSupport, Fragment, PhaseProblem, SiteAllele, SiteIndex, SiteMap},
    solver::{Solution, solve},
};
use crate::{
    call::{
        pair_hmm::{
            Allele, Event, EventIdx, GenotypeLikelihoods, HaplotypeScores, Linkage, Margin,
        },
        pileup::indels::IndelAllele,
        variant_calling::{
            GenotypeTag, GtAllele,
            indel_calling::{BiallelicRecord, IndelCall, IndelRecords, RecordScore},
        },
    },
    metrics::PileupMetrics,
    utils::MappingQualityExt,
};
use rustc_hash::{FxHashMap, FxHashSet};
use seqair_types::{Base, Pos0, SmallVec};
use std::{cell::RefCell, cmp::Reverse, num::NonZeroU8, ops::RangeInclusive};

/// The reference span the events of a cluster cover.
fn extent(scores: &HaplotypeScores) -> Option<RangeInclusive<u64>> {
    let events = scores.cluster().events();
    let start = events.iter().map(|e| e.anchor.as_u64()).min()?;
    let end = events
        .iter()
        .map(|e| {
            let len = match e.allele.as_indel() {
                Some(IndelAllele::Deletion(seq)) => seq.len() as u64,
                _ => 0,
            };
            e.anchor.as_u64().saturating_add(len)
        })
        .max()?;
    Some(start..=end)
}

fn overlaps(a: &RangeInclusive<u64>, b: &RangeInclusive<u64>) -> bool {
    a.start() <= b.end() && b.start() <= a.end()
}

/// Where a site sits in a solution: its block, named by the block's first
/// unguarded site, the allele on the block's first haplotype, and the site's
/// phase quality.
#[derive(Debug, Clone, Copy)]
struct Frame {
    block: SiteIndex,
    first: SiteAllele,
    quality: Cost,
}

fn frames(problem: &PhaseProblem, solution: &Solution) -> SiteMap<Frame> {
    let mut frames = SiteMap::from_fn(&problem.sites, |site| Frame {
        block: site,
        first: SiteAllele::First,
        quality: Cost(Cost::CAP),
    });
    for block in &solution.blocks {
        // A guarded site hangs on a block only while its votes count, and a
        // refit leaves them out, so the name breaking ties in [`link`] would
        // otherwise depend on which solve placed it.
        if let Some(head) = block.iter().find(|phased| problem.sites[phased.site].guard.is_none()) {
            for phased in block {
                frames[phased.site] =
                    Frame { block: head.site, first: phased.allele, quality: phased.quality };
            }
        }
    }
    frames
}

/// The unguarded sites the fragments connect, each named by one of its sites:
/// what the solver can join into a block, and a little more, as it also drops
/// links whose votes cancel.
fn components(problem: &PhaseProblem) -> SiteMap<SiteIndex> {
    fn root(parent: &mut SiteMap<SiteIndex>, mut site: SiteIndex) -> SiteIndex {
        while parent[site] != site {
            let up = parent[parent[site]];
            parent[site] = up;
            site = up;
        }
        site
    }
    let mut parent = SiteMap::from_fn(&problem.sites, |site| site);
    for fragment in &problem.fragments {
        let mut unguarded =
            fragment.supports.iter().filter(|v| problem.sites[v.site].guard.is_none());
        let Some(first) = unguarded.next() else { continue };
        for other in unguarded {
            let (a, b) = (root(&mut parent, first.site), root(&mut parent, other.site));
            parent[a.max(b)] = a.min(b);
        }
    }
    SiteMap::from_fn(&problem.sites, |site| root(&mut parent, site))
}

/// A block as [`link`] tells them apart: whether its frame comes from a
/// refit, and its first unguarded site. A refit names its blocks by sites of the
/// components it solved, which the first pass's blocks used there never mix with.
type BlockName = (bool, SiteIndex);

/// The fragments' chances of coming from each block's first haplotype, from
/// their votes at the sites `frame` places in blocks.
fn link(
    votes: &[(FragmentId, AlleleSupport)],
    frame: impl Fn(SiteIndex) -> (BlockName, Frame),
) -> Linkage {
    let mut touched: SmallVec<SiteIndex, 8> = votes.iter().map(|(_, v)| v.site).collect();
    touched.sort_unstable();
    touched.dedup();
    let frames: SmallVec<(BlockName, Frame), 8> = touched.iter().map(|&site| frame(site)).collect();
    let alone = |block: BlockName| frames.iter().filter(|(b, _)| *b == block).count() == 1;
    let mut sides: Vec<(FragmentId, BlockName, [u8; 2])> = votes
        .iter()
        .filter_map(|&(id, vote)| {
            let &(block, frame) = frames.get(touched.binary_search(&vote.site).ok()?)?;
            let cost = if alone(block) { vote.cost.0 } else { vote.cost.0.min(frame.quality.0) };
            let side = if frame.first == vote.allele { [cost, 0] } else { [0, cost] };
            Some((id, block, side))
        })
        .collect();
    sides.sort_unstable_by_key(|&(id, block, _)| (id, block));
    // Several local markers may derive their votes from the same pair-HMM
    // row. The strongest vote on either side bounds one molecule's confidence.
    let merged: Vec<(FragmentId, BlockName, [u8; 2])> = sides
        .chunk_by(|a, b| (a.0, a.1) == (b.0, b.1))
        .filter_map(|run| {
            let &(id, block, _) = run.first()?;
            let side = run.iter().fold([0, 0], |[a, b], &(_, _, [x, y])| [a.max(x), b.max(y)]);
            Some((id, block, side))
        })
        .collect();
    Linkage::new(merged.chunk_by(|a, b| a.0 == b.0).filter_map(|run| {
        let &(id, block, [a, b]) = run
            .iter()
            .filter(|(_, _, [a, b])| a != b)
            .max_by_key(|&&(_, block, [a, b])| (a.abs_diff(b), Reverse(block)))?;
        Some((block, id, 1.0 / (1.0 + 10f64.powf((f64::from(b) - f64::from(a)) / 10.0))))
    }))
}

/// A re-solve without some sites, kept for the next candidate: the
/// candidates of one cluster leave out the same ones.
struct Refit {
    left_out: SmallVec<SiteIndex, 4>,
    frames: SiteMap<Frame>,
}

struct Markers<'a> {
    problem: &'a PhaseProblem,
    /// Every fragment's votes, guarded sites' included.
    votes: FxHashMap<FragmentId, &'a [AlleleSupport]>,
    /// The span of each site's own cluster.
    spans: SiteMap<RangeInclusive<u64>>,
    /// How far any site's span reaches from its position: the window to
    /// search for sites overlapping a candidate.
    reach: u64,
    component: SiteMap<SiteIndex>,
    /// The fragments over two or more unguarded sites, by component.
    linking: FxHashMap<SiteIndex, Vec<&'a Fragment>>,
    frames: SiteMap<Frame>,
    cut: Cost,
    refit: RefCell<Option<Refit>>,
}

impl<'a> Markers<'a> {
    fn new(
        problem: &'a PhaseProblem,
        solution: &Solution,
        spans: SiteMap<RangeInclusive<u64>>,
        cut: Cost,
    ) -> Self {
        let reach = problem
            .sites
            .indices()
            .map(|site| {
                let pos = problem.sites[site].pos.as_u64();
                let span = &spans[site];
                pos.saturating_sub(*span.start()).max(span.end().saturating_sub(pos))
            })
            .max()
            .unwrap_or(0);
        let component = components(problem);
        let mut linking: FxHashMap<SiteIndex, Vec<&Fragment>> = FxHashMap::default();
        for fragment in &problem.fragments {
            let mut unguarded =
                fragment.supports.iter().filter(|v| problem.sites[v.site].guard.is_none());
            if let (Some(first), Some(_)) = (unguarded.next(), unguarded.next()) {
                linking.entry(component[first.site]).or_default().push(fragment);
            }
        }
        Self {
            frames: frames(problem, solution),
            votes: problem.fragments.iter().map(|f| (f.id, f.supports.as_ref())).collect(),
            problem,
            spans,
            reach,
            component,
            linking,
            cut,
            refit: RefCell::new(None),
        }
    }

    /// The sites whose own cluster overlaps `span`.
    fn overlapping(&self, span: &RangeInclusive<u64>) -> SmallVec<SiteIndex, 4> {
        let from = span.start().saturating_sub(self.reach);
        let to = span.end().saturating_add(self.reach);
        self.problem
            .sites
            .within(from, to)
            .filter(|&site| overlaps(&self.spans[site], span))
            .collect()
    }

    /// The usable votes of `fragments`: at unguarded sites not `left_out`.
    fn votes(
        &self,
        left_out: &[SiteIndex],
        fragments: impl IntoIterator<Item = FragmentId>,
    ) -> Vec<(FragmentId, AlleleSupport)> {
        let usable =
            |site: SiteIndex| self.problem.sites[site].guard.is_none() && !left_out.contains(&site);
        let mut votes = Vec::new();
        for id in fragments {
            if let Some(supports) = self.votes.get(&id) {
                votes.extend(supports.iter().filter(|v| usable(v.site)).map(|&v| (id, v)));
            }
        }
        votes
    }

    /// How the candidate's fragments link to blocks of markers outside `span`.
    fn linkage(
        &self,
        span: &RangeInclusive<u64>,
        fragments: impl IntoIterator<Item = FragmentId>,
    ) -> Linkage {
        let left_out = self.overlapping(span);
        let votes = self.votes(&left_out, fragments);
        if votes.is_empty() {
            return Linkage::default();
        }
        // A component the candidate reaches at one marker needs no phase, so
        // leaving a site out of it changes nothing.
        let shared = |component: SiteIndex| {
            let mut sites = votes.iter().filter(|(_, v)| self.component[v.site] == component);
            sites.next().is_some_and(|(_, first)| sites.any(|(_, v)| v.site != first.site))
        };
        let refit: SmallVec<SiteIndex, 4> = left_out
            .iter()
            .copied()
            .filter(|&site| self.problem.sites[site].guard.is_none())
            .filter(|&site| shared(self.component[site]))
            .collect();
        if refit.is_empty() {
            return link(&votes, |site| ((false, self.frames[site].block), self.frames[site]));
        }
        let mut cache = self.refit.borrow_mut();
        let cached = match cache.take() {
            Some(cached) if cached.left_out == refit => cached,
            _ => Refit { frames: self.solve_without(&refit), left_out: refit },
        };
        let linkage = link(&votes, |site| {
            if cached.left_out.iter().any(|&out| self.component[out] == self.component[site]) {
                let frame = cached.frames[site];
                ((true, frame.block), frame)
            } else {
                ((false, self.frames[site].block), self.frames[site])
            }
        });
        *cache = Some(cached);
        linkage
    }

    /// The frames of the components of `left_out` solved without those sites.
    fn solve_without(&self, left_out: &[SiteIndex]) -> SiteMap<Frame> {
        let mut components: SmallVec<SiteIndex, 4> =
            left_out.iter().map(|&site| self.component[site]).collect();
        components.sort_unstable();
        components.dedup();
        let fragments = components
            .iter()
            .filter_map(|component| self.linking.get(component))
            .flatten()
            .filter_map(|fragment| {
                let supports: SmallVec<AlleleSupport, 4> = fragment
                    .supports
                    .iter()
                    .filter(|v| {
                        self.problem.sites[v.site].guard.is_none() && !left_out.contains(&v.site)
                    })
                    .copied()
                    .collect();
                (supports.len() > 1).then_some(Fragment { id: fragment.id, supports })
            })
            .collect();
        let problem = PhaseProblem { sites: self.problem.sites.clone(), fragments };
        frames(&problem, &solve(&problem, self.cut.into()))
    }

    fn review(&self, p: &PileupMetrics, diagnostic: bool, phased_indel: bool) -> Option<Revision> {
        let snv = snv_reviewable(p);
        let indel = indels_reviewable(p, phased_indel);
        if !snv && !indel && !diagnostic {
            return None;
        }
        // A second proposed edit at this column makes a per-record revision
        // ambiguous; only a lone SNV homozygote to one copy is revised, every
        // other SNV change is proposed only to make the column ambiguous.
        let mut proposals: SmallVec<Option<Revision>, 2> = SmallVec::new();
        for group in candidates(p) {
            let eligible = match group.kind {
                SiteKind::Snv => snv,
                SiteKind::Indel => indel,
            };
            if !eligible && !diagnostic {
                continue;
            }
            let linkage = extent(group.scores).map_or_else(Linkage::default, |span| {
                let fragments = group
                    .scores
                    .reads()
                    .iter()
                    .filter(|r| r.mapq.at_least(MIN_MAPQ))
                    .filter_map(|r| r.fragment);
                self.linkage(&span, fragments)
            });
            if linkage.is_empty() && !diagnostic {
                continue;
            }
            for &(event, copies) in &group.events {
                let (before, after) = group.scores.linked_dosage(event, &linkage);
                if diagnostic {
                    report(p, group.scores, event, copies, linkage.fragments(), before, after);
                }
                if group.kind == SiteKind::Snv
                    && eligible
                    && let Some(new) = changed_dosage(copies, before, after)
                {
                    proposals.push(
                        ((copies, new) == (2, 1))
                            .then(|| Revision::Snv(GenotypeLikelihoods::biallelic(after))),
                    );
                }
            }
            if group.kind == SiteKind::Indel
                && let Some(records) = revised_indels(p, group.scores, &linkage, eligible)
            {
                proposals.push(Some(Revision::Indel(Box::new(records))));
            }
        }
        let mut proposals = proposals.into_iter();
        match (proposals.next(), proposals.next()) {
            (Some(revision), None) => revision,
            _ => None,
        }
    }
}

enum Revision {
    /// A homozygous SNV's likelihoods, now favouring one copy.
    Snv(GenotypeLikelihoods),
    /// A column's indel records, rewritten: boxed, as they are eight times the
    /// size of an SNV's likelihoods.
    Indel(Box<IndelRecords>),
}

/// The column's indel records rewritten to the genotype the linked fragments
/// make tenfold likelier than every other, where that differs from the first
/// pass and the reads alone do not already make it so. `None` also when the
/// column is not `eligible`, after the diagnostic row.
fn revised_indels(
    p: &PileupMetrics,
    scores: &HaplotypeScores,
    linkage: &Linkage,
    eligible: bool,
) -> Option<IndelRecords> {
    let records = &p.indel_data.as_deref()?.scored.as_ref()?.records;
    let calls: SmallVec<&IndelCall, 2> = records.scored_calls().map(|(call, _)| call).collect();
    let events: SmallVec<EventIdx, 2> = calls.iter().map(|call| call.event).collect();
    let first_pass = first_pass_genotype(records)?;
    let verdict = scores.verdict();
    let (before, after) =
        scores.linked_genotypes(&events, |other| verdict.is_called(other), linkage);
    if tracing::enabled!(target: "rastair::phasing::indels", tracing::Level::DEBUG) {
        report_indels(p, scores, &events, first_pass, linkage.fragments(), &before, &after);
    }
    let target = after.likeliest()?;
    let [low, high] = target;
    let decisive = Margin::PRESENT.log10();
    if !eligible
        || target == first_pass
        || before.lead(low, high) >= decisive
        || after.lead(low, high) < decisive
    {
        return None;
    }
    if let [first, second] = calls.as_ref()
        && let genotype @ GenotypeTag::AltHet(..) = GenotypeTag::from_alleles(low, high)
    {
        // As sure as its less certain allele, as a first-pass compound is.
        let quality = after.presence(GtAllele::Alt(ONE)).min(after.presence(GtAllele::Alt(TWO)));
        return Some(IndelRecords::Compound {
            calls: [
                IndelCall { genotype, ..(*first).clone() },
                IndelCall { genotype, ..(*second).clone() },
            ],
            score: RecordScore { quality: quality.qual(), likelihoods: after },
        });
    }
    let copies =
        |number: usize| target.iter().filter(|a| usize::from(a.number()) == number).count();
    let separate = calls.iter().enumerate().map(|(i, &call)| {
        let genotype = match copies(i + 1) {
            0 => GenotypeTag::HomRef,
            1 => GenotypeTag::RefHet(ONE),
            _ => GenotypeTag::HomAlt(ONE),
        };
        // The record's own likelihoods, the other allele at its anchor held
        // where the revised genotype puts it.
        let held = |other: EventIdx| match events.iter().position(|&e| e == other) {
            Some(j) => copies(j + 1) > 0,
            None => verdict.is_called(other),
        };
        let likelihoods = scores.linked_genotypes(&[call.event], held, linkage).1;
        let quality = likelihoods.presence(GtAllele::Alt(ONE)).qual();
        BiallelicRecord {
            call: IndelCall { genotype, ..call.clone() },
            score: RecordScore { quality, likelihoods },
        }
    });
    Some(IndelRecords::Separate(separate.collect()))
}

/// The first pass's genotype over the record's alleles, in record order.
fn first_pass_genotype(records: &IndelRecords) -> Option<[GtAllele; 2]> {
    let alleles: SmallVec<GtAllele, 4> = match records {
        IndelRecords::Compound { .. } => {
            [GtAllele::Alt(ONE), GtAllele::Alt(TWO)].into_iter().collect()
        }
        IndelRecords::Separate(separate) => {
            let mut alleles = SmallVec::new();
            for (i, record) in separate.iter().enumerate() {
                let number = NonZeroU8::new(u8::try_from(i + 1).ok()?)?;
                let copies = record.call.genotype.alleles().into_iter().filter(|a| a.number() > 0);
                alleles.extend(copies.map(|_| GtAllele::Alt(number)));
            }
            alleles
        }
    };
    let mut alleles = alleles.into_iter().chain(std::iter::repeat(GtAllele::Ref));
    let pair = [alleles.next()?, alleles.next()?];
    // Two alleles are a genotype; a third is not.
    (alleles.next()? == GtAllele::Ref)
        .then_some(pair)
        .map(|[a, b]| if a.number() <= b.number() { [a, b] } else { [b, a] })
}

const ONE: NonZeroU8 = NonZeroU8::MIN;
const TWO: NonZeroU8 = NonZeroU8::new(2).expect("nonzero");

/// A column's events scored together, with the copies the first pass gave each.
struct Candidates<'a> {
    kind: SiteKind,
    scores: &'a HaplotypeScores,
    events: SmallVec<(EventIdx, usize), 4>,
}

fn candidates(p: &PileupMetrics) -> impl Iterator<Item = Candidates<'_>> {
    let indels = p.indel_data.as_deref().and_then(|d| d.scored.as_ref()).map(|data| {
        let events = data.records.scored_calls().map(|(call, _)| {
            let copies = match &data.records {
                IndelRecords::Compound { .. } => 1,
                IndelRecords::Separate(_) => {
                    call.genotype.alleles().into_iter().filter(|a| a.number() > 0).count()
                }
            };
            (call.event, copies)
        });
        Candidates { kind: SiteKind::Indel, scores: &data.scores, events: events.collect() }
    });
    let snvs = p.snv_scores.as_deref().map(|scores| {
        let copies = |base: Base| {
            let genotype = p
                .pos_metrics
                .genotype
                .as_ref()
                .filter(|_| p.find_alt(base).is_some_and(|alt| alt.called()));
            genotype.map_or(0, |g| {
                g.genotype.alleles().into_iter().filter(|&a| p.allele_base(a) == Some(base)).count()
            })
        };
        let events =
            scores.base_events_at(p.pos).filter_map(|event| match scores.event(event)? {
                Event { allele: Allele::Base(base), .. } => Some((event, copies(*base))),
                _ => None,
            });
        Candidates { kind: SiteKind::Snv, scores, events: events.collect() }
    });
    indels.into_iter().chain(snvs)
}

pub(super) fn phase(
    pileups: &mut [PileupMetrics],
    core: &impl Fn(Pos0) -> bool,
    scale: DepthScale,
    cut: Cost,
) -> (PhaseProblem, Solution) {
    let problem = problem::with_singletons(pileups, scale);
    let solution = solve(&problem, cut.into());
    let log = tracing::enabled!(target: "rastair::phasing::dosage", tracing::Level::DEBUG);
    let diagnostic = |p: &PileupMetrics| log && core(p.pos);
    // A phased indel's records carry its phase call; it stays as phased.
    let indel_sites = |problem: &PhaseProblem| -> FxHashSet<usize> {
        problem
            .sites
            .indices()
            .map(|site| &problem.sites[site])
            .filter(|site| site.kind == SiteKind::Indel)
            .map(|site| site.pileup)
            .collect()
    };
    let phased = indel_sites(&problem);
    let reviewed = |(index, p): (usize, &PileupMetrics)| {
        diagnostic(p) || snv_reviewable(p) || indels_reviewable(p, phased.contains(&index))
    };
    if (problem.sites.is_empty() && !log) || !pileups.iter().enumerate().any(reviewed) {
        return (problem, solution);
    }
    let spans = SiteMap::from_fn(&problem.sites, |i| {
        let site = &problem.sites[i];
        let scores = pileups.get(site.pileup).and_then(|p| match site.kind {
            SiteKind::Snv => p.snv_scores.as_deref(),
            SiteKind::Indel => Some(&p.indel_data.as_deref()?.scored.as_ref()?.scores),
        });
        // Every site is built from its scores; its position stands in otherwise.
        scores.and_then(extent).unwrap_or_else(|| site.pos.as_u64()..=site.pos.as_u64())
    });
    let markers = Markers::new(&problem, &solution, spans, cut);
    let mut revised_snvs = false;
    let mut indels = Vec::new();
    for (index, p) in pileups.iter_mut().enumerate() {
        match markers.review(p, diagnostic(p), phased.contains(&index)) {
            Some(Revision::Snv(likelihoods)) => {
                if let Some(gt) = &mut p.pos_metrics.genotype {
                    revised_snvs |= gt.revise_hom_alt(likelihoods);
                }
            }
            Some(Revision::Indel(records)) => indels.push((index, *records)),
            None => {}
        }
    }
    // Newly heterozygous SNPs can pass the usual marker gates. A rescued indel
    // cannot bridge blocks on the strength of the phase that rescued it.
    let (problem, solution) = if revised_snvs {
        let problem = problem::build_problem(pileups, scale);
        let solution = solve(&problem, cut.into());
        (problem, solution)
    } else {
        (problem, solution)
    };
    let phased = indel_sites(&problem);
    for (index, revised) in indels {
        if phased.contains(&index) {
            continue;
        }
        if let Some(scored) = pileups
            .get_mut(index)
            .and_then(|p| p.indel_data.as_deref_mut())
            .and_then(|d| d.scored.as_mut())
        {
            scored.records = revised;
        }
    }
    (problem, solution)
}

/// Depth above this multiple of the run's suggests a collapsed duplication,
/// whose paralog reads would pass as the other allele.
const MAX_REVIEW_DEPTH_RATIO: f64 = 2.0;

/// A column whose one called variant is a homozygous SNV, at no more than
/// [`MAX_REVIEW_DEPTH_RATIO`] times the run's depth where that is known.
fn snv_reviewable(p: &PileupMetrics) -> bool {
    let expected = f64::from(p.pos_metrics.expected_depth);
    let deep = expected > 0.0 && f64::from(p.pos_metrics.depth) > MAX_REVIEW_DEPTH_RATIO * expected;
    !deep
        && single_hom_alt(p)
        && p.pos_metrics
            .genotype
            .as_ref()
            .is_some_and(|g| matches!(g.genotype, GenotypeTag::HomAlt(_)))
}

/// A column with scored indels, no called SNV, and no indel the phaser placed.
fn indels_reviewable(p: &PileupMetrics, phased: bool) -> bool {
    !phased
        && p.pos_metrics.genotype.as_ref().is_none_or(|g| g.genotype == GenotypeTag::HomRef)
        && p.indel_data.as_deref().is_some_and(|d| d.scored.is_some())
}

fn single_hom_alt(p: &PileupMetrics) -> bool {
    let snv = p.pos_metrics.genotype.as_ref().map(|g| g.genotype);
    let indels = p
        .indel_data
        .as_deref()
        .and_then(|d| d.scored.as_ref())
        .into_iter()
        .flat_map(|s| s.records.scored_calls().map(|(c, _)| c.genotype));
    let mut called = snv.into_iter().chain(indels).filter(|g| *g != GenotypeTag::HomRef);
    matches!(called.next(), Some(GenotypeTag::HomAlt(_))) && called.next().is_none()
}

fn changed_dosage(copies: usize, before: [f64; 3], after: [f64; 3]) -> Option<usize> {
    let winner = |scores: &[f64; 3]| {
        let best = scores.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        scores.iter().position(|&s| s == best && s.is_finite())
    };
    if winner(&before)? != copies {
        return None;
    }
    let new = winner(&after)?;
    let best = *after.get(new)?;
    (new != copies
        && after.iter().enumerate().all(|(i, &s)| i == new || best - s >= Margin::PRESENT.log10()))
    .then_some(new)
}

/// The `dosage` debug row: contig, 1-based position, REF, ALT, first-pass
/// copies, linked fragments, then the unlinked and the linked `log10`
/// likelihoods of zero, one and two copies.
fn report(
    p: &PileupMetrics,
    scores: &HaplotypeScores,
    event: EventIdx,
    copies: usize,
    links: usize,
    before: [f64; 3],
    after: [f64; 3],
) {
    let Some(e) = scores.event(event) else { return };
    let bases = |seq: &[Base]| seq.iter().map(ToString::to_string).collect::<String>();
    let anchor = p.reference_base;
    let (reference, alt) = match &e.allele {
        Allele::Base(b) => (anchor.to_string(), b.to_string()),
        Allele::Indel(IndelAllele::Insertion(seq)) => {
            (anchor.to_string(), format!("{anchor}{}", bases(seq)))
        }
        Allele::Indel(IndelAllele::Deletion(seq)) => {
            (format!("{anchor}{}", bases(seq)), anchor.to_string())
        }
    };
    let contig = p.contig_name();
    let pos = p.pos.as_u64() + 1;
    let [b0, b1, b2] = before;
    let [a0, a1, a2] = after;
    tracing::debug!(
        target: "rastair::phasing::dosage",
        "dosage\t{contig}\t{pos}\t{reference}\t{alt}\t{copies}\t{links}\t{b0:.5}\t{b1:.5}\t{b2:.5}\t{a0:.5}\t{a1:.5}\t{a2:.5}"
    );
}

/// The `indels` debug row of a column the linked fragments reach: contig,
/// 1-based position, its events as the verdict log spells them, the first
/// pass's genotype, linked fragments, then the unlinked and the linked
/// `log10` likelihoods of the record's genotypes in `GL` order.
fn report_indels(
    p: &PileupMetrics,
    scores: &HaplotypeScores,
    events: &[EventIdx],
    first_pass: [GtAllele; 2],
    links: usize,
    before: &GenotypeLikelihoods,
    after: &GenotypeLikelihoods,
) {
    let alleles = events
        .iter()
        .map(|&event| scores.event(event).map_or_else(String::new, |e| format!("{:?}", e.allele)))
        .collect::<Vec<_>>()
        .join(",");
    let [a, b] = first_pass.map(|allele| allele.number());
    let contig = p.contig_name();
    let pos = p.pos.as_u64() + 1;
    let row = |g: &GenotypeLikelihoods| {
        g.log10().iter().map(|l| format!("{l:.5}")).collect::<Vec<_>>().join(",")
    };
    let (before, after) = (row(before), row(after));
    tracing::debug!(
        target: "rastair::phasing::indels",
        "indels\t{contig}\t{pos}\t{alleles}\t{a}/{b}\t{links}\t{before}\t{after}"
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call::phasing::fixtures::{ALT1_READ, REF_READ, het, scored};
    use crate::call::phasing::problem::{Guard, PhaseSite};
    use crate::call::variant_calling::GtAllele;
    use SiteAllele::{First, Second};
    use hegel::{TestCase, generators as gs};
    use std::num::NonZeroU8;

    #[test]
    fn a_change_must_agree_with_the_first_pass_and_beat_both_alternatives() {
        let homozygote = [-3.0, -1.0, 0.0];
        assert_eq!(changed_dosage(2, homozygote, [-1.0, 0.0, -1.0]), Some(1));
        assert_eq!(changed_dosage(2, homozygote, [-0.99, 0.0, -3.0]), None);
        assert_eq!(changed_dosage(2, homozygote, [-3.0, 0.0, -0.99]), None);
        assert_eq!(changed_dosage(2, [-3.0, 0.0, 0.0], [-2.0, 0.0, -2.0]), None);
    }

    const CUT: Cost = Cost(30);

    fn fragment(id: u64) -> FragmentId {
        FragmentId::new(id).expect("nonzero fragment")
    }

    fn site(pos: u32, guard: Option<Guard>) -> PhaseSite {
        PhaseSite {
            pileup: pos as usize,
            kind: SiteKind::Snv,
            pos: Pos0::new(pos).expect("position"),
            alleles: [GtAllele::Ref, GtAllele::Alt(NonZeroU8::MIN)],
            guard,
        }
    }

    fn support(site: u32, allele: SiteAllele, cost: u8) -> AlleleSupport {
        AlleleSupport { site: SiteIndex::new(site), allele, cost: Cost(cost) }
    }

    fn reaching(id: u64, supports: &[AlleleSupport]) -> Fragment {
        Fragment { id: fragment(id), supports: supports.iter().copied().collect() }
    }

    /// Each site's span is its own position.
    fn points(problem: &PhaseProblem) -> SiteMap<RangeInclusive<u64>> {
        SiteMap::from_fn(&problem.sites, |s| {
            let p = problem.sites[s].pos.as_u64();
            p..=p
        })
    }

    /// Left out, the middle het splits its neighbours into two blocks, each
    /// of which the middle site's fragments reach.
    #[test]
    fn a_reviewed_het_cannot_link_its_two_neighbours() {
        let left = [scored(1, REF_READ), scored(2, ALT1_READ)];
        let right = [scored(3, REF_READ), scored(4, ALT1_READ)];
        let sites = [
            het(1000, Base::A, Base::C, &left),
            het(1300, Base::A, Base::C, &[left, right].concat()),
            het(1600, Base::A, Base::C, &right),
        ];
        let problem = problem::with_singletons(&sites, DepthScale::SegmentOnly);
        let solution = solve(&problem, CUT.into());
        assert_eq!(solution.blocks.first().map(Vec::len), Some(3));
        let markers = Markers::new(&problem, &solution, points(&problem), CUT);
        let target = sites.get(1).and_then(|p| p.snv_scores.as_ref()).expect("scored middle site");
        let span = extent(target).expect("a span");
        let linkage = markers.linkage(&span, target.reads().iter().filter_map(|r| r.fragment));
        assert_eq!(
            linkage.blocks(),
            vec![vec![fragment(1), fragment(2)], vec![fragment(3), fragment(4)]]
        );
    }

    /// The fragments reach two blocks the candidate itself would bridge, as a
    /// homozygous call casts no phase vote: both blocks contribute, and a
    /// fragment reaching both counts in the one it votes for more strongly.
    #[test]
    fn a_candidate_between_two_blocks_uses_both() {
        // Sites 0–1 and 2–3 are two blocks; fragments 1–4 reach site 1, 5–8
        // site 2, and fragment 9 both, more strongly at site 2.
        let mut fragments = vec![
            reaching(10, &[support(0, First, 26), support(1, First, 26)]),
            reaching(11, &[support(0, Second, 26), support(1, Second, 26)]),
            reaching(12, &[support(0, First, 26), support(1, First, 26)]),
            reaching(13, &[support(2, First, 26), support(3, Second, 26)]),
            reaching(14, &[support(2, Second, 26), support(3, First, 26)]),
            reaching(15, &[support(2, First, 26), support(3, Second, 26)]),
        ];
        let allele = |id: u64| if id.is_multiple_of(2) { First } else { Second };
        fragments.extend((1..=4).map(|id| reaching(id, &[support(1, allele(id), 20)])));
        fragments.extend((5..=8).map(|id| reaching(id, &[support(2, allele(id), 20)])));
        fragments.push(reaching(9, &[support(1, First, 5), support(2, Second, 20)]));
        let sites = [1000, 1100, 1400, 1500].map(|pos| site(pos, None));
        let problem = PhaseProblem { sites: sites.to_vec().into(), fragments };
        let solution = solve(&problem, CUT.into());
        assert_eq!(solution.blocks.len(), 2);
        let markers = Markers::new(&problem, &solution, points(&problem), CUT);
        let linkage = markers.linkage(&(1250..=1250), (1..=9).map(fragment));
        assert_eq!(
            linkage.blocks(),
            vec![(1..=4).map(fragment).collect::<Vec<_>>(), (5..=9).map(fragment).collect()]
        );
    }

    /// A segment of random sites, some guarded, with random spans around
    /// them, and random fragments over one to three of them.
    #[hegel::composite]
    fn segment(tc: &TestCase) -> (PhaseProblem, Vec<RangeInclusive<u64>>) {
        let count = tc.draw(gs::integers::<u32>().min_value(1).max_value(12));
        let mut pos = 1000;
        let mut sites = Vec::new();
        let mut spans = Vec::new();
        for _ in 0..count {
            pos += tc.draw(gs::integers::<u32>().max_value(60));
            let guarded = tc.draw(gs::integers::<u8>().max_value(3)) == 0;
            sites.push(site(pos, guarded.then_some(Guard::HetDensity)));
            let before = u64::from(tc.draw(gs::integers::<u32>().max_value(40)));
            let after = u64::from(tc.draw(gs::integers::<u32>().max_value(40)));
            spans.push(u64::from(pos) - before..=u64::from(pos) + after);
        }
        let fragments = tc.draw(gs::integers::<u64>().min_value(1).max_value(40));
        let fragments = (1..=fragments)
            .map(|id| {
                let reached = tc.draw(gs::integers::<u32>().min_value(1).max_value(3));
                let mut supports: Vec<AlleleSupport> = (0..reached)
                    .map(|_| {
                        let site = tc.draw(gs::integers::<u32>().max_value(count - 1));
                        let allele = if tc.draw(gs::booleans()) { First } else { Second };
                        support(site, allele, tc.draw(gs::integers::<u8>().max_value(Cost::CAP)))
                    })
                    .collect();
                supports.sort_by_key(|s| s.site);
                supports.dedup_by_key(|s| s.site);
                reaching(id, &supports)
            })
            .collect();
        (PhaseProblem { sites: sites.into(), fragments }, spans)
    }

    /// The linkage after solving the whole segment again without every site
    /// overlapping `span`: what the component-wise, cached refit must give.
    fn linkage_of_a_full_refit(
        markers: &Markers<'_>,
        span: &RangeInclusive<u64>,
        fragments: &[FragmentId],
    ) -> Linkage {
        let sites = &markers.problem.sites;
        let left_out: Vec<SiteIndex> =
            sites.indices().filter(|&site| overlaps(&markers.spans[site], span)).collect();
        let mut problem = markers.problem.clone();
        for fragment in &mut problem.fragments {
            fragment.supports.retain(|s| !left_out.contains(&s.site));
        }
        problem.fragments.retain(|fragment| fragment.supports.len() > 1);
        let refit = frames(&problem, &solve(&problem, markers.cut.into()));
        let votes = markers.votes(&left_out, fragments.iter().copied());
        link(&votes, |site| ((false, refit[site].block), refit[site]))
    }

    /// The guarded site 0 overlaps the candidate and heads the block of sites
    /// 2–3 only while its votes count. Fragment 3 ties between that block and
    /// site 1, and the tie must not go by whether site 0 is attached.
    #[test]
    fn a_left_out_guarded_head_does_not_rename_its_block() {
        let fragments = vec![
            reaching(1, &[support(0, Second, 2), support(2, Second, 2)]),
            reaching(2, &[support(0, Second, 8), support(2, Second, 8), support(3, Second, 8)]),
            reaching(3, &[support(1, Second, 1), support(3, Second, 1)]),
            reaching(4, &[support(0, Second, 6), support(2, Second, 6), support(3, Second, 6)]),
            reaching(5, &[support(1, Second, 7), support(3, Second, 7)]),
            reaching(6, &[support(1, Second, 8), support(3, Second, 8)]),
        ];
        let sites = [
            site(1000, Some(Guard::HetDensity)),
            site(1100, None),
            site(1200, None),
            site(1300, None),
        ];
        let problem = PhaseProblem { sites: sites.to_vec().into(), fragments };
        let solution = solve(&problem, CUT.into());
        let heads: Vec<_> =
            solution.blocks.iter().filter_map(|b| b.first()).map(|p| p.site).collect();
        assert_eq!(heads, vec![SiteIndex::new(0)], "site 0 attaches at the front");
        let markers = Markers::new(&problem, &solution, points(&problem), CUT);
        let span = 1000..=1000;
        let fragments: Vec<FragmentId> = (1..=3).map(fragment).collect();
        let expected = linkage_of_a_full_refit(&markers, &span, &fragments);
        let linkage = markers.linkage(&span, fragments.iter().copied());
        assert_eq!(linkage.blocks(), expected.blocks());
    }

    #[hegel::test]
    fn refitting_only_the_touched_components_matches_a_full_refit(tc: TestCase) {
        let (problem, spans) = tc.draw(segment());
        let spans =
            SiteMap::from_fn(&problem.sites, |s| spans.get(s.get()).cloned().unwrap_or(0..=0));
        let solution = solve(&problem, CUT.into());
        let markers = Markers::new(&problem, &solution, spans, CUT);
        // Several candidates in a row, so the cached refit is reused or replaced.
        for _ in 0..tc.draw(gs::integers::<usize>().min_value(1).max_value(4)) {
            let start = u64::from(tc.draw(gs::integers::<u32>().min_value(950).max_value(1800)));
            let span = start..=start + u64::from(tc.draw(gs::integers::<u32>().max_value(30)));
            let reads = tc.draw(gs::integers::<u64>().max_value(40));
            let fragments: Vec<FragmentId> = (1..=reads).map(fragment).collect();
            let expected = linkage_of_a_full_refit(&markers, &span, &fragments);
            let linkage = markers.linkage(&span, fragments.iter().copied());
            assert_eq!(linkage.blocks(), expected.blocks());
            let weights = linkage.weights();
            let expected = expected.weights();
            assert_eq!(weights.len(), expected.len());
            for ((id, w), (other, e)) in weights.into_iter().zip(expected) {
                assert_eq!(id, other);
                assert!((w - e).abs() < 1e-12, "{id:?}: {w} against {e}");
            }
        }
    }
}
