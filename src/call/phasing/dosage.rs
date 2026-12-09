//! Reconsider biallelic homozygous alternate calls using the first-pass heterozygotes.
//! Leave out every marker whose local haplotypes overlap the target cluster. If that
//! removes a bridge, solve again before using markers on either side. A single marker
//! is a usable frame even when there is no emitted PS. Different blocks have independent
//! orientations; use the block reaching the most target fragments, chosen blind to their bases.
use super::{
    Cost, DepthScale, FragmentId, SiteKind,
    problem::{self, AlleleSupport, PhaseProblem, SiteAllele, SiteIndex, SiteMap},
    solver::{Solution, solve},
};
use crate::{
    call::{
        pair_hmm::{Allele, EventIdx, GenotypeLikelihoods, HaplotypeScores, Margin},
        pileup::indels::IndelAllele,
        variant_calling::{GenotypeTag, indel_calling::IndelRecords},
    },
    metrics::PileupMetrics,
    utils::MappingQualityExt,
};
use rustc_hash::{FxHashMap, FxHashSet};
use seqair_types::{Base, Pos0};
use std::ops::RangeInclusive;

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

fn frames(problem: &PhaseProblem, solution: &Solution) -> SiteMap<(SiteIndex, SiteAllele, Cost)> {
    let mut frames =
        SiteMap::from_fn(&problem.sites, |site| (site, SiteAllele::First, Cost(Cost::CAP)));
    for block in &solution.blocks {
        if let Some(first) = block.first() {
            for site in block {
                frames[site.site] = (first.site, site.allele, site.quality);
            }
        }
    }
    frames
}

struct Markers<'a> {
    problem: &'a PhaseProblem,
    votes: FxHashMap<FragmentId, &'a [AlleleSupport]>,
    spans: SiteMap<Option<RangeInclusive<u64>>>,
    frames: SiteMap<(SiteIndex, SiteAllele, Cost)>,
    cut: Cost,
}

impl Markers<'_> {
    fn review(
        &self,
        p: &PileupMetrics,
        diagnostic: bool,
    ) -> Option<(SiteKind, EventIdx, GenotypeLikelihoods)> {
        let eligible = single_hom_alt(p);
        if !eligible && !diagnostic {
            return None;
        }
        let mut proposals = Vec::new();
        let mut review =
            |kind, scores: &HaplotypeScores, event, copies, weights: &FxHashMap<_, _>| {
                if weights.len() < 2 && !diagnostic {
                    return;
                }
                let (before, after) = scores.linked_dosage(event, weights);
                if diagnostic {
                    report(p, scores, event, copies, weights.len(), before, after);
                }
                if eligible
                    && weights.len() >= 2
                    && let Some(winner) = changed_dosage(copies, before, after)
                {
                    proposals.push((kind, event, copies, winner, after));
                }
            };
        if let Some(data) = p.indel_data.as_deref().and_then(|d| d.scored.as_ref()) {
            let weights = self.assignments(&data.scores);
            for (call, _) in data.records.scored_calls() {
                let copies = match &data.records {
                    IndelRecords::Compound { .. } => 1,
                    IndelRecords::Separate(_) => {
                        call.genotype.alleles().into_iter().filter(|a| a.number() > 0).count()
                    }
                };
                review(SiteKind::Indel, &data.scores, call.event, copies, &weights);
            }
        }
        if let Some(scores) = p.snv_scores.as_deref() {
            let weights = self.assignments(scores);
            for event in scores.base_events_at(p.pos) {
                let Some(Allele::Base(base)) = scores.event(event).map(|e| &e.allele) else {
                    continue;
                };
                let copies = if p.find_alt(*base).is_some_and(|a| a.called()) {
                    p.pos_metrics.genotype.as_ref().map_or(0, |g| {
                        g.genotype
                            .alleles()
                            .into_iter()
                            .filter(|&a| p.allele_base(a) == Some(*base))
                            .count()
                    })
                } else {
                    0
                };
                review(SiteKind::Snv, scores, event, copies, &weights);
            }
        }
        // A second proposed edit at this anchor makes a per-record revision ambiguous.
        let &[(kind, event, 2, 1, after)] = proposals.as_slice() else { return None };
        let likelihoods = GenotypeLikelihoods::biallelic(after);
        Some((kind, event, likelihoods))
    }

    fn assignments(&self, target: &HaplotypeScores) -> FxHashMap<FragmentId, f64> {
        let Some(span) = extent(target) else { return FxHashMap::default() };
        let excluded = |site| {
            self.spans[site]
                .as_ref()
                .is_none_or(|r| r.start() <= span.end() && span.start() <= r.end())
        };
        let mut linked = Vec::new();
        let mut touched = FxHashSet::default();
        for id in target
            .reads()
            .iter()
            .filter(|r| r.mapq.at_least(super::MIN_MAPQ))
            .filter_map(|r| r.fragment)
        {
            if let Some(votes) = self.votes.get(&id) {
                for v in *votes {
                    if self.problem.sites[v.site].guard.is_none() && !excluded(v.site) {
                        linked.push((id, *v));
                        touched.insert(v.site);
                    }
                }
            }
        }
        if linked.is_empty() {
            return FxHashMap::default();
        }
        // Removing a site can change the optimal cut even if it ended up in the
        // neighbouring piece. Only a lone marker has no relative phase to refit.
        let single = touched.len() == 1;
        let rebuild = !single && self.problem.sites.indices().any(excluded);
        let revised;
        let frames = if rebuild {
            let mut remaining = self.problem.clone();
            for f in &mut remaining.fragments {
                f.supports.retain(|s| !excluded(s.site));
            }
            remaining.fragments.retain(|f| f.supports.len() > 1);
            revised = frames(&remaining, &solve(&remaining, self.cut.into()));
            &revised
        } else {
            &self.frames
        };
        let mut by_block: FxHashMap<SiteIndex, FxHashMap<FragmentId, [u8; 2]>> =
            FxHashMap::default();
        for (id, v) in linked {
            let (block, first, quality) =
                if single { (v.site, SiteAllele::First, Cost(Cost::CAP)) } else { frames[v.site] };
            let counts = by_block.entry(block).or_default().entry(id).or_default();
            let [a, b] = counts;
            let weight = if first == v.allele { a } else { b };
            *weight = (*weight).max(v.cost.0.min(quality.0));
        }
        // Several local markers may derive their votes from the same pair-HMM row.
        // The strongest vote on either side bounds the confidence of one molecule.
        by_block
            .into_iter()
            .max_by_key(|(block, rows)| {
                (rows.values().filter(|[a, b]| a != b).count(), std::cmp::Reverse(*block))
            })
            .into_iter()
            .flat_map(|(_, rows)| rows)
            .filter(|(_, [a, b])| a != b)
            .map(|(id, [a, b])| {
                (id, 1.0 / (1.0 + 10f64.powf((f64::from(b) - f64::from(a)) / 10.0)))
            })
            .collect()
    }
}

pub(super) fn phase(
    pileups: &mut [PileupMetrics],
    core: &impl Fn(Pos0) -> bool,
    scale: DepthScale,
    cut: Cost,
) -> (PhaseProblem, Solution) {
    let mut problem = problem::with_singletons(pileups, scale);
    let mut solution = solve(&problem, cut.into());
    let log = tracing::enabled!(target: "rastair::phasing::dosage", tracing::Level::DEBUG);
    if problem.sites.is_empty() && !log {
        return (problem, solution);
    }
    let spans = SiteMap::from_fn(&problem.sites, |i| {
        let site = &problem.sites[i];
        let p = pileups.get(site.pileup)?;
        let scores = match site.kind {
            SiteKind::Snv => p.snv_scores.as_deref()?,
            SiteKind::Indel => &p.indel_data.as_deref()?.scored.as_ref()?.scores,
        };
        extent(scores)
    });
    let markers = Markers {
        frames: frames(&problem, &solution),
        spans,
        cut,
        votes: problem.fragments.iter().map(|f| (f.id, f.supports.as_ref())).collect(),
        problem: &problem,
    };
    let mut revised_snvs = false;
    let mut indels = Vec::new();
    for (index, p) in pileups.iter_mut().enumerate() {
        let diagnostic = log && core(p.pos);
        let Some((kind, event, likelihoods)) = markers.review(p, diagnostic) else { continue };
        match kind {
            SiteKind::Snv => {
                if let Some(gt) = &mut p.pos_metrics.genotype {
                    revised_snvs |= gt.revise_hom_alt(likelihoods);
                }
            }
            SiteKind::Indel => indels.push((index, event, likelihoods)),
        }
    }
    // Newly heterozygous SNPs can pass the usual marker gates. A rescued indel
    // cannot bridge blocks on the strength of the phase that rescued it.
    if revised_snvs {
        problem = problem::build_problem(pileups, scale);
        solution = solve(&problem, cut.into());
    }
    for (index, event, likelihoods) in indels {
        let records = pileups
            .get_mut(index)
            .and_then(|p| p.indel_data.as_deref_mut())
            .and_then(|data| data.scored.as_mut())
            .map(|s| &mut s.records);
        if let Some(IndelRecords::Separate(records)) = records
            && let Some(record) = records.iter_mut().find(|r| r.call.event == event)
            && let GenotypeTag::HomAlt(alt) = record.call.genotype
        {
            record.call.genotype = GenotypeTag::RefHet(alt);
            record.score.likelihoods = likelihoods;
        }
    }
    (problem, solution)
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

fn report(
    p: &PileupMetrics,
    scores: &HaplotypeScores,
    event: EventIdx,
    copies: usize,
    links: usize,
    old: [f64; 3],
    new: [f64; 3],
) {
    let Some(e) = scores.event(event) else { return };
    let bases = |seq: &[Base]| seq.iter().map(ToString::to_string).collect::<String>();
    let (r, a) = match &e.allele {
        Allele::Base(b) => (p.reference_base.to_string(), b.to_string()),
        Allele::Indel(IndelAllele::Insertion(seq)) => {
            (p.reference_base.to_string(), format!("{}{}", p.reference_base, bases(seq)))
        }
        Allele::Indel(IndelAllele::Deletion(seq)) => {
            (format!("{}{}", p.reference_base, bases(seq)), p.reference_base.to_string())
        }
    };
    let [x, y, z] = old;
    let [i, j, k] = new;
    tracing::debug!(target:"rastair::phasing::dosage","dosage\t{}\t{}\t{r}\t{a}\t{copies}\t{}\t{x:.5}\t{y:.5}\t{z:.5}\t{i:.5}\t{j:.5}\t{k:.5}",p.contig_name(),p.pos.as_u64()+1,links);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call::phasing::fixtures::{ALT1_READ, REF_READ, het, scored};

    #[test]
    fn a_change_must_agree_with_the_first_pass_and_beat_both_alternatives() {
        let homozygote = [-3.0, -1.0, 0.0];
        assert_eq!(changed_dosage(2, homozygote, [-1.0, 0.0, -1.0]), Some(1));
        assert_eq!(changed_dosage(2, homozygote, [-0.99, 0.0, -3.0]), None);
        assert_eq!(changed_dosage(2, homozygote, [-3.0, 0.0, -0.99]), None);
        assert_eq!(changed_dosage(2, [-3.0, 0.0, 0.0], [-2.0, 0.0, -2.0]), None);
    }

    #[test]
    fn a_reviewed_het_cannot_link_its_two_neighbours() {
        let left = [scored(1, REF_READ), scored(2, ALT1_READ)];
        let right = [scored(3, REF_READ), scored(4, ALT1_READ)];
        let sites = [
            het(1000, Base::A, Base::C, &left),
            het(1300, Base::A, Base::C, &[left, right].concat()),
            het(1600, Base::A, Base::C, &right),
        ];
        let cut = Cost(30);
        let problem = problem::with_singletons(&sites, DepthScale::SegmentOnly);
        let solution = solve(&problem, cut.into());
        assert_eq!(solution.blocks.first().map(Vec::len), Some(3));
        let markers = Markers {
            spans: SiteMap::from_fn(&problem.sites, |s| {
                let p = problem.sites[s].pos.as_u64();
                Some(p..=p)
            }),
            frames: frames(&problem, &solution),
            votes: problem.fragments.iter().map(|f| (f.id, f.supports.as_ref())).collect(),
            problem: &problem,
            cut,
        };
        let target = sites.get(1).and_then(|p| p.snv_scores.as_ref()).expect("scored middle site");
        let weights = markers.assignments(target);
        assert_eq!(weights.len(), 2);
        assert!(FragmentId::new(1).is_some_and(|id| weights.contains_key(&id)));
        assert!(FragmentId::new(2).is_some_and(|id| weights.contains_key(&id)));
    }
}
