//! Conditional genotype likelihoods given phase-linked fragments. A single orientation is
//! shared by every fragment linked to one block. Averaging the two orientations per
//! fragment instead would reproduce the original unphased likelihood exactly.
use super::*;
use rustc_hash::FxHashMap;

impl GenotypeLikelihoods {
    pub(crate) fn biallelic(scores: [f64; 3]) -> Self {
        Self(scores.into_iter().collect())
    }
}

impl HaplotypeScores {
    pub(crate) fn linked_dosage(
        &self,
        event: EventIdx,
        assignments: &FxHashMap<FragmentId, f64>,
    ) -> ([f64; 3], [f64; 3]) {
        let cluster = self.cluster();
        let rows: Vec<_> = self
            .reads()
            .iter()
            .map(|r| {
                let p = r.fragment.and_then(|id| assignments.get(&id)).copied().unwrap_or(0.5);
                (r, r.mismap(cluster), [p.log10(), (1.0 - p).log10()])
            })
            .collect();
        let mut baseline = [f64::NEG_INFINITY; 3];
        let mut linked = baseline;
        for &(pair, score) in &self.verdict.pair_scores {
            if cluster
                .events()
                .iter()
                .enumerate()
                .filter_map(|(i, _)| EventIdx::new(i))
                .any(|other| other != event && pair.carries(other) != self.verdict.is_called(other))
            {
                continue;
            }
            let dosage = usize::from(pair.copies_of(event));
            let (Some(before), Some(after)) = (baseline.get_mut(dosage), linked.get_mut(dosage))
            else {
                continue;
            };
            *before = log10_sum(*before, score);
            let revised = if pair.is_heterozygous() && !assignments.is_empty() {
                let haplotypes = cluster
                    .events()
                    .iter()
                    .enumerate()
                    .filter_map(|(i, _)| EventIdx::new(i))
                    .filter(|e| !pair.carries(*e))
                    .map(HapIdx::of_event)
                    .chain((pair.low != HapIdx::REFERENCE).then_some(HapIdx::REFERENCE));
                std::iter::once(None)
                    .chain(haplotypes.map(Some))
                    .map(|artefact| {
                        let mut orientations = [0.0; 2];
                        for &(read, mismap, [p, q]) in &rows {
                            let (low, high) = pair.haplotypes();
                            let a = f64::from(read.log10_beside(cluster, low, high));
                            let b = f64::from(read.log10_beside(cluster, high, low));
                            for (total, mixed) in orientations
                                .iter_mut()
                                .zip([log10_sum(a + p, b + q), log10_sum(a + q, b + p)])
                            {
                                let source = artefact.map_or(mixed, |hap| {
                                    log10_sum(
                                        mixed + (1.0 - ARTEFACT_FRACTION).log10(),
                                        f64::from(read.log10_alone(hap))
                                            + ARTEFACT_FRACTION.log10(),
                                    )
                                });
                                *total += mismap.mix(source);
                            }
                        }
                        let [left, right] = orientations;
                        log10_mean(left, right)
                            - if artefact.is_some() { ARTEFACT_PRIOR_LOG10 } else { 0.0 }
                    })
                    .fold(f64::NEG_INFINITY, f64::max)
            } else {
                score
            };
            *after = log10_sum(*after, revised);
        }
        (baseline, linked)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqair_types::Base;

    #[test]
    fn flipping_the_block_preserves_dosage_and_one_link_is_uninformative() {
        let mut weights = FxHashMap::default();
        let mut reads = Vec::new();
        for i in 1..=12 {
            let fragment = FragmentId::new(i).expect("nonzero fragment");
            let (weight, scores) =
                if i <= 6 { (0.99, fixtures::REF_READ) } else { (0.01, fixtures::ALT1_READ) };
            weights.insert(fragment, weight);
            reads.push(ReadScores::new(Some(fragment), MappingQuality::from_byte(60), row(scores)));
        }
        let allele = IndelAllele::Deletion([Base::A].into_iter().collect());
        let scores = HaplotypeScores::at_column([allele].into_iter().collect(), reads.into())
            .expect("scores");
        let target = EventIdx::new(0).expect("event");
        let (base, weighted) = scores.linked_dosage(target, &weights);
        let [hom_ref, het, hom_alt] = base;
        let [after_ref, after_het, after_alt] = weighted;
        assert_eq!((hom_ref, hom_alt), (after_ref, after_alt));
        assert!(after_het > het + 2.0);
        for p in weights.values_mut() {
            *p = 1.0 - *p;
        }
        let (_, flipped) = scores.linked_dosage(target, &weights);
        assert!(weighted.into_iter().zip(flipped).all(|(a, b)| (a - b).abs() < 1e-10));
        weights.retain(|&id, _| Some(id) == FragmentId::new(1));
        let (_, single) = scores.linked_dosage(target, &weights);
        assert!(base.into_iter().zip(single).all(|(a, b)| (a - b).abs() < 1e-10));
    }
}
