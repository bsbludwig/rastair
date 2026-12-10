//! Conditional genotype likelihoods given phase-linked fragments.
//!
//! Every fragment linked to one block shares that block's orientation, and
//! blocks are oriented independently: the likelihood of a heterozygous pair
//! is the product over blocks of each block's mean over its two orientations,
//! times the ordinary mixture of the unlinked reads. Averaging the two
//! orientations per fragment instead would reproduce the unphased likelihood
//! exactly, and so does a block of a single fragment, so [`Linkage`] drops those.
use super::*;
use rustc_hash::FxHashMap;

impl GenotypeLikelihoods {
    pub(crate) fn biallelic(scores: [f64; 3]) -> Self {
        Self(scores.into_iter().collect())
    }
}

/// Fragments tied to phase blocks: each with its block, and the chance that it
/// came from that block's first haplotype.
#[derive(Debug, Default)]
pub(crate) struct Linkage {
    fragments: FxHashMap<FragmentId, (usize, f64)>,
    blocks: usize,
}

impl Linkage {
    /// Group `links` by block, keeping the blocks of at least two fragments.
    /// A fragment listed twice keeps its first link.
    pub(crate) fn new<B: Ord + Copy>(
        links: impl IntoIterator<Item = (B, FragmentId, f64)>,
    ) -> Self {
        let mut links: Vec<_> = links.into_iter().collect();
        // Stable, so the first link of a duplicated fragment stays first; the
        // block order fixes the summation order.
        links.sort_by_key(|&(block, ..)| block);
        let mut linkage = Self::default();
        for group in links.chunk_by(|a, b| a.0 == b.0).filter(|group| group.len() >= 2) {
            for &(_, id, first) in group {
                linkage.fragments.entry(id).or_insert((linkage.blocks, first));
            }
            linkage.blocks += 1;
        }
        linkage
    }

    pub(crate) fn fragments(&self) -> usize {
        self.fragments.len()
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.fragments.is_empty()
    }
}

#[cfg(test)]
impl Linkage {
    /// Each block's fragments, ascending, the blocks in order of their first.
    pub(crate) fn blocks(&self) -> Vec<Vec<FragmentId>> {
        let mut blocks = vec![Vec::new(); self.blocks];
        for (&id, &(block, _)) in &self.fragments {
            if let Some(fragments) = blocks.get_mut(block) {
                fragments.push(id);
            }
        }
        blocks.iter_mut().for_each(|fragments| fragments.sort_unstable());
        blocks.sort_unstable();
        blocks
    }

    /// Each fragment's chance of coming from its block's first haplotype,
    /// ascending by fragment, every block oriented so that its lowest fragment
    /// more likely does: which haplotype is first is arbitrary.
    pub(crate) fn weights(&self) -> Vec<(FragmentId, f64)> {
        let mut lowest: Vec<Option<(FragmentId, f64)>> = vec![None; self.blocks];
        for (&id, &(block, first)) in &self.fragments {
            if let Some(slot) = lowest.get_mut(block)
                && slot.is_none_or(|(low, _)| id < low)
            {
                *slot = Some((id, first));
            }
        }
        let mut weights: Vec<_> = self
            .fragments
            .iter()
            .map(|(&id, &(block, first))| {
                let flip = lowest.get(block).copied().flatten().is_some_and(|(_, w)| w < 0.5);
                (id, if flip { 1.0 - first } else { first })
            })
            .collect();
        weights.sort_unstable_by_key(|&(id, _)| id);
        weights
    }
}

/// A read's terms that do not depend on the pair.
struct Row<'a> {
    read: &'a ReadScores,
    mismap: Mismap,
    /// Its block and the `log10` chances of the block's first and second haplotype.
    link: Option<(usize, [f64; 2])>,
}

impl HaplotypeScores {
    /// `log10` likelihoods of zero, one and two copies of `event` with every
    /// other event held at its first-pass presence: without and with `linkage`.
    pub(crate) fn linked_dosage(&self, event: EventIdx, linkage: &Linkage) -> ([f64; 3], [f64; 3]) {
        let cluster = self.cluster();
        let events: SmallVec<EventIdx, MAX_EVENTS> =
            (0..cluster.events().len()).filter_map(EventIdx::new).collect();
        let held: SmallVec<(EventIdx, bool), MAX_EVENTS> = events
            .iter()
            .filter(|&&other| other != event)
            .map(|&other| (other, self.verdict.is_called(other)))
            .collect();
        let rows: Vec<Row<'_>> = if linkage.is_empty() {
            Vec::new()
        } else {
            self.reads()
                .iter()
                .map(|read| Row {
                    read,
                    mismap: read.mismap(cluster),
                    link: read
                        .fragment
                        .and_then(|id| linkage.fragments.get(&id))
                        .map(|&(block, first)| (block, [first.log10(), (1.0 - first).log10()])),
                })
                .collect()
        };
        let mut beside: Vec<[f64; 2]> = Vec::with_capacity(rows.len());
        let mut blocks: Vec<[f64; 2]> = vec![[0.0; 2]; linkage.blocks];
        let mut baseline = [f64::NEG_INFINITY; 3];
        let mut linked = baseline;
        for &(pair, score) in &self.verdict.pair_scores {
            if held.iter().any(|&(other, called)| pair.carries(other) != called) {
                continue;
            }
            let dosage = usize::from(pair.copies_of(event));
            let (Some(before), Some(after)) = (baseline.get_mut(dosage), linked.get_mut(dosage))
            else {
                continue;
            };
            *before = log10_sum(*before, score);
            if !pair.is_heterozygous() || linkage.is_empty() {
                *after = log10_sum(*after, score);
                continue;
            }
            let (low, high) = pair.haplotypes();
            beside.clear();
            beside.extend(rows.iter().map(|row| {
                [
                    f64::from(row.read.log10_beside(cluster, low, high)),
                    f64::from(row.read.log10_beside(cluster, high, low)),
                ]
            }));
            // The accounts of `Verdict::of`: the pair alone, or contaminated by
            // an event it lacks or, if it lacks it, the reference.
            let artefacts = events
                .iter()
                .filter(|&&e| !pair.carries(e))
                .map(|&e| HapIdx::of_event(e))
                .chain((low != HapIdx::REFERENCE).then_some(HapIdx::REFERENCE));
            let revised = std::iter::once(None)
                .chain(artefacts.map(Some))
                .map(|artefact| {
                    let account = |row: &Row<'_>, unmixed: f64| {
                        let source = artefact.map_or(unmixed, |hap| {
                            log10_sum(
                                unmixed + (1.0 - ARTEFACT_FRACTION).log10(),
                                f64::from(row.read.log10_alone(hap)) + ARTEFACT_FRACTION.log10(),
                            )
                        });
                        row.mismap.mix(source)
                    };
                    let mut unlinked = 0.0;
                    blocks.fill([0.0; 2]);
                    for (row, &[a, b]) in rows.iter().zip(&beside) {
                        match row.link.and_then(|(block, w)| Some((blocks.get_mut(block)?, w))) {
                            Some((orientations, [first, second])) => {
                                let [left, right] = orientations;
                                *left += account(row, log10_sum(a + first, b + second));
                                *right += account(row, log10_sum(a + second, b + first));
                            }
                            None => unlinked += account(row, log10_mean(a, b)),
                        }
                    }
                    let oriented: f64 =
                        blocks.iter().map(|&[left, right]| log10_mean(left, right)).sum();
                    unlinked + oriented
                        - if artefact.is_some() { ARTEFACT_PRIOR_LOG10 } else { 0.0 }
                })
                .fold(f64::NEG_INFINITY, f64::max);
            *after = log10_sum(*after, revised);
        }
        (baseline, linked)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use hegel::{TestCase, generators as gs};
    use seqair_types::Base;

    fn fragment(i: u64) -> FragmentId {
        FragmentId::new(i).expect("nonzero fragment")
    }

    /// Six reads of the reference and six of the deletion, fragments 1 to 12.
    fn balanced() -> HaplotypeScores {
        let reads = (1..=12)
            .map(|i| {
                let scores = if i <= 6 { fixtures::REF_READ } else { fixtures::ALT1_READ };
                ReadScores::new(Some(fragment(i)), MappingQuality::from_byte(60), row(scores))
            })
            .collect();
        let allele = IndelAllele::Deletion([Base::A].into_iter().collect());
        HaplotypeScores::at_column([allele].into_iter().collect(), reads).expect("scores")
    }

    fn target() -> EventIdx {
        EventIdx::new(0).expect("event")
    }

    fn close(a: [f64; 3], b: [f64; 3]) -> bool {
        a.into_iter().zip(b).all(|(a, b)| (a - b).abs() < 1e-9)
    }

    #[test]
    fn flipping_the_block_preserves_dosage_and_one_link_is_uninformative() {
        let scores = balanced();
        let weight = |i: u64| if i <= 6 { 0.99 } else { 0.01 };
        let one_block = Linkage::new((1..=12).map(|i| (0, fragment(i), weight(i))));
        let (base, weighted) = scores.linked_dosage(target(), &one_block);
        let [hom_ref, het, hom_alt] = base;
        let [after_ref, after_het, after_alt] = weighted;
        assert_eq!((hom_ref, hom_alt), (after_ref, after_alt));
        assert!(after_het > het + 2.0);
        let flipped = Linkage::new((1..=12).map(|i| (0, fragment(i), 1.0 - weight(i))));
        assert!(close(weighted, scores.linked_dosage(target(), &flipped).1));
        let single = Linkage::new([(0, fragment(1), 0.99)]);
        assert!(single.is_empty());
        let separate = Linkage::new((1..=12).map(|i| (i, fragment(i), weight(i))));
        assert!(separate.is_empty());
        assert!(close(base, scores.linked_dosage(target(), &single).1));
    }

    /// Two blocks in opposite orientations each support the heterozygote, and
    /// together by both their amounts; forced into one orientation they
    /// contradict each other.
    #[test]
    fn blocks_are_oriented_independently() {
        let scores = balanced();
        // Block 0 holds fragments 1–3 (reference) and 7–9 (deletion), the
        // reference on its first haplotype; block 1 the others, the other way round.
        let block = |i: u64| u8::from(matches!(i, 4..=6 | 10..=12));
        let first = |i: u64| if (i <= 6) == (block(i) == 0) { 0.99 } else { 0.01 };
        let links = |keep: &dyn Fn(u64) -> bool, block: &dyn Fn(u64) -> u8| {
            Linkage::new((1..=12).filter(|&i| keep(i)).map(|i| (block(i), fragment(i), first(i))))
        };
        let het = |linkage: &Linkage| scores.linked_dosage(target(), linkage).1[1];
        let unlinked = scores.linked_dosage(target(), &Linkage::default()).0[1];
        let left = het(&links(&|i| block(i) == 0, &block)) - unlinked;
        let right = het(&links(&|i| block(i) == 1, &block)) - unlinked;
        let both = het(&links(&|_| true, &block)) - unlinked;
        assert!(left > 1.0 && right > 1.0, "{left} {right}");
        assert!((both - (left + right)).abs() < 1e-9, "{both} {left} {right}");
        let merged = het(&links(&|_| true, &|_| 0)) - unlinked;
        assert!(merged < left, "{merged} {left}");
    }

    /// Whichever way each block is oriented, and whatever reads it holds,
    /// the likelihood is the same, and homozygotes are not revised.
    #[hegel::test]
    fn each_block_may_flip_and_homozygotes_keep_their_scores(tc: TestCase) {
        let reads = tc.draw(gs::integers::<u64>().min_value(1).max_value(14));
        let mut rows = Vec::new();
        let mut links = Vec::new();
        for i in 1..=reads {
            let log10: [f32; 3] =
                tc.draw(gs::arrays(gs::floats::<f32>().min_value(-12.0).max_value(0.0)));
            rows.push(ReadScores::new(
                Some(fragment(i)),
                MappingQuality::from_byte(60),
                row(log10),
            ));
            if let Some(block) = tc.draw(gs::optional(gs::integers::<u8>().max_value(2))) {
                let first = tc.draw(gs::floats::<f64>().min_value(0.01).max_value(0.99));
                links.push((block, fragment(i), first));
            }
        }
        let alts = tc.draw(gs::integers::<usize>().min_value(1).max_value(2));
        let alleles = (1..=alts)
            .map(|n| IndelAllele::Deletion(std::iter::repeat_n(Base::A, n).collect()))
            .collect();
        let scores = HaplotypeScores::at_column(alleles, rows.into()).expect("scores");
        let flip = tc.draw(gs::integers::<u8>().max_value(2));
        let flipped: Vec<_> = links
            .iter()
            .map(|&(block, id, first)| (block, id, if block == flip { 1.0 - first } else { first }))
            .collect();
        for event in (0..alts).filter_map(EventIdx::new) {
            let (base, linked) = scores.linked_dosage(event, &Linkage::new(links.clone()));
            let (_, other) = scores.linked_dosage(event, &Linkage::new(flipped.clone()));
            let same = |a: f64, b: f64| a == b || (a - b).abs() < 1e-9;
            assert!(linked.iter().zip(other).all(|(&a, b)| same(a, b)), "{linked:?} {other:?}");
            if alts == 1 {
                assert!(
                    same(base[0], linked[0]) && same(base[2], linked[2]),
                    "{base:?} {linked:?}"
                );
            }
        }
    }
}
