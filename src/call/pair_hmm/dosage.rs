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

    /// Every genotype's `log10` in `GL` order.
    pub(crate) fn log10(&self) -> &[f64] {
        &self.0
    }

    /// The likeliest genotype, the earliest in `GL` order of equals; `None`
    /// when no pair makes one.
    pub(crate) fn likeliest(&self) -> Option<[GtAllele; 2]> {
        let allele = |i: usize| {
            Some(NonZeroU8::new(u8::try_from(i).ok()?).map_or(GtAllele::Ref, GtAllele::Alt))
        };
        let mut best: Option<([GtAllele; 2], f64)> = None;
        for high in 0..self.alleles() {
            for low in 0..=high {
                let Some(&score) = self.0.get(Self::slot(low, high)) else { continue };
                if score.is_finite() && best.is_none_or(|(_, top)| score > top) {
                    best = Some(([allele(low)?, allele(high)?], score));
                }
            }
        }
        best.map(|(genotype, _)| genotype)
    }

    /// `log10` of how much likelier the genotype `a/b` is than the likeliest
    /// other: negative when another leads.
    pub(crate) fn lead(&self, a: GtAllele, b: GtAllele) -> f64 {
        let index = Self::index(a, b);
        let own = self.0.get(index).copied().unwrap_or(f64::NEG_INFINITY);
        let other = self
            .0
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != index)
            .map(|(_, &score)| score)
            .fold(f64::NEG_INFINITY, f64::max);
        own - other
    }

    /// The likeliest genotype carrying `allele` over the likeliest without
    /// it: the record's [`Margin`] of that allele, over genotypes rather than
    /// accounts.
    pub(crate) fn presence(&self, allele: GtAllele) -> Margin {
        let (mut with, mut without) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
        for high in 0..self.alleles() {
            for low in 0..=high {
                let Some(&score) = self.0.get(Self::slot(low, high)) else { continue };
                let number = usize::from(allele.number());
                let slot = if low == number || high == number { &mut with } else { &mut without };
                *slot = slot.max(score);
            }
        }
        Margin(with - without)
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
        let (before, after) =
            self.linked_genotypes(&[event], |other| self.verdict.is_called(other), linkage);
        let three = |g: GenotypeLikelihoods| {
            std::array::from_fn(|i| g.0.get(i).copied().unwrap_or(f64::NEG_INFINITY))
        };
        (three(before), three(after))
    }

    /// The genotype likelihoods of a record over `record`, as
    /// [`Verdict::genotype_likelihoods`] gives them with every other event
    /// carried where `held` says, without and with `linkage`; `-inf` where no
    /// pair makes a genotype.
    pub(crate) fn linked_genotypes(
        &self,
        record: &[EventIdx],
        held: impl Fn(EventIdx) -> bool,
        linkage: &Linkage,
    ) -> (GenotypeLikelihoods, GenotypeLikelihoods) {
        let cluster = self.cluster();
        let events: SmallVec<EventIdx, MAX_EVENTS> =
            (0..cluster.events().len()).filter_map(EventIdx::new).collect();
        let held: SmallVec<(EventIdx, bool), MAX_EVENTS> = events
            .iter()
            .filter(|other| !record.contains(other))
            .map(|&other| (other, held(other)))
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
        let mut baseline = GenotypeLikelihoods::impossible(record.len());
        let mut linked = baseline.clone();
        for &(pair, score) in &self.verdict.pair_scores {
            if held.iter().any(|&(other, called)| pair.carries(other) != called) {
                continue;
            }
            let Some(slot) = GenotypeLikelihoods::slot_of(record, pair) else { continue };
            let (Some(before), Some(after)) = (baseline.0.get_mut(slot), linked.0.get_mut(slot))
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

    /// Twelve reads of one length and four of another a slip apart, each read
    /// only `0.65` likelier under its own: alone they call the first
    /// homozygous. Linked with each length on its own haplotype, the compound
    /// het leads every genotype tenfold; linked with both lengths spread
    /// over both haplotypes, as stutter is, it does not.
    #[test]
    fn a_second_length_on_one_haplotype_is_a_compound_het_and_stutter_is_not() {
        const SHORT: [f32; 3] = [-9.0, -1.0, -1.65];
        const LONG: [f32; 3] = [-9.0, -1.65, -1.0];
        let reads = (1..=16)
            .map(|i| {
                let log10 = if i <= 12 { SHORT } else { LONG };
                ReadScores::new(Some(fragment(i)), MappingQuality::from_byte(60), row(log10))
            })
            .collect();
        let alleles = ["TT", "TTT"]
            .map(|seq| IndelAllele::Insertion(seq.bytes().map(Base::from).collect()))
            .into_iter()
            .collect();
        let scores = HaplotypeScores::at_column(alleles, reads).expect("scores");
        let [short, long] = [0, 1].map(|i| EventIdx::new(i).expect("event"));
        assert_eq!(scores.verdict().copies_of(short), 2);
        assert!(!scores.verdict().is_called(long));
        let compound = |linkage: &Linkage| {
            let (before, after) = scores.linked_genotypes(&[short, long], |_| false, linkage);
            let lead = |g: &GenotypeLikelihoods| g.lead(GtAllele::Alt(ONE), GtAllele::Alt(TWO));
            (lead(&before), lead(&after))
        };
        let (alone, _) = compound(&Linkage::default());
        assert!(alone < Margin::PRESENT.log10(), "{alone}");
        let apart =
            Linkage::new((1..=16).map(|i| (0, fragment(i), if i <= 12 { 0.99 } else { 0.01 })));
        let (_, linked) = compound(&apart);
        assert!(linked >= Margin::PRESENT.log10(), "{linked}");
        let spread =
            Linkage::new((1..=16).map(|i| (0, fragment(i), if i % 2 == 0 { 0.99 } else { 0.01 })));
        let (_, stutter) = compound(&spread);
        assert!(stutter < alone, "{stutter} {alone}");
        let presence = scores
            .linked_genotypes(&[short, long], |_| false, &apart)
            .1
            .presence(GtAllele::Alt(TWO));
        assert!(presence.is_present(), "{presence:?}");
    }

    const ONE: NonZeroU8 = NonZeroU8::MIN;
    const TWO: NonZeroU8 = NonZeroU8::new(2).expect("nonzero");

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
        let record: Vec<EventIdx> = (0..alts).filter_map(EventIdx::new).collect();
        let (base, linked) =
            scores.linked_genotypes(&record, |_| false, &Linkage::new(links.clone()));
        let (_, other) = scores.linked_genotypes(&record, |_| false, &Linkage::new(flipped));
        let close =
            |a: &[f64], b: &[f64]| a.iter().zip(b).all(|(&a, &b)| a == b || (a - b).abs() < 1e-9);
        assert!(close(linked.log10(), other.log10()), "{linked:?} {other:?}");
        // Without links the likelihoods are the record's own.
        let unlinked = scores.linked_genotypes(&record, |_| false, &Linkage::default()).1;
        assert!(close(base.log10(), unlinked.log10()), "{base:?} {unlinked:?}");
        let own = scores.verdict().genotype_likelihoods(&record, |e| scores.verdict().is_called(e));
        if let Some(own) = own {
            assert!(close(base.log10(), own.log10()), "{base:?} {own:?}");
        }
    }
}
