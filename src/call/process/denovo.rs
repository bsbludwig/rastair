#[cfg(doc)]
use crate::call::pair_hmm::Verdict;
use crate::call::{
    pair_hmm::{Allele, Event, EventIdx, HapIdx, HaplotypeScores},
    phasing::PhaseSet,
};
use crate::{
    call::pileup::indels::IndelAllele,
    metrics::{Alt, PileupMetrics},
    vcf::CpgSide,
};
use enumset::EnumSet;
use seqair_types::{Base, Pos0};
use tracing::instrument;

/// The CpGs called variants make with their neighbours: the called indels'
/// once the column loop has called them, so that the forests see them, and the
/// called alts' too once the alt calls are in.
///
/// A called `C` alt before a reference `G`, or a called `G` alt after a reference `C`, makes that
/// reference base the partner of a de-novo CpG ([`PileupMetrics::denovo_partner`]). So does a
/// called insertion ending in `C` before a reference `G`, or one starting with `G` after its
/// reference `C` anchor: the base beside it on the called allele decides. A called `C` alt
/// before a called `G` alt forms a CpG of two variants (`TA>CG`), which the reference context
/// cannot see: both alts form it ([`PileupMetrics::cpg_side_of`]), so that genotyping and
/// methylation weigh their reads as at any de-novo CpG. Every CpG, the reference's too, needs its
/// `C` and `G` on the same allele, by the written genotypes and, for two hets, their phase
/// ([`Verdict::has_haplotype`]): not two alts the pair-HMM puts apart, an alt and a reference
/// partner whose own called alt sits on every allele carrying the alt, or a reference CpG whose
/// called alts leave no allele with both bases. A side whose methylated-read base no allele
/// reads beside the partner is [`PileupMetrics::unconfounded`].
///
/// Recomputed from the calls, so a test's re-run of the calls can clear it.
// shortcut: a deletion joining a `C` and a `G` across its gap makes no CpG here, as the base
// after the gap is no neighbour of its anchor's column; that needs a pass over the segment.
#[instrument(level = "debug", skip_all)]
pub fn mark_called_cpgs(
    before: Option<&PileupMetrics>,
    current: &mut PileupMetrics,
    after: Option<&PileupMetrics>,
) {
    let called_sides = |column: Option<&PileupMetrics>| -> EnumSet<CpgSide> {
        let alts = column.into_iter().flat_map(|c| c.alts.iter());
        alts.filter(|a| a.called()).filter_map(|a| CpgSide::of_base(a.base)).collect()
    };
    let inserted = |column: Option<&PileupMetrics>, end: fn(&[Base]) -> Option<&Base>| {
        let called = column.into_iter().flat_map(PileupMetrics::called_indels);
        let ends = called.filter_map(|allele| match allele {
            IndelAllele::Insertion(bases) => end(bases).copied(),
            IndelAllele::Deletion(_) => None,
        });
        ends.filter_map(CpgSide::of_base).collect::<EnumSet<CpgSide>>()
    };
    // A CpG's C and G are on the same allele or make none: two called alts, an alt and a reference
    // partner, or the reference's own two bases where called alts replace them.
    let split_before = before.is_some_and(|c| !on_one_allele(c, current));
    let split_after = after.is_some_and(|g| !on_one_allele(current, g));
    let mut before_alts = called_sides(before);
    let mut after_alts = called_sides(after);
    current.lost_to_called_alts = EnumSet::empty();
    if split_before {
        before_alts.remove(CpgSide::C);
        current.lost_to_called_alts.insert(CpgSide::G);
    }
    if split_after {
        after_alts.remove(CpgSide::G);
        current.lost_to_called_alts.insert(CpgSide::C);
    }
    let before_sides = before_alts | inserted(before, <[Base]>::last);
    let after_sides = after_alts | inserted(Some(current), <[Base]>::first);
    current.beside_called_alts = CpgSide::beside(before_sides, after_sides);
    current.unconfounded = EnumSet::empty();
    if after.is_some_and(|g| !one_allele_reads(current, CpgSide::C.mod_base(), g, Base::G)) {
        current.unconfounded.insert(CpgSide::C);
    }
    if before.is_some_and(|c| !one_allele_reads(c, Base::C, current, CpgSide::G.mod_base())) {
        current.unconfounded.insert(CpgSide::G);
    }
}

/// Whether one allele reads `C` at `c` and `G` at the next column `g`.
fn on_one_allele(c: &PileupMetrics, g: &PileupMetrics) -> bool {
    one_allele_reads(c, Base::C, g, Base::G)
}

/// Whether one allele reads `first_base` at `first` and `next_base` at the next column `next`.
///
/// The genotypes the two records write decide wherever they can ([`from_genotypes`]), so that
/// both columns of a CpG agree with them and with each other. The pair-HMM is not asked for
/// zygosity, as its answer here can differ from a written genotype: a record's genotype holds
/// the events of other columns where the pair-HMM calls them, and here the two columns' events
/// are held where their alts are called.
///
/// Two hets that both carry their base are a question of phase, which the pair-HMM answers in
/// a cluster of either column holding both columns' called alts: by the event of an alt, by
/// none of the column's events for the reference base, the two columns' events present where
/// their alts are called and the cluster's others where the pair-HMM calls them. Without such a
/// cluster their phase block decides ([`from_phase`]), and [`assumed_pairing`] when nothing can.
// shortcut: two hets in no common phase block are taken to pair a `C` with a `G`; score the pair
// in a cluster of its own if such pairs turn out to matter.
fn one_allele_reads(
    first: &PileupMetrics,
    first_base: Base,
    next: &PileupMetrics,
    next_base: Base,
) -> bool {
    if let Some(decided) = from_genotypes(first, first_base, next, next_base) {
        return decided;
    }
    let columns = [(first, first_base), (next, next_base)];
    let revised = columns.iter().any(|(col, _)| {
        col.pos_metrics
            .genotype
            .as_ref()
            .and_then(|g| g.source.likelihoods())
            .is_some_and(|gl| gl.phase_linked)
    });
    if revised && let Some(together) = from_phase(first, first_base, next, next_base) {
        return together;
    }
    let holds = |scores: &HaplotypeScores, column: &PileupMetrics| {
        let called = column.alts.iter().filter(|alt| alt.called());
        called.into_iter().all(|alt| scores.base_event_at(column.pos, alt.base).is_some())
    };
    let clusters = [first, next].into_iter().filter_map(|column| column.snv_scores.as_deref());
    let Some(scores) = clusters
        .into_iter()
        .find(|scores| columns.iter().all(|&(column, _)| holds(scores, column)))
    else {
        return from_phase(first, first_base, next, next_base)
            .unwrap_or_else(|| assumed_pairing(first, first_base, next, next_base));
    };
    let allele = |column: &PileupMetrics, base: Base| {
        if column.reference_base == base {
            Some(None)
        } else {
            scores.base_event_at(column.pos, base).map(Some)
        }
    };
    let (Some(at_first), Some(at_next)) = (allele(first, first_base), allele(next, next_base))
    else {
        return false;
    };
    let verdict = scores.verdict();
    let called =
        |column: &PileupMetrics, base: Base| column.find_alt(base).is_some_and(Alt::called);
    let held = |event: EventIdx| match scores.event(event) {
        Some(Event { anchor, allele: Allele::Base(base) }) if *anchor == first.pos => {
            called(first, *base)
        }
        Some(Event { anchor, allele: Allele::Base(base) }) if *anchor == next.pos => {
            called(next, *base)
        }
        _ => verdict.is_called(event),
    };
    // One substitution per anchor on a haplotype, so this is the base it reads.
    let reads = |hap: HapIdx, pos: Pos0, allele: Option<EventIdx>| {
        scores.base_events_at(pos).find(|&e| hap.carries(e)) == allele
    };
    let both = |hap: HapIdx| reads(hap, first.pos, at_first) && reads(hap, next.pos, at_next);
    // In a revised pair of heterozygotes, each base is present on exactly
    // one allele. The first-pass cluster can still prefer a homozygote.
    let together = if revised {
        verdict
            .compare_haplotype(
                held,
                |pair| {
                    let (a, b) = pair.haplotypes();
                    reads(a, first.pos, at_first) != reads(b, first.pos, at_first)
                        && reads(a, next.pos, at_next) != reads(b, next.pos, at_next)
                },
                both,
            )
            .filter(|order| !order.is_eq())
            .map(|order| order.is_gt())
    } else {
        verdict.has_haplotype(held, both)
    };
    together
        .or_else(|| from_phase(first, first_base, next, next_base))
        .unwrap_or_else(|| assumed_pairing(first, first_base, next, next_base))
}

/// [`one_allele_reads`] for two hets nothing phases: the allele with the `C` is taken to have
/// the `G` beside it, and the other two bases to share the other allele, so that the answers
/// for a pair of columns agree with each other. A CpG kept on this assumption has the variant
/// bases on its other allele, not beside its own bases (`PileupMetrics::unconfounded`). Where
/// the columns cannot form a CpG, one allele is taken to read both bases.
fn assumed_pairing(
    first: &PileupMetrics,
    first_base: Base,
    next: &PileupMetrics,
    next_base: Base,
) -> bool {
    let (Some((a, _)), Some((b, _))) = (allele_bases(first), allele_bases(next)) else {
        return true;
    };
    if !a.contains(&Base::C) || !b.contains(&Base::G) {
        return true;
    }
    (first_base == Base::C) == (next_base == Base::G)
}

/// [`one_allele_reads`] where the two columns' genotypes settle it: no allele does when a
/// genotype lacks its base, and one does when both carry theirs and one is homozygous. `None`
/// for two hets carrying their bases, whose phase decides, and where a genotype is unknown.
fn from_genotypes(
    first: &PileupMetrics,
    first_base: Base,
    next: &PileupMetrics,
    next_base: Base,
) -> Option<bool> {
    let (a, b) = (allele_bases(first), allele_bases(next));
    let lacks = |alleles: &Option<([Base; 2], Option<PhaseSet>)>, base: Base| {
        alleles.as_ref().is_some_and(|(bases, _)| !bases.contains(&base))
    };
    if lacks(&a, first_base) || lacks(&b, next_base) {
        return Some(false);
    }
    let (([a_one, a_two], _), ([b_one, b_two], _)) = (a?, b?);
    (a_one == a_two || b_one == b_two).then_some(true)
}

/// [`one_allele_reads`] from the phase of two hets in one phase block; `None` otherwise.
fn from_phase(
    first: &PileupMetrics,
    first_base: Base,
    next: &PileupMetrics,
    next_base: Base,
) -> Option<bool> {
    let (a, a_set) = allele_bases(first)?;
    let (b, b_set) = allele_bases(next)?;
    if a_set.is_none() || a_set != b_set {
        return None;
    }
    Some(a.iter().zip(&b).any(|(&x, &y)| x == first_base && y == next_base))
}

/// The bases `column`'s two alleles carry by its calls, in haplotype order for a het in a
/// phase block (with the block), the reference on both without a called alt; `None` without a
/// genotype for its called alts.
fn allele_bases(column: &PileupMetrics) -> Option<([Base; 2], Option<PhaseSet>)> {
    if !column.alts.iter().any(Alt::called) {
        return Some(([column.reference_base; 2], None));
    }
    let genotype = column.pos_metrics.genotype.as_ref()?.genotype;
    let [a, b] = genotype.alleles();
    let phase = column.phase.as_ref().and_then(|phase| phase.snv);
    let (one, two) = match phase {
        Some(call) if genotype.is_heterozygous() => {
            (call.first, if call.first == a { b } else { a })
        }
        _ => (a, b),
    };
    let bases = [column.allele_base(one)?, column.allele_base(two)?];
    Some((bases, phase.map(|call| call.set)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        call::{
            phasing::{
                RecordPhases,
                fixtures::{call, confirming, insertion},
            },
            tests::fixtures::{column, with_indels},
            variant_calling::GenotypeTag,
        },
        metrics::ml::{features::features, types::MlModel},
    };
    use seqair_types::Base::*;

    /// A column over `reference` with `inserted` scored after it, six reads on
    /// each of the haplotypes `calls`: `[0, 0]` leaves it uncalled.
    fn anchor(pos: u32, reference: Base, inserted: &[Base], calls: [usize; 2]) -> PileupMetrics {
        let anchor = column(pos, reference, &[], None, &[]);
        with_indels(anchor, &[insertion(inserted)], &confirming(calls))
    }

    /// A reference `G` with an `A` alt, after `before`.
    fn g_after(before: &PileupMetrics) -> PileupMetrics {
        let pos = u32::try_from(u64::from(before.pos) + 1).expect("a test position");
        let mut g = column(pos, G, &[(A, false)], None, &[]);
        if let Some(alt) = g.find_alt_mut(A) {
            alt.metrics.base = A;
        }
        mark_called_cpgs(Some(before), &mut g, None);
        g
    }

    /// The `C` the insertion puts before the `G` makes it a CpG's `G`, so an
    /// `A` there is what its methylation reads as, for the CpG forest.
    #[test]
    fn a_called_insertion_ending_in_c_makes_the_next_g_a_cpg() {
        let g = g_after(&anchor(1040, A, &[T, C], [0, 1]));
        assert_eq!(g.denovo_partner(), Some(CpgSide::G));
        let alt = g.alt_metrics(A).expect("the A alt");
        assert!(alt.is_conversion());
        let (model, row) = features(&alt, None, None);
        assert_eq!(model, MlModel::Cpg);
        assert!(row.is_ok(), "{row:?}");
    }

    #[test]
    fn a_called_insertion_starting_with_g_makes_its_c_anchor_a_cpg() {
        let mut c = anchor(1040, C, &[G, T], [1, 1]);
        mark_called_cpgs(None, &mut c, None);
        assert_eq!(c.denovo_partner(), Some(CpgSide::C));
    }

    /// A strand-merged insertion's anchor column holds no read of its own:
    /// its record is the indel's, never a CpG-only one with no reads.
    #[test]
    fn a_denovo_cpg_on_a_column_without_reads_is_no_cpg_only_record() {
        let mut c = anchor(1040, C, &[G, T], [1, 1]);
        c.pos_metrics.depth = 0;
        mark_called_cpgs(None, &mut c, None);
        assert!(c.in_denovo_cpg());
        let filters = |vcf_all, cpgs_only| crate::call::RecordFilters { vcf_all, cpgs_only };
        assert!(filters(false, false).matches(&c));
        assert!(!filters(false, true).matches(&c));
        c.pos_metrics.depth = 6;
        assert!(filters(false, true).matches(&c));
    }

    /// A `G` inserted between a reference CpG's `C` and `G` leaves the `C` a
    /// CpG's on both alleles, no de-novo one.
    #[test]
    fn an_insertion_inside_a_reference_cpg_makes_no_denovo_one() {
        let mut c = anchor(1040, C, &[G], [0, 1]);
        c.context.after_1 = Some(G);
        mark_called_cpgs(None, &mut c, None);
        assert_eq!(c.cpg_side_of(C), Some(CpgSide::C));
        assert_eq!(c.denovo_partner(), None);
        assert!(!c.in_denovo_cpg());
    }

    #[test]
    fn an_uncalled_insertion_or_one_ending_in_another_base_makes_no_cpg() {
        for before in [anchor(1040, A, &[C], [0, 0]), anchor(1040, A, &[C, A], [0, 1])] {
            let g = g_after(&before);
            assert_eq!(g.denovo_partner(), None);
            assert!(!g.alt_metrics(A).expect("the A alt").is_conversion());
        }
    }

    /// A called SNV column with no pair-HMM scores, so only its calls can say
    /// what its alleles read: `phase` is the alt's haplotype in block 1001.
    fn called(pos: u32, reference: Base, alt: Base, hom: bool, phase: Option<u8>) -> PileupMetrics {
        let one = std::num::NonZeroU8::MIN;
        let genotype = if hom { GenotypeTag::HomAlt(one) } else { GenotypeTag::RefHet(one) };
        let mut c = column(pos, reference, &[(alt, true)], Some(genotype), &[]);
        c.phase = phase.map(|alt_on| {
            let first = u8::from(alt_on == 1);
            Box::new(RecordPhases { snv: Some(call(1001, first, 30)), indel: None })
        });
        c
    }

    #[test]
    fn a_homozygous_neighbour_decides_without_a_cluster() {
        // `1/1 T` over a reference `C`: no allele reads the `C`.
        let lost = called(1000, C, T, true, None);
        assert!(!one_allele_reads(&lost, C, &called(1001, A, G, false, None), G));
        // `1/1 C` beside a het `G`: the `G`'s allele has the `C` too.
        let both = called(1000, T, C, true, None);
        assert!(one_allele_reads(&both, C, &called(1001, A, G, false, None), G));
    }

    /// A reference CpG whose `C` has a called `T`, written `1/1`, while the
    /// pair-HMM's reads make it a het with a haplotype that keeps the `C`.
    fn hom_alt_the_pair_hmm_reads_as_het() -> (PileupMetrics, PileupMetrics) {
        let hom_alt = GenotypeTag::HomAlt(std::num::NonZeroU8::MIN);
        let mut c = column(1000, C, &[(T, true)], Some(hom_alt), &confirming([0, 1]));
        c.context.after_1 = Some(G);
        let mut g = column(1001, G, &[], None, &[]);
        g.context.before_1 = Some(C);
        (c, g)
    }

    /// The genotype a record writes says which bases its alleles read; the
    /// pair-HMM's own zygosity, which can differ from it, does not.
    #[test]
    fn a_homozygous_genotype_decides_over_the_pair_hmm() {
        let (c, g) = hom_alt_the_pair_hmm_reads_as_het();
        assert!(!one_allele_reads(&c, C, &g, G));
        assert!(one_allele_reads(&c, T, &g, G));
    }

    /// Both positions of a reference CpG lose it together: the `G` beside a
    /// `1/1` `C>T` is in no CpG, whatever its reads show.
    #[test]
    fn a_cpg_lost_at_one_position_is_lost_at_the_other() {
        let (mut c, mut g) = hom_alt_the_pair_hmm_reads_as_het();
        mark_called_cpgs(None, &mut c, Some(&g));
        mark_called_cpgs(Some(&c), &mut g, None);
        assert!(c.lost_reference_cpg());
        assert!(g.lost_reference_cpg());
    }

    /// Two unphased hets pair each base of the first with one base of the
    /// next: a `C/T` beside a `G/A` kept as a CpG reads `CG` and `TA`, so its
    /// `T` is not beside the `G`, nor its `A` after the `C`, and neither side
    /// is confounded.
    #[hegel::test]
    fn two_unphased_hets_pair_each_base_once(tc: hegel::TestCase) {
        use hegel::generators as gs;
        let first_alt = tc.draw(gs::sampled_from(vec![A, G, T]));
        let next_alt = tc.draw(gs::sampled_from(vec![A, C, T]));
        let c = called(1000, C, first_alt, false, None);
        let g = called(1001, G, next_alt, false, None);
        for first_base in [C, first_alt] {
            let paired = [G, next_alt]
                .into_iter()
                .filter(|&next_base| one_allele_reads(&c, first_base, &g, next_base));
            assert_eq!(paired.count(), 1, "{first_base:?} beside {next_alt:?}/G");
        }
        assert!(on_one_allele(&c, &g));
        let mut c = c;
        let mut g = g;
        mark_called_cpgs(None, &mut c, Some(&g));
        mark_called_cpgs(Some(&c), &mut g, None);
        assert!(c.unconfounded.contains(CpgSide::C) && g.unconfounded.contains(CpgSide::G));
    }

    /// The local reads favour C on both alleles. Once its genotype is revised,
    /// the adjacent A/G het must put just one of its bases beside C.
    #[test]
    fn a_revised_het_uses_each_neighbours_allele_once() {
        use crate::call::pair_hmm::{Cluster, GenotypeLikelihoods, ReadScores, row4};
        use std::sync::Arc;
        let mut c = called(1000, T, C, true, None);
        let mut g = called(1001, A, G, false, None);
        let events = [
            Event { anchor: c.pos, allele: Allele::Base(C) },
            Event { anchor: g.pos, allele: Allele::Base(G) },
        ];
        let cluster = Cluster::new(events.into_iter().collect()).expect("two SNVs");
        let reads = (0..24)
            .map(|i| {
                let hap = if i < 2 {
                    0
                } else if i < 13 {
                    1
                } else {
                    3
                };
                let mut scores = row4([-4.0; 4]);
                *scores.get_mut(hap).expect("test haplotype") = 0.0;
                ReadScores::new(None, seqair_types::MappingQuality::from_byte(60), scores)
            })
            .collect();
        c.snv_scores =
            Some(Arc::new(HaplotypeScores::new(cluster.clone(), reads).expect("scored reads")));
        c.pos_metrics.genotype = c.call_engine_genotype();
        let gt = c.pos_metrics.genotype.as_mut().expect("called C");
        assert!(gt.revise_hom_alt(GenotypeLikelihoods::biallelic([-20.0, 0.0, -3.0])));
        assert_ne!(one_allele_reads(&c, C, &g, G), one_allele_reads(&c, C, &g, A));
        let mut tied = c.clone();
        let read =
            ReadScores::new(None, seqair_types::MappingQuality::from_byte(60), row4([0.0; 4]));
        tied.snv_scores =
            Some(Arc::new(HaplotypeScores::new(cluster, Box::new([read])).expect("tied pairs")));
        assert!(one_allele_reads(&tied, C, &g, G));
        assert!(!one_allele_reads(&tied, C, &g, A));
        c.phase = Some(Box::new(RecordPhases { snv: Some(call(1001, 1, 30)), indel: None }));
        for (first, expected) in [(0, false), (1, true)] {
            g.phase =
                Some(Box::new(RecordPhases { snv: Some(call(1001, first, 30)), indel: None }));
            assert_eq!(one_allele_reads(&c, C, &g, G), expected);
        }
    }

    #[test]
    fn two_hets_in_one_phase_block_decide_by_their_phase() {
        let c = called(1000, T, C, false, Some(1));
        assert!(one_allele_reads(&c, C, &called(1001, A, G, false, Some(1)), G));
        assert!(!one_allele_reads(&c, C, &called(1001, A, G, false, Some(2)), G));
    }
}
