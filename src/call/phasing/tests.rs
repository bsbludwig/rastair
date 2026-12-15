use super::{
    fixtures::{ALT1_READ, REF_READ, scored},
    *,
};
use crate::call::{
    phasing::{
        DEFAULT_MIN_SWITCH_QUALITY,
        fixtures::{call, het},
    },
    test_helpers::pos0,
};
use seqair_types::Base::{self, *};

#[test]
fn a_zero_hash_is_no_fragment() {
    assert!(FragmentId::new(0).is_none());
    assert!(FragmentId::new(7).is_some());
}

// ── phase_segment: anchoring on what the segment emits ─────────────────────

/// The row of a read showing `base` at an `A/G` het.
fn showing(base: Base) -> [f32; 3] {
    if base == A { REF_READ } else { ALT1_READ }
}

/// Three `A/G` hets at 1000, 1040 and 1080, linked by two templates. Which
/// base each template shows at each site is given per site, in that order.
fn three_hets(template_1: [Base; 3], template_2: [Base; 3]) -> Vec<PileupMetrics> {
    [1000, 1040, 1080]
        .into_iter()
        .zip(template_1)
        .zip(template_2)
        .map(|((pos, first), second)| {
            het(pos, A, G, &[scored(1, showing(first)), scored(2, showing(second))])
        })
        .collect()
}

fn calls(records: &[PileupMetrics]) -> Vec<Option<PhaseCall>> {
    records.iter().map(|record| call_of(record, SiteKind::Snv)).collect()
}

#[test]
fn a_block_covering_the_whole_segment_is_anchored_on_its_first_site() {
    let mut records = three_hets([A, A, G], [G, G, A]);

    phase_segment(&mut records, |_| true, DepthScale::SegmentOnly, DEFAULT_MIN_SWITCH_QUALITY);

    assert_eq!(
        calls(&records),
        [Some(call(1001, 0, 31)), Some(call(1001, 0, 31)), Some(call(1001, 1, 31))]
    );
}

/// The solver sees every site, the overlap's included, but `PS` has to name a
/// record this segment writes, so the block is anchored on its first emitted
/// site.
#[test]
fn a_block_is_anchored_on_its_first_emitted_site() {
    let mut records = three_hets([A, A, A], [G, G, G]);

    phase_segment(
        &mut records,
        |pos| pos >= pos0(1040),
        DepthScale::SegmentOnly,
        DEFAULT_MIN_SWITCH_QUALITY,
    );

    assert_eq!(calls(&records), [None, Some(call(1041, 0, 31)), Some(call(1041, 0, 31))]);
}

/// Anchoring on a site where haplotype 1 happens to carry the alt would open
/// the block on `1|0`; the whole block is flipped instead, or the flip would
/// be a switch error.
#[test]
fn a_block_opens_on_the_lower_allele_of_its_anchor() {
    let mut records = three_hets([A, G, A], [G, A, G]);

    phase_segment(
        &mut records,
        |pos| pos >= pos0(1040),
        DepthScale::SegmentOnly,
        DEFAULT_MIN_SWITCH_QUALITY,
    );

    assert_eq!(calls(&records), [None, Some(call(1041, 0, 31)), Some(call(1041, 1, 31))]);
}

/// Nothing the lone survivor links to is emitted here; the neighbouring
/// segment phases the block.
#[test]
fn a_block_with_one_emitted_site_loses_its_phase() {
    let mut records = three_hets([A, A, A], [G, G, G]);

    phase_segment(
        &mut records,
        |pos| pos >= pos0(1080),
        DepthScale::SegmentOnly,
        DEFAULT_MIN_SWITCH_QUALITY,
    );

    assert_eq!(calls(&records), [None, None, None]);
}

#[test]
fn a_site_no_fragment_links_stays_unphased() {
    let mut records = three_hets([A, A, A], [G, G, G]);
    if let Some(lonely) = records.get_mut(2) {
        *lonely = het(1080, A, G, &[scored(7, REF_READ), scored(8, ALT1_READ)]);
    }

    phase_segment(&mut records, |_| true, DepthScale::SegmentOnly, DEFAULT_MIN_SWITCH_QUALITY);

    assert_eq!(calls(&records), [Some(call(1001, 0, 31)), Some(call(1001, 0, 31)), None]);
}

/// An indel column carries no SNV scores, so phasing has to give it a place
/// for its call.
#[test]
fn a_phased_indel_column_gets_a_phase_of_its_own() {
    use super::fixtures::{NO, column, confirming, het, insertion, with_indels};
    use crate::call::variant_calling::GenotypeTag;

    let mut columns = [
        het(1000, A, G, &[scored(1, REF_READ), scored(2, ALT1_READ)]),
        with_indels(
            column(1040, A, &[], Some(GenotypeTag::HomRef), &[]),
            &[insertion(&[T, T])],
            &[
                [scored(1, [-4.0, -1.0, NO]), scored(2, [-1.0, -4.0, NO])].as_slice(),
                &confirming([0, 1]),
            ]
            .concat(),
        ),
    ];

    phase_segment(&mut columns, |_| true, DepthScale::SegmentOnly, DEFAULT_MIN_SWITCH_QUALITY);

    let [snv, indel] = &columns;
    assert_eq!(call_of(snv, SiteKind::Snv).map(|c| c.first), Some(GtAllele::Ref));
    assert!(call_of(snv, SiteKind::Indel).is_none());
    assert!(call_of(indel, SiteKind::Snv).is_none());
    assert_eq!(
        call_of(indel, SiteKind::Indel).map(|c| (c.set, c.first)),
        Some((call(1001, 0, 31).set, fixtures::allele(1))),
        "fragment 1 carries the SNV's reference and the insertion"
    );
}

/// An indel record can open a block: it anchors `PS`, and the block flips to
/// open on its `0|1`.
#[test]
fn an_indel_site_first_in_a_block_anchors_and_flips_it() {
    use super::fixtures::{NO, column, confirming, het, insertion, with_indels};
    use crate::call::variant_calling::GenotypeTag;

    // Fragment 1 carries the insertion and fragment 2 the reference, so
    // fragment 1's `A` and fragment 2's `G` put the SNV's alleles trans to it.
    let mut columns = [
        with_indels(
            column(1000, A, &[], Some(GenotypeTag::HomRef), &[]),
            &[insertion(&[T, T])],
            &[
                [scored(1, [-4.0, -1.0, NO]), scored(2, [-1.0, -4.0, NO])].as_slice(),
                &confirming([0, 1]),
            ]
            .concat(),
        ),
        het(1040, A, G, &[scored(1, REF_READ), scored(2, ALT1_READ)]),
    ];

    phase_segment(&mut columns, |_| true, DepthScale::SegmentOnly, DEFAULT_MIN_SWITCH_QUALITY);

    let [indel, snv] = &columns;
    let pair = |call: Option<PhaseCall>| call.map(|c| (c.set, c.first));
    assert_eq!(pair(call_of(indel, SiteKind::Indel)), Some((call(1001, 0, 31).set, GtAllele::Ref)));
    assert_eq!(
        pair(call_of(snv, SiteKind::Snv)),
        Some((call(1001, 0, 31).set, fixtures::allele(1)))
    );
}

/// The SNV record is written before the indel record of its column, so at a
/// shared position it is the one that opens on `0|1`.
#[test]
fn at_a_shared_position_the_snv_record_opens_the_block() {
    use super::fixtures::{NO, confirming, insertion, with_indels};

    // Fragment 1 shows the SNV's alt and the indel's reference: trans.
    let both = with_indels(
        het(1000, A, G, &[scored(1, ALT1_READ), scored(2, REF_READ)]),
        &[insertion(&[T, T])],
        &[
            [scored(1, [-1.0, -4.0, NO]), scored(2, [-4.0, -1.0, NO])].as_slice(),
            &confirming([0, 1]),
        ]
        .concat(),
    );
    let mut columns = [both];

    phase_segment(&mut columns, |_| true, DepthScale::SegmentOnly, DEFAULT_MIN_SWITCH_QUALITY);

    let [both] = &columns;
    let first = |kind| call_of(both, kind).map(|c| c.first);
    assert_eq!(first(SiteKind::Snv), Some(GtAllele::Ref));
    assert_eq!(first(SiteKind::Indel), Some(fixtures::allele(1)));
}

/// A column's SNV and indel sites can open two blocks at one position, but
/// `PS` has to tell blocks apart: the block coming second is filed under its
/// next site.
#[test]
fn two_blocks_opening_on_one_column_get_distinct_sets() {
    use super::fixtures::{NO, confirming, insertion, with_indels};

    // Fragments 1 and 2 link the SNV at 1000 to the one at 1040, fragments 5
    // and 6 the insertion at 1000 to the SNV at 1080; nothing links the two.
    let mut columns = [
        with_indels(
            het(1000, A, G, &[scored(1, REF_READ), scored(2, ALT1_READ)]),
            &[insertion(&[T, T])],
            &[
                [scored(5, [-1.0, -4.0, NO]), scored(6, [-4.0, -1.0, NO])].as_slice(),
                &confirming([0, 1]),
            ]
            .concat(),
        ),
        het(1040, A, G, &[scored(1, REF_READ), scored(2, ALT1_READ)]),
        het(1080, A, G, &[scored(5, REF_READ), scored(6, ALT1_READ)]),
    ];

    phase_segment(&mut columns, |_| true, DepthScale::SegmentOnly, DEFAULT_MIN_SWITCH_QUALITY);

    let set = |column: &PileupMetrics, kind| call_of(column, kind).map(|c| c.set);
    let [both, second, third] = &columns;
    assert_eq!(set(both, SiteKind::Snv), Some(call(1001, 0, 31).set));
    assert_eq!(set(second, SiteKind::Snv), Some(call(1001, 0, 31).set));
    assert_eq!(set(both, SiteKind::Indel), Some(call(1081, 0, 31).set));
    assert_eq!(set(third, SiteKind::Snv), Some(call(1081, 0, 31).set));
}

// ── the indel review: linked fragments against stutter ─────────────────────

use crate::call::variant_calling::GenotypeTag;

/// An insertion at 1040 between `A/G` hets at 1000 and 1080, over `alt`
/// fragments whose reads show one more base and `reference` that do not,
/// each read only `strength` log10 likelier under its own length, as in a
/// long run. Every fragment shows both markers; the inserted base's
/// fragments are on the markers' alternate haplotype, or, `spread`, the
/// fragments alternate between the haplotypes whatever they show.
fn stutter_segment(alt: u64, reference: u64, strength: f32, spread: bool) -> [PileupMetrics; 3] {
    use super::fixtures::{NO, column, insertion, with_indels};
    let row = |i: u64| {
        if i <= alt { [-1.0 - strength, -1.0, NO] } else { [-1.0, -1.0 - strength, NO] }
    };
    let reads: Vec<_> = (1..=alt + reference).map(|i| scored(i, row(i))).collect();
    let indel = with_indels(
        column(1040, A, &[], Some(GenotypeTag::HomRef), &[]),
        &[insertion(&[T])],
        &reads,
    );
    flanked_by_markers(indel, alt, alt + reference, spread)
}

fn flanked_by_markers(
    indel: PileupMetrics,
    minority: u64,
    total: u64,
    spread: bool,
) -> [PileupMetrics; 3] {
    let on_alt = |i: u64| if spread { i % 2 == 1 } else { i <= minority };
    let marker = |pos| {
        let reads: Vec<_> =
            (1..=total).map(|i| scored(i, if on_alt(i) { ALT1_READ } else { REF_READ })).collect();
        het(pos, A, G, &reads)
    };
    [marker(1000), indel, marker(1080)]
}

/// The insertion's genotype before and after phasing, and whether the written
/// genotype is the likeliest of the record's own likelihoods.
fn reviewed(mut columns: [PileupMetrics; 3]) -> (GenotypeTag, GenotypeTag, bool) {
    let genotype = |columns: &[PileupMetrics; 3]| {
        let [_, indel, _] = columns;
        let records = &indel.indel_data.as_deref().and_then(|d| d.scored.as_ref())?.records;
        let (call, score) = records.scored_calls().next()?;
        let likeliest = score.likelihoods.likeliest().map(|[a, b]| GenotypeTag::from_alleles(a, b));
        Some((call.genotype, likeliest == Some(call.genotype)))
    };
    let (before, _) = genotype(&columns).expect("an indel record");
    phase_segment(&mut columns, |_| true, DepthScale::SegmentOnly, DEFAULT_MIN_SWITCH_QUALITY);
    let (after, consistent) = genotype(&columns).expect("an indel record");
    let [_, indel, _] = &columns;
    assert!(call_of(indel, SiteKind::Indel).is_none(), "a revised indel stays unphased");
    (before, after, consistent)
}

/// Four reads of one base more in twelve, each only weakly so: the reads
/// alone leave the insertion uncalled. On one haplotype it is a het; spread
/// over both, as stutter is, it stays uncalled.
#[test]
fn reads_of_one_length_on_one_haplotype_call_a_het() {
    use GenotypeTag::{HomRef, RefHet};
    let het = RefHet(fixtures::ALT_1);
    assert_eq!(reviewed(stutter_segment(4, 8, 0.6, false)), (HomRef, het, true));
    assert_eq!(reviewed(stutter_segment(4, 8, 0.6, true)), (HomRef, HomRef, true));
}

/// Six reads of one base more in eighteen make a het on their own; spread over
/// both haplotypes they are stutter, and on one they stay a het.
#[test]
fn reads_of_one_length_on_both_haplotypes_are_stutter() {
    use GenotypeTag::{HomRef, RefHet};
    let het = RefHet(fixtures::ALT_1);
    assert_eq!(reviewed(stutter_segment(6, 12, 1.2, true)), (het, HomRef, true));
    assert_eq!(reviewed(stutter_segment(6, 12, 1.2, false)), (het, het, true));
}

/// Three possible lengths at one anchor. Four weak observations confined to
/// one haplotype establish a second length, while six stronger ones spread
/// over both haplotypes are stutter. Try every choice of the two lengths.
#[test]
fn all_six_linked_genotypes_agree_with_their_indel_records() {
    use super::fixtures::{column, insertion, with_indels};
    use crate::call::variant_calling::indel_calling::IndelRecords;
    use GenotypeTag::{HomAlt, HomRef, RefHet};
    fn records(p: &PileupMetrics) -> &IndelRecords {
        &p.indel_data.as_deref().and_then(|d| d.scored.as_ref()).expect("scores").records
    }
    let genotypes =
        |r: &IndelRecords| r.scored_calls().map(|(call, _)| call.genotype).collect::<Vec<_>>();
    let one = fixtures::ALT_1;
    let compound = GenotypeTag::alt_het(one, fixtures::ALT_2);
    for (major, minor, homozygous, heterozygous) in [
        (0, 1, [HomRef, HomRef], [RefHet(one), HomRef]),
        (1, 2, [HomAlt(one), HomRef], [compound, compound]),
        (2, 0, [HomRef, HomAlt(one)], [HomRef, RefHet(one)]),
    ] {
        for (minority, total, strength, spread, expected) in
            [(4, 12, 0.6, false, heterozygous), (6, 18, 1.2, true, homozygous)]
        {
            let reads: Vec<_> = (1..=total)
                .map(|id| {
                    let shown = if id <= minority { minor } else { major };
                    scored(
                        id,
                        std::array::from_fn(|allele| {
                            if allele == shown {
                                -1.0
                            } else if allele == major || allele == minor {
                                -1.0 - strength
                            } else {
                                -5.0
                            }
                        }),
                    )
                })
                .collect();
            let indel = with_indels(
                column(1040, A, &[], Some(HomRef), &[]),
                &[insertion(&[T]), insertion(&[T, T])],
                &reads,
            );
            assert_ne!(genotypes(records(&indel)), expected);
            let mut columns = flanked_by_markers(indel, minority, total, spread);
            phase_segment(
                &mut columns,
                |_| true,
                DepthScale::SegmentOnly,
                DEFAULT_MIN_SWITCH_QUALITY,
            );
            let [_, indel, _] = &columns;
            let records = records(indel);
            assert_eq!(genotypes(records), expected, "{major} {minor} {spread}");
            for (call, score) in records.scored_calls() {
                assert_eq!(score.likelihoods.likeliest(), Some(call.genotype.alleles()));
            }
        }
    }
}
