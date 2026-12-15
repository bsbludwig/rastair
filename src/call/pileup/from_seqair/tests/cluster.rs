use super::*;
use crate::call::pair_hmm::HaplotypeRead;
use crate::call::test_helpers::pos0;
use crate::sequence::ReferenceWindow;
use seqair::bam::{MateRegistration, RecordIdx, RegistrationParams, UnpairedReason};
use seqair_types::BaseQuality;
use std::{cell::RefCell, ops::RangeInclusive};

/// At the chr14 CGC insertion, the shifted GCT and CCA spellings imply
/// the allele the baseline already has, including its equivalent rotation.
#[test]
fn a_shifted_insertion_reconstructs_only_in_its_cpg_context() {
    use crate::call::pileup::from_seqair::placement::{canonical, reconcile};
    let seg = segment_at(100, b"CAGGTGACGATACTGGC");
    let insertion = |pos, bases: &[u8]| Event {
        anchor: pos0(pos),
        allele: IndelAllele::Insertion(bases.iter().map(Base::from).collect()).into(),
    };
    let top = insertion(107, b"GCT");
    let bottom = insertion(108, b"CCA");
    let inferred = reconcile(&seg, &top, &bottom, |_, _| None).and_then(|e| canonical(&seg, &e));
    assert_eq!(inferred, Some(insertion(106, b"CGC")));
    assert_eq!(reconcile(&seg, &bottom, &top, |_, _| None), None);
    assert_eq!(reconcile(&seg, &top, &insertion(108, b"CTA"), |_, _| None), None);
    let missing_flank = segment_at(107, b"CGATACTGGC");
    assert_eq!(reconcile(&missing_flank, &top, &bottom, |_, _| None), None);
}

/// The reference-flanked OT spelling is AGGTGCG. Its aligned C was read
/// as T, so only the sequence from the fragment can identify the shared edit.
#[test]
fn a_converted_aligned_flank_can_reveal_a_missing_insertion() {
    use crate::call::pileup::from_seqair::placement::reconcile;
    let seg = segment_at(100, b"CCAGGCGGTGGTG");
    let event = |pos, seq: &[u8]| Event {
        anchor: pos0(pos),
        allele: IndelAllele::Insertion(seq.iter().map(Base::from).collect()).into(),
    };
    let top = event(103, b"GT");
    let bottom = event(105, b"AT");
    let with_reads = |ot: &[u8], ob: &[u8]| {
        reconcile(&seg, &top, &bottom, |left, right| {
            assert_eq!((left, right), (pos0(102), pos0(106)));
            Some((ot.iter().map(Base::from).collect(), ob.iter().map(Base::from).collect()))
        })
    };
    assert_eq!(reconcile(&seg, &top, &bottom, |_, _| None), None);
    assert_eq!(with_reads(b"AGGTGTG", b"AGGCATG"), Some(event(105, b"GT")));
    assert_eq!(with_reads(b"AGGAGTG", b"AGGCATG"), None);
}

/// Three reads insert `GA`, three do not; all six are scored, each
/// under its own fragment.
#[test]
fn an_indel_column_is_scored_with_fragment_ids() {
    let mut reads: Vec<TestRead> =
        (0..3).map(|i| inserting_read(format!("ins{i}").as_bytes(), 0, b"GA")).collect();
    reads.extend(
        (0..3).map(|i| haplotype_read(format!("ref{i}").as_bytes(), HAPLOTYPE_START + 5, 50, 16)),
    );
    let scoring = PileupMappingParams { engine: Engine::PairHmm, ..default() };

    let pm = haplotype_column(&reads, &scoring, HAPLOTYPE_ANCHOR);
    let data = pm.indel_data.as_deref().expect("an insertion column");
    let scores = &data.scored.as_ref().expect("scores").scores;
    let inserted = IndelAllele::Insertion([Base::G, Base::A].into_iter().collect());
    assert_eq!(scores.cluster().events().len(), 1);
    assert_eq!(scores.cluster().events()[0].allele, inserted.into());
    let mut ids: Vec<_> = scores.reads().iter().map(|r| r.fragment).collect();
    ids.sort_unstable();
    let mut expected: Vec<_> = reads.iter().map(|r| fragment_of(&r.qname)).collect();
    expected.sort_unstable();
    assert_eq!(ids, expected);
    assert!(ids.iter().all(Option::is_some));
    let (low, high) = scores.verdict().best.haplotypes();
    assert_eq!((low.index(), high.index()), (0, 1));
}

/// A read whose aligner wrote MAPQ 255, "not available", passes any
/// `--min-mapq` and counts as MAPQ 60 for the pair-HMM and the column's MAPQ.
#[test]
fn an_unavailable_mapq_reads_as_a_unique_mapping() {
    let column = |mapq: u8, min_mapq: u8| {
        let mut reads: Vec<TestRead> = (0..3)
            .map(|i| inserting_read(format!("ins{i}").as_bytes(), 0, b"GA").with_mapq(mapq))
            .collect();
        reads.extend((0..3).map(|i| {
            haplotype_read(format!("ref{i}").as_bytes(), HAPLOTYPE_START + 5, 50, 16)
                .with_mapq(mapq)
        }));
        let mut params = PileupMappingParams { engine: Engine::PairHmm, ..default() };
        params.variant_calling.quality.min_mapq = MappingQuality::from_byte(min_mapq);
        haplotype_column(&reads, &params, HAPLOTYPE_ANCHOR)
    };
    let unavailable = column(255, 61);
    let unique = column(60, 1);

    assert_eq!(*unavailable.pos_metrics.mapq, 60.0);
    assert_eq!(*unavailable.pos_metrics.mapq, *unique.pos_metrics.mapq);
    let scores = |pm: &PileupMetrics| {
        pm.indel_data.as_deref().and_then(|data| data.scored.clone()).expect("scores").scores
    };
    let (unavailable, unique) = (scores(&unavailable), scores(&unique));
    assert_eq!(unavailable.reads().len(), 6, "every read passes the MAPQ filter");
    let event = unavailable.indel_events_at(pos0(HAPLOTYPE_ANCHOR)).next().expect("the insertion");
    assert_eq!(unavailable.copy_posteriors(event), unique.copy_posteriors(event));
    assert_eq!(*unavailable.verdict().genotype_quality, *unique.verdict().genotype_quality);
}

/// An allele below `--min-indel-ao` is not a candidate, so a column with
/// no other has nothing to score.
#[test]
fn an_allele_below_the_minimum_support_is_not_scored() {
    let mut reads = vec![inserting_read(b"ins", 0, b"GA")];
    reads.extend(
        (0..3).map(|i| haplotype_read(format!("ref{i}").as_bytes(), HAPLOTYPE_START + 5, 50, 16)),
    );
    let params = PileupMappingParams { engine: Engine::PairHmm, ..default() };
    let pm = haplotype_column(&reads, &params, HAPLOTYPE_ANCHOR);
    assert!(pm.indel_data.expect("an insertion column").scored.is_none());
}

/// A read over offsets 5..30 of [`HAPLOTYPE_SEQ`] aligned up to the anchor,
/// then soft-clipped: `inserted` and the 20 reference bases after the anchor,
/// as an aligner writes an insertion near a read's end.
fn clipped_inserting_read(qname: &[u8], flags: u16, inserted: &[u8]) -> TestRead {
    let bases: Vec<Base> = HAPLOTYPE_SEQ[5..30]
        .iter()
        .chain(inserted)
        .chain(&HAPLOTYPE_SEQ[30..50])
        .map(|&b| Base::from(b))
        .collect();
    let clip = u32::try_from(bases.len()).unwrap() - 25;
    TestRead {
        qname: qname.to_vec(),
        pos: HAPLOTYPE_START + 5,
        flags,
        quals: vec![40; bases.len()],
        bases,
        mapq: 60,
        cigar: vec![
            CigarOp::new(CigarOpType::Match, 25),
            CigarOp::new(CigarOpType::SoftClip, clip),
        ],
        mate_pos: -1,
        mate_tid: 0,
    }
}

fn recounting(min_log10: &str) -> PileupMappingParams {
    let indel_recount = min_log10.parse().expect("a recount threshold");
    PileupMappingParams { engine: Engine::PairHmm, indel_recount, ..default() }
}

fn insertion_scored(reads: &[TestRead], params: &PileupMappingParams) -> bool {
    let pm = haplotype_column(reads, params, HAPLOTYPE_ANCHOR);
    pm.indel_data.expect("an insertion column").scored.is_some()
}

/// One read spells an insertion and another holds it in a soft clip: the
/// recount gives the allele the second fragment, so it is scored. Alone,
/// with reference reads only, the spelling read stays under the floor, and
/// so does a clip whose MAPQ cannot vouch for the margin asked.
#[test]
fn a_soft_clipped_fragment_lifts_a_one_read_insertion_to_the_floor() {
    let reference = || {
        (0..3).map(|i| haplotype_read(format!("ref{i}").as_bytes(), HAPLOTYPE_START + 5, 50, 16))
    };
    let mut lone = vec![inserting_read(b"ins", 0, b"GA")];
    lone.extend(reference());
    let mut clipped = lone.clone();
    clipped.push(clipped_inserting_read(b"clip", 0, b"GA"));
    let mut mismapped = lone.clone();
    mismapped.push(clipped_inserting_read(b"clip", 0, b"GA").with_mapq(10));

    assert!(!insertion_scored(&clipped, &recounting("off")));
    assert!(insertion_scored(&clipped, &recounting("3")));
    assert!(!insertion_scored(&lone, &recounting("3")));
    assert!(!insertion_scored(&mismapped, &recounting("3")));
    assert!(!insertion_scored(&clipped, &recounting("1000")));
}

/// Fragments that hold an allele the cluster admits in a soft clip fit a
/// one-read spelling of part of it better than the reference, but not better
/// than the allele: the recount scores the part against it, and it stays out.
#[test]
fn a_clip_of_an_admitted_allele_does_not_lift_a_part_of_it() {
    const WHOLE: &[u8] = b"GATCGGTA";
    let mut reads: Vec<TestRead> =
        (0..3).map(|i| inserting_read(format!("ins{i}").as_bytes(), 0, WHOLE)).collect();
    reads.push(inserting_read(b"part", 0, &WHOLE[..7]));
    reads.extend((0..3).map(|i| clipped_inserting_read(format!("clip{i}").as_bytes(), 0, WHOLE)));
    reads.extend(
        (0..3).map(|i| haplotype_read(format!("ref{i}").as_bytes(), HAPLOTYPE_START + 5, 50, 16)),
    );
    let pm = haplotype_column(&reads, &recounting("3"), HAPLOTYPE_ANCHOR);
    let data = pm.indel_data.expect("an insertion column");
    let scores = data.scored.expect("scores").scores;
    let inserted = IndelAllele::Insertion(WHOLE.iter().map(|&b| Base::from(b)).collect());
    assert_eq!(
        scores.cluster().events().iter().map(|e| &e.allele).collect::<Vec<_>>(),
        [&inserted.into()]
    );
}

/// A fragment whose CIGAR spells a longer insertion at the site fits a
/// one-read shorter one better than the reference only by the extra bases'
/// gap extension, far less than the threshold: the two spellings do not lift
/// each other.
#[test]
fn a_fragment_spelling_a_longer_insertion_does_not_lift_a_shorter_one() {
    let mut reads = vec![inserting_read(b"ins", 0, b"GA"), inserting_read(b"other", 0, b"GAT")];
    reads.extend(
        (0..3).map(|i| haplotype_read(format!("ref{i}").as_bytes(), HAPLOTYPE_START + 5, 50, 16)),
    );
    let pm = haplotype_column(&reads, &recounting("3"), HAPLOTYPE_ANCHOR);
    assert!(pm.indel_data.expect("an insertion column").scored.is_none());
}

fn deleted(bases: &[u8]) -> IndelAllele {
    IndelAllele::Deletion(bases.iter().map(|&b| Base::from(b)).collect())
}

/// A column at `pos` whose reads carry `alleles`, each on `total` reads.
fn indel_column(pos: u32, alleles: &[(IndelAllele, u32)]) -> PileupMetrics {
    let mut column = crate::call::tests::fixtures::column(pos, Base::A, &[], None, &[]);
    let alleles = alleles
        .iter()
        .map(|(allele, total)| IndelAlleleCounts {
            allele: allele.clone(),
            total: *total,
            strands: default(),
            fragments: default(),
        })
        .collect();
    let counts = IndelCounts { alleles, ..Default::default() };
    column.indel_data = Some(Box::new(IndelData { counts, scored: None }));
    column
}

fn events_of(columns: &[PileupMetrics]) -> Vec<(u32, IndelAllele)> {
    cluster_candidates(
        columns.iter(),
        CandidateFloor { min_reads: 2 },
        |_| None,
        |_| None,
        |under| under.spelled,
    )
    .into_iter()
    .filter_map(|e| Some((e.anchor.as_u32(), e.allele.as_indel()?.clone())))
    .collect()
}

/// Most reads first, then the earlier anchor, then insertions before
/// deletions; an allele below `--min-indel-ao` is no event, and the
/// fifth is left out.
#[test]
fn a_cluster_takes_its_best_supported_events_in_order() {
    let insertion = IndelAllele::Insertion([Base::A].into_iter().collect());
    let columns = [
        indel_column(100, &[(deleted(b"T"), 5), (insertion.clone(), 5), (deleted(b"TT"), 1)]),
        indel_column(105, &[(deleted(b"G"), 5)]),
        indel_column(110, &[(deleted(b"TT"), 8)]),
        indel_column(115, &[(deleted(b"A"), 4)]),
    ];
    assert_eq!(
        events_of(&columns),
        [(110, deleted(b"TT")), (100, insertion), (100, deleted(b"T")), (105, deleted(b"G"))]
    );
}

/// A third allele at one anchor could not share a pair with the other
/// two, so the next anchor's event takes its place.
#[test]
fn a_cluster_takes_at_most_two_events_per_anchor() {
    let columns = [
        indel_column(100, &[(deleted(b"T"), 9), (deleted(b"TT"), 8), (deleted(b"TTT"), 7)]),
        indel_column(120, &[(deleted(b"G"), 3)]),
    ];
    assert_eq!(
        events_of(&columns),
        [(100, deleted(b"T")), (100, deleted(b"TT")), (120, deleted(b"G"))]
    );
}

fn snv_at(pos: Pos0) -> SmallVec<Event, 2> {
    [Event { anchor: pos, allele: Allele::Base(Base::G) }].into_iter().collect()
}

/// Indel columns chain while each is within `CLUSTER_GAP` of the previous
/// one, whatever their alleles' tracts under [`Reach::Position`].
#[test]
fn indel_columns_chain_within_the_cluster_gap() {
    let columns = [
        indel_column(100, &[(deleted(b"T"), 5)]),
        indel_column(115, &[(deleted(b"G"), 4)]),
        indel_column(135, &[(deleted(b"G"), 4)]),
        indel_column(200, &[(deleted(b"TT"), 3)]),
    ];
    assert_eq!(cluster_chains(&columns, &[0, 1, 2, 3], Reach::Position), [vec![0, 1, 2], vec![3]]);
}

/// The two ends of a 36 bp `AC` tract, 33 bp apart, chain: their alleles
/// touch one tract. A column past the tract chains by position alone: at 20
/// bp from the right end's column, not at 21.
#[test]
fn indel_columns_chain_over_the_tract_their_alleles_touch() {
    let mut sequence = b"CCTTAGACACATAA".to_vec();
    sequence.extend(b"AC".repeat(18));
    sequence.extend(b"GTATGATTAATTTTAATTCAATAGGATCCTA");
    let bases: Vec<Base> = sequence.iter().map(|&b| Base::from(b)).collect();
    let reference = ReferenceWindow { bases: bases.into(), start: pos0(1000) };
    // The tract is 1014..=1049.
    let left = indel_column(1013, &[(deleted(b"ACAC"), 8)]);
    let right = indel_column(1046, &[(deleted(b"CACG"), 4)]);
    let reach = Reach::Tract { reference: &reference, floor: CandidateFloor { min_reads: 2 } };
    let chains = cluster_chains(&[left.clone(), right.clone()], &[0, 1], reach);
    assert_eq!(chains, [vec![0, 1]]);
    for (past, chains) in [(1066, vec![vec![0, 1, 2]]), (1067, vec![vec![0, 1], vec![2]])] {
        let insertion = IndelAllele::Insertion([Base::G].into_iter().collect());
        let columns = [left.clone(), right.clone(), indel_column(past, &[(insertion, 4)])];
        assert_eq!(cluster_chains(&columns, &[0, 1, 2], reach), chains, "{past}");
    }
}

/// A long deletion outside any tract reaches no further than its position.
#[test]
fn a_long_deletion_outside_a_tract_chains_by_its_position() {
    let bases: Vec<Base> = b"ACGTTGCAATCGGATCCATGACTGATCGGCTAGCTTACGGATCCTAGGCTAAGCTGACTAGCATCG"
        .iter()
        .map(|&b| Base::from(b))
        .collect();
    let reference = ReferenceWindow { bases: bases.into(), start: pos0(1000) };
    let reach = Reach::Tract { reference: &reference, floor: CandidateFloor { min_reads: 2 } };
    let long = deleted(b"TTGCAATCGGATCCATGACTGATCGGCTAG");
    let columns = [indel_column(1002, &[(long, 5)]), indel_column(1040, &[(deleted(b"C"), 5)])];
    assert_eq!(cluster_chains(&columns, &[0, 1], reach), [vec![0], vec![1]]);
}

/// An indel cluster's reads overlap its events, from the lowest anchor to
/// the last base they change, not its columns: a deletion of three at 100
/// reaches its last deleted base 103, an insertion at 120 its next base.
#[test]
fn an_indel_cluster_reaches_over_its_events() {
    let events = [
        Event {
            anchor: pos0(120),
            allele: IndelAllele::Insertion([Base::A].into_iter().collect()).into(),
        },
        Event { anchor: pos0(100), allele: deleted(b"TTT").into() },
    ];
    assert_eq!(events_reach(&events), Some(pos0(100)..=pos0(121)));
    assert_eq!(events_reach(&events[1..]), Some(pos0(100)..=pos0(103)));
    assert_eq!(events_reach(&[]), None);
}

/// [`events_reach`] is the hull of the bases its events change: it holds
/// each event's, and each end is some event's.
#[hegel::test]
fn an_indel_clusters_reach_is_the_hull_of_its_events(tc: hegel::TestCase) {
    use hegel::generators as gs;
    let n = tc.draw(gs::integers::<usize>().min_value(1).max_value(6));
    let events: Vec<Event> = (0..n)
        .map(|_| {
            let anchor = pos0(tc.draw(gs::integers::<u32>().min_value(1000).max_value(1100)));
            let len = tc.draw(gs::integers::<usize>().min_value(1).max_value(30));
            let bases: SmallVec<Base, 4> = std::iter::repeat_n(Base::A, len).collect();
            let allele = if tc.draw(gs::booleans()) {
                IndelAllele::Insertion(bases)
            } else {
                IndelAllele::Deletion(bases)
            };
            Event { anchor, allele: allele.into() }
        })
        .collect();
    let reach = events_reach(&events).expect("a reach");
    let footprint = |event: &Event| {
        let after = match event.allele.as_indel() {
            Some(IndelAllele::Deletion(deleted)) => deleted.len(),
            _ => 1,
        };
        (event.anchor.as_u32(), event.anchor.as_u32() + u32::try_from(after).unwrap())
    };
    let (lo, hi) = (reach.start().as_u32(), reach.end().as_u32());
    assert!(events.iter().map(footprint).all(|(from, to)| lo <= from && to <= hi));
    assert!(events.iter().map(footprint).any(|(from, _)| from == lo));
    assert!(events.iter().map(footprint).any(|(_, to)| to == hi));
}

/// Extents out of position order: a short one inside a tract column's, a
/// later column's starting left of an earlier one's, and a far column that
/// only a later extent reaches back to.
#[test]
fn chains_link_extents_out_of_position_order() {
    let spans =
        [(100, 100..=200), (130, 130..=130), (190, 120..=195), (260, 260..=260), (300, 210..=300)];
    assert_eq!(chain_ranges(&spans), [0..3, 3..5]);
    let mut reaching_back = spans.to_vec();
    reaching_back.push((400, 90..=400));
    assert_eq!(chain_ranges(&reaching_back), vec![0..6]);
}

/// `chain_ranges` are the connected components of the links: positions
/// within `CLUSTER_GAP`, or overlapping extents, each holding its position.
#[hegel::test]
fn chain_ranges_are_the_components_of_their_links(tc: hegel::TestCase) {
    use hegel::generators as gs;
    let n = tc.draw(gs::integers::<usize>().max_value(12));
    let mut pos = 0u32;
    let mut spans = Vec::with_capacity(n);
    for _ in 0..n {
        pos += tc.draw(gs::integers::<u32>().min_value(1).max_value(40));
        let left = tc.draw(gs::integers::<u32>().max_value(60));
        let right = tc.draw(gs::integers::<u32>().max_value(60));
        spans.push((pos, pos.saturating_sub(left)..=pos + right));
    }
    // Brute force: merge the classes of every linked pair.
    let mut class: Vec<usize> = (0..n).collect();
    for (i, (pi, ei)) in spans.iter().enumerate() {
        for (j, (pj, ej)) in spans.iter().enumerate().skip(i + 1) {
            let overlap = ei.start() <= ej.end() && ej.start() <= ei.end();
            let (Some(&a), Some(&b)) = (class.get(i), class.get(j)) else { continue };
            if (pi.abs_diff(*pj) <= 20 || overlap) && a != b {
                class.iter_mut().filter(|c| **c == b).for_each(|c| *c = a);
            }
        }
    }
    let ranges = chain_ranges(&spans);
    assert_eq!(ranges.iter().map(|r| r.len()).sum::<usize>(), n);
    for (i, j) in (0..n).flat_map(|i| (0..n).map(move |j| (i, j))) {
        let same_range = ranges.iter().any(|r| r.contains(&i) && r.contains(&j));
        assert_eq!(same_range, class.get(i) == class.get(j), "{spans:?}");
    }
}

/// An SNV near an indel chain is scored with the chain's indel events as
/// context; the rest chain among themselves. Each column takes its nearest
/// neighbours of its chain that fit, two at one distance both or neither,
/// and columns with one neighbourhood share one cluster.
#[test]
fn snvs_join_a_nearby_indel_chain_or_chain_on_their_own() {
    let columns: Vec<PileupMetrics> = [90, 100, 110, 125, 135, 140, 145, 150, 400]
        .into_iter()
        .map(|pos| {
            if pos == 100 {
                indel_column(100, &[(deleted(b"T"), 5), (deleted(b"TT"), 4)])
            } else {
                mismatch_column(pos, Base::A, Base::G, 2, 2)
            }
        })
        .collect();
    let snvs: Vec<_> = [0usize, 2, 3, 4, 5, 6, 7, 8]
        .into_iter()
        .map(|column| SnvColumn { column, events: snv_at(columns[column].pos) })
        .collect();
    let chain = SnvCluster {
        columns: vec![1],
        scored: Vec::new(),
        events: cluster_candidates(
            columns.get(1).into_iter(),
            CandidateFloor { min_reads: 2 },
            |_| None,
            |_| None,
            |under| under.spelled,
        ),
    };
    let clusters = snv_clusters(&columns, vec![chain], &snvs);
    let summary: Vec<(Vec<u32>, usize)> = clusters
        .iter()
        .map(|c| (c.columns.iter().map(|&i| columns[i].pos.as_u32()).collect(), c.events.len()))
        .collect();
    assert_eq!(
        summary,
        [
            (vec![90, 100], 3),
            (vec![100, 110], 3),
            (vec![125, 135, 140], 3),
            (vec![135, 140, 150], 3),
            (vec![135, 140, 145], 3),
            (vec![140, 145, 150], 3),
            (vec![400], 1),
        ]
    );
    let scored: Vec<Vec<usize>> = clusters.iter().map(|c| c.scored.clone()).collect();
    assert_eq!(scored, [vec![0], vec![2], vec![3], vec![4], vec![5], vec![6, 7], vec![8]]);
    assert!(clusters[0].events[0].allele.as_indel().is_some(), "indel events rank first");
    assert!(clusters[0].events[1].allele.as_indel().is_some());
}

/// A column's cluster is its nearest neighbours whichever side they lie
/// on: four SNVs 8 bp apart, mirrored, put each column beside the mirror
/// images of its neighbours. A chain cut left to right gave the rightmost
/// column a cluster of its own and its mirror image one of three.
#[test]
fn an_snv_cluster_does_not_depend_on_which_side_its_neighbours_lie() {
    // Each column's neighbours, as offsets from it, ascending.
    let neighbours = |positions: &[u32]| -> Vec<Vec<i64>> {
        let columns: Vec<PileupMetrics> =
            positions.iter().map(|&pos| mismatch_column(pos, Base::A, Base::G, 2, 2)).collect();
        let snvs: Vec<_> = (0..columns.len())
            .map(|column| SnvColumn { column, events: snv_at(columns[column].pos) })
            .collect();
        let clusters = snv_clusters(&columns, Vec::new(), &snvs);
        columns
            .iter()
            .enumerate()
            .map(|(i, column)| {
                let own = clusters
                    .iter()
                    .filter(|cluster| cluster.scored.contains(&i))
                    .collect::<Vec<_>>();
                assert_eq!(own.len(), 1, "column {} is scored once", column.pos);
                let mut offsets: Vec<i64> = own[0]
                    .events
                    .iter()
                    .map(|event| i64::from(event.anchor.as_u32()) - i64::from(column.pos.as_u32()))
                    .filter(|&offset| offset != 0)
                    .collect();
                offsets.sort_unstable();
                offsets
            })
            .collect()
    };
    let forward = neighbours(&[50, 58, 66, 74]);
    let mut mirrored: Vec<Vec<i64>> = neighbours(&[26, 34, 42, 50])
        .into_iter()
        .rev()
        .map(|offsets| offsets.into_iter().rev().map(|offset| -offset).collect())
        .collect();
    mirrored.iter_mut().for_each(|offsets| offsets.sort_unstable());
    assert_eq!(forward, mirrored);
    assert_eq!(forward, [vec![8, 16], vec![-8, 8], vec![-8, 8], vec![-16, -8]]);
}

/// A column with `ot` and `ob` reads of `alt` over `reference`.
fn mismatch_column(pos: u32, reference: Base, alt: Base, ot: u32, ob: u32) -> PileupMetrics {
    let mut column =
        crate::call::tests::fixtures::column(pos, reference, &[(alt, false)], None, &[]);
    for alt in &mut column.alts {
        alt.metrics.strand_count.ot = ot;
        alt.metrics.strand_count.ob = ob;
        alt.metrics.depth = ot + ob;
    }
    column
}

/// Five reads of a base TAPS cannot explain mask a column: a `T` over a
/// `C` only on the bottom strand, an `A` over a `G` only on the top, any
/// other base on either; the conversions TAPS makes do not.
#[test]
fn the_window_mask_takes_mismatches_taps_does_not_explain() {
    use Base::{A, C, G, T};
    let columns = [
        mismatch_column(10, C, T, 0, 5),
        mismatch_column(11, C, T, 5, 0),
        mismatch_column(12, G, A, 5, 0),
        mismatch_column(13, G, A, 0, 5),
        mismatch_column(14, A, C, 3, 2),
        mismatch_column(15, A, C, 2, 2),
    ];
    assert_eq!(WindowMask::new(&columns).0, [10, 12, 14].map(pos0));
}

/// The scores of a 1 bp deletion at [`HAPLOTYPE_ANCHOR`] under `mask`.
fn deletion_scores(reads: &[TestRead], mask: WindowMask) -> Option<HaplotypeScores> {
    let seg = segment_at(u64::from(HAPLOTYPE_START), HAPLOTYPE_SEQ);
    let params = PileupMappingParams { engine: Engine::PairHmm, ..default() };
    let store = store_of(reads, &params);
    let last = HAPLOTYPE_START + u32::try_from(HAPLOTYPE_SEQ.len()).unwrap() - 1;
    let mut engine =
        PileupEngine::new(store.prepare_for_pileup().input, span(HAPLOTYPE_START, last));
    let events: SmallVec<Event, MAX_EVENTS> =
        [Event { anchor: pos0(HAPLOTYPE_ANCHOR), allele: deleted(b"T").into() }]
            .into_iter()
            .collect();
    while let Some(col) = engine.pileups() {
        let here = col.pos();
        if here.as_u64() == u64::from(HAPLOTYPE_ANCHOR) {
            let spanning = || col.records_overlapping(here, here);
            let scratch = &mut HaplotypeScratch::default();
            let context = ClusterContext {
                store: col.store(),
                segment: &seg,
                params: &params,
                mask,
                rows: RefCell::default(),
            };
            let scores = haplotype_scores(&context, spanning(), events.clone(), scratch);
            // The second time every row is the context's.
            let again = haplotype_scores(&context, spanning(), events, scratch);
            assert_eq!(format!("{again:?}"), format!("{scores:?}"));
            return scores;
        }
    }
    None
}

/// Reads ending on an SNV after the anchor whose base is the one after it:
/// the reference charges them a mismatch, the deletion of the SNV's base
/// explains them. Masked, the SNV's position matches any base, and the
/// deletion has nothing left to explain.
#[test]
fn a_masked_position_matches_any_base() {
    let snv = HAPLOTYPE_ANCHOR + 1;
    let offset = (snv - HAPLOTYPE_START) as usize;
    assert_eq!(HAPLOTYPE_SEQ[offset + 1], b'A', "the base after the SNV");
    let mut reads: Vec<TestRead> = (0..6)
        .map(|i| {
            let start = HAPLOTYPE_START + 5 + i;
            let len = (snv - start + 1) as usize;
            haplotype_read(format!("snv{i}").as_bytes(), start, len, 0)
                .with_base_at(len - 1, Base::A)
        })
        .collect();
    reads.extend(
        (0..4).map(|i| haplotype_read(format!("ref{i}").as_bytes(), HAPLOTYPE_START + 5, 50, 16)),
    );
    let event = pair_hmm::EventIdx::new(0).unwrap();

    let unmasked = deletion_scores(&reads, WindowMask::default()).expect("scores");
    assert_eq!(unmasked.verdict().copies_of(event), 1, "{:?}", unmasked.verdict());
    let masked = deletion_scores(&reads, WindowMask(vec![pos0(snv)])).expect("scores");
    assert_eq!(masked.verdict().copies_of(event), 0, "{:?}", masked.verdict());
}

/// A read at `pos` of [`HAPLOTYPE_SEQ`]'s bases, clipped `lead` bases
/// before and `trail` after `aligned` aligned ones.
fn clipped_read(qname: &[u8], pos: u32, lead: u32, aligned: u32, trail: u32) -> TestRead {
    // The clipped bases are the reference's where it has them; which bases
    // a clip off the segment carries does not matter to its placement.
    let from = usize::try_from(pos.saturating_sub(HAPLOTYPE_START).saturating_sub(lead)).unwrap();
    let len = usize::try_from(lead + aligned + trail).unwrap();
    let mut cigar = vec![CigarOp::new(CigarOpType::Match, aligned)];
    if lead > 0 {
        cigar.insert(0, CigarOp::new(CigarOpType::SoftClip, lead));
    }
    if trail > 0 {
        cigar.push(CigarOp::new(CigarOpType::SoftClip, trail));
    }
    let bases: Vec<Base> =
        HAPLOTYPE_SEQ.iter().cycle().skip(from).take(len).map(|&b| Base::from(b)).collect();
    TestRead {
        cigar,
        quals: vec![40; bases.len()],
        bases,
        ..TestRead::matching(qname, pos, len, Base::A, 0)
    }
}

/// A placed read: its placed span, the bases it scores, and its name.
type Placed = (u64, u64, Vec<Base>, Vec<u8>);

/// Each read the pair-HMM would score at `pos`, as its placed span, the
/// stored bases it scores and its name, for reads without a mate.
fn placed_reads_at(
    reads: &[TestRead],
    start: u32,
    pos: u32,
) -> Vec<(u64, u64, Range<usize>, Vec<u8>)> {
    let seg = segment_at(u64::from(start), HAPLOTYPE_SEQ);
    let params = PileupMappingParams::default();
    let store = store_of(reads, &params);
    let last = start + u32::try_from(HAPLOTYPE_SEQ.len()).unwrap() - 1;
    let mut engine = PileupEngine::new(store.prepare_for_pileup().input, span(start, last));
    let mut placed = Vec::new();
    while let Some(col) = engine.pileups() {
        if col.pos().as_u64() == u64::from(pos) {
            let here = col.pos();
            let spanning = col.records_overlapping(here, here);
            let counts = &mut PairCounts::default();
            placed = spanning_reads(col.store(), spanning, &seg, Overlaps::Join, &NO_FOCUS, counts)
                .iter()
                .flat_map(|fragment| fragment.reads.iter())
                .map(|r| {
                    (r.start.as_u64(), r.end.as_u64(), r.bases.clone(), r.rec.qname().to_vec())
                })
                .collect();
        }
    }
    placed
}

/// `range` of [`HAPLOTYPE_SEQ`] as bases.
fn seq(range: Range<usize>) -> Vec<Base> {
    HAPLOTYPE_SEQ[range].iter().map(|&b| Base::from(b)).collect()
}

/// A soft clip the segment's reference reaches is scored with the read,
/// on either end; the last reference base is inside, `end` being inclusive.
#[test]
fn a_clip_that_fits_the_segment_is_placed_with_the_read() {
    let lead = clipped_read(b"lead", HAPLOTYPE_START + 10, 3, 20, 0);
    assert_eq!(
        placed_reads_at(&[lead], HAPLOTYPE_START, HAPLOTYPE_START + 15),
        [(1007, 1029, 0..23, b"lead".to_vec())]
    );
    // Aligned to 1037..=1056, the trailing clip ends on the last base, 1059.
    let trail = clipped_read(b"trail", HAPLOTYPE_START + 37, 0, 20, 3);
    assert_eq!(
        placed_reads_at(&[trail], HAPLOTYPE_START, HAPLOTYPE_START + 45),
        [(1037, 1059, 0..23, b"trail".to_vec())]
    );
}

/// A clip that would run off the segment is dropped, and the read is
/// scored on its aligned bases alone.
#[test]
fn a_clip_outside_the_segment_leaves_the_aligned_bases() {
    let lead = clipped_read(b"lead", HAPLOTYPE_START + 1, 3, 20, 0);
    assert_eq!(
        placed_reads_at(&[lead], HAPLOTYPE_START, HAPLOTYPE_START + 5),
        [(1001, 1020, 3..23, b"lead".to_vec())]
    );
    let trail = clipped_read(b"trail", HAPLOTYPE_START + 38, 0, 20, 3);
    assert_eq!(
        placed_reads_at(&[trail], HAPLOTYPE_START, HAPLOTYPE_START + 45),
        [(1038, 1057, 0..20, b"trail".to_vec())]
    );
}

/// At the contig start a clip can reach before position 0; the read is
/// then placed on its aligned bases, not shifted onto 0.
#[test]
fn a_clip_before_the_contig_start_leaves_the_aligned_bases() {
    let lead = clipped_read(b"lead", 1, 3, 20, 0);
    assert_eq!(placed_reads_at(&[lead], 0, 5), [(1, 20, 3..23, b"lead".to_vec())]);
}

/// A read of a pair at `pos`, `len` long, with `flags`.
fn mate(qname: &[u8], pos: u32, len: u32, flags: u16) -> TestRead {
    TestRead { flags, ..clipped_read(qname, pos, 0, len, 0) }
}

/// A 240-base reference with no homopolymer over three bases and no
/// two-base unit three times running: mates overlapping on it register.
/// A focus no read covers, so that of two mates the one reaching further
/// stands in.
const NO_FOCUS: RangeInclusive<Pos0> = Pos0::ZERO..=Pos0::ZERO;

const UNIQUE: &[u8] = b"CCTCATTGTAATCGTCGGTTGTCCGATAGTGCTATTCAACGTCTGTTGTACAGATTGTCCTGGTGTTATCACAGGACCTGTTAAACCATCGGACGTCAAATGATGGTCGCTCCTGCTACGGGCAGTCGAATTGGTCCGCGTGTAAATGTCTCTATCGTAGGCTCGTCCGTGAAGGCCCTGAGCAGGTGTGGGACGCGCTGGAGGAGCCGAGGACTGATTGGAGTGCTTGCCGACCCACCC";

/// A read on `reference` (placed at [`HAPLOTYPE_START`]) of `bases`, aligned
/// at `pos` by `cigar`.
fn aligned(qname: &[u8], pos: u32, flags: u16, bases: &[u8], cigar: Vec<CigarOp>) -> TestRead {
    let bases: Vec<Base> = bases.iter().map(|&b| Base::from(b)).collect();
    TestRead {
        quals: vec![40; bases.len()],
        bases,
        cigar,
        flags,
        ..TestRead::matching(qname, pos, 0, Base::A, flags)
    }
}

/// `len` bases of `reference` from genome `pos` as a gapless read.
fn mate_on(reference: &[u8], qname: &[u8], pos: u32, len: u32, flags: u16) -> TestRead {
    let from = usize::try_from(pos - HAPLOTYPE_START).unwrap();
    let bases = &reference[from..from + usize::try_from(len).unwrap()];
    aligned(qname, pos, flags, bases, vec![CigarOp::new(CigarOpType::Match, len)])
}

/// Each read the pair-HMM would score over `first..=last` of `reference`
/// placed at [`HAPLOTYPE_START`], fragment by fragment, by name.
fn placed_on(
    reference: &[u8],
    reads: &[TestRead],
    over: (u32, u32),
    overlaps: Overlaps,
) -> Vec<Vec<Placed>> {
    let mut placed = placed_with(reference, reads, over, overlaps, |r| {
        let (bases, _) = r.bases_and_quals().expect("bases");
        (r.start.as_u64(), r.end.as_u64(), bases, r.rec.qname().to_vec())
    });
    placed.sort_by(|a, b| a.first().map(|r| &r.3).cmp(&b.first().map(|r| &r.3)));
    placed
}

/// `f` of each read the pair-HMM would score over `first..=last` of
/// `reference` placed at [`HAPLOTYPE_START`], fragment by fragment.
fn placed_with<T>(
    reference: &[u8],
    reads: &[TestRead],
    over: (u32, u32),
    overlaps: Overlaps,
    f: impl Fn(&PlacedRead<'_>) -> T,
) -> Vec<Vec<T>> {
    placed_counted(reference, reads, over, overlaps, f).0
}

/// [`placed_with`], and the pairs it counted by outcome: the `Gapless` row
/// then the `Indel` row, each by [`PairOutcome::slot`].
fn placed_counted<T>(
    reference: &[u8],
    reads: &[TestRead],
    (first, last): (u32, u32),
    overlaps: Overlaps,
    f: impl Fn(&PlacedRead<'_>) -> T,
) -> (Vec<Vec<T>>, [[u64; PairOutcome::ALL.len()]; 2]) {
    let start = HAPLOTYPE_START;
    let seg = segment_at(u64::from(start), reference);
    let params = PileupMappingParams::default();
    let store = store_of(reads, &params);
    let end = start + u32::try_from(reference.len()).unwrap() - 1;
    let mut engine = PileupEngine::new(store.prepare_for_pileup().input, span(start, end));
    let mut placed = Vec::new();
    let mut counts = PairCounts::default();
    while let Some(col) = engine.pileups() {
        if col.pos().as_u64() == u64::from(first) {
            let spanning = col.records_overlapping(col.pos(), pos0(last));
            placed = spanning_reads(col.store(), spanning, &seg, overlaps, &NO_FOCUS, &mut counts)
                .iter()
                .map(|fragment| fragment.reads.iter().map(&f).collect())
                .collect();
        }
    }
    (placed, counts_of(&counts))
}

/// What seqair returns for the two mates `reads` on `reference`, placed at
/// [`HAPLOTYPE_START`].
fn registration_on(reference: &[u8], reads: &[TestRead]) -> MateRegistration {
    let store = store_of(reads, &PileupMappingParams::default());
    let end = HAPLOTYPE_START + u32::try_from(reference.len()).unwrap() - 1;
    let mut engine =
        PileupEngine::new(store.prepare_for_pileup().input, span(HAPLOTYPE_START, end));
    let col = engine.pileups().expect("a column");
    let mut mates: Vec<RecordIdx> = col.records_overlapping(col.pos(), pos0(end)).collect();
    mates.sort_unstable();
    assert_eq!(mates.len(), 2, "both mates on the reference");
    col.store().register_mate(mates[0], &RegistrationParams::default())
}

/// `counts` by row and slot, read off its `Debug`: the counts are private
/// to the cluster module.
fn counts_of(counts: &PairCounts) -> [[u64; PairOutcome::ALL.len()]; 2] {
    let numbers: Vec<u64> = format!("{counts:?}")
        .split(|c: char| !c.is_ascii_digit())
        .filter(|n| !n.is_empty())
        .map(|n| n.parse().expect("a count"))
        .collect();
    let row = |r: usize| std::array::from_fn(|i| numbers[r * PairOutcome::ALL.len() + i]);
    assert_eq!(numbers.len(), 2 * PairOutcome::ALL.len(), "{counts:?}");
    [row(0), row(1)]
}

/// `range` of `reference` as bases.
fn bases_of(reference: &[u8], range: Range<usize>) -> Vec<Base> {
    reference[range].iter().map(|&b| Base::from(b)).collect()
}

/// Both mates of a pair are one fragment. Where they overlap they are one
/// read, the forward mate's bases and then the reverse mate's past them; a
/// reverse mate ending inside the forward one ends the molecule there, the
/// forward mate's soft-clipped bases past it being adapter; apart, they are
/// two reads of the fragment; a read without a mate is its own fragment. A
/// forward mate whose bases past its mate's 5' end are aligned to the
/// genome reads through it: seqair refuses the pair as outward, and the
/// forward mate, which contains the reverse one, is the fragment.
#[test]
fn a_fragment_is_its_mates_joined_where_they_overlap() {
    let on = |qname: &[u8], pos: u32, len: u32, flags: u16| {
        mate_on(UNIQUE, qname, HAPLOTYPE_START + pos, len, flags)
    };
    let inside = [&UNIQUE[2..42], &ADAPTERS[0][..20]].concat();
    let clipped =
        vec![CigarOp::new(CigarOpType::Match, 40), CigarOp::new(CigarOpType::SoftClip, 20)];
    let reads = [
        on(b"right", 0, 40, 99),
        on(b"right", 15, 50, 147),
        aligned(b"inside", HAPLOTYPE_START + 2, 99, &inside, clipped),
        on(b"inside", 12, 30, 147),
        on(b"through", 2, 60, 99),
        on(b"through", 12, 30, 147),
        on(b"before", 15, 40, 83),
        on(b"before", 5, 40, 163),
        on(b"apart", 0, 15, 99),
        on(b"apart", 70, 20, 147),
        on(b"solo", 5, 20, 0),
    ];
    let over = (HAPLOTYPE_START + 10, HAPLOTYPE_START + 75);
    let seq = |range| bases_of(UNIQUE, range);
    assert_eq!(
        placed_on(UNIQUE, &reads, over, Overlaps::Join),
        [
            vec![
                (1000, 1014, seq(0..15), b"apart".to_vec()),
                (1070, 1089, seq(70..90), b"apart".to_vec())
            ],
            vec![(1005, 1054, seq(5..55), b"before".to_vec())],
            vec![(1002, 1041, seq(2..42), b"inside".to_vec())],
            vec![(1000, 1064, seq(0..65), b"right".to_vec())],
            vec![(1005, 1024, seq(5..25), b"solo".to_vec())],
            vec![(1002, 1061, seq(2..62), b"through".to_vec())],
        ]
    );
}

/// Under `--keep-overlapping-reads` both mates are scored whole, as the
/// columns count them.
#[test]
fn kept_overlaps_score_both_mates_whole() {
    let reads = [
        mate(b"right", HAPLOTYPE_START, 20, 99),
        mate(b"right", HAPLOTYPE_START + 10, 30, 147),
        mate(b"inside", HAPLOTYPE_START + 2, 40, 99),
        mate(b"inside", HAPLOTYPE_START + 12, 20, 147),
    ];
    let at = (HAPLOTYPE_START + 15, HAPLOTYPE_START + 15);
    let placed = placed_on(HAPLOTYPE_SEQ, &reads, at, Overlaps::ScoreBoth);
    assert_eq!(
        placed,
        [
            vec![
                (1002, 1041, seq(2..42), b"inside".to_vec()),
                (1012, 1031, seq(12..32), b"inside".to_vec())
            ],
            vec![
                (1000, 1019, seq(0..20), b"right".to_vec()),
                (1010, 1039, seq(10..40), b"right".to_vec())
            ],
        ]
    );
}

/// A pair is joined at the offset its sequences register at, not where the
/// aligner put the reverse mate: a reverse mate aligned three bases off,
/// clipped, still joins without a gap. Sequencing errors in the overlap
/// are tolerated (the better-quality base wins, neither when they are as
/// good), a reverse mate reaching past
/// the forward one on both sides adds only the bases after it (before it,
/// they would be adapter), and mates whose sequences never agree are not
/// joined: the one reaching further is scored.
#[test]
fn a_pair_is_joined_at_its_registered_offset() {
    let joined = |reads: &[TestRead]| {
        let at = (HAPLOTYPE_START + 15, HAPLOTYPE_START + 15);
        let mut placed = placed_on(UNIQUE, reads, at, Overlaps::Join);
        assert_eq!(placed.len(), 1, "one fragment");
        assert_eq!(placed[0].len(), 1, "one read");
        let (start, end, bases, _) = placed.remove(0).remove(0);
        (start, end, bases)
    };
    let seq = |range| bases_of(UNIQUE, range);
    let read_1 = || mate_on(UNIQUE, b"pair", HAPLOTYPE_START, 40, 99);
    let read_2 = || mate_on(UNIQUE, b"pair", HAPLOTYPE_START + 10, 50, 147);

    let misplaced = aligned(
        b"pair",
        HAPLOTYPE_START + 13,
        147,
        &UNIQUE[10..60],
        vec![CigarOp::new(CigarOpType::SoftClip, 2), CigarOp::new(CigarOpType::Match, 48)],
    );
    // The bases past read 1 sit where the reverse mate's alignment puts
    // them, one late.
    assert_eq!(joined(&[read_1(), misplaced]), (1000, 1060, seq(0..60)));

    let wrong = if seq(25..26) == [Base::A] { Base::C } else { Base::A };
    let erroneous = |qual: u8| read_2().with_qual(qual).with_base_at(15, wrong);
    let mut unknown = seq(0..60);
    unknown[25] = Base::Unknown;
    assert_eq!(joined(&[read_1(), erroneous(40)]), (1000, 1059, unknown), "as good: neither");
    assert_eq!(joined(&[read_1(), erroneous(20)]), (1000, 1059, seq(0..60)), "worse: read 1's");
    let mut wrong_on_2 = seq(0..60);
    wrong_on_2[25] = wrong;
    assert_eq!(
        joined(&[read_1().with_qual(20), erroneous(40)]),
        (1000, 1059, wrong_on_2),
        "better: read 2's"
    );

    let inner = mate_on(UNIQUE, b"pair", HAPLOTYPE_START + 10, 30, 99);
    let outer = mate_on(UNIQUE, b"pair", HAPLOTYPE_START, 60, 147);
    assert_eq!(joined(&[inner, outer]), (1010, 1059, seq(10..60)));

    let mut stranger = read_2();
    stranger.bases = vec![Base::A; 50];
    assert_eq!(joined(&[read_1(), stranger]), (1010, 1059, vec![Base::A; 50]));
}

/// A joined read's qualities: each mate's own where it alone reads a base,
/// and [`joined_base`] where both do: an agreeing Q40 pair at Q40, an
/// agreeing Q20 pair at the agreed-error bound Q38, and a Q40 base against
/// a Q20 one at Q20.
#[test]
fn a_joined_reads_overlap_qualities_combine_both_mates() {
    let read_1 = |qual: u8| mate_on(UNIQUE, b"pair", HAPLOTYPE_START, 40, 99).with_qual(qual);
    let read_2 = |qual: u8| mate_on(UNIQUE, b"pair", HAPLOTYPE_START + 10, 50, 147).with_qual(qual);
    let quals = |reads: &[TestRead]| {
        let at = (HAPLOTYPE_START + 15, HAPLOTYPE_START + 15);
        let placed = placed_with(UNIQUE, reads, at, Overlaps::Join, |r| {
            let (_, quals) = r.bases_and_quals().expect("bases");
            quals.iter().map(|q| q.as_byte()).collect::<Vec<u8>>()
        });
        assert_eq!(placed.len(), 1);
        assert_eq!(placed[0].len(), 1, "joined");
        placed[0][0].clone()
    };
    let expected = |first: u8, overlap: u8, last: u8| {
        [vec![first; 10], vec![overlap; 30], vec![last; 20]].concat()
    };
    assert_eq!(quals(&[read_1(40), read_2(40)]), expected(40, 40, 40));
    assert_eq!(quals(&[read_1(20), read_2(20)]), expected(20, 38, 20));
    let wrong = if UNIQUE[25] == b'A' { Base::C } else { Base::A };
    let mut disagreeing = expected(40, 40, 20);
    disagreeing[25] = 20;
    assert_eq!(quals(&[read_1(40), read_2(20).with_base_at(15, wrong)]), disagreeing);
}

/// Worked cases of [`joined_base`].
#[test]
fn a_joined_base_combines_two_readings() {
    use Base::{A, C, Unknown};
    let q = BaseQuality::from_byte;
    let joined = |a: (Base, u8), b: (Base, u8)| {
        let (base, qual) = joined_base((a.0, q(a.1)), (b.0, q(b.1)));
        (base, qual.as_byte())
    };
    assert_eq!(joined((A, 40), (A, 40)), (A, 40));
    assert_eq!(joined((A, 20), (A, 20)), (A, 38));
    assert_eq!(joined((A, 12), (A, 2)), (A, 19));
    assert_eq!(joined((A, 40), (C, 20)), (A, 20));
    assert_eq!(joined((A, 30), (C, 30)), (Unknown, 30));
    assert_eq!(joined((Unknown, 40), (C, 12)), (C, 12));
    assert_eq!(joined((A, 200), (A, 30)), (A, 93), "capped at SAM's highest");
    let missing = joined_base((A, BaseQuality::UNAVAILABLE), (A, q(20)));
    assert_eq!(missing, (A, q(38)), "a missing quality counts as Q20");
}

/// A base A, C, G or T.
#[hegel::composite]
fn called(tc: &hegel::TestCase) -> Base {
    use hegel::generators as gs;
    tc.draw(gs::sampled_from([Base::A, Base::C, Base::G, Base::T].as_slice()))
}

/// A quality SAM can store.
#[hegel::composite]
fn quality(tc: &hegel::TestCase) -> BaseQuality {
    BaseQuality::from_byte(tc.draw(hegel::generators::integers::<u8>().max_value(93)))
}

/// Any quality byte a BAM record holds: a missing one (`0xff`) and bytes
/// above Q93 included.
#[hegel::composite]
fn stored_quality(tc: &hegel::TestCase) -> BaseQuality {
    BaseQuality::from_byte(tc.draw(hegel::generators::integers::<u8>()))
}

/// A mate's base and quality as BAM stores them, an `N` included.
#[hegel::composite]
fn reading(tc: &hegel::TestCase) -> (Base, BaseQuality) {
    let base =
        if tc.draw(hegel::generators::booleans()) { Base::Unknown } else { tc.draw(called()) };
    (base, tc.draw(stored_quality()))
}

/// The quality [`joined_base`] reads a stored byte as: a missing one at
/// [`pair_hmm::MISSING_QUAL`], every other capped at Q93.
fn as_joined(quality: BaseQuality) -> u8 {
    quality.get().map_or(pair_hmm::MISSING_QUAL.as_byte(), |q| q.min(93))
}

/// Agreeing mates score `min(q_hi + q_lo + 5, max(q_hi, 38))`, as
/// [`joined_base`] documents, over every stored quality.
#[hegel::test]
fn agreeing_mates_score_their_documented_quality(tc: hegel::TestCase) {
    let (base, a, b) = (tc.draw(called()), tc.draw(stored_quality()), tc.draw(stored_quality()));
    let (hi, lo) = (as_joined(a).max(as_joined(b)), as_joined(a).min(as_joined(b)));
    let expected = (u16::from(hi) + u16::from(lo) + 5).min(u16::from(hi.max(38))).min(93);
    let (joined, qual) = joined_base((base, a), (base, b));
    assert_eq!((joined, u16::from(qual.as_byte())), (base, expected));
}

/// Disagreeing mates of different qualities score the better mate's base at
/// `q_hi - q_lo`, as [`joined_base`] documents; at equal ones, no base.
#[hegel::test]
fn disagreeing_mates_score_the_odds_between_them(tc: hegel::TestCase) {
    let first = tc.draw(called());
    let others: Vec<Base> =
        [Base::A, Base::C, Base::G, Base::T].into_iter().filter(|&b| b != first).collect();
    let second = tc.draw(hegel::generators::sampled_from(others.as_slice()));
    let (a, b) = ((first, tc.draw(stored_quality())), (second, tc.draw(stored_quality())));
    let (joined, qual) = joined_base(a, b);
    let (qa, qb) = (as_joined(a.1), as_joined(b.1));
    match qa.cmp(&qb) {
        std::cmp::Ordering::Greater => assert_eq!((joined, qual.as_byte()), (first, qa - qb)),
        std::cmp::Ordering::Less => assert_eq!((joined, qual.as_byte()), (second, qb - qa)),
        std::cmp::Ordering::Equal => assert_eq!(joined, Base::Unknown),
    }
}

/// Beside an unknown base, the other mate's base at the quality it is
/// scored at, whatever byte either stores.
#[hegel::test]
fn an_unknown_base_leaves_the_other_mates_stored_reading(tc: hegel::TestCase) {
    let unknown = (Base::Unknown, tc.draw(stored_quality()));
    let (base, quality) = (tc.draw(called()), tc.draw(stored_quality()));
    let (joined, qual) = joined_base(unknown, (base, quality));
    assert_eq!((joined, qual.as_byte()), (base, as_joined(quality)));
}

/// A missing quality is a Q20 one, on either side and with any base.
#[hegel::test]
fn a_missing_quality_joins_as_q20(tc: hegel::TestCase) {
    let (base, other) = (tc.draw(reading()), tc.draw(reading()));
    assert_eq!(
        joined_base((base.0, BaseQuality::UNAVAILABLE), other),
        joined_base((base.0, pair_hmm::MISSING_QUAL), other)
    );
}

/// Which mate is which does not matter.
#[hegel::test]
fn a_joined_base_is_symmetric(tc: hegel::TestCase) {
    let (a, b) = (tc.draw(reading()), tc.draw(reading()));
    assert_eq!(joined_base(a, b), joined_base(b, a));
}

/// Mates whose overlap lies inside a homopolymer, with unique sequence
/// outside it on both sides, are not joined: the overlap cannot tell the
/// tract's length, so the mate reaching further is scored alone.
#[test]
fn a_pair_overlapping_inside_a_homopolymer_is_not_joined() {
    let reference = [&UNIQUE[..30], &[b'A'; 20], &UNIQUE[30..80]].concat();
    let reads = [
        mate_on(&reference, b"pair", HAPLOTYPE_START, 46, 99),
        mate_on(&reference, b"pair", HAPLOTYPE_START + 33, 50, 147),
    ];
    let over = (HAPLOTYPE_START + 10, HAPLOTYPE_START + 60);
    assert_eq!(
        placed_on(&reference, &reads, over, Overlaps::Join),
        [vec![(1033, 1082, bases_of(&reference, 33..83), b"pair".to_vec())]]
    );
}

/// Mates overlapping inside an `AC` tract, read 1 spanning it and read 2
/// starting in it and reaching further: the overlap cannot be registered.
/// Read 1, which covers the cluster's focus (the tract), stands for the
/// fragment; read 2 would tell no tract length from another.
#[test]
fn of_mates_overlapping_in_a_tract_the_one_spanning_it_is_scored() {
    let reference = [&UNIQUE[..30], &b"AC".repeat(20), &UNIQUE[30..110]].concat();
    let reads = [
        mate_on(&reference, b"pair", HAPLOTYPE_START, 73, 99),
        mate_on(&reference, b"pair", HAPLOTYPE_START + 40, 80, 147),
    ];
    assert_eq!(registration_on(&reference, &reads), MateRegistration::Ambiguous);
    let tract = pos0(HAPLOTYPE_START + 29)..=pos0(HAPLOTYPE_START + 70);
    let start = HAPLOTYPE_START;
    let seg = segment_at(u64::from(start), &reference);
    let params = PileupMappingParams::default();
    let store = store_of(&reads, &params);
    let end = start + u32::try_from(reference.len()).unwrap() - 1;
    let mut engine = PileupEngine::new(store.prepare_for_pileup().input, span(start, end));
    let col = engine.pileups().expect("a column");
    let spanning = col.records_overlapping(col.pos(), pos0(end));
    let mut counts = PairCounts::default();
    let scored: Vec<Vec<(u64, u64)>> =
        spanning_reads(col.store(), spanning, &seg, Overlaps::Join, &tract, &mut counts)
            .iter()
            .map(|f| f.reads.iter().map(|r| (r.start.as_u64(), r.end.as_u64())).collect())
            .collect();
    assert_eq!(scored, [vec![(1000, 1072)]]);
    let further = spanning_reads(
        col.store(),
        col.records_overlapping(col.pos(), pos0(end)),
        &seg,
        Overlaps::Join,
        &NO_FOCUS,
        &mut counts,
    );
    let further: Vec<(u64, u64)> = further
        .iter()
        .flat_map(|f| f.reads.iter().map(|r| (r.start.as_u64(), r.end.as_u64())))
        .collect();
    assert_eq!(further, [(1040, 1119)], "without a focus the mate reaching further");
}

/// Every pair outcome is counted in its own slot.
#[test]
fn every_pair_outcome_has_its_slot() {
    for (i, outcome) in PairOutcome::ALL.into_iter().enumerate() {
        assert_eq!(outcome.slot(), i, "{outcome:?}");
    }
}

/// Mates not joined that end at the same base: the first of them, which
/// starts earlier and has more bases, is the one scored.
#[test]
fn of_mates_ending_together_the_earlier_is_scored() {
    let reference = [&UNIQUE[..30], &[b'A'; 20], &UNIQUE[30..80]].concat();
    let reads = [
        mate_on(&reference, b"pair", HAPLOTYPE_START, 50, 99),
        mate_on(&reference, b"pair", HAPLOTYPE_START + 33, 17, 147),
    ];
    let over = (HAPLOTYPE_START + 35, HAPLOTYPE_START + 35);
    assert_eq!(
        placed_on(&reference, &reads, over, Overlaps::Join),
        [vec![(1000, 1049, bases_of(&reference, 0..50), b"pair".to_vec())]]
    );
}

/// Mates that only touch end to end share no base, so both are scored when
/// they are not joined.
#[test]
fn mates_touching_end_to_end_are_two_reads() {
    let mut clipped = mate_on(UNIQUE, b"pair", HAPLOTYPE_START, 40, 99);
    clipped.cigar.push(CigarOp::new(CigarOpType::HardClip, 5));
    let reads = [clipped, mate_on(UNIQUE, b"pair", HAPLOTYPE_START + 40, 40, 147)];
    let over = (HAPLOTYPE_START + 39, HAPLOTYPE_START + 40);
    let placed = placed_with(UNIQUE, &reads, over, Overlaps::Join, |r| {
        (r.start.as_u64(), r.end.as_u64(), r.joined.is_some())
    });
    assert_eq!(placed, [vec![(1000, 1039, false), (1040, 1079, false)]]);
}

/// The molecule has `A×17` where the reference has `A×15`; read 1 ends in
/// the run after eleven `A`s and read 2 starts in it with twelve, both
/// aligned without a gap. Their true overlap is six bases; any longer one
/// is as consistent. A join would spell the run at whatever length its
/// shift gives, `A×13` at the aligner's: a deletion from an insertion. The
/// pair is not joined, and read 2, reaching further, is scored alone.
#[test]
fn mates_ending_in_a_run_do_not_spell_an_indel_the_molecule_lacks() {
    let run = 30;
    let reference = [&UNIQUE[..run], &[b'A'; 15], &UNIQUE[run..run + 60]].concat();
    let read_1 = [&UNIQUE[run - 30..run], &[b'A'; 11][..]].concat();
    let read_2 = [&[b'A'; 12][..], &UNIQUE[run..run + 30]].concat();
    let start = |i: usize| HAPLOTYPE_START + u32::try_from(i).unwrap();
    let gapless = |len: usize| vec![CigarOp::new(CigarOpType::Match, u32::try_from(len).unwrap())];
    let reads = [
        aligned(b"pair", start(0), 99, &read_1, gapless(read_1.len())),
        aligned(b"pair", start(run + 3), 147, &read_2, gapless(read_2.len())),
    ];
    let over = (start(run), start(run + 15));
    let placed = placed_on(&reference, &reads, over, Overlaps::Join);
    let read_2_bases: Vec<Base> = read_2.iter().map(|&b| Base::from(b)).collect();
    let last = u64::from(start(run + 3 + read_2.len() - 1));
    assert_eq!(placed, [vec![(u64::from(start(run + 3)), last, read_2_bases, b"pair".to_vec())]]);
}

/// The reference's tract `A×10` and a molecule with `A×12`; both mates span
/// the tract and its unique flanks and carry the insertion in their CIGARs.
/// The overlap reaches unique sequence, so the pair registers, is joined
/// into one read of the molecule, and that read supports the insertion.
#[test]
fn a_pair_spanning_an_insertion_in_a_run_is_joined_and_supports_it() {
    let run = 40;
    let reference = [&UNIQUE[..run], &[b'A'; 10], &UNIQUE[run..100]].concat();
    let molecule = [&UNIQUE[..run], &[b'A'; 12], &UNIQUE[run..100]].concat();
    let cigar = |before: u32, after: u32| {
        vec![
            CigarOp::new(CigarOpType::Match, before),
            CigarOp::new(CigarOpType::Insertion, 2),
            CigarOp::new(CigarOpType::Match, after),
        ]
    };
    let anchor = HAPLOTYPE_START + u32::try_from(run).unwrap() - 1;
    // The insertion is placed before the run, as aligners left-align it.
    let reads: Vec<TestRead> = (0..4u32)
        .flat_map(|i| {
            let name = format!("pair{i}");
            let (f, r) = (usize::try_from(5 + i).unwrap(), usize::try_from(25 + i).unwrap());
            let run_at = u32::try_from(run).unwrap();
            [
                aligned(name.as_bytes(), HAPLOTYPE_START + 5 + i, 99, &molecule[f..f + 70], {
                    cigar(run_at - 5 - i, 70 - 2 - (run_at - 5 - i))
                }),
                aligned(name.as_bytes(), HAPLOTYPE_START + 25 + i, 147, &molecule[r..r + 70], {
                    cigar(run_at - 25 - i, 70 - 2 - (run_at - 25 - i))
                }),
            ]
        })
        .collect();
    let over = (anchor, anchor);
    let placed = placed_on(&reference, &reads, over, Overlaps::Join);
    assert_eq!(placed.len(), 4);
    for (i, fragment) in placed.iter().enumerate() {
        let from = 5 + i;
        assert_eq!(
            fragment,
            &[(
                u64::from(HAPLOTYPE_START) + u64::try_from(from).unwrap(),
                u64::from(HAPLOTYPE_START) + u64::try_from(from + 90 - 2 - 1).unwrap(),
                bases_of(&molecule, from..from + 90),
                format!("pair{i}").into_bytes(),
            )]
        );
    }

    let inserted = IndelAllele::Insertion([Base::A, Base::A].into_iter().collect());
    let events = [Event { anchor: pos0(anchor), allele: inserted.into() }].into_iter().collect();
    let scores = scores_on(&reference, &reads, events, (anchor, anchor)).expect("scores");
    assert_eq!(scores.reads().len(), 4, "one row per pair");
    let event = pair_hmm::EventIdx::new(0).unwrap();
    assert_eq!(scores.verdict().copies_of(event), 2, "{:?}", scores.verdict());
}

/// A pair whose fragment is shorter than its reads: each read runs past the
/// other's 5' end into the adapter, which the aligner soft-clips. The joined
/// read is the fragment and no adapter base.
#[test]
fn a_read_through_pair_scores_no_adapter_base() {
    let (from, len) = (60, 30);
    let fragment = &UNIQUE[from..from + len];
    let forward = [fragment, b"AGATCGGAAG"].concat();
    let reverse = [b"CTTCCGATCT", fragment].concat();
    let pos = HAPLOTYPE_START + u32::try_from(from).unwrap();
    let ops = |ops: &[(CigarOpType, u32)]| ops.iter().map(|&(op, n)| CigarOp::new(op, n)).collect();
    let reads = [
        aligned(
            b"pair",
            pos,
            99,
            &forward,
            ops(&[(CigarOpType::Match, 30), (CigarOpType::SoftClip, 10)]),
        ),
        aligned(
            b"pair",
            pos,
            147,
            &reverse,
            ops(&[(CigarOpType::SoftClip, 10), (CigarOpType::Match, 30)]),
        ),
    ];
    let over = (pos + 5, pos + 10);
    assert_eq!(
        placed_on(UNIQUE, &reads, over, Overlaps::Join),
        [vec![(
            u64::from(pos),
            u64::from(pos) + 29,
            bases_of(UNIQUE, from..from + len),
            b"pair".to_vec()
        )]]
    );
}

/// A pair whose overlap the segment cannot place: each mate's clips run off
/// the segment, so each is scored on its aligned bases alone, and the
/// template bases they share are in the clips. Joined, the read would have
/// a gap; the mate reaching further is scored instead.
#[test]
fn a_pair_the_segment_cannot_join_is_its_further_mate() {
    let segment = &UNIQUE[50..150];
    let start = HAPLOTYPE_START + 50;
    let ops = |ops: &[(CigarOpType, u32)]| ops.iter().map(|&(op, n)| CigarOp::new(op, n)).collect();
    use CigarOpType::{Match, SoftClip};
    let reads = [
        aligned(
            b"pair",
            start + 2,
            99,
            &UNIQUE[47..92],
            ops(&[(SoftClip, 5), (Match, 20), (SoftClip, 20)]),
        ),
        aligned(
            b"pair",
            start + 70,
            147,
            &UNIQUE[70..155],
            ops(&[(SoftClip, 50), (Match, 20), (SoftClip, 15)]),
        ),
    ];
    let seg = segment_at(u64::from(start), segment);
    let params = PileupMappingParams::default();
    let store = store_of(&reads, &params);
    let end = start + u32::try_from(segment.len()).unwrap() - 1;
    let mut engine = PileupEngine::new(store.prepare_for_pileup().input, span(start, end));
    let mut placed = Vec::new();
    while let Some(col) = engine.pileups() {
        if col.pos().as_u64() == u64::from(start + 10) {
            let spanning = col.records_overlapping(col.pos(), pos0(start + 80));
            let counts = &mut PairCounts::default();
            placed = spanning_reads(col.store(), spanning, &seg, Overlaps::Join, &NO_FOCUS, counts)
                .iter()
                .flat_map(|fragment| fragment.reads.iter())
                .map(|r| (r.start.as_u64(), r.end.as_u64(), r.bases.clone(), r.joined.is_some()))
                .collect();
        }
    }
    assert_eq!(placed, [(1120, 1139, 50..70, false)]);
}

/// The joined read `reads` make over `at` of [`UNIQUE`], placed on the
/// window from [`HAPLOTYPE_START`].
fn joined_read(reads: &[TestRead], at: u32) -> HaplotypeRead {
    let at = (HAPLOTYPE_START + at, HAPLOTYPE_START + at);
    let placed = placed_with(UNIQUE, reads, at, Overlaps::Join, |r| {
        (r.joined.is_some(), r.haplotype_read(pos0(HAPLOTYPE_START)))
    });
    assert_eq!(placed.len(), 1, "one fragment");
    let [(joined, read)] = placed[0].as_slice() else { panic!("one read: {placed:?}") };
    assert!(joined, "joined");
    read.clone().expect("a haplotype read")
}

/// Every window index of `read` against [`UNIQUE`]: the reference's base
/// where the molecule has it, nothing where it lacks it (`gap`) or past
/// `last`.
fn assert_placed(read: &HaplotypeRead, gap: Range<usize>, last: usize) {
    for (q, &base) in UNIQUE.iter().enumerate().take(last + 10) {
        let expected = (q <= last && !gap.contains(&q)).then(|| Base::from(base));
        assert_eq!(read.base_at(i64::try_from(q).unwrap()), expected, "window index {q}");
    }
}

/// `ops` as CIGAR operations.
fn cigar_of(ops: &[(CigarOpType, u32)]) -> Vec<CigarOp> {
    ops.iter().map(|&(op, n)| CigarOp::new(op, n)).collect()
}

/// The molecule lacks three bases that both mates' CIGARs delete, inside
/// their overlap. Each base of the joined read sits where its mate's
/// alignment puts it, so the CpG profile reads the base the genome has
/// there on both sides of the deletion.
#[test]
fn a_joined_reads_bases_are_placed_by_their_mates_alignments() {
    let molecule = [&UNIQUE[..40], &UNIQUE[43..110]].concat();
    use CigarOpType::{Deletion, Match};
    let reads = [
        aligned(
            b"pair",
            HAPLOTYPE_START,
            99,
            &molecule[..60],
            cigar_of(&[(Match, 40), (Deletion, 3), (Match, 20)]),
        ),
        aligned(
            b"pair",
            HAPLOTYPE_START + 30,
            147,
            &molecule[30..100],
            cigar_of(&[(Match, 10), (Deletion, 3), (Match, 60)]),
        ),
    ];
    assert_placed(&joined_read(&reads, 35), 40..43, 102);
}

/// The molecule's indel lies in the joined read's tail, the bases only the
/// reverse mate reads: a one-base deletion, then a four-base insertion.
/// The tail's bases before the indel sit where the reverse mate aligns
/// them, not counted back from its last base.
#[test]
fn an_indel_in_a_joined_reads_tail_moves_none_of_its_bases() {
    use CigarOpType::{Deletion, Insertion, Match};
    let forward = || mate_on(UNIQUE, b"pair", HAPLOTYPE_START, 50, 163);

    let deleted = [&UNIQUE[..60], &UNIQUE[61..]].concat();
    let reverse = aligned(
        b"pair",
        HAPLOTYPE_START + 18,
        83,
        &deleted[18..88],
        cigar_of(&[(Match, 42), (Deletion, 1), (Match, 28)]),
    );
    assert_placed(&joined_read(&[forward(), reverse], 30), 60..61, 88);

    let inserted = [&UNIQUE[..65], b"TTGA".as_slice(), &UNIQUE[65..]].concat();
    let reverse = aligned(
        b"pair",
        HAPLOTYPE_START + 18,
        83,
        &inserted[18..88],
        cigar_of(&[(Match, 47), (Insertion, 4), (Match, 19)]),
    );
    assert_placed(&joined_read(&[forward(), reverse], 30), 0..0, 83);
}

/// A pair is one row of the scores, named by its qname, at the lower of its
/// mates' MAPQ.
#[test]
fn a_pair_is_one_row_at_its_lower_mapq() {
    let reads: Vec<TestRead> = (0..4)
        .flat_map(|i| {
            let name = format!("pair{i}");
            [
                haplotype_read(name.as_bytes(), HAPLOTYPE_START + i, 40, 99).with_mapq(60),
                haplotype_read(name.as_bytes(), HAPLOTYPE_START + 12 + i, 45, 147).with_mapq(30),
            ]
        })
        .collect();
    let scores = deletion_scores(&reads, WindowMask::default()).expect("scores");
    assert_eq!(scores.reads().len(), 4);
    let mut ids: Vec<_> = scores.reads().iter().map(|r| r.fragment).collect();
    ids.sort_unstable();
    let mut expected: Vec<_> = (0..4).map(|i| fragment_of(format!("pair{i}").as_bytes())).collect();
    expected.sort_unstable();
    assert_eq!(ids, expected);
    assert!(scores.reads().iter().all(|r| r.mapq == MappingQuality::from_byte(30)));
}

/// Three OT reads insert `TG` and three OB reads insert `CA`: one methylated
/// CpG, counted as one `CG` allele and called as such.
#[test]
fn an_inserted_cpg_is_one_allele_across_the_strands() {
    const REVERSE: u16 = 0x10;
    let mut reads: Vec<TestRead> =
        (0..3).map(|i| inserting_read(format!("ot{i}").as_bytes(), 0, b"TG")).collect();
    reads.extend((0..3).map(|i| inserting_read(format!("ob{i}").as_bytes(), REVERSE, b"CA")));
    reads.extend(
        (0..4).map(|i| haplotype_read(format!("ref{i}").as_bytes(), HAPLOTYPE_START + 5, 50, 16)),
    );
    let scoring = PileupMappingParams { engine: Engine::PairHmm, ..default() };
    let pm = haplotype_column(&reads, &scoring, HAPLOTYPE_ANCHOR);
    let data = pm.indel_data.as_deref().expect("an insertion column");
    let cg = IndelAllele::Insertion([Base::C, Base::G].into_iter().collect());
    let counted: Vec<_> = data.counts.alleles.iter().map(|a| (a.allele.clone(), a.total)).collect();
    assert_eq!(counted, [(cg.clone(), 6)]);
    let scores = &data.scored.as_ref().expect("scores").scores;
    assert_eq!(scores.cluster().events().len(), 1);
    assert_eq!(scores.cluster().events()[0].allele, cg.into());
}

/// `events` scored over `reads` on `reference` that overlap `first..=last`,
/// placed at [`HAPLOTYPE_START`], unmasked.
fn scores_on(
    reference: &[u8],
    reads: &[TestRead],
    events: SmallVec<Event, MAX_EVENTS>,
    (first, last): (u32, u32),
) -> Option<HaplotypeScores> {
    let seg = segment_at(u64::from(HAPLOTYPE_START), reference);
    let params = PileupMappingParams { engine: Engine::PairHmm, ..default() };
    let store = store_of(reads, &params);
    let end = HAPLOTYPE_START + u32::try_from(reference.len()).unwrap() - 1;
    let mut engine =
        PileupEngine::new(store.prepare_for_pileup().input, span(HAPLOTYPE_START, end));
    while let Some(col) = engine.pileups() {
        let here = col.pos();
        if here.as_u64() == u64::from(first) {
            let spanning = col.records_overlapping(here, pos0(last));
            let scratch = &mut HaplotypeScratch::default();
            let mask = WindowMask::default();
            let context = ClusterContext {
                store: col.store(),
                segment: &seg,
                params: &params,
                mask,
                rows: RefCell::default(),
            };
            return haplotype_scores(&context, spanning, events, scratch);
        }
    }
    None
}

/// A base of a molecule as a read sees it: the reference position it
/// aligns to, `None` inside an insertion.
type Aligned = (Option<u32>, u8);

/// The CIGAR an aligner that spells the indel writes for `bases`, from the
/// position of its first aligned base; an insertion at either end is
/// soft-clipped.
fn spelled(bases: &[Aligned]) -> (u32, Vec<CigarOp>) {
    let mut ops: Vec<(CigarOpType, u32)> = Vec::new();
    let mut last: Option<u32> = None;
    for &(pos, _) in bases {
        let op = match (pos, last) {
            (None, _) => CigarOpType::Insertion,
            (Some(pos), Some(last)) if pos > last + 1 => {
                ops.push((CigarOpType::Deletion, pos - last - 1));
                CigarOpType::Match
            }
            (Some(_), _) => CigarOpType::Match,
        };
        last = pos.or(last);
        match ops.last_mut() {
            Some((kind, n)) if *kind == op => *n += 1,
            _ => ops.push((op, 1)),
        }
    }
    for end in [0, ops.len() - 1] {
        if ops[end].0 == CigarOpType::Insertion {
            ops[end].0 = CigarOpType::SoftClip;
        }
    }
    let first = bases.iter().find_map(|&(pos, _)| pos).expect("an aligned base");
    (first, ops.into_iter().map(|(op, n)| CigarOp::new(op, n)).collect())
}

/// The reference position `cigar` aligns each base of a read at `pos` to,
/// `None` for an inserted or clipped base.
fn positions_of(pos: u32, cigar: &[CigarOp]) -> Vec<Option<u32>> {
    let mut rpos = pos;
    let mut positions = Vec::new();
    for op in cigar {
        let n = op.len();
        match op.op_type() {
            CigarOpType::Match => {
                positions.extend((rpos..rpos + n).map(Some));
                rpos += n;
            }
            CigarOpType::Deletion => rpos += n,
            _ => positions.extend((0..n).map(|_| None)),
        }
    }
    positions
}

/// A pair cut from a molecule carrying an indel of up to `longest` bases
/// (at most 40), read through into adapter when the molecule is shorter
/// than a read, each mate aligned with the indel spelled or gapless as an
/// aligner might.
#[derive(Debug)]
struct IndelPair {
    reads: [TestRead; 2],
    reference: Vec<u8>,
    /// Each base of the molecule with the reference position it has there,
    /// `None` inside an insertion.
    molecule: Vec<Aligned>,
    /// By reference position, the molecule bases the mates' alignments put
    /// there.
    aligned_at: Vec<Vec<usize>>,
    /// A cluster over both mates.
    over: (u32, u32),
    /// The qualities of the molecule bases the forward mate reads, from the
    /// first, and the reverse mate's, to the last.
    forward_quals: Vec<BaseQuality>,
    reverse_quals: Vec<BaseQuality>,
}

/// A joined read: its bases, qualities, and the read the kernel gets.
type JoinedRead = (Vec<Base>, Vec<BaseQuality>, HaplotypeRead);

impl IndelPair {
    /// The joined read, if the pair is joined: an indel on a random
    /// reference may sit in a repeat, where the pair is not registered.
    fn joined(&self) -> Option<JoinedRead> {
        let placed = placed_with(&self.reference, &self.reads, self.over, Overlaps::Join, |r| {
            r.joined.is_some().then(|| {
                let read = r.haplotype_read(pos0(HAPLOTYPE_START)).expect("a haplotype read");
                let (bases, quals) = r.bases_and_quals().expect("bases");
                (bases, quals, read)
            })
        });
        placed.into_iter().flatten().flatten().next()
    }

    /// The molecule as the joined read should score it: [`joined_molecule`]
    /// of the mates' readings.
    fn molecule_joined(&self) -> (Vec<Base>, Vec<BaseQuality>) {
        let bases = self.molecule_bases();
        let reverse_from = bases.len() - self.reverse_quals.len();
        let forward: Vec<_> =
            bases.iter().copied().zip(self.forward_quals.iter().copied()).collect();
        let reverse: Vec<_> =
            bases[reverse_from..].iter().copied().zip(self.reverse_quals.iter().copied()).collect();
        joined_molecule(bases.len(), &forward, &reverse)
    }

    fn molecule_bases(&self) -> Vec<Base> {
        self.molecule.iter().map(|&(_, b)| Base::from(b)).collect()
    }
}

#[hegel::composite]
fn indel_pair(tc: &hegel::TestCase, longest: usize) -> IndelPair {
    use hegel::generators as gs;
    const LEN: usize = 520;
    const ADAPTER: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTAGATCGGAAGAGCACACGTCTGAACTCCAGTCACAGATCGGAAGAGCGTCGTGTAGGGA";
    let base = || gs::sampled_from(b"ACGT".as_slice());
    let mut reference: Vec<u8> = (0..LEN).map(|_| tc.draw(base())).collect();
    let anchor = tc.draw(gs::integers::<usize>().min_value(220).max_value(300));
    let run = tc.draw(gs::integers::<usize>().min_value(0).max_value(14));
    let run_base = tc.draw(base());
    for slot in reference.iter_mut().skip(anchor + 1).take(run) {
        *slot = run_base;
    }
    let length = tc.draw(gs::integers::<usize>().min_value(1).max_value(longest));
    let inserting = tc.draw(gs::booleans());
    let inserted: Vec<u8> =
        (0..length).map(|_| if run > 0 { run_base } else { tc.draw(base()) }).collect();

    // The molecule's haplotype, each base with its reference position.
    let mut haplotype: Vec<Aligned> = Vec::with_capacity(LEN + length);
    let mut pos = 0;
    while pos < LEN {
        haplotype.push((Some(u32::try_from(pos).unwrap()), reference[pos]));
        if pos == anchor {
            if inserting {
                haplotype.extend(inserted.iter().map(|&b| (None, b)));
            } else {
                pos += length;
            }
        }
        pos += 1;
    }
    // Every read, and so the molecule, has a base outside the insertion.
    let shortest = (length + 1).max(30);
    let from = tc.draw(gs::integers::<usize>().min_value(160).max_value(280));
    let molecule_len = tc.draw(gs::integers::<usize>().min_value(shortest).max_value(200));
    let molecule = &haplotype[from..from + molecule_len];
    let forward_len = tc.draw(gs::integers::<usize>().min_value(shortest).max_value(150));
    let reverse_len = tc.draw(gs::integers::<usize>().min_value(shortest).max_value(150));
    let genome = |pos: u32| HAPLOTYPE_START + pos;

    // Each mate's part of the molecule, then its alignment: the indel
    // spelled, or gapless from the forward mate's start or to the reverse
    // mate's end; adapter past a mate's 5'-end soft-clipped.
    let forward_part = &molecule[..forward_len.min(molecule_len)];
    let reverse_part = &molecule[molecule_len - reverse_len.min(molecule_len)..];
    let adapter = |len: usize, part: usize| &ADAPTER[..len.saturating_sub(part)];
    let gapless = |part: &[Aligned], from_end: bool| -> (u32, Vec<CigarOp>) {
        let n = u32::try_from(part.len()).unwrap();
        let pos = if from_end {
            let (i, end) =
                part.iter().enumerate().rev().find_map(|(i, &(p, _))| Some((i, p?))).unwrap();
            end + u32::try_from(part.len() - 1 - i).unwrap() + 1 - n
        } else {
            let (i, start) =
                part.iter().enumerate().find_map(|(i, &(p, _))| Some((i, p?))).unwrap();
            start - u32::try_from(i).unwrap()
        };
        (pos, vec![CigarOp::new(CigarOpType::Match, n)])
    };
    let clip = |n: usize| CigarOp::new(CigarOpType::SoftClip, u32::try_from(n).unwrap());
    let with_clip = |mut ops: Vec<CigarOp>, n: usize, at_end: bool| {
        if n == 0 {
            return ops;
        }
        let edge = if at_end { ops.len() - 1 } else { 0 };
        if ops[edge].op_type() == CigarOpType::SoftClip {
            ops[edge] = clip(n + usize::try_from(ops[edge].len()).unwrap());
        } else if at_end {
            ops.push(clip(n));
        } else {
            ops.insert(0, clip(n));
        }
        ops
    };
    let (forward_pos, forward_ops) =
        if tc.draw(gs::booleans()) { spelled(forward_part) } else { gapless(forward_part, false) };
    let (reverse_pos, reverse_ops) =
        if tc.draw(gs::booleans()) { spelled(reverse_part) } else { gapless(reverse_part, true) };
    let forward_adapter = adapter(forward_len, forward_part.len());
    let reverse_adapter = adapter(reverse_len, reverse_part.len());
    let bases = |part: &[Aligned]| part.iter().map(|&(_, b)| b).collect::<Vec<u8>>();
    let first_flags = tc.draw(gs::booleans());
    let (forward_flags, reverse_flags) = if first_flags { (99, 147) } else { (163, 83) };
    let forward_cigar = with_clip(forward_ops, forward_adapter.len(), true);
    let reverse_cigar = with_clip(reverse_ops, reverse_adapter.len(), false);
    // Any stored quality on each base, or none on a whole read.
    let quals = |len: usize| -> Vec<u8> {
        if tc.draw(gs::integers::<u8>().max_value(7)) == 0 {
            return vec![BaseQuality::UNAVAILABLE.as_byte(); len];
        }
        (0..len).map(|_| tc.draw(gs::integers::<u8>().max_value(254))).collect()
    };
    let forward_read = aligned(
        b"pair",
        genome(forward_pos),
        forward_flags,
        &[bases(forward_part), forward_adapter.to_vec()].concat(),
        forward_cigar.clone(),
    );
    let reverse_read = aligned(
        b"pair",
        genome(reverse_pos),
        reverse_flags,
        &[reverse_adapter.to_vec(), bases(reverse_part)].concat(),
        reverse_cigar.clone(),
    );
    let reads = [forward_read, reverse_read]
        .map(|read| TestRead { quals: quals(read.bases.len()), ..read });
    let as_quals = |q: &[u8]| q.iter().map(|&q| BaseQuality::from_byte(q)).collect::<Vec<_>>();
    let forward_quals = as_quals(&reads[0].quals[..forward_part.len()]);
    let reverse_quals = as_quals(&reads[1].quals[reverse_adapter.len()..]);

    // Which molecule bases each mate aligns at each reference position.
    let mut aligned_at: Vec<Vec<usize>> = vec![Vec::new(); LEN];
    let reverse_first = molecule_len - reverse_part.len();
    let mates = [
        (positions_of(forward_pos, &forward_cigar), 0, forward_part.len()),
        (positions_of(reverse_pos, &reverse_cigar), reverse_adapter.len(), reverse_part.len()),
    ];
    for (i, (positions, adapter, len)) in mates.into_iter().enumerate() {
        for (k, pos) in positions.into_iter().enumerate() {
            let Some(pos) = pos else { continue };
            let Some(k) = k.checked_sub(adapter).filter(|&k| k < len) else { continue };
            let m = if i == 0 { k } else { reverse_first + k };
            aligned_at[usize::try_from(pos).unwrap()].push(m);
        }
    }

    let over = (genome(forward_pos.min(reverse_pos)), genome(forward_pos.max(reverse_pos)));
    IndelPair {
        reads,
        reference,
        molecule: molecule.to_vec(),
        aligned_at,
        over,
        forward_quals,
        reverse_quals,
    }
}

/// When the pair is joined, the joined read is the molecule, never a
/// sequence with an indel the molecule lacks, and never an adapter base.
#[hegel::test(test_cases = crate::pinned::cases(1000))]
fn a_joined_pair_reads_its_molecule(tc: hegel::TestCase) {
    let pair = tc.draw(indel_pair(4));
    let joined = pair.joined();
    tc.assume(joined.is_some());
    let Some((joined, _, _)) = joined else { return };
    assert_eq!(joined, pair.molecule_bases());
}

/// A joined read's base at a window index is the one base its mates'
/// alignments put there, right or misplaced; none where they put two
/// different ones or none.
#[hegel::test(test_cases = crate::pinned::cases(1000))]
fn a_joined_reads_bases_sit_where_its_mates_put_them(tc: hegel::TestCase) {
    let pair = tc.draw(indel_pair(4));
    let joined = pair.joined();
    tc.assume(joined.is_some());
    let Some((_, _, read)) = joined else { return };
    let molecule = pair.molecule_bases();
    for (q, at) in pair.aligned_at.iter().enumerate() {
        let mut at = at.clone();
        at.sort_unstable();
        at.dedup();
        let expected = match at.as_slice() {
            [m] => Some(molecule[*m]),
            _ => None,
        };
        assert_eq!(read.base_at(i64::try_from(q).unwrap()), expected, "window index {q}");
    }
}

/// A joined read's qualities over a molecule with an insertion or deletion
/// of up to 40 bases: each mate's own where it alone reads a base,
/// [`joined_base`]'s where both do, whatever either mate's CIGAR spells.
#[hegel::test(test_cases = crate::pinned::cases(1000))]
fn a_joined_indel_pairs_qualities_are_its_mates_joined(tc: hegel::TestCase) {
    let pair = tc.draw(indel_pair(40));
    let joined = pair.joined();
    tc.assume(joined.is_some());
    let Some((_, quals, _)) = joined else { return };
    assert_eq!(quals, pair.molecule_joined().1);
}

/// Bases a read reads past its mate's 5' end, from neither the genome nor
/// each other.
const ADAPTERS: [&[u8]; 2] = [b"AGATCGGAAGAGCACACGTCTGAACTC", b"GTTCAGAGTTCTACAGTCCGACGATCA"];

/// A pair cut from a molecule on [`UNIQUE`] whose mates overlap by at least
/// 40 bases of unique sequence with at most two disagreements, which
/// registration mostly takes; a chance near-copy inside a short molecule
/// can leave it ambiguous, and the properties of a registered pair reject
/// those. Either mate can read the
/// whole molecule and on into adapter, soft-clipped, or lie inside the
/// other; its bases have any stored quality, every one missing on a read
/// that has none; either mate is read 1 and either is listed first.
#[derive(Debug)]
struct OverlappingPair {
    /// As the store is given them.
    reads: [TestRead; 2],
    /// Where the molecule starts, an index of [`UNIQUE`].
    from: usize,
    /// The molecule as each mate reads it: the forward mate's first
    /// `forward` bases, the reverse mate's last `reverse`.
    forward: Vec<(Base, BaseQuality)>,
    reverse: Vec<(Base, BaseQuality)>,
    len: usize,
    strand: Strand,
}

impl OverlappingPair {
    /// The molecule as the joined read scores it: each base from the mate
    /// that reads it, [`joined_base`] where both do.
    fn joined(&self) -> (Vec<Base>, Vec<BaseQuality>) {
        joined_molecule(self.len, &self.forward, &self.reverse)
    }

    /// The first and last genome position of the molecule.
    fn span(&self) -> (u32, u32) {
        let from = HAPLOTYPE_START + u32::try_from(self.from).unwrap();
        (from, from + u32::try_from(self.len).unwrap() - 1)
    }
}

/// A molecule of `len` bases as a joined read scores it, from the readings
/// of the mate reading its first `forward.len()` bases and the one reading
/// its last `reverse.len()`: each base from the mate that reads it,
/// [`joined_base`] where both do.
fn joined_molecule(
    len: usize,
    forward: &[(Base, BaseQuality)],
    reverse: &[(Base, BaseQuality)],
) -> (Vec<Base>, Vec<BaseQuality>) {
    let reverse_from = len - reverse.len();
    (0..len)
        .map(|m| {
            let forward = forward.get(m).copied();
            let reverse = m.checked_sub(reverse_from).and_then(|k| reverse.get(k)).copied();
            match (forward, reverse) {
                (Some(f), Some(r)) => joined_base(f, r),
                (Some(one), None) | (None, Some(one)) => one,
                (None, None) => unreachable!("the mates overlap"),
            }
        })
        .unzip()
}

/// One mate's bases and qualities: `part` of the molecule, then adapter
/// past its 5' end on the side `adapter_first` says.
fn mate_read(
    part: &[(Base, BaseQuality)],
    adapter: &[u8],
    adapter_first: bool,
    pos: u32,
    flags: u16,
) -> TestRead {
    // A read stores a quality for every base or for none.
    let quality = part.first().map_or(BaseQuality::from_byte(30), |&(_, q)| {
        if q == BaseQuality::UNAVAILABLE { q } else { BaseQuality::from_byte(30) }
    });
    let adapter: Vec<(Base, BaseQuality)> =
        adapter.iter().map(|&b| (Base::from(b), quality)).collect();
    let (n, a) = (u32::try_from(part.len()).unwrap(), u32::try_from(adapter.len()).unwrap());
    let (all, cigar) = if adapter_first {
        let mut cigar = vec![CigarOp::new(CigarOpType::Match, n)];
        if a > 0 {
            cigar.insert(0, CigarOp::new(CigarOpType::SoftClip, a));
        }
        ([adapter.as_slice(), part].concat(), cigar)
    } else {
        let mut cigar = vec![CigarOp::new(CigarOpType::Match, n)];
        if a > 0 {
            cigar.push(CigarOp::new(CigarOpType::SoftClip, a));
        }
        ([part, adapter.as_slice()].concat(), cigar)
    };
    let (bases, quals): (Vec<Base>, Vec<u8>) = all.iter().map(|&(b, q)| (b, q.as_byte())).unzip();
    TestRead { bases, quals, cigar, flags, ..TestRead::matching(b"pair", pos, 0, Base::A, flags) }
}

#[hegel::composite]
fn overlapping_pair(tc: &hegel::TestCase) -> OverlappingPair {
    use hegel::generators as gs;
    let len = tc.draw(gs::integers::<usize>().min_value(40).max_value(160));
    let from = tc.draw(gs::integers::<usize>().min_value(0).max_value(UNIQUE.len() - len));
    let overlap = tc.draw(gs::integers::<usize>().min_value(40).max_value(len));
    let forward_len = tc.draw(gs::integers::<usize>().min_value(overlap).max_value(len));
    let reverse_len = len + overlap - forward_len;
    let molecule: Vec<Base> = UNIQUE[from..from + len].iter().map(|&b| Base::from(b)).collect();
    // Registration compares only bases of Q20 and up (a missing quality
    // counts as one): at most five of each mate's are below it, so at least
    // 30 compared positions hold at most two disagreements.
    let read = |part: &[Base]| -> Vec<(Base, BaseQuality)> {
        if tc.draw(gs::integers::<u8>().max_value(7)) == 0 {
            return part.iter().map(|&b| (b, BaseQuality::UNAVAILABLE)).collect();
        }
        let good =
            || BaseQuality::from_byte(tc.draw(gs::integers::<u8>().min_value(20).max_value(93)));
        let mut read: Vec<(Base, BaseQuality)> = part.iter().map(|&b| (b, good())).collect();
        for _ in 0..tc.draw(gs::integers::<usize>().max_value(5)) {
            let i = tc.draw(gs::integers::<usize>().max_value(part.len() - 1));
            read[i].1 = BaseQuality::from_byte(tc.draw(gs::integers::<u8>().max_value(19)));
        }
        read
    };
    let mut forward = read(&molecule[..forward_len]);
    let mut reverse = read(&molecule[len - reverse_len..]);
    for _ in 0..tc.draw(gs::integers::<usize>().max_value(2)) {
        let m = tc
            .draw(gs::integers::<usize>().min_value(len - reverse_len).max_value(forward_len - 1));
        let truth = molecule[m];
        let others: Vec<Base> = [Base::A, Base::C, Base::G, Base::T, Base::Unknown]
            .into_iter()
            .filter(|&b| b != truth)
            .collect();
        let wrong = tc.draw(gs::sampled_from(others.as_slice()));
        if tc.draw(gs::booleans()) {
            forward[m].0 = wrong;
        } else {
            reverse[m - (len - reverse_len)].0 = wrong;
        }
    }
    // Only a mate reading the whole molecule reads on into adapter.
    let adapter = |part: usize, adapter: &'static [u8]| {
        let n =
            if part == len { tc.draw(gs::integers::<usize>().max_value(adapter.len())) } else { 0 };
        &adapter[..n]
    };
    let (forward_adapter, reverse_adapter) =
        (adapter(forward_len, ADAPTERS[0]), adapter(reverse_len, ADAPTERS[1]));
    let read_1_forward = tc.draw(gs::booleans());
    let (forward_flags, reverse_flags) = if read_1_forward { (99, 147) } else { (163, 83) };
    let start = HAPLOTYPE_START + u32::try_from(from).unwrap();
    let forward_read = mate_read(&forward, forward_adapter, false, start, forward_flags);
    let reverse_start = start + u32::try_from(len - reverse_len).unwrap();
    let reverse_read = mate_read(&reverse, reverse_adapter, true, reverse_start, reverse_flags);
    let reads = if tc.draw(gs::booleans()) {
        [forward_read, reverse_read]
    } else {
        [reverse_read, forward_read]
    };
    let strand = Strand::from_flags(BamFlags::from(forward_flags)).expect("a strand");
    OverlappingPair { reads, from, forward, reverse, len, strand }
}

/// A registered pair is one read of its molecule: from the forward mate's
/// first base to the reverse mate's last, each template base once, at the
/// qualities [`joined_base`] gives where both mates read it, no adapter
/// base; whichever mate is read 1 and whichever the store is given first.
#[hegel::test(test_cases = crate::pinned::cases(1000))]
fn a_registered_pair_is_one_read_of_its_molecule(tc: hegel::TestCase) {
    let pair = tc.draw(overlapping_pair());
    tc.assume(matches!(registration_on(UNIQUE, &pair.reads), MateRegistration::Registered(_)));
    let (first, last) = pair.span();
    let placed = placed_on(UNIQUE, &pair.reads, (first, last), Overlaps::Join);
    let (bases, _) = pair.joined();
    assert_eq!(placed, [vec![(u64::from(first), u64::from(last), bases, b"pair".to_vec())]]);
}

/// A registered pair longer than either mate goes to the kernel as two rows
/// of the joined read, cut where the forward mate's bases end or the reverse
/// mate's start, whichever lies further from the events; one row where both
/// lie as far, or a mate reads the whole molecule.
#[hegel::test(test_cases = crate::pinned::cases(1000))]
fn a_joined_read_longer_than_its_mates_is_cut_into_two_rows(tc: hegel::TestCase) {
    use hegel::generators as gs;
    let pair = tc.draw(overlapping_pair());
    tc.assume(matches!(registration_on(UNIQUE, &pair.reads), MateRegistration::Registered(_)));
    let first =
        tc.draw(gs::integers::<i32>().min_value(0).max_value(i32::try_from(UNIQUE.len()).unwrap()));
    let focus = first..=first + tc.draw(gs::integers::<i32>().min_value(0).max_value(20));
    let placed = placed_with(UNIQUE, &pair.reads, pair.span(), Overlaps::Join, |r| {
        r.haplotype_rows(pos0(HAPLOTYPE_START), &focus, &mut BuiltRows::default())
    });
    let (bases, quals) = pair.joined();
    let offset = i32::try_from(pair.from).unwrap();
    let at = |cut: usize| offset + i32::try_from(cut).unwrap();
    let row = |range: Range<usize>| {
        let placements = range
            .clone()
            .map(|index| pair_hmm::Placement { window: at(index), index: index - range.start })
            .collect();
        HaplotypeRead::new(
            &bases[range.clone()],
            &quals[range.clone()],
            at(range.start),
            pair.strand,
        )
        .expect("a read")
        .joined(placements, pair_hmm::MateIndels::Gapless)
    };
    let (forward_end, reverse_start) = (pair.forward.len(), pair.len - pair.reverse.len());
    let expected: Vec<HaplotypeRead> = if forward_end == pair.len || reverse_start == 0 {
        vec![row(0..pair.len)]
    } else {
        // The cut lies between window indices `at(cut) - 1` and `at(cut)`.
        let distance = |cut: usize| {
            let edge = f64::from(at(cut)) - 0.5;
            (f64::from(*focus.start()) - edge).max(edge - f64::from(*focus.end())).max(0.0)
        };
        let (forward, reverse) = (distance(forward_end), distance(reverse_start));
        if forward == reverse {
            vec![row(0..pair.len)]
        } else {
            let cut = if forward > reverse { forward_end } else { reverse_start };
            vec![row(0..cut), row(cut..pair.len)]
        }
    };
    assert_eq!(placed.len(), 1, "one fragment");
    assert_eq!(placed[0].len(), 1, "one joined read");
    assert_eq!(&placed[0][0][..], expected.as_slice());
}

/// The rows of a cut joined read place its bases as the whole joined read
/// does: where the whole read has one base at a window index, exactly one
/// row has it there; mates with an indel of up to 40 bases, any focus.
#[hegel::test(test_cases = crate::pinned::cases(300))]
fn the_rows_of_a_joined_read_place_its_bases_as_it_does(tc: hegel::TestCase) {
    use hegel::generators as gs;
    let pair = tc.draw(indel_pair(40));
    let first = tc.draw(gs::integers::<i32>().min_value(0).max_value(600));
    let focus = first..=first + tc.draw(gs::integers::<i32>().min_value(0).max_value(30));
    let placed = placed_with(&pair.reference, &pair.reads, pair.over, Overlaps::Join, |r| {
        r.joined.is_some().then(|| {
            let whole = r.haplotype_read(pos0(HAPLOTYPE_START)).expect("a haplotype read");
            (whole, r.haplotype_rows(pos0(HAPLOTYPE_START), &focus, &mut BuiltRows::default()))
        })
    });
    let Some((whole, rows)) = placed.into_iter().flatten().flatten().next() else {
        tc.assume(false);
        return;
    };
    for q in 0..i64::try_from(pair.reference.len()).unwrap() {
        if let Some(base) = whole.base_at(q) {
            let in_rows: Vec<Base> = rows.iter().filter_map(|row| row.base_at(q)).collect();
            assert_eq!(in_rows, [base], "window index {q}");
        }
    }
}

/// Rows taken from the rows a context has built are the rows built afresh:
/// one read cut for two foci in turn, and for the first again.
#[hegel::test(test_cases = crate::pinned::cases(300))]
fn rows_a_context_built_are_the_rows_built_afresh(tc: hegel::TestCase) {
    use hegel::generators as gs;
    let pair = tc.draw(indel_pair(40));
    let focus = || {
        let first = tc.draw(gs::integers::<i32>().min_value(0).max_value(600));
        first..=first + tc.draw(gs::integers::<i32>().min_value(0).max_value(30))
    };
    let foci = [focus(), focus()];
    let start = pos0(HAPLOTYPE_START);
    let placed = placed_with(&pair.reference, &pair.reads, pair.over, Overlaps::Join, |r| {
        let built = &mut BuiltRows::default();
        let [a, b] = &foci;
        let shared = [a, b, a].map(|focus| r.haplotype_rows(start, focus, built));
        let afresh = [a, b, a].map(|focus| r.haplotype_rows(start, focus, &mut default()));
        (shared, afresh)
    });
    for (shared, afresh) in placed.into_iter().flatten() {
        assert_eq!(shared, afresh);
    }
}

/// The span an event shows a row cut: the bases it touches, and every
/// tandem run reaching them.
#[test]
fn an_event_span_takes_the_tract_it_lies_in() {
    let window: Vec<Base> = b"ACGATTTTTTTTGCACACACAGT".iter().map(|&b| Base::from(b)).collect();
    let at = |anchor: u32, allele: Allele| Event { anchor: pos0(HAPLOTYPE_START + anchor), allele };
    let span = |event| event_span(&window, &event, pos0(HAPLOTYPE_START));
    assert_eq!(span(at(1, Allele::Base(Base::A))), Some(1..=1), "a lone SNV");
    assert_eq!(span(at(3, deleted(b"T").into())), Some(3..=11), "the anchor and the poly-T");
    assert_eq!(span(at(6, deleted(b"T").into())), Some(4..=11), "inside it");
    let insertion = IndelAllele::Insertion([Base::C, Base::A].into_iter().collect());
    assert_eq!(span(at(12, insertion.into())), Some(12..=20), "the anchor and the CA repeat");
}

/// An event's span is mirrored with the window: a strand and its mirror cut
/// a joined read alike.
#[hegel::test]
fn an_event_span_is_mirrored_with_its_window(tc: hegel::TestCase) {
    use hegel::generators as gs;
    let len = tc.draw(gs::integers::<usize>().min_value(4).max_value(60));
    let alphabet = tc.draw(gs::integers::<usize>().min_value(1).max_value(4));
    let window: Vec<Base> = (0..len)
        .map(|_| {
            [Base::A, Base::C, Base::G, Base::T]
                [tc.draw(gs::integers::<usize>().max_value(alphabet - 1))]
        })
        .collect();
    let mirror: Vec<Base> = window.iter().rev().copied().collect();
    let last = i64::try_from(len).unwrap() - 1;
    let kind = tc.draw(gs::integers::<u8>().max_value(2));
    let deleted_len = tc.draw(gs::integers::<usize>().min_value(1).max_value(len - 2));
    // The bases the event touches, `first..=touched_last`, both in the window.
    let touched = match kind {
        0 => 0,
        1 => deleted_len + 1,
        _ => 1,
    };
    let first = tc.draw(gs::integers::<usize>().max_value(len - 1 - touched));
    let allele = |kind| -> Allele {
        match kind {
            0 => Allele::Base(Base::A),
            1 => IndelAllele::Deletion(std::iter::repeat_n(Base::A, deleted_len).collect()).into(),
            _ => IndelAllele::Insertion([Base::A].into_iter().collect()).into(),
        }
    };
    let start = pos0(HAPLOTYPE_START);
    let event = |anchor: i64| Event {
        anchor: start.checked_add_offset(seqair_types::Offset::new(anchor)).unwrap(),
        allele: allele(kind),
    };
    let first = i64::try_from(first).unwrap();
    let mirrored_anchor = last - first - i64::try_from(touched).unwrap();
    let span = event_span(&window, &event(first), start).expect("a span");
    let mirrored = event_span(&mirror, &event(mirrored_anchor), start).expect("a span");
    let back = |i: i32| i32::try_from(last).unwrap() - i;
    assert_eq!(back(*mirrored.end())..=back(*mirrored.start()), span);
}

/// The qualities of a registered pair's joined read: each mate's own where
/// it alone reads a base, [`joined_base`]'s where both do.
#[hegel::test(test_cases = crate::pinned::cases(1000))]
fn a_registered_pairs_qualities_are_its_mates_joined(tc: hegel::TestCase) {
    let pair = tc.draw(overlapping_pair());
    tc.assume(matches!(registration_on(UNIQUE, &pair.reads), MateRegistration::Registered(_)));
    let placed = placed_with(UNIQUE, &pair.reads, pair.span(), Overlaps::Join, |r| {
        r.bases_and_quals().expect("bases").1
    });
    assert_eq!(placed, [vec![pair.joined().1]]);
}

/// The kernel reads a registered gapless pair as one read of the molecule,
/// placed from its first base, each base where the genome has it.
#[hegel::test(test_cases = crate::pinned::cases(1000))]
fn a_registered_pair_scores_as_one_read_of_its_molecule(tc: hegel::TestCase) {
    let pair = tc.draw(overlapping_pair());
    tc.assume(matches!(registration_on(UNIQUE, &pair.reads), MateRegistration::Registered(_)));
    let placed = placed_with(UNIQUE, &pair.reads, pair.span(), Overlaps::Join, |r| {
        r.haplotype_read(pos0(HAPLOTYPE_START)).expect("a haplotype read")
    });
    let (bases, quals) = pair.joined();
    let offset = i32::try_from(pair.from).unwrap();
    let placements = (0..pair.len)
        .map(|index| pair_hmm::Placement { window: offset + i32::try_from(index).unwrap(), index })
        .collect();
    let molecule = HaplotypeRead::new(&bases, &quals, offset, pair.strand)
        .expect("a read")
        .joined(placements, pair_hmm::MateIndels::Gapless);
    assert_eq!(placed, [vec![molecule]]);
}

/// A registered pair counts once, as joined and without an indel.
#[hegel::test(test_cases = crate::pinned::cases(1000))]
fn a_registered_pair_counts_once_as_joined(tc: hegel::TestCase) {
    let pair = tc.draw(overlapping_pair());
    tc.assume(matches!(registration_on(UNIQUE, &pair.reads), MateRegistration::Registered(_)));
    let (_, counts) = placed_counted(UNIQUE, &pair.reads, pair.span(), Overlaps::Join, |_| ());
    let mut expected = [[0; PairOutcome::ALL.len()]; 2];
    expected[0][PairOutcome::Joined.slot()] = 1;
    assert_eq!(counts, expected);
}

/// Under `--keep-overlapping-reads` an overlapping pair is its two mates,
/// each whole as it alone would be placed: its clip with it where the
/// segment reaches it.
#[hegel::test(test_cases = crate::pinned::cases(1000))]
fn kept_overlaps_are_both_mates_whole(tc: hegel::TestCase) {
    let pair = tc.draw(overlapping_pair());
    let placed = placed_with(UNIQUE, &pair.reads, pair.span(), Overlaps::ScoreBoth, |r| {
        let (bases, quals) = r.bases_and_quals().expect("bases");
        (r.start.as_u64(), r.end.as_u64(), bases, quals, r.joined.is_some())
    });
    let segment = u64::from(HAPLOTYPE_START)..u64::from(HAPLOTYPE_START) + UNIQUE.len() as u64;
    let mut expected: Vec<_> = pair
        .reads
        .iter()
        .map(|read| {
            let lead = read.cigar.first().filter(|op| op.op_type() == CigarOpType::SoftClip);
            let trail = read.cigar.last().filter(|op| op.op_type() == CigarOpType::SoftClip);
            let (lead, trail) = (lead.map_or(0, |op| op.len()), trail.map_or(0, |op| op.len()));
            let start = u64::from(read.pos);
            let end = start + u64::from(read.ref_span()) - 1;
            let quals = read.quals.iter().map(|&q| BaseQuality::from_byte(q));
            let quals: Vec<BaseQuality> = quals.collect();
            let clipped = (start.checked_sub(u64::from(lead)), end + u64::from(trail));
            match clipped {
                (Some(s), e) if segment.contains(&s) && segment.contains(&e) => {
                    (s, e, read.bases.clone(), quals, false)
                }
                _ => {
                    let aligned = lead as usize..read.bases.len() - trail as usize;
                    (
                        start,
                        end,
                        read.bases[aligned.clone()].to_vec(),
                        quals[aligned].to_vec(),
                        false,
                    )
                }
            }
        })
        .collect();
    let key = |read: &(u64, u64, Vec<Base>, Vec<BaseQuality>, bool)| {
        (read.0, read.1, read.3.iter().map(|q| q.as_byte()).collect::<Vec<u8>>())
    };
    expected.sort_by_key(key);
    let mut placed = placed;
    for fragment in &mut placed {
        fragment.sort_by_key(key);
    }
    assert_eq!(placed, [expected]);
}

/// One mate on `reference` at `pos` (an index): `lead` and `trail` bases
/// soft-clipped around `aligned` aligned ones, the reference's where it
/// has them, with an indel `indel` bases in when `indel_len` is not zero
/// (a deletion when negative), and a hard clip after it when `hard`.
#[derive(Debug, Clone, Copy)]
struct MateShape {
    pos: usize,
    lead: usize,
    aligned: usize,
    indel: usize,
    indel_len: i8,
    trail: usize,
    hard: bool,
}

impl MateShape {
    fn read(self, reference: &[u8], flags: u16) -> TestRead {
        let at = |i: Option<usize>| i.and_then(|i| reference.get(i)).copied().unwrap_or(b'A');
        let mut bases: Vec<u8> =
            (0..self.lead).map(|i| at((self.pos + i).checked_sub(self.lead))).collect();
        let mut ops: Vec<(CigarOpType, u32)> = Vec::new();
        if self.lead > 0 {
            ops.push((CigarOpType::SoftClip, u32::try_from(self.lead).unwrap()));
        }
        let mut rpos = self.pos;
        let before = if self.indel_len == 0 { self.aligned } else { self.indel.min(self.aligned) };
        bases.extend((0..before).map(|i| at(Some(rpos + i))));
        rpos += before;
        ops.push((CigarOpType::Match, u32::try_from(before).unwrap()));
        if self.indel_len != 0 && before < self.aligned {
            let n = u32::from(self.indel_len.unsigned_abs());
            if self.indel_len < 0 {
                ops.push((CigarOpType::Deletion, n));
                rpos += n as usize;
            } else {
                ops.push((CigarOpType::Insertion, n));
                bases.extend(std::iter::repeat_n(b'G', n as usize));
            }
            let after = self.aligned - before;
            bases.extend((0..after).map(|i| at(Some(rpos + i))));
            rpos += after;
            ops.push((CigarOpType::Match, u32::try_from(after).unwrap()));
        }
        bases.extend((0..self.trail).map(|i| at(Some(rpos + i))));
        if self.trail > 0 {
            ops.push((CigarOpType::SoftClip, u32::try_from(self.trail).unwrap()));
        }
        if self.hard {
            ops.push((CigarOpType::HardClip, 5));
        }
        let ops =
            ops.into_iter().filter(|&(_, n)| n > 0).map(|(op, n)| CigarOp::new(op, n)).collect();
        let pos = HAPLOTYPE_START + u32::try_from(self.pos).unwrap();
        aligned(b"pair", pos, flags, &bases, ops)
    }
}

#[hegel::composite]
fn mate_shape(tc: &hegel::TestCase, reference_len: usize, near: Option<usize>) -> MateShape {
    use hegel::generators as gs;
    let aligned = tc.draw(gs::integers::<usize>().min_value(1).max_value(80));
    let indel_len = tc.draw(gs::sampled_from([0i8, 0, -3, -1, 1, 2].as_slice()));
    let indel = tc.draw(gs::integers::<usize>().max_value(aligned));
    let deleted =
        if indel_len < 0 && indel < aligned { usize::from(indel_len.unsigned_abs()) } else { 0 };
    let last = reference_len - aligned - deleted;
    let (low, high) = match near {
        Some(pos) => (pos.saturating_sub(40).min(last), (pos + 80).min(last)),
        None => (0, last),
    };
    MateShape {
        pos: tc.draw(gs::integers::<usize>().min_value(low).max_value(high)),
        lead: tc.draw(gs::integers::<usize>().max_value(4)),
        aligned,
        indel,
        indel_len,
        trail: tc.draw(gs::integers::<usize>().max_value(4)),
        hard: tc.draw(gs::integers::<u8>().max_value(9)) == 0,
    }
}

/// The reference these pairs lie on: [`UNIQUE`], or with a 20-base run or
/// a dinucleotide repeat in it, where an overlap cannot be registered.
#[hegel::composite]
fn pair_reference(tc: &hegel::TestCase) -> Vec<u8> {
    let repeat: &[u8] = tc.draw(hegel::generators::sampled_from(
        [b"".as_slice(), b"AAAAAAAAAAAAAAAAAAAA", b"CACACACACACACACACACA"].as_slice(),
    ));
    [&UNIQUE[..100], repeat, &UNIQUE[100..]].concat()
}

/// Two mates of any shape near each other, on any strands, on a reference
/// with or without a repeat.
fn drawn_pair(tc: &hegel::TestCase) -> (Vec<u8>, [TestRead; 2]) {
    use hegel::generators as gs;
    let reference = tc.draw(pair_reference());
    let first = tc.draw(mate_shape(reference.len(), None));
    let second = tc.draw(mate_shape(reference.len(), Some(first.pos)));
    let flags: (u16, u16) = tc.draw(gs::sampled_from(
        [(99, 147), (163, 83), (147, 99), (83, 163), (65, 129), (113, 177), (99, 83), (99, 1)]
            .as_slice(),
    ));
    let reads = [first.read(&reference, flags.0), second.read(&reference, flags.1)];
    (reference, reads)
}

/// A pair's reads as a cluster scores them, as placed spans, record and
/// whether joined, and its counts; then both as the store's own
/// registration of the pair says they should be.
struct PairCase {
    scored: Vec<(u64, u64, RecordIdx, bool)>,
    expected: Vec<(u64, u64, RecordIdx, bool)>,
    counts: [[u64; PairOutcome::ALL.len()]; 2],
    expected_counts: [[u64; PairOutcome::ALL.len()]; 2],
}

/// Two mates of any shape near each other, on any strands, on a reference
/// with or without a repeat, scored at a cluster over both. Per the module
/// doc's table: one joined read or the mate standing in (covering more of a
/// drawn focus, then reaching further; of two ending together the one
/// starting earlier, then the earlier in the store) when registered, both
/// when apart, and for any other outcome the mate standing in when their
/// placed spans share a base, else both; mates of different strands are the
/// mate reaching further. The pair
/// counts once, in its outcome's slot, in the indel row when either CIGAR
/// has one; a mate of unknown strand leaves the other alone, uncounted.
fn pair_case(tc: &hegel::TestCase) -> PairCase {
    use hegel::generators as gs;
    let (reference, reads) = drawn_pair(tc);
    let params = drawn_params(tc);
    let reads = reads.map(|read| read.with_mapq(held_mapq(tc, &params)));

    let seg = segment_at(u64::from(HAPLOTYPE_START), &reference);
    let store = store_of(&reads, &params);
    let last = HAPLOTYPE_START + u32::try_from(reference.len()).unwrap() - 1;
    let mut engine =
        PileupEngine::new(store.prepare_for_pileup().input, span(HAPLOTYPE_START, last));
    let col = engine.pileups().expect("a column");
    let store = col.store();
    let mut spanning: Vec<RecordIdx> = col.records_overlapping(col.pos(), pos0(last)).collect();
    spanning.sort_unstable();
    assert_eq!(spanning.len(), 2, "both mates over the cluster");
    let mut counts = PairCounts::default();
    let focus_start = tc.draw(gs::integers::<u32>().min_value(HAPLOTYPE_START).max_value(last));
    let focus_end = focus_start + tc.draw(gs::integers::<u32>().max_value(60));
    let focus = pos0(focus_start)..=pos0(focus_end);
    let fragments =
        spanning_reads(store, spanning.iter().copied(), &seg, Overlaps::Join, &focus, &mut counts);
    let scored: Vec<(u64, u64, RecordIdx, bool)> = fragments
        .iter()
        .flat_map(|fragment| fragment.reads.iter())
        .map(|r| (r.start.as_u64(), r.end.as_u64(), r.rec.idx(), r.joined.is_some()))
        .collect();

    let segment_end = u64::from(last);
    let alone = |idx: RecordIdx| {
        let rec = store.record(idx).expect("a record");
        let (start, end) = (rec.pos.as_u64(), rec.end_pos.as_u64());
        let (lead, trail) = (u64::from(rec.leading_soft_clip), u64::from(rec.trailing_soft_clip));
        match start.checked_sub(lead) {
            Some(s) if s >= u64::from(HAPLOTYPE_START) && end + trail <= segment_end => {
                (s, end + trail, idx, false)
            }
            _ => (start, end, idx, false),
        }
    };
    let (a, b) = (alone(spanning[0]), alone(spanning[1]));
    // The one ending later, of two ending together the one starting earlier,
    // of one span the earlier in the store.
    let further = if (b.1, std::cmp::Reverse(b.0)) > (a.1, std::cmp::Reverse(a.0)) { b } else { a };
    // The one covering more of the focus stands in, of two alike the one
    // reaching further.
    let seen = |r: &(u64, u64, RecordIdx, bool)| {
        let (from, to) = (r.0.max(u64::from(focus_start)), r.1.min(u64::from(focus_end)));
        (to + 1).saturating_sub(from)
    };
    let standing = match seen(&a).cmp(&seen(&b)) {
        std::cmp::Ordering::Greater => a,
        std::cmp::Ordering::Less => b,
        std::cmp::Ordering::Equal => further,
    };
    let strand = |idx: RecordIdx| store.record(idx).expect("a record").extra().strand;
    let (sa, sb) = (strand(spanning[0]), strand(spanning[1]));
    let indel = reads.iter().any(|r| {
        r.cigar
            .iter()
            .any(|op| matches!(op.op_type(), CigarOpType::Insertion | CigarOpType::Deletion))
    });
    let mut expected_counts = [[0; PairOutcome::ALL.len()]; 2];
    let mut count = |outcome: PairOutcome| expected_counts[usize::from(indel)][outcome.slot()] += 1;
    let expected = match (sa, sb) {
        (None, None) => vec![],
        (None, Some(_)) => vec![b],
        (Some(_), None) => vec![a],
        (Some(sa), Some(sb)) if sa != sb => {
            count(PairOutcome::Strands);
            vec![further]
        }
        _ => {
            let registration = store.register_mate(spanning[0], &RegistrationParams::default());
            let shared = a.0 <= b.1 && b.0 <= a.1;
            match registration {
                MateRegistration::Registered(_) if scored.len() == 1 && scored[0].3 => {
                    count(PairOutcome::Joined);
                    scored.clone()
                }
                MateRegistration::Registered(_) => {
                    count(PairOutcome::Unplaced);
                    vec![standing]
                }
                MateRegistration::Apart => {
                    count(PairOutcome::Apart);
                    vec![a, b]
                }
                other => {
                    count(match other {
                        MateRegistration::Ambiguous => PairOutcome::Ambiguous,
                        MateRegistration::TooShort => PairOutcome::TooShort,
                        MateRegistration::Inconsistent => PairOutcome::Inconsistent,
                        MateRegistration::Outward => PairOutcome::Outward,
                        MateRegistration::Unpaired(UnpairedReason::SameStrand) => {
                            PairOutcome::SameStrand
                        }
                        MateRegistration::Unpaired(UnpairedReason::HardClipped) => {
                            PairOutcome::HardClipped
                        }
                        _ => PairOutcome::Unpaired,
                    });
                    if shared { vec![standing] } else { vec![a, b] }
                }
            }
        }
    };
    PairCase { scored, expected, counts: counts_of(&counts), expected_counts }
}

/// A pair is scored as its registration says: see [`pair_case`].
#[hegel::test(test_cases = crate::pinned::cases(2000))]
fn a_pair_is_scored_as_its_registration_says(tc: hegel::TestCase) {
    let case = pair_case(&tc);
    assert_eq!(case.scored, case.expected);
}

/// A pair counts once, in the slot of its registration's outcome: see
/// [`pair_case`].
#[hegel::test(test_cases = crate::pinned::cases(2000))]
fn a_pair_counts_once_as_its_registration_says(tc: hegel::TestCase) {
    let case = pair_case(&tc);
    assert_eq!(case.counts, case.expected_counts);
}

/// A pair cut from a molecule on [`UNIQUE`] that may carry an indel of up
/// to four bases, each mate soft-clipped by any amount at either end and
/// spelling the indel where it aligns it, on a segment that holds both
/// mates' aligned bases and may cut into their clips: where it does, the
/// mate is scored on its aligned bases alone, and the template bases the
/// mates share can all lie in the dropped clips. Each mate reads the
/// molecule at any stored quality, every one missing on a read that has
/// none.
#[derive(Debug)]
struct ClippedPair {
    reads: [TestRead; 2],
    /// The segment, an inclusive range of [`UNIQUE`] placed at [`HAPLOTYPE_START`].
    segment: (usize, usize),
    molecule: Vec<Base>,
    /// The molecule bases each mate reads, `[forward, reverse]`, and the
    /// ones it aligns, as ranges of the molecule.
    reads_bases: [Range<usize>; 2],
    aligned: [Range<usize>; 2],
    /// The first and last index of [`UNIQUE`] each mate's alignment puts its
    /// aligned bases at, and with its clips laid on either side.
    aligned_span: [(i64, i64); 2],
    clipped_span: [(i64, i64); 2],
    /// Each mate's qualities over `reads_bases`.
    quals: [Vec<BaseQuality>; 2],
    /// Whether either CIGAR has an insertion or deletion.
    indel: bool,
}

impl BrokenPair {
    fn params(&self) -> PileupMappingParams {
        let mut params = PileupMappingParams::default();
        (params.variant_calling.quality.min_baseq, params.variant_calling.quality.min_mapq) =
            self.thresholds;
        params
    }
}

impl ClippedPair {
    /// The genome position of index `u` of [`UNIQUE`].
    fn genome(&self, u: i64) -> u64 {
        u64::try_from(i64::from(HAPLOTYPE_START) + u - i64::try_from(self.segment.0).unwrap())
            .unwrap()
    }

    /// The molecule bases a mate is scored on and the span they are placed
    /// at: with its clips when the segment holds them, else its aligned
    /// bases alone.
    fn scored(&self, mate: usize) -> (Range<usize>, (i64, i64)) {
        let (first, last) = self.clipped_span[mate];
        let segment =
            (i64::try_from(self.segment.0).unwrap(), i64::try_from(self.segment.1).unwrap());
        if first >= segment.0 && last <= segment.1 {
            (self.reads_bases[mate].clone(), self.clipped_span[mate])
        } else {
            (self.aligned[mate].clone(), self.aligned_span[mate])
        }
    }

    /// Mate `mate`'s reading of molecule base `m`, if it scores it.
    fn reading(&self, mate: usize, m: usize) -> Option<(Base, BaseQuality)> {
        let (scored, _) = self.scored(mate);
        let base = *self.molecule.get(m).filter(|_| scored.contains(&m))?;
        Some((base, self.quals[mate][m - self.reads_bases[mate].start]))
    }

    /// The joined read over molecule bases `bases`: each base from the mate
    /// that scores it, [`joined_base`] where both do.
    fn joined(&self, bases: Range<usize>) -> (Vec<Base>, Vec<BaseQuality>) {
        bases
            .map(|m| match (self.reading(0, m), self.reading(1, m)) {
                (Some(a), Some(b)) => joined_base(a, b),
                (Some(one), None) | (None, Some(one)) => one,
                (None, None) => unreachable!("the joined read has no gap"),
            })
            .unzip()
    }
}

#[hegel::composite]
fn clipped_pair(tc: &hegel::TestCase) -> ClippedPair {
    use hegel::generators as gs;
    let int =
        |low: usize, high: usize| tc.draw(gs::integers::<usize>().min_value(low).max_value(high));
    let len = int(40, 150);
    let from = int(0, UNIQUE.len() - len - 4);
    // Negative: bases deleted after molecule base `at`; positive: inserted.
    let indel = tc.draw(gs::integers::<i8>().min_value(-4).max_value(4));
    let at = int(0, len - 2);
    let mut molecule: Vec<Aligned> = Vec::with_capacity(len);
    let mut u = from;
    while molecule.len() < len {
        molecule.push((Some(u32::try_from(u).unwrap()), UNIQUE[u]));
        u += 1;
        if molecule.len() == at + 1 {
            if indel < 0 {
                u += usize::from(indel.unsigned_abs());
            }
            for _ in 0..indel.max(0) {
                if molecule.len() < len {
                    molecule.push((None, tc.draw(gs::sampled_from(b"ACGT".as_slice()))));
                }
            }
        }
    }
    let overlap = int(5, len);
    let forward_len = int(overlap, len);
    let reverse_len = len + overlap - forward_len;
    let reads_bases = [0..forward_len, len - reverse_len..len];
    let flags = if tc.draw(gs::booleans()) { [99, 147] } else { [163, 83] };
    // Registration compares only bases of Q20 and up: at most five of a
    // mate's are below it.
    let quals = |n: usize| -> Vec<BaseQuality> {
        if tc.draw(gs::integers::<u8>().max_value(7)) == 0 {
            return vec![BaseQuality::UNAVAILABLE; n];
        }
        let mut quals: Vec<BaseQuality> = (0..n)
            .map(|_| {
                BaseQuality::from_byte(tc.draw(gs::integers::<u8>().min_value(20).max_value(93)))
            })
            .collect();
        for _ in 0..int(0, 5) {
            quals[int(0, n - 1)] =
                BaseQuality::from_byte(tc.draw(gs::integers::<u8>().max_value(19)));
        }
        quals
    };
    let mut mates = Vec::with_capacity(2);
    for read in &reads_bases {
        // At least five aligned bases, more than an insertion holds.
        let lead = int(0, read.len() - 5);
        let trail = int(0, read.len() - 5 - lead);
        let (pos, mut ops) = spelled(&molecule[read.start + lead..read.end - trail]);
        // An insertion at either end comes back clipped: one clip with ours.
        let mut clip = |at_end: bool, extra: usize| {
            let edge = if at_end { ops.len() - 1 } else { 0 };
            let n = match ops.get(edge) {
                Some(op) if op.op_type() == CigarOpType::SoftClip => {
                    let n = usize::try_from(op.len()).unwrap();
                    ops.remove(edge);
                    n
                }
                _ => 0,
            };
            n + extra
        };
        let trail = clip(true, trail);
        let lead = clip(false, lead);
        let soft = |n: usize| CigarOp::new(CigarOpType::SoftClip, u32::try_from(n).unwrap());
        let cigar: Vec<CigarOp> = (lead > 0)
            .then(|| soft(lead))
            .into_iter()
            .chain(ops)
            .chain((trail > 0).then(|| soft(trail)))
            .collect();
        mates.push((pos, lead, trail, cigar, quals(read.len())));
    }
    let span_of = |pos: u32, cigar: &[CigarOp]| {
        let span: u32 = cigar
            .iter()
            .filter(|op| matches!(op.op_type(), CigarOpType::Match | CigarOpType::Deletion))
            .map(|op| op.len())
            .sum();
        (i64::from(pos), i64::from(pos + span) - 1)
    };
    let aligned_span = [0, 1].map(|mate| span_of(mates[mate].0, &mates[mate].3));
    let clipped_span = [0, 1].map(|mate| {
        let (first, last) = aligned_span[mate];
        let (_, lead, trail, _, _) = &mates[mate];
        (first - i64::try_from(*lead).unwrap(), last + i64::try_from(*trail).unwrap())
    });
    let first = aligned_span.iter().map(|s| s.0).min().unwrap();
    let last = aligned_span.iter().map(|s| s.1).max().unwrap();
    let segment = (
        int(0, usize::try_from(first).unwrap()),
        int(usize::try_from(last).unwrap(), UNIQUE.len() - 1),
    );
    let aligned_bases = [0, 1].map(|mate| {
        let (_, lead, trail, _, _) = &mates[mate];
        reads_bases[mate].start + lead..reads_bases[mate].end - trail
    });
    let indel = mates.iter().any(|(_, _, _, cigar, _)| {
        cigar
            .iter()
            .any(|op| matches!(op.op_type(), CigarOpType::Insertion | CigarOpType::Deletion))
    });
    let molecule: Vec<u8> = molecule.iter().map(|&(_, b)| b).collect();
    let mut quals: [Vec<BaseQuality>; 2] = Default::default();
    let reads = [0, 1].map(|mate| {
        let (pos, _, _, cigar, mate_quals) = &mates[mate];
        let pos = HAPLOTYPE_START + pos - u32::try_from(segment.0).unwrap();
        let bases = &molecule[reads_bases[mate].clone()];
        quals[mate].clone_from(mate_quals);
        TestRead {
            quals: mate_quals.iter().map(|q| q.as_byte()).collect(),
            ..aligned(b"pair", pos, flags[mate], bases, cigar.clone())
        }
    });
    let reads = if tc.draw(gs::booleans()) { reads } else { [reads[1].clone(), reads[0].clone()] };
    ClippedPair {
        reads,
        segment,
        molecule: molecule.iter().map(|&b| Base::from(b)).collect(),
        reads_bases,
        aligned: aligned_bases,
        aligned_span,
        clipped_span,
        quals,
        indel,
    }
}

/// A read's bases and their qualities.
type BasesAndQuals = (Vec<Base>, Vec<BaseQuality>);

/// A [`ClippedPair`] as a cluster over both mates scores it, and as the
/// module doc says it should be when the store registers it: one read over
/// the molecule from the forward mate's first scored base to the last base
/// either mate scores, or, when the reverse mate's scored bases start past
/// the forward mate's, a gap, so the mate reaching further (of two ending together the one
/// starting earlier, then the earlier in the store). Only pairs the store registers. With it, the joined
/// read's bases and qualities, and what [`ClippedPair::joined`] says they
/// should be.
fn clipped_pair_case(tc: &hegel::TestCase) -> (PairCase, [Option<BasesAndQuals>; 2]) {
    let pair = tc.draw(clipped_pair());
    let params = drawn_params(tc);
    let reads = pair.reads.clone().map(|read| read.with_mapq(held_mapq(tc, &params)));
    let reference = &UNIQUE[pair.segment.0..=pair.segment.1];
    let seg = segment_at(u64::from(HAPLOTYPE_START), reference);
    let store = store_of(&reads, &params);
    let last = HAPLOTYPE_START + u32::try_from(reference.len()).unwrap() - 1;
    let mut engine =
        PileupEngine::new(store.prepare_for_pileup().input, span(HAPLOTYPE_START, last));
    let col = engine.pileups().expect("a column");
    let store = col.store();
    let mut spanning: Vec<RecordIdx> = col.records_overlapping(col.pos(), pos0(last)).collect();
    spanning.sort_unstable();
    assert_eq!(spanning.len(), 2, "both mates over the cluster");
    let registration = store.register_mate(spanning[0], &RegistrationParams::default());
    tc.assume(matches!(registration, MateRegistration::Registered(_)));
    let mut counts = PairCounts::default();
    let fragments = spanning_reads(
        store,
        spanning.iter().copied(),
        &seg,
        Overlaps::Join,
        &NO_FOCUS,
        &mut counts,
    );
    let placed = || fragments.iter().flat_map(|fragment| fragment.reads.iter());
    let scored: Vec<(u64, u64, RecordIdx, bool)> = placed()
        .map(|r| (r.start.as_u64(), r.end.as_u64(), r.rec.idx(), r.joined.is_some()))
        .collect();
    let joined = placed().find(|r| r.joined.is_some()).map(|r| r.bases_and_quals().expect("bases"));

    let ((forward, forward_span), (reverse, reverse_span)) = (pair.scored(0), pair.scored(1));
    let is_forward = |idx: RecordIdx| !store.record(idx).expect("a record").flags.is_reverse();
    let forward_idx = *spanning.iter().find(|&&idx| is_forward(idx)).expect("a forward mate");
    let reverse_idx = *spanning.iter().find(|&&idx| !is_forward(idx)).expect("a reverse mate");
    let mut expected_counts = [[0; PairOutcome::ALL.len()]; 2];
    let row = usize::from(pair.indel);
    let (expected, expected_joined) = if reverse.start > forward.end {
        expected_counts[row][PairOutcome::Unplaced.slot()] = 1;
        let span = |(first, last): (i64, i64)| (pair.genome(first), pair.genome(last));
        let placed = [(span(forward_span), forward_idx), (span(reverse_span), reverse_idx)];
        let [a, b] = if forward_idx < reverse_idx { placed } else { [placed[1], placed[0]] };
        let reach = |((start, end), _): &((u64, u64), RecordIdx)| (*end, std::cmp::Reverse(*start));
        let ((start, end), idx) = if reach(&b) > reach(&a) { b } else { a };
        (vec![(start, end, idx, false)], None)
    } else {
        expected_counts[row][PairOutcome::Joined.slot()] = 1;
        let end = if reverse.end <= forward.end {
            forward_span.1
        } else {
            forward_span.1.max(reverse_span.1)
        };
        let start = pair.genome(forward_span.0);
        let bases = forward.start..forward.end.max(reverse.end);
        (vec![(start, pair.genome(end), forward_idx, true)], Some(pair.joined(bases)))
    };
    let case = PairCase { scored, expected, counts: counts_of(&counts), expected_counts };
    (case, [joined, expected_joined])
}

/// A registered pair whose scored bases leave a gap on the segment is its
/// further mate; one that leaves none is one read over its scored molecule:
/// see [`clipped_pair_case`].
#[hegel::test(test_cases = crate::pinned::cases(2000))]
fn a_registered_pair_is_joined_unless_the_segment_leaves_a_gap(tc: hegel::TestCase) {
    let (case, _) = clipped_pair_case(&tc);
    assert_eq!(case.scored, case.expected);
}

/// A registered pair counts once, as unplaced when the segment leaves a gap
/// between its mates' scored bases and as joined otherwise, in the indel
/// row when either CIGAR has one.
#[hegel::test(test_cases = crate::pinned::cases(2000))]
fn a_registered_pair_counts_as_joined_or_unplaced(tc: hegel::TestCase) {
    let (case, _) = clipped_pair_case(&tc);
    assert_eq!(case.counts, case.expected_counts);
}

/// A registered pair's joined read is the molecule its mates score, each
/// base at the quality of the mate that scores it, or of both: see
/// [`ClippedPair::joined`].
#[hegel::test(test_cases = crate::pinned::cases(2000))]
fn a_registered_pairs_joined_read_is_its_scored_molecule(tc: hegel::TestCase) {
    let (_, [joined, expected]) = clipped_pair_case(&tc);
    assert_eq!(joined, expected);
}

/// Any base-quality floor and MAPQ minimum, the usual ones as often as
/// the rest. The pair-HMM reads every base whatever the floor.
fn drawn_params(tc: &hegel::TestCase) -> PileupMappingParams {
    use hegel::generators as gs;
    let threshold = |usual: u8| {
        if tc.draw(gs::booleans()) {
            tc.draw(gs::integers::<u8>().max_value(usual))
        } else {
            tc.draw(gs::integers::<u8>())
        }
    };
    let mut params = PileupMappingParams::default();
    params.variant_calling.quality.min_baseq = BaseQuality::from_byte(threshold(40));
    params.variant_calling.quality.min_mapq = MappingQuality::from_byte(threshold(60));
    params
}

/// A MAPQ the store holds under `params`: an available one at or above the
/// minimum, or the unavailable 255; the minimum, 60 and 255 drawn often.
fn held_mapq(tc: &hegel::TestCase, params: &PileupMappingParams) -> u8 {
    use hegel::generators as gs;
    let min = params.quality.min_mapq.as_byte();
    if tc.draw(gs::booleans()) {
        tc.draw(gs::sampled_from([min, min.max(60), 255].as_slice()))
    } else {
        tc.draw(gs::integers::<u8>().min_value(min))
    }
}

/// A fragment's row carries the lowest MAPQ of the mates scored for it,
/// 255 counting as 60: both mates of a pair, joined or, under
/// `--keep-overlapping-reads`, scored whole, and a read's own when it is
/// scored without its mate or stands for the pair. The mates come from the
/// drawn [`BrokenPair`], at any MAPQ the store holds, scored against an SNV
/// at the last first base of a read it scores.
#[hegel::test(test_cases = crate::pinned::cases(1000))]
fn a_fragment_is_scored_at_its_scored_mates_lowest_mapq(tc: hegel::TestCase) {
    let pair = tc.draw(broken_pair());
    let mut params = PileupMappingParams { engine: Engine::PairHmm, ..pair.params() };
    params.variant_calling.keep_overlapping_reads = tc.draw(hegel::generators::booleans());
    let unique = |mapq: u8| MappingQuality::from_byte(mapq).or_unique();
    let mapq_of = |&(pos, flags, _): &(u64, u16, bool)| {
        pair.reads
            .iter()
            .find(|r| (u64::from(r.pos), r.flags) == (pos, flags))
            .expect("a read")
            .mapq
    };
    let mates = || pair.reads.iter().filter(|r| r.flags & 0x900 == 0).map(|r| unique(r.mapq));
    let mut expected: Vec<u8> = pair
        .expected
        .iter()
        .map(|fragment| match fragment.as_slice() {
            [(_, _, true)] => mates().min().expect("two mates"),
            keys => keys.iter().map(|key| unique(mapq_of(key))).min().expect("a read"),
        })
        .collect();
    expected.sort_unstable();

    let segment = &UNIQUE[pair.segment.0 as usize..=pair.segment.1 as usize];
    let start = HAPLOTYPE_START + pair.segment.0;
    let seg = segment_at(u64::from(start), segment);
    let store = store_of(&pair.reads, &params);
    let end = HAPLOTYPE_START + pair.segment.1;
    let mut engine = PileupEngine::new(store.prepare_for_pileup().input, span(start, end));
    let (first, last) = (HAPLOTYPE_START + pair.cluster.0, HAPLOTYPE_START + pair.cluster.1);
    let mut col = engine.pileups().expect("a column");
    while col.pos().as_u64() < u64::from(first) {
        col = engine.pileups().expect("a column over the cluster");
    }
    // At the last first base of a scored read, inside the window.
    let here = pair.expected.iter().flatten().map(|&(pos, _, _)| pos).max().expect("a read");
    let at = usize::try_from(here - u64::from(HAPLOTYPE_START)).unwrap();
    let other = if UNIQUE[at] == b'A' { Base::C } else { Base::A };
    let anchor = pos0(u32::try_from(here).unwrap());
    let events = [Event { anchor, allele: Allele::Base(other) }].into_iter().collect();
    let context = ClusterContext {
        store: col.store(),
        segment: &seg,
        params: &params,
        mask: default(),
        rows: RefCell::default(),
    };
    let spanning = col.records_overlapping(pos0(first), pos0(last));
    let scores = haplotype_scores(&context, spanning, events, &mut HaplotypeScratch::default())
        .expect("scores");
    let mut rows: Vec<u8> = scores.reads().iter().map(|r| r.mapq.or_unique()).collect();
    rows.sort_unstable();
    assert_eq!(rows, expected);
}

/// Half the band an SNV-only cluster scores in: `Band::DEFAULT_WIDTH` 46,
/// rounded up to a multiple of eight, halved.
const SNV_HALF_BAND: i64 = 24;

impl IndelPair {
    /// The joined read's length less the window's, from the mates' CIGARs:
    /// the window runs from the forward mate's first base, clip included, to
    /// the last template base either mate puts on the genome. The kernel
    /// starts the read within half a band of the window's first base and must
    /// end it inside the window, so past half a band no path explains it.
    fn joined_excess(&self) -> i64 {
        let soft_clip = |op: Option<&CigarOp>| {
            op.filter(|op| op.op_type() == CigarOpType::SoftClip)
                .map_or(0, |op| i64::from(op.len()))
        };
        let [forward, reverse] = &self.reads;
        let last = |read: &TestRead| {
            i64::from(read.pos + read.ref_span()) - 1 + soft_clip(read.cigar.last())
        };
        let adapter = i64::try_from(forward.bases.len() - self.forward_quals.len()).unwrap();
        let forward_last = last(forward) - adapter;
        let end = if self.forward_quals.len() == self.molecule.len() {
            forward_last
        } else {
            forward_last.max(last(reverse))
        };
        let start = i64::from(forward.pos) - soft_clip(forward.cigar.first());
        i64::try_from(self.molecule.len()).unwrap() - (end - start + 1)
    }
}

/// Each kernel row of a joined read that no haplotype explains is dropped
/// and counted once in `unexplained_joined_rows`, under whether either
/// mate's CIGAR has an indel; the fragment is scored while a row is left. A
/// joined read the kernel gets as one row is dropped exactly when it is more
/// than half a band longer than its window ([`IndelPair::joined_excess`]).
/// Pairs cut from a molecule with an indel of up to 40 bases, scored against
/// an SNV at the forward mate's first base.
#[hegel::test(test_cases = crate::pinned::cases(1000))]
fn an_unexplained_joined_read_is_counted_and_dropped(tc: hegel::TestCase) {
    let pair = tc.draw(indel_pair(40));
    tc.assume(pair.joined().is_some());
    assert_unexplained_joined_rows_dropped(&pair);
}

/// A 38-base `C` insertion both mates align gapless, the reverse mate 36
/// bases left of the forward one, with the SNV in a homopolymer of 266 `A`s:
/// the tract widens the cluster's focus, so the joined read is cut into two
/// rows, and only the one placed by the reverse mate is unexplained.
#[test]
fn a_joined_read_cut_beside_a_homopolymer_keeps_its_explained_row() {
    let reference = [&[b'A'; 266][..], b"C", &[b'A'; 32], b"C", &[b'A'; 220]].concat();
    let after = [&b"C"[..], &[b'A'; 32], b"CA"].concat();
    let molecule: Vec<Aligned> = (263..)
        .map(Some)
        .zip(*b"AAA")
        .chain(std::iter::repeat_n((None, b'C'), 38))
        .chain((266..).map(Some).zip(after))
        .collect();
    let bases = |part: &[Aligned]| part.iter().map(|&(_, b)| b).collect::<Vec<_>>();
    let gapless = |len| vec![CigarOp::new(CigarOpType::Match, len)];
    let unavailable = |read: TestRead| TestRead {
        quals: vec![BaseQuality::UNAVAILABLE.as_byte(); read.bases.len()],
        ..read
    };
    let forward =
        aligned(b"pair", HAPLOTYPE_START + 263, 163, &bases(&molecule[..75]), gapless(75));
    let reverse = aligned(b"pair", HAPLOTYPE_START + 227, 83, &bases(&molecule[2..]), gapless(74));
    let pair = IndelPair {
        reads: [unavailable(forward), unavailable(reverse)],
        reference,
        molecule,
        aligned_at: Vec::new(),
        over: (HAPLOTYPE_START + 227, HAPLOTYPE_START + 263),
        forward_quals: vec![BaseQuality::UNAVAILABLE; 75],
        reverse_quals: vec![BaseQuality::UNAVAILABLE; 74],
    };
    assert!(pair.joined().is_some(), "the mates register");
    assert_unexplained_joined_rows_dropped(&pair);
}

/// [`an_unexplained_joined_read_is_counted_and_dropped`] for one pair.
fn assert_unexplained_joined_rows_dropped(pair: &IndelPair) {
    let first = pair.reads[0].pos;
    let at = usize::try_from(first - HAPLOTYPE_START).unwrap();
    let other = if pair.reference[at] == b'A' { Base::C } else { Base::A };
    let event = Event { anchor: pos0(first), allele: Allele::Base(other) };
    // The focus `prepare_cluster` cuts by: the SNV widened over every tandem
    // run reaching it, within the reads' window.
    let window: Vec<Base> = pair.reference.iter().map(|&b| Base::from(b)).collect();
    let span = event_span(&window, &event, pos0(HAPLOTYPE_START)).expect("a span");
    let in_window = |pos: Pos0| i32::try_from(pos.as_u64() - u64::from(HAPLOTYPE_START)).unwrap();
    let reads = placed_with(&pair.reference, &pair.reads, pair.over, Overlaps::Join, |r| {
        (in_window(r.start), in_window(r.end))
    });
    let reads = || reads.iter().flatten();
    let start = reads().map(|&(start, _)| start).min().expect("a read");
    let end = reads().map(|&(_, end)| end).max().expect("a read");
    let focus = (*span.start()).max(start)..=(*span.end()).min(end);
    let events = [event].into_iter().collect();
    let indels = if pair.reads.iter().any(|r| {
        r.cigar
            .iter()
            .any(|op| matches!(op.op_type(), CigarOpType::Insertion | CigarOpType::Deletion))
    }) {
        pair_hmm::MateIndels::Indel
    } else {
        pair_hmm::MateIndels::Gapless
    };
    let dropped = pair.joined_excess() > SNV_HALF_BAND;
    let counted = || {
        [pair_hmm::MateIndels::Gapless, pair_hmm::MateIndels::Indel]
            .map(pair_hmm::unexplained_joined_rows)
    };
    let before = counted();
    let scores = scores_on(&pair.reference, &pair.reads, events, pair.over);
    let after = counted();
    let scored = scores.map_or(0, |scores| scores.reads().len());
    let built: usize = placed_with(&pair.reference, &pair.reads, pair.over, Overlaps::Join, |r| {
        r.haplotype_rows(pos0(HAPLOTYPE_START), &focus, &mut BuiltRows::default()).len()
    })
    .into_iter()
    .flatten()
    .sum();
    let slot = usize::from(indels == pair_hmm::MateIndels::Indel);
    let counted = [after[0] - before[0], after[1] - before[1]];
    assert_eq!(counted[1 - slot], 0, "counted under the other class");
    let dropped_rows = usize::try_from(counted[slot]).unwrap();
    assert_eq!(scored, usize::from(dropped_rows < built), "{dropped_rows} of {built} rows dropped");
    if built == 1 {
        assert_eq!(dropped_rows, usize::from(dropped), "excess {}", pair.joined_excess());
    }
}

/// Why a mate of a pair is not scored with it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MissingMate {
    /// Nothing missing: the pair is one fragment, counted once.
    None,
    /// The record names its mate on another contig: the store links neither.
    OtherContig,
    /// The record is secondary, or supplementary: the store links neither.
    Secondary,
    Supplementary,
    /// Below the MAPQ minimum: not in the store.
    LowMapq,
    /// Its aligned bases leave the segment: not placed.
    OffSegment,
    /// It does not reach the cluster.
    OutsideCluster,
    /// Nothing missing, and a supplementary record of the reverse read lies
    /// over the cluster too: the store links it to nothing.
    ExtraSupplementary,
    /// The mates read different strands: the reverse one, reaching further,
    /// stands for the pair.
    OtherStrand,
}

/// A gapless pair on [`UNIQUE`] overlapping by at least 30 bases, the
/// reverse mate reaching at least 5 past the forward one, which nothing
/// keeps from registering, with one mate made `missing`, under any
/// base-quality floor and MAPQ minimum, every read the store holds at a
/// MAPQ above it.
#[derive(Debug)]
struct BrokenPair {
    reads: Vec<TestRead>,
    /// The base-quality floor and MAPQ minimum.
    thresholds: (BaseQuality, MappingQuality),
    /// Inclusive ranges of [`UNIQUE`], placed at [`HAPLOTYPE_START`].
    segment: (u32, u32),
    cluster: (u32, u32),
    /// The records each fragment should score, as `(pos, flags, joined)`.
    expected: FragmentKeys,
    /// The pairs it should count.
    counted: OutcomeCounts,
}

/// Each fragment's records, as `(pos, flags, joined)`.
type FragmentKeys = Vec<Vec<(u64, u16, bool)>>;

/// Pairs by outcome, as [`counts_of`] reads them.
type OutcomeCounts = [[u64; PairOutcome::ALL.len()]; 2];

#[hegel::composite]
fn broken_pair(tc: &hegel::TestCase) -> BrokenPair {
    use hegel::generators as gs;
    let int = |low: u32, high: u32| tc.draw(gs::integers::<u32>().min_value(low).max_value(high));
    let (f0, f_len) = (int(0, 40), int(40, 80));
    let r0 = int(f0 + 5, f0 + f_len - 30);
    let r_len = int(f0 + f_len - r0 + 5, 100);
    let (f_end, r_end) = (f0 + f_len - 1, r0 + r_len - 1);
    let missing = tc.draw(gs::sampled_from(
        [
            MissingMate::None,
            MissingMate::OtherContig,
            MissingMate::Secondary,
            MissingMate::Supplementary,
            MissingMate::LowMapq,
            MissingMate::OffSegment,
            MissingMate::OutsideCluster,
            MissingMate::ExtraSupplementary,
            MissingMate::OtherStrand,
        ]
        .as_slice(),
    ));
    let mut params = drawn_params(tc);
    if missing == MissingMate::LowMapq && params.quality.min_mapq.as_byte() == 0 {
        params.variant_calling.quality.min_mapq =
            MappingQuality::from_byte(tc.draw(gs::integers::<u8>().min_value(1)));
    }
    let broken_forward = tc.draw(gs::booleans());
    let (forward_flags, reverse_flags) =
        if tc.draw(gs::booleans()) { (99u16, 147u16) } else { (163, 83) };
    let read = |pos: u32, len: u32, flags: u16| {
        mate_on(UNIQUE, b"pair", HAPLOTYPE_START + pos, len, flags)
            .with_mapq(held_mapq(tc, &params))
    };
    let mut forward = read(f0, f_len, forward_flags);
    let mut reverse = read(r0, r_len, reverse_flags);
    let last = u32::try_from(UNIQUE.len()).unwrap() - 1;
    let (mut segment, mut cluster) = ((0, last), (f0, r_end));
    let broken = if broken_forward { &mut forward } else { &mut reverse };
    match missing {
        MissingMate::None | MissingMate::ExtraSupplementary => {}
        MissingMate::OtherContig => broken.mate_tid = 1,
        MissingMate::Secondary => broken.flags |= 0x100,
        MissingMate::Supplementary => broken.flags |= 0x800,
        MissingMate::LowMapq => {
            let below = params.quality.min_mapq.as_byte() - 1;
            broken.mapq = tc.draw(gs::integers::<u8>().max_value(below));
        }
        // Read 1 and read 2 of one strand become two of read 1's, or of read 2's.
        MissingMate::OtherStrand => reverse.flags = if forward_flags == 99 { 83 } else { 147 },
        MissingMate::OffSegment if broken_forward => segment.0 = int(f0 + 1, r0),
        MissingMate::OffSegment => segment.1 = int(f_end, r_end - 1),
        MissingMate::OutsideCluster if broken_forward => cluster = (f_end + 1, r_end),
        MissingMate::OutsideCluster => cluster = (f0, r0 - 1),
    }
    let cluster = (cluster.0.max(segment.0), cluster.1.min(segment.1));
    let key = |read: &TestRead, joined: bool| (u64::from(read.pos), read.flags, joined);
    let (mut expected, counted) = match missing {
        MissingMate::None | MissingMate::ExtraSupplementary => {
            let mut joined = [[0; PairOutcome::ALL.len()]; 2];
            joined[0][PairOutcome::Joined.slot()] = 1;
            (vec![vec![key(&forward, true)]], joined)
        }
        MissingMate::OtherContig | MissingMate::Secondary | MissingMate::Supplementary => {
            (vec![vec![key(&forward, false)], vec![key(&reverse, false)]], default())
        }
        MissingMate::LowMapq | MissingMate::OffSegment | MissingMate::OutsideCluster => {
            let kept = if broken_forward { &reverse } else { &forward };
            (vec![vec![key(kept, false)]], default())
        }
        MissingMate::OtherStrand => {
            let mut strands = [[0; PairOutcome::ALL.len()]; 2];
            strands[0][PairOutcome::Strands.slot()] = 1;
            (vec![vec![key(&reverse, false)]], strands)
        }
    };
    let mut reads = vec![forward, reverse];
    if missing == MissingMate::ExtraSupplementary {
        let pos = int(f0, r_end - 29);
        let supplementary = read(pos, 30, reverse_flags | 0x800);
        expected.push(vec![key(&supplementary, false)]);
        reads.push(supplementary);
    }
    expected.sort();
    let order = tc.draw(gs::integers::<usize>().max_value(reads.len() - 1));
    reads.rotate_left(order);
    let thresholds = (params.quality.min_baseq, params.quality.min_mapq);
    BrokenPair { reads, thresholds, segment, cluster, expected, counted }
}

/// A [`BrokenPair`] as a cluster scores it: each fragment's records, as
/// `(pos, flags, joined)`, sorted, and the pairs it counted.
fn broken_pair_case(tc: &hegel::TestCase) -> (BrokenPair, FragmentKeys, OutcomeCounts) {
    let pair = tc.draw(broken_pair());
    let segment = &UNIQUE[pair.segment.0 as usize..=pair.segment.1 as usize];
    let start = HAPLOTYPE_START + pair.segment.0;
    let seg = segment_at(u64::from(start), segment);
    let store = store_of(&pair.reads, &pair.params());
    let end = HAPLOTYPE_START + pair.segment.1;
    let mut engine = PileupEngine::new(store.prepare_for_pileup().input, span(start, end));
    let (first, last) = (HAPLOTYPE_START + pair.cluster.0, HAPLOTYPE_START + pair.cluster.1);
    let mut counts = PairCounts::default();
    let mut scored = Vec::new();
    // The first column at or after the cluster's start: a mate the store
    // does not hold may leave none at the start itself.
    while let Some(col) = engine.pileups() {
        if col.pos().as_u64() >= u64::from(first) {
            let spanning = col.records_overlapping(pos0(first), pos0(last));
            scored =
                spanning_reads(col.store(), spanning, &seg, Overlaps::Join, &NO_FOCUS, &mut counts)
                    .iter()
                    .map(|fragment| {
                        let key = |r: &PlacedRead<'_>| {
                            (r.rec.pos.as_u64(), r.rec.flags.raw(), r.joined.is_some())
                        };
                        fragment.reads.iter().map(key).collect::<Vec<_>>()
                    })
                    .collect();
            break;
        }
    }
    scored.sort();
    (pair, scored, counts_of(&counts))
}

/// A read whose mate is not scored with it, because the store does not link
/// them (the mate on another contig, either one secondary or
/// supplementary), does not hold the mate (below the MAPQ minimum), cannot
/// place it on the segment, or the mate does not reach the cluster, is a
/// fragment of its own; a supplementary record beside a pair is a fragment
/// of its own and leaves the pair one fragment; of mates on different
/// strands the one reaching further is the fragment.
#[hegel::test(test_cases = crate::pinned::cases(1000))]
fn a_read_without_its_mate_is_a_fragment_of_its_own(tc: hegel::TestCase) {
    let (pair, scored, _) = broken_pair_case(&tc);
    assert_eq!(scored, pair.expected);
}

/// A read without its mate counts no pair; a pair beside a supplementary
/// record of one of its reads counts once, as joined without an indel;
/// mates on different strands count once as such.
#[hegel::test(test_cases = crate::pinned::cases(1000))]
fn a_read_without_its_mate_counts_no_pair(tc: hegel::TestCase) {
    let (pair, _, counted) = broken_pair_case(&tc);
    assert_eq!(counted, pair.counted);
}
