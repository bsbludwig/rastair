use super::*;
use crate::call::test_helpers::pos0;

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

fn deleted(bases: &[u8]) -> IndelAllele {
    IndelAllele::Deletion(bases.iter().map(|&b| Base::from(b)).collect())
}

/// A column at `pos` whose reads carry `alleles`, each on `total` reads.
fn indel_column(pos: u32, alleles: &[(IndelAllele, u32)]) -> PileupMetrics {
    let mut column = crate::call::tests::fixtures::column(pos, Base::A, &[], None, &[]);
    let alleles = alleles
        .iter()
        .map(|(allele, total)| IndelAlleleCounts { allele: allele.clone(), total: *total })
        .collect();
    let counts = IndelCounts { alleles };
    column.indel_data = Some(Box::new(IndelData { counts, scored: None }));
    column
}

fn events_of(columns: &[PileupMetrics]) -> Vec<(u32, IndelAllele)> {
    cluster_candidates(columns.iter(), CandidateFloor { min_reads: 2 })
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

/// Indel columns chain while each is within `CLUSTER_GAP` of the last.
#[test]
fn indel_columns_chain_within_the_cluster_gap() {
    let columns = [
        indel_column(100, &[(deleted(b"T"), 5)]),
        indel_column(115, &[(deleted(b"G"), 4)]),
        indel_column(135, &[(deleted(b"G"), 4)]),
        indel_column(200, &[(deleted(b"TT"), 3)]),
    ];
    let chains: Vec<&[usize]> = vec![&[0, 1, 2], &[3]];
    assert_eq!(cluster_chains(&columns, &[0, 1, 2, 3]), chains);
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
        events: cluster_candidates(columns.get(1).into_iter(), CandidateFloor { min_reads: 2 }),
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
            let spanning = col.records_overlapping(here, here);
            let scratch = &mut HaplotypeScratch::default();
            let context =
                ClusterContext { store: col.store(), segment: &seg, params: &params, mask };
            return haplotype_scores(&context, spanning, events, scratch);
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

/// Each read the pair-HMM would score over `first..=last` of
/// [`HAPLOTYPE_SEQ`] placed at `start`, fragment by fragment, by name.
fn placed_fragments_over(
    reads: &[TestRead],
    start: u32,
    (first, last): (u32, u32),
    keep_overlap: bool,
) -> Vec<Vec<Placed>> {
    let seg = segment_at(u64::from(start), HAPLOTYPE_SEQ);
    let params = PileupMappingParams::default();
    let store = store_of(reads, &params);
    let end = start + u32::try_from(HAPLOTYPE_SEQ.len()).unwrap() - 1;
    let mut engine = PileupEngine::new(store.prepare_for_pileup().input, span(start, end));
    let mut placed = Vec::new();
    while let Some(col) = engine.pileups() {
        if col.pos().as_u64() == u64::from(first) {
            let spanning = col.records_overlapping(col.pos(), pos0(last));
            placed = spanning_reads(col.store(), spanning, &seg, keep_overlap)
                .iter()
                .map(|fragment| {
                    fragment
                        .reads
                        .iter()
                        .map(|r| {
                            let (bases, _) = r.bases_and_quals().expect("bases");
                            (r.start.as_u64(), r.end.as_u64(), bases, r.rec.qname().to_vec())
                        })
                        .collect::<Vec<Placed>>()
                })
                .collect();
        }
    }
    placed.sort_by(|a, b| a.first().map(|r| &r.3).cmp(&b.first().map(|r| &r.3)));
    placed
}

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
            placed = spanning_reads(col.store(), col.records_overlapping(here, here), &seg, false)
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

/// Both mates of a pair are one fragment. Where they overlap they are one
/// read, read 1's bases and then read 2's beyond them on whichever side it
/// reaches past, and read 1 alone when it covers read 2; apart, they are
/// two reads of the fragment; a read without a mate is its own fragment.
#[test]
fn a_fragment_is_its_mates_joined_where_they_overlap() {
    let reads = [
        mate(b"right", HAPLOTYPE_START, 20, 99),
        mate(b"right", HAPLOTYPE_START + 10, 30, 147),
        mate(b"inside", HAPLOTYPE_START + 2, 40, 99),
        mate(b"inside", HAPLOTYPE_START + 12, 20, 147),
        mate(b"before", HAPLOTYPE_START + 15, 30, 83),
        mate(b"before", HAPLOTYPE_START + 5, 20, 163),
        mate(b"apart", HAPLOTYPE_START, 15, 99),
        mate(b"apart", HAPLOTYPE_START + 30, 20, 147),
        mate(b"solo", HAPLOTYPE_START + 5, 20, 0),
    ];
    let over = (HAPLOTYPE_START + 10, HAPLOTYPE_START + 35);
    let placed = placed_fragments_over(&reads, HAPLOTYPE_START, over, false);
    assert_eq!(
        placed,
        [
            vec![
                (1000, 1014, seq(0..15), b"apart".to_vec()),
                (1030, 1049, seq(30..50), b"apart".to_vec())
            ],
            vec![(1005, 1044, seq(5..45), b"before".to_vec())],
            vec![(1002, 1041, seq(2..42), b"inside".to_vec())],
            vec![(1000, 1039, seq(0..40), b"right".to_vec())],
            vec![(1005, 1024, seq(5..25), b"solo".to_vec())],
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
    let placed = placed_fragments_over(&reads, HAPLOTYPE_START, at, true);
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

/// A pair is joined at the shift where its sequences agree, not where the
/// aligner put read 2: a misplaced read 2 still joins without a gap,
/// sequencing errors in the overlap are tolerated (the better-quality base
/// wins, neither when they are as good), a
/// read 2 reaching past read 1 on both sides adds bases on both, and mates
/// whose sequences never agree are not joined: the one reaching further is
/// scored.
#[test]
fn a_pair_is_joined_where_its_sequences_agree() {
    let joined = |reads: &[TestRead]| {
        let at = (HAPLOTYPE_START + 15, HAPLOTYPE_START + 15);
        let mut placed = placed_fragments_over(reads, HAPLOTYPE_START, at, false);
        assert_eq!(placed.len(), 1, "one fragment");
        assert_eq!(placed[0].len(), 1, "one read");
        let (start, end, bases, _) = placed.remove(0).remove(0);
        (start, end, bases)
    };
    let read_1 = || mate(b"pair", HAPLOTYPE_START, 20, 99);

    let mut misplaced = mate(b"pair", HAPLOTYPE_START + 10, 30, 147);
    misplaced.pos = HAPLOTYPE_START + 13;
    assert_eq!(joined(&[read_1(), misplaced]), (1000, 1042, seq(0..40)));

    let wrong = if seq(15..16) == [Base::A] { Base::C } else { Base::A };
    let erroneous = |qual: u8| {
        mate(b"pair", HAPLOTYPE_START + 10, 30, 147).with_qual(qual).with_base_at(5, wrong)
    };
    let mut unknown = seq(0..40);
    unknown[15] = Base::Unknown;
    assert_eq!(joined(&[read_1(), erroneous(40)]), (1000, 1039, unknown), "as good: neither");
    assert_eq!(joined(&[read_1(), erroneous(20)]), (1000, 1039, seq(0..40)), "worse: read 1's");
    let mut wrong_on_1 = seq(0..40);
    wrong_on_1[15] = wrong;
    assert_eq!(
        joined(&[read_1().with_qual(20), erroneous(40)]),
        (1000, 1039, wrong_on_1),
        "better: read 2's"
    );

    let inner = mate(b"pair", HAPLOTYPE_START + 10, 20, 99);
    let outer = mate(b"pair", HAPLOTYPE_START, 40, 147);
    assert_eq!(joined(&[inner, outer]), (1000, 1039, seq(0..40)));

    let mut stranger = mate(b"pair", HAPLOTYPE_START + 10, 30, 147);
    stranger.bases = vec![Base::A; 30];
    assert_eq!(joined(&[read_1(), stranger]), (1010, 1039, vec![Base::A; 30]));
}

/// A pair is one row of the scores, named by its qname, at the lower of its
/// mates' MAPQ.
#[test]
fn a_pair_is_one_row_at_its_lower_mapq() {
    let reads: Vec<TestRead> = (0..4)
        .flat_map(|i| {
            let name = format!("pair{i}");
            [
                haplotype_read(name.as_bytes(), HAPLOTYPE_START + i, 30, 99).with_mapq(60),
                haplotype_read(name.as_bytes(), HAPLOTYPE_START + 20 + i, 30, 147).with_mapq(30),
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
