use super::*;
use crate::call::variant_calling::ReadMaskParams;
use crate::call_reads::hts_utils::tests::{test_record_with_cigar, test_segment};
use hegel::{TestCase, generators as gs};

const DIRECTIONS: [ReadDirection; 2] = [ReadDirection::Forward, ReadDirection::Reverse];
const STRANDS: [Strand; 2] = [Strand::OT, Strand::OB];

fn calls(methylated: u64, unmethylated: u64) -> Calls {
    Calls { methylated, unmethylated }
}

/// `P(X >= k)` or `P(X <= k)` for `X ~ Binomial(n, p)`, summed term by term.
#[expect(clippy::cast_precision_loss, reason = "test counts are small")]
fn binomial_tail(n: u64, p: f64, terms: impl Iterator<Item = u64>) -> f64 {
    use statrs::function::factorial::ln_binomial;
    terms
        .map(|i| (ln_binomial(n, i) + i as f64 * p.ln() + (n - i) as f64 * (1.0 - p).ln()).exp())
        .sum()
}

/// The interval's bounds are where the observed count becomes as unlikely as
/// the confidence allows, on either side: the definition of Clopper–Pearson.
#[hegel::test]
fn clopper_pearson_bounds_solve_the_binomial_tails(tc: TestCase) {
    let n = tc.draw(gs::integers::<u64>().min_value(1).max_value(300));
    let k = tc.draw(gs::integers::<u64>().max_value(n));
    let (low, high) = clopper_pearson(calls(k, n - k));
    let tail = (1.0 - CONFIDENCE) / 2.0;

    assert!(0.0 <= low && low < high && high <= 1.0, "({low}, {high}) for {k}/{n}");
    if k == 0 {
        assert!(low.abs() < f64::EPSILON);
    } else {
        let above = binomial_tail(n, low, k..=n);
        assert!((above - tail).abs() < tail * 1e-6, "P(X >= {k}) = {above} at {low}");
    }
    if k == n {
        assert!((high - 1.0).abs() < f64::EPSILON);
    } else {
        let below = binomial_tail(n, high, 0..=k);
        assert!((below - tail).abs() < tail * 1e-6, "P(X <= {k}) = {below} at {high}");
    }
}

#[test]
fn clopper_pearson_matches_r_for_no_successes() {
    // binom.test(0, 10, conf.level = 0.999)$conf.int: 0 and 1 - 0.0005^(1/10)
    let (low, high) = clopper_pearson(calls(0, 10));
    assert!(low.abs() < f64::EPSILON);
    assert!((high - (1.0 - 0.0005_f64.powf(0.1))).abs() < 1e-12, "{high}");
}

fn profile(betas: &[(u32, u64, u64)]) -> Profile {
    let mut profile = Profile::default();
    for &(distance, methylated, unmethylated) in betas {
        for _ in 0..methylated {
            profile.add(distance, true);
        }
        for _ in 0..unmethylated {
            profile.add(distance, false);
        }
    }
    profile
}

#[test]
fn an_even_profile_needs_no_cutoff() {
    let even: Vec<_> = (0..100).map(|distance| (distance, 80, 20)).collect();
    assert_eq!(profile(&even).cutoff(), 0);
}

#[test]
fn a_profile_of_fewer_than_three_distances_needs_no_cutoff() {
    assert_eq!(profile(&[(0, 0, 100), (1, 100, 0)]).cutoff(), 0);
}

#[test]
fn a_cutoff_covers_every_biased_distance_at_the_end() {
    let mut points: Vec<_> = (0..100).map(|distance| (distance, 80, 20)).collect();
    for point in points.iter_mut().take(4) {
        *point = (point.0, 10, 90);
    }
    assert_eq!(profile(&points).cutoff(), 4);
}

/// A distance no call was made at is no point of the profile, and the cutoff
/// is still a distance, not a rank.
#[test]
fn a_cutoff_is_a_distance_where_calls_are_missing() {
    let points: Vec<_> = [(1, 5, 95), (3, 5, 95)]
        .into_iter()
        .chain((10..100).map(|distance| (distance, 80, 20)))
        .collect();
    assert_eq!(profile(&points).cutoff(), 4);
}

/// The report's bug: reads of different lengths, whose 3' ends a profile
/// measured from the 5' end smears over many positions. Every read here is
/// unmethylated exactly where `call` would mask it with `truth`, so the
/// cutoffs must be `truth` again: for the slot measured, and none elsewhere.
///
/// Lengths stay above twice the bias plus half the longest read, so the
/// other end's bias never reaches the half of a profile its cutoff is looked
/// for in.
#[hegel::test]
fn cutoffs_mask_what_call_masks_in_reads_of_any_length(tc: TestCase) {
    let strand = tc.draw(gs::sampled_from(STRANDS.as_slice()));
    let direction = tc.draw(gs::sampled_from(DIRECTIONS.as_slice()));
    let truth = ReadMask {
        from_start: tc.draw(gs::integers::<u32>().max_value(8)),
        from_end: tc.draw(gs::integers::<u32>().max_value(8)),
    };
    let reads = tc.draw(gs::integers::<usize>().min_value(20).max_value(40));
    let lengths: Vec<u32> = tc.draw(
        gs::vecs(gs::integers::<u32>().min_value(100).max_value(150))
            .min_size(reads)
            .max_size(reads),
    );

    let mate = Mate::of(strand, direction);
    let setting = |mask| match mate {
        Mate::R1 => ReadMaskSetting { r1: mask, ..ReadMaskSetting::default() },
        Mate::R2 => ReadMaskSetting { r2: mask, ..ReadMaskSetting::default() },
    };
    let truth_params = match strand {
        Strand::OT => ReadMaskParams::new(setting(truth), ReadMaskSetting::default()),
        Strand::OB => ReadMaskParams::new(ReadMaskSetting::default(), setting(truth)),
    };

    let mut counts = MBiasCounts::default();
    for len in lengths {
        for qpos in 0..len {
            let kept = truth_params.filter_fields(strand, direction, qpos, len);
            counts.add(strand, direction, len, qpos, kept).expect("qpos lies in the read");
        }
    }

    let cutoffs = counts.cutoffs();
    let expected = match strand {
        Strand::OT => Cutoffs { ot: setting(truth), ob: ReadMaskSetting::default() },
        Strand::OB => Cutoffs { ot: ReadMaskSetting::default(), ob: setting(truth) },
    };
    assert_eq!(cutoffs, expected);
}

#[hegel::test]
fn merging_counts_equals_counting_together(tc: TestCase) {
    let calls_drawn = tc.draw(gs::integers::<usize>().max_value(30));
    let mut together = MBiasCounts::default();
    let mut halves = [MBiasCounts::default(), MBiasCounts::default()];
    for _ in 0..calls_drawn {
        let strand = tc.draw(gs::sampled_from(STRANDS.as_slice()));
        let direction = tc.draw(gs::sampled_from(DIRECTIONS.as_slice()));
        let len = tc.draw(gs::integers::<u32>().min_value(1).max_value(40));
        let qpos = tc.draw(gs::integers::<u32>().max_value(len - 1));
        let methylated = tc.draw(gs::booleans());
        let half = tc.draw(gs::sampled_from([0_usize, 1].as_slice()));
        together.add(strand, direction, len, qpos, methylated).expect("qpos lies in the read");
        halves
            .get_mut(half)
            .expect("two halves")
            .add(strand, direction, len, qpos, methylated)
            .expect("qpos lies in the read");
    }
    let [mut merged, other] = halves;
    merged.merge(other);
    assert_eq!(merged.ot.r1.five_prime.points(), together.ot.r1.five_prime.points());
    assert_eq!(merged.ob.r2.three_prime.points(), together.ob.r2.three_prime.points());
    assert_eq!(merged.cutoffs(), together.cutoffs());
}

/// Reference CpGs at 0-based 102 and 106 of `test_segment`, which starts at 100.
const REFERENCE: &[u8] = b"AACGAACGAA";
/// The read over `REFERENCE`: methylated at the first CpG, not at the second.
const ALIGNED: &[u8] = b"AATGAACGAA";

fn distances(profile: &Profile) -> Vec<(u32, u64, u64)> {
    profile
        .points()
        .iter()
        .map(|point| (point.distance, point.calls.methylated, point.calls.unmethylated))
        .collect()
}

/// Soft clips count towards both distances, as they do for `--nOT`/`--nOB`.
#[test]
fn a_forward_read_counts_its_soft_clips() -> Result<()> {
    let segment = test_segment(REFERENCE);
    let sequence = [b"GGG".as_slice(), ALIGNED].concat();
    // F1R2, first in pair: OT, read 1
    let record = test_record_with_cigar(b"forward", 99, 100, "3S10M", &sequence);

    let mut counts = MBiasCounts::default();
    ReadSelection::default().count_record(&mut counts, &record, &segment, &FxHashMap::default())?;

    // qpos 5 and 9 of 13 bases
    assert_eq!(distances(&counts.ot.r1.five_prime), [(5, 1, 0), (9, 0, 1)]);
    assert_eq!(distances(&counts.ot.r1.three_prime), [(3, 0, 1), (7, 1, 0)]);
    assert_eq!(counts.ot.r2, EndProfiles::default());
    assert_eq!(counts.ob, MateProfiles::default());
    Ok(())
}

/// A reverse read's 5' end is the end of its stored sequence, its own length
/// away, so the clip after the alignment is at its 5' end.
#[test]
fn a_reverse_read_is_measured_from_its_own_ends() -> Result<()> {
    let segment = test_segment(REFERENCE);
    let sequence = [ALIGNED, b"GGGG".as_slice()].concat();
    // F1R2, second in pair: OT, read 2
    let record = test_record_with_cigar(b"reverse", 147, 100, "10M4S", &sequence);

    let mut counts = MBiasCounts::default();
    ReadSelection::default().count_record(&mut counts, &record, &segment, &FxHashMap::default())?;

    // qpos 2 and 6 of 14 bases
    assert_eq!(distances(&counts.ot.r2.five_prime), [(7, 0, 1), (11, 1, 0)]);
    assert_eq!(distances(&counts.ot.r2.three_prime), [(2, 1, 0), (6, 0, 1)]);
    assert_eq!(counts.ot.r1, EndProfiles::default());
    Ok(())
}

#[test]
fn a_read_call_would_not_count_is_not_counted() -> Result<()> {
    let segment = test_segment(REFERENCE);
    // Not properly paired, so the default include flags reject it
    let record = test_record_with_cigar(b"unpaired", 1 | 64 | 32, 100, "10M", ALIGNED);

    let mut counts = MBiasCounts::default();
    ReadSelection::default().count_record(&mut counts, &record, &segment, &FxHashMap::default())?;

    assert_eq!(counts, MBiasCounts::default());
    Ok(())
}

#[test]
fn the_table_lists_every_distance_with_calls() -> Result<()> {
    let mut counts = MBiasCounts::default();
    counts.add(Strand::OB, ReadDirection::Forward, 10, 2, true)?;
    counts.add(Strand::OB, ReadDirection::Forward, 10, 2, false)?;

    let mut table = Vec::new();
    counts.write_table(&mut table)?;
    let table = String::from_utf8(table)?;
    let lines: Vec<_> = table.lines().collect();

    assert_eq!(
        lines.first().copied(),
        Some("strand\tread\tend\tdistance\tmethylated\tunmethylated\tbeta\tci_low\tci_high")
    );
    let rows: Vec<Vec<&str>> =
        lines.iter().skip(1).map(|line| line.split('\t').take(7).collect()).collect();
    assert_eq!(
        rows,
        [["OB", "R2", "5p", "2", "1", "1", "0.5"], ["OB", "R2", "3p", "7", "1", "1", "0.5"]]
    );
    Ok(())
}
