//! What `call` writes into a record's fields, end to end, on simulated reads
//! whose truth is known.

mod utils;
use color_eyre::eyre::OptionExt as _;
use utils::scenario::{Hap, Scenario, Strand};
use utils::*;

/// The data line at `pos` (0-based).
fn record_at(vcf: &str, pos: usize) -> Option<&str> {
    let pos = (pos + 1).to_string();
    vcf.lines()
        .filter(|line| !line.starts_with('#'))
        .find(|line| line.split('\t').nth(1) == Some(&pos))
}

fn integers(value: &str) -> Result<Vec<u32>> {
    value
        .split(',')
        .map(|v| v.parse().wrap_err_with(|| format!("not an integer: {value}")))
        .collect()
}

/// Two homozygous deletions 18 bp apart are one pair-HMM cluster. Each has
/// reads of its own, which end before the other or start after it, and a few
/// reads span both. A read over one deletion only says as much about it as a
/// read over both, so each record's `AD` and `DP` count every read over its
/// deletion.
#[test]
fn indel_depth_counts_reads_over_one_event_of_a_cluster() -> Result<()> {
    const A: usize = 300;
    const B: usize = 318;
    const ONLY_A: usize = 8;
    const ONLY_B: usize = 8;
    const BOTH: usize = 2;
    let pairs = |scenario: Scenario, left: usize, copies: usize| {
        scenario.pairs(Hap::One, Strand::Top, left, copies).pairs(
            Hap::Two,
            Strand::Bottom,
            left,
            copies,
        )
    };
    // Each read is 100 bases: from 215 it ends at 316, past A's deletion and
    // before B's anchor; from 305 it starts past A's deletion.
    let mut scenario = Scenario::new(800);
    for hap in [Hap::One, Hap::Two] {
        scenario = scenario.deletion(A, 2, hap).deletion(B, 2, hap);
    }
    let scenario = pairs(pairs(pairs(scenario, 215, ONLY_A / 2), 305, ONLY_B / 2), 260, BOTH / 2);
    let vcf = call_scenario(&scenario, &[])?;

    for (pos, over) in [(A, ONLY_A + BOTH), (B, ONLY_B + BOTH)] {
        let line = record_at(&vcf, pos).ok_or_else(|| eyre!("no record at {pos}:\n{vcf}"))?;
        let info = |key| info_field(line, key).ok_or_else(|| eyre!("no {key} in {line}"));
        assert_eq!(format_field(line, "GT"), Some("1/1"), "{line}");
        let depth: u32 = info("DP")?.parse()?;
        let ad = integers(info("AD")?)?;
        assert_eq!(
            (depth, ad.as_slice()),
            (u32::try_from(over)?, [0, u32::try_from(over)?].as_slice()),
            "DP and AD at {pos} must count the {over} reads over its deletion: {line}"
        );
    }
    Ok(())
}

/// The read filter keeps MAPQ 0 reads out of every column, but `MQ0` still
/// counts them, as a column counts them when `-q 0` lets them in: the reads of
/// one haplotype, all MAPQ 0, end on the base before the second SNV.
#[test]
fn mq0_counts_the_reads_the_mapq_filter_leaves_out() -> Result<()> {
    const LAST: usize = 349;
    const AFTER: usize = 350;
    const UNPLACED: u32 = 6;
    let scenario = Scenario::new(800)
        .mapq(Hap::Two, 0)
        .reference_at(LAST, b"TT")
        .hom(LAST, b'A')
        .hom(AFTER, b'A');
    // Hap Two's first reads cover 250..=349; Hap One's 260..=359.
    let scenario = scenario
        .pairs(Hap::One, Strand::Top, 260, 6)
        .pairs(Hap::One, Strand::Bottom, 260, 6)
        .pairs(Hap::Two, Strand::Top, 250, 3)
        .pairs(Hap::Two, Strand::Bottom, 250, 3);
    for mapq in ["1", "0"] {
        let vcf = call_scenario(&scenario, &["-q", mapq, "--vcf-info-fields", "MQ0"])?;
        for (pos, unplaced) in [(LAST, UNPLACED), (AFTER, 0)] {
            let line = record_at(&vcf, pos).ok_or_else(|| eyre!("no record at {pos}:\n{vcf}"))?;
            let mq0: u32 =
                info_field(line, "MQ0").ok_or_else(|| eyre!("no MQ0: {line}"))?.parse()?;
            assert_eq!(mq0, unplaced, "MQ0 at {pos} with -q {mapq}: {line}");
        }
    }
    Ok(())
}

/// Where `CCG` becomes `CGG` on the only haplotype the reads come from, the
/// middle base is the `C` of the reference CpG and the `G` of a de-novo one.
/// No read shows the reference CpG, and the bottom-strand reads show the
/// de-novo one fully methylated.
fn reference_and_denovo_cpg_at(site: usize) -> Scenario {
    Scenario::new(1000)
        .reference_at(site - 1, b"CCG")
        .het(site, b'G', Hap::One)
        .methylated(Hap::One)
        .pairs(Hap::One, Strand::Top, site - 50, 8)
        .pairs(Hap::One, Strand::Bottom, site - 50, 8)
}

/// `M5mC`, `DPM5mC` and `ADM5mC` hold one value per CpG a site takes part
/// in, the reference CpG first and the de-novo one second
/// (`docs/src/calling/methylation.md`), whether a read shows it or not.
#[test]
fn methylation_fields_keep_a_slot_per_cpg() -> Result<()> {
    const SITE: usize = 300;
    let vcf = call_scenario(&reference_and_denovo_cpg_at(SITE), &[])?;
    let line = record_at(&vcf, SITE).ok_or_else(|| eyre!("no record at {SITE}:\n{vcf}"))?;
    let field = |key| format_field(line, key).ok_or_else(|| eyre!("no {key} in {line}"));
    assert_eq!(line.split('\t').nth(3), Some("C"), "{line}");
    assert_eq!(field("GT")?, "1/1", "{line}");

    let slots = |key| -> Result<Vec<String>> {
        Ok(field(key)?.split(',').map(str::to_owned).collect::<Vec<_>>())
    };
    let [m5mc, depth, modified] = ["M5mC", "DPM5mC", "ADM5mC"].map(slots);
    let (m5mc, depth, modified) = (m5mc?, depth?, modified?);
    assert_eq!(m5mc.len(), 2, "M5mC: one slot per CpG: {line}");
    assert_eq!(m5mc.get(1).map(String::as_str), Some("1"), "de-novo β second: {line}");
    assert_eq!(depth.first().map(String::as_str), Some("0"), "{line}");
    assert_eq!(depth.len(), 2, "{line}");
    assert_eq!(modified.len(), 2, "{line}");
    Ok(())
}

/// A reference CpG whose `C` is a het `C>T`: one haplotype reads `CG`,
/// unmethylated, and the other `TG`, with `depth` reads of each on each
/// strand.
fn het_c_to_t_at_a_cpg(site: usize, depth: usize) -> Scenario {
    let mut scenario = Scenario::new(1000).reference_at(site, b"CG").het(site, b'T', Hap::Two);
    for hap in [Hap::One, Hap::Two] {
        for strand in [Strand::Top, Strand::Bottom] {
            scenario = scenario.pairs(hap, strand, site - 50, depth);
        }
    }
    scenario
}

/// The `unmod` and `mod` columns of the BED row at `pos`.
fn bed_counts_at(bed: &str, pos: usize) -> Result<(u32, u32)> {
    let start = pos.to_string();
    let row = bed
        .lines()
        .find(|row| row.split('\t').nth(1) == Some(&start))
        .ok_or_else(|| eyre!("no BED row at {pos}:\n{bed}"))?;
    let column = |n: usize| -> Result<u32> {
        let value = row.split('\t').nth(n).ok_or_else(|| eyre!("no column {n}: {row}"))?;
        value.parse().wrap_err_with(|| format!("column {n} of {row}"))
    };
    Ok((column(6)?, column(7)?))
}

/// At a het `C>T` on the `C` of an unmethylated CpG, the top-strand reads of
/// the `T` haplotype look methylated. The CpG's counts (`DPM5mC`, `ADM5mC`,
/// the BED's `unmod` and `mod`) leave them out, as β does, while
/// `M5mC_Strands` and `--bed-counts raw` keep them. At the `G`, the reads
/// show which haplotype they are from, so both kinds of counts agree.
/// `convert` writes the same BED rows from the VCF.
#[test]
fn counts_at_a_het_c_to_t_leave_out_the_variant_allele() -> Result<()> {
    const SITE: usize = 300;
    const DEPTH: usize = 8;
    let depth = u32::try_from(DEPTH)?;
    let dir = TempDir::new()?;
    let path = |name: &str| dir.path().join(name);
    let arg = |path: &std::path::Path| path.to_str().map(str::to_owned).ok_or_eyre("a UTF-8 path");
    let (adjusted, raw) = (path("adjusted.bed"), path("raw.bed"));
    let scenario = het_c_to_t_at_a_cpg(SITE, DEPTH);

    let vcf = call_scenario_in(dir.path(), &scenario, &["--bed", &arg(&adjusted)?])?;
    call_scenario_in(dir.path(), &scenario, &["--bed", &arg(&raw)?, "--bed-counts", "raw"])?;

    let line = record_at(&vcf, SITE).ok_or_else(|| eyre!("no record at {SITE}:\n{vcf}"))?;
    let field = |key| format_field(line, key).ok_or_else(|| eyre!("no {key} in {line}"));
    assert_eq!(field("GT")?, "0/1", "{line}");
    assert_eq!(field("M5mC")?, "0", "{line}");
    assert_eq!((field("DPM5mC")?, field("ADM5mC")?), (depth.to_string().as_str(), "0"), "{line}");
    let strands = integers(info_field(line, "M5mC_Strands").ok_or_eyre("no M5mC_Strands")?)?;
    assert_eq!(strands.get(..2), Some([depth, depth].as_slice()), "unmodified, modified: {line}");

    let (adjusted_bed, raw_bed) =
        (std::fs::read_to_string(&adjusted)?, std::fs::read_to_string(&raw)?);
    assert_eq!(bed_counts_at(&adjusted_bed, SITE)?, (depth, 0), "the CpG haplotype's reads");
    assert_eq!(bed_counts_at(&raw_bed, SITE)?, (depth, depth), "all reads");
    for bed in [&adjusted_bed, &raw_bed] {
        assert_eq!(bed_counts_at(bed, SITE + 1)?, (depth, 0), "the G needs no estimate");
    }

    for (counts, called) in [("adjusted", &adjusted_bed), ("raw", &raw_bed)] {
        let converted = path("converted.bed");
        rastair()
            .args(["convert", "--input"])
            .arg(path("out.vcf"))
            .arg("--output")
            .arg(&converted)
            .args(["--bed-counts", counts])
            .silent()
            .succeeds()?;
        assert_eq!(&std::fs::read_to_string(&converted)?, called, "convert --bed-counts {counts}");
    }
    Ok(())
}

/// The BED `call --bed` writes for `scenario`, and the one `convert` writes
/// from the same run's VCF.
fn called_and_converted_bed(scenario: &Scenario) -> Result<(String, String)> {
    let dir = TempDir::new()?;
    let (called, converted) = (dir.path().join("called.bed"), dir.path().join("converted.bed"));
    let called_arg = called.to_str().ok_or_eyre("a UTF-8 path")?;
    call_scenario_in(dir.path(), scenario, &["--bed", called_arg])?;
    rastair()
        .args(["convert", "--input"])
        .arg(dir.path().join("out.vcf"))
        .arg("--output")
        .arg(&converted)
        .silent()
        .succeeds()?;
    Ok((std::fs::read_to_string(called)?, std::fs::read_to_string(converted)?))
}

/// The `strand` column of the BED row at `pos`.
fn bed_strand_at(bed: &str, pos: usize) -> Result<&str> {
    let start = pos.to_string();
    bed.lines()
        .find(|row| row.split('\t').nth(1) == Some(&start))
        .and_then(|row| row.split('\t').nth(5))
        .ok_or_else(|| eyre!("no BED row at {pos}:\n{bed}"))
}

/// A homozygous `C>T` leaves a reference CpG on no allele: both of its rows
/// have no strand (`docs/src/formats/bed.md`), from `convert` as from `call`.
#[test]
fn convert_writes_no_strand_for_a_lost_cpg() -> Result<()> {
    const SITE: usize = 300;
    let scenario = Scenario::new(1000).reference_at(SITE, b"CG").hom(SITE, b'T').balanced(
        SITE - 50,
        SITE + 50,
        8,
    );
    let (called, converted) = called_and_converted_bed(&scenario)?;
    for pos in [SITE, SITE + 1] {
        assert_eq!(bed_strand_at(&called, pos)?, ".", "call at {pos}:\n{called}");
    }
    assert_eq!(converted, called);
    Ok(())
}

/// Where the reference CpG of a position is lost and a called alt makes a
/// de-novo one, the row is the de-novo CpG's: its β, on its strand. Here the
/// `G` alt is that CpG's `G`, read on the bottom strand, at a reference `C`.
#[test]
fn convert_reads_the_strand_of_the_cpg_it_measures() -> Result<()> {
    const SITE: usize = 300;
    let (called, converted) = called_and_converted_bed(&reference_and_denovo_cpg_at(SITE))?;
    assert_eq!(bed_strand_at(&called, SITE)?, "-", "{called}");
    assert_eq!(converted, called);
    Ok(())
}

/// A CpG no read shows has no β: `M5mC` is missing (`.`), not 0, and the
/// BED's `beta_est` is empty (`docs/src/formats/bed.md`), so that averaging
/// does not count it unmethylated. `--all` writes uncovered reference CpGs.
#[test]
fn a_cpg_without_evidence_has_no_beta() -> Result<()> {
    const SITE: usize = 300;
    const UNCOVERED: usize = 700;
    let scenario = reference_and_denovo_cpg_at(SITE).reference_at(UNCOVERED, b"CG");
    let dir = TempDir::new()?;
    let bed = dir.path().join("out.bed");
    let bed_arg = bed.to_str().ok_or_eyre("a UTF-8 path")?;
    let vcf = call_scenario_in(dir.path(), &scenario, &["--all", "--bed", bed_arg])?;
    let bed = std::fs::read_to_string(&bed)?;

    for pos in [UNCOVERED, UNCOVERED + 1] {
        let line = record_at(&vcf, pos).ok_or_else(|| eyre!("no record at {pos}:\n{vcf}"))?;
        assert_eq!(format_field(line, "DPM5mC"), Some("0"), "{line}");
        assert_eq!(format_field(line, "M5mC"), Some("."), "{line}");
        let start = pos.to_string();
        let row = bed
            .lines()
            .find(|row| row.split('\t').nth(1) == Some(&start))
            .ok_or_else(|| eyre!("no BED row at {pos}:\n{bed}"))?;
        assert_eq!(row.split('\t').nth(4), Some(""), "beta_est: {row}");
    }
    // The reference CpG's slot at the de-novo site, which no read shows.
    let line = record_at(&vcf, SITE).ok_or_else(|| eyre!("no record at {SITE}:\n{vcf}"))?;
    let m5mc = format_field(line, "M5mC").ok_or_else(|| eyre!("no M5mC in {line}"))?;
    assert_eq!(m5mc.split(',').next(), Some("."), "{line}");
    Ok(())
}

/// A methylation candidate whose conversion more reads show than
/// `--m-max-coverage` is `m_highDp`, not called: a pileup that deep is a
/// repeat or a collapsed duplication. At the cap it is judged as usual.
#[test]
fn a_methylation_candidate_over_the_cap_is_m_high_dp() -> Result<()> {
    const SITE: usize = 300;
    // Eight top-strand reads show the methylated C as T.
    let scenario = Scenario::new(800)
        .reference_at(SITE, b"CG")
        .methylated(Hap::One)
        .pairs(Hap::One, Strand::Top, SITE - 50, 8)
        .pairs(Hap::One, Strand::Bottom, SITE - 50, 8);
    let filter_of_t = |cap: &str| -> Result<String> {
        let vcf = call_scenario(&scenario, &["--all", "--m-max-coverage", cap])?;
        let pos = (SITE + 1).to_string();
        let line = vcf
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| line.split('\t').collect::<Vec<_>>())
            .find(|cols| cols.get(1) == Some(&pos.as_str()) && cols.get(4) == Some(&"T"))
            .ok_or_else(|| eyre!("no C>T record at {SITE}:\n{vcf}"))?;
        Ok(line.get(6).ok_or_eyre("a FILTER column")?.to_string())
    };
    assert_eq!(filter_of_t("7")?, "m_highDp");
    assert_ne!(filter_of_t("8")?, "m_highDp");
    Ok(())
}

/// Each indel record's 0-based position, `REF`, `ALT` and whether it is
/// called heterozygous.
fn indel_records(vcf: &str) -> Vec<(usize, &str, &str, bool)> {
    vcf.lines()
        .filter(|line| !line.starts_with('#'))
        .filter_map(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            let (pos, reference, alt) = (columns.get(1)?, columns.get(3)?, columns.get(4)?);
            let het = matches!(format_field(line, "GT")?, "0/1" | "0|1" | "1|0");
            (reference.len() != alt.len())
                .then(|| Some((pos.parse::<usize>().ok()? - 1, *reference, *alt, het)))?
        })
        .collect()
}

/// chr4:105258297 (hg38) in miniature: deleting `AT` from `GACATGTG` makes
/// `GACGTG`, a methylated CpG. Methylated OT reads show `GATGTG` and are
/// aligned as the reference without `AC`; OB reads show `GACATG`, the
/// reference without `TG`. No read spells the deletion of `AT`, and it is the
/// one record called. An insertion further on, in a cluster of its own, is
/// called as well: the column the merged deletion needs moves every later
/// column of the sub-segment.
#[test]
fn a_deletion_the_strands_spell_apart_is_called_as_itself() -> Result<()> {
    const ANCHOR: usize = 302;
    const LATER: usize = 520;
    let scenario = Scenario::new(1000)
        .reference_at(ANCHOR - 3, b"TGACATGTGT")
        .deletion(ANCHOR, 2, Hap::One)
        .methylated(Hap::One)
        .aligned_on(Hap::One, Strand::Top, ANCHOR, ANCHOR - 2)
        .aligned_on(Hap::One, Strand::Bottom, ANCHOR, ANCHOR + 1)
        .insertion(LATER, b"AT", Hap::Two)
        .balanced(230, 480, 8);
    let vcf = call_scenario(&scenario, &[])?;
    let indels = indel_records(&vcf);
    let later = char::from(*scenario.reference().get(LATER).ok_or_eyre("in the reference")?);
    let (later_ref, later_alt) = (later.to_string(), format!("{later}AT"));
    assert_eq!(
        indels,
        [(ANCHOR, "CAT", "C", true), (LATER, later_ref.as_str(), later_alt.as_str(), true)],
        "{vcf}"
    );
    Ok(())
}

/// chr3:143429763 (hg38), the reference from 1-based 143429735: `GCG`
/// inserted after the `A` of `CAGAGCGTG` makes two CpGs, `AGCGGCGTG`.
/// Methylated OT reads show them as `TG`, `AGTGGTGTG`, and are aligned with
/// `GTG` inserted after the `A` and a `T` at the reference CpG's `C`;
/// methylated OB reads show them as `CA`, `AGCAGCATG`, and are aligned with
/// `AGC` inserted one base to the left and an `A` at the reference CpG's
/// `G`. No read spells `GCG`, and it is the one record called.
#[test]
fn an_insertion_the_strands_spell_apart_is_called_as_itself() -> Result<()> {
    const ANCHOR: usize = 300;
    let scenario = Scenario::new(800)
        .reference_at(ANCHOR - 28, b"TGAGTGTGTGTGGAGTCCTAGTCCTCAGAGCGTGTGTAGGATGAGGCTTCTGCATCAATG")
        .insertion(ANCHOR, b"GCG", Hap::One)
        .methylated(Hap::One)
        .aligned_on(Hap::One, Strand::Bottom, ANCHOR, ANCHOR - 1)
        .balanced(230, 480, 8);
    let vcf = call_scenario(&scenario, &[])?;
    assert_eq!(indel_records(&vcf), [(ANCHOR, "A", "AGCG", true)], "{vcf}");
    Ok(())
}

/// chr12:95001286 (hg38) in miniature: deleting the `A` of `GACAGTG` makes
/// `GACGTG`. Methylated OT reads show `GATGTG`, and the aligner writes them
/// with the `C` deleted and an `A>T` mismatch; methylated OB reads show
/// `GACATG`, the reference without its `G`. Neither strand spells the
/// deletion of `A`, and the two spellings do not merge, as the OT one needs
/// its mismatch: read under TAPS, the OT reads are the deletion of `A`.
#[test]
fn a_deletion_written_beside_its_converted_cpg_is_called_as_itself() -> Result<()> {
    const ANCHOR: usize = 306;
    let scenario = Scenario::new(1000)
        .reference_at(ANCHOR - 6, b"AGGCGACAGTGAGACC")
        .deletion(ANCHOR, 1, Hap::One)
        .methylated(Hap::One)
        .aligned_on(Hap::One, Strand::Top, ANCHOR, ANCHOR - 1)
        .aligned_on(Hap::One, Strand::Bottom, ANCHOR, ANCHOR + 1)
        .balanced(230, 480, 8);
    let vcf = call_scenario(&scenario, &[])?;
    assert_eq!(indel_records(&vcf), [(ANCHOR, "CA", "C", true)], "{vcf}");
    Ok(())
}

/// The deletion above at low depth, shown by two fragments: one methylated
/// OT fragment the aligner writes with the `C` deleted beside an `A>T`, and
/// one OB fragment it soft-clips just past the deletion. The first reads as
/// the deletion of `A` under TAPS, the recount gives it the clipped
/// fragment, and the two reach the floor; without the recount the reading
/// is one fragment, under it.
#[test]
fn a_taps_reading_and_a_clipped_fragment_reach_the_floor_together() -> Result<()> {
    const ANCHOR: usize = 306;
    let mut scenario = Scenario::new(1000)
        .reference_at(ANCHOR - 6, b"AGGCGACAGTGAGACC")
        .deletion(ANCHOR, 1, Hap::Two)
        .methylated(Hap::Two)
        .aligned_on(Hap::Two, Strand::Top, ANCHOR, ANCHOR - 1)
        .pairs(Hap::Two, Strand::Top, ANCHOR - 50, 1)
        .clipped_pair(Hap::Two, Strand::Bottom, ANCHOR - 70, ANCHOR + 1);
    for strand in [Strand::Top, Strand::Bottom] {
        scenario = scenario.pairs(Hap::One, strand, ANCHOR - 60, 2);
    }
    let vcf = call_scenario(&scenario, &[])?;
    assert_eq!(indel_records(&vcf), [(ANCHOR, "CA", "C", true)], "{vcf}");
    let vcf = call_scenario(&scenario, &["--indel-recount", "off"])?;
    assert_eq!(indel_records(&vcf), [], "{vcf}");
    Ok(())
}

/// chr12:31795120 (hg38) in miniature: `G` inserted after the `C` of `CCTA`
/// makes `CCGTA`. Methylated OT reads show `CTGTA`, written as a `T`
/// inserted one base early and a `C>G` mismatch; methylated OB reads show
/// `CCATA`, an `A` inserted, which the twin votes cannot tell from an
/// inserted `G` without an OT read of it.
#[test]
fn an_insertion_written_beside_its_converted_cpg_is_called_as_itself() -> Result<()> {
    const ANCHOR: usize = 312;
    let scenario = Scenario::new(1000)
        .reference_at(ANCHOR - 12, b"TCCTGAAGCTGCCTAAGTGGAGGAA")
        .insertion(ANCHOR, b"G", Hap::One)
        .methylated(Hap::One)
        .aligned_on(Hap::One, Strand::Top, ANCHOR, ANCHOR - 1)
        .balanced(230, 480, 8);
    let vcf = call_scenario(&scenario, &[])?;
    assert_eq!(indel_records(&vcf), [(ANCHOR, "C", "CG", true)], "{vcf}");
    Ok(())
}

/// The chr14 insertion on one allele, every read methylated: no read spells
/// it, and its left-normalised anchor lies left of every column a read gives
/// the sub-segment, so the record needs a column of its own there.
#[test]
fn a_merged_allele_left_of_every_column_is_called() -> Result<()> {
    let scenario = Scenario::new(900)
        .reference_at(300, b"CAGGTGACGATACTGGC")
        .insertion(306, b"CGC", Hap::One)
        .shift_gap(306, Strand::Top, 1)
        .shift_gap(306, Strand::Bottom, 2)
        .methylated(Hap::One)
        .balanced(255, 505, 12);
    let vcf = call_scenario(&scenario, &[])?;
    assert_eq!(indel_records(&vcf), [(306, "A", "ACGC", true)], "{vcf}");
    Ok(())
}
