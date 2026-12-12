mod utils;
use rustc_hash::FxHashSet;
use utils::*;

const CALL_TEST_BAM: [&str; 3] =
    ["call", "--fasta-file=tests/data/test.fasta.gz", "tests/data/test.bam"];
const CHR19: &str = "--region=chr19";

#[test]
fn cli_help() -> Result<()> {
    apply_common_filters!();
    rastair().arg("--help").silent().succeeds().wrap_err("Failed to run rastair --help")?;

    Ok(())
}

#[test]
fn no_license_notice() -> Result<()> {
    apply_common_filters!();

    let notice = "Rastair is free for research use";
    assert!(rastair().arg("license").output()?.stderr().contains(notice));
    for args in [["--no-license-notice", "license"], ["license", "--no-license-notice"]] {
        let stderr = rastair().args(args).output()?.stderr();
        assert!(!stderr.contains(notice), "{args:?} logged the notice: {stderr}");
    }

    Ok(())
}

#[test]
fn count_bed_lines() -> Result<()> {
    apply_common_filters!();

    let call = rastair().args(CALL_TEST_BAM).args([CHR19, "-c"]).output()?;

    assert_snapshot!(call.stderr(), @r#"
    [TIME] INFO rastair: Rastair is free for research use. For commercial use, please refer to https://github.com/bsbludwig/rastair/blob/v2.3.0-rc1/LICENSE.txt or contact enquiries@innovation.ox.ac.uk
    [TIME] INFO rastair::call: Measured the run's median depth depth=20.0
    [TIME] INFO rastair::runtime::partial_output: Wrote BED output file="-"
    [TIME] INFO rastair: Call finished [DURATION]
    "#);

    let stdout = call.stdout();
    let cpgs = stdout
        .lines()
        .filter(|l| !l.starts_with('#'))
        .filter(|l| l.trim().ends_with("REF"))
        .count();
    let denovos = stdout
        .lines()
        .filter(|l| !l.starts_with('#'))
        .filter(|l| l.trim().ends_with("NEW"))
        .count();
    assert_snapshot!(cpgs, @"1448");
    assert_snapshot!(denovos, @"0");

    Ok(())
}

#[test]
fn count_vcf_lines() -> Result<()> {
    apply_common_filters!();

    let call = rastair().args(CALL_TEST_BAM).args([CHR19, "-c", "--vcf"]).output()?;

    assert_snapshot!(call.stderr(), @r#"
    [TIME] INFO rastair: Rastair is free for research use. For commercial use, please refer to https://github.com/bsbludwig/rastair/blob/v2.3.0-rc1/LICENSE.txt or contact enquiries@innovation.ox.ac.uk
    [TIME] INFO rastair::call: Measured the run's median depth depth=20.0
    [TIME] INFO rastair::runtime::partial_output: Wrote VCF output file="-"
    [TIME] INFO rastair: Call finished [DURATION]
    "#);

    let stdout = call.stdout();
    let cpgs = stdout
        .lines()
        .filter(|l| !l.starts_with('#'))
        .filter(|l| l.contains("CPG") && !l.contains("CPGnovo"))
        .count();
    let denovos =
        stdout.lines().filter(|l| !l.starts_with('#')).filter(|l| l.contains("CPGnovo")).count();

    assert_snapshot!(cpgs, @"1448");
    assert_snapshot!(denovos, @"0");

    Ok(())
}

#[test]
fn every_bed_line_should_be_in_vcf() -> Result<()> {
    apply_common_filters!();

    let mut bed_call = rastair().args(CALL_TEST_BAM).args([CHR19, "-c"]).output()?;
    bed_call.succeeds()?;
    let (bed_cpg, bed_de_novo) = bed_cpgs_denovos(&bed_call.stdout());

    let mut vcf_call = rastair().args(CALL_TEST_BAM).args([CHR19, "-c", "--vcf"]).output()?;
    vcf_call.succeeds()?;
    let (vcf_cpg, vcf_de_novo) = vcf_cpgs_denovos(&vcf_call.stdout());

    assert_snapshot!(vcf_cpg.len(), @"1448");
    assert_snapshot!(bed_cpg.len(), @"1448");
    assert_snapshot!(vcf_de_novo.len(), @"0");
    assert_snapshot!(bed_de_novo.len(), @"0");

    assert!(
        vcf_cpg.is_subset(&bed_cpg),
        "{} VCF CpG calls are not in BED, e.g. {:?}",
        vcf_cpg.difference(&bed_cpg).count(),
        vcf_cpg.difference(&bed_cpg).take(5).collect::<Vec<&u32>>()
    );
    assert!(
        bed_cpg.is_subset(&vcf_cpg),
        "{} BED CpG calls are not in VCF, e.g. {:?}",
        bed_cpg.difference(&vcf_cpg).count(),
        bed_cpg.difference(&vcf_cpg).take(5).collect::<Vec<&u32>>()
    );
    assert!(
        vcf_de_novo.is_subset(&bed_de_novo),
        "{} VCF de-novo CpG calls are not in BED, e.g. {:?}",
        vcf_de_novo.difference(&bed_de_novo).count(),
        vcf_de_novo.difference(&bed_de_novo).take(5).collect::<Vec<&u32>>()
    );
    assert!(
        bed_de_novo.is_subset(&vcf_de_novo),
        "{} BED de-novo CpG calls are not in VCF, e.g {:?}",
        bed_de_novo.difference(&vcf_de_novo).count(),
        bed_de_novo.difference(&vcf_de_novo).take(5).collect::<Vec<&u32>>()
    );

    Ok(())
}

#[test]
fn every_bed_line_should_be_in_vcf_bacteriophage() -> Result<()> {
    apply_common_filters!();
    let region = "--region=bacteriophage_lambda_CpG";

    let mut bed_call = rastair().args(CALL_TEST_BAM).args([region, "-c"]).output()?;
    bed_call.succeeds()?;
    let (bed_cpg, bed_de_novo) = bed_cpgs_denovos(&bed_call.stdout());

    let mut vcf_call = rastair().args(CALL_TEST_BAM).args([region, "-c", "--vcf"]).output()?;
    vcf_call.succeeds()?;
    let (vcf_cpg, vcf_de_novo) = vcf_cpgs_denovos(&vcf_call.stdout());

    assert_snapshot!(vcf_cpg.len(), @"6109");
    assert_snapshot!(bed_cpg.len(), @"6109");
    assert_snapshot!(vcf_de_novo.len(), @"0");
    assert_snapshot!(bed_de_novo.len(), @"0");

    assert!(
        vcf_cpg.is_subset(&bed_cpg),
        "{} VCF CpG calls are not in BED, e.g. {:?}",
        vcf_cpg.difference(&bed_cpg).count(),
        vcf_cpg.difference(&bed_cpg).take(5).collect::<Vec<&u32>>()
    );
    assert!(
        bed_cpg.is_subset(&vcf_cpg),
        "{} BED CpG calls are not in VCF, e.g. {:?}",
        bed_cpg.difference(&vcf_cpg).count(),
        bed_cpg.difference(&vcf_cpg).take(5).collect::<Vec<&u32>>()
    );
    assert!(
        vcf_de_novo.is_subset(&bed_de_novo),
        "{} VCF de-novo CpG calls are not in BED, e.g. {:?}",
        vcf_de_novo.difference(&bed_de_novo).count(),
        vcf_de_novo.difference(&bed_de_novo).take(5).collect::<Vec<&u32>>()
    );
    assert!(
        bed_de_novo.is_subset(&vcf_de_novo),
        "{} BED de-novo CpG calls are not in VCF, e.g {:?}",
        bed_de_novo.difference(&vcf_de_novo).count(),
        bed_de_novo.difference(&vcf_de_novo).take(5).collect::<Vec<&u32>>()
    );

    Ok(())
}

// bed line are like `chr19	start	end … REF|NEW`
// we already filter by chromosome in call, so let's collect all start positions
fn bed_cpgs_denovos(output: &str) -> (FxHashSet<u32>, FxHashSet<u32>) {
    output.lines().filter(|line| !line.starts_with('#')).fold(
        (FxHashSet::default(), FxHashSet::default()),
        |(mut cpg_set, mut denovo_set), line| {
            let fields: Vec<&str> = line.trim().split('\t').collect();
            let pos: u32 = fields[2].parse().unwrap(); // take end position since it's 1-based
            let de_novo: bool = line.ends_with("NEW");
            if de_novo {
                denovo_set.insert(pos);
            } else {
                cpg_set.insert(pos);
            }
            (cpg_set, denovo_set)
        },
    )
}

fn vcf_cpgs_denovos(output: &str) -> (FxHashSet<u32>, FxHashSet<u32>) {
    output.lines().filter(|line| !line.starts_with('#')).fold(
        (FxHashSet::default(), FxHashSet::default()),
        |(mut cpg_set, mut denovo_set), line| {
            let fields: Vec<&str> = line.trim().split('\t').collect();
            let pos: u32 = fields[1].parse().unwrap();
            let info_field: Vec<_> = fields[7].split(';').collect();
            let is_cpg = info_field.contains(&"CPG");
            let is_denovo = info_field.contains(&"CPGnovo");
            if is_cpg {
                cpg_set.insert(pos);
            }
            if is_denovo {
                denovo_set.insert(pos);
            }
            (cpg_set, denovo_set)
        },
    )
}
