mod utils;
use utils::*;

#[test]
fn convert_vcf_to_vcf_just_copies_the_file() -> Result<()> {
    apply_common_filters!();

    let temp_dir = TempDir::new()?;
    let vcf = temp_dir.path().join("test.vcf");
    let vcf2 = temp_dir.path().join("test2.vcf");

    rastair()
        .args(CALL_TEST_BAM)
        .args([CHR19_SMALL, "-o"])
        .arg(&vcf)
        .silent()
        .succeeds()
        .wrap_err("Failed to run rastair call")?;

    rastair()
        .args(["convert", "--input"])
        .arg(&vcf)
        .arg("--output")
        .arg(&vcf2)
        .silent()
        .succeeds()
        .wrap_err("Failed to convert to vcf")?;

    // assert that the files are identical
    let vcf_content = std::fs::read(&vcf)?;
    let vcf2_content = std::fs::read(&vcf2)?;
    assert_eq!(vcf_content, vcf2_content, "VCF files are not identical after conversion");

    Ok(())
}

#[test]
fn convert_vcf_to_bcf() -> Result<()> {
    apply_common_filters!();

    let temp_dir = TempDir::new()?;
    let vcf = temp_dir.path().join("test.vcf");
    let bcf = temp_dir.path().join("test.bcf");

    rastair()
        .args(CALL_TEST_BAM)
        .args([CHR19_SMALL, "-o"])
        .arg(&vcf)
        .silent()
        .succeeds()
        .wrap_err("Failed to run rastair call")?;

    rastair()
        .args(["convert", "--input"])
        .arg(&vcf)
        .arg("--output")
        .arg(&bcf)
        .succeeds()
        .wrap_err("Failed to convert to bcf")?;

    Ok(())
}

#[test]
fn convert_bcf_to_vcf() -> Result<()> {
    apply_common_filters!();

    let temp_dir = TempDir::new()?;
    let bcf = temp_dir.path().join("test.bcf");
    let vcf = temp_dir.path().join("test.vcf");

    rastair()
        .args(CALL_TEST_BAM)
        .args([CHR19_SMALL, "-o"])
        .arg(&bcf)
        .silent()
        .succeeds()
        .wrap_err("Failed to run rastair call")?;

    rastair()
        .args(["convert", "--input"])
        .arg(&bcf)
        .arg("--output")
        .arg(&vcf)
        .succeeds()
        .wrap_err("Failed to convert to vcf")?;

    Ok(())
}

#[test]
fn convert_bcf_to_vcf_stdout() -> Result<()> {
    apply_common_filters!();

    let temp_dir = TempDir::new()?;
    let bcf = temp_dir.path().join("test.bcf");

    rastair()
        .args(CALL_TEST_BAM)
        .args([CHR19_SMALL, "-o"])
        .arg(&bcf)
        .silent()
        .succeeds()
        .wrap_err("Failed to run rastair call")?;

    rastair()
        .args(["convert", "--input"])
        .arg(&bcf)
        .args(["--output-format=vcf", "-o", "-"])
        .silent()
        .succeeds()
        .wrap_err("Failed to convert to vcf")?;

    Ok(())
}

#[test]
fn convert_vcf_to_same_bed() -> Result<()> {
    apply_common_filters!();

    let temp_dir = TempDir::new()?;
    let vcf = temp_dir.path().join("test.vcf");
    let bed = temp_dir.path().join("test.bed");
    let bed_from_vcf = temp_dir.path().join("from_vcf.bed");

    rastair()
        .args(CALL_TEST_BAM)
        .arg("--region=chr19")
        .arg("-o")
        .arg(&vcf)
        .silent()
        .succeeds()
        .wrap_err("Failed to run rastair call to vcf")?;

    rastair()
        .args(CALL_TEST_BAM)
        .arg("--region=chr19")
        .arg("-c")
        .arg("--bed")
        .arg(&bed)
        .silent()
        .succeeds()
        .wrap_err("Failed to run rastair call to vcf")?;

    rastair()
        .args(["convert", "--input"])
        .arg(&vcf)
        .arg("--output")
        .arg(&bed_from_vcf)
        .silent()
        .succeeds()
        .wrap_err("Failed to convert vcf to bed")?;

    // Compare the bed files
    let bed_directly = std::fs::read_to_string(&bed)?;

    let bed_vcf = std::fs::read_to_string(&bed_from_vcf)?;
    assert_eq!(bed_directly, bed_vcf, "BED files from VCF conversions do not match");

    Ok(())
}

#[test]
fn can_pipe_through() -> Result<()> {
    apply_common_filters!();

    let call_args =
        CALL_TEST_BAM.iter().chain(&[CHR19_SMALL]).copied().collect::<Vec<&str>>().join(" ");
    let mut cmd = Command::new("/bin/bash");
    cmd.arg("-c");
    cmd.env("NO_COLOR", "1");
    // Not `cargo run`: it builds rastair differently from the test build and
    // replaces `target/debug/rastair` while other tests run it, and a running
    // binary symbolicates its backtraces from that path.
    cmd.env("RASTAIR", insta_cmd::get_cargo_bin("rastair"));
    cmd.arg(format!(
        r#""$RASTAIR" {call_args} --vcf | head -n1000 | "$RASTAIR" convert -f bcf -F bed | head -n5"#
    ));

    assert_cmd_snapshot!(cmd);

    Ok(())
}

/// The bad record sits many of `copy_all`'s 256 KiB batches in, with as many
/// records after it.
#[test]
fn a_failed_copy_names_its_record() -> Result<()> {
    use std::fmt::Write as _;

    let temp_dir = TempDir::new()?;
    let vcf = temp_dir.path().join("undeclared.vcf");
    let mut text = String::from(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000000>\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"depth\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    for pos in 1..=400_000u32 {
        let info = if pos == 200_001 { "XX=4" } else { "DP=3" };
        writeln!(text, "chr1\t{pos}\t.\tA\tC\t.\tPASS\t{info}")?;
    }
    std::fs::write(&vcf, text)?;

    for threads in ["1", "4"] {
        for stdin in [false, true] {
            let mut convert = rastair();
            convert.args(["convert", "-@", threads, "-f", "vcf", "-o"]);
            convert.arg(temp_dir.path().join("out.bcf"));
            if stdin {
                convert.stdin(std::fs::File::open(&vcf)?);
            } else {
                convert.arg("--input").arg(&vcf);
            }
            let output = convert.output()?;
            let case = format!("-@ {threads}, stdin {stdin}");
            ensure!(!output.status.success(), "{case}: an undeclared INFO key was copied");
            ensure!(
                output.stderr().contains("chr1:200001: INFO XX is declared by neither"),
                "{case}: the record is not named: {}",
                output.stderr()
            );
        }
    }
    Ok(())
}

/// Several MB of records: many of `copy_all`'s 256 KiB batches.
#[test]
fn convert_is_the_same_on_one_thread_and_four() -> Result<()> {
    use std::fmt::Write as _;

    let temp_dir = TempDir::new()?;
    let vcf = temp_dir.path().join("in.vcf");
    let mut text = String::from(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=10000000>\n\
         ##contig=<ID=chr2,length=10000000>\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"depth\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"genotype\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"depths\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
    );
    for contig in ["chr1", "chr2"] {
        for i in 1..=40_000u32 {
            let pos = i * 50;
            writeln!(
                text,
                "{contig}\t{pos}\t.\tA\tC\t{}\tPASS\tDP={}\tGT:AD\t0/1:{},{}",
                i % 60,
                i % 97,
                i % 13,
                i % 7
            )?;
        }
    }
    std::fs::write(&vcf, text)?;

    let convert = |input: &Path, output: &Path, threads: &str| -> Result<Vec<Vec<u8>>> {
        rastair()
            .args(["convert", "-@", threads, "--input"])
            .arg(input)
            .arg("--output")
            .arg(output)
            .silent()
            .succeeds()?;
        let index = output.with_file_name(format!(
            "{}.csi",
            output.file_name().and_then(|name| name.to_str()).unwrap_or_default()
        ));
        Ok(vec![std::fs::read(output)?, std::fs::read(index)?])
    };

    let bcf = temp_dir.path().join("one.bcf");
    let one = convert(&vcf, &bcf, "1")?;
    let four = convert(&vcf, &temp_dir.path().join("four.bcf"), "4")?;
    ensure!(one == four, "VCF to BCF differs between -@ 1 and -@ 4");

    let one = convert(&bcf, &temp_dir.path().join("one.vcf.gz"), "1")?;
    let four = convert(&bcf, &temp_dir.path().join("four.vcf.gz"), "4")?;
    ensure!(one == four, "BCF to VCF.gz differs between -@ 1 and -@ 4");
    Ok(())
}

/// A device has nowhere to put an index beside it, and is written directly.
#[cfg(unix)]
#[test]
fn convert_to_a_device_writes_no_index() -> Result<()> {
    let temp_dir = TempDir::new()?;
    let vcf = temp_dir.path().join("in.vcf");
    std::fs::write(
        &vcf,
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1\t.\tA\tC\t.\tPASS\t.\n",
    )?;
    rastair()
        .args(["convert", "-F", "bcf", "-o", "/dev/null", "--input"])
        .arg(&vcf)
        .silent()
        .succeeds()?;
    Ok(())
}
