#![cfg(feature = "external-tool-tests")]

mod utils;

use std::process::{Command, Stdio};
use utils::*;

fn tool_is_available(name: &str) -> bool {
    Command::new(name).arg("--help").stdout(Stdio::null()).stderr(Stdio::null()).status().is_ok()
}

/// The QC report only renders if R plus the packages the M-bias path loads are
/// installed. Without them the test self-skips rather than failing.
fn r_report_toolchain_available() -> bool {
    Command::new("Rscript")
        .args(["-e", "suppressMessages({library(rmarkdown); library(argparser); library(data.table); library(ggplot2)})"])
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .is_ok_and(|s| s.success())
}

fn r_vbias_toolchain_available() -> bool {
    r_report_toolchain_available()
        && tool_is_available("samtools")
        && Command::new("Rscript")
            .args([
                "-e",
                "suppressMessages({library(Rsamtools); library(GenomicRanges); library(Biostrings); library(ggside)})",
            ])
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .status()
            .is_ok_and(|s| s.success())
}

macro_rules! require_r_report_toolchain {
    () => {
        if !r_report_toolchain_available() {
            eprintln!("Skipping test: Rscript (with rmarkdown/data.table/ggplot2) not available");
            return Ok(());
        }
    };
}

macro_rules! require_r_vbias_toolchain {
    () => {
        if !r_vbias_toolchain_available() {
            eprintln!(
                "Skipping test: V-bias requires samtools and Rscript with Rsamtools/GenomicRanges/Biostrings/ggside"
            );
            return Ok(());
        }
    };
}

const TEST_BAM: &str = "tests/data/test.bam";
const TEST_FASTA: &str = "tests/data/test.fasta.gz";

/// `rastair qc` over the test BAM, with `extra` flags, into a fresh directory.
fn qc(extra: &[&str]) -> Result<TempDir> {
    let out_dir = TempDir::new()?;
    rastair()
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .args(["qc", TEST_BAM, "-r", TEST_FASTA])
        .args(extra)
        .arg("--output-prefix")
        .arg(out_dir.path())
        .succeeds()
        .wrap_err("the QC report should render")?;
    ensure!(out_dir.path().join("qc_report.html").exists(), "qc_report.html was not produced");
    Ok(out_dir)
}

/// The report's M-bias section is `rastair mbias`: the cutoffs file holds
/// what it prints for the same reads.
#[test]
fn qc_report_writes_the_cutoffs_mbias_suggests() -> Result<()> {
    require_r_report_toolchain!();

    let out_dir = qc(&["--no-vbias", "--no-gc", "--no-off-target", "--region", "chr19"])?;

    let written = std::fs::read_to_string(out_dir.path().join("mbias_cutoffs.txt"))?;
    let output = rastair()
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .args(["mbias", TEST_BAM, "-r", TEST_FASTA, "--region", "chr19", "-f", "3", "-F", "3852"])
        .output()?;
    ensure!(output.status.success(), "rastair mbias failed");
    ensure!(
        written.trim() == String::from_utf8(output.stdout)?.trim(),
        "the report wrote {written:?}"
    );
    Ok(())
}

#[test]
fn qc_report_renders_vbias() -> Result<()> {
    require_r_vbias_toolchain!();

    qc(&["--no-gc", "--no-off-target"])?;
    Ok(())
}
