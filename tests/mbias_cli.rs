mod utils;

use utils::*;

const TEST_BAM: [&str; 3] =
    ["mbias", "--fasta-file=tests/data/test.fasta.gz", "tests/data/test.bam"];

/// Runs `rastair mbias` with `extra`, returning its stdout and its table.
fn mbias(extra: &[&str]) -> Result<(String, String)> {
    let dir = TempDir::new()?;
    let table = dir.path().join("mbias.tsv");
    let output = rastair().args(TEST_BAM).args(extra).arg("--table").arg(&table).output()?;
    ensure!(output.status.success(), "mbias failed: {}", output.stderr());
    Ok((output.stdout(), std::fs::read_to_string(&table)?))
}

/// Methylation calls the table holds at one end (`5p` or `3p`) of the reads.
fn calls_at(table: &str, end: &str) -> Result<u64> {
    let mut total = 0;
    for line in table.lines().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.get(2) == Some(&end) {
            for at in [4, 5] {
                total +=
                    fields.get(at).ok_or_else(|| eyre!("short row: {line}"))?.parse::<u64>()?;
            }
        }
    }
    Ok(total)
}

/// What `mbias` prints is what `call` takes.
#[test]
fn mbias_prints_arguments_call_accepts() -> Result<()> {
    let (stdout, table) = mbias(&[])?;

    let arguments: Vec<&str> = stdout.split_whitespace().collect();
    ensure!(
        matches!(arguments.as_slice(), ["--nOT", _, "--nOB", _]),
        "unexpected output: {stdout:?}"
    );
    ensure!(
        table.lines().next()
            == Some("strand\tread\tend\tdistance\tmethylated\tunmethylated\tbeta\tci_low\tci_high"),
        "unexpected table header"
    );

    let dir = TempDir::new()?;
    rastair()
        .args(CALL_TEST_BAM)
        .arg(CHR19_SMALL)
        .args(&arguments)
        .arg("--vcf")
        .arg(dir.path().join("calls.vcf"))
        .succeeds()
        .wrap_err("call should accept the arguments mbias printed")
}

/// Each read counts once at each end, so both ends hold the same calls, and a
/// region holds fewer than the whole file.
#[test]
fn mbias_measures_the_region_it_is_given() -> Result<()> {
    let (_, whole) = mbias(&[])?;
    let (_, region) = mbias(&["--region=chr19:6105900-6106100"])?;

    let (whole_calls, region_calls) = (calls_at(&whole, "5p")?, calls_at(&region, "5p")?);
    ensure!(whole_calls == calls_at(&whole, "3p")?, "the two ends disagree");
    ensure!(region_calls > 0, "the region holds reads with CpGs");
    ensure!(region_calls < whole_calls, "{region_calls} calls in the region of {whole_calls}");
    Ok(())
}

#[test]
fn mbias_refuses_a_table_on_stdout() -> Result<()> {
    let output = rastair().args(TEST_BAM).args(["--table", "-"]).output()?;
    ensure!(!output.status.success(), "a table on stdout would mix with the arguments");
    ensure!(output.stderr().contains("`--table` needs a file"), "{}", output.stderr());
    Ok(())
}
