use clap::{CommandFactory as _, Parser as _};
use clio::ClioPath;
use color_eyre::eyre::{Context, Result};
use rastair::*;
use std::io::{Write as _, stdout};
use tracing::{debug, info};

/// Use mimalloc as the global allocator, which proves to be faster than the
/// default system allocator in our benchmarks.
#[cfg(not(debug_assertions))]
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

#[derive(Debug, clap::Parser)]
struct Cli {
    #[command(subcommand)]
    command: Subcommand,

    /// Enable more logging
    ///
    /// You can also use the `RASTAIR_LOG` environment variable to configure
    /// logging in a more precise way.
    ///
    /// Note that trace-level logging is disabled in production builds.
    #[arg(short, long, global = true)]
    verbose: bool,

    /// Do not log the research-use license notice at startup
    #[arg(long, global = true)]
    no_license_notice: bool,
}

/// Rastair -- detect genetic variants and methylated positions from short-read
/// sequencing data created using TET-Assisted Pyridine-Borane Sequencing.
///
/// See <https://docs.rastair.com/> for more information.
#[derive(Debug, clap::Subcommand)]
#[command(version)]
enum Subcommand {
    /// Call methylated positions
    ///
    /// Process TAPS-sequenced BAM files and call methylated positions.
    ///
    /// If no output file is specified, the output is written to stdout. You can
    /// use `--vcf` and `--bed` to write to files instead.
    ///
    /// If using `-c` (`--cpgs-only`), all CpG positions in the reference as
    /// well as de-novo CpGs are written. Stdout will default to BED.
    ///
    /// Only variants that pass all filters are written by default. Use `--all`
    /// to get a full VCF file.
    Call(CallParams),
    /// Call methylation per-read
    ///
    /// This will produce a bed file that list the methylation status of all
    /// CpGs in every read that overlaps a CpG, plus some other metadata
    PerRead(PerReadParams),
    /// Add methylation information to BAM files
    ///
    /// Writes a new BAM file that includes methylation tags derived from
    /// Rastair calls.
    Bam {
        #[command(subcommand)]
        command: BamSubcommand,
    },
    /// Convert between different file formats
    Convert(ConvertParams),
    /// Machine learning commands for training and verifying models
    #[command(hide = true)]
    Ml {
        #[command(subcommand)]
        command: MlSubcommand,
    },
    /// Measure methylation by distance from the read ends (M-bias)
    ///
    /// Prints the `--nOT` and `--nOB` arguments for `rastair call` that mask
    /// the read ends where methylation is biased, measured from each read's
    /// own ends as `call` applies them. `--table` writes the measurements.
    Mbias(MBiasParams),
    /// Measure PCR stutter at reference tandem repeats
    ///
    /// Prints, by repeat unit and repetitions, how often a fragment shows a
    /// tract one unit longer or shorter than its locus, next to the chance
    /// the pair-HMM's gap-open model gives it. Needs no truth set.
    #[command(hide = true)]
    Stutter(StutterParams),
    /// Generate a QC report
    ///
    /// This will produce a `qc_report.html` file with M-bias, V-bias, GC/CpG
    /// bias and off-target conversion plots.
    ///
    /// Please note that this is currently implemented as an R script. Unless
    /// you're using the official Docker image, you need to install R and the
    /// necessary packages yourself.
    Qc(QcParams),
    /// Verify calling output against truth sets and competitors
    ///
    /// Compare Rastair VCF output against a GIAB-style truth set and/or a
    /// competitor caller, computing variant overlap, F1/precision/recall, and
    /// methylation beta correlation.
    ///
    /// Variants match on chromosome, position, REF and ALT exactly, one key
    /// per ALT allele of a PASS record: alleles are not normalised and the
    /// genotype is not compared.
    #[command(hide = true)]
    Verify(VerifyParams),
    #[command(hide = true)]
    Internal {
        /// Generate documentation files
        #[command(subcommand)]
        command: Generate,
    },
    /// Show license -- rastair is licensed under a non-commercial use licence
    License,
}

/// Machine learning commands for training and verifying models
#[derive(Debug, clap::Subcommand)]
enum MlSubcommand {
    /// Train machine learning models
    Train(TrainModelParams),
}

#[derive(Debug, clap::Subcommand)]
enum Generate {
    /// Write shell completions
    ShellCompletions {
        /// The shell to generate the completions for
        #[arg(value_enum)]
        shell: clap_complete_command::Shell,
    },
    /// Write CLI help as markdown file
    #[command(hide = true)]
    CliDocs {
        /// The output file to write the markdown to
        output: ClioPath,
    },
    /// Write VCF fields as markdown file
    #[command(hide = true)]
    VcfDocs {
        /// The output file to write the markdown to
        output: ClioPath,
    },
}

fn main() -> Result<()> {
    let args = Cli::parse();
    setup_logging(args.verbose);
    if !args.no_license_notice {
        info!(
            "Rastair is free for research use. For commercial use, please refer to {} or contact enquiries@innovation.ox.ac.uk",
            concat!(
                "https://github.com/bsbludwig/rastair/blob/v",
                env!("CARGO_PKG_VERSION"),
                "/LICENSE.txt"
            ),
        );
    }

    #[cfg(unix)]
    // make sure we quit when the pipe closes
    // SAFETY: Calls libc, but at the start of the program
    unsafe {
        libc::signal(libc::SIGPIPE, libc::SIG_DFL);
    }

    match args.command {
        Subcommand::Call(params) => {
            // track execution time
            let start = std::time::Instant::now();
            debug!(?params, "Running call command");
            call(params)?;
            let duration = start.elapsed();
            info!(?duration, "Call finished");
        }
        Subcommand::PerRead(params) => {
            // track execution time
            let start = std::time::Instant::now();
            debug!(?params, "Running call reads command");
            call_reads(&params)?;
            let duration = start.elapsed();
            info!(?duration, "Calling reads finished");
        }
        Subcommand::Bam { command } => {
            let start = std::time::Instant::now();
            let (params, mode) = match &command {
                BamSubcommand::Standard(p) => (p, BamMode::Standard),
                BamSubcommand::Legacy(p) => (p, BamMode::Legacy),
            };
            debug!(?mode, "Running bam command");
            rastair::rewrite_bam(params, mode)?;
            let duration = start.elapsed();
            info!(?duration, "Bam rewrite finished");
        }
        Subcommand::Ml { command } => match command {
            MlSubcommand::Train(params) => {
                // track execution time
                let start = std::time::Instant::now();
                debug!(?params, "Running train command");
                rastair::train_model(&params)?;
                let duration = start.elapsed();
                info!(?duration, "Training finished");
            }
        },
        Subcommand::Verify(params) => {
            let start = std::time::Instant::now();
            debug!(?params, "Running verify command");
            rastair::verify(&params)?;
            let duration = start.elapsed();
            info!(?duration, "Verification finished");
        }
        Subcommand::Convert(params) => {
            // track execution time
            let start = std::time::Instant::now();
            debug!(?params, "Running convert command");
            rastair::convert(&params)?;
            let duration = start.elapsed();
            info!(?duration, "Convert finished");
        }
        Subcommand::Mbias(params) => {
            let start = std::time::Instant::now();
            debug!(?params, "Running mbias command");
            rastair::mbias(&params)?;
            let duration = start.elapsed();
            info!(?duration, "M-bias finished");
        }
        Subcommand::Stutter(params) => {
            let start = std::time::Instant::now();
            debug!(?params, "Running stutter command");
            rastair::stutter(&params)?;
            let duration = start.elapsed();
            info!(?duration, "Stutter finished");
        }
        Subcommand::Qc(params) => {
            debug!(?params, "Running qc command");
            rastair::qc(&params)?;
        }
        Subcommand::Internal { command } => match command {
            Generate::ShellCompletions { shell } => {
                shell.generate(&mut Cli::command(), &mut std::io::stdout());
            }
            Generate::CliDocs { output } => {
                let mut file = output.clone().create().wrap_err("Failed to create output")?;
                let markdown = clap_markdown::help_markdown::<Cli>();
                file.write_all(markdown.as_bytes())
                    .wrap_err_with(|| format!("Failed to write CLI help to {output}"))?;
            }
            Generate::VcfDocs { output } => {
                let mut file = output.clone().create().wrap_err("Failed to create output")?;
                rastair::vcf::schema::write_vcf_docs(&mut file)
                    .wrap_err("Failed to generate VCF docs")?;
            }
        },
        Subcommand::License => {
            let license_text = include_str!("../LICENSE.txt");
            stdout().write_all(license_text.as_bytes()).wrap_err("Failed to write license text")?
        }
    }

    Ok(())
}
