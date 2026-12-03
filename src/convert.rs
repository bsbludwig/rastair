use crate::{
    bed::{
        BedFormat,
        rastair1::{BedCounts, BedRecordsFilterParams, Rastair1BedFormat, VcfKeys, VcfRecord},
        writer::BedWriter,
    },
    io::{
        formats::{FromFileExtension, OutputFormat},
        vcf_writer,
    },
    runtime::partial_output::PartialOutput,
    utils::cli,
};
use clio::ClioPath;
use color_eyre::{
    Section as _,
    eyre::{Result, WrapErr, eyre},
};
use rayon::ThreadPool;
use seqair::vcf::{Fields, Keep, Raw, Reader, VcfFile, VcfStream, Writer};
use std::{num::NonZeroUsize, sync::Arc};
use tracing::{info, warn};

/// Convert between different file formats that rastair supports
///
/// Supported input formats include:
/// - VCF (Variant Call Format)
/// - BCF (Binary Call Format)
///
/// Supported output formats include:
/// - The same as input formats
/// - BED (Browser Extensible Data)
#[derive(Debug, clap::Args)]
pub struct ConvertParams {
    /// Input file
    #[arg(short = 'i', long, default_value = "-")]
    #[arg(help_heading = cli::sections::INPUT, value_hint=clap::ValueHint::FilePath)]
    pub input: ClioPath,

    /// Input file format, guessed from file extension if not specified
    #[arg(short = 'f', long)]
    #[arg(help_heading = cli::sections::INPUT)]
    pub input_format: Option<vcf_writer::VcfFormat>,

    /// Output file
    #[arg(short = 'o', long, default_value = "-")]
    #[arg(help_heading = cli::sections::OUTPUT)]
    pub output: ClioPath,

    /// Output file format, guessed from file extension if not specified
    #[arg(short = 'F', long)]
    #[arg(help_heading = cli::sections::OUTPUT)]
    pub output_format: Option<OutputFormat>,

    /// BED-specific parameters
    #[command(flatten)]
    pub bed_params: BedRecordsFilterParams,

    /// Which reads the `unmod` and `mod` columns of a BED output count
    ///
    /// `adjusted` reads them from `DPM5mC` and `ADM5mC`, `raw` from
    /// `M5mC_Strands`. A VCF written by Rastair 2.2 or earlier holds the raw
    /// counts in all three, so its BED has raw counts either way.
    #[arg(long, value_enum, default_value_t)]
    #[arg(help_heading = cli::sections::OUTPUT)]
    pub bed_counts: BedCounts,

    /// Total number of threads to use (e.g. for parallel compression)
    #[arg(short='@', long = "threads", env = "RASTAIR_THREADS", default_value_t = std::thread::available_parallelism().map(|n|n.get()).unwrap_or(2).max(1))]
    #[arg(help_heading = cli::sections::PROCESSING)]
    pub total_threads: usize,
}

pub fn convert(params: &ConvertParams) -> Result<()> {
    let (input_format, output_format) =
        params.formats().wrap_err("Failed to determine input and output formats")?;

    match (input_format, output_format) {
        // same format: copy the file
        (input, OutputFormat::VcfLike(output)) if input == output => {
            warn!("Input and output formats are the same, no conversion will be performed");

            let mut from = params
                .input
                .clone()
                .open()
                .wrap_err_with(|| format!("Failed to open input `{}`", params.input))?;
            let mut to = params
                .output
                .clone()
                .create()
                .wrap_err_with(|| format!("Failed to create output `{}`", params.output))?;

            std::io::copy(&mut from, &mut to).wrap_err("Failed to copy input to output")?;

            info!("Copied input to output without conversion");
            Ok(())
        }
        // converting from vcf to bcf or vice versa
        (input, OutputFormat::VcfLike(output)) => {
            info!(from = ?input, to = ?output, "Converting");
            let pool = params.pool()?;
            let records = params.reader::<Raw>(pool.as_ref())?;
            let target = PartialOutput::new("converted output", &params.output);
            let output_path = target.write_path()?;
            let sink = output_path
                .clone()
                .create()
                .wrap_err_with(|| format!("Failed to create output `{}`", params.output))?;
            let writer = Writer::new(sink, output.into());
            let writer = match &pool {
                Some(pool) => writer.compression_threads_in(threads(pool).get(), Arc::clone(pool)),
                None => writer,
            };
            let copy = writer
                .write_header(records.header())
                .wrap_err_with(|| {
                    format!("Failed to create VCF writer for output file `{}`", params.output)
                })?
                .copy_all(records);
            let copy = match &pool {
                Some(pool) => copy.threads_in(threads(pool), Arc::clone(pool)),
                None => copy,
            };
            // seqair names the record a failed copy stopped at.
            let (_, index) = copy.run(|| (), |(), (), _| Ok(Keep::Yes)).wrap_err_with(|| {
                format!("Failed to copy `{}` to `{}`", params.input, params.output)
            })?;
            vcf_writer::write_index(&output_path, index)?;
            target.commit()
        }
        (_, OutputFormat::Bed(format)) => {
            vcf_to_bed(params, format).wrap_err("Failed to convert VCF to BED")
        }
    }
}

impl ConvertParams {
    fn formats(&self) -> Result<(vcf_writer::VcfFormat, OutputFormat)> {
        let input_format = match self.input_format {
            Some(format) => format,
            None => {
                if self.input.is_std() {
                    return Err(eyre!("Input is stdin but no input format was specified"))
                        .note("Please specify the input format with `--input-format`");
                } else {
                    vcf_writer::VcfFormat::guess_format(&self.input)
                        .wrap_err("Failed to guess input format from file extension")?
                }
            }
        };

        let output_format = match self.output_format {
            Some(format) => format,
            None => {
                if self.output.is_std() {
                    return Err(eyre!("Output is stdout but no output format was specified")
                        .note("Please specify the output format with `--output-format`"));
                } else {
                    OutputFormat::guess_format(&self.output)
                        .wrap_err("Failed to guess output format from file extension")?
                }
            }
        };

        Ok((input_format, output_format))
    }
}

impl ConvertParams {
    /// The threads beside the calling one, which reads and writes: `None`
    /// for `--threads 1`.
    fn pool(&self) -> Result<Option<Arc<ThreadPool>>> {
        let background = self.total_threads.saturating_sub(1);
        if background == 0 {
            return Ok(None);
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(background)
            .thread_name(|i| format!("rastair-convert-{i}"))
            .build()
            .wrap_err("Failed to start the conversion threads")?;
        Ok(Some(Arc::new(pool)))
    }

    /// A reader of the input, a file or stdin, decoding on `pool`.
    fn reader<F: Fields>(&self, pool: Option<&Arc<ThreadPool>>) -> Result<Reader<F>> {
        if self.input.is_std() {
            let reader = VcfStream::stdin().reader::<F>();
            match pool {
                Some(pool) => reader.threads_in(threads(pool), Arc::clone(pool)),
                None => reader,
            }
            .open()
            .wrap_err("Failed to open stdin to read VCF file")
        } else if self.input.is_file() {
            let file = VcfFile::open(self.input.path())
                .wrap_err_with(|| format!("Failed to open VCF file `{}`", self.input))?;
            let reader = file.reader::<F>();
            match pool {
                Some(pool) => reader.threads_in(threads(pool), Arc::clone(pool)),
                None => reader,
            }
            .open()
            .wrap_err_with(|| format!("Failed to open VCF file `{}`", self.input))
        } else {
            Err(eyre!("VCF input can only be file or stdin").note("If you need to convert from other source, please open an issue in the rastair2 repository"))
        }
    }
}

/// The `n` a reader, copy or compressor on `pool` is given: the pool's thread
/// count, of which each keeps a small multiple of batches in flight.
fn threads(pool: &ThreadPool) -> NonZeroUsize {
    NonZeroUsize::new(pool.current_num_threads()).unwrap_or(NonZeroUsize::MIN)
}

fn vcf_to_bed(params: &ConvertParams, format: BedFormat) -> Result<()> {
    let mut reader = params.reader::<VcfRecord>(params.pool()?.as_ref())?;
    let keys = VcfKeys::of(&reader.keys()).wrap_err("Failed to read the VCF header")?;

    let mut writer = BedWriter::new(&params.output, format).wrap_err_with(|| {
        format!("Failed to create BED writer for output file `{}`", params.output)
    })?;

    // `call` writes a position's main record first, then under `--all` its
    // rejected alts and its indels at the same position; the BED has one row
    // per position, as `call --bed` writes it.
    let mut last_row = None;
    while let Some(record) = reader.next_record().wrap_err("Failed to read record from VCF file")? {
        let locus = &record.0;
        let at = (locus.contig().index(), locus.start());
        if last_row == Some(at) {
            continue;
        }

        let Some(row) =
            Rastair1BedFormat::from_vcf(&keys, record, &params.bed_params, params.bed_counts)
                .wrap_err("Failed to convert record to BED format")?
        else {
            continue;
        };
        writer.write_record(&row).wrap_err("Failed to write record")?;
        last_row = Some(at);
    }

    Ok(())
}
