use crate::{
    bed::{BedFormat, writer::BedWriter},
    io::formats::FromFileExtension as _,
    utils::cli,
};
use better_default::Default;
use clio::ClioPath;
use color_eyre::{Result, eyre::Context as _};
use tracing::{debug, instrument};

#[derive(Debug, Clone, clap::Args, Default)]
pub struct BedParams {
    /// Output BED file with the called methylated positions
    #[arg(long = "bed", required = false, default_missing_value = "-", num_args = 0..=1)]
    #[arg(help_heading = cli::sections::OUTPUT)]
    pub bed: Option<ClioPath>,

    /// Format of the output BED file
    ///
    /// If not specified, the format is guessed based on the file extension.
    #[arg(long, requires = "bed")]
    #[arg(help_heading = cli::sections::OUTPUT)]
    pub bed_format: Option<BedFormat>,

    /// Which reads the `unmod` and `mod` columns of the BED file count
    #[arg(long, requires = "bed", value_enum, default_value_t)]
    #[arg(help_heading = cli::sections::OUTPUT)]
    pub bed_counts: BedCounts,
}

/// The reads the `unmod` and `mod` columns count.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, clap::ValueEnum)]
pub enum BedCounts {
    /// Reads of the alleles that carry the CpG, the ones `beta_est` describes
    ///
    /// Where a heterozygous variant reads like a methylated base, the reads
    /// expected from the variant allele are left out.
    #[default]
    Adjusted,
    /// All reads as observed, including those of a variant that reads like a
    /// methylated base (the counts of Rastair 2.2 and earlier)
    Raw,
}

impl BedParams {
    pub fn bed_format(&self) -> BedFormat {
        if let Some(format) = self.bed_format {
            format
        } else if let Some(path) = &self.bed
            && let Some(path) = path.path().to_str()
            && let Some(format) = BedFormat::from_file_extension(path)
        {
            format
        } else {
            debug!(
                "Could not determine BED output format from file extension, defaulting to uncompressed"
            );
            BedFormat::Bed
        }
    }

    /// Writer for the configured output, in its format, writing to `path`.
    #[instrument(level = "debug", skip(self))]
    pub fn writer(&self, path: &ClioPath) -> Result<BedWriter<super::Rastair1BedFormat>> {
        BedWriter::new(path, self.bed_format())
            .wrap_err_with(|| format!("Failed to create BED writer for {path}"))
    }
}

/// Parameters for filtering BED records produced by `convert`
#[derive(Debug, Clone, clap::Args, Default)]
pub struct BedRecordsFilterParams {
    /// Include CpG positions with zero coverage
    ///
    /// This can be useful to get a complete list of CpG positions in the output BED file.
    /// Note that this requires the input data to contain a complete list of CpG positions,
    /// e.g. by using the `--all --cpgs-only` options when calling methylation.
    #[arg(long = "bed-include-empty")]
    #[arg(help_heading = cli::sections::FILTER)]
    pub include_empty: bool,
}
