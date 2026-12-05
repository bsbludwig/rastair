mod format;
mod metrics_to_bed;
mod params;
mod sanity_check;
mod vcf_to_bed;

pub use format::{CpgRow, GenotypeString, Rastair1BedFormat, beta_column};
pub use params::*;
pub use vcf_to_bed::{VcfKeys, VcfRecord};
