#![cfg_attr(coverage_nightly, feature(coverage_attribute))]

// CLI modules
pub mod call;
pub use call::{CallParams, call};
mod call_reads;
pub use call_reads::{PerReadParams, call_reads};
mod convert;
pub use convert::{ConvertParams, convert};
mod mbias;
mod stutter;
pub use bam::{BamMode, BamRewriteArgs, BamSubcommand, rewrite as rewrite_bam};
pub use mbias::{MBiasParams, mbias};
pub use stutter::{StutterParams, stutter};
mod qc;
pub use qc::{QcParams, qc};

// utils
pub use utils::logging::setup_logging;

pub(crate) mod bam;
pub(crate) mod bed;
pub mod metrics;
mod regions;
pub(crate) mod train;
pub use train::{TrainModelParams, train_model};
mod verify;
pub use verify::{VerifyParams, verify};
pub(crate) mod io {
    pub mod formats;
    pub mod vcf_writer;
}
pub mod vcf;
pub(crate) mod utils {
    pub use seqair_types::*;

    pub mod file_helpers;

    pub mod logging;

    mod surrounding;
    pub use surrounding::{adjacent, map_surrounding};

    pub mod cli;

    mod conversion;
    pub use conversion::{IntoF32, IntoF64, default};

    pub mod mapping_quality;
    pub use mapping_quality::MappingQualityExt;

    mod grouping;
    pub use grouping::ByStrand;

    mod sequence_context;
    pub use sequence_context::SequenceContext;

    pub mod regions;
    pub use regions::CliRegionInput;

    mod stable_hash;
    pub use stable_hash::{hash_below, stable_hash};
}
#[cfg(test)]
mod pinned;
pub mod runtime;
pub(crate) mod sequence;
