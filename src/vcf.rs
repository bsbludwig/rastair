//! VCF/BCF schema and direct record emission.
//!
//! The schema (every INFO/FORMAT/FILTER field) is defined once in [`schema`]
//! and encoded straight from [`PileupMetrics`](crate::metrics::PileupMetrics)
//! by [`emit`] using seqair's typestate writer — there is no intermediate
//! record struct. The domain field types (`CpgSide`, `Methylated`, …) live in
//! their own modules and are read directly during emission.
//!
//! See
//! <https://github.com/samtools/hts-specs/blob/0d7f8774658f7cee0a4540b0682174e460726432/VCFv4.5.tex>
//! for the VCF spec.

use seqair_types::SmolStr;

mod cpg;
pub(crate) use cpg::CpgRead;
pub use cpg::{CpgSide, TapsContext};
mod methylation;
pub use methylation::{CpgBeta, CpgOrigin, Methylated};
mod filter;
pub use filter::RastairFilter;

pub mod schema;
pub use schema::{FieldConfig, FormatFieldId, InfoFieldId, Schema, register};

mod emit;
pub use emit::emit_pileup;

pub use crate::metrics::MethylationEvidenceStrandInfo;
pub use crate::utils::SequenceContext;

/// A contig (chromosome) entry for the VCF header.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct Contig {
    /// Name of the contig (chromosome).
    pub name: SmolStr,
    /// Length of the contig.
    pub length: u64,
}

/// Whether a record that was read passed its filters. A `FILTER` of `.`
/// counts: some truth sets never write `PASS` (GIAB v5.0q), and it is how
/// htslib's `bcf_has_filter(…, "PASS")` reads one.
pub(crate) fn passed_filters(site: &seqair::vcf::Site) -> bool {
    use seqair::vcf::FilterStatus;
    matches!(site.filters().status(), FilterStatus::Pass | FilterStatus::Missing)
}
