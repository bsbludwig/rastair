use seqair_types::Probability;
use std::{fmt, num::NonZeroU32};

/// Whether a CpG is from the reference sequence or created by a de-novo variant.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CpgOrigin {
    Original,
    DeNovo,
}

/// Methylation measured at one CpG of a position.
///
/// The counts are the reads of the alleles that carry the CpG
/// (`metrics::methylation`). Where a variant allele's reads had to be
/// estimated they are rounded to whole reads and `beta` is not, so
/// `mod_count / total_count` is within half a read of `beta`, not equal.
#[derive(Clone, Copy)]
pub struct CpgBeta {
    pub beta: Probability,
    pub mod_count: u32,
    /// A CpG without reads has no measurement.
    pub total_count: NonZeroU32,
}

impl CpgBeta {
    pub fn unmod_count(&self) -> u32 {
        self.total_count.get().saturating_sub(self.mod_count)
    }
}

#[cfg_attr(coverage_nightly, coverage(off))]
impl fmt::Debug for CpgBeta {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "CpgBeta(beta={:.3}, {}/{})", *self.beta, self.mod_count, self.total_count)
    }
}

/// The methylation measured at a position, for the reference's CpG and for
/// one a called alt makes; neither for a position in no CpG or without reads.
#[derive(Clone, Copy, Default, Debug)]
#[must_use]
pub struct Methylated {
    pub original: Option<CpgBeta>,
    pub denovo: Option<CpgBeta>,
}

impl Methylated {
    pub fn get(&self, origin: CpgOrigin) -> Option<&CpgBeta> {
        match origin {
            CpgOrigin::Original => self.original.as_ref(),
            CpgOrigin::DeNovo => self.denovo.as_ref(),
        }
    }

    pub(crate) fn get_mut(&mut self, origin: CpgOrigin) -> &mut Option<CpgBeta> {
        match origin {
            CpgOrigin::Original => &mut self.original,
            CpgOrigin::DeNovo => &mut self.denovo,
        }
    }

    pub fn is_empty(&self) -> bool {
        self.original.is_none() && self.denovo.is_none()
    }
}
