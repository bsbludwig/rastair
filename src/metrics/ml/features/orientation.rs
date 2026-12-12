//! The strand a feature row is written from.
//!
//! A site and its strand mirror (reference and reads reverse-complemented,
//! OT and OB swapped) are the same molecule, so the forests must score them
//! alike. Rows are therefore written in one [`Orientation`] per site, chosen
//! from what the mirror swaps: a site with a de-novo CpG side is written from
//! the strand on which its alt is the CpG's `C`, any other from the strand
//! that reads its reference as a pyrimidine (`C` or `T`), which puts a
//! reference CpG's alt at its `C` as well. A row then holds:
//!
//! - reference and alt base, complemented when mirrored;
//! - the context bases, complemented and in reverse order when mirrored;
//! - every OT/OB pair swapped when mirrored, which also flips the strand
//!   ratios built from them;
//! - `pos_in_read` from the read's 5′ end as sequenced (`ReadFields`), the
//!   same from either strand;
//! - the region entropy, summed over complementary bases in pairs.
//!
//! The CpG and de-novo models' own features (`alt_score`, `*_adj`,
//! `beta_ratio`) read the reference-orientation metrics, but each picks its
//! strands by CpG side, so they come out the same either way.
//! `canonical_rows_are_mirror_invariant` (`standard.rs`) checks the rows of
//! columns without engine scores (`ev_*`) and with the entropy at 0; the
//! entropy has a property of its own (`metrics::entropy`).
//!
//! shortcut: where overlapping mates agree, the column keeps the mate that
//! starts first (`drops_overlapping_mate`, `from_seqair::column`), which is
//! the other mate in the mirror, so the kept read's qualities and position
//! can differ there; choose the mate by something the mirror keeps when the
//! models are next retrained.

use crate::{
    metrics::{AlleleMetrics, MetricsForAlt},
    utils::{ByStrand, SequenceContext},
    vcf::CpgSide,
};
use seqair_types::Base;
use std::ops::Deref;

/// Which strand a feature row is written from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Orientation {
    /// As the reference reads.
    Reference,
    /// As the reverse complement of the reference reads.
    Mirrored,
}

impl Orientation {
    /// The orientation `site`'s row is written in. An `N` reference without
    /// a CpG side takes [`Orientation::Reference`]; no row is scored there.
    pub fn of(site: &MetricsForAlt<'_>) -> Self {
        site.denovo_side().map_or_else(|| Self::pyrimidine(site.metrics.reference_base), Self::cpg)
    }

    /// The orientation that reads `reference` as a `C` or a `T`.
    pub fn pyrimidine(reference: Base) -> Self {
        match reference {
            Base::A | Base::G => Self::Mirrored,
            Base::C | Base::T | Base::Unknown => Self::Reference,
        }
    }

    /// The orientation in which `side` is the CpG's `C`.
    fn cpg(side: CpgSide) -> Self {
        match side {
            CpgSide::C => Self::Reference,
            CpgSide::G => Self::Mirrored,
        }
    }

    /// `value` as this orientation reads it.
    pub fn orient<T: Mirror>(self, value: &T) -> Oriented<T> {
        Oriented(match self {
            Self::Reference => value.clone(),
            Self::Mirrored => value.mirrored(),
        })
    }
}

/// A value read in a row's [`Orientation`]. Only [`Orientation::orient`]
/// builds one, so a feature that takes it cannot see the reference's.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Oriented<T>(T);

impl<T> Deref for Oriented<T> {
    type Target = T;

    fn deref(&self) -> &T {
        &self.0
    }
}

/// What a value becomes seen from the other strand.
pub trait Mirror: Clone {
    fn mirrored(&self) -> Self;
}

impl Mirror for Base {
    fn mirrored(&self) -> Self {
        self.inverse()
    }
}

impl<T: Clone> Mirror for ByStrand<T> {
    fn mirrored(&self) -> Self {
        ByStrand { ot: self.ob.clone(), ob: self.ot.clone() }
    }
}

impl Mirror for SequenceContext {
    fn mirrored(&self) -> Self {
        let complement = |base: Option<Base>| base.map(|base| base.inverse());
        SequenceContext {
            before_2: complement(self.after_2),
            before_1: complement(self.after_1),
            me: self.me.inverse(),
            after_1: complement(self.before_1),
            after_2: complement(self.before_2),
        }
    }
}

impl Mirror for AlleleMetrics {
    fn mirrored(&self) -> Self {
        // Every field by name: a per-strand one added later must be
        // mirrored here to compile.
        let AlleleMetrics {
            base,
            depth,
            baseq,
            mapq,
            strand_count,
            baseq_s,
            mapq_s,
            num_aligned_bases,
            num_indels,
            position_in_read,
            allele_frequency,
        } = self.clone();
        AlleleMetrics {
            base: base.inverse(),
            depth,
            baseq,
            mapq,
            strand_count: strand_count.mirrored(),
            baseq_s: baseq_s.mirrored(),
            mapq_s: mapq_s.mirrored(),
            num_aligned_bases,
            num_indels,
            position_in_read,
            allele_frequency,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqair_types::Base::*;

    /// The orientation of a site's mirror is the other one, so both are
    /// written the same way round.
    #[test]
    fn a_mirror_takes_the_other_orientation() {
        for base in [A, C, G, T] {
            assert_ne!(Orientation::pyrimidine(base), Orientation::pyrimidine(base.inverse()));
        }
        assert_ne!(Orientation::cpg(CpgSide::C), Orientation::cpg(CpgSide::G));
    }
}
