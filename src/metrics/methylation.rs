//! Methylation β per CpG a position takes part in.
//!
//! A position's CpG on a side is the reference's (`Original`) when the
//! reference base takes that side and an allele keeps it, else a called
//! alt's (`DeNovo`); a CpG whose C and G no allele has together is none
//! (`process::mark_called_cpgs`). β counts the reads on the strand that
//! converts the side whose neighbour in the read is the CpG partner
//! (`read_counts`). That test already leaves out every read of an allele
//! without the CpG, but for one case: a het genotype one of whose alleles is
//! the methylated read's base, on the same allele as the partner beside it
//! (`PileupMetrics::unconfounded`). There the variant allele's reads look
//! methylated, half of all reads are taken to be its, and β is adjusted.
//!
//! Counts come in two kinds. `M5mC_Strands` and the BED under
//! `--bed-counts raw` count the reads as observed. [`CpgBeta`]'s counts
//! (`DPM5mC`, `ADM5mC`, the BED `unmod` and `mod` columns) are those of the
//! alleles with the CpG (`allele_counts`): the same reads, less the variant
//! allele's half in that one case. They are whole reads while β is not
//! rounded, so there `mod / total` is within half a read of β, not equal.
//!
//! The VCF writes one slot per CpG, `Original` first, and a CpG no read shows
//! has no β ([`written`]); a reference CpG's position keeps its slot, empty,
//! when it is none.

use crate::{
    call::variant_calling::GenotypeTag,
    metrics::{PileupMetrics, ReadKey},
    utils::{IntoF64, logging::ThisIsABug},
    vcf::{CpgBeta, CpgOrigin, CpgSide, Methylated},
};
use color_eyre::{
    Result,
    eyre::{Context, ContextCompat as _},
};
use seqair_types::{Probability, SmallVec};
use std::num::NonZeroU32;
use tracing::instrument;

#[cfg(test)]
mod tests;

#[instrument(
    level="debug",
    skip_all,
    fields(contig = %current.contig_name(), pos = %current.pos()),
    name = "methylation_call"
)]
/// The β of each CpG side with reads; of two de-novo sides (a called `C` and a
/// called `G` alt), the C side's.
pub fn call(current: &PileupMetrics) -> Result<Methylated> {
    let mut methylated = Methylated::default();
    for side in [CpgSide::C, CpgSide::G] {
        if let Some((origin, beta)) =
            compute_beta(current, side).wrap_err_with(|| format!("{side:?}-side beta"))?
        {
            methylated.get_mut(origin).get_or_insert(beta);
        }
    }
    Ok(methylated)
}

/// The CpG this position takes on `side`, and its methylation beta if a read
/// shows it.
fn compute_beta(record: &PileupMetrics, side: CpgSide) -> Result<Option<(CpgOrigin, CpgBeta)>> {
    let Some(origin) = cpg_origin(record, side) else { return Ok(None) };

    let reads = read_counts(record, side);
    if reads.total() == 0 {
        return Ok(None);
    }

    let adjustment = genotype_adjustment(record, side);
    let beta = adjusted_beta(reads.modified.f(), reads.unmodified.f(), adjustment);
    let allele = allele_counts(reads, adjustment);
    let total_count = NonZeroU32::new(allele.total())
        .wrap_err_with(|| format!("{reads:?} leave the CpG's alleles no read"))
        .this_is_a_bug()?;

    Ok(Some((
        origin,
        CpgBeta {
            beta: Probability::new(beta).this_is_a_bug()?,
            mod_count: allele.modified,
            total_count,
        },
    )))
}

/// The CpGs the VCF (`M5mC`, `DPM5mC`, `ADM5mC`) writes for this position:
/// one per CpG [`origins`], Original first, so a value's slot says which CpG
/// it measures; `None` for a CpG no read shows, which has no β. A reference
/// CpG's position keeps its Original slot, empty, where called variants leave
/// no allele with the CpG.
pub fn written(record: &PileupMetrics) -> SmallVec<(CpgOrigin, Option<CpgBeta>), 2> {
    let methylated = &record.pos_metrics.methylated;
    let mut origins = origins(record);
    if record.lost_reference_cpg() {
        origins.insert(0, CpgOrigin::Original);
    }
    origins.into_iter().map(|origin| (origin, methylated.get(origin).copied())).collect()
}

/// The CpGs this position takes part in, Original first.
pub fn origins(record: &PileupMetrics) -> SmallVec<CpgOrigin, 2> {
    let present: SmallVec<CpgOrigin, 2> =
        [CpgSide::C, CpgSide::G].into_iter().filter_map(|side| cpg_origin(record, side)).collect();
    [CpgOrigin::Original, CpgOrigin::DeNovo]
        .into_iter()
        .filter(|origin| present.contains(origin))
        .collect()
}

/// The CpG whose reads are this column's methylation evidence, and the side
/// it takes: the reference base's (`Original`) over a de-novo one, unless
/// only the de-novo side has reads.
pub fn evidence(record: &PileupMetrics) -> Option<(CpgSide, CpgOrigin)> {
    let has_reads = |side| read_counts(record, side).total() > 0;
    [CpgSide::C, CpgSide::G]
        .into_iter()
        .filter_map(|side| Some((side, cpg_origin(record, side)?)))
        .min_by_key(|&(side, origin)| (!has_reads(side), origin != CpgOrigin::Original))
}

/// Determine the CpG origin for this position on the given side, or None if
/// this position doesn't have a CpG allele on that side.
fn cpg_origin(record: &PileupMetrics, side: CpgSide) -> Option<CpgOrigin> {
    // The reference base takes this side, in a reference CpG or beside a
    // called alt that makes one, where an allele keeps it (not under a
    // `1/1`, or a `1/2` of two alts); else a called alt does.
    let keeps_reference = record
        .pos_metrics
        .genotype
        .as_ref()
        .is_none_or(|gt| matches!(gt.genotype, GenotypeTag::HomRef | GenotypeTag::RefHet(_)));
    if keeps_reference && record.cpg_side_of(record.ref_base()) == Some(side) {
        Some(CpgOrigin::Original)
    } else {
        let mut called = record.alts.iter().filter(|alt| alt.called());
        called.any(|alt| record.cpg_side_of(alt.base) == Some(side)).then_some(CpgOrigin::DeNovo)
    }
}

/// A CpG side's reads that show it methylated and unmethylated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct CpgReads {
    pub(crate) modified: u32,
    pub(crate) unmodified: u32,
}

impl CpgReads {
    pub(crate) fn total(self) -> u32 {
        self.modified + self.unmodified
    }
}

/// The reads β counts on `side`: on the converting strand, those whose
/// neighbour in the read is the CpG partner.
pub(crate) fn read_counts(record: &PileupMetrics, side: CpgSide) -> CpgReads {
    let counts = match side {
        CpgSide::C => &record.after_counts,
        CpgSide::G => &record.before_counts,
    };
    let (strand, adj) = (side.strand(), side.adjacent_base());

    CpgReads {
        modified: counts.get(ReadKey { strand, current: side.mod_base(), adj }),
        unmodified: counts.get(ReadKey { strand, current: side.unmod_base(), adj }),
    }
}

/// How the genotype at this position affects the beta calculation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum GenotypeAdjustment {
    /// Normal beta: mod / (mod + unmod).
    None,
    /// The confounding base (T for C-side, A for G-side) is present as a het
    /// allele, so some mod-base reads come from the SNP, not methylation.
    HetConfounded,
}

fn genotype_adjustment(record: &PileupMetrics, side: CpgSide) -> GenotypeAdjustment {
    let Some(gt) = &record.pos_metrics.genotype else {
        return GenotypeAdjustment::None;
    };

    // A het one of whose alleles is the base a methylated read shows: the
    // reference (`T` under a de-novo `C`) only where an allele carries it,
    // and only where that allele has the partner beside it, as β counts
    // only the reads that do.
    if gt.genotype.is_heterozygous()
        && !record.unconfounded.contains(side)
        && gt
            .genotype
            .alleles()
            .into_iter()
            .any(|allele| record.allele_base(allele) == Some(side.mod_base()))
    {
        return GenotypeAdjustment::HetConfounded;
    }

    GenotypeAdjustment::None
}

fn adjusted_beta(mod_count: f64, unmod_count: f64, adjustment: GenotypeAdjustment) -> f64 {
    match adjustment {
        GenotypeAdjustment::HetConfounded => {
            let total = mod_count + unmod_count;
            let excess_mod = (mod_count - total / 2.).max(0.0);
            excess_mod / (unmod_count + excess_mod)
        }
        GenotypeAdjustment::None => mod_count / (mod_count + unmod_count),
    }
}

/// The reads of the alleles that carry the CpG, as whole reads: `reads` less
/// the ones a variant allele explains. An unmethylated read is never the
/// variant's, which reads as the methylated base.
fn allele_counts(reads: CpgReads, adjustment: GenotypeAdjustment) -> CpgReads {
    match adjustment {
        GenotypeAdjustment::HetConfounded => {
            let variant = half_to_even(reads.total()).min(reads.modified);
            CpgReads { modified: reads.modified - variant, unmodified: reads.unmodified }
        }
        GenotypeAdjustment::None => reads,
    }
}

/// Half of `total`, with an odd total's half rounded to the even neighbour.
///
/// Rounding always up or always down would shift the counts the same way at
/// every odd depth. This also leaves a single read with the CpG's alleles, so
/// that a CpG with a β never has a depth of 0.
fn half_to_even(total: u32) -> u32 {
    let half = total / 2;
    half + (total % 2) * (half % 2)
}
