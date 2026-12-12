//! The difficulty categories `ml train` spreads its sites over.
//!
//! A uniform draw of sites follows the genome, where poorly mappable
//! sequence, repeats and extreme GC hold a few percent of the variants each,
//! so the forests saw few of them and rejected most true SNVs there. Every
//! site falls in one category, the first listed that holds it, or
//! [`EASY`]; the draw takes each class's sites across the categories in
//! proportion to how often collection met them, with positives lifted to at
//! least [`CATEGORY_FLOOR`](super::reservoir::CATEGORY_FLOOR) of the draw.
//!
//! With `--difficult-regions`, each category is a BED. GIAB's `GRCh38`
//! stratifications, in this order:
//!
//! 1. `low_mappability`: `Union/GRCh38_alllowmapandsegdupregions`
//! 2. `repeats`: `LowComplexity/GRCh38_AllTandemRepeatsandHomopolymers_slop5`
//! 3. `extreme_gc`: `GCcontent/GRCh38_gclt25orgt65_slop50`
//! 4. `other_difficult`: `OtherDifficult/GRCh38_allOtherDifficultregions`
//!
//! Without, they are derived, close to GIAB's definitions:
//!
//! - `low_mappability`: the aligner placed the column's reads without
//!   confidence ([`placed_without_confidence`]). This reads the reads, so at
//!   a site near the boundary it can differ between the depths a site is
//!   read at, which puts that site's depths in different categories.
//! - `repeats`: within [`REPEAT_SLOP`] bp of a homopolymer of 7 bp or more,
//!   or of five or more perfect copies of a 2–6 bp unit.
//! - `extreme_gc`: under 25% or over 65% G or C in the 101 bp centred on the
//!   site.
//!
//! Segmental duplications have no sequence-only definition; their reads'
//! low MAPQ puts most of them in `low_mappability`.

use super::reservoir::Category;
use crate::{metrics::PileupMetrics, regions::ConfidentRegions, sequence::Segment};
use color_eyre::eyre::{Context as _, Result, ensure, eyre};
use seqair_types::SmolStr;
use std::{collections::HashSet, path::PathBuf, str::FromStr};
use tracing::info;

/// The category of every site no other holds.
pub(super) const EASY: &str = "easy";

/// Bases a derived repeat reaches past its ends, as GIAB's `slop5`.
const REPEAT_SLOP: usize = 5;
/// The shortest homopolymer a derived repeat is.
const MIN_HOMOPOLYMER: usize = 7;
/// The fewest perfect copies of a 2–6 bp unit a derived repeat holds.
const MIN_UNIT_COPIES: usize = 5;
/// Bases either side of a site its derived GC content is counted over.
const GC_FLANK: usize = 50;

/// One `--difficult-regions` value: `NAME=BED`.
#[derive(Debug, Clone)]
pub struct DifficultRegions {
    name: SmolStr,
    path: PathBuf,
}

impl FromStr for DifficultRegions {
    type Err = color_eyre::Report;

    fn from_str(value: &str) -> Result<Self> {
        let (name, path) = value
            .split_once('=')
            .ok_or_else(|| eyre!("expected NAME=BED, e.g. repeats=tandem_repeats.bed"))?;
        ensure!(!name.is_empty(), "the category in {value:?} has no name");
        ensure!(name != EASY, "{EASY:?} is the category of every site no BED holds");
        Ok(Self { name: name.into(), path: path.into() })
    }
}

/// The categories of one run, in the order a site is tried against them.
pub(super) enum Categories {
    Regions(Vec<(SmolStr, ConfidentRegions)>),
    Derived,
}

impl Categories {
    pub(super) fn load(regions: &[DifficultRegions]) -> Result<Self> {
        if regions.is_empty() {
            info!(categories = ?Self::Derived.names(), "Deriving the difficulty categories");
            return Ok(Self::Derived);
        }
        let mut names = HashSet::new();
        let loaded = regions
            .iter()
            .map(|DifficultRegions { name, path }| {
                ensure!(names.insert(name.clone()), "Category {name} is given twice");
                let regions = ConfidentRegions::load(path).wrap_err_with(|| {
                    format!("Failed to load the {name} regions from {}", path.display())
                })?;
                Ok((name.clone(), regions))
            })
            .collect::<Result<Vec<_>>>()?;
        let categories = Self::Regions(loaded);
        ensure!(
            categories.len() <= usize::from(u8::MAX),
            "At most {} difficulty categories are supported",
            u8::MAX
        );
        info!(categories = ?categories.names(), "Loaded the difficulty categories");
        Ok(categories)
    }

    /// Every category's name, by [`Category`] index; [`EASY`] is last.
    pub(super) fn names(&self) -> Vec<SmolStr> {
        let mut names: Vec<SmolStr> = match self {
            Self::Regions(regions) => regions.iter().map(|(name, _)| name.clone()).collect(),
            Self::Derived => ["low_mappability", "repeats", "extreme_gc"].map(SmolStr::from).into(),
        };
        names.push(EASY.into());
        names
    }

    pub(super) fn len(&self) -> usize {
        match self {
            Self::Regions(regions) => regions.len() + 1,
            Self::Derived => 4,
        }
    }

    pub(super) fn of(&self, segment: &Segment, column: &PileupMetrics) -> Category {
        let first = match self {
            Self::Regions(regions) => regions
                .iter()
                .position(|(_, regions)| regions.contains(&segment.contig, column.pos.as_u64())),
            Self::Derived => {
                let at = segment.pos_to_idx(column.pos).ok();
                let sequence = segment.sequence.as_slice();
                if placed_without_confidence(column) {
                    Some(0)
                } else if at.is_some_and(|at| near_a_repeat(sequence, at)) {
                    Some(1)
                } else if at.is_some_and(|at| extreme_gc(sequence, at)) {
                    Some(2)
                } else {
                    None
                }
            }
        };
        let index = first.unwrap_or(self.len().saturating_sub(1));
        Category(u8::try_from(index).unwrap_or(u8::MAX))
    }
}

/// Whether the aligner placed a column's reads without confidence: their RMS
/// MAPQ is under 40, or a tenth of the reads were MAPQ 0 ones the read filter
/// left out.
pub(super) fn placed_without_confidence(column: &PileupMetrics) -> bool {
    let metrics = &column.pos_metrics;
    let reads = u64::from(metrics.depth) + u64::from(metrics.mapq0);
    let unplaced = metrics.mapq0 > 0 && u64::from(metrics.mapq0).saturating_mul(10) >= reads;
    unplaced || *metrics.mapq < 40.0
}

/// Whether a homopolymer of [`MIN_HOMOPOLYMER`] bp or more, or
/// [`MIN_UNIT_COPIES`] perfect copies of a 2–6 bp unit, reach within
/// [`REPEAT_SLOP`] bp of `at`.
fn near_a_repeat(sequence: &[u8], at: usize) -> bool {
    (1..=6).any(|unit| {
        let length = if unit == 1 { MIN_HOMOPOLYMER } else { unit * MIN_UNIT_COPIES };
        // A repeat of `length` bp that comes within the slop of `at` starts
        // no further left than this, and ends no further right.
        let from = at.saturating_sub(REPEAT_SLOP + length);
        let to = at.saturating_add(REPEAT_SLOP + length).min(sequence.len());
        // `run` counts the bases since the last break of period `unit`.
        let mut run = 0;
        for i in from..to.saturating_sub(unit) {
            let (Some(&here), Some(&there)) = (sequence.get(i), sequence.get(i + unit)) else {
                break;
            };
            let here = here.to_ascii_uppercase();
            if here != b'N' && here == there.to_ascii_uppercase() {
                run += 1;
                // The repeat holding `i` spans `i + 1 - run ..= i + unit`.
                let (start, end) = ((i + 1).saturating_sub(run), i + unit);
                if run + unit >= length
                    && start <= at.saturating_add(REPEAT_SLOP)
                    && end.saturating_add(REPEAT_SLOP) >= at
                {
                    return true;
                }
            } else {
                run = 0;
            }
        }
        false
    })
}

/// Whether under 25% or over 65% of the A, C, G and T bases within
/// [`GC_FLANK`] bp of `at` are G or C.
fn extreme_gc(sequence: &[u8], at: usize) -> bool {
    let from = at.saturating_sub(GC_FLANK);
    let to = at.saturating_add(GC_FLANK + 1).min(sequence.len());
    let (mut gc, mut called) = (0_u32, 0_u32);
    for base in sequence.get(from..to).unwrap_or_default() {
        match base.to_ascii_uppercase() {
            b'G' | b'C' => {
                gc += 1;
                called += 1;
            }
            b'A' | b'T' => called += 1,
            _ => {}
        }
    }
    // Too few bases to say, at a contig's end or in a gap.
    if called < 50 {
        return false;
    }
    let share = f64::from(gc) / f64::from(called);
    !(0.25..=0.65).contains(&share)
}

#[cfg(test)]
mod tests {
    use super::*;
    use hegel::generators as gs;

    #[test]
    fn a_homopolymer_of_seven_is_a_repeat_up_to_the_slop() {
        let sequence = b"ACGTACGTACGTACGTAAAAAAAGCTTGACCGATCGGAT";
        let (start, end) = (16, 23);
        assert!(near_a_repeat(sequence, start));
        assert!(near_a_repeat(sequence, end - 1));
        assert!(near_a_repeat(sequence, start - REPEAT_SLOP));
        assert!(near_a_repeat(sequence, end - 1 + REPEAT_SLOP));
        assert!(!near_a_repeat(sequence, start - REPEAT_SLOP - 1));
        assert!(!near_a_repeat(sequence, end + REPEAT_SLOP));
    }

    #[test]
    fn six_bases_of_a_homopolymer_or_four_copies_of_a_unit_are_not() {
        assert!(!near_a_repeat(b"ACGTACGTAAAAAAGCATGCATG", 10));
        assert!(!near_a_repeat(b"ACGTACGCACACACAGTTGCATGCA", 10));
        assert!(near_a_repeat(b"ACGTACGCACACACACAGTTGCATGCA", 10));
    }

    #[test]
    fn soft_masked_bases_count_and_n_does_not() {
        assert!(near_a_repeat(b"ACGTACGTaaaaAAAGCATGCATG", 10));
        assert!(!near_a_repeat(b"ACGTACGTNNNNNNNNNNGCATGCATG", 12));
    }

    /// A perfect repeat of any 1–6 bp unit, long enough, is one wherever it
    /// sits, and so is every base it covers.
    #[hegel::test]
    fn a_long_enough_repeat_is_found_at_every_base_it_covers(tc: hegel::TestCase) {
        let unit_length = tc.draw(gs::integers::<usize>().min_value(1).max_value(6));
        let unit: Vec<u8> = tc.draw(
            gs::vecs(gs::sampled_from(b"ACGT".to_vec()))
                .min_size(unit_length)
                .max_size(unit_length),
        );
        let copies = if unit_length == 1 { MIN_HOMOPOLYMER } else { MIN_UNIT_COPIES };
        let copies = copies + tc.draw(gs::integers::<usize>().max_value(3));
        let flank = tc.draw(gs::integers::<usize>().max_value(30));
        let mut sequence = vec![b'N'; flank];
        for _ in 0..copies {
            sequence.extend_from_slice(&unit);
        }
        sequence.extend(std::iter::repeat_n(b'N', 20));
        let at = flank + tc.draw(gs::integers::<usize>().max_value(copies * unit_length - 1));
        assert!(near_a_repeat(&sequence, at), "{:?} at {at}", String::from_utf8_lossy(&sequence));
    }

    #[test]
    fn gc_is_extreme_below_a_quarter_and_above_two_thirds() {
        let window = |gc: usize| {
            let mut sequence = vec![b'G'; gc];
            sequence.extend(std::iter::repeat_n(b'A', 101 - gc));
            sequence
        };
        assert!(extreme_gc(&window(20), 50));
        assert!(!extreme_gc(&window(30), 50));
        assert!(!extreme_gc(&window(60), 50));
        assert!(extreme_gc(&window(70), 50));
        assert!(!extreme_gc(&[b'N'; 101], 50), "a gap has no GC to speak of");
    }

    #[test]
    fn a_category_needs_a_name_and_easy_is_taken() {
        assert!("repeats=r.bed".parse::<DifficultRegions>().is_ok());
        assert!("r.bed".parse::<DifficultRegions>().is_err());
        assert!("=r.bed".parse::<DifficultRegions>().is_err());
        assert!("easy=r.bed".parse::<DifficultRegions>().is_err());
    }
}
