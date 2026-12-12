//! The depth a run gives a column, which the forests take read counts
//! relative to (`pos_depth_rel`, `ev_ad_alt_rel` and the like).
//!
//! It is measured once, before any segment: the median depth of every covered
//! column of [`PROBES`] index bins spread evenly over the contigs the index
//! finds reads on. The probes depend on the alignment file and the reference
//! alone, so neither `-l` nor where the segments are cut moves the depth, and
//! a segment's calls do not depend on its neighbours. The probes go through
//! `call`'s read filters, so a downsampled run (training's depth grid) is
//! measured at its own depth.

use super::{ColumnKeep, Engine, PileupMappingParams, get_pileups_held, pileups::DepthHistogram};
use crate::sequence::SeqairReaders;
use color_eyre::eyre::{Result, WrapErr as _, eyre};
use rayon::prelude::*;

/// Windows [`RunDepth::measure`] piles up.
const PROBES: usize = 64;
/// Bases one probe spans: a BAI's finest bin.
const PROBE_LEN: u64 = 16_384;

/// The median depth of a run's covered columns, after the read filters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RunDepth(f32);

impl RunDepth {
    /// `None` unless `depth` is a positive number.
    pub fn new(depth: f32) -> Option<Self> {
        (depth.is_finite() && depth > 0.0).then_some(Self(depth))
    }

    pub fn get(self) -> f32 {
        self.0
    }

    /// The median of `histogram`, as a run's depth.
    pub fn of(histogram: &DepthHistogram) -> Option<Self> {
        Self::new(histogram.median()? as f32)
    }

    /// Pile up the run's probes on the current rayon pool, with `mapping`'s
    /// read filters. `None` when no read passes them.
    pub fn measure(readers: &SeqairReaders, mapping: PileupMappingParams) -> Result<Option<Self>> {
        let mapping = PileupMappingParams {
            columns: ColumnKeep::Candidates,
            engine: Engine::ColumnsOnly,
            gpu: false,
            ..mapping
        };
        let probes = spread(readers.windows_with_reads(PROBE_LEN), PROBES);
        let histograms = probes
            .into_par_iter()
            .map_init(
                || readers.fork(),
                |fork, probe| -> Result<DepthHistogram> {
                    let fork = fork
                        .as_mut()
                        .map_err(|e| eyre!("Failed to open readers in worker thread: {e:#}"))?;
                    let (_, _, held) = get_pileups_held(fork, &probe, &mapping)
                        .wrap_err_with(|| format!("Failed to pile up {probe} for the run depth"))?;
                    Ok(held.column_depths)
                },
            )
            .collect::<Result<Vec<_>>>()?;
        let mut all = DepthHistogram::default();
        for histogram in &histograms {
            all.merge(histogram);
        }
        Ok(Self::of(&all))
    }
}

/// `count` of `items`, evenly spaced and in order: the middle one of each of
/// `count` equal runs. All of them when there are no more than `count`.
fn spread<T>(items: Vec<T>, count: usize) -> Vec<T> {
    let len = items.len();
    if len <= count {
        return items;
    }
    let mut picks = (0..count).map(|i| (2 * i + 1) * len / (2 * count)).peekable();
    items
        .into_iter()
        .enumerate()
        .filter_map(|(index, item)| picks.next_if_eq(&index).map(|_| item))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use hegel::{TestCase, generators as gs};

    #[hegel::test]
    fn spread_picks_evenly_spaced_items_in_order(tc: TestCase) {
        let len = tc.draw(gs::integers::<usize>().min_value(0).max_value(2_000));
        let count = tc.draw(gs::integers::<usize>().min_value(1).max_value(200));
        let picked = spread((0..len).collect(), count);

        assert_eq!(picked.len(), len.min(count));
        assert!(picked.windows(2).all(|pair| pair.first() < pair.last()));
        if len > count {
            // Each pick lies in its own share of the items, from the share's
            // first whole index on.
            for (i, &pick) in picked.iter().enumerate() {
                assert!(pick >= i * len / count && pick * count < (i + 1) * len, "{pick} of {len}");
            }
        }
    }

    #[test]
    fn a_run_depth_is_a_positive_number() {
        assert_eq!(RunDepth::new(0.0), None);
        assert_eq!(RunDepth::new(f32::NAN), None);
        assert_eq!(RunDepth::new(-3.0), None);
        assert_eq!(RunDepth::new(12.5).map(RunDepth::get), Some(12.5));
        assert_eq!(RunDepth::of(&DepthHistogram::default()), None);
        assert_eq!(RunDepth::of(&[3, 7, 7, 9].into_iter().collect()), RunDepth::new(7.0));
    }
}
