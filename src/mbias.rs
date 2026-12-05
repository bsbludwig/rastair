//! `rastair mbias`: methylation by distance from each read end, and the
//! `--nOT`/`--nOB` that mask the ends where it is biased.
//!
//! The distances are the ones `call` masks by, so a suggested cutoff removes
//! exactly the bases it was measured on: a base's distance from either end is
//! counted in the read as the BAM stores it, soft clips included, and from
//! that read's own ends ([`ReadEnds`]), so reads of any length line up at both
//! ends. Strand, read direction and the [`Mate`] that picks the mask value
//! follow `call` too; `read_ends_decide_what_keep_range_keeps` in
//! `read_masking.rs` pins the two together.
//!
//! Each `(strand, mate, end)` profile is cut on its own, from the distances
//! with at least one call. Its middle 60% (by rank, at least the second and at
//! most the second-to-last) sets a mean methylation and the range of 99.9%
//! Clopper–Pearson intervals; from the profile's middle rank towards the end,
//! the first distance whose methylation lies outside that range, more than
//! `MAX_BETA_DEVIATION` from the mean, and whose own interval misses the mean,
//! is masked along with everything nearer the end. Fewer than three
//! distances give no cutoff. The rule is the one the R report used, per
//! contig, before this command replaced it.
//!
//! All reads of the run are pooled, so `-l` restricts what the cutoffs are
//! computed from, as `call` would apply them to a run over the same region.

use crate::{
    bed::reader::{RastairBedReader, RastairCall},
    call::variant_calling::{
        Mate, Pairing, QualityFilterParams, ReadDirection, ReadEnds, ReadFlags, ReadMask,
        ReadMaskSetting,
    },
    call_reads::{
        CpgObservation, WorkerReaders, for_each_cpg, for_each_owned_record,
        infer_strand_from_mismatch_motifs,
    },
    runtime::{progress, progress::ProgressTracker, segments, threads},
    sequence::{ChunkRegion, ReaderParams, Segment, segment_length},
    utils::{MappingQualityExt, cli},
    vcf::{CpgRead, CpgSide},
};
use clio::ClioPath;
use color_eyre::{
    Result,
    eyre::{Context as _, ContextCompat as _, ensure},
};
use rustc_hash::FxHashMap;
use seqair::bam::RawBamRecord;
use seqair_types::Strand;
use std::{io::Write as _, thread::available_parallelism};
use tracing::{debug, info, instrument};

/// Confidence of the per-distance intervals.
const CONFIDENCE: f64 = 0.999;
/// How far a distance's methylation must be from the middle's mean to count
/// as biased, besides lying outside the middle's intervals.
const MAX_BETA_DEVIATION: f64 = 0.05;
/// Reference fetched past each segment, for the reads that start in it and
/// run over its end.
const SEGMENT_OVERLAP: u64 = 1_000;

#[derive(Debug, Clone, clap::Args)]
pub struct MBiasParams {
    #[command(flatten)]
    pub segments: ReaderParams,

    /// BED file `rastair call` wrote, to count de-novo CpGs too
    #[arg(long)]
    #[arg(value_parser=clap::value_parser!(ClioPath).exists().is_file(), value_hint=clap::ValueHint::FilePath)]
    #[arg(help_heading = cli::sections::INPUT)]
    pub calls: Option<ClioPath>,

    #[command(flatten)]
    pub reads: ReadSelection,

    /// Write methylation per strand, read and distance from each read end
    ///
    /// A tab-separated table with the columns `strand`, `read` (`R1`/`R2` as
    /// in `--nOT`/`--nOB`), `end` (`5p`/`3p`), `distance` (0 is the last base
    /// of the read at that end), `methylated`, `unmethylated`, `beta`,
    /// `ci_low` and `ci_high` (99.9% Clopper–Pearson).
    #[arg(long, value_name = "TSV")]
    #[arg(value_parser=clap::value_parser!(ClioPath), value_hint=clap::ValueHint::FilePath)]
    #[arg(help_heading = cli::sections::OUTPUT)]
    pub table: Option<ClioPath>,

    /// Maximum length of a segment in bases
    ///
    /// Used for splitting work between threads. Between 1,000 and 1,000,000.
    #[arg(long, default_value_t = 100_000, value_parser = segment_length())]
    #[arg(help_heading = cli::sections::PROCESSING)]
    pub segment_max_length: u64,

    /// Number of threads to use. Will use all available threads when not
    /// specified.
    #[arg(short='@', long = "threads", default_value_t = available_parallelism().map(|n|n.get()).unwrap_or(1).max(1))]
    #[arg(help_heading = cli::sections::PROCESSING)]
    pub threads: usize,
}

/// Which reads and bases count, and their strand: as in `rastair call`.
#[derive(Debug, Clone, Default, clap::Args)]
pub struct ReadSelection {
    #[command(flatten)]
    pub read_flags: ReadFlags,

    #[command(flatten)]
    pub quality: QualityFilterParams,

    /// Enable unpaired mode, as for `rastair call`
    ///
    /// Unpaired reads are accepted and strand assignment uses only the
    /// read's alignment direction (forward=OT, reverse=OB).
    #[arg(long)]
    #[arg(help_heading = cli::sections::FILTER)]
    pub unpaired: bool,

    /// Guess OT/OB read orientation from mismatch motifs, as for `rastair call`
    #[arg(long)]
    #[arg(help_heading = cli::sections::PROCESSING)]
    pub guess_read_orientation: bool,
}

/// Measures M-bias over the run's reads, writes the table if asked, and prints
/// the `--nOT`/`--nOB` arguments that mask the biased ends.
#[instrument(level = "debug", skip_all)]
pub fn mbias(params: &MBiasParams) -> Result<()> {
    ensure!(
        !params.table.as_ref().is_some_and(ClioPath::is_std),
        "`--table` needs a file: the suggested arguments go to stdout"
    );
    let counts = count(params)?;

    if let Some(table) = &params.table {
        let mut file = table.clone().create().wrap_err("Failed to create the M-bias table")?;
        counts.write_table(&mut file).wrap_err("Failed to write the M-bias table")?;
        info!(path = %table.display(), "Wrote M-bias table");
    }

    let cutoffs = counts.cutoffs();
    info!(nOT = %cutoffs.ot, nOB = %cutoffs.ob, "Suggested read-end masks");
    writeln!(std::io::stdout().lock(), "--nOT {} --nOB {}", cutoffs.ot, cutoffs.ob)
        .wrap_err("Failed to write the suggested arguments")?;
    Ok(())
}

fn count(params: &MBiasParams) -> Result<MBiasCounts> {
    let readers = params.segments.readers().wrap_err("Failed to read BAM/FASTA files")?;
    let regions: Vec<ChunkRegion> = readers
        .segments(params.segment_max_length, 0)
        .wrap_err("Could not fetch segments from BAM file")?
        .collect();
    if let Some(bed_path) = &params.calls {
        RastairBedReader::new(bed_path)
            .wrap_err_with(|| format!("Failed to read calls from BED file {bed_path}"))?;
    }

    progress::register_signal_handler();
    let panics = threads::PanicCheck::start();
    let total_segments = regions.len();
    let mut progress = ProgressTracker::new(total_segments);
    let failed_segments = &segments::FailedSegments::default();
    let pool = rayon::ThreadPoolBuilder::new()
        .thread_name(|idx| format!("worker-{idx}"))
        .num_threads(params.threads.max(1))
        .build()
        .wrap_err("Failed to create thread pool for rayon")?;

    let mut counts = MBiasCounts::default();
    segments::process_in_order(
        &pool,
        None,
        &regions,
        || WorkerReaders::open(&params.segments, params.calls.as_ref()),
        |WorkerReaders { bam, calls }, region| {
            let mut segment_counts = MBiasCounts::default();
            for_each_owned_record(
                bam,
                calls.as_mut(),
                region,
                SEGMENT_OVERLAP,
                |record, segment, calls| {
                    params.reads.count_record(&mut segment_counts, record, segment, calls)
                },
            )
            .map_or_else(
                |error| {
                    failed_segments.record(&region.region, error);
                    Ok(MBiasCounts::default())
                },
                |()| Ok(segment_counts),
            )
        },
        |segment_counts| {
            counts.merge(segment_counts);
            progress.segment_done();
            Ok(())
        },
    )?;
    panics.finish()?;
    failed_segments.check(total_segments)?;
    Ok(counts)
}

impl ReadSelection {
    /// Counts the calls `record` holds, if `call` would count the read.
    fn count_record(
        &self,
        counts: &mut MBiasCounts,
        record: &RawBamRecord,
        segment: &Segment,
        calls: &FxHashMap<u32, RastairCall>,
    ) -> Result<()> {
        let pairing = Pairing::from_unpaired_flag(self.unpaired);
        if !self.read_flags.filter_flags(record.flags().raw(), pairing)
            || !record.mapq().at_least(self.quality.min_mapq)
        {
            return Ok(());
        }
        // A read running past the fetched reference is too long for this
        // command's reads; its reference would be missing.
        let read_end = record.end_pos().map_or(0, |last| last.as_u64().saturating_add(1));
        if read_end > segment.range.start.saturating_add(segment.sequence.len() as u64) {
            debug!(read_end, "Skipping a read that runs past the fetched reference");
            return Ok(());
        }
        let strand = if self.guess_read_orientation {
            Some(infer_strand_from_mismatch_motifs(record, segment))
        } else {
            Strand::from_flags(record.flags())
        };
        let Some(strand) = strand else { return Ok(()) };
        let direction = ReadDirection::of(record.flags());
        let len = u32::try_from(record.seq_len()).wrap_err("read length exceeded u32")?;
        let quals = record.qual();
        let side = CpgSide::converted_on(strand);
        for_each_cpg(record, segment, calls, side, |CpgObservation { qpos, read, .. }| {
            let methylated = match read {
                CpgRead::Methylated => true,
                CpgRead::Unmethylated => false,
                CpgRead::OtherAllele => return Ok(()),
            };
            let base_quality = quals.and_then(|quals| quals.get(qpos)).copied();
            if !base_quality.is_some_and(|baseq| self.quality.keeps_base(baseq)) {
                return Ok(());
            }
            let qpos = u32::try_from(qpos).wrap_err("read position exceeded u32")?;
            counts.add(strand, direction, len, qpos, methylated)
        })
    }
}

/// Which end of a read a distance is measured from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReadEnd {
    FivePrime,
    ThreePrime,
}

impl ReadEnd {
    const fn label(self) -> &'static str {
        match self {
            Self::FivePrime => "5p",
            Self::ThreePrime => "3p",
        }
    }
}

/// Calls at each distance from one read end.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct Profile {
    by_distance: Vec<Calls>,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct Calls {
    methylated: u64,
    unmethylated: u64,
}

impl Calls {
    const fn total(self) -> u64 {
        self.methylated.saturating_add(self.unmethylated)
    }
}

impl Profile {
    fn add(&mut self, distance: u32, methylated: bool) {
        let distance = distance as usize;
        if self.by_distance.len() <= distance {
            self.by_distance.resize(distance.saturating_add(1), Calls::default());
        }
        if let Some(calls) = self.by_distance.get_mut(distance) {
            if methylated {
                calls.methylated = calls.methylated.saturating_add(1);
            } else {
                calls.unmethylated = calls.unmethylated.saturating_add(1);
            }
        }
    }

    fn merge(&mut self, other: Self) {
        if self.by_distance.len() < other.by_distance.len() {
            self.by_distance.resize(other.by_distance.len(), Calls::default());
        }
        for (mine, theirs) in self.by_distance.iter_mut().zip(other.by_distance) {
            mine.methylated = mine.methylated.saturating_add(theirs.methylated);
            mine.unmethylated = mine.unmethylated.saturating_add(theirs.unmethylated);
        }
    }

    /// The distances with at least one call, nearest the end first.
    fn points(&self) -> Vec<Point> {
        self.by_distance
            .iter()
            .zip(0_u32..)
            .filter(|(calls, _)| calls.total() > 0)
            .map(|(&calls, distance)| Point::new(distance, calls))
            .collect()
    }

    /// The bases to mask from this end; see the module docs for the rule.
    fn cutoff(&self) -> u32 {
        let points = self.points();
        let n = points.len();
        if n < 3 {
            return 0;
        }
        // Ranks are 1-based in the rule, as in the R code it was ported from.
        let first_middle = (n / 5).max(2);
        let last_middle = n.saturating_mul(4).div_ceil(5).min(n - 1);
        let Some(middle) = points.get(first_middle - 1..last_middle) else { return 0 };
        let mean = middle.iter().map(|point| point.beta).sum::<f64>() / middle.len() as f64;
        let ci_low = middle.iter().map(|point| point.ci_low).fold(f64::INFINITY, f64::min);
        let ci_high = middle.iter().map(|point| point.ci_high).fold(f64::NEG_INFINITY, f64::max);

        let biased = |point: &&Point| {
            !(ci_low..=ci_high).contains(&point.beta)
                && (point.beta - mean).abs() > MAX_BETA_DEVIATION
                && !(point.ci_low..=point.ci_high).contains(&mean)
        };
        points
            .get(..n.div_ceil(2))
            .and_then(|towards_end| towards_end.iter().rev().find(biased))
            .map_or(0, |point| point.distance.saturating_add(1))
    }
}

/// One distance's methylation and its interval.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Point {
    distance: u32,
    calls: Calls,
    beta: f64,
    ci_low: f64,
    ci_high: f64,
}

impl Point {
    #[expect(clippy::cast_precision_loss, reason = "call counts are far below 2^52")]
    fn new(distance: u32, calls: Calls) -> Self {
        let (methylated, total) = (calls.methylated as f64, calls.total() as f64);
        let (ci_low, ci_high) = clopper_pearson(calls);
        Self { distance, calls, beta: methylated / total, ci_low, ci_high }
    }
}

/// The exact two-sided binomial interval at [`CONFIDENCE`], as R's
/// `binom.test` gives it.
#[expect(clippy::cast_precision_loss, reason = "call counts are far below 2^52")]
fn clopper_pearson(calls: Calls) -> (f64, f64) {
    use statrs::function::beta::inv_beta_reg;
    let tail = (1.0 - CONFIDENCE) / 2.0;
    let (k, n) = (calls.methylated as f64, calls.total() as f64);
    let low = if calls.methylated == 0 { 0.0 } else { inv_beta_reg(k, n - k + 1.0, tail) };
    let high = if calls.unmethylated == 0 { 1.0 } else { inv_beta_reg(k + 1.0, n - k, 1.0 - tail) };
    (low, high)
}

/// Both ends of one mask slot's reads.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct EndProfiles {
    five_prime: Profile,
    three_prime: Profile,
}

impl EndProfiles {
    fn merge(&mut self, other: Self) {
        self.five_prime.merge(other.five_prime);
        self.three_prime.merge(other.three_prime);
    }

    fn mask(&self) -> ReadMask {
        ReadMask { from_start: self.five_prime.cutoff(), from_end: self.three_prime.cutoff() }
    }

    fn end(&self, end: ReadEnd) -> &Profile {
        match end {
            ReadEnd::FivePrime => &self.five_prime,
            ReadEnd::ThreePrime => &self.three_prime,
        }
    }
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct MateProfiles {
    r1: EndProfiles,
    r2: EndProfiles,
}

impl MateProfiles {
    fn merge(&mut self, other: Self) {
        self.r1.merge(other.r1);
        self.r2.merge(other.r2);
    }

    fn setting(&self) -> ReadMaskSetting {
        ReadMaskSetting { r1: self.r1.mask(), r2: self.r2.mask() }
    }

    const fn mate(&self, mate: Mate) -> &EndProfiles {
        match mate {
            Mate::R1 => &self.r1,
            Mate::R2 => &self.r2,
        }
    }

    const fn mate_mut(&mut self, mate: Mate) -> &mut EndProfiles {
        match mate {
            Mate::R1 => &mut self.r1,
            Mate::R2 => &mut self.r2,
        }
    }
}

/// Methylation calls by strand, mask slot and distance from either read end.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct MBiasCounts {
    ot: MateProfiles,
    ob: MateProfiles,
}

/// The suggested `--nOT` and `--nOB`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Cutoffs {
    pub ot: ReadMaskSetting,
    pub ob: ReadMaskSetting,
}

impl MBiasCounts {
    const fn strand(&self, strand: Strand) -> &MateProfiles {
        match strand {
            Strand::OT => &self.ot,
            Strand::OB => &self.ob,
        }
    }

    const fn strand_mut(&mut self, strand: Strand) -> &mut MateProfiles {
        match strand {
            Strand::OT => &mut self.ot,
            Strand::OB => &mut self.ob,
        }
    }

    /// Counts one call at `qpos`, an index into a read of `len` stored bases.
    fn add(
        &mut self,
        strand: Strand,
        direction: ReadDirection,
        len: u32,
        qpos: u32,
        methylated: bool,
    ) -> Result<()> {
        let at = ReadEnds::of(direction, qpos, len).wrap_err("CpG lies past the read's end")?;
        let ends = self.strand_mut(strand).mate_mut(Mate::of(strand, direction));
        ends.five_prime.add(at.from_5p, methylated);
        ends.three_prime.add(at.from_3p, methylated);
        Ok(())
    }

    fn merge(&mut self, other: Self) {
        self.ot.merge(other.ot);
        self.ob.merge(other.ob);
    }

    #[must_use]
    pub fn cutoffs(&self) -> Cutoffs {
        Cutoffs { ot: self.ot.setting(), ob: self.ob.setting() }
    }

    fn write_table(&self, out: &mut impl std::io::Write) -> std::io::Result<()> {
        writeln!(
            out,
            "strand\tread\tend\tdistance\tmethylated\tunmethylated\tbeta\tci_low\tci_high"
        )?;
        for strand in [Strand::OT, Strand::OB] {
            for (mate, label) in [(Mate::R1, "R1"), (Mate::R2, "R2")] {
                for end in [ReadEnd::FivePrime, ReadEnd::ThreePrime] {
                    let profile = self.strand(strand).mate(mate).end(end);
                    for point in profile.points() {
                        writeln!(
                            out,
                            "{strand}\t{label}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                            end.label(),
                            point.distance,
                            point.calls.methylated,
                            point.calls.unmethylated,
                            point.beta,
                            point.ci_low,
                            point.ci_high,
                        )?;
                    }
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
