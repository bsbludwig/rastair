//! `rastair stutter`: how often a read shows a reference tandem repeat one
//! unit longer or shorter than its fragment carries it (PCR stutter), by unit
//! length and repetitions, next to what the pair-HMM's gap-open model expects.
//!
//! Each reference tract of a 1–8 base unit repeated at least three times
//! counts the net indel length that each fragment's read shows across it (one
//! read per fragment, aligned over the tract and `--flank` bases each side). A
//! locus carries one allele or two; a truth-free EM per (unit, repetitions)
//! bin fits the stutter rate shared by its one-allele loci and the fraction
//! of two-allele loci, whose second length takes about half the reads, so a
//! heterozygous indel is not taken for stutter. Lengths are measured from
//! each locus's most common one. On chr12 at 26x the one-unit rates match
//! those at loci GIAB gives no indel within 5 % up to homopolymers of 11
//! and within 20 % to 18; the total overcounts beyond 11 repeats, where
//! two-allele loci with multi-unit alleles pass for stutter.
//!
//! The model columns are the chance the pair-HMM gives a read of a one-unit
//! slip of each kind: tract length × gap-open probability at the tract's
//! repetitions, times the extension for each further base of the unit.

use crate::{
    call::{
        pair_hmm::{Gap, gap_open_qual},
        variant_calling::{Pairing, ReadFlags},
    },
    call_reads::WorkerReaders,
    runtime::{progress, progress::ProgressTracker, segments, threads},
    sequence::{ChunkRegion, ReaderParams, Readers, Segment, segment_length},
    utils::{MappingQualityExt, cli},
};
use clio::ClioPath;
use color_eyre::{
    Result,
    eyre::{Context as _, ContextCompat as _},
};
use rustc_hash::{FxHashMap, FxHashSet};
use seqair::bam::{RawBamRecord, cigar::CigarOpType};
use seqair_types::{MappingQuality, Pos0};
use std::{collections::BTreeMap, io::Write, thread::available_parallelism};
use tracing::{info, instrument};

/// Reference fetched on each side of a segment, so that a tract over either
/// end is found whole, and counted only in the segment it starts in.
/// Overlapping tracts are resolved over the fetched bases, so a chain of
/// them longer than this could resolve differently in two segments; no
/// short read spans one.
const SEGMENT_OVERLAP: u64 = 1_000;
/// Indels this close to a tract count as its own.
const INDEL_WINDOW: u64 = 5;
const MIN_REPEATS: usize = 3;
const MAX_UNIT: usize = 8;
/// Repetitions beyond this share a bin.
const MAX_REPEATS: usize = 20;
/// A locus with fewer fragments says too little about which state it is in.
const MIN_FRAGMENTS: u32 = 3;
const EM_ROUNDS: usize = 200;
/// Gap extension the pair-HMM charges for each further base of a gap.
const GAP_EXTEND: f64 = 0.1;

#[derive(Debug, Clone, clap::Args)]
pub struct StutterParams {
    #[command(flatten)]
    pub segments: ReaderParams,

    #[command(flatten)]
    pub read_flags: ReadFlags,

    /// Minimum mapping quality of a read
    #[arg(short = 'q', long, default_value_t = 1)]
    #[arg(help_heading = cli::sections::FILTER)]
    pub min_mapq: u8,

    /// Maximum length of a segment in bases
    #[arg(long, default_value_t = 100_000, value_parser = segment_length())]
    #[arg(help_heading = cli::sections::PROCESSING)]
    pub segment_max_length: u64,

    /// Number of threads to use. Will use all available threads when not
    /// specified.
    #[arg(short='@', long = "threads", default_value_t = available_parallelism().map(|n|n.get()).unwrap_or(1).max(1))]
    #[arg(help_heading = cli::sections::PROCESSING)]
    pub threads: usize,

    /// Aligned bases a read needs on each side of a tract
    ///
    /// Close to a read's end an aligner takes mismatches over a gap, so a
    /// read ending near a tract shows stutter as its modal length.
    #[arg(long, default_value_t = 20)]
    #[arg(help_heading = cli::sections::FILTER)]
    pub flank: u64,

    /// Also write every locus: `contig`, 0-based `start` and `end`, `unit`,
    /// `repeats`, `fragments`, `modal` (net length in bases) and the
    /// fragments at each length as `length:count` pairs
    #[arg(long, value_name = "TSV")]
    #[arg(value_parser=clap::value_parser!(ClioPath), value_hint=clap::ValueHint::FilePath)]
    #[arg(help_heading = cli::sections::OUTPUT)]
    pub loci: Option<ClioPath>,
}

/// Measures stutter by tract and writes one row per (unit, repetitions) bin.
#[instrument(level = "debug", skip_all)]
pub fn stutter(params: &StutterParams) -> Result<()> {
    let loci = collect(params)?;
    info!(bins = loci.bins.len(), "Measured tandem repeat loci");
    if let Some(path) = &params.loci {
        let mut file = path.clone().create().wrap_err("Failed to create the loci table")?;
        for row in &loci.rows {
            writeln!(file, "{row}").wrap_err("Failed to write the loci table")?;
        }
    }
    loci.write_table(&mut std::io::stdout().lock()).wrap_err("Failed to write table")
}

fn collect(params: &StutterParams) -> Result<Loci> {
    let readers = params.segments.readers().wrap_err("Failed to read BAM/FASTA files")?;
    let regions: Vec<ChunkRegion> = readers
        .segments(params.segment_max_length, 0)
        .wrap_err("Could not fetch segments from BAM file")?
        .collect();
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
    let min_mapq = MappingQuality::from_byte(params.min_mapq);

    let mut loci = Loci::default();
    segments::process_in_order(
        &pool,
        None,
        &regions,
        || WorkerReaders::open(&params.segments, None),
        |WorkerReaders { bam, .. }, region| {
            segment_loci(bam, region, params, min_mapq).or_else(|error| {
                failed_segments.record(&region.region, error);
                Ok(Loci::default())
            })
        },
        |segment| {
            loci.merge(segment);
            progress.segment_done();
            Ok(())
        },
    )?;
    panics.finish()?;
    failed_segments.check(total_segments)?;
    Ok(loci)
}

/// The loci of the tracts starting in `region`, from every read over them,
/// wherever it starts.
fn segment_loci(
    readers: &mut Readers,
    region: &ChunkRegion,
    params: &StutterParams,
    min_mapq: MappingQuality,
) -> Result<Loci> {
    let mut fetched = region.clone();
    fetched.region.start = region.region.start.saturating_sub(SEGMENT_OVERLAP);
    let segment = readers
        .segment(&fetched, SEGMENT_OVERLAP)
        .wrap_err("Could not fetch segment from FASTA file")?;
    let tracts = Tract::find(&segment, region.region.start, region.region.end);
    let mut counts = vec![FxHashMap::default(); tracts.len()];
    let pos = |at: u64| u32::try_from(at).ok().and_then(Pos0::new);
    if let (Some(first), Some(last)) = (
        tracts.first().and_then(|tract| pos(tract.start)),
        tracts.last().and_then(|tract| tract.end.checked_sub(1)).and_then(pos),
    ) {
        let fetch_error = || format!("Could not fetch region `{}` from BAM file", region.region);
        let tid = readers
            .bam
            .header()
            .tid(&region.region.contig)
            .wrap_err("Contig is not in the BAM file")
            .wrap_err_with(fetch_error)?;
        // A read that spans a tract with its flanks overlaps the tract.
        let mut query =
            readers.bam.query_raw(tid, (first..=last).into()).wrap_err_with(fetch_error)?;
        let mut seen = FxHashSet::default();
        let mut record = RawBamRecord::default();
        while query.read_record(&mut record).wrap_err("Failed to read BAM record")? {
            if params.read_flags.filter_flags(record.flags().raw(), Pairing::Paired)
                && record.mapq().at_least(min_mapq)
            {
                observe(&record, &tracts, params.flank, &mut seen, &mut counts);
            }
        }
    }
    let contig = params.loci.is_some().then_some(region.region.contig.as_str());
    Ok(Loci::of(tracts, &counts, contig))
}

/// A reference tandem repeat: `start..end` holds `repeats` whole copies of a
/// `unit`-base unit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Tract {
    start: u64,
    end: u64,
    unit: usize,
    repeats: usize,
}

impl Tract {
    /// The segment's tracts starting in `from..to`, ascending and without
    /// overlap: where tracts of several units overlap, the longest one that
    /// starts first, of the shortest unit.
    fn find(segment: &Segment, from: u64, to: u64) -> Vec<Self> {
        let offset = segment.range.start;
        let bases: Vec<u8> = segment.sequence.iter().map(u8::to_ascii_uppercase).collect();
        let mut found = Vec::new();
        for unit in 1..=MAX_UNIT {
            let mut i = unit;
            while i < bases.len() {
                let same = |k: usize| {
                    let base = bases.get(k).copied();
                    base.is_some_and(|b| b != b'N') && base == bases.get(k - unit).copied()
                };
                if !same(i) {
                    i += 1;
                    continue;
                }
                let mut end = i;
                while end + 1 < bases.len() && same(end + 1) {
                    end += 1;
                }
                let span = end + 1 - (i - unit);
                let repeats = span / unit;
                if repeats >= MIN_REPEATS {
                    let start = offset + (i - unit) as u64;
                    let tract_end = start + (repeats * unit) as u64;
                    found.push(Self { start, end: tract_end, unit, repeats });
                }
                i = end + 1;
            }
        }
        found.sort_by_key(|t| (t.start, std::cmp::Reverse(t.end), t.unit));
        let mut kept: Vec<Self> = Vec::new();
        for tract in found {
            if kept.last().is_none_or(|last| tract.start >= last.end) {
                kept.push(tract);
            }
        }
        // After resolving, so that a tract the segment before owns still
        // shadows the ones it overlaps here.
        kept.retain(|tract| (from..to).contains(&tract.start));
        kept
    }
}

/// Adds `record`'s net indel length over each tract it spans, once per
/// fragment.
fn observe(
    record: &RawBamRecord,
    tracts: &[Tract],
    flank: u64,
    seen: &mut FxHashSet<(usize, Vec<u8>)>,
    counts: &mut [FxHashMap<i64, u32>],
) {
    let (Some(start), Some(end)) = (record.pos(), record.end_pos()) else { return };
    let (start, last) = (start.as_u64(), end.as_u64());
    // Indels as (reference position, net length): an insertion sits before
    // its position, a deletion starts at it.
    let mut indels: Vec<(u64, i64)> = Vec::new();
    let mut rpos = start;
    for op in record.cigar().iter() {
        let len = u64::from(op.len());
        match op.op_type() {
            CigarOpType::Insertion => indels.push((rpos, i64::from(op.len()))),
            CigarOpType::Deletion => {
                indels.push((rpos, -i64::from(op.len())));
                rpos += len;
            }
            _ if op.consumes_ref() => rpos += len,
            _ => {}
        }
    }
    let first = tracts.partition_point(|t| t.end + flank <= start);
    for (index, tract) in tracts.iter().enumerate().skip(first) {
        if tract.start < start + flank {
            continue;
        }
        if tract.end + flank > last + 1 {
            break;
        }
        if !seen.insert((index, record.qname().to_vec())) {
            continue;
        }
        let window = tract.start.saturating_sub(INDEL_WINDOW)..=tract.end + INDEL_WINDOW;
        let net: i64 =
            indels.iter().filter(|(at, _)| window.contains(at)).map(|&(_, len)| len).sum();
        if let Some(locus) = counts.get_mut(index) {
            *locus.entry(net).or_default() += 1;
        }
    }
}

/// One locus as the EM sees it.
#[derive(Debug, Clone, Copy, Default)]
struct Locus {
    fragments: u32,
    /// Fragments at another length than the locus's most common one.
    off: u32,
    /// Of those, the ones at the most common other length.
    top: u32,
    /// Of those, one unit shorter and one unit longer.
    minus: u32,
    plus: u32,
    /// Of the rest, two units shorter and two units longer.
    minus_two: u32,
    plus_two: u32,
}

/// Loci by (unit, repetitions), and the `--loci` rows if asked for.
#[derive(Debug, Default)]
struct Loci {
    bins: BTreeMap<(usize, usize), Vec<Locus>>,
    rows: Vec<String>,
}

impl Loci {
    /// `contig` is set when the loci are also written out.
    fn of(tracts: Vec<Tract>, counts: &[FxHashMap<i64, u32>], contig: Option<&str>) -> Self {
        let mut loci = Self::default();
        for (tract, lengths) in tracts.iter().zip(counts) {
            let fragments: u32 = lengths.values().sum();
            let Some((&modal, &at_modal)) =
                lengths.iter().max_by_key(|&(len, n)| (*n, std::cmp::Reverse(len.abs())))
            else {
                continue;
            };
            if fragments < MIN_FRAGMENTS {
                continue;
            }
            if let Some(contig) = contig {
                let mut by_length: Vec<_> = lengths.iter().collect();
                by_length.sort();
                let by_length: Vec<String> =
                    by_length.iter().map(|(len, n)| format!("{len}:{n}")).collect();
                let Tract { start, end, unit, repeats } = tract;
                loci.rows.push(format!(
                    "{contig}\t{start}\t{end}\t{unit}\t{repeats}\t{fragments}\t{modal}\t{}",
                    by_length.join(",")
                ));
            }
            let unit = i64::try_from(tract.unit).unwrap_or(i64::MAX);
            let at = |len: i64| lengths.get(&len).copied().unwrap_or(0);
            loci.bins.entry((tract.unit, tract.repeats.min(MAX_REPEATS))).or_default().push(
                Locus {
                    fragments,
                    off: fragments - at_modal,
                    top: lengths
                        .iter()
                        .filter(|&(&len, _)| len != modal)
                        .map(|(_, &n)| n)
                        .max()
                        .unwrap_or(0),
                    minus: at(modal - unit),
                    plus: at(modal + unit),
                    minus_two: at(modal - 2 * unit),
                    plus_two: at(modal + 2 * unit),
                },
            );
        }
        loci
    }

    fn merge(&mut self, other: Self) {
        for (bin, loci) in other.bins {
            self.bins.entry(bin).or_default().extend(loci);
        }
        self.rows.extend(other.rows);
    }

    fn write_table(&self, out: &mut impl Write) -> std::io::Result<()> {
        writeln!(
            out,
            "unit\trepeats\tloci\tfragments\ttwo_allele\tslip\tminus\tplus\tminus_two\tplus_two\tmodel_minus\tmodel_plus"
        )?;
        for (&(unit, repeats), loci) in &self.bins {
            let fit = Fit::of(loci);
            let model = |gap| {
                let open =
                    10_f64.powf(-f64::from(gap_open_qual(gap, unit, repeats).as_byte()) / 10.0);
                (unit * repeats) as f64
                    * open
                    * GAP_EXTEND.powi(i32::try_from(unit).unwrap_or(i32::MAX) - 1)
            };
            writeln!(
                out,
                "{unit}\t{repeats}\t{}\t{}\t{:.4}\t{:.3e}\t{:.3e}\t{:.3e}\t{:.3e}\t{:.3e}\t{:.3e}\t{:.3e}",
                loci.len(),
                loci.iter().map(|l| u64::from(l.fragments)).sum::<u64>(),
                fit.two_allele,
                fit.slip,
                fit.minus,
                fit.plus,
                fit.minus_two,
                fit.plus_two,
                model(Gap::Deletion),
                model(Gap::Insertion),
            )?;
        }
        Ok(())
    }
}

/// A bin's stutter rate and two-allele fraction.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Fit {
    two_allele: f64,
    slip: f64,
    minus: f64,
    plus: f64,
    /// Two-unit slips, as shares of one-allele fragments; part of `slip`.
    minus_two: f64,
    plus_two: f64,
}

impl Fit {
    /// EM over two locus states. One allele: a fragment shows the modal
    /// length with chance `1 - slip`, one unit shorter or longer with
    /// `slip · minus` or `slip · plus`, any other length with the rest. Two
    /// alleles: the modal and the most common other length take
    /// `(1 - slip) / 2` each, and each other fragment is one of the two
    /// alleles' four one-unit slips.
    ///
    /// The shares of each length rather than a share of the most common
    /// other one: with that share free, one allele with stutter concentrated
    /// on one length explains every two-allele locus at long tracts.
    fn of(loci: &[Locus]) -> Self {
        let ln = |p: f64| p.max(1e-12).ln();
        let (mut two_allele, mut slip, mut minus, mut plus): (f64, f64, f64, f64) =
            (0.05, 0.01, 0.4, 0.4);
        let mut one_allele = vec![1.0; loci.len()];
        for _ in 0..EM_ROUNDS {
            for (weight, locus) in one_allele.iter_mut().zip(loci) {
                let count = |n: u32| f64::from(n);
                let modal = count(locus.fragments - locus.off);
                let other = count(locus.off - locus.minus - locus.plus);
                let one = ln(1.0 - two_allele)
                    + modal * ln(1.0 - slip)
                    + count(locus.minus) * ln(slip * minus)
                    + count(locus.plus) * ln(slip * plus)
                    + other * ln(slip * (1.0 - minus - plus));
                let two = ln(two_allele)
                    + (modal + count(locus.top)) * ln(0.5 * (1.0 - slip))
                    + count(locus.off - locus.top) * ln(slip / 4.0);
                *weight = 1.0 / (1.0 + (two - one).exp());
            }
            let weighted = |f: fn(&Locus) -> u32| -> f64 {
                one_allele.iter().zip(loci).map(|(w, l)| w * f64::from(f(l))).sum()
            };
            let off = weighted(|l| l.off).max(1e-12);
            slip = off / weighted(|l| l.fragments).max(1.0);
            minus = weighted(|l| l.minus) / off;
            plus = weighted(|l| l.plus) / off;
            two_allele = 1.0 - one_allele.iter().sum::<f64>() / loci.len().max(1) as f64;
        }
        let fragments: f64 = one_allele
            .iter()
            .zip(loci)
            .map(|(w, l)| w * f64::from(l.fragments))
            .sum::<f64>()
            .max(1.0);
        let share = |f: fn(&Locus) -> u32| -> f64 {
            one_allele.iter().zip(loci).map(|(w, l)| w * f64::from(f(l))).sum::<f64>() / fragments
        };
        Self {
            two_allele,
            slip,
            minus: slip * minus,
            plus: slip * plus,
            minus_two: share(|l| l.minus_two),
            plus_two: share(|l| l.plus_two),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One-allele loci with a known slip rate and a share of two-allele loci
    /// at half their reads: the fit recovers both.
    #[test]
    fn the_fit_separates_stutter_from_two_alleles() {
        let mut loci = Vec::new();
        for i in 0..1000 {
            // 20 fragments, one off in every fifth locus: slip 1 %.
            let off = u32::from(i % 5 == 0);
            loci.push(Locus {
                fragments: 20,
                off,
                top: off,
                minus: off,
                plus: 0,
                minus_two: 0,
                plus_two: 0,
            });
        }
        for _ in 0..100 {
            loci.push(Locus {
                fragments: 20,
                off: 10,
                top: 10,
                minus: 10,
                plus: 0,
                minus_two: 0,
                plus_two: 0,
            });
        }
        let fit = Fit::of(&loci);
        assert!((fit.slip - 0.01).abs() < 1e-3, "{fit:?}");
        assert!((fit.two_allele - 100.0 / 1100.0).abs() < 1e-3, "{fit:?}");
    }

    /// At a slip rate of 0.3, a locus with a second allele at half its reads
    /// still stands apart from one whose slips spread over both sides.
    #[test]
    fn the_fit_holds_where_stutter_is_common() {
        let mut loci = vec![
            Locus {
                fragments: 20,
                off: 6,
                top: 3,
                minus: 3,
                plus: 3,
                minus_two: 0,
                plus_two: 0
            };
            900
        ];
        loci.extend(
            [Locus { fragments: 20, off: 11, top: 9, minus: 9, plus: 1, minus_two: 0, plus_two: 0 };
                100],
        );
        let fit = Fit::of(&loci);
        assert!((fit.slip - 0.3).abs() < 0.02, "{fit:?}");
        assert!((fit.two_allele - 0.1).abs() < 0.01, "{fit:?}");
    }

    /// Where the test BAM's chr19 reads are.
    const READS: (u64, u64) = (6_100_000, 6_150_000);

    /// The sorted `--loci` rows over the 1-based `region` in segments of
    /// `length`.
    fn loci_rows(region: &str, length: u64) -> Vec<String> {
        #[derive(clap::Parser)]
        struct Cli {
            #[command(flatten)]
            stutter: StutterParams,
        }
        let mut params = <Cli as clap::Parser>::try_parse_from([
            "stutter",
            "-r",
            "tests/data/test.fasta.gz",
            "tests/data/test.bam",
            "-@",
            "1",
            "--loci",
            "never-written.tsv",
            "-l",
            region,
        ])
        .expect("arguments")
        .stutter;
        // Below what the command line accepts, so segments end inside reads.
        params.segment_max_length = length;
        let mut rows = collect(&params).expect("loci").rows;
        rows.sort();
        rows
    }

    /// Every locus of the test BAM, from one segment.
    fn all_loci() -> &'static [String] {
        static LOCI: std::sync::OnceLock<Vec<String>> = std::sync::OnceLock::new();
        LOCI.get_or_init(|| loci_rows(&format!("chr19:{}-{}", READS.0, READS.1), 1_000_000))
    }

    /// A tract counts in the region it starts in, and from every read over
    /// it, mates once: a region of any length, in segments of any length,
    /// holds exactly the loci the whole run holds there.
    #[hegel::test(test_cases = crate::pinned::cases(20))]
    fn loci_are_the_same_in_segments_of_any_length(tc: hegel::TestCase) {
        use hegel::generators as gs;
        let all = all_loci();
        assert!(all.len() > 100, "{} loci", all.len());
        let start = tc.draw(gs::integers::<u64>().min_value(READS.0).max_value(READS.1));
        let end = start + tc.draw(gs::integers::<u64>().max_value(5_000));
        let length = tc.draw(gs::integers::<u64>().min_value(100).max_value(3_000));
        let rows = loci_rows(&format!("chr19:{start}-{end}"), length);
        // 1-based inclusive `start..=end` is 0-based `start - 1..end`.
        let starts_in = |row: &&String| {
            let at: Option<u64> = row.split('\t').nth(1).and_then(|at| at.parse().ok());
            at.is_some_and(|at| (start - 1..end).contains(&at))
        };
        let expected: Vec<String> = all.iter().filter(starts_in).cloned().collect();
        assert_eq!(rows, expected);
    }

    /// `ACACAC` and the `CCC` it ends in overlap: the first wins, also
    /// where it starts before the segment and the second in it.
    #[test]
    fn a_tract_owned_by_the_segment_before_still_shadows_its_overlaps() {
        use crate::sequence::{ChunkRegion, Region};
        let segment = Segment {
            range: std::sync::Arc::new(ChunkRegion {
                region: Region { contig: "c".into(), start: 100, end: 200 },
                last_position: 1000,
                overlap_start: 0,
                overlap_end: 0,
            }),
            sequence: b"GACACACCCG".to_vec(),
        };
        assert_eq!(
            Tract::find(&segment, 100, 200),
            [Tract { start: 101, end: 107, unit: 2, repeats: 3 }]
        );
        assert_eq!(Tract::find(&segment, 102, 200), []);
    }

    #[test]
    fn tracts_take_the_shortest_unit_and_do_not_overlap() {
        use crate::sequence::{ChunkRegion, Region};
        let segment = Segment {
            range: std::sync::Arc::new(ChunkRegion {
                region: Region { contig: "c".into(), start: 100, end: 200 },
                last_position: 1000,
                overlap_start: 0,
                overlap_end: 0,
            }),
            sequence: b"GCAAAAAATGACACACAGTCAGCAGCAGT".to_vec(),
        };
        let tracts = Tract::find(&segment, 0, u64::MAX);
        assert_eq!(
            tracts,
            [
                Tract { start: 102, end: 108, unit: 1, repeats: 6 },
                Tract { start: 110, end: 116, unit: 2, repeats: 3 },
                Tract { start: 119, end: 128, unit: 3, repeats: 3 },
            ]
        );
    }
}
