use crate::utils::{MappingQuality, MappingQualityExt};
use crate::{
    bed::{
        per_read::{BedReadsParams, PerRead},
        reader::{RastairBedReader, RastairCall, calls_by_pos},
    },
    call::variant_calling::{Pairing, ReadFlags},
    runtime::{
        fault_injection, partial_output::PartialOutput, progress, progress::ProgressTracker,
        segments, threads,
    },
    sequence::{ChunkRegion, ReaderParams, Readers, Region, Segment},
    utils::{cli, logging::ThisIsABug},
    vcf::{CpgOrigin, CpgRead, CpgSide},
};
use clio::ClioPath;
use color_eyre::{
    Result, Section,
    eyre::{Context as _, ContextCompat},
};
use rustc_hash::FxHashMap;
use seqair::bam::{RawBamRecord, aligned_pairs::MatchPosition, cigar::CigarOpType};
use seqair_types::Strand;
use seqair_types::{Base, Pos0, SmallVec};
use std::thread::available_parallelism;

pub(crate) mod hts_utils;
pub(crate) use hts_utils::infer_strand_from_mismatch_motifs;
use tracing::{debug, instrument, trace, warn};

#[derive(Debug, Clone, clap::Args)]
pub struct PerReadParams {
    // --- Input parameters ---
    #[command(flatten)]
    segments: ReaderParams,
    /// Maximum length of a segment in bases
    ///
    /// Used for splitting work between threads. Tweak this to adjust memory
    /// usage. Between 1,000 and 1,000,000.
    #[arg(long, default_value_t = 100_000, value_parser = crate::sequence::segment_length())]
    #[arg(help_heading = cli::sections::PROCESSING)]
    pub segment_max_length: u64,
    /// Number of bases to overlap between segments
    ///
    /// Helpful to avoid missing variants at the edges of segments.
    #[arg(long, default_value_t = 500)]
    #[arg(help_heading = cli::sections::PROCESSING)]
    pub segment_overlap: u64,

    /// BED file Rastair wrote with methylation calls per position
    #[arg(long)]
    #[arg(value_parser=clap::value_parser!(ClioPath).exists().is_file(), value_hint=clap::ValueHint::FilePath)]
    #[arg(help_heading = cli::sections::INPUT)]
    pub calls: Option<ClioPath>,

    // --- Calling parameters ---
    #[command(flatten)]
    read_flags: ReadFlags,

    /// expected maximum read length. If set too short, some read positions
    /// might not get counted. Safest to set this a bit higher than the actual
    /// read length, to allow for indels in reads.
    #[arg(short='w', long, default_value_t = 200, value_parser = clap::value_parser!(u32).range(1..))]
    #[arg(help_heading = cli::sections::FILTER)]
    max_read_length: u32,

    /// Minimum mapping quality per aligned read
    #[arg(short = 'q', long, default_value_t = 1)]
    #[arg(help_heading = cli::sections::FILTER)]
    min_mapq: u8,

    /// Report reads with no CpGs in them
    #[arg(short = 'A', long)]
    #[arg(help_heading = cli::sections::OUTPUT)]
    all_reads: bool,

    /// Exclude reads where the orientation cannot be unambiguously determined
    #[arg(long)]
    #[arg(help_heading = cli::sections::FILTER)]
    exclude_ambiguous: bool,

    /// Enable unpaired mode
    ///
    /// In this mode, unpaired reads are accepted and orientation is inferred
    /// from alignment direction only (forward=OT, reverse=OB).
    #[arg(long, default_value_t = false)]
    #[arg(help_heading = cli::sections::FILTER)]
    unpaired: bool,

    /// Guess OT/OB read orientation from mismatch motifs instead of SAM flags
    ///
    /// Scans read mismatches against the reference and counts `TG` versus `CA`
    /// motifs in a 2 bp window anchored at each mismatch (current+next and
    /// previous+current), using the read sequence as the BAM stores it (reference-oriented).
    /// `TG > CA` means OT, `CA > TG` means OB, and ties / evidence-free reads
    /// are split pseudo-randomly but reproducibly per read.
    #[arg(long, default_value_t = false)]
    #[arg(help_heading = cli::sections::PROCESSING)]
    guess_read_orientation: bool,

    // --- Output parameters ---
    #[command(flatten)]
    bed_reads: BedReadsParams,
    /// Count clipped positions
    ///
    /// By default, rastair ignores the leading (soft and hard) clipped
    /// positions in the "positions in read" columns. The indices written can be
    /// seen as "position in read relative to the first base actually aligned".
    ///
    /// If `--count-clipped` is set, clipped positions will instead be counted.
    /// The indices written then match the sequence of the read.
    #[arg(long)]
    #[arg(help_heading = cli::sections::FILTER)]
    count_clipped: bool,

    // --- Other runtime parameters ---
    /// Number of threads to use for processing the BAM file. Will use all
    /// available threads when not specified.
    ///
    /// Note that VCF writing might use additional threads internally for compression.
    /// This can be overwritten with `--vcf-threads`.
    #[arg(short='@', long = "threads", default_value_t = available_parallelism().map(|n|n.get()).unwrap_or(1).max(1))]
    #[arg(help_heading = cli::sections::PROCESSING)]
    pub total_threads: usize,
}

#[instrument(level = "debug", skip_all)]
pub fn call_reads(params: &PerReadParams) -> Result<()> {
    let readers = params.segments.readers().wrap_err("Failed to read BAM/FASTA files")?;
    let regions: Vec<ChunkRegion> = readers
        .segments(params.segment_max_length, 0)
        .wrap_err("Could not fetch segments from BAM file")?
        .collect();

    progress::register_signal_handler();
    let panics = threads::PanicCheck::start();

    if let Some(bed_path) = &params.calls {
        // if we're gonna try to read a calls file, make sure we can open it
        let _ = RastairBedReader::new(bed_path)
            .wrap_err_with(|| format!("Failed to read calls from BED file {bed_path}"))?;
    }

    // Process each region and write results to the BED file
    //
    // This is done in parallel to speed up the processing, so here are a few
    // comments on this works. There are two aspects to this: Collecting the
    // variant candidates and writing them to the output file.
    //
    // To use all CPU available, we use rayon to process the regions in
    // parallel. From there, we send ready-made BED records to here and write
    // them in order.
    let writer_threads = 1;
    let worker_threads = params.total_threads.saturating_sub(writer_threads).max(1);
    debug!(
        "Gonna use {} threads: {} for processing, {} for writing VCF",
        params.total_threads, worker_threads, writer_threads,
    );

    let total_segments = regions.len();
    let output = PartialOutput::new("BED output", &params.bed_reads.bed);
    let mut bed_writer =
        params.bed_reads.writer(&output.write_path()?).wrap_err("Failed to open BED file")?;
    let mut progress = ProgressTracker::new(total_segments);
    let failed_segments = &segments::FailedSegments::default();

    // Run this in a custom rayon thread pool to control the number of threads
    // and be able to tweak parameters when profiling
    let pool = rayon::ThreadPoolBuilder::new()
        .thread_name(|idx| format!("worker-{idx}"))
        .num_threads(worker_threads)
        .build()
        .wrap_err("Failed to create thread pool for rayon")?;
    let processed = segments::process_in_order(
        &pool,
        None,
        &regions,
        || WorkerReaders::open(&params.segments, params.calls.as_ref()),
        |WorkerReaders { bam, calls }, region| {
            Ok(process_region_wrapper(bam, calls.as_mut(), region, params, failed_segments))
        },
        |records| {
            for row in records {
                bed_writer.write_record(&row).wrap_err("Failed to write BED record")?;
            }
            progress.segment_done();
            fault_injection::fault_point(fault_injection::FaultPoint::Writer)
        },
    );

    // Close the output even if processing failed, so it holds a valid prefix
    let closed = bed_writer.close().wrap_err("Failed to close BED writer");
    segments::first_error(processed, closed)?;
    panics.finish()?;
    failed_segments.check(total_segments)?;
    output.commit()?;

    Ok(())
}

/// What each worker reads from, opened once on its own thread. Failing to
/// open the BAM fails the run; the calls file is optional.
pub(crate) struct WorkerReaders {
    pub bam: Readers,
    pub calls: Option<RastairBedReader>,
}

impl WorkerReaders {
    pub fn open(segments: &ReaderParams, calls: Option<&ClioPath>) -> Result<Self> {
        let bam = segments.readers().wrap_err("Failed to open readers in worker thread")?;
        let calls = calls.and_then(|bed_path| {
            RastairBedReader::new(bed_path)
                .wrap_err("Failed to open calls BED file")
                .inspect_err(|error| warn!(error = format!("{error:#}"), "Failed to read calls"))
                .ok()
        });
        Ok(Self { bam, calls })
    }
}

/// A segment that fails to process is counted and yields no records; the run
/// goes on.
fn process_region_wrapper(
    bam: &mut Readers,
    calls: Option<&mut RastairBedReader>,
    region: &ChunkRegion,
    params: &PerReadParams,
    failed_segments: &segments::FailedSegments,
) -> Vec<PerRead> {
    fault_injection::fault_point(fault_injection::FaultPoint::Worker)
        .and_then(|()| process_region(bam, calls, region, params))
        .unwrap_or_else(|error| {
            failed_segments.record(&region.region, error);
            Vec::new()
        })
}

#[instrument(level = "debug", skip_all, fields(region=%region.region))]
fn process_region(
    readers: &mut Readers,
    calls_reader: Option<&mut RastairBedReader>,
    region: &ChunkRegion,
    params: &PerReadParams,
) -> Result<Vec<PerRead>> {
    let mut res = Vec::new();
    for_each_owned_record(
        readers,
        calls_reader,
        region,
        params.segment_overlap,
        |record, segment, calls| {
            if !params
                .read_flags
                .filter_flags(record.flags().raw(), Pairing::from_unpaired_flag(params.unpaired))
            {
                return Ok(());
            }
            if !record.mapq().at_least(MappingQuality::from_byte(params.min_mapq)) {
                return Ok(());
            }
            if record.seq_len() > params.max_read_length as usize {
                return Ok(());
            }

            let row = record_to_row(
                record,
                segment,
                calls,
                params.exclude_ambiguous,
                params.unpaired,
                params.count_clipped,
                params.guess_read_orientation,
            )
            .wrap_err("Failed to read record")?;

            if params.all_reads || row.cpg_count > 0 {
                res.push(row);
            }
            Ok(())
        },
    )?;

    debug!(records = res.len(), "Processed region with {} records", res.len());

    Ok(res)
}

/// Calls `visit` with every record a segment owns, the ones starting in it,
/// so that a read is seen once across segments. The segment's reference
/// reaches one base before it, for a CpG at its start, and `segment_overlap`
/// bases past it, for reads running over its end; `calls` holds the call
/// BED's records over that span, keyed by position.
pub(crate) fn for_each_owned_record(
    readers: &mut Readers,
    calls_reader: Option<&mut RastairBedReader>,
    region: &ChunkRegion,
    segment_overlap: u64,
    mut visit: impl FnMut(&RawBamRecord, &Segment, &FxHashMap<u32, RastairCall>) -> Result<()>,
) -> Result<()> {
    let fetch_before = 1;
    let start = region.region.start;
    let end = region.region.end;
    let region = &{
        let mut region = region.clone();
        region.region.start = region.region.start.saturating_sub(fetch_before);
        region
    };

    let segment = readers
        .segment(region, segment_overlap)
        .wrap_err("Could not fetch segment from BAM file")?;

    let calls = if let Some(calls_reader) = calls_reader {
        let region = segment
            .region
            .clone()
            .try_into()
            .wrap_err("Failed to convert segment region for querying calls")
            .this_is_a_bug()?;
        let vec = calls_reader.query(&region).wrap_err("Failed to query calls BED file")?;
        calls_by_pos(vec.into_iter().map(|record| (record.pos, record.call)))
    } else {
        FxHashMap::default()
    };

    let fetch_error = || format!("Could not fetch region `{}` from BAM file", region.region);
    let pos = |at: u64| u32::try_from(at).ok().and_then(Pos0::new);
    let tid = readers
        .bam
        .header()
        .tid(&segment.region.contig)
        .wrap_err("Contig is not in the BAM file")
        .wrap_err_with(fetch_error)?;
    let (Some(first), Some(last)) =
        (pos(segment.region.start), segment.region.end.checked_sub(1).and_then(pos))
    else {
        return Ok(());
    };
    let mut query = readers.bam.query_raw(tid, (first..=last).into()).wrap_err_with(fetch_error)?;

    let mut record = RawBamRecord::default();
    while query.read_record(&mut record).wrap_err("Failed to read BAM record")? {
        let Some(record_start) = record.pos().map(|pos| pos.as_u64()) else { continue };
        if record_start < start || record_start >= end {
            continue;
        }
        visit(&record, &segment, &calls)?;
    }
    Ok(())
}

/// What a read shows of a CpG of the strand it is converted on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct CpgObservation {
    /// Index into the read as the BAM stores it, soft clips included.
    pub qpos: usize,
    pub origin: CpgOrigin,
    pub read: CpgRead,
}

/// Calls `observe` for each aligned base of `record` at a CpG on `side` that
/// the read can tell about ([`RastairCall::read`]): the reference's, by its
/// row in `calls` or as a CpG where it has none, and the CpGs of the other
/// rows of `side`.
pub(crate) fn for_each_cpg(
    record: &RawBamRecord,
    segment: &Segment,
    calls: &FxHashMap<u32, RastairCall>,
    side: CpgSide,
    mut observe: impl FnMut(CpgObservation) -> Result<()>,
) -> Result<()> {
    let segment_start_pos =
        usize::try_from(segment.range.start).wrap_err("segment range exceeded usize")?;
    let ref_seq = &segment.sequence;
    let mut read_seq = Vec::with_capacity(record.seq_len());
    record.decode_seq_into(&mut read_seq);
    let reference = RastairCall::reference(side);

    for MatchPosition { qpos, rpos, .. } in crate::bam::aligned_bases(record) {
        let qpos = qpos.as_usize();
        let pos = rpos.as_u32();
        let idx = rpos
            .as_usize()
            .checked_sub(segment_start_pos)
            .wrap_err("Failed to calculate index for position")?;
        let ref_base =
            ref_seq.get(idx).map(Base::from).wrap_err("reading ref base from sequence")?;
        let in_reference_cpg = ref_base == side.unmod_base()
            && side.beside_in(ref_seq, idx) == Some(side.adjacent_base());
        let call = match calls.get(&pos) {
            Some(call @ RastairCall::Cpg(_)) => call,
            Some(lost @ RastairCall::Lost) if in_reference_cpg => lost,
            None if in_reference_cpg => &reference,
            _ => continue,
        };
        if let Some(read) = call.read(side.strand(), &read_seq, qpos, record.qname(), pos) {
            observe(CpgObservation { qpos, origin: call.origin(), read })?;
        }
    }
    Ok(())
}

fn record_to_row(
    record: &RawBamRecord,
    segment: &Segment,
    calls: &FxHashMap<u32, RastairCall>,
    exclude_ambiguous: bool,
    unpaired: bool,
    count_clipped: bool,
    guess_read_orientation: bool,
) -> Result<PerRead> {
    // Hard clips are not in the stored read, so only soft clips shift its
    // positions.
    let clipping_length: u32 = record
        .cigar()
        .iter()
        .take_while(|op| matches!(op.op_type(), CigarOpType::SoftClip | CigarOpType::HardClip))
        .filter(|op| op.op_type() == CigarOpType::SoftClip)
        .map(|op| op.len())
        .sum();
    let clipping_length =
        usize::try_from(clipping_length).wrap_err("clipping length exceeded usize")?;

    let strand = if guess_read_orientation {
        Some(infer_strand_from_mismatch_motifs(record, segment))
    } else {
        orientation(record, exclude_ambiguous, unpaired)
    };

    let mut cpg_count = 0;
    let mut mod_cpgs = SmallVec::new();
    let mut unmod_cpgs = SmallVec::new();
    let mut snp_cpgs = SmallVec::new();
    let mut mod_denovos = SmallVec::new();
    let mut unmod_denovos = SmallVec::new();

    if let Some(side) = strand.map(CpgSide::converted_on) {
        for_each_cpg(record, segment, calls, side, |CpgObservation { qpos, origin, read }| {
            let pos_rel = if count_clipped {
                qpos
            } else {
                qpos.checked_sub(clipping_length)
                    .wrap_err("Can't determine position in read")
                    .note("When subtracting leading clippings, the position would be negative")?
            };
            // A read showing no de-novo CpG carries the allele without it,
            // as at any variant.
            match (origin, read) {
                (CpgOrigin::Original, CpgRead::Methylated) => mod_cpgs.push(pos_rel),
                (CpgOrigin::Original, CpgRead::Unmethylated) => unmod_cpgs.push(pos_rel),
                (CpgOrigin::Original, CpgRead::OtherAllele) => snp_cpgs.push(pos_rel),
                (CpgOrigin::DeNovo, CpgRead::Methylated) => mod_denovos.push(pos_rel),
                (CpgOrigin::DeNovo, CpgRead::Unmethylated) => unmod_denovos.push(pos_rel),
                (CpgOrigin::DeNovo, CpgRead::OtherAllele) => return Ok(()),
            }
            cpg_count += 1;
            Ok(())
        })?;
    }

    let start = record.pos().wrap_err("record has no position")?;
    // One past the last reference base; a record that consumes no reference
    // ends where it starts.
    let end = record.end_pos().map_or(start.as_u64(), |last| last.as_u64().saturating_add(1));
    Ok(PerRead {
        region: Region { contig: segment.range.contig.clone(), start: start.as_u64(), end },
        flag: record.flags().raw(),
        mapq: record.mapq(),
        frag_length: record
            .mate_fields()
            .template_len
            .map_or(0, |length| u64::from(length.get().unsigned_abs())),
        read_length: record.seq_len(),
        read_id: String::from_utf8(Vec::from(record.qname())).unwrap_or_default(),
        cpg_count,
        mod_count: mod_cpgs.len() + mod_denovos.len(),
        mod_cpgs,
        unmod_cpgs,
        snp_cpgs,
        mod_denovos,
        unmod_denovos,
    })
}

/// The directions of a pair's first and second read, where the record says
/// how the pair lies: both reads mapped to one contig, at different starts.
fn pair_directions(record: &RawBamRecord) -> Option<[bool; 2]> {
    let flags = record.flags();
    let mate = record.mate_fields();
    let determined = flags.is_paired()
        && !flags.is_unmapped()
        && !flags.is_mate_unmapped()
        && record.tid() == mate.tid
        && record.pos() != mate.pos;
    let (own, mates) = (!flags.is_reverse(), !flags.is_mate_reverse());
    determined.then_some(if flags.is_first_in_template() { [own, mates] } else { [mates, own] })
}

fn orientation(
    bam_record: &RawBamRecord,
    exclude_ambiguous: bool,
    unpaired: bool,
) -> Option<Strand> {
    let flags = bam_record.flags();
    if unpaired {
        return Some(if flags.is_reverse() { Strand::OB } else { Strand::OT });
    }

    match pair_directions(bam_record) {
        // F1R2 or R2F1
        Some([true, false]) => Some(Strand::OT),
        // F2R1 or R1F2
        Some([false, true]) => Some(Strand::OB),
        Some(_) => None,
        None => {
            if exclude_ambiguous {
                return None;
            }
            trace!(
                "Orientation of {} cannot be unambiguously determined",
                String::from_utf8(Vec::from(bam_record.qname())).unwrap_or_default()
            );

            if flags.is_first_in_template() && flags.is_mate_reverse()
                || flags.is_second_in_template() && flags.is_reverse()
            {
                Some(Strand::OT)
            }
            // F2R1
            else if flags.is_first_in_template() && flags.is_reverse()
                || flags.is_second_in_template() && flags.is_mate_reverse()
            {
                Some(Strand::OB)
            } else {
                None
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call_reads::hts_utils::tests::{test_record, test_segment};

    // Flags for F1R2 (OT) and R1F2 (OB) paired-end reads, using the standard bit layout:
    // paired(0x1) + proper_pair(0x2) + mate_reverse(0x20) + first_in_pair(0x40) = 99  → F1 of F1R2
    // paired(0x1) + proper_pair(0x2) + reverse(0x10) + first_in_pair(0x40)     = 83  → R1 of R1F2
    const FLAGS_F1R2_FIRST: u16 = 99;
    const FLAGS_R1F2_FIRST: u16 = 83;

    /// A read shows a CpG as the caller counts it: at a reference CpG at
    /// 104–105 (`ACG` → a het `C>T` or `G>A`, a hom `C>T` that loses it), a
    /// read lists the CpG on its strand's side only where it holds the
    /// partner's position. A read of a chromosome with the CpG lists it
    /// modified or unmodified, one without it in `snp_cpgs`, and where a het
    /// allele reads as the converted base beside the partner (a shared side)
    /// a converted read is modified only where it is drawn.
    #[hegel::test]
    fn a_read_lists_a_cpg_by_its_base_beside_the_partner(tc: hegel::TestCase) {
        use hegel::generators as gs;
        const C_POS: usize = 104;
        // The C row's and the G row's strand and genotype, and the second
        // chromosome's bases at the CpG (the first reads `CG` unless lost).
        let scenarios = [
            ([("+", "C/C"), ("-", "G/G")], *b"CG", false),
            ([("+", "C/T"), ("-", "G/G")], *b"TG", false),
            ([("+", "C/C"), ("-", "A/G")], *b"CA", false),
            ([(".", "T/T"), (".", "G/G")], *b"TG", true),
        ];
        let (rows, alt, lost) = tc.draw(gs::sampled_from(scenarios.as_slice()));
        let second = tc.draw(gs::booleans());
        let methylated = tc.draw(gs::booleans());
        let ot = tc.draw(gs::booleans());
        let name = format!("read{}", tc.draw(gs::integers::<u16>()));
        let start = tc.draw(gs::integers::<usize>().min_value(100).max_value(C_POS + 1));
        let end = tc.draw(gs::integers::<usize>().min_value(start.max(C_POS)).max_value(109));

        let mut seq = *b"AAAACGAAAA";
        let bases = if second || lost { alt } else { *b"CG" };
        seq[4..6].copy_from_slice(&bases);
        let has_cpg = bases == *b"CG" && !lost;
        if has_cpg && methylated {
            if ot { seq[4] = b'T' } else { seq[5] = b'A' }
        }
        let calls: FxHashMap<u32, RastairCall> = rows
            .iter()
            .zip([C_POS, C_POS + 1])
            .map(|((strand, gt), pos)| {
                let line = format!(
                    "chrTest\t{pos}\t{}\t.\t0.50\t{strand}\t1\t1\t2\t0\t2\t{gt}\t40\t40\tREF",
                    pos + 1
                );
                let record = crate::bed::reader::SimpleRastairBedRecord::from_bed_line(&line)
                    .expect("valid BED line");
                (u32::try_from(pos).expect("fits"), record.call)
            })
            .collect();
        let segment = test_segment(b"AAAACGAAAA");
        let flags = if ot { FLAGS_F1R2_FIRST } else { FLAGS_R1F2_FIRST };
        let record = test_record(
            name.as_bytes(),
            flags,
            i64::try_from(start).expect("fits"),
            &seq[start - 100..=end - 100],
        );

        let row =
            record_to_row(&record, &segment, &calls, false, false, false, false).expect("a row");

        let side_pos = if ot { C_POS } else { C_POS + 1 };
        let listed = (start <= C_POS && end > C_POS).then(|| side_pos - start);
        let row_index = usize::from(!ot);
        let shared = rows[row_index].1.contains(if ot { 'T' } else { 'A' });
        let drawn = crate::bed::reader::drawn(
            name.as_bytes(),
            u32::try_from(side_pos).expect("fits"),
            crate::bed::reader::BetaHundredths::of(
                seqair_types::Probability::new(0.5).expect("a probability"),
            ),
        );
        // The second chromosome's base on this side reads as converted
        // beside the partner (`TG` read on OT, `CA` on OB).
        let looks_converted = !has_cpg && !lost && bases == if ot { *b"TG" } else { *b"CA" };
        let shows_converted = (has_cpg && methylated) || looks_converted;
        let modified = shows_converted && (!shared || drawn);
        let unmodified = has_cpg && !methylated;
        let only = |wanted: bool| listed.filter(|_| wanted).into_iter().collect::<Vec<_>>();
        let case = format!("{rows:?} second={second} ot={ot} {name} read {start}..={end}");
        assert_eq!(row.mod_cpgs.to_vec(), only(modified), "{case}");
        assert_eq!(row.unmod_cpgs.to_vec(), only(unmodified), "{case}");
        assert_eq!(row.snp_cpgs.to_vec(), only(!modified && !unmodified), "{case}");
        assert_eq!(row.cpg_count, u16::from(listed.is_some()), "{case}");
    }

    #[test]
    fn guess_orientation_ot_paired_read_detects_modified_cpgs() {
        // ref: ACGACG — two CpGs at read positions 1 and 4 (C followed by G)
        // OT methylation: C→T at both CpG positions → TG mismatches → OT evidence
        let segment = test_segment(b"ACGACG");
        let record = test_record(b"ot-paired", FLAGS_F1R2_FIRST, 100, b"ATGATG");

        let row =
            record_to_row(&record, &segment, &FxHashMap::default(), false, false, false, true)
                .unwrap();

        assert_eq!(row.cpg_count, 2);
        assert_eq!(row.mod_count, 2);
        assert_eq!(row.mod_cpgs.as_ref(), &[1, 4]);
        assert!(row.unmod_cpgs.is_empty());
    }

    /// Hard-clipped bases are not in the stored read, so only the soft clip
    /// shifts the positions.
    #[test]
    fn positions_skip_soft_clips_but_not_hard_clips() -> Result<()> {
        let segment = test_segment(b"ACGACG");
        let record = crate::call_reads::hts_utils::tests::test_record_with_cigar(
            b"clipped",
            FLAGS_F1R2_FIRST,
            100,
            "5H2S6M",
            b"GGATGACG",
        );

        let aligned =
            record_to_row(&record, &segment, &FxHashMap::default(), false, false, false, false)?;
        let stored =
            record_to_row(&record, &segment, &FxHashMap::default(), false, false, true, false)?;

        assert_eq!(aligned.mod_cpgs.as_ref(), &[1]);
        assert_eq!(aligned.unmod_cpgs.as_ref(), &[4]);
        assert_eq!(stored.mod_cpgs.as_ref(), &[3]);
        assert_eq!(stored.unmod_cpgs.as_ref(), &[6]);
        Ok(())
    }

    #[test]
    fn guess_orientation_ob_paired_read_detects_modified_cpgs() {
        // ref: ACGACG — two CpGs at read positions 2 and 5 (G preceded by C, OB view)
        // OB methylation: G→A at both CpG positions → CA mismatches → OB evidence
        let segment = test_segment(b"ACGACG");
        let record = test_record(b"ob-paired", FLAGS_R1F2_FIRST, 100, b"ACAACA");

        let row =
            record_to_row(&record, &segment, &FxHashMap::default(), false, false, false, true)
                .unwrap();

        assert_eq!(row.cpg_count, 2);
        assert_eq!(row.mod_count, 2);
        assert_eq!(row.mod_cpgs.as_ref(), &[2, 5]);
        assert!(row.unmod_cpgs.is_empty());
    }

    #[test]
    fn guess_orientation_single_end_ot_uses_motifs_not_flags() {
        // Flags 0x0 = single-end forward — no pair info, so flag-based orientation returns Unknown.
        // With guess_read_orientation, TG motifs from OT methylation should override this.
        let segment = test_segment(b"ACGACG");
        let record = test_record(b"ot-single", 0x0, 100, b"ATGATG");

        // Without guessing: strand is unknown, so no CpGs are detected
        let row_no_guess =
            record_to_row(&record, &segment, &FxHashMap::default(), false, false, false, false)
                .unwrap();
        assert_eq!(row_no_guess.cpg_count, 0);

        // With guessing: TG motifs → OT → CpGs detected
        let row =
            record_to_row(&record, &segment, &FxHashMap::default(), false, false, false, true)
                .unwrap();
        assert_eq!(row.cpg_count, 2);
        assert_eq!(row.mod_count, 2);
        assert_eq!(row.mod_cpgs.as_ref(), &[1, 4]);
    }

    #[test]
    fn guess_orientation_single_end_ob_uses_motifs_not_flags() {
        // Flags 0x0 = single-end forward — no pair info, so flag-based orientation returns Unknown.
        // With guess_read_orientation, CA motifs from OB methylation should override this.
        let segment = test_segment(b"ACGACG");
        let record = test_record(b"ob-single", 0x0, 100, b"ACAACA");

        // Without guessing: strand is unknown, so no CpGs are detected
        let row_no_guess =
            record_to_row(&record, &segment, &FxHashMap::default(), false, false, false, false)
                .unwrap();
        assert_eq!(row_no_guess.cpg_count, 0);

        // With guessing: CA motifs → OB → CpGs detected
        let row =
            record_to_row(&record, &segment, &FxHashMap::default(), false, false, false, true)
                .unwrap();
        assert_eq!(row.cpg_count, 2);
        assert_eq!(row.mod_count, 2);
        assert_eq!(row.mod_cpgs.as_ref(), &[2, 5]);
    }

    #[test]
    fn guess_orientation_unmethylated_read_still_detects_cpgs() {
        // No mismatches → zero TG/CA evidence → pseudo-random strand.
        // With ref ACGACG, both OT and OB detect 2 CpGs (different positions),
        // and with an unmethylated read (no C→T or G→A), all are unmod.
        let segment = test_segment(b"ACGACG");
        let record = test_record(b"unmethylated", FLAGS_F1R2_FIRST, 100, b"ACGACG");

        let row =
            record_to_row(&record, &segment, &FxHashMap::default(), false, false, false, true)
                .unwrap();

        assert_eq!(row.cpg_count, 2);
        assert_eq!(row.mod_count, 0);
        assert_eq!(row.unmod_cpgs.len(), 2);
        assert!(row.mod_cpgs.is_empty());
        assert!(row.snp_cpgs.is_empty());
    }

    #[test]
    fn guess_orientation_partially_methylated_ot_read() {
        // ref ACGACG → two CpGs at read positions 1 and 4.
        // Read ATGACG: first CpG C→T (methylated, gives TG evidence → OT),
        // second CpG C→C (unmethylated).
        let segment = test_segment(b"ACGACG");
        let record = test_record(b"partial-ot", FLAGS_F1R2_FIRST, 100, b"ATGACG");

        let row =
            record_to_row(&record, &segment, &FxHashMap::default(), false, false, false, true)
                .unwrap();

        assert_eq!(row.cpg_count, 2);
        assert_eq!(row.mod_count, 1);
        assert_eq!(row.mod_cpgs.as_ref(), &[1]);
        assert_eq!(row.unmod_cpgs.as_ref(), &[4]);
        assert!(row.snp_cpgs.is_empty());
    }

    #[test]
    fn guess_orientation_partially_methylated_ob_read() {
        // ref ACGACG → OB CpGs at read positions 2 and 5 (G preceded by C).
        // Read ACAACG: second CpG G→A (methylated, gives CA evidence → OB),
        // first CpG G→G (unmethylated).
        let segment = test_segment(b"ACGACG");
        let record = test_record(b"partial-ob", FLAGS_R1F2_FIRST, 100, b"ACAACG");

        let row =
            record_to_row(&record, &segment, &FxHashMap::default(), false, false, false, true)
                .unwrap();

        assert_eq!(row.cpg_count, 2);
        assert_eq!(row.mod_count, 1);
        assert_eq!(row.mod_cpgs.as_ref(), &[2]);
        assert_eq!(row.unmod_cpgs.as_ref(), &[5]);
        assert!(row.snp_cpgs.is_empty());
    }

    #[test]
    fn guess_orientation_multiple_cpgs_mixed_methylation() {
        // ref ACGACGACG: 3 CpGs at OT read positions 1, 4, 7.
        // Read ATGATGACG: first 2 CpGs methylated (C→T → TG evidence at pos 1 and 4),
        // third CpG unmethylated (C→C). tg=2, ca=0 → OT strand.
        let ref_seq = b"ACGACGACG";
        let segment = test_segment(ref_seq);
        let record = test_record(b"multi-cpg", FLAGS_F1R2_FIRST, 100, b"ATGATGACG");

        let row =
            record_to_row(&record, &segment, &FxHashMap::default(), false, false, false, true)
                .unwrap();

        assert_eq!(row.cpg_count, 3);
        assert_eq!(row.mod_count, 2);
        assert_eq!(row.mod_cpgs.as_ref(), &[1, 4]);
        assert_eq!(row.unmod_cpgs.as_ref(), &[7]);
        assert!(row.snp_cpgs.is_empty());
    }

    /// A read with only its flags set.
    fn flagged(flags: u16) -> RawBamRecord {
        test_record(b"read", flags, 100, b"ACGT")
    }

    #[test]
    fn orientation_single_end_uses_alignment_strand() {
        let record = flagged(0x0); // single-end forward
        assert_eq!(orientation(&record, true, true), Some(Strand::OT));
        assert_eq!(orientation(&record, false, true), Some(Strand::OT));

        let record = flagged(0x10); // single-end reverse
        assert_eq!(orientation(&record, true, true), Some(Strand::OB));
        assert_eq!(orientation(&record, false, true), Some(Strand::OB));
    }

    #[test]
    fn orientation_single_end_without_mode_stays_unknown() {
        let record = flagged(0x0);
        assert_eq!(orientation(&record, true, false), None);
        assert_eq!(orientation(&record, false, false), None);

        let record = flagged(0x10);
        assert_eq!(orientation(&record, true, false), None);
        assert_eq!(orientation(&record, false, false), None);
    }

    #[test]
    fn orientation_unpaired_mode_ignores_pairing_flags() {
        let record = flagged(0x80 | 0x20); // would be OB in paired logic
        assert_eq!(orientation(&record, true, true), Some(Strand::OT));

        let record = flagged(0x40 | 0x10); // reverse always means OB
        assert_eq!(orientation(&record, true, true), Some(Strand::OB));
    }

    /// The pair's layout decides where the flags are complete: read 1 forward
    /// and read 2 reverse is OT whichever comes first, the opposite OB, and
    /// two reads in one direction say nothing.
    #[test]
    fn orientation_of_a_pair_follows_both_reads_directions() {
        for (flags, strand) in [
            (0x1 | 0x40 | 0x20, Some(Strand::OT)), // F1, mate reverse
            (0x1 | 0x80 | 0x10, Some(Strand::OT)), // R2, mate forward
            (0x1 | 0x40 | 0x10, Some(Strand::OB)), // R1, mate forward
            (0x1 | 0x80 | 0x20, Some(Strand::OB)), // F2, mate reverse
            (0x1 | 0x40, None),                    // F1, mate forward
            (0x1 | 0x80 | 0x10 | 0x20, None),      // R2, mate reverse
        ] {
            assert_eq!(orientation(&flagged(flags), true, false), strand, "flags {flags:#x}");
        }
    }
}
