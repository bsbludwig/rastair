//! BAM/CRAM and FASTA readers: [`SeqairReaders`] for `call` and `ml train`, the
//! htslib [`Readers`] for `per-read` and the BAM rewrite.
//!
//! Each record's OT/OB strand is assigned once, when seqair loads it
//! (`RastairRecordFilter::compute`), and kept in [`RastairReadExtras`]: from
//! the SAM flags, or with `--guess-read-orientation` from the read's mismatch
//! motifs (the rule is in `docs/src/calling/strand-guesser.md`; `per-read`
//! applies it to htslib records in `hts_utils`). To compare strand modes on a
//! BAM, `tests/call_cli.rs` writes `call --cpgs-only --bed` and compares the
//! per-CpG `beta_est`, `unmod` and `mod` columns.

use crate::{
    sequence::{
        ChunkRegion, Region, SelectedRegion, chunked::ChunkedRegions, segmentation::Segment,
    },
    utils::{
        CliRegionInput, RegionString, cli,
        file_helpers::{FastaReader, open_fasta},
    },
};
use clap::value_parser;
use clio::ClioPath;
use color_eyre::{
    Result, Section,
    eyre::{Context, ContextCompat, ensure},
};
use seqair::{bam::BamHeader, reader::IndexedReader};
use tracing::{debug, instrument, trace};

#[cfg(test)]
pub(crate) use seqair_readers::RastairRecordFilter;
pub use seqair_readers::{
    Downsample, IndexDepth, Mapq0Coverage, RastairReadExtras, ReferenceWindow, SeqairReaders,
    StrandSource,
};

mod seqair_readers {
    use crate::utils::MappingQualityExt;
    use crate::{
        call::{
            phasing::DepthScale,
            require_tags::TagRequirement,
            variant_calling::{Pairing, ReadDirection, ReadFlags, ReadMaskParams},
        },
        sequence::{
            ChunkRegion, Region, SelectedRegion, chunked::ChunkedRegions, segmentation::Segment,
        },
        utils::{CliRegionInput, RegionString},
    };
    use color_eyre::eyre::{ContextCompat as _, Result, WrapErr as _, ensure};
    use seqair::bam::{
        cigar::ref_len,
        record_store::{CustomizeRecordStore, FilterRawFields, RecordStore, SlimRecord},
    };
    use seqair_types::{Base, MappingQuality, Pos0, Strand};
    use std::{ops::Range, sync::Arc};
    use tracing::{debug, instrument};

    /// Reference sequence window installed by the pileup driver before each
    /// `readers.pileup()` call so that `RastairRecordFilter::compute` can do
    /// mismatch-motif inference.
    #[derive(Clone)]
    pub struct ReferenceWindow {
        pub bases: Arc<[Base]>,
        pub start: Pos0,
    }

    impl Default for ReferenceWindow {
        fn default() -> Self {
            Self { bases: Arc::from([] as [Base; 0]), start: Pos0::ZERO }
        }
    }

    impl ReferenceWindow {
        pub fn base_at(&self, pos: Pos0) -> Option<Base> {
            let offset = usize::try_from((pos - self.start).get()).ok()?;
            self.bases.get(offset).copied()
        }
    }

    /// Per-record data computed once at fetch time.
    #[derive(Clone)]
    pub struct RastairReadExtras {
        /// `None` when neither the flags nor the motif guess tell the strand.
        pub strand: Option<Strand>,
        /// Read positions that survive read-end masking. Resolved here from
        /// (strand, reverse, `seq_len`) so the per-column check is one range
        /// comparison — masking is evaluated at every base of every read, and
        /// none of its inputs change between columns. `None` for a read of
        /// unknown strand, which the per-strand masks do not apply to: no
        /// position of it is masked.
        pub mask: Option<Range<u32>>,
    }

    impl RastairReadExtras {
        /// Does read-end masking keep the base at `qpos`?
        pub fn keeps(&self, qpos: u32) -> bool {
            self.mask.as_ref().is_none_or(|keep| keep.contains(&qpos))
        }
    }

    /// Mapped records over the bases they lie on, as a BAM index counts them.
    #[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
    pub struct IndexDepth {
        /// Mapped records, before any read filter.
        pub mapped: u64,
        /// Bases in index leaf bins holding a column, the unit
        /// [`SeqairReaders::mapped_reads_per_base`] counts the run in: an
        /// assembly gap holds no reads, so it must not dilute the depth.
        pub covered_bases: u64,
    }

    /// Where a read's OT/OB strand comes from.
    #[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
    pub enum StrandSource {
        /// The SAM flags of the read and its mate.
        #[default]
        Flags,
        /// Mismatch motifs against the reference (`--guess-read-orientation`),
        /// the flags where there is no reference window.
        Motifs,
    }

    /// The reference spans of reads left out for a MAPQ of 0.
    #[derive(Debug, Clone, Default)]
    pub struct Mapq0Spans {
        starts: Vec<u64>,
        lasts: Vec<u64>,
    }

    impl Mapq0Spans {
        fn push(&mut self, fields: &FilterRawFields<'_>) {
            let start = fields.pos.as_u64();
            let last = match fields.end_pos {
                Some(last) => last.as_u64(),
                None => match ref_len(fields.cigar).checked_sub(1) {
                    Some(len) => start.saturating_add(len),
                    None => return,
                },
            };
            self.starts.push(start);
            self.lasts.push(last);
        }

        pub fn clear(&mut self) {
            self.starts.clear();
            self.lasts.clear();
        }

        /// The spans as a coverage, leaving this empty.
        pub fn take(&mut self) -> Mapq0Coverage {
            let mut coverage = Mapq0Coverage {
                starts: std::mem::take(&mut self.starts),
                lasts: std::mem::take(&mut self.lasts),
            };
            coverage.starts.sort_unstable();
            coverage.lasts.sort_unstable();
            coverage
        }
    }

    /// How many MAPQ 0 reads lie on each position of one load.
    #[derive(Debug, Clone, Default)]
    pub struct Mapq0Coverage {
        starts: Vec<u64>,
        lasts: Vec<u64>,
    }

    impl Mapq0Coverage {
        /// The reads starting at or before `pos`, less those ending before it.
        #[must_use]
        pub fn at(&self, pos: Pos0) -> u32 {
            let pos = pos.as_u64();
            let started = self.starts.partition_point(|&start| start <= pos);
            let ended = self.lasts.partition_point(|&last| last < pos);
            u32::try_from(started.saturating_sub(ended)).unwrap_or(u32::MAX)
        }
    }

    /// Push-time record filter + per-record extras provider for seqair.
    /// Keeps a share of the read pairs, as a library sequenced shallower
    /// would have: chosen by name, so both mates go together and a seed
    /// repeats the choice. Training reads its library at several depths
    /// through it; `call` keeps every read.
    #[derive(Debug, Clone, Copy, PartialEq, better_default::Default)]
    pub struct Downsample {
        seed: u64,
        #[default(1.0)]
        keep: f64,
    }

    impl Downsample {
        /// Keep about `keep` of the pairs, those `seed` draws.
        pub const fn new(seed: u64, keep: f64) -> Self {
            Self { seed, keep }
        }

        /// The share of the pairs kept.
        pub const fn share(&self) -> f64 {
            self.keep
        }

        pub fn keeps(&self, name: &[u8]) -> bool {
            self.keep >= 1.0 || {
                let hash = crate::utils::stable_hash(self.seed.to_le_bytes().iter().chain(name));
                crate::utils::hash_below(hash, self.keep)
            }
        }
    }

    #[derive(Clone, better_default::Default)]
    pub struct RastairRecordFilter {
        pub read_flags: ReadFlags,
        pub pairing: Pairing,
        #[default(MappingQuality::from_byte(0))]
        pub min_mapq: MappingQuality,
        pub tag_requirement: TagRequirement,
        pub strand_source: StrandSource,
        pub read_masking: ReadMaskParams,
        pub reference: Option<ReferenceWindow>,
        pub downsample: Downsample,
        /// The reads of the current load that only their MAPQ of 0 kept out,
        /// for the columns' `mapq0`. The pileup driver empties it before each
        /// load and takes it after.
        pub mapq0: Mapq0Spans,
    }

    impl CustomizeRecordStore for RastairRecordFilter {
        type Extra = RastairReadExtras;

        /// Every per-read filter runs here, before the depth cap counts the
        /// read, so a deep pile of MAPQ 0 reads cannot fill the cap and evict
        /// the usable ones. Those reads are still counted, by span: how many
        /// reads an aligner could not place tells a column's forest how unique
        /// its sequence is.
        fn filter_raw(&mut self, fields: &FilterRawFields<'_>) -> bool {
            // First, so that a shallower library has fewer MAPQ 0 reads too.
            if !self.downsample.keeps(fields.qname) {
                return false;
            }
            if !self.read_flags.filter_flags(fields.flags.raw(), self.pairing)
                || !self.tag_requirement.allows(Some(fields.aux))
            {
                return false;
            }
            if fields.mapq.at_least(self.min_mapq) {
                return true;
            }
            if fields.mapq.get() == Some(0) {
                self.mapq0.push(fields);
            }
            false
        }

        /// The mask needs the strand, which `compute` resolves, so this read
        /// has already taken a depth-cap slot; only an extreme read-end mask
        /// empties a whole read. A read whose extras cannot be read is
        /// rejected too.
        fn filter(&mut self, rec: &SlimRecord, store: &RecordStore<Self::Extra>) -> bool {
            rec.extra(store)
                .is_ok_and(|extra| extra.mask.as_ref().is_none_or(|keep| !keep.is_empty()))
        }

        fn compute(
            &mut self,
            rec: &SlimRecord,
            store: &RecordStore<RastairReadExtras>,
        ) -> RastairReadExtras {
            let from_flags = Strand::from_flags(rec.flags);

            let strand = match (self.strand_source, self.reference.as_ref()) {
                (StrandSource::Motifs, Some(reference)) => {
                    infer_strand_from_motifs(rec, store, reference).or(from_flags)
                }
                (StrandSource::Motifs, None) | (StrandSource::Flags, _) => from_flags,
            };

            let mask = strand.map(|strand| {
                self.read_masking
                    .keep_range(strand, ReadDirection::of(rec.flags), rec.seq_len)
                    .unwrap_or(0..0)
            });

            RastairReadExtras { strand, mask }
        }
    }

    /// Infer OT/OB strand from mismatch-motif evidence (the logic `per-read`
    /// applies to htslib records in `call_reads::hts_utils::infer_strand_from_mismatch_motifs`).
    fn infer_strand_from_motifs<U>(
        rec: &SlimRecord,
        store: &RecordStore<U>,
        reference: &ReferenceWindow,
    ) -> Option<Strand> {
        let pairs = rec.aligned_pairs_with_read(store).ok()?;
        let mut tg: u32 = 0;
        let mut ca: u32 = 0;

        for matched in pairs.matches_only() {
            let Some(ref_base) = reference.base_at(matched.rpos) else {
                continue;
            };
            let observed = matched.query.to_base();

            if ref_base == Base::Unknown || observed == Base::Unknown || ref_base == observed {
                continue;
            }

            count_motifs_at_with_store(rec, store, matched.qpos.as_usize(), &mut tg, &mut ca);
        }

        match tg.cmp(&ca) {
            std::cmp::Ordering::Greater => Some(Strand::OT),
            std::cmp::Ordering::Less => Some(Strand::OB),
            std::cmp::Ordering::Equal => {
                // Tie: pseudo-random from qname+pos+flags
                let name = rec.qname(store).unwrap_or(&[]);
                Some(pseudo_random_strand_from_bytes(name, rec.pos.as_u64(), rec.flags.raw()))
            }
        }
    }

    fn count_motifs_at_with_store<U>(
        rec: &SlimRecord,
        store: &RecordStore<U>,
        idx: usize,
        tg: &mut u32,
        ca: &mut u32,
    ) {
        let Ok(seq) = rec.seq(store) else { return };
        let pair_at = |first: usize, second: usize| -> Option<[Base; 2]> {
            Some([seq.get(first)?.to_base(), seq.get(second)?.to_base()])
        };
        let mut bump = |motif: [Base; 2]| match motif {
            [Base::T, Base::G] => *tg = tg.saturating_add(1),
            [Base::C, Base::A] => *ca = ca.saturating_add(1),
            _ => {}
        };
        if let Some(next) = idx.checked_add(1)
            && let Some(motif) = pair_at(idx, next)
        {
            bump(motif);
        }
        if let Some(prev) = idx.checked_sub(1)
            && let Some(motif) = pair_at(prev, idx)
        {
            bump(motif);
        }
    }

    fn pseudo_random_strand_from_bytes(name: &[u8], pos: u64, flags: u16) -> Strand {
        use rustc_hash::FxHasher;
        use std::hash::{Hash, Hasher};
        let mut hasher = FxHasher::default();
        name.hash(&mut hasher);
        pos.hash(&mut hasher);
        flags.hash(&mut hasher);
        if hasher.finish() & 1 == 0 { Strand::OT } else { Strand::OB }
    }

    /// Newtype wrapping `seqair::Readers<RastairRecordFilter>` with the
    /// `segments()` / `segment()` interface the htslib `Readers` of `per-read`
    /// and the BAM rewrite also have.
    pub struct SeqairReaders {
        pub(super) inner: seqair::Readers<RastairRecordFilter>,
        regions: Option<CliRegionInput>,
        /// The whole file's mapped reads per covered base
        /// ([`Self::mapped_reads_per_base`]); set only when phasing asks for it.
        pub run_reads_per_base: Option<f64>,
    }

    impl SeqairReaders {
        pub fn new(
            inner: seqair::Readers<RastairRecordFilter>,
            regions: Option<CliRegionInput>,
        ) -> Self {
            Self { inner, regions, run_reads_per_base: None }
        }

        /// A handle for another thread that shares this one's parsed index and
        /// header, and for CRAM its cache of decoded slices, so neighbouring
        /// segments on different threads decode each slice once.
        pub fn fork(&self) -> Result<Self> {
            let inner = self.inner.fork().wrap_err("Failed to fork seqair readers")?;
            Ok(Self {
                inner,
                regions: self.regions.clone(),
                run_reads_per_base: self.run_reads_per_base,
            })
        }

        /// Produces the same `ChunkRegion` iterator as `Readers::segments()`.
        #[instrument(level = "debug", skip_all)]
        pub fn segments(
            &self,
            segment_max_length: u64,
            segment_overlap: u64,
        ) -> Result<impl Iterator<Item = ChunkRegion> + use<>> {
            let header = self.inner.header();
            let full_regions = if let Some(input) = &self.regions {
                input
                    .regions()
                    .iter()
                    .map(|r| get_selected_region(r, header))
                    .collect::<Result<Vec<_>>>()?
            } else {
                debug!("fetching all regions");
                get_full_regions(header)
            };
            ensure!(!full_regions.is_empty(), "No regions found");

            // Drop BAM contigs the FASTA reference lacks (e.g. decoy/alt contigs);
            // explicitly requested regions instead stay a hard error.
            let fasta_contigs: std::collections::HashSet<seqair_types::SmolStr> =
                self.inner.fasta().index().sequence_names().into_iter().collect();
            let full_regions = crate::sequence::regions::retain_fasta_regions(
                full_regions,
                |contig| fasta_contigs.contains(contig),
                self.regions.is_some(),
            )?;
            let full_regions =
                crate::sequence::regions::sort_and_merge(full_regions, |contig| header.tid(contig));

            let initial_start =
                full_regions.first().wrap_err("No regions found").map(|r| r.start)?;
            let chunked = ChunkedRegions {
                full_regions,
                current_region_idx: 0,
                current_start: initial_start,
                max_length: segment_max_length,
                overlap: segment_overlap,
            };
            Ok(chunked)
        }

        /// Fetches the FASTA sequence for `region`, returning a rastair `Segment`.
        #[instrument(level = "debug", skip_all)]
        pub fn segment(&mut self, region: &ChunkRegion, overfetch: u64) -> Result<Segment> {
            let last_position_to_fetch =
                region.end.wrapping_add(overfetch).min(region.last_position);
            let start = Pos0::try_from(region.start)
                .wrap_err_with(|| format!("region start {} is out of range", region.start))?;
            // `last_position_to_fetch` is an exclusive bound here, as it is for
            // `Readers::segment` (`FastaReader::fetch_seq` takes `[start, stop)`), while
            // seqair's span is closed on both ends — hence the `- 1`. A region
            // whose bound coincides with its start names no base at all, and a
            // closed span cannot say that, so it short-circuits to an empty
            // sequence rather than asking the reader for a reversed span.
            let sequence = match last_position_to_fetch.checked_sub(1) {
                Some(last) if last >= region.start => {
                    let last = Pos0::try_from(last).wrap_err_with(|| {
                        format!("region end {last_position_to_fetch} is out of range")
                    })?;
                    let bases = self
                        .inner
                        .fetch_base_seq(&region.contig, (start..=last).into())
                        .wrap_err_with(|| {
                            format!("Failed to get region {} from FASTA file", region.region)
                        })?;
                    // Base is #[repr(u8)] with ASCII discriminants, so `*b as u8` is safe.
                    bases.iter().map(|b| *b as u8).collect()
                }
                _ => Vec::new(),
            };

            Ok(Segment { range: std::sync::Arc::new(region.clone()), sequence })
        }

        pub fn header(&self) -> &seqair::bam::BamHeader {
            self.inner.header()
        }

        pub(crate) fn inner_mut(&mut self) -> &mut seqair::Readers<RastairRecordFilter> {
            &mut self.inner
        }

        /// Mapped reads per covered base over the whole file, from its
        /// index ([`reads_per_covered_base`]). `None` for a CRAM, or an index
        /// without counts.
        pub fn mapped_reads_per_base(&self) -> Option<f64> {
            let stats = self.inner.alignment().reference_stats()?;
            reads_per_covered_base(stats, self.header().targets().map(|target| target.length))
        }

        /// Windows of `len` bases tiling every contig the FASTA has too, in
        /// header order, that the index places records in. A record spanning
        /// a coarser bin's boundary is placed in that bin, so a window without
        /// reads of its own can be among them.
        pub fn windows_with_reads(&self, len: u64) -> Vec<ChunkRegion> {
            let fasta: std::collections::HashSet<seqair_types::SmolStr> =
                self.inner.fasta().index().sequence_names().into_iter().collect();
            let alignment = self.inner.alignment();
            let len = len.max(1);
            let mut windows = Vec::new();
            for target in self.header().targets().filter(|target| fasta.contains(&target.name)) {
                let mut start = 0;
                while start < target.length {
                    let end = start.saturating_add(len).min(target.length);
                    let (Ok(first), Ok(last)) =
                        (Pos0::try_from(start), Pos0::try_from(end.saturating_sub(1)))
                    else {
                        break;
                    };
                    if alignment.estimate_region_bytes(target.tid, (first..=last).into()) > 0 {
                        windows.push(ChunkRegion {
                            region: Region { contig: target.name.clone(), start, end },
                            last_position: target.length,
                            overlap_start: 0,
                            overlap_end: 0,
                        });
                    }
                    start = end;
                }
            }
            windows
        }

        /// Bases one finest index bin spans, the unit
        /// [`Self::mapped_reads_per_base`] counts coverage in.
        pub fn leaf_bin_len(&self) -> Option<u64> {
            Some(self.inner.alignment().reference_stats()?.first()?.leaf_bin_len)
        }

        /// The run's mapped reads per base over the segment's, where
        /// [`Self::run_reads_per_base`] is known and the segment has reads.
        pub fn depth_scale(&self, segment: IndexDepth) -> DepthScale {
            let segment = segment.mapped as f64 / segment.covered_bases as f64;
            match self.run_reads_per_base {
                Some(run) if segment.is_finite() && segment > 0.0 => DepthScale::Run(run / segment),
                _ => DepthScale::SegmentOnly,
            }
        }
    }

    /// The mapped counts over the bases of the finest bins that hold a read,
    /// so the part of a contig a sliced BAM left out is not counted. A
    /// contig's last bin can reach past its end, so its bases are capped at
    /// the contig length. A reference the index keeps no counts for adds no
    /// bases either: its reads are not in the numerator.
    pub(super) fn reads_per_covered_base(
        stats: &[seqair::bam::ReferenceStats],
        lengths: impl Iterator<Item = u64>,
    ) -> Option<f64> {
        let mut mapped = 0;
        let mut covered = 0;
        for (reference, length) in stats.iter().zip(lengths.chain(std::iter::repeat(u64::MAX))) {
            if let Some(counts) = reference.counts {
                mapped += counts.mapped;
                covered += reference.covered_bases().min(length);
            }
        }
        (mapped > 0 && covered > 0).then(|| mapped as f64 / covered as f64)
    }

    fn get_selected_region(
        region: &RegionString,
        header: &seqair::bam::BamHeader,
    ) -> Result<SelectedRegion> {
        let chromosome = region.chromosome.as_str();
        let start = region.start.map(|p| p.to_zero_based().as_u64()).unwrap_or(0);

        let contig_info = header.resolve_contig(chromosome).wrap_err_with(|| {
            format!("Failed to resolve chromosome {} from header", region.chromosome)
        })?;
        let last_position = contig_info.len;
        // A closed 1-based end is the same number as a half-open 0-based one.
        let end = region.end.map(|p| p.as_u64()).unwrap_or(last_position);

        ensure!(
            start <= last_position,
            "Specified start position {start} past the end of chromosome {chromosome}"
        );
        ensure!(
            end <= last_position,
            "Specified end position {end} past the end of chromosome {chromosome}"
        );

        Ok(SelectedRegion {
            region: Region { contig: region.chromosome.clone(), start, end },
            last_position,
        })
    }

    fn get_full_regions(header: &seqair::bam::BamHeader) -> Vec<SelectedRegion> {
        header
            .targets()
            .map(|target| {
                SelectedRegion::entire_contig(Region {
                    contig: target.name,
                    start: 0,
                    end: target.length,
                })
            })
            .collect()
    }
}

#[derive(Debug, clap::Args, Clone)]
pub struct ReaderParams {
    /// Path to a BAM or CRAM file: sorted and indexed for `call` and
    /// `per-read`; `bam` takes any order, and SAM, and only `--region` there
    /// needs the index
    #[arg(value_parser=value_parser!(ClioPath).exists().is_file(), value_hint=clap::ValueHint::FilePath)]
    #[arg(help_heading = cli::sections::INPUT)]
    pub bam_file: ClioPath,

    /// Path to sorted and indexed (via samtools faidx) FASTA file. Can be bgzip
    /// compressed, but requires both a gzi index and a fai index
    #[arg(short='r', long, value_parser=value_parser!(ClioPath).exists().is_file(), value_hint=clap::ValueHint::FilePath)]
    #[arg(help_heading = cli::sections::INPUT)]
    pub fasta_file: ClioPath,

    /// Restrict processing to specific genomic regions.
    ///
    /// Accepts either space-separated region strings or a single BED file:
    /// - Region strings: `chr`, `chr:start`, `chr:start-end` (1-based inclusive)
    /// - Multiple regions separated by whitespace: `"chr1 chr2:100-200"`
    /// - BED files with `@` prefix: `@targets.bed`
    #[arg(short = 'l', long = "region", value_parser = clap::value_parser!(CliRegionInput))]
    #[arg(help_heading = cli::sections::INPUT)]
    pub regions: Option<CliRegionInput>,
}

impl ReaderParams {
    pub fn readers(&self) -> Result<Readers> {
        let fasta = open_fasta(&self.fasta_file)?;
        let bam_path = self.bam_file.path();
        let bam = IndexedReader::open_with_reference(bam_path, self.fasta_file.path())
            .wrap_err_with(|| format!("Failed to open alignment file {}", bam_path.display()))
            .with_suggestion(|| {
                format!(
                    "Ensure the BAM/CRAM file is sorted and indexed with \
                    `samtools sort {bam_path:?}` and `samtools index {bam_path:?}`, respectively."
                )
            })
            .note("If you have a .bai/.crai file, ensure it is in the same directory as the BAM/CRAM file.")?;

        Ok(Readers { fasta, bam, params: self.clone() })
    }

    pub fn pileup_readers(&self) -> Result<SeqairReaders> {
        use color_eyre::eyre::WrapErr as _;
        let inner = seqair::Readers::open_customized(
            self.bam_file.path(),
            self.fasta_file.path(),
            seqair_readers::RastairRecordFilter::default(),
        )
        .wrap_err_with(|| {
            format!("Failed to open alignment file {}", self.bam_file.path().display())
        })?;
        Ok(SeqairReaders::new(inner, self.regions.clone()))
    }
}

pub struct Readers {
    pub fasta: FastaReader,
    pub bam: IndexedReader,
    params: ReaderParams,
}

impl Readers {
    /// Calculate segments based on configuration parameters
    #[instrument(level = "debug", skip_all)]
    pub fn segments(
        &self,
        segment_max_length: u64,
        segment_overlap: u64,
    ) -> Result<impl Iterator<Item = ChunkRegion> + use<>> {
        let full_regions = if let Some(input) = &self.params.regions {
            input
                .regions()
                .iter()
                .map(|r| {
                    get_selected_region(r, self.bam.header())
                        .wrap_err("Failed to get selected region from BAM file")
                })
                .collect::<Result<Vec<_>>>()?
        } else {
            debug!("fetching all regions");
            get_full_regions(self.bam.header())
        };

        // Drop BAM contigs the FASTA reference lacks (e.g. decoy/alt contigs);
        // explicitly requested regions instead stay a hard error.
        let fasta_contigs = self.fasta.sequence_names();
        let full_regions = crate::sequence::regions::retain_fasta_regions(
            full_regions,
            |contig| fasta_contigs.contains(contig),
            self.params.regions.is_some(),
        )?;
        let header = self.bam.header();
        let full_regions =
            crate::sequence::regions::sort_and_merge(full_regions, |contig| header.tid(contig));

        let initial_start = full_regions.first().wrap_err("No regions found")?.start;
        let chunked = ChunkedRegions {
            full_regions,
            current_region_idx: 0,
            current_start: initial_start,
            max_length: segment_max_length,
            overlap: segment_overlap,
        };

        Ok(chunked)
    }

    /// Fetch a segment from the FASTA file, with optional overfetching
    #[instrument(level = "debug", skip_all)]
    pub fn segment(&mut self, region: &ChunkRegion, overfetch: u64) -> Result<Segment> {
        let last_position_to_fetch = region.end.wrapping_add(overfetch).min(region.last_position);

        // Calculate exact capacity needed to avoid reallocations
        let len = usize::try_from(last_position_to_fetch.wrapping_sub(region.start))
            .wrap_err("Failed to convert segment length to usize")?;

        trace!(?region, len, "fetching segment");
        let seq = self
            .fasta
            .fetch_seq(&region.contig, region.start, last_position_to_fetch)
            .wrap_err_with(|| format!("Failed to get region {} from FASTA file", region.region))?;

        Ok(Segment { range: std::sync::Arc::new(region.clone()), sequence: seq })
    }
}

#[instrument(level = "debug", skip(bam_header))]
fn get_selected_region(region: &RegionString, bam_header: &BamHeader) -> Result<SelectedRegion> {
    let chromosome = region.chromosome.as_str();
    // If no start position is specified, default to beginning of chromosome
    let start = region.start.map(|p| p.to_zero_based().as_u64()).unwrap_or(0);

    let target_id = bam_header
        .tid(&region.chromosome)
        .wrap_err_with(|| {
            format!("Failed to fetch target ID for chromosome {} from header", region.chromosome)
        })
        .with_note(|| {
            format!(
                "This usually means the specified chromosome {} is not in the input BAM file",
                region.chromosome
            )
        })?;
    let last_position =
        bam_header.target_len(target_id).wrap_err("Failed to fetch header length")?;
    // If no end specified, use chromosome length from BAM header
    // A closed 1-based end is the same number as a half-open 0-based one.
    let end = region.end.map(|p| p.as_u64()).unwrap_or(last_position);

    ensure!(
        start <= last_position,
        "Specified start position {start} past the end of chromosome {chromosome}"
    );
    ensure!(
        end <= last_position,
        "Specified end position {end} past the end of chromosome {chromosome}"
    );

    // Since the user specified this region, we're only returning that one
    Ok(SelectedRegion {
        region: Region { contig: region.chromosome.clone(), start, end },
        last_position,
    })
}

#[instrument(level = "debug", skip(header))]
fn get_full_regions(header: &BamHeader) -> Vec<SelectedRegion> {
    header
        .targets()
        .filter(|target| !target.name.is_empty())
        .map(|target| {
            SelectedRegion::entire_contig(Region {
                contig: target.name,
                start: 0,
                end: target.length,
            })
        })
        .collect()
}

/// Whether the header has `_alt` contigs but none carries the `AH` tag that
/// bwa and bwa-mem2 put on the contigs of the reference's `.alt` file: the
/// reads were then most likely aligned without ALT awareness, and those
/// matching both a primary region and its ALT copy got MAPQ 0. Other
/// ALT-aware aligners may not write `AH`.
pub fn alt_contigs_without_alt_awareness(header: &BamHeader) -> bool {
    let alt_contigs_with_ah: Vec<bool> = header
        .header_text()
        .lines()
        .filter_map(|line| {
            let fields = line.strip_prefix("@SQ\t")?.split('\t');
            let name = fields.clone().find_map(|field| field.strip_prefix("SN:"))?;
            name.ends_with("_alt").then(|| fields.clone().any(|field| field.starts_with("AH:")))
        })
        .collect();
    !alt_contigs_with_ah.is_empty() && !alt_contigs_with_ah.contains(&true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[hegel::test]
    fn alt_awareness_is_read_from_the_ah_tags_of_alt_contigs(tc: hegel::TestCase) {
        use hegel::generators as gs;
        let contigs: Vec<(bool, bool)> = tc.draw(gs::vecs(gs::sampled_from(
            [(false, false), (false, true), (true, false), (true, true)].as_slice(),
        )));
        let text = contigs
            .iter()
            .enumerate()
            .map(|(i, &(alt, ah))| {
                let name = if alt { format!("chr{i}_KI27{i}_alt") } else { format!("chr{i}") };
                let ah = if ah { "\tAH:*" } else { "" };
                format!("@SQ\tSN:{name}\tLN:1000{ah}\n")
            })
            .collect::<Vec<_>>()
            .concat();
        let header = BamHeader::from_sam_text_allow_no_targets(&text).unwrap();
        let expected = contigs.iter().any(|&(alt, _)| alt) && !contigs.contains(&(true, true));
        assert_eq!(alt_contigs_without_alt_awareness(&header), expected, "{text}");
    }
    use crate::call::tests::pileup::iupac;
    use std::path::PathBuf;

    /// `--require-tags` is judged on the raw aux bytes, before the depth cap
    /// counts the read, so a read without the tag never takes a slot.
    #[test]
    fn record_filter_rejects_a_missing_tag_before_loading() {
        use crate::call::require_tags::RequireTagsParams;
        use crate::utils::MappingQuality;
        use seqair::bam::aux_data::AuxData;
        use seqair::bam::cigar::{CigarOp, CigarOpType};
        use seqair::bam::{BamHeader, MateFields, record_store::RecordStore};
        use seqair::reader::ResolveTid as _;
        use seqair_types::{BamFlags, Base, Pos0};

        let mut filter = RastairRecordFilter {
            min_mapq: MappingQuality::from_byte(1),
            tag_requirement: RequireTagsParams { require_tags: vec!["RG=keep".parse().unwrap()] }
                .filter(),
            ..Default::default()
        };
        let tid = 0u32.resolve_tid(&BamHeader::synthetic(1, 1_000)).unwrap();
        let mut store = RecordStore::<RastairReadExtras>::new();
        for (name, group) in [(&b"tagged"[..], "keep"), (b"other", "drop")] {
            let mut aux = AuxData::new();
            aux.set_string(*b"RG", group.as_bytes()).unwrap();
            store
                .push_fields(
                    Pos0::new(10).unwrap(),
                    Pos0::new(17).unwrap(),
                    BamFlags::from(99u16),
                    MappingQuality::from_byte(60),
                    8,
                    0,
                    name,
                    &[CigarOp::new(CigarOpType::Match, 8)],
                    &iupac(&[Base::A; 8]),
                    &[40u8; 8],
                    aux.as_bytes(),
                    Some(tid),
                    MateFields { tid: Some(tid), pos: Pos0::new(500), template_len: None },
                    &mut filter,
                )
                .unwrap();
        }
        assert_eq!(store.len(), 1, "only the read carrying RG=keep is loaded");
    }

    /// The read-end masks are per strand, so a read whose strand is unknown
    /// is kept whole even where a mask would empty a read of either strand.
    /// A read is loaded when its flags and MAPQ pass; one kept out by a MAPQ
    /// of 0 alone counts on every base of its span, and nothing else does.
    #[hegel::test]
    fn a_lower_share_keeps_a_subset_of_the_reads_a_higher_one_keeps(tc: hegel::TestCase) {
        use hegel::generators as gs;
        let seed = tc.draw(gs::integers::<u64>());
        let low = tc.draw(gs::floats::<f64>().min_value(0.0).max_value(1.0));
        let high = tc.draw(gs::floats::<f64>().min_value(low).max_value(1.0));
        let name = tc.draw(gs::binary().max_size(40));
        let (low, high) = (Downsample::new(seed, low), Downsample::new(seed, high));
        assert!(!low.keeps(&name) || high.keeps(&name));
        assert!(Downsample::new(seed, 1.0).keeps(&name));
        assert!(!Downsample::new(seed, 0.0).keeps(&name));
    }

    #[test]
    fn a_share_keeps_about_that_share_of_the_reads() {
        let kept = (0..20_000)
            .filter(|i| Downsample::new(7, 0.25).keeps(format!("A00123:8:H7:1:{i}").as_bytes()))
            .count();
        assert!((4_600..5_400).contains(&kept), "kept {kept} of 20,000");
    }

    #[test]
    fn a_read_left_out_by_the_downsample_is_no_mapq0_read() {
        use crate::utils::MappingQuality;
        use seqair::bam::cigar::{CigarOp, CigarOpType};
        use seqair::bam::{BamHeader, MateFields, record_store::RecordStore};
        use seqair::reader::ResolveTid as _;
        use seqair_types::{BamFlags, Base, Pos0};

        let mut filter = RastairRecordFilter {
            min_mapq: MappingQuality::from_byte(1),
            downsample: Downsample::new(3, 0.0),
            ..Default::default()
        };
        let tid = 0u32.resolve_tid(&BamHeader::synthetic(1, 1_000)).unwrap();
        let mut store = RecordStore::<RastairReadExtras>::new();
        for (index, mapq) in [0u8, 60].into_iter().enumerate() {
            store
                .push_fields(
                    Pos0::new(10).unwrap(),
                    Pos0::new(19).unwrap(),
                    BamFlags::from(99),
                    MappingQuality::from_byte(mapq),
                    10,
                    0,
                    format!("read{index}").as_bytes(),
                    &[CigarOp::new(CigarOpType::Match, 10)],
                    &iupac(&[Base::A; 10]),
                    &[40u8; 10],
                    &[],
                    Some(tid),
                    MateFields { tid: Some(tid), pos: Pos0::new(500), template_len: None },
                    &mut filter,
                )
                .unwrap();
        }
        assert_eq!(store.len(), 0);
        assert_eq!(filter.mapq0.take().at(Pos0::new(15).unwrap()), 0);
    }

    #[hegel::test]
    fn mapq0_coverage_counts_the_reads_only_their_mapq_kept_out(tc: hegel::TestCase) {
        use crate::utils::MappingQuality;
        use hegel::generators as gs;
        use seqair::bam::cigar::{CigarOp, CigarOpType};
        use seqair::bam::{BamHeader, MateFields, record_store::RecordStore};
        use seqair::reader::ResolveTid as _;
        use seqair_types::{BamFlags, Base, Pos0};

        const DUPLICATE: u16 = 0x400;
        let min_mapq = tc.draw(gs::sampled_from(vec![0u8, 1, 20]));
        let mut filter = RastairRecordFilter {
            min_mapq: MappingQuality::from_byte(min_mapq),
            ..Default::default()
        };
        let tid = 0u32.resolve_tid(&BamHeader::synthetic(1, 1_000)).unwrap();
        let mut store = RecordStore::<RastairReadExtras>::new();
        let n = tc.draw(gs::integers::<usize>().max_value(12));
        let mut reads = Vec::with_capacity(n);
        for index in 0..n {
            let start = tc.draw(gs::integers::<u32>().max_value(150));
            let len = tc.draw(gs::integers::<u32>().min_value(1).max_value(40));
            let mapq = tc.draw(gs::sampled_from(vec![0u8, 1, 60]));
            let duplicate = tc.draw(gs::booleans());
            let flags = if duplicate { 99 | DUPLICATE } else { 99 };
            let bases = vec![Base::A; len as usize];
            store
                .push_fields(
                    Pos0::new(start).unwrap(),
                    Pos0::new(start + len - 1).unwrap(),
                    BamFlags::from(flags),
                    MappingQuality::from_byte(mapq),
                    len,
                    0,
                    format!("read{index}").as_bytes(),
                    &[CigarOp::new(CigarOpType::Match, len)],
                    &iupac(&bases),
                    &vec![40u8; bases.len()],
                    &[],
                    Some(tid),
                    MateFields { tid: Some(tid), pos: Pos0::new(500), template_len: None },
                    &mut filter,
                )
                .unwrap();
            reads.push((start, start + len - 1, mapq, duplicate));
        }
        let loaded = reads.iter().filter(|&&(_, _, mapq, dup)| !dup && mapq >= min_mapq).count();
        assert_eq!(store.len(), loaded);
        let coverage = filter.mapq0.take();
        for pos in 0..200 {
            let expected = reads
                .iter()
                .filter(|&&(start, last, mapq, dup)| {
                    !dup && mapq == 0 && min_mapq > 0 && start <= pos && pos <= last
                })
                .count();
            assert_eq!(coverage.at(Pos0::new(pos).unwrap()) as usize, expected, "at {pos}");
        }
        assert_eq!(filter.mapq0.take().at(Pos0::new(0).unwrap()), 0, "take leaves it empty");
    }

    #[test]
    fn a_read_of_unknown_strand_is_never_masked() {
        use crate::call::variant_calling::ReadMaskParams;
        use crate::utils::MappingQuality;
        use seqair::bam::cigar::{CigarOp, CigarOpType};
        use seqair::bam::{BamHeader, MateFields, record_store::RecordStore};
        use seqair::reader::ResolveTid as _;
        use seqair_types::{BamFlags, Base, Pos0};

        let everything = "8,8,8,8".parse().unwrap();
        let mut filter = RastairRecordFilter {
            read_masking: ReadMaskParams::new(everything, everything),
            ..Default::default()
        };
        let tid = 0u32.resolve_tid(&BamHeader::synthetic(1, 1_000)).unwrap();
        let mut store = RecordStore::<RastairReadExtras>::new();
        // 99 is a first mate on OT; 3 is paired but neither first nor second.
        for (name, flags) in [(&b"ot"[..], 99u16), (b"unknown", 3)] {
            store
                .push_fields(
                    Pos0::new(10).unwrap(),
                    Pos0::new(17).unwrap(),
                    BamFlags::from(flags),
                    MappingQuality::from_byte(60),
                    8,
                    0,
                    name,
                    &[CigarOp::new(CigarOpType::Match, 8)],
                    &iupac(&[Base::A; 8]),
                    &[40u8; 8],
                    &[],
                    Some(tid),
                    MateFields { tid: Some(tid), pos: Pos0::new(500), template_len: None },
                    &mut filter,
                )
                .unwrap();
        }
        assert_eq!(store.len(), 1, "the masked OT read is dropped");
        let extra = store.record(seqair::bam::RecordIdx::ZERO).unwrap().extra();
        assert_eq!(extra.strand, None);
        assert!((0..8).all(|qpos| extra.keeps(qpos)));
    }

    /// A read that starts before the reference window still gets its motif
    /// guess from the bases inside it, as `per-read` does: here one `TG` at a
    /// reference `CG` says OT against the flags' OB.
    #[test]
    fn motif_guess_skips_bases_outside_the_reference_window() {
        use crate::utils::MappingQuality;
        use seqair::bam::cigar::{CigarOp, CigarOpType};
        use seqair::bam::{BamHeader, MateFields, record_store::RecordStore};
        use seqair::reader::ResolveTid as _;
        use seqair_types::{BamFlags, Base, Pos0};

        let mut filter = RastairRecordFilter {
            strand_source: StrandSource::Motifs,
            reference: Some(ReferenceWindow {
                bases: [Base::C, Base::G, Base::A, Base::A, Base::A, Base::A].into(),
                start: Pos0::new(12).unwrap(),
            }),
            ..Default::default()
        };
        let tid = 0u32.resolve_tid(&BamHeader::synthetic(1, 1_000)).unwrap();
        let mut store = RecordStore::<RastairReadExtras>::new();
        use Base::{A, G, T};
        store
            .push_fields(
                Pos0::new(10).unwrap(),
                Pos0::new(17).unwrap(),
                // A first mate on the reverse strand: OB by its flags.
                BamFlags::from(83u16),
                MappingQuality::from_byte(60),
                8,
                0,
                b"early",
                &[CigarOp::new(CigarOpType::Match, 8)],
                &iupac(&[A, A, T, G, A, A, A, A]),
                &[40u8; 8],
                &[],
                Some(tid),
                MateFields { tid: Some(tid), pos: Pos0::new(500), template_len: None },
                &mut filter,
            )
            .unwrap();
        let extra = store.record(seqair::bam::RecordIdx::ZERO).unwrap().extra();
        assert_eq!(extra.strand, Some(seqair_types::Strand::OT));
    }

    fn test_data_dir() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests").join("data")
    }

    fn get_test_bam() -> ClioPath {
        ClioPath::new(test_data_dir().join("test.bam")).expect("test bam path should be valid")
    }

    fn get_test_fasta() -> ClioPath {
        ClioPath::new(test_data_dir().join("test.fasta.gz"))
            .expect("test fasta path should be valid")
    }

    /// Writes a plain FASTA holding only `contigs` (dummy sequence) with a `.fai`
    /// index, returning the temp dir (kept alive by the caller) and a `ClioPath`
    /// to the FASTA. Used to build BAM/FASTA reference mismatches on the fly.
    fn fasta_with_contigs(contigs: &[&str]) -> (tempfile::TempDir, ClioPath) {
        use std::io::Write as _;
        let dir = tempfile::TempDir::new().expect("tempdir");
        let path = dir.path().join("ref.fa");
        const SEQ: &str = "ACGTACGTAC";
        let mut file = std::fs::File::create(&path).expect("create fasta");
        let mut index = std::fs::File::create(dir.path().join("ref.fa.fai")).expect("create fai");
        let mut offset = 0;
        for contig in contigs {
            let header = format!(">{contig}\n");
            writeln!(file, "{header}{SEQ}").expect("write fasta");
            // NAME, LENGTH, OFFSET of the first base, LINEBASES, LINEWIDTH
            let (bases, width) = (SEQ.len(), SEQ.len() + 1);
            writeln!(index, "{contig}\t{bases}\t{}\t{bases}\t{width}", offset + header.len())
                .expect("write fai");
            offset += header.len() + width;
        }
        drop((file, index));
        let clio = ClioPath::new(path).expect("clio path");
        (dir, clio)
    }

    mod htslib_fasta_filtering {
        use super::*;

        #[test]
        fn segments_skip_bam_contig_absent_from_fasta() -> Result<()> {
            // FASTA omits `bacteriophage_lambda_CpG`, which the BAM header carries.
            let (_dir, fasta) = fasta_with_contigs(&["chr19", "2kb_3_Unmodified"]);
            let params =
                ReaderParams { bam_file: get_test_bam(), fasta_file: fasta, regions: None };

            let readers = params.readers()?;
            let chunks: Vec<ChunkRegion> = readers.segments(u64::MAX, 0)?.collect();

            let contigs: std::collections::HashSet<&str> =
                chunks.iter().map(|c| c.contig.as_str()).collect();
            assert!(contigs.contains("chr19"));
            assert!(contigs.contains("2kb_3_Unmodified"));
            assert!(
                !contigs.contains("bacteriophage_lambda_CpG"),
                "contig absent from the FASTA must be skipped, got {contigs:?}"
            );
            Ok(())
        }

        #[test]
        fn segments_bail_when_no_bam_contig_in_fasta() -> Result<()> {
            let (_dir, fasta) = fasta_with_contigs(&["unrelated_contig"]);
            let params =
                ReaderParams { bam_file: get_test_bam(), fasta_file: fasta, regions: None };

            let readers = params.readers()?;
            let result = readers.segments(u64::MAX, 0).map(Iterator::count);
            assert!(result.is_err(), "expected an error when no BAM contig is in the FASTA");
            Ok(())
        }

        #[test]
        fn segments_explicit_region_absent_from_fasta_errors() -> Result<()> {
            use crate::utils::regions::CliRegionInput;

            let (_dir, fasta) = fasta_with_contigs(&["chr19"]);
            let regions: CliRegionInput = "bacteriophage_lambda_CpG".parse()?;
            let params = ReaderParams {
                bam_file: get_test_bam(),
                fasta_file: fasta,
                regions: Some(regions),
            };

            let readers = params.readers()?;
            let result = readers.segments(u64::MAX, 0).map(Iterator::count);
            assert!(result.is_err(), "explicit region absent from FASTA must be a hard error");
            Ok(())
        }
    }

    #[test]
    fn test_get_selected_region_variations() -> Result<()> {
        let params =
            ReaderParams { bam_file: get_test_bam(), fasta_file: get_test_fasta(), regions: None };

        let readers = params.readers()?;
        let header = readers.bam.header();

        // Test chromosome-only region
        let region_chr_only: RegionString = "chr19".parse().unwrap();
        let full_region = get_selected_region(&region_chr_only, header)?;

        assert_eq!(full_region.contig, "chr19");
        assert_eq!(full_region.start, 0); // Should default to the first base

        // The end should be the chromosome length from the header
        let chr19_tid = header.tid("chr19").unwrap();
        let chr19_len = header.target_len(chr19_tid).unwrap();
        assert_eq!(full_region.end, chr19_len);

        // Test chromosome with start but no end
        let region_with_start: RegionString = "chr19:100".parse().unwrap();
        let full_region = get_selected_region(&region_with_start, header)?;

        assert_eq!(full_region.contig, "chr19");
        assert_eq!(full_region.start, 99); // 1-based 100, 0-based 99
        assert_eq!(full_region.end, chr19_len); // Should default to chromosome length

        Ok(())
    }

    #[test]
    fn test_get_selected_region_errors() -> Result<()> {
        let params =
            ReaderParams { bam_file: get_test_bam(), fasta_file: get_test_fasta(), regions: None };

        let readers = params.readers()?;
        let header = readers.bam.header();

        // Test non-existent chromosome
        let region_invalid_chr: RegionString = "nonexistent".parse().unwrap();
        let result = get_selected_region(&region_invalid_chr, header);
        assert!(result.is_err());

        // Get valid chromosome length
        let chr19_tid = header.tid("chr19").unwrap();
        let chr19_len = header.target_len(chr19_tid).unwrap();

        // Test start position beyond chromosome length
        let invalid_start = chr19_len + 100;
        let region_invalid_start: RegionString = format!("chr19:{invalid_start}").parse().unwrap();
        let result = get_selected_region(&region_invalid_start, header);
        assert!(result.is_err());

        // Test end position beyond chromosome length
        let invalid_end = chr19_len + 100;
        let region_invalid_end: RegionString = format!("chr19:100-{invalid_end}").parse().unwrap();
        let result = get_selected_region(&region_invalid_end, header);
        assert!(result.is_err());

        Ok(())
    }

    #[test]
    fn segments_sort_regions_into_tid_order() -> Result<()> {
        use crate::utils::regions::CliRegionInput;

        // Given out of tid order on the CLI: `bacteriophage_lambda_CpG` is tid 2,
        // `chr19` is tid 0. The emitted chunks must come out in tid order so the
        // VCF index builder accepts the (monotonically non-decreasing tid) stream.
        let regions: CliRegionInput = "bacteriophage_lambda_CpG chr19".parse()?;
        let params = ReaderParams {
            bam_file: get_test_bam(),
            fasta_file: get_test_fasta(),
            regions: Some(regions),
        };

        let readers = params.readers()?;
        let chunks: Vec<ChunkRegion> = readers.segments(u64::MAX, 0)?.collect();

        let mut contig_order: Vec<&str> = Vec::new();
        for chunk in &chunks {
            if contig_order.last() != Some(&chunk.contig.as_str()) {
                contig_order.push(chunk.contig.as_str());
            }
        }

        assert_eq!(contig_order, ["chr19", "bacteriophage_lambda_CpG"]);

        Ok(())
    }

    #[test]
    fn test_get_full_regions() -> Result<()> {
        let params =
            ReaderParams { bam_file: get_test_bam(), fasta_file: get_test_fasta(), regions: None };

        let readers = params.readers()?;
        let header = readers.bam.header();

        let full_regions = get_full_regions(header);

        // Should have at least one region
        assert!(!full_regions.is_empty());

        // Verify that chromosome names match what's in the BAM header
        for (i, region) in full_regions.iter().enumerate() {
            let target_name = header.target_names().nth(i).unwrap();
            assert_eq!(region.contig, target_name);

            // The contig's first base, 0-based
            assert_eq!(region.start, 0);

            // End should match the chromosome length
            let chr_len = header.targets().nth(i).unwrap().length;
            assert_eq!(region.end, chr_len);
        }

        Ok(())
    }

    /// Mapped from `samtools idxstats tests/data/test.bam` over three leaf
    /// bins of chr19 and the two short contigs' lengths, each shorter than
    /// its one bin.
    #[test]
    fn mapped_reads_per_base_counts_covered_bins_up_to_the_contig_end() -> Result<()> {
        let params =
            ReaderParams { bam_file: get_test_bam(), fasta_file: get_test_fasta(), regions: None };
        let covered = 3 * 16_384 + 2_018 + 48_502;
        assert_eq!(
            params.pileup_readers()?.mapped_reads_per_base(),
            Some(24_943.0 / f64::from(covered))
        );
        Ok(())
    }

    /// A reference with reads but no counts in its index (its pseudo-bin
    /// missing) would otherwise lower the rate by its bases.
    #[test]
    fn a_reference_without_counts_adds_no_bases() {
        use seqair::bam::{MappedCounts, ReferenceStats};
        let reference = |counts| ReferenceStats { counts, covered_leaf_bins: 2, leaf_bin_len: 10 };
        let counted = reference(Some(MappedCounts { mapped: 40, unmapped: 0 }));
        assert_eq!(
            seqair_readers::reads_per_covered_base(
                &[counted, reference(None)],
                [100, 100].into_iter()
            ),
            Some(2.0)
        );
        assert_eq!(
            seqair_readers::reads_per_covered_base(&[reference(None)], [100].into_iter()),
            None
        );
    }

    mod seqair_fasta_filtering {
        use super::*;

        #[test]
        fn segments_skip_bam_contig_absent_from_fasta() -> Result<()> {
            // FASTA omits `bacteriophage_lambda_CpG`, which the BAM header carries.
            let (_dir, fasta) = fasta_with_contigs(&["chr19", "2kb_3_Unmodified"]);
            let params =
                ReaderParams { bam_file: get_test_bam(), fasta_file: fasta, regions: None };

            let readers = params.pileup_readers()?;
            let chunks: Vec<ChunkRegion> = readers.segments(u64::MAX, 0)?.collect();

            let contigs: std::collections::HashSet<&str> =
                chunks.iter().map(|c| c.contig.as_str()).collect();
            assert!(contigs.contains("chr19"));
            assert!(contigs.contains("2kb_3_Unmodified"));
            assert!(
                !contigs.contains("bacteriophage_lambda_CpG"),
                "contig absent from the FASTA must be skipped, got {contigs:?}"
            );
            Ok(())
        }

        #[test]
        fn segments_bail_when_no_bam_contig_in_fasta() -> Result<()> {
            // FASTA shares no contig names with the BAM header (wholesale mismatch).
            let (_dir, fasta) = fasta_with_contigs(&["unrelated_contig"]);
            let params =
                ReaderParams { bam_file: get_test_bam(), fasta_file: fasta, regions: None };

            let readers = params.pileup_readers()?;
            let result = readers.segments(u64::MAX, 0).map(Iterator::count);
            assert!(result.is_err(), "expected an error when no BAM contig is in the FASTA");
            Ok(())
        }

        #[test]
        fn segments_explicit_region_absent_from_fasta_errors() -> Result<()> {
            use crate::utils::regions::CliRegionInput;

            let (_dir, fasta) = fasta_with_contigs(&["chr19"]);
            // The contig exists in the BAM header but not in this FASTA: an
            // explicitly requested region must stay a hard error.
            let regions: CliRegionInput = "bacteriophage_lambda_CpG".parse()?;
            let params = ReaderParams {
                bam_file: get_test_bam(),
                fasta_file: fasta,
                regions: Some(regions),
            };

            let readers = params.pileup_readers()?;
            let result = readers.segments(u64::MAX, 0).map(Iterator::count);
            assert!(result.is_err(), "explicit region absent from FASTA must be a hard error");
            Ok(())
        }
    }
}
