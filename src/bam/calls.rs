//! The calls `bam` reads: a tabix-indexed BED, or an indexed VCF/BCF.
//!
//! Both say which positions are CpGs. Only a VCF carries phase (`GT` `0|1`,
//! `PS`): the BED has one row per CpG and no row for a variant elsewhere, so
//! reads get haplotype tags ([`super::haplotag`]) from a VCF alone.
//!
//! A VCF record's call is that of the BED row `convert` makes of it
//! ([`CpgRow::from_vcf`]), so a VCF and its BED give the same calls.

use super::haplotag::{INDEL_FLANK, PhasedSite};
use crate::{
    bed::{
        rastair1::{CpgRow, VcfKeys as BedRowKeys, VcfRecord},
        reader::{RastairBedReader, RastairCall, calls_by_pos},
    },
    io::{formats::FromFileExtension as _, vcf_writer::VcfFormat},
    sequence::Region,
    utils::{
        file_helpers::{FastaReader, open_fasta},
        logging::ThisIsABug as _,
    },
};
use color_eyre::{
    Section as _,
    eyre::{Context as _, OptionExt as _, Result, eyre},
};
use rustc_hash::FxHashMap;
use seqair::vcf::{
    Allele, FormatGt, FormatInt, Keys, Match, OnlySample, Reader, Site, VcfFile, VcfReadError,
};
use seqair_types::Pos0;
use std::path::Path;
use tracing::debug;

/// What the calls file says about one stretch of a contig.
#[derive(Debug, Default)]
pub(super) struct Calls {
    /// By 0-based position.
    pub by_pos: FxHashMap<u32, RastairCall>,
    /// Sorted by position; empty for a BED.
    pub phased: Vec<PhasedSite>,
}

pub(super) enum CallsReader {
    Bed(Box<RastairBedReader>),
    Vcf(Box<VcfCalls>),
}

impl CallsReader {
    /// Whether the calls at `path` can carry phase, and reads so get
    /// haplotype tags: a VCF or BCF, by its name.
    pub(super) fn has_phase(path: &Path) -> bool {
        Self::vcf_format(path).is_some()
    }

    fn vcf_format(path: &Path) -> Option<VcfFormat> {
        path.file_name().and_then(|name| name.to_str()).and_then(VcfFormat::from_file_extension)
    }

    pub(super) fn open(path: &Path, fasta: &Path) -> Result<Self> {
        match Self::vcf_format(path) {
            None => RastairBedReader::new(path).map(|reader| Self::Bed(Box::new(reader))),
            Some(VcfFormat::Vcf) => Err(eyre!(
                "Calls in an uncompressed VCF cannot be read by region: `{}`",
                path.display()
            ))
            .with_suggestion(|| {
                format!(
                    "Compress and index it with:\n\
                     \n\
                     bgzip {path}\n\
                     bcftools index {path}.gz",
                    path = path.display()
                )
            }),
            Some(VcfFormat::VcfCompressed | VcfFormat::Bcf) => {
                let file = VcfFile::open(path)
                    .wrap_err_with(|| format!("Failed to open VCF `{}`", path.display()))?;
                if !file.has_index() {
                    return Err(eyre!("The calls VCF `{}` has no index", path.display()))
                        .with_suggestion(|| {
                            format!(
                                "`call` writes a `.csi` index next to a compressed VCF or BCF; \
                                 you can create one with:\n\
                                 \n\
                                 bcftools index {}",
                                path.display()
                            )
                        });
                }
                let keys = file
                    .reader::<VcfRecord>()
                    .open()
                    .map_err(color_eyre::Report::from)
                    .and_then(|reader| VcfKeys::of(&reader.keys()))
                    .wrap_err_with(|| {
                        format!("Failed to read the header of `{}`", path.display())
                    })?;
                let fasta = open_fasta(fasta)?;
                Ok(Self::Vcf(Box::new(VcfCalls { file, keys, reader: None, fasta })))
            }
        }
    }

    /// The calls in `region` and a base to either side, where the row of a
    /// partner of a CpG in it is ([`calls_by_pos`]). `contig_len` bounds the
    /// reference an indel's haplotypes are spelled with.
    pub(super) fn query(&mut self, region: &Region, contig_len: u64) -> Result<Calls> {
        let region = Region {
            contig: region.contig.clone(),
            start: region.start.saturating_sub(1),
            end: region.end.saturating_add(1).min(contig_len),
        };
        let Calls { by_pos, phased } = match self {
            Self::Bed(reader) => {
                let region = region
                    .clone()
                    .try_into()
                    .wrap_err("Failed to convert region representation")
                    .this_is_a_bug()?;
                let by_pos = reader
                    .query(&region)
                    .wrap_err("failed to query calls file")?
                    .into_iter()
                    .map(|call| (call.pos, call.call))
                    .collect();
                Calls { by_pos, phased: Vec::new() }
            }
            Self::Vcf(calls) => calls.query(&region, contig_len)?,
        };
        Ok(Calls { by_pos: calls_by_pos(by_pos), phased })
    }
}

/// The fields `bam` reads, where the header declares them.
struct VcfKeys {
    /// Those of the BED row `convert` makes of a record, which is its call.
    row: BedRowKeys,
    genotype: Option<FormatGt>,
    phase_set: Option<FormatInt>,
}

impl VcfKeys {
    fn of(keys: &Keys<'_>) -> Result<Self> {
        Ok(Self {
            row: BedRowKeys::of(keys)?,
            genotype: keys.format_key_opt("GT")?,
            phase_set: keys.format_key_opt("PS")?,
        })
    }
}

/// An indexed VCF or BCF of calls.
pub(super) struct VcfCalls {
    file: VcfFile,
    keys: VcfKeys,
    /// Opened by the first query, and pointed at each later one: that keeps
    /// its file handle and the blocks it has inflated.
    reader: Option<Reader<VcfRecord>>,
    /// An indel's haplotypes are spelled into the reference after it.
    fasta: FastaReader,
}

impl VcfCalls {
    fn query(&mut self, region: &Region, contig_len: u64) -> Result<Calls> {
        let mut calls = Calls::default();
        let pos = |at: u64| u32::try_from(at).ok().and_then(Pos0::new);
        let (Some(start), Some(end)) = (pos(region.start), pos(region.end)) else {
            return Ok(calls);
        };
        if start >= end {
            return Ok(calls);
        }
        let span = seqair::vcf::Region::new(region.contig.as_str(), start..end)
            .wrap_err_with(|| format!("Failed to name `{region}` to the VCF"))?;
        let queried = match &mut self.reader {
            Some(reader) => reader.requery(span),
            // Only the records starting in the region: one that starts
            // before it belongs to the query before.
            None => self
                .file
                .reader::<VcfRecord>()
                .matching(Match::StartsIn)
                .query(span)
                .map(|reader| self.reader = Some(reader)),
        };
        match queried {
            Ok(()) => {}
            Err(VcfReadError::UnknownContig { .. }) => {
                debug!(contig = %region.contig, "Contig not in the calls VCF");
                return Ok(calls);
            }
            Err(error) => {
                return Err(error).wrap_err_with(|| format!("Failed to fetch `{region}` from VCF"));
            }
        }
        let reader = self.reader.as_mut().ok_or_eyre("no VCF reader").this_is_a_bug()?;

        while let Some(record) = reader.next_record().wrap_err("Failed to read record from VCF")? {
            let (locus, site, _, sample) = record;
            let Some(pos) = locus.start().pos0().map(Pos0::as_u32) else { continue };

            // A position's first record with a BED row is its call; under
            // `--all` rejected alts follow it.
            if !calls.by_pos.contains_key(&pos)
                && let Some(row) = CpgRow::from_vcf(&self.keys.row, record)
                    .wrap_err_with(|| format!("Failed to read the CpG call at {locus}"))?
            {
                calls.by_pos.insert(pos, RastairCall::new(&row));
            }

            let fasta = &mut self.fasta;
            let reference_after = |start: u64| -> Result<Vec<u8>> {
                let stop = start.saturating_add(INDEL_FLANK).min(contig_len);
                fasta.fetch_seq(&region.contig, start, stop)
            };
            if let Some(site) = phased_site(&self.keys, pos, site, sample, reference_after)
                .wrap_err_with(|| format!("Failed to read the phased genotype at {locus}"))?
            {
                calls.phased.push(site);
            }
        }
        Ok(calls)
    }
}

/// The bases of allele `index` of a record, if it is spelled in bases.
fn bases_of(site: &Site, index: u16) -> Option<&[u8]> {
    match site.alleles().get(index)? {
        Allele::Bases(bases) => Some(bases),
        _ => None,
    }
}

/// The sample's two alleles, in `GT` order, and whether they are phased;
/// `None` unless it is diploid with both alleles called.
fn diploid(keys: &VcfKeys, sample: &OnlySample) -> Result<Option<([u16; 2], bool)>> {
    let Some(key) = &keys.genotype else { return Ok(None) };
    let Some(genotype) = sample.get(key)? else { return Ok(None) };
    let mut alleles = genotype.alleles().map(|allele| allele.allele);
    let (Some(Some(first)), Some(Some(second)), None) =
        (alleles.next(), alleles.next(), alleles.next())
    else {
        return Ok(None);
    };
    Ok(Some(([first, second], genotype.is_phased())))
}

/// The phased site a VCF record is, if its sample is a phased heterozygote
/// with a `PS` and alleles spelled in bases.
fn phased_site(
    keys: &VcfKeys,
    pos: u32,
    site: &Site,
    sample: &OnlySample,
    reference_after: impl FnOnce(u64) -> Result<Vec<u8>>,
) -> Result<Option<PhasedSite>> {
    let Some(([first, second], true)) = diploid(keys, sample)? else { return Ok(None) };
    if first == second {
        return Ok(None);
    }
    let Some(set) = keys.phase_set.as_ref().map(|key| sample.get(key)).transpose()?.flatten()
    else {
        return Ok(None);
    };
    let (Some(first), Some(second)) = (bases_of(site, first), bases_of(site, second)) else {
        return Ok(None);
    };
    PhasedSite::new(pos, set, site.alleles().reference(), [first, second], reference_after)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        bam::haplotag::SiteAlleles,
        bed::reader::{ConvertedReads, CpgCall},
    };
    use seqair_types::Base::{self, A, C, G};

    /// A read whose last aligned base is a CpG's `C` (its `G` soft-clipped)
    /// spans only the `C`, but the `G`'s row still settles the `C`'s side: a
    /// `C/T` beside an `A/G` is not shared.
    #[test]
    fn a_query_reads_the_partner_row_past_its_end() -> Result<()> {
        use std::io::Write as _;
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("calls.bed.gz");
        let level = bgzf::CompressionLevel::try_from(6).map_err(|e| eyre!("{e}"))?;
        let mut bed = bgzf::Writer::new(std::fs::File::create(&path)?, level);
        writeln!(bed, "chr1\t100\t101\t.\t0.40\t+\t6\t4\t10\t0\t20\tC/T\t40\t40\tREF")?;
        writeln!(bed, "chr1\t101\t102\t.\t0.40\t-\t6\t4\t10\t0\t20\tA/G\t40\t40\tREF")?;
        bed.finish().map_err(|e| eyre!("{e}"))?;
        let tabix = std::process::Command::new("tabix").args(["-p", "bed"]).arg(&path).output()?;
        color_eyre::eyre::ensure!(tabix.status.success(), "tabix failed");

        let mut calls = CallsReader::open(&path, Path::new("unused.fa"))?;
        let region = Region { contig: "chr1".into(), start: 90, end: 101 };
        let calls = calls.query(&region, 1_000)?;
        let Some(RastairCall::Cpg(c)) = calls.by_pos.get(&100) else {
            color_eyre::eyre::bail!("no CpG at 100: {:?}", calls.by_pos)
        };
        assert_eq!(c.converted, ConvertedReads::Methylated);
        Ok(())
    }

    /// What `read` makes of each VCF data line (columns separated by
    /// spaces), with the record's 0-based position.
    fn read_lines<T>(
        lines: &[&str],
        mut read: impl FnMut(&VcfKeys, u32, &VcfRecord) -> Result<T>,
    ) -> Result<Vec<T>> {
        let mut vcf = String::from(
            "##fileformat=VCFv4.2\n\
             ##contig=<ID=chr1,length=1000>\n\
             ##FILTER=<ID=low_ml_score,Description=\"Rejected\">\n\
             ##INFO=<ID=CPG,Number=0,Type=Flag,Description=\"Reference CpG\">\n\
             ##INFO=<ID=CPGnovo,Number=0,Type=Flag,Description=\"De-novo CpG\">\n\
             ##INFO=<ID=CPGlost,Number=0,Type=Flag,Description=\"Lost CpG\">\n\
             ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
             ##INFO=<ID=M5mC_Strands,Number=4,Type=Integer,Description=\"Strand counts\">\n\
             ##FORMAT=<ID=DPM5mC,Number=.,Type=Integer,Description=\"CpG depth\">\n\
             ##FORMAT=<ID=ADM5mC,Number=.,Type=Integer,Description=\"CpG modified\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n\
             ##FORMAT=<ID=M5mC,Number=.,Type=Float,Description=\"Beta\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n",
        );
        for line in lines {
            vcf.push_str(&line.replace(' ', "\t"));
            vcf.push('\n');
        }
        let file = VcfFile::from_bytes(vcf.into_bytes(), None)?;
        let mut reader = file.reader::<VcfRecord>().open()?;
        let keys = VcfKeys::of(&reader.keys())?;
        let mut read_records = Vec::new();
        while let Some(record) = reader.next_record()? {
            let pos = record.0.start().pos0().ok_or_eyre("a record before base 1")?.as_u32();
            read_records.push(read(&keys, pos, record)?);
        }
        Ok(read_records)
    }

    #[test]
    fn a_record_is_a_cpg_by_its_flags_and_genotype() -> Result<()> {
        let calls = read_lines(
            &[
                "chr1 10 . C . . PASS CPG GT:M5mC 0/0:0.9",
                "chr1 20 . C T . PASS CPG GT:M5mC 0/1:0.2",
                // Neither allele keeps the reference CpG.
                "chr1 30 . C T . PASS CPG GT:M5mC 1/1:0",
                // The alt that removes the reference CpG makes a de-novo one
                // (`CGG` to `CCG`): still a CpG position.
                "chr1 40 . G C . PASS CPG;CPGnovo GT:M5mC 1/1:.,0.9",
                "chr1 50 . T C . PASS CPGnovo GT:M5mC 0/1:0.8",
                // A rejected alt makes no CpG.
                "chr1 60 . T C . low_ml_score CPGnovo GT:M5mC 0/0:.",
                "chr1 70 . A G . PASS . GT 0/1",
                // No read, no genotype: nothing says the CpG is lost.
                "chr1 80 . G . . PASS CPG GT:M5mC ./.:.",
                // An indel record at a CpG's position is not the CpG's record.
                "chr1 90 . CG C . PASS . GT 0/1",
            ],
            |keys, _, record| {
                Ok(CpgRow::from_vcf(&keys.row, record)?.map(|row| RastairCall::new(&row)))
            },
        )?;
        let calls: Vec<String> = calls
            .iter()
            .map(|call| match call {
                Some(RastairCall::Cpg(CpgCall { side, origin, converted, .. })) => {
                    format!("{side:?} {origin:?} {converted:?}")
                }
                other => format!("{other:?}"),
            })
            .collect();
        let cpg =
            |side: &str, origin: &str, converted: &str| format!("{side} {origin} {converted}");
        let shared = |beta: u16| format!("Shared {{ beta: BetaHundredths({beta}) }}");
        assert_eq!(
            calls,
            [
                cpg("C", "Original", "Methylated"),
                cpg("C", "Original", &shared(20)),
                "Some(Lost)".into(),
                cpg("C", "Original", "Methylated"),
                // The reference `T` reads as a converted `C`.
                cpg("C", "DeNovo", &shared(80)),
                "None".into(),
                "None".into(),
                cpg("G", "Original", "Methylated"),
                "None".into(),
            ]
        );
        Ok(())
    }

    /// `bam` reads a VCF record as the BED row `convert` makes of it: for any
    /// record, the call from the VCF is the call from that row's line.
    #[hegel::test]
    fn a_vcf_and_its_bed_give_the_same_call(tc: hegel::TestCase) {
        use crate::bed::{
            BedRecord as _,
            rastair1::{BedCounts, BedRecordsFilterParams, Rastair1BedFormat},
            reader::SimpleRastairBedRecord,
        };
        use hegel::generators as gs;

        let bases = ["A", "C", "G", "T"];
        let reference = tc.draw(gs::sampled_from(bases.as_slice()));
        let alts: Vec<&str> = bases.iter().copied().filter(|base| *base != reference).collect();
        let alt = tc.draw(gs::sampled_from(alts.as_slice()));
        let flags = [("CPG", tc.draw(gs::booleans())), ("CPGnovo", tc.draw(gs::booleans()))];
        let lost = tc.draw(gs::booleans());
        let flags: Vec<&str> = flags
            .into_iter()
            .chain([("CPGlost", lost)])
            .filter_map(|(flag, set)| set.then_some(flag))
            .collect();
        let filter = tc.draw(gs::sampled_from(["PASS", "low_ml_score"].as_slice()));
        let genotype = tc.draw(gs::sampled_from(["0/0", "0/1", "1/1", "./."].as_slice()));
        let slots = tc.draw(gs::integers::<usize>().min_value(1).max_value(2));
        let betas: Vec<String> = (0..slots)
            .map(|_| match tc.draw(gs::optional(gs::integers::<u16>().max_value(1000))) {
                Some(thousandths) => format!("{}", f32::from(thousandths) / 1000.),
                None => ".".into(),
            })
            .collect();
        let reads = tc.draw(gs::integers::<u32>().min_value(1).max_value(50));
        let counts = vec![reads.to_string(); slots].join(",");
        let info = if flags.is_empty() { String::from(".") } else { flags.join(";") };
        let line = format!(
            "chr1 10 . {reference} {alt} . {filter} {info};DP={reads};M5mC_Strands=0,{reads},0,0 \
             GT:M5mC:DPM5mC:ADM5mC {genotype}:{}:{counts}:{counts}",
            betas.join(",")
        );

        let calls = read_lines(&[&line], |keys, _, record| {
            let from_vcf = CpgRow::from_vcf(&keys.row, record)?.map(|row| RastairCall::new(&row));
            let params = BedRecordsFilterParams { include_empty: true };
            let from_bed = Rastair1BedFormat::from_vcf(&keys.row, record, &params, BedCounts::Raw)?
                .map(|bed| -> Result<RastairCall> {
                    let mut text = Vec::new();
                    bed.write(&mut text)?;
                    let text = String::from_utf8(text)?;
                    Ok(SimpleRastairBedRecord::from_bed_line(text.trim_end())?.call)
                })
                .transpose()?;
            Ok((from_vcf, from_bed))
        })
        .expect("a valid record");
        for (from_vcf, from_bed) in calls {
            assert_eq!(from_vcf, from_bed, "{line}");
        }
    }

    /// The phased sites of VCF data lines, where the reference from any
    /// position on is `flank`.
    fn sites_of(lines: &[&str], flank: &[u8]) -> Result<Vec<Option<PhasedSite>>> {
        read_lines(lines, |keys, pos, (_, site, _, sample)| {
            phased_site(keys, pos, site, sample, |_| Ok(flank.to_vec()))
        })
    }

    fn snv(pos: u32, set: i32, alleles: [Base; 2]) -> Option<PhasedSite> {
        Some(PhasedSite { pos, set, alleles: SiteAlleles::Snv(alleles) })
    }

    #[test]
    fn a_phased_het_with_a_phase_set_is_a_site() -> Result<()> {
        let sites = sites_of(
            &[
                "chr1 10 . A G . PASS . GT:PS 0|1:10",
                "chr1 20 . A G . PASS . GT:PS 1|0:10",
                "chr1 30 . A C,G . PASS . GT:PS 2|1:10",
                "chr1 40 . A G . PASS . GT:PS 0/1:.",
                "chr1 50 . A G . PASS . GT:PS 1|1:10",
                "chr1 60 . A G . PASS . GT:PS 0|1:.",
                "chr1 70 . A G . PASS . GT 0|1",
                "chr1 80 . A * . PASS . GT:PS 0|1:10",
                "chr1 90 . A . . PASS . GT:PS 0/0:.",
                "chr1 95 . A G . PASS . GT:PS .|1:10",
            ],
            b"",
        )?;
        assert_eq!(
            sites,
            [
                snv(9, 10, [A, G]),
                snv(19, 10, [G, A]),
                snv(29, 10, [G, C]),
                None,
                None,
                None,
                None,
                None,
                None,
                None,
            ]
        );
        Ok(())
    }

    /// An indel site's haplotypes are spelled past the anchor: the allele's
    /// own bases, then the reference after `REF`.
    #[test]
    fn an_indel_site_spells_both_haplotypes_into_the_reference() -> Result<()> {
        let sites = sites_of(
            &[
                "chr1 10 . A ATT . PASS . GT:PS 0|1:10",
                "chr1 20 . ACC A . PASS . GT:PS 1|0:10",
                "chr1 30 . ACC A,AGGCC . PASS . GT:PS 1|2:10",
                "chr1 40 . AC GT . PASS . GT:PS 0|1:10",
            ],
            b"gact",
        )?;
        let indel = |pos, haplotypes: [&[u8]; 2]| {
            Some(PhasedSite {
                pos,
                set: 10,
                alleles: SiteAlleles::Indel(haplotypes.map(<[u8]>::to_vec)),
            })
        };
        assert_eq!(
            sites,
            [
                indel(9, [b"GACT", b"TTGACT"]),
                indel(19, [b"GACT", b"CCGACT"]),
                indel(29, [b"GACT", b"GGCCGACT"]),
                // No shared anchor base to compare from.
                None,
            ]
        );
        Ok(())
    }
}
