use crate::{
    bed::rastair1::{CpgRow, GenotypeString, beta_column},
    vcf::{CpgOrigin, CpgRead, CpgSide},
};
use color_eyre::{
    Result, Section as _,
    eyre::{Context as _, ContextCompat as _, bail},
};
use noodles::{core::Region, tabix};
use rustc_hash::FxHashMap;
use seqair_types::{Base, Probability, SmallVec, SmolStr, Strand};
use std::{fs::File, path::Path};
use tracing::{instrument, warn};

type TabixReader = noodles::csi::io::IndexedReader<
    noodles::bgzf::io::Reader<File>,
    noodles::csi::binning_index::Index<Vec<noodles::bgzf::VirtualPosition>>,
>;

pub struct RastairBedReader {
    reader: TabixReader,
}

impl RastairBedReader {
    #[instrument(level = "debug", skip_all)]
    pub fn new(bed_path: &Path) -> Result<Self> {
        let reader = tabix::io::indexed_reader::Builder::default()
            .build_from_path(bed_path)
            .wrap_err("Failed to open tabix file");

        let reader = if "-" == bed_path.to_string_lossy() {
            reader.note("Rastair can only read calls from local .bed.gz files as it also needs to load the tabix index")?
        } else if bed_path.ends_with("gz") {
            reader.with_suggestion(|| {
                let path = bed_path.display();
                format!(
                    "You can create a tabix index with:\n\
                     \n\
                     tabix {path}"
                )
            })?
        } else {
            reader.with_suggestion(|| {
                let path = bed_path.display();
                format!(
                    "You can compress and index the calls file with:\n\
                     \n\
                     bgzip {path}\n\
                     tabix {path}.gz"
                )
            })?
        };

        // Warn if the tabix index is older than the BED file
        let tbi_path = {
            let mut p = bed_path.as_os_str().to_owned();
            p.push(".tbi");
            std::path::PathBuf::from(p)
        };
        if let (Ok(bed_meta), Ok(tbi_meta)) =
            (std::fs::metadata(bed_path), std::fs::metadata(&tbi_path))
            && let (Ok(bed_modified), Ok(tbi_modified)) = (bed_meta.modified(), tbi_meta.modified())
            && bed_modified > tbi_modified
        {
            let path = bed_path.display();
            warn!(
                "Tabix index for {path} appears to be older than the BED file. \
                         This can cause query errors. Regenerate it with: tabix {path}"
            );
        }

        Ok(RastairBedReader { reader })
    }

    #[instrument(level = "debug", skip(self))]
    pub fn query(&mut self, region: &Region) -> Result<Vec<SimpleRastairBedRecord>> {
        let query = match self.reader.query(region) {
            Ok(query) => query,
            Err(e) if e.kind() == std::io::ErrorKind::InvalidInput => {
                // Region's chromosome not in the tabix index — no calls for this region
                return Ok(Vec::new());
            }
            Err(e) => return Err(e).wrap_err("Failed to query tabix file"),
        };
        // A line that does not parse means a wrong or damaged calls file (e.g. a VCF);
        // skipping it would silently drop the calls.
        query
            .map(|result| {
                let record = result.wrap_err("Failed to read record from tabix file")?;
                let line: &str = record.as_ref();
                SimpleRastairBedRecord::from_bed_line(line)
                    .wrap_err_with(|| format!("Failed to parse rastair BED record `{line}`"))
                    .suggestion(
                        "This is not the BED written by `rastair call`. Only `bam` reads a VCF or BCF, and by its name: `.vcf.gz` or `.bcf`",
                    )
            })
            .collect()
    }
}

#[derive(Debug, Clone)]
#[expect(unused, reason = "for completeness")]
pub struct SimpleRastairBedRecord {
    pub chrom: SmolStr,
    pub pos: u32,
    pub call: RastairCall,
}

#[derive(Debug, Clone)]
#[allow(unused, reason = "we list all fields for clarity")]
struct RefRastairBedRecord<'src> {
    chr: &'src str,
    start: &'src str,
    end: &'src str,
    name: &'src str,
    beta: &'src str,
    strand: &'src str,
    unmod: &'src str,
    r#mod: &'src str,
    no_snp: &'src str,
    snp: &'src str,
    coverage: &'src str,
    genotype: &'src str,
    genotype_likelihood: &'src str,
    genotype_confidence: &'src str,
    de_novo: &'src str,
}

/// What the calls say about one position.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RastairCall {
    /// A CpG on at least one chromosome.
    Cpg(CpgCall),
    /// No chromosome has a CpG here: a reference CpG the sample's variants
    /// lose.
    Lost,
}

/// A CpG a position takes part in, as one BED row describes it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CpgCall {
    /// The side the row's β is read on, by its strand column.
    pub side: CpgSide,
    pub origin: CpgOrigin,
    /// The genotype's bases.
    pub alleles: [Base; 2],
    pub converted: ConvertedReads,
}

/// Whose a converted read beside the partner is ([`RastairCall::read`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConvertedReads {
    /// The CpG's, methylated.
    Methylated,
    /// A het allele is the side's converted base (`C/T` on a `+` row, `A/G`
    /// on a `-` row; a de-novo CpG's reference counts), so its chromosome's
    /// reads beside the partner look methylated too. The caller takes half
    /// the side's reads to be that allele's (`methylation::adjusted_beta`):
    /// with `m` converted and `u` unconverted reads, `β = (m − u)/(m + u)`,
    /// so a converted read is the CpG's with probability `β/(1 + β)`, which
    /// makes `m·β/(1 + β) = m − (m + u)/2` of them, the caller's methylated
    /// count. Which ones is drawn per read ([`drawn`]). A CpG no read shows
    /// has β 0. A het the partner's position shares is not
    /// ([`settle_partners`]).
    Shared { beta: BetaHundredths },
}

/// β at the precision the BED writes it ([`beta_column`]), so that a BED and
/// the VCF it was made from read alike.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct BetaHundredths(u16);

impl BetaHundredths {
    pub fn of(beta: Probability) -> Self {
        let column = beta_column(beta);
        let digits = column.bytes().filter(u8::is_ascii_digit);
        Self(digits.fold(0, |hundredths, digit| hundredths * 10 + u16::from(digit - b'0')))
    }
}

impl RastairCall {
    pub fn new(row: &CpgRow) -> Self {
        let GenotypeString(first, second) = row.genotype;
        let alleles = [first, second];
        // The strand column names the side β is read on (`+` the C, `-` the
        // G), and is `.` where no chromosome has a CpG here. β is 0 both at
        // an unmethylated CpG and at one both chromosomes lose, so the
        // genotype tells them apart too: a CpG is lost where no allele is its
        // base.
        let side = row
            .strand
            .map(CpgSide::converted_on)
            .filter(|side| alleles.contains(&side.unmod_base()));
        let Some(side) = side else { return Self::Lost };
        let converted = if first != second && alleles.contains(&side.mod_base()) {
            let beta = row.beta.map_or(BetaHundredths(0), BetaHundredths::of);
            ConvertedReads::Shared { beta }
        } else {
            ConvertedReads::Methylated
        };
        let origin = if row.de_novo { CpgOrigin::DeNovo } else { CpgOrigin::Original };
        Self::Cpg(CpgCall { side, origin, alleles, converted })
    }

    /// A reference CpG on `side` that no row describes.
    pub(crate) fn reference(side: CpgSide) -> Self {
        Self::Cpg(CpgCall {
            side,
            origin: CpgOrigin::Original,
            alleles: [side.unmod_base(); 2],
            converted: ConvertedReads::Methylated,
        })
    }

    /// A lost CpG is a reference CpG: only a reference CpG can be lost.
    pub(crate) fn origin(&self) -> CpgOrigin {
        match self {
            Self::Cpg(cpg) => cpg.origin,
            Self::Lost => CpgOrigin::Original,
        }
    }

    /// What the read named `name`, on `strand`, shows of this call at `qpos`
    /// of its stored `seq`, the reference's `pos` ([`CpgSide::read`]); `None`
    /// where it cannot tell, or is not on the strand converting the CpG's
    /// side. A lost CpG's reads are all of chromosomes without it.
    pub(crate) fn read(
        &self,
        strand: Strand,
        seq: &[u8],
        qpos: usize,
        name: &[u8],
        pos: u32,
    ) -> Option<CpgRead> {
        let side = match self {
            Self::Cpg(cpg) => cpg.side,
            Self::Lost => CpgSide::converted_on(strand),
        };
        if side.strand() != strand {
            return None;
        }
        let read = side.read(Base::from(*seq.get(qpos)?), side.beside_in(seq, qpos))?;
        Some(match (self, read) {
            (Self::Lost, _) => CpgRead::OtherAllele,
            (
                Self::Cpg(CpgCall { converted: ConvertedReads::Shared { beta }, .. }),
                CpgRead::Methylated,
            ) if !drawn(name, pos, *beta) => CpgRead::OtherAllele,
            (Self::Cpg(_), read) => read,
        })
    }
}

/// The calls at their positions, the first of a position's, with
/// [`settle_partners`] applied. `calls` must reach a base past the reads they
/// are for, where a partner's row may be.
pub(crate) fn calls_by_pos(
    calls: impl IntoIterator<Item = (u32, RastairCall)>,
) -> FxHashMap<u32, RastairCall> {
    let mut by_pos = FxHashMap::default();
    for (pos, call) in calls {
        by_pos.entry(pos).or_insert(call);
    }
    settle_partners(&mut by_pos);
    by_pos
}

/// A shared side is not where the partner's position is a het with the
/// partner base as one allele: there the chromosome with the converted base
/// has another base beside it (a `C/T` beside a `G/A` the caller writes as a
/// CpG pairs `CG` and `TA`; paired `CA` and `TG`, it would be lost), so its
/// reads do not look methylated, as the caller finds
/// (`PileupMetrics::unconfounded`).
// shortcut: a partner an insertion makes has no row here, so its side stays
// shared; settle it once a row records such a partner.
fn settle_partners(calls: &mut FxHashMap<u32, RastairCall>) {
    let unshared: SmallVec<u32, 4> = calls
        .iter()
        .filter_map(|(&pos, call)| {
            let RastairCall::Cpg(cpg @ CpgCall { converted: ConvertedReads::Shared { .. }, .. }) =
                call
            else {
                return None;
            };
            let partner_pos = match cpg.side {
                CpgSide::C => pos.checked_add(1)?,
                CpgSide::G => pos.checked_sub(1)?,
            };
            let Some(RastairCall::Cpg(CpgCall { alleles: [first, second], .. })) =
                calls.get(&partner_pos)
            else {
                return None;
            };
            let partner = cpg.side.adjacent_base();
            (first != second && (*first == partner || *second == partner)).then_some(pos)
        })
        .collect();
    for pos in unshared {
        if let Some(RastairCall::Cpg(cpg)) = calls.get_mut(&pos) {
            cpg.converted = ConvertedReads::Methylated;
        }
    }
}

/// Whether the converted read named `name` at a shared side at `pos` is the
/// CpG's: with probability `β/(1 + β)` ([`ConvertedReads::Shared`]), the
/// same for a read's mates and on every run, whatever the threads or
/// batches. FNV-1a, whose output is fixed (unlike std's and Fx's hashers),
/// then the splitmix64 finaliser, as FNV's low bits mix poorly.
pub(crate) fn drawn(name: &[u8], pos: u32, BetaHundredths(beta): BetaHundredths) -> bool {
    let mut hash = 0xcbf2_9ce4_8422_2325_u64;
    for &byte in name.iter().chain(&pos.to_le_bytes()) {
        hash = (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3);
    }
    hash ^= hash >> 30;
    hash = hash.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    hash ^= hash >> 27;
    hash = hash.wrapping_mul(0x94d0_49bb_1331_11eb);
    hash ^= hash >> 31;
    // `hash / 2⁶⁴ < β/(1 + β)`, in hundredths.
    let beta = u128::from(beta);
    u128::from(hash) * (100 + beta) < beta << 64
}

impl SimpleRastairBedRecord {
    pub(crate) fn from_bed_line(record: &str) -> Result<SimpleRastairBedRecord> {
        let mut columns = record.split('\t');
        let rec = RefRastairBedRecord {
            chr: columns.next().wrap_err("Missing chr column")?,
            start: columns.next().wrap_err("Missing start column")?,
            end: columns.next().wrap_err("Missing end column")?,
            name: columns.next().wrap_err("Missing name column")?,
            beta: columns.next().wrap_err("Missing beta column")?,
            strand: columns.next().wrap_err("Missing strand column")?,
            unmod: columns.next().wrap_err("Missing unmod column")?,
            r#mod: columns.next().wrap_err("Missing mod column")?,
            no_snp: columns.next().wrap_err("Missing no_snp column")?,
            snp: columns.next().wrap_err("Missing snp column")?,
            coverage: columns.next().wrap_err("Missing coverage column")?,
            genotype: columns.next().wrap_err("Missing genotype column")?,
            genotype_likelihood: columns.next().wrap_err("Missing genotype_likelihood column")?,
            genotype_confidence: columns.next().wrap_err("Missing genotype_confidence column")?,
            de_novo: columns.next().wrap_err("Missing de_novo column")?,
        };

        let genotype = rec.genotype.split('/').collect::<SmallVec<&str, 2>>();
        let [from, to] = genotype.as_ref() else {
            bail!(
                "Failed to parse genotype column, expected format 'N/N' or similar, but got {genotype:?}"
            );
        };
        let genotype = GenotypeString(
            from.parse().wrap_err("Failed to parse from base")?,
            to.parse().wrap_err("Failed to parse to base")?,
        );
        // Empty where no read shows the CpG's methylation.
        let beta = match rec.beta {
            "" => None,
            beta => Some(
                Probability::new(beta.parse().wrap_err("Failed to parse beta value")?)
                    .wrap_err("Beta value out of range")?,
            ),
        };
        let strand = match rec.strand {
            "+" => Some(Strand::OT),
            "-" => Some(Strand::OB),
            "." => None,
            other => bail!("Failed to parse strand column `{other}`"),
        };
        let row = CpgRow { strand, de_novo: rec.de_novo == "NEW", genotype, beta };
        let call = RastairCall::new(&row);

        Ok(SimpleRastairBedRecord {
            chrom: SmolStr::from(rec.chr),
            pos: rec.start.parse().wrap_err("Failed to parse position")?,
            call,
        })
    }
}

#[cfg(test)]
mod tests {
    use insta::assert_debug_snapshot;
    use std::io::Write;

    use super::*;

    /// Creates a small bgzf-compressed BED file with records only on chr19,
    /// runs `tabix` to index it, and returns the path to the .bed.gz file.
    fn create_test_bed_gz(dir: &std::path::Path) -> Result<std::path::PathBuf> {
        let bed_path = dir.join("test.bed.gz");
        let compression_level =
            bgzf::CompressionLevel::try_from(6).map_err(|e| color_eyre::eyre::eyre!("{e}"))?;
        let mut writer =
            bgzf::Writer::new(std::io::BufWriter::new(File::create(&bed_path)?), compression_level);
        writeln!(
            writer,
            "#chr\tstart\tend\tname\tbeta_est\tstrand\tunmod\tmod\tno_snp\tsnp\tcoverage\tgenotype\tgt_p_score\tgt_conf_score\tcpg"
        )?;
        writeln!(
            writer,
            "chr19\t6107663\t6107664\t.\t0.05\t+\t19\t1\t20\t0\t41\tC/C\t99\t60\tNEW"
        )?;
        writeln!(writer, "chr19\t6107750\t6107751\t.\t0.73\t+\t3\t8\t7\t0\t18\tC/C\t99\t21\tREF")?;
        writer.finish().map_err(|e| color_eyre::eyre::eyre!("Failed to finish bgzf: {e}"))?;

        let output = std::process::Command::new("tabix")
            .args(["-p", "bed"])
            .arg(&bed_path)
            .output()
            .wrap_err("Failed to run tabix")?;
        color_eyre::eyre::ensure!(
            output.status.success(),
            "tabix failed: {}",
            String::from_utf8_lossy(&output.stderr)
        );

        Ok(bed_path)
    }

    #[test]
    fn query_missing_chromosome_returns_empty() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let bed_path = create_test_bed_gz(dir.path())?;

        let mut reader = RastairBedReader::new(&bed_path)?;

        // chr19 exists in the file
        let region: Region = "chr19:6107663-6107751".parse()?;
        let records = reader.query(&region)?;
        assert_eq!(records.len(), 2);

        // chrX does NOT exist in the tabix index — should return empty, not error
        let region: Region = "chrX:1-1000".parse()?;
        let records = reader.query(&region)?;
        assert!(records.is_empty());

        Ok(())
    }

    #[test]
    fn query_fails_on_a_line_that_is_not_rastair_bed() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let bed_path = dir.path().join("calls.vcf.gz");
        let compression_level =
            bgzf::CompressionLevel::try_from(6).map_err(|e| color_eyre::eyre::eyre!("{e}"))?;
        let mut writer =
            bgzf::Writer::new(std::io::BufWriter::new(File::create(&bed_path)?), compression_level);
        writeln!(
            writer,
            "chr19\t6107663\t6107664\t.\t0.05\t+\t19\t1\t20\t0\t41\tC/C\t99\t60\tNEW"
        )?;
        writeln!(writer, "chr19\t6107700\t6107701\tC\tT\t50\tPASS\t.")?;
        writer.finish().map_err(|e| color_eyre::eyre::eyre!("Failed to finish bgzf: {e}"))?;
        let output =
            std::process::Command::new("tabix").args(["-p", "bed"]).arg(&bed_path).output()?;
        color_eyre::eyre::ensure!(output.status.success(), "tabix failed");

        let mut reader = RastairBedReader::new(&bed_path)?;
        let region: Region = "chr19:6107600-6107800".parse()?;
        let Err(error) = reader.query(&region) else {
            bail!("a line that is not rastair BED must fail the query");
        };
        assert!(format!("{error:?}").contains("6107700"), "error names the line: {error:?}");
        Ok(())
    }

    #[test]
    fn query_region_with_no_records_returns_empty() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let bed_path = create_test_bed_gz(dir.path())?;

        let mut reader = RastairBedReader::new(&bed_path)?;

        // chr19 exists but this region has no records
        let region: Region = "chr19:1-100".parse()?;
        let records = reader.query(&region)?;
        assert!(records.is_empty());

        Ok(())
    }

    #[test]
    fn parse_rastair_bed_file() -> Result<()> {
        let example_bed = "\
            #chr	start	end	name	beta_est	strand	unmod	mod	no_snp	snp	coverage	genotype	gt_p_score	gt_conf_score	cpg
            chr19	6107663	6107664	.	0.05	+	19	1	20	0	41	C/C	99	60	NEW
            chr19	6107750	6107751	.	0.73	+	3	8	7	0	18	C/C	99	21	REF
            chr19	6107751	6107752	.	0.71	-	2	5	11	0	18	G/G	99	33	REF
            chr19	6107760	6107761	.		.	0	0	3	0	3	C/C	0	0	REF
        ";

        let parsed = example_bed
            .lines()
            .map(|l| l.trim())
            .enumerate()
            .filter(|(_i, x)| !x.is_empty())
            .filter(|(_i, x)| !x.starts_with('#'))
            .map(|(i, l)| {
                SimpleRastairBedRecord::from_bed_line(l)
                    .wrap_err_with(|| format!("Failed to parse line {i}: {l}"))
            })
            .collect::<Result<Vec<_>>>()?;

        assert_debug_snapshot!(parsed, @r#"
        [
            SimpleRastairBedRecord {
                chrom: "chr19",
                pos: 6107663,
                call: Cpg(
                    CpgCall {
                        side: C,
                        origin: DeNovo,
                        alleles: [
                            C,
                            C,
                        ],
                        converted: Methylated,
                    },
                ),
            },
            SimpleRastairBedRecord {
                chrom: "chr19",
                pos: 6107750,
                call: Cpg(
                    CpgCall {
                        side: C,
                        origin: Original,
                        alleles: [
                            C,
                            C,
                        ],
                        converted: Methylated,
                    },
                ),
            },
            SimpleRastairBedRecord {
                chrom: "chr19",
                pos: 6107751,
                call: Cpg(
                    CpgCall {
                        side: G,
                        origin: Original,
                        alleles: [
                            G,
                            G,
                        ],
                        converted: Methylated,
                    },
                ),
            },
            SimpleRastairBedRecord {
                chrom: "chr19",
                pos: 6107760,
                call: Lost,
            },
        ]
        "#);

        Ok(())
    }

    #[test]
    fn the_strand_and_genotype_say_lost_and_shared() -> Result<()> {
        let call = |strand: &str, genotype: &str| -> Result<RastairCall> {
            let line = format!(
                "chr19\t100\t101\t.\t0.25\t{strand}\t20\t0\t18\t0\t38\t{genotype}\t40\t40\tREF"
            );
            Ok(SimpleRastairBedRecord::from_bed_line(&line)?.call)
        };
        let converted = |call: RastairCall| match call {
            RastairCall::Cpg(cpg) => Some(cpg.converted),
            RastairCall::Lost => None,
        };
        let shared = Some(ConvertedReads::Shared { beta: BetaHundredths(25) });
        assert_eq!(converted(call("+", "C/C")?), Some(ConvertedReads::Methylated));
        assert_eq!(converted(call("+", "C/A")?), Some(ConvertedReads::Methylated));
        assert_eq!(converted(call("+", "C/T")?), shared);
        assert_eq!(converted(call("-", "A/G")?), shared);
        assert_eq!(converted(call("+", "T/T")?), None);
        assert_eq!(converted(call("+", "G/G")?), None);
        assert_eq!(converted(call("-", "C/C")?), None);
        // `.`: the caller found a CpG on neither chromosome, whatever the
        // genotype here (a hom `G>A` next door loses a `C/C`'s CpG).
        assert_eq!(converted(call(".", "C/C")?), None);
        assert_eq!(converted(call(".", "T/T")?), None);
        Ok(())
    }

    /// A het at a CpG's position whose partner's position is a het with the
    /// partner base is not shared: the converted base's chromosome has the
    /// other base beside it. Beside a homozygous partner, or none written, it
    /// is.
    #[test]
    fn a_het_partner_unshares_a_side() -> Result<()> {
        let row = |pos: u32, strand: &str, genotype: &str| -> Result<(u32, RastairCall)> {
            let line = format!(
                "chr19\t{pos}\t{}\t.\t0.25\t{strand}\t20\t0\t18\t0\t38\t{genotype}\t40\t40\tREF",
                pos + 1
            );
            Ok((pos, SimpleRastairBedRecord::from_bed_line(&line)?.call))
        };
        let converted = |calls: &FxHashMap<u32, RastairCall>, pos: u32| match calls.get(&pos) {
            Some(RastairCall::Cpg(cpg)) => Some(cpg.converted),
            _ => None,
        };
        let shared = Some(ConvertedReads::Shared { beta: BetaHundredths(25) });
        let methylated = Some(ConvertedReads::Methylated);

        let calls = calls_by_pos([row(100, "+", "C/T")?, row(101, "-", "A/G")?]);
        assert_eq!((converted(&calls, 100), converted(&calls, 101)), (methylated, methylated));
        let calls = calls_by_pos([row(100, "+", "C/T")?, row(101, "-", "G/G")?]);
        assert_eq!((converted(&calls, 100), converted(&calls, 101)), (shared, methylated));
        let calls = calls_by_pos([row(100, "+", "C/C")?, row(101, "-", "A/G")?]);
        assert_eq!((converted(&calls, 100), converted(&calls, 101)), (methylated, shared));
        let calls = calls_by_pos([row(100, "+", "C/T")?]);
        assert_eq!(converted(&calls, 100), shared);
        Ok(())
    }

    /// The draw is fixed: a changed hash would change `bam`'s output.
    #[test]
    fn a_shared_read_is_drawn_the_same_on_every_run() {
        let draws: String = (0..16)
            .map(|pos| if drawn(b"read/1", pos, BetaHundredths(50)) { '1' } else { '0' })
            .collect();
        assert_eq!(draws, "0010110101110110");
    }

    /// β in hundredths is the BED column's value times 100, at most 100:
    /// `drawn` counts on that scale.
    #[hegel::test]
    fn beta_hundredths_are_the_bed_columns(tc: hegel::TestCase) {
        use hegel::generators as gs;
        let beta = tc.draw(gs::floats::<f64>().min_value(0.0).max_value(1.0));
        let beta = Probability::new(beta).expect("in [0, 1]");
        let column: f64 = beta_column(beta).parse().expect("a number");
        let BetaHundredths(hundredths) = BetaHundredths::of(beta);
        assert!(hundredths <= 100);
        assert!((f64::from(hundredths) - column * 100.0).abs() < 1e-6, "{hundredths} vs {column}");
    }

    #[test]
    fn a_shared_read_is_drawn_with_probability_beta_over_one_plus_beta() {
        for (beta, expected) in [(50, 1. / 3.), (100, 0.5), (20, 0.2 / 1.2)] {
            let draws = (0..20_000_u32)
                .filter(|read| drawn(format!("read{read}").as_bytes(), 1000, BetaHundredths(beta)))
                .count();
            let fraction = draws as f64 / 20_000.;
            assert!((fraction - expected).abs() < 0.01, "β {beta}: {fraction} vs {expected}");
        }
    }

    /// A converted read is drawn at a β only if it is at every higher one, so
    /// a higher β never takes a read away; at β 0 none is drawn.
    #[hegel::test]
    fn the_draw_is_nested_in_beta(tc: hegel::TestCase) {
        use hegel::generators as gs;
        let name: Vec<u8> = tc.draw(gs::vecs(gs::integers::<u8>()).max_size(20));
        let pos = tc.draw(gs::integers::<u32>());
        let low = tc.draw(gs::integers::<u16>().max_value(100));
        let high = tc.draw(gs::integers::<u16>().min_value(low).max_value(100));
        assert!(!drawn(&name, pos, BetaHundredths(0)));
        if drawn(&name, pos, BetaHundredths(low)) {
            assert!(drawn(&name, pos, BetaHundredths(high)));
        }
    }
}
