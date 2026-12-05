# BED Format

Rastair can output @BED files of two different kinds:

1. **CpG sites**:
   A file containing all @CpG sites with their @methylation status.
   Generated using the [`call`] command and specifying `--bed`
   (or using `convert`).
2. **Per-read methylation**:
   A file containing the methylation status of each CpG site for each @read.
   Generated using the [`per-read`] command.

[`call`]: ../cli.md#rastair-call
[`per-read`]: ../cli.md#rastair-per-read

## CpG Sites

The BED file for CpG sites contains the following columns:

| Column          | Description                                                                 |
| --------------- | --------------------------------------------------------------------------- |
| `chr`           | Chromosome name (the header line starts with `#chr`)                        |
| `start`         | Start position of the CpG site (0-based)                                    |
| `end`           | End position of the CpG site (1-based)                                      |
| `name`          | Always `.`                                                                  |
| `beta_est`      | Estimated beta value for methylation (empty if no read shows the CpG, or if the sample has no CpG here) |
| `strand`        | The strand `beta_est` is read on: `+` (OT) or `-` (OB), `.` if none        |
| `unmod`         | Number of unmethylated reads of the alleles that carry the CpG, the reads `beta_est` describes |
| `mod`           | Number of methylated reads of the alleles that carry the CpG                |
| `no_snp`        | Number of reads not counting as @SNP:pl                                     |
| `snp`           | Number of reads counting as @SNP:pl                                         |
| `coverage`      | Total coverage at the CpG site                                              |
| `genotype`      | The genotype as two bases, e.g. `C/C`, `C/T` or `T/T`; the reference twice where the VCF has `./.` |
| `gt_p_score`    | The same value as `gt_conf_score`                                           |
| `gt_conf_score` | The genotype's `GQ`: Phred-scaled chance that it is wrong; 0 where the VCF has no `GQ` |
| `cpg`           | `REF` if CpG site occurs in @referenceGenome, `NEW` if it is a @denovo site |

### Positions with a variant

Two kinds of rows need care when a variant overlaps a CpG.
[CpGs and variants](../calling/methylation.md#cpgs-and-variants) explains both.

- **Corrected positions.**
  Where a heterozygous variant reads like a methylated base, `beta_est` is a [corrected estimate](../calling/methylation.md#beta-value-correction).
  `mod` leaves out the reads expected from the variant allele, so `unmod` and `mod` are [estimated counts](../calling/methylation.md#read-counts) there.
  They are whole reads, so `mod / (unmod + mod)` can differ from `beta_est` by up to half a read.
  The row of the CpG's other position is unaffected; use it when you need an accurate value for that CpG.
- **Lost CpGs.**
  Where the sample's variants leave a reference CpG on neither allele, Rastair still writes both rows.
  `beta_est` is empty, `strand` is `.` and the read counts are 0; the VCF sets `CPGlost` there.

The BED file has no column that marks a corrected position.
Its genotype gives a good hint: a heterozygous genotype that contains `T` on a `+` row, or `A` on a `-` row.

### Counts as observed

`--bed-counts raw` (for `call` and `convert`) writes `unmod` and `mod` as the reads were observed,
as Rastair 2.2 and earlier did.
At a corrected position, `mod` then includes the reads of the variant allele, and `mod / (unmod + mod)` overstates the methylation.
All other rows and columns are the same.

## Per-Read Methylation

The BED file for per-read methylation contains the following columns:

| Column          | Description                                   |
| --------------- | --------------------------------------------- |
| `chr`           | Chromosome name                               |
| `start`         | Start position                                |
| `end`           | End position                                  |
| `read_id`       | Name of read                                  |
| `mapq`          | Mapq of read                                  |
| `orientation`   | Orientation of read, either `+` or `-`        |
| `insert_size`   | Absolute fragment length (non-directional)    |
| `read_length`   | Read length                                   |
| `flag`          | Flag of read (decimal, same as in @BAM)       |
| `num_cpg`       | Number of CpGs in a read: the reference CpGs it covers and the @denovo ones it shows (in `mod_denovos` or `unmod_denovos`) |
| `num_mod`       | Number of modified CpGs: `mod_cpgs` and `mod_denovos` |
| `mod_cpgs`      | Positions in read of modified CpGs            |
| `unmod_cpgs`    | Positions in read of unmodified CpGs          |
| `snp_cpgs`      | Positions in read that are @SNP:pl (mutated)  |
| `mod_denovos`   | Positions in read of @denovo sites that are methylated (needs `--calls`) |
| `unmod_denovos` | Positions in read of @denovo sites that are unmethylated (needs `--calls`) |

Each read's own bases decide whether a CpG is modified, at reference and @denovo CpGs alike,
not the site's β, by [the rule the tags `bam` writes follow](modbam.md#which-reads-are-annotated)
and the reads the site's β counts:

- An OT read shows a methylated C as `T` and an unmethylated one as `C`, but only with a `G` as its next base.
- An OB read shows a methylated G as `A` and an unmethylated one as `G`, but only with a `C` as its previous base.

Without that partner base, the read's chromosome has no CpG there.
Such a read is listed in `snp_cpgs` at a reference CpG and in neither column at a @denovo one,
as is a read showing another base, and every read at a CpG the sample has lost (needs `--calls`).
A read whose partner base lies past its end is in no column.
Where the genotype has the converted base as an allele (needs `--calls`),
a converted read is methylated with the probability that matches the caller's estimated counts,
and otherwise taken as the variant's and listed in `snp_cpgs` (at a @denovo CpG in neither column), as in `bam`.
Which converted reads that are is random, so a read listed in `snp_cpgs` there may be one of the CpG's chromosome.
At a reference CpG with no row in `--calls` (or without `--calls`), every read is read as at a CpG without a variant;
[`bam` annotates no read there](modbam.md#bam-and-per-read).

**Note:** The positions in reads take @indel:pl into account,
meaning that the positions are relative to the read, not the reference genome.
If `--count-clipped` is set, it will also include leading clipped bases.
