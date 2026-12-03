# VCF

The main output of Rastair is a @VCF file.
It contains all metrics that Rastair calculates,
either for all @variant:pl, or only for @CpG sites (incl. @denovo:pl).

## BCF output, compression

VCF files are text-based and can be quite large, especially for whole-genome sequencing data.
Rastair can also output @BCF files (binary VCF format) which are more compact and faster to read.
Alternatively, it can compress the VCF file transparently using @bgzip.
All formats can be read by `bcftools`, just like regular VCF files.

By specifying the file extension (`.vcf`, `.bcf`, or `.vcf.gz`) Rastair will automatically detect which format to write.

## Which positions to output

Rastair allows selecting which positions to consider and write to VCF.
This is controlled by two flags, `--cpgs-only` (`-c`) and `--all`.
The combinations yield the following outputs:

|                       | VCF will contain                                                                               |
| --------------------- | ---------------------------------------------------------------------------------------------- |
| (no flags)            | Covered reference CpGs and variants that pass all filters                                      |
| `--cpgs-only`         | Covered reference CpGs and found de-novo CpGs. _Note:_ Defaults to @BED output without `--vcf` |
| `--cpgs-only` `--all` | All reference CpGs and called de-novo CpGs.                                                    |
| `--all`               | All variants (whether passing or not) and all reference CpGs                                   |

> [!NOTE]
> When converting an existing VCF/BCF file to @BED with `rastair convert`,
> `--bed-include-empty` decides whether to keep the zero-coverage rows
> that might be present in the input file.

## Fields

By default, only a few fields are included.
You can enable more using the `--vcf-info-fields` and `--vcf-format-fields` flags with comma-separated field names.
See [VCF Fields](vcf-fields.md) for a detailed description of the fields in the VCF output.

### Methylation information

The estimated $ \beta $ value is encoded in the VCF file through the `M5mC` FORMAT field
which is provided at all positions where `CPG` or `CPGnovo` are set, and only there.
Rastair writes every covered CpG position of the reference (every one under `--all`), whether it overlaps a variant or not.
Where it does not overlap a called variant, the `ALT` is set to `.`, _a.k.a._ the missing value.

While rare, it is possible to have more than one methylation call at one position. This can occur in `CCG` positions where the middle C is also a C>G SNP. This leads to two alleles, one where the middle position is a G and the other where it is a C. Each could be methylated at different levels. In these cases, the `M5mC` value will be a comma-separated list.
`M5mC`, `DPM5mC` and `ADM5mC` always hold one value per CpG the position takes part in, the reference CpG first and the de-novo one second.
A CpG that no read shows has no $ \beta $: its `M5mC` value is missing (`.`), and its `DPM5mC` and `ADM5mC` are 0.
`DPM5mC` and `ADM5mC` count the reads of the alleles that carry the CpG, so they can be given to tools that work on read counts;
`M5mC_Strands` counts the reads as observed. [Read counts](../calling/methylation.md#read-counts) explains where the two differ.
A reference CpG that the called variants leave on no allele of the sample (a homozygous `C>T`, or a `C>T` and a `G>A` on different alleles) is not in this sample: both its positions keep `CPG`, add `CPGlost`, and have no $ \beta $.

### Quality scores

`QUAL` is Phred-scaled, as given by whatever decided the record:

- SNV records, passing or rejected: the ML model's score (the highest over the alternates of a multi-allelic record).
- Indel records: the pair-HMM's margin, how much likelier the reads are with the indel than without it (a likelihood ratio, not a probability), see [Indels](../calling/indels.md).
- Reference-only records (`ALT=.`): the chance the position carries a variant, the same number as `GQ`; missing where there are no reads to weigh.

When we train the ML model, we calibrate it against a validation dataset
and estimate the fraction of true SNPs called at every score cutoff.
Based on this, we can fit a regression (["Platt scaling"](https://en.wikipedia.org/wiki/Platt_scaling))
that converts the score into a probability $ p $ that a SNP call is true.
For the quality score, we encode the inverse as Phred: $ -10*log_{10}(1-p) $.
