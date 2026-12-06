# Methylation calling in Rastair

A core feature of Rastair is the ability to call @methylation from @TAPS sequencing data.
In @TAPS (and @5Base) sequences, a methylated position is a `CG` sequence
where the @OT `C` is read as `T` and the @OB `G` is read as `A`.

For example, given this reference and @pileup (`.` means reference base):

```text
Reference:     A T C G C C T  Strand
Reads:         . . . . . . .    +
               . . . A . .      -
               . . . A . . .    -
               . . T . . . .    +
               . . . . . . .    -
               . . T . . . .    +
               . . T . . . .    +
```

We can see that in the `CG` context, the `C` is read as `T` in 3 OT reads, and the `G` is read as `A` in 2 OB reads.
This gives us a good indication that the `C` is methylated.

## Output (VCF)

Rastair writes every covered `CpG` site to the output VCF file, and with `--all` the uncovered ones as well.
It sets the beta value(s) in the `M5mC` format field for each site.

In most cases, a single beta value is reported. However, when a position is both:

1. Part of an original CpG site in the reference genome, AND
2. Affected by a variant that creates a de-novo CpG site

Then **two beta values** will be reported in the `M5mC` field:

- The first value represents the methylation level of the original CpG context
- The second value represents the methylation level of the de-novo CpG context

`DPM5mC` and `ADM5mC`, the [read counts](#read-counts) behind each beta value, follow the same order.
A CpG that no read shows has no beta value: its `M5mC` value is `.` (missing), not 0,
so a site with two CpGs of which only the de-novo one has reads is written `M5mC=.,0.5`.

This allows for accurate methylation quantification in complex scenarios where multiple CpG contexts overlap at a single position.

Where no alternate allele is called at a CpG, its `ALT` is `.`:
the `T` (or `A`) reads there are methylation, not a variant.

## Criteria for methylation calling

- Only @CpG sites (including [de-novo CpGs](denovo.md)) are considered for methylation calling.
- @OT reads showing `TG` on a ref `CG` position
- @OB reads showing `CA` on the ref `CG` position
- Not a homozygous variant away from C/T
- High base quality (controlled with `--min-baseq`)
- High mapping quality (controlled with `--min-mapq`)

### Both positions matter

Rastair only counts those positions as methylated
where both the position itself and the other side of the CpG
match the expected pattern.
That means, that an @OT read showing `TA` is not considered methylation evidence,
only `TG` is.
This also applies to de-novo CpGs,
and to the unmodified and modified [read counts](#read-counts) in `M5mC_Strands`, `DPM5mC`, `ADM5mC` and the BED file.

This method of "pairwise" counting shows different beta values
compared to a trivial count looking at just one position.
But it can be seen as biologically more correct,
and the beta at heterozygous positions and the neighbour are more similar,
with $\beta_{snp} - \beta_{neighbor}$ approximating $0$.

## CpGs and variants

A CpG exists only where one allele carries both the `C` and the `G`.
A variant at either position can remove a CpG, create one, or leave it on only one of the two alleles.

Rastair first works out what each of the two alleles reads at the two positions:

- The genotypes Rastair writes decide wherever they can: a homozygous position carries its base on both alleles, and a base that a position's genotype does not contain is on neither.
- Two heterozygous positions need their phase. Where the pair-HMM scored both positions' called variants together, its called pair of haplotypes says which bases are in phase. The pair-HMM is TAPS-aware, so a methylated `C` that reads as `T` does not split a CpG.
- Otherwise, two heterozygous positions in one phase block follow their phase.
- Two heterozygous positions in no common phase block are taken to be on the same allele.

Both positions of a CpG therefore always agree: a CpG is reported at both or at neither.

It then reports methylation like this:

| The two alleles read                      | Example                                                                                    | Rastair reports                                                                     |
| ----------------------------------------- | ------------------------------------------------------------------------------------------ | ----------------------------------------------------------------------------------- |
| `CG` and `CG`                             | No variant, or a homozygous de-novo CpG                                                    | A beta value from all reads                                                         |
| `CG` and anything other than `TG` or `CA` | `TA>CG` on one allele, or a heterozygous `C>A`                                             | A beta value from the reads of the allele with the CpG                              |
| `CG` and `TG`                             | A heterozygous `C>T` at the `C`                                                            | A [corrected beta value](#beta-value-correction) at the `C`, a plain one at the `G` |
| `CG` and `CA`                             | A heterozygous `G>A` at the `G`                                                            | A corrected beta value at the `G`, a plain one at the `C`                           |
| Neither reads `CG`                        | A homozygous variant at either position, or `C>T` on one allele and `G>A` on the other     | No beta value                                                                       |

In the second row, Rastair needs no correction:
reads from the other allele do not show the partner base,
so the [pairwise counting](#both-positions-matter) already leaves them out.

When a sample has lost a reference CpG, Rastair still writes both of its positions, with a missing `M5mC` and the `CPGlost` INFO flag.

## CpGs and indels

[Pairwise counting](#both-positions-matter) takes the partner base from the read itself, not from the reference, so it follows indels without special handling:

- A read with a deletion at a CpG position has no base there and is not counted at that position.
- At the other position, a read counts only if the base beside it in the read is the CpG partner.
  Reads of an allele whose indel removes or separates the CpG are therefore left out, and the beta value comes from the reads of the allele that keeps the CpG.
- A called insertion makes a de-novo CpG with the reference base beside it when it ends in `C` before a reference `G`, or starts with `G` after a reference `C`.
  Inserted bases have no reference position, so only the reference position of such a CpG gets a beta value, and a CpG entirely inside an insertion is not reported.
- A deletion that joins a `C` and a `G` across its gap makes no de-novo CpG.
- A reference CpG removed by a homozygous deletion has no reads: it is written only under `--all`, with a missing `M5mC` and without the `CPGlost` flag, which only SNVs set.

## Beta value correction

When a CpG also overlaps a heterozygous variant, then only the non-variant C/G bases are available for methylation. Where the variant allele is a T/A at a C/G position, respectively, this thus requires that we do not count the "genetic T/A alleles", but only the chemically converted T/A. Unfortunately, we do not know which ones are which, so rastair currently uses a simple heuristic: we assume a diploid genome, and thus half of all reads are expected to derive from the T/A allele, while the other half represents the C/G. We therefore only consider the _excess_ of T/A reads beyond half the reads observed as bona-fide "modified":

$$
M_{excess} = \max \{ M_{total} - \frac{M + U}{2}, 0 \} \\
   \beta = \frac{M_{excess}}{M_{excess} + U}
$$

Where $M$ are the number of modified reads and $U$ are the number of unmodified reads.

Rastair applies this correction only where the other allele reads `TG` next to a `CG`, or `CA` next to a `CG`.

Keep three things in mind at a corrected position:

- **The estimate is noisy.**
  The reads rarely split exactly in half between the two alleles.
  At low depth, the corrected beta value can be well above the true one, most visibly at unmethylated CpGs.
- **The counts are estimated too.**
  `DPM5mC` and `ADM5mC` leave out the reads expected from the variant allele, see [Read counts](#read-counts).
  They say less about the methylation than the same number of reads at an ordinary CpG,
  because how the reads split between the two alleles is itself a guess.
- **The other position of the CpG is unaffected.**
  Its reads show the variant position as it is, so Rastair can tell the two alleles apart
  and counts only the reads of the allele with the CpG.
  Use the `M5mC` and the counts of that position when you need an accurate value for a single CpG.

## Read counts

Tools for differential methylation usually start from read counts, not beta values.
Rastair writes two kinds of counts:

- **The reads of the CpG**: `DPM5mC` (all reads) and `ADM5mC` (methylated reads) in the VCF, `unmod` and `mod` in the BED file.
  These count only the reads of the alleles that carry the CpG, the reads the beta value describes.
  Use them as the input of a count-based tool.
- **The reads as observed**: the unmodified and modified counts of `M5mC_Strands` in the VCF,
  and `unmod` and `mod` in a BED file written with `--bed-counts raw`.

The two differ only at a [corrected position](#beta-value-correction).
There, Rastair cannot tell which of the reads that look methylated are the variant allele's,
so it leaves out as many as it expects from that allele:
half of all reads, or all that look methylated if there are fewer.

$$
M_{CpG} = M - \min \{ M, \frac{M + U}{2} \} \\
   U_{CpG} = U
$$

Counts are whole reads.
Where $M + U$ is odd, half of it is rounded to the nearest even number, so that the rounding goes up as often as down.
The beta value is not rounded, so at such a position `ADM5mC / DPM5mC` can differ from `M5mC` by up to half a read:
4 methylated and 1 unmethylated reads give `M5mC=0.6`, `DPM5mC=3` and `ADM5mC=2`.

At every other position the two kinds of counts are equal, and `ADM5mC / DPM5mC` is `M5mC`.
