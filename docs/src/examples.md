# Examples

rastair has two main modes:

1. Call @methylation per genomic position
2. Annotate individual @read:pl with the methylation states of the @CpG:pl they contain

In addition, there are a number of convenience commands, e.g. to convert between different output file formats, and a small set of utility scripts written in R to produce quality-control metrics.

Below we will give some examples that cover common use-cases. You can find an in-depth documentation of the complete command line syntax [here](cli.md).

## Before you start

To follow along, you need two files in your current directory:

- a sorted and indexed `test.bam` @BAM (or @CRAM) file containing your sequencing reads, aligned to the reference genome
- the reference genome that your reads were aligned to as `reference.fa.gz`

Your reads should come from a mod-C→T experiment, such as @TAPS or @5Base.
Rastair interprets the C→T (and G→A) mismatches caused by these methods as methylation signal,
so libraries generated with other conversion methods will not yield meaningful methylation calls.

> [!IMPORTANT]
> If your reference has `_alt` contigs (GRCh38 does, unless you use the "no-alt analysis set"),
> align ALT-aware: with bwa and the reference's `.alt` file, followed by `bwa-postalt.js` or
> [postalt_rs](https://github.com/bsbludwig/postalt_rs). Otherwise many reads in regions with an
> ALT copy (HLA, KIR, …) get mapping quality 0, and rastair, which skips them, misses the variants
> there. `rastair call` warns when the header has `_alt` contigs but none carries the `AH` tag that
> bwa writes when it aligns ALT-aware.

> [!TIP]
> Nearly all rastair sub-commands are capable of multi-threading.
> You can e.g. use `-@ 4` to parallelise operations across 4 cores.
> By default, rastair will try to use all available cores on your system.

## 1. Call genomic variants and methylated positions

By default, rastair will use a built-in @ML model to classify @variant:pl as real or false.

If writing to a @VCF (give a `.vcf.gz` file name) or @BCF file (give a filename ending in `.bcf`),
all high-confidence calls will be included:

```bash
rastair call -r reference.fa.gz -o test.vcf.gz test.bam
```

The built-in model was trained on @TAPS. For Illumina @5Base reads, select the built-in 5-base model:

```bash
rastair call -r reference.fa.gz --model 5base -o test.vcf.gz test.bam
```

> [!NOTE]
> `-o` is a short alias for `--vcf`, so this is equivalent to `rastair call -r reference.fa.gz --vcf test.vcf.gz test.bam`, as used in the [quick start](index.md).

> [!TIP]
> You can restrict processing to only a specific genomic region. For example `-l chr19` will process the entire chromosome 19.
> You can also choose an interval within the chromosome: `-l chr19:6103156-6143156`.

Rastair will only report variants that pass its internal filters. If you want to report absolutely all candidate variants, regardless of their score, you can use the `--all` flag:

```bash
rastair call -r reference.fa.gz --all -o test.vcf.gz test.bam
```

> [!WARNING]
> Beware that vcf files generated with `--all` can get very large!

Rastair will annotate variants with only a subset of all possible `INFO` and `FORMAT` tags. You can choose a custom set of annotations with e.g.

```bash
rastair call -r reference.fa.gz --vcf-info-fields AD,BQ,MQ,MQ0,ENT100,SC5,CPG,CPGnovo --vcf-format-fields GT,M5mC,ML -o test.bcf test.bam
```

You can find a description of all custom VCF fields used by rastair [here](formats/vcf-fields.md).

> [!TIP]
> rastair can produce uncompressed VCF, bgzip-compressed `vcf.gz` and `bcf` files.
> The format will be guessed from the file ending.
> If no output name is given, rastair writes VCF to @STDOUT.

## 2. Only call methylation, do not report genetic variants (very fast)

@BED output will only report CpG -- and de-novo CpG -- positions, which is a lot faster than processing all potential variants:

```bash
rastair call -r reference.fa.gz --bed test.bed.gz test.bam
```

> [!TIP]
> Rastair will automatically produce @bgzip compressed files if the output file name ends in `.gz`. They are also automaticall indexed with @tabix for rapid access to specific genomic ranges:
>
> ```bash
> tabix test.bed.gz chr19:6103156-6143156
> ```
>
> This is usually orders of magnitude faster than using e.g. @bedtools. You can also stream the @BED file to @STDOUT by setting `--bed -`.

In some cases, you might prefer to write the bed output to @STDOUT and pipe it into another unix tool, e.g. to only report positions that are CpG in the references (i.e. exclude @denovo):

```bash
rastair call -r reference.fa.gz --cpgs-only --bed - test.bam | grep -Fw REF
```

### Ignore positions at the edges of reads

Sometimes, it might be desirable to ignore a certain number of bases at the beginning or end of a read when counting methylated positions.
This can e.g. account for loss of methylation due to sonication damage.
The command-line argument for this was inspired by [MethylDackel](https://github.com/dpryan79/MethylDackel).
However, we decided to only have one set of parameters: `--nOT` and `--nOB`.
Each of them takes a comma-separated list of 4 integers: `[r1_5',r1_3',r2_5',r2_3']`, denoting the number of bases from the start/end of read 1/2 that should be ignored.

> [!WARNING]
> Unlike MethylDackel, **rastair's command line arguments always refer to the start/end position of the read in 5'&rarr;3' direction**, not the position in the reference after alignment!

To give an example: imagine the following read pair

```text
    000000000111111111122
    123456789012345678901
R1: CG--------TG--------->
R2:                         <AC-------------GC-
                             876543210987654321
                             111111111000000000
```

This "[F1R2](https://gatk.broadinstitute.org/hc/en-us/community/posts/360075017111-strand-bias-and-orientation-bias)" read represents the @OT (i.e. R1 is the OT, and R2 is the reverse complement of the OT).
A parameter of `--nOT 0,5,0,5` will exclude the `A` at position 18 in R2, because it occurs within 5 bases from the end of R2 _in read coordinates_, not in reference coordinates.

## 3. Report methylation per-read

Many applications require information about the methylation of individual bases in each sequenced read. Rastair can report this information in bed format:

```bash
rastair per-read -r reference.fa.gz --bed test_per-read.bed.gz test.bam
```

For a description of the per-read bed format, see the [BED format](formats/bed.md#per-read-methylation) section.

Alternatively, we also support two different ways to include methylation information in the bam file directly. To do this, you need to first generate a per-position bed file with `rastair call` as described earlier. Once you have this, you can annotate your input bam with the `XM`/`XR` tags used in [Bismark](https://felixkrueger.github.io/Bismark/bismark/alignment/) and several other short-read methylation callers:

```bash
rastair bam legacy -r reference.fa.gz -o test_xm.bam test.bam test.bed.gz
```

> [!TIP]
> All the `bam` subcommands also supports @CRAM input, but output will be written in @BAM.
> They read the input front to back and write every record, unmapped ones included, in input order, so the input needs no index.
> Unsorted input works too, but slowly: sort it by coordinate first.
> Only `--region` on a @BAM (or bgzipped SAM) uses its index, to read just the reads overlapping the regions.

Alternatively, we also support the new official SAM standard for recording per-read methylation via [the `MM` tags](https://samtools.github.io/hts-specs/SAMtags.pdf):

```bash
rastair bam standard -r reference.fa.gz -o test_mm.bam test.bam test.bed.gz
```

Both commands also take the VCF or BCF file from `rastair call` in place of the bed file.
The reads are then also tagged with their haplotype (`HP`) and phase set (`PS`), see [haplotype tags](formats/modbam.md#haplotype-tags).

> [!WARNING]
> Be aware that `rastair bam standard` will produce bam files where any T that was deemed a "conversion" in a read is converted back to C, so the sequence information in the source and `MM` annotated files will differ!

## Interrupted and failed runs

`call`, `per-read` and `bam` write their output files as `<name>.partial` (for example `calls.vcf.gz.partial`, with its index next to it) and only rename them to their final name once the run has succeeded.
If a file exists under its final name, it is complete.

When Rastair fails, it still closes the `.partial` files properly: they are valid, just incomplete, and hold everything up to the point where it stopped.
When it is killed, e.g. by ctrl+c, `scancel` or a Slurm time limit, the `.partial` files are cut off wherever Rastair was.

If a single segment fails to process, Rastair still processes all others, but reports the failure at the end and exits with an error; the output then stays at `<name>.partial` and lacks that segment's records.
