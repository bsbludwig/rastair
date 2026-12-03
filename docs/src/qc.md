# Quality control report

Rastair comes with a helper script, written in [R](https://cran.r-project.org), which generates a comprehensive QC report for your sequencing library.

> [!NOTE]
> **If not using the docker image:**
> The QC tool requires a working installation of R with [RMarkdown](https://cran.r-project.org/web/packages/rmarkdown/index.html), [data.table](https://r-datatable.com), [ggplot2](https://ggplot2.tidyverse.org) and [argparser](https://cran.r-project.org/web/packages/argparser/index.html) libraries. You can install all of them at once with
> [!NOTE]
> **If not using the docker image:**
> The QC tool requires a working installation of R with [RMarkdown](https://cran.r-project.org/web/packages/rmarkdown/index.html), [data.table](https://r-datatable.com), [ggplot2](https://ggplot2.tidyverse.org) and [argparser](https://cran.r-project.org/web/packages/argparser/index.html) libraries. You can install all of them at once with
> ```r
> install.packages(c("argparser", "data.table", "ggplot2", "rmarkdown"))
> ```
>
> For V-bias, GC-bias and off-target plots, it also requires [Rsamtools](https://bioconductor.org/packages//release/bioc/html/Rsamtools.html) and [ggside](https://cran.r-project.org/web/packages/ggside/index.html). These can be installed with
> ```r
> if (!require("BiocManager", quietly = TRUE))
>   install.packages("BiocManager")
>
> BiocManager::install("Rsamtools")
> install.packages("ggside")
> ```
>
> It also requires [pandoc](https://pandoc.org) for rendering.

## Generating QC reports
The QC report is generated from a sorted and indexed BAM file and its reference:

```bash
mkdir -p test_qc
rastair qc --output-prefix test_qc -r reference.fa.gz test.bam
```

This will produce a file called `qc_report.html` in the `test_qc` directory.

You can selectively disable the V-bias and GC/CpG bias plots to speed up processing and/or reduce dependencies:

```bash
mkdir -p test_qc
rastair qc --output-prefix test_qc --no-vbias --no-gc -r reference.fa.gz test.bam
```

## Elements of the QC report

Conversion of methyl-C to T should be independent of where in a sequencing read the methylation occurred.
However, in reality, a number of experimental procedures can affect the evenness of conversion. For example,
sonication or enzymatic digestion of genomic DNA can produce single-stranded ends. When these are repaired for
A-tailing, the newly synthesized parts will be unmethylated.

To identify any potential issues in your data, we provide several types of plots. The M-bias and V-bias plots investigate the evenness of methylation along reads, the GC/CpG-bias plot shows how coverage depends on sequence context, and the off-target plot estimates conversion outside CpGs:

### M-bias

The classic ["methylation bias"](https://genomebiology.biomedcentral.com/articles/10.1186/gb-2012-13-10-r83) (aka M-bias) plot shows the average methylation per position in a read:

![Example M-bias plot](img/mbias_example.png "Example M-bias plot")

> [!NOTE]
> Unlike other tools, we consistently use 5'&rarr;3' orientation per read, not per reference!

We distinguish between @OT and @OB fragments, and show average methylation for R1 and R2 reads separately. This is an example of an enzymatically fully methylated piece of DNA that we use as a control, so methylation is nearly 100% across most reads. However, you can see that methylation drops at one end of the fragment: where the fragment had an overhanging 5' end, end-repair creates unmethylated sequence, and that end of the fragment is read at the beginning of R2, on both strands. This could be corrected with the [`--nOT` and `--nOB` arguments](./cli.md#filter-options) to `rastair call`.

Methylation is measured from both ends of each read: the left panels count bases from the read's 5' end, the right panels from its own 3' end, so reads of different lengths (trimmed adapters, say) line up at both ends.
Bases are counted as `rastair call` masks them with `--nOT`/`--nOB`: soft-clipped bases included.

The report suggests the `--nOT` and `--nOB` settings that mask the biased ends, marks them in the plot and writes them to `mbias_cutoffs.txt`.
They are measured over all reads of the report (or its `--region`).
For the example above (the `bacteriophage_lambda_CpG` contig of the test data, `--region bacteriophage_lambda_CpG`):

```bash
cat test_qc/mbias_cutoffs.txt
--nOT 0,0,3,0 --nOB 0,0,2,0
```

In other words, it suggested we remove the first 3 and 2 bases of R2 in OT and OB, respectively: the end-repaired end of the fragment.

#### Without the report

`rastair mbias` makes the same measurement without R, and prints the suggested arguments:

```bash
rastair mbias -r reference.fa.gz --region bacteriophage_lambda_CpG test.bam
--nOT 0,0,3,0 --nOB 0,0,2,0
```

It takes the read filters of `rastair call` (`-f`/`-F`, `-q`/`-Q`, `--unpaired`, `--guess-read-orientation`) and its `--region`; use the same ones as for `call`.
With `--calls`, a BED file from `rastair call`, @denovo CpGs are counted too.
`--table` writes the measurements as a tab-separated table: per strand, read (`R1`/`R2`, as in `--nOT`/`--nOB`), end (`5p`/`3p`) and distance from that end, the methylated and unmethylated calls, the methylation level and its 99.9% confidence interval.

Starting from the middle of the read and moving towards an end, the first base whose methylation clearly differs from the middle's is masked, along with every base between it and that end.
It differs clearly when it lies outside the range of the middle's confidence intervals, more than 0.05 from its mean, and its own confidence interval misses that mean.

### V-bias

In some cases, for example when DNA is enzymatically digested *in vivo* or *in vitro*, there might be a wide range of fragment sizes. We have observed in some instances that fragment size has an impact on methylation bias per read position. To visualise this, we provide what we call a "V-bias" plot:

![Example V-bias plot](img/vbias_example.png "Example V-bias plot")

Here, colour denotes methylation, while the y-axis reflects the length of the original fragment, assuming paired-end sequencing.

### GC/CpG bias

Under random fragmentation, reads start uniformly along the genome, so the number of CpGs a read covers and its GC content should follow those of all read-long windows of the reference (those without `N`).
This plot shows, per number of CpGs and per GC content, how much more (above 0%) or less often reads have it than expected:

![Example read-bias plot](img/read_bias_example.png "Example read-bias plot")

Both are taken from the reference under the read, since conversion changes the Cs a read shows.
Only reads with at least one CpG are in the per-read data, so reads and windows are compared among those.
The grey bars show how many reads each bin holds; bins with fewer than 20 reads are left out.
Windows in unmappable sequence are expected but never observed, so CpG counts and GC contents typical of repeats can look under-represented.

GC content and CpG density go together, so a GC bias alone bends the CpG curve too.
The orange line shows what is left of the CpG effect once each reference window is weighted by how over- or under-represented its GC content is among the reads.

In this example (chr21 of a TAPS library of NA12878), the most AT-rich reads are strongly under-represented and the most GC-rich ones over-represented.
Reads with 9 to 13 CpGs are under-represented by up to 20%, and accounting for GC barely changes that, so this deficit is not a GC effect.

The middle panel asks the same of methylation: how often reads cover a given number of presumably methylated CpGs.
The reference has no methylation, so each CpG's methylation level is estimated from a random half of the reads, and a read, like each reference window, presumably holds the sum of its CpGs' levels; only the other half of the reads is counted there, and windows with a CpG that half never covers are left out.
A falling line means regions with many methylated CpGs are under-represented.
It does not tell apart a loss of methylated molecules within a region that is partly methylated, as a read's own methylation calls cannot be compared with the reference.

### Off-target conversion

Conversion should only act on methylated C, which in mammals sits almost exclusively at CpGs.
Rastair calls genetic variants, including those that create a @denovo CpG, so mismatches that remain at non-CpG positions are a mix of sequencing and alignment errors and off-target conversion.
To estimate the latter, the report counts, per sequence context, how often a covered C reads as T, A or G at positions that

- are covered by at least 5 fragments,
- are not part of a CpG,
- are not called as a variant, and show no more alt reads than 2% noise explains (one-sided binomial test, p ≥ 0.01), so a single alt read always counts and a heterozygous variant Rastair did not call does not,
- are at least 3 bp away from any CpG or called variant.

![Example off-target plot](img/offtarget_example.png "Example off-target plot")

Conversion only acts on the strand that carries the C: @OT reads at a reference C, @OB reads at a reference G.
The other strand sees the same position through the paired G, so a `C>T` there is an ordinary error and serves as a control.
Off-target conversion shows up as `C>T` on the converted strand above both that control and the `C>A`/`C>G` rates in the same context.
In the example above (the same library), `C>T` on the converted strand is about 0.23% in every context, roughly ten times the control.

The mismatch counts come from `rastair call --all`, and the coverage from the read pairs in the BAM, counting overlapping mates once as `call` does.
Both cover `--region` if given, otherwise every mapped contig, like the other plots.
The section needs `--bam` and `--reference`, and is skipped with `--wgbs` or `--no-off-target`.
