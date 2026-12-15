# Command-Line Help for `rastair`

This document contains the help content for the `rastair` command-line program.

**Version:** `2.3.0-rc1`

**Command Overview:**

* [`rastair`↴](#rastair)
* [`rastair call`↴](#rastair-call)
* [`rastair per-read`↴](#rastair-per-read)
* [`rastair bam`↴](#rastair-bam)
* [`rastair bam standard`↴](#rastair-bam-standard)
* [`rastair bam legacy`↴](#rastair-bam-legacy)
* [`rastair convert`↴](#rastair-convert)
* [`rastair mbias`↴](#rastair-mbias)
* [`rastair qc`↴](#rastair-qc)
* [`rastair license`↴](#rastair-license)

## `rastair`

Rastair -- detect genetic variants and methylated positions from short-read sequencing data created using TET-Assisted Pyridine-Borane Sequencing.

See <https://docs.rastair.com/> for more information.

**Usage:** `rastair [OPTIONS] <COMMAND>`

###### **Subcommands:**

* `call` — Call methylated positions
* `per-read` — Call methylation per-read
* `bam` — Add methylation information to BAM files
* `convert` — Convert between different file formats
* `mbias` — Measure methylation by distance from the read ends (M-bias)
* `qc` — Generate a QC report
* `license` — Show license -- rastair is licensed under a non-commercial use licence

###### **Options:**

* `-v`, `--verbose` — Enable more logging

   You can also use the `RASTAIR_LOG` environment variable to configure logging in a more precise way.

   Note that trace-level logging is disabled in production builds.
* `--no-license-notice` — Do not log the research-use license notice at startup



## `rastair call`

Call methylated positions

Process TAPS-sequenced BAM files and call methylated positions.

If no output file is specified, the output is written to stdout. You can use `--vcf` and `--bed` to write to files instead.

If using `-c` (`--cpgs-only`), all CpG positions in the reference as well as de-novo CpGs are written. Stdout will default to BED.

Only variants that pass all filters are written by default. Use `--all` to get a full VCF file.

**Usage:** `rastair call [OPTIONS] --fasta-file <FASTA_FILE> <BAM_FILE>`

###### **Arguments:**

* `<BAM_FILE>` — Path to a BAM or CRAM file: sorted and indexed for `call` and `per-read`; `bam` takes any order, and SAM, and only `--region` there needs the index

###### **Filter Options:**

* `--unpaired` — Enable unpaired mode

   In this mode, unpaired reads are accepted and strand assignment uses only the read's alignment direction (forward=OT, reverse=OB).

  Default value: `false`
* `--keep-overlapping-reads` — Whether to keep overlapping paired-end reads

   With `--unpaired` this is ignored because read-pair overlap deduplication is disabled. The pair-HMM then scores both mates of a pair whole, instead of joining them into one read where they overlap.

  Default value: `false`
* `--max-coverage <MAX_COVERAGE>` — Maximum number of reads to consider at one position

   Counts reads that pass the flag, mapping-quality and tag filters, so a pileup of MAPQ 0 reads cannot crowd out the usable ones; where it binds, the reads starting first are kept. Base quality and read-end masking apply afterwards, so a capped position counts somewhat fewer. `0` means no limit.

  Default value: `1000`
* `-q`, `--min-mapq <MIN_MAPQ>` — Minimum mapping quality to consider a read

  Default value: `1`
* `-Q`, `--min-baseq <MIN_BASEQ>` — Minimum base quality to consider a base

  Default value: `10`
* `--nOT <N_OT>` — For OT reads, exclude `[r1_start, r1_end, r2_start, r2_end]` bases from counting.

   The coordinates are relative to the read, so start is the distance from the 5' of the read, the end is the distance to the 3', irrespective of which way around the read aligns to the reference.

   Also note that the distance is relative to read length, not alignment length, so soft-clipped bases count, too!

  Default value: `0,0,0,0`
* `--nOB <N_OB>` — For OB reads, exclude `[r1_start, r1_end, r2_start, r2_end]` bases from counting.

   The coordinates are relative to the read, so start is the distance from the 5' of the read, the end is the distance to the 3', irrespective of which way around the read aligns to the reference.

   Also note that the distance is relative to read length, not alignment length, so soft-clipped bases count, too!

  Default value: `0,0,0,0`
* `-f`, `--include-flags <INCLUDE_FLAGS>` — Include reads that match all of these bit-flags

  Default value: `3`
* `-F`, `--exclude-flags <EXCLUDE_FLAGS>` — Exclude reads that match any of these bit-flags

  Default value: `3852`
* `--rescue-soft-clip-cpg` — Rescue soft-clipped CpG-partner bases

   Aligners often soft-clip a read's fringe base(s) when that mismatches the reference. But in TAPS, a methylated C reads as T, so a leading C→T mismatch might get soft-clipped, discarding real methylation evidence (and same for a trailing G->A). With this flag, a single soft-clipped base immediately next to an aligned base is "rescued" when it is the missing partner of a reference CpG (ref C on OT, ref G on OB) and counted as a normal observation.

   Recovered bases bypass read-end masking (`--nOT`/`--nOB`) since they are fringe bases by definition, but still go through the base-quality and mapping-quality filters.
* `--m-max-coverage <M_MAX_COVERAGE>` — The most reads that may show a methylation candidate

   A methylation candidate is a C→T alt at a CpG's C or a G→A alt at its G. One that more reads show is rejected as `m_highDp` whatever the forests score it: a pileup that deep is a repeat or a collapsed duplication. Its reads still count as methylation evidence.

  Default value: `1000`
* `--ml <ML>` — The ML score an alt needs to be called a variant

   The forests score every alt; one at or above this threshold is PASS. `--ml` without a value uses the default threshold.

  Default value: `0.40`
* `--model <MODEL>` — The model to score alts with: `taps`, the bundled model trained on TAPS; `5base`, the bundled model trained on Illumina 5-base; or the path of a model file from `rastair ml train`

  Default value: `taps`
* `--snv-engine <SNV_ENGINE>` — Re-score the forest's SNV candidates with the pair-HMM engine that calls indels

   Alts the forest scores at 0.005 or more, the two it scores highest at a position, are scored as events of the engine's haplotypes, and a second set of forests in the model scores them again with that evidence. On by default; `--snv-engine=false` scores with the first forests alone. The engine genotypes the called SNVs either way.

  Default value: `true`

  Possible values: `true`, `false`

* `-c`, `--cpgs-only` — Report CpGs only and default to BED output

   Only report positions that are CpGs in the reference or variants that would result in a de-novo CpG.

   If combined with `--all`, reference CpGs without coverage in the sample are also reported. De-novo CpG candidates that were rejected by filters or ML are not reported.

  Default value: `false`

###### **Indel Options:**

* `--min-indel-ao <MIN_INDEL_AO>` — Minimum alternate observations for a CIGAR indel to seed a candidate

   Each fragment counts once. The allele also needs at least 5% of the column's depth. A cluster admits the four best-supported candidates, at most two per column. Compatible OT and OB candidates can also nominate a genomic allele with no direct CIGAR observations.

  Default value: `2`
* `--indel-recount <INDEL_RECOUNT>` — Evidence (log10 likelihood ratio) a fragment needs to count for an indel allele under the floor, or `off`

   A true indel's second fragment often holds it in a soft clip, as mismatches, or ends inside it, so the aligner writes no indel. Where the floor is `--min-indel-ao`, at the run's median depth and at the column's (up to 40x deep at the default), an allele that some fragments spell, but too few, is scored against the reference on every fragment near it that could fit it; its support becomes the number that fit it better by this much, each capped by its MAPQ / 10, when that is more. An allele overlapping one that reached the floor is not recounted, and recounted alleles take the cluster's remaining slots.

  Default value: `3.5`

###### **Input Options:**

* `-r`, `--fasta-file <FASTA_FILE>` — Path to sorted and indexed (via samtools faidx) FASTA file. Can be bgzip compressed, but requires both a gzi index and a fai index
* `-l`, `--region <REGIONS>` — Restrict processing to specific genomic regions.

   Accepts either space-separated region strings or a single BED file: - Region strings: `chr`, `chr:start`, `chr:start-end` (1-based inclusive) - Multiple regions separated by whitespace: `"chr1 chr2:100-200"` - BED files with `@` prefix: `@targets.bed`
* `--require-tags <REQUIRE_TAGS>` — Require reads to have a specific SAM tag value

   Format: TAG=VALUE, e.g. `--require-tags RG=mygroup HP=1`. Accepts one or more values (space-separated). A read is kept only if it matches all of the specified tag=value pairs. VALUE is compared as the tag's SAM type: strings exactly, integers and floats by value (`NM=0` matches `NM:i:0`); array tags never match.

###### **Output Options:**

* `--all` — Output all variants, even if they do not pass filters.

   Positions where nothing but the reference was observed are still only reported when they are a CpG or a de-novo CpG. Every reference CpG is reported, including those without coverage.

   If combined with `--cpgs-only`, only CpG positions are reported: every reference CpG including those without coverage, plus de-novo CpGs that were actually called. De-novo candidates rejected by filters or ML are not included.
* `-o`, `--vcf <VCF>` — VCF/BCF output file path (use - to write to stdout)

   Format is guessed based on the file extension: `.vcf` for VCF (uncompressed), `.vcf.gz` for VCF (compressed), `.bcf` for BCF (compressed)
* `--vcf-info-fields <VCF_INFO_FIELDS>` — Additional INFO fields to include in VCF output (comma-separated VCF field IDs)

   By default, only a minimal set is included.

  Possible values: `AD`, `BQ`, `DP`, `MQ`, `MQ0`, `NS`, `AS_SB`, `SC5`, `AF`, `ABQ`, `AMQ`, `AS_SS_BQ`, `AS_SS_MQ`, `PIR`, `ENT100`, `NAB`, `NOI`, `M5mC_Strands`, `CPG`, `CPGnovo`, `CPGlost`

* `--vcf-format-fields <VCF_FORMAT_FIELDS>` — Additional FORMAT fields to include in VCF output (comma-separated VCF field IDs)

   By default, only a minimal set is included. `PS` and `PQ` are not selectable: they are written wherever a genotype is phased.

  Possible values: `GT`, `GQ`, `PL`, `DP`, `M5mC`, `DPM5mC`, `ADM5mC`, `ML`

* `--vcf-all-fields` — Include every INFO and FORMAT field in VCF output

  Default value: `false`
* `--bed <BED>` — Output BED file with the called methylated positions
* `--bed-format <BED_FORMAT>` — Format of the output BED file

   If not specified, the format is guessed based on the file extension.

  Possible values:
  - `bed-gz`:
    BGZIP compressed file, usually `.bed.gz`
  - `bed`:
    Regular BED file, usually `.bed`

* `--bed-counts <BED_COUNTS>` — Which reads the `unmod` and `mod` columns of the BED file count

  Default value: `adjusted`

  Possible values:
  - `adjusted`:
    Reads of the alleles that carry the CpG, the ones `beta_est` describes
  - `raw`:
    All reads as observed, including those of a variant that reads like a methylated base (the counts of Rastair 2.2 and earlier)


###### **Phasing Options:**

* `--phase-min-switch-quality <Q>` — Cut a phase block where switching its two sides would cost less than this

   Heterozygous variants that share read pairs are linked into phase blocks and written as phased genotypes (`0|1`) with a `PS` phase set, SNVs and indels alike.

   The cost is Phred-scaled and grows in steps of read pairs: one is worth at most 26, two about 50. The default keeps a block together on two read pairs; 26 on one of good base quality, 20 on most single read pairs.

  Default value: `30`

###### **Processing Options:**

* `--segment-max-length <SEGMENT_MAX_LENGTH>` — Maximum length of a segment in bases

   Used for splitting work between threads. Tweak this to adjust memory usage: peak memory scales with this times `--threads`, and so does the batch each ML dispatch gets, which is why smaller is not free. On NA12878 chr12 at 26x, dropping this to 10 000 costs ~1.45x wall time — the same reads, but a tenth of the rows per GPU round trip and ten times as many BAM index queries. Between 1,000 and 1,000,000.

  Default value: `100000`
* `--segment-overlap <SEGMENT_OVERLAP>` — Number of bases to overlap between segments

   Helpful to avoid missing variants at the edges of segments.

  Default value: `200`
* `--segment-max-bytes <SEGMENT_MAX_BYTES>` — Maximum estimated compressed bytes to load per segment (memory budget)

   A segment whose index-estimated compressed size exceeds this is subdivided into smaller sub-segments, read one after the other. The decoded in-memory size is a few times larger than this compressed budget. `call` keeps every sub-segment's reads until the SNV engine has scored the segment, so there it bounds how much is read at a time, not peak memory.

  Default value: `268435456`
* `--guess-read-orientation` — Guess OT/OB read orientation from mismatch motifs instead of SAM flags

   Scans read mismatches against the reference and counts `TG` versus `CA` motifs in a 2 bp window anchored at each mismatch (current+next and previous+current), using the read sequence as the BAM stores it (reference-oriented). `TG > CA` means OT, `CA > TG` means OB, and ties / evidence-free reads are split pseudo-randomly but reproducibly per read.

   Useful for non-directional libraries, commonly from tagmentation prep.

  Default value: `false`
* `--error-model <ERROR_MODEL>` — The error model to use

   Accepts platform names or a custom error rate (e.g., 0.005). The pair-HMM also takes it as the rate at which TAPS converts an unmethylated C.

  Default value: `novaseq6000`

  Possible values:
  - `miseq`:
    MiSeq <https://support.illumina.com/sequencing/sequencing_instruments/miseq.html>
  - `miniseq`:
    MiniSeq <https://support.illumina.com/sequencing/sequencing_instruments/miniseq.html>
  - `nextseq500`:
    NextSeq500 <https://support.illumina.com/sequencing/sequencing_instruments/nextseq-500.html>
  - `nextseq550`:
    NextSeq550 <https://support.illumina.com/sequencing/sequencing_instruments/nextseq-550.html>
  - `hiseq2500`:
    HiSeq2500 <https://support.illumina.com/sequencing/sequencing_instruments/hiseq_2500.html>
  - `novaseq6000`:
    NovaSeq6000 <https://support.illumina.com/sequencing/sequencing_instruments/novaseq-6000.html>
  - `hiseqxten`:
    HiSeq X Ten <https://support.illumina.com/sequencing/sequencing_instruments/hiseq-x.html>

* `--conversion-efficiency <CONVERSION_EFFICIENCY>` — Chance that TAPS converts a methylated C, which then reads as T

   Used by the pair-HMM that scores indels and SNVs. The default is measured from the lambda spike-in control.

  Default value: `0.96`
* `--gpu` — Use GPU-accelerated ML predictions which might speed up large datasets, but can be slower for small ones due to overhead. The pair-HMM, indel and SNV clusters alike, runs on the GPU too.

   Requires a Metal/Vulkan/DX12-capable GPU.
* `--vcf-threads <VCF_THREADS>` — Number of threads to use for writing (and compressing) VCF files

   This is subtracted from `--threads` but never below 1. Adjust this if you think that VCF writing is a bottleneck, e.g. when the output files contain a lot of positions.

  Default value: `1`
* `-@`, `--threads <TOTAL_THREADS>` — Number of threads to use for processing the BAM file. Will use all available threads when not specified.

   Note that VCF writing might use additional threads internally for compression. This can be overwritten with `--vcf-threads`.

  Default value: `18`
  [env: `RASTAIR_THREADS`]



## `rastair per-read`

Call methylation per-read

This will produce a bed file that list the methylation status of all CpGs in every read that overlaps a CpG, plus some other metadata

**Usage:** `rastair per-read [OPTIONS] --fasta-file <FASTA_FILE> <BAM_FILE>`

###### **Arguments:**

* `<BAM_FILE>` — Path to a BAM or CRAM file: sorted and indexed for `call` and `per-read`; `bam` takes any order, and SAM, and only `--region` there needs the index

###### **Filter Options:**

* `-f`, `--include-flags <INCLUDE_FLAGS>` — Include reads that match all of these bit-flags

  Default value: `3`
* `-F`, `--exclude-flags <EXCLUDE_FLAGS>` — Exclude reads that match any of these bit-flags

  Default value: `3852`
* `-w`, `--max-read-length <MAX_READ_LENGTH>` — expected maximum read length. If set too short, some read positions might not get counted. Safest to set this a bit higher than the actual read length, to allow for indels in reads

  Default value: `200`
* `-q`, `--min-mapq <MIN_MAPQ>` — Minimum mapping quality per aligned read

  Default value: `1`
* `--exclude-ambiguous` — Exclude reads where the orientation cannot be unambiguously determined
* `--unpaired` — Enable unpaired mode

   In this mode, unpaired reads are accepted and orientation is inferred from alignment direction only (forward=OT, reverse=OB).

  Default value: `false`
* `--count-clipped` — Count clipped positions

   By default, rastair ignores the leading (soft and hard) clipped positions in the "positions in read" columns. The indices written can be seen as "position in read relative to the first base actually aligned".

   If `--count-clipped` is set, clipped positions will instead be counted. The indices written then match the sequence of the read.

###### **Input Options:**

* `-r`, `--fasta-file <FASTA_FILE>` — Path to sorted and indexed (via samtools faidx) FASTA file. Can be bgzip compressed, but requires both a gzi index and a fai index
* `-l`, `--region <REGIONS>` — Restrict processing to specific genomic regions.

   Accepts either space-separated region strings or a single BED file: - Region strings: `chr`, `chr:start`, `chr:start-end` (1-based inclusive) - Multiple regions separated by whitespace: `"chr1 chr2:100-200"` - BED files with `@` prefix: `@targets.bed`
* `--calls <CALLS>` — BED file Rastair wrote with methylation calls per position

###### **Output Options:**

* `-A`, `--all-reads` — Report reads with no CpGs in them
* `--bed <BED>` — Output BED file with all reads

  Default value: `-`
* `--bed-format <BED_FORMAT>` — Format of the output BED reads file

   If not specified, the format is guessed based on the file extension.

  Possible values:
  - `bed-gz`:
    BGZIP compressed file, usually `.bed.gz`
  - `bed`:
    Regular BED file, usually `.bed`


###### **Processing Options:**

* `--segment-max-length <SEGMENT_MAX_LENGTH>` — Maximum length of a segment in bases

   Used for splitting work between threads. Tweak this to adjust memory usage. Between 1,000 and 1,000,000.

  Default value: `100000`
* `--segment-overlap <SEGMENT_OVERLAP>` — Number of bases to overlap between segments

   Helpful to avoid missing variants at the edges of segments.

  Default value: `500`
* `--guess-read-orientation` — Guess OT/OB read orientation from mismatch motifs instead of SAM flags

   Scans read mismatches against the reference and counts `TG` versus `CA` motifs in a 2 bp window anchored at each mismatch (current+next and previous+current), using the read sequence as the BAM stores it (reference-oriented). `TG > CA` means OT, `CA > TG` means OB, and ties / evidence-free reads are split pseudo-randomly but reproducibly per read.

  Default value: `false`
* `-@`, `--threads <TOTAL_THREADS>` — Number of threads to use for processing the BAM file. Will use all available threads when not specified.

   Note that VCF writing might use additional threads internally for compression. This can be overwritten with `--vcf-threads`.

  Default value: `18`



## `rastair bam`

Add methylation information to BAM files

Writes a new BAM file that includes methylation tags derived from Rastair calls.

**Usage:** `rastair bam <COMMAND>`

###### **Subcommands:**

* `standard` — Write modBAM with MM/ML tags as specified by the SAM 4.5 spec This will rewrite SEQ to un-modify bases that have methylation evidence
* `legacy` — Write BAM with "legacy" XR/XG/XM tags, compatible with tools like DRAGEN and Bismark



## `rastair bam standard`

Write modBAM with MM/ML tags as specified by the SAM 4.5 spec This will rewrite SEQ to un-modify bases that have methylation evidence

**Usage:** `rastair bam standard [OPTIONS] --fasta-file <FASTA_FILE> <BAM_FILE> <CALLS_FILE>`

###### **Arguments:**

* `<BAM_FILE>` — Path to a BAM or CRAM file: sorted and indexed for `call` and `per-read`; `bam` takes any order, and SAM, and only `--region` there needs the index
* `<CALLS_FILE>` — Rastair's calls: which positions are CpGs, and the phase sets

   Either the BED file `call --bed` writes, compressed and indexed with tabix, or the VCF/BCF `call` writes, compressed and indexed (`.vcf.gz` or `.bcf` with its `.csi`).

   Given a VCF or BCF, reads are also tagged with the haplotype they come from: `HP` (1 or 2) and `PS`, the phase set of the heterozygous variants the read pair shows. A BED file holds no phase, so reads keep the `HP` and `PS` they have.

###### **Input Options:**

* `-r`, `--fasta-file <FASTA_FILE>` — Path to sorted and indexed (via samtools faidx) FASTA file. Can be bgzip compressed, but requires both a gzi index and a fai index
* `-l`, `--region <REGIONS>` — Restrict processing to specific genomic regions.

   Accepts either space-separated region strings or a single BED file: - Region strings: `chr`, `chr:start`, `chr:start-end` (1-based inclusive) - Multiple regions separated by whitespace: `"chr1 chr2:100-200"` - BED files with `@` prefix: `@targets.bed`

###### **Output Options:**

* `-o`, `--output <OUTPUT>` — Output file

  Default value: `-`
* `--compression-level <COMPRESSION_LEVEL>` — BGZF compression level of the output, from 0 (uncompressed) to 12 (smallest, slowest). Higher levels cost the compression threads (`-@`) more time; samtools writes 6

  Default value: `1`

###### **Processing Options:**

* `-@`, `--threads <THREADS>` — Number of threads: `N - 1` rewrite records and `N` more compress the output, as `samtools view -@ N` does; three more read and inflate the input

  Default value: `18`



## `rastair bam legacy`

Write BAM with "legacy" XR/XG/XM tags, compatible with tools like DRAGEN and Bismark

**Usage:** `rastair bam legacy [OPTIONS] --fasta-file <FASTA_FILE> <BAM_FILE> <CALLS_FILE>`

###### **Arguments:**

* `<BAM_FILE>` — Path to a BAM or CRAM file: sorted and indexed for `call` and `per-read`; `bam` takes any order, and SAM, and only `--region` there needs the index
* `<CALLS_FILE>` — Rastair's calls: which positions are CpGs, and the phase sets

   Either the BED file `call --bed` writes, compressed and indexed with tabix, or the VCF/BCF `call` writes, compressed and indexed (`.vcf.gz` or `.bcf` with its `.csi`).

   Given a VCF or BCF, reads are also tagged with the haplotype they come from: `HP` (1 or 2) and `PS`, the phase set of the heterozygous variants the read pair shows. A BED file holds no phase, so reads keep the `HP` and `PS` they have.

###### **Input Options:**

* `-r`, `--fasta-file <FASTA_FILE>` — Path to sorted and indexed (via samtools faidx) FASTA file. Can be bgzip compressed, but requires both a gzi index and a fai index
* `-l`, `--region <REGIONS>` — Restrict processing to specific genomic regions.

   Accepts either space-separated region strings or a single BED file: - Region strings: `chr`, `chr:start`, `chr:start-end` (1-based inclusive) - Multiple regions separated by whitespace: `"chr1 chr2:100-200"` - BED files with `@` prefix: `@targets.bed`

###### **Output Options:**

* `-o`, `--output <OUTPUT>` — Output file

  Default value: `-`
* `--compression-level <COMPRESSION_LEVEL>` — BGZF compression level of the output, from 0 (uncompressed) to 12 (smallest, slowest). Higher levels cost the compression threads (`-@`) more time; samtools writes 6

  Default value: `1`

###### **Processing Options:**

* `-@`, `--threads <THREADS>` — Number of threads: `N - 1` rewrite records and `N` more compress the output, as `samtools view -@ N` does; three more read and inflate the input

  Default value: `18`



## `rastair convert`

Convert between different file formats

**Usage:** `rastair convert [OPTIONS]`

###### **Filter Options:**

* `--bed-include-empty` — Include CpG positions with zero coverage

   This can be useful to get a complete list of CpG positions in the output BED file. Note that this requires the input data to contain a complete list of CpG positions, e.g. by using the `--all --cpgs-only` options when calling methylation.

###### **Input Options:**

* `-i`, `--input <INPUT>` — Input file

  Default value: `-`
* `-f`, `--input-format <INPUT_FORMAT>` — Input file format, guessed from file extension if not specified

  Possible values:
  - `vcf`:
    Text-based VCF format (.vcf)
  - `vcf-compressed`:
    Compressed text-based VCF format (.vcf.gz)
  - `bcf`:
    Binary VCF format (.bcf)


###### **Output Options:**

* `-o`, `--output <OUTPUT>` — Output file

  Default value: `-`
* `-F`, `--output-format <OUTPUT_FORMAT>` — Output file format, guessed from file extension if not specified

  Possible values:
  - `vcf`:
    Text-based VCF format (.vcf)
  - `bcf`:
    Binary VCF format (.bcf)
  - `vcf-compressed`:
    Compressed text-based VCF format (.vcf.gz)
  - `bed`:
    Regular BED file, usually `.bed`
  - `bed-gz`:
    BGZIP compressed file, usually `.bed.gz`

* `--bed-counts <BED_COUNTS>` — Which reads the `unmod` and `mod` columns of a BED output count

   `adjusted` reads them from `DPM5mC` and `ADM5mC`, `raw` from `M5mC_Strands`. A VCF written by Rastair 2.2 or earlier holds the raw counts in all three, so its BED has raw counts either way.

  Default value: `adjusted`

  Possible values:
  - `adjusted`:
    Reads of the alleles that carry the CpG, the ones `beta_est` describes
  - `raw`:
    All reads as observed, including those of a variant that reads like a methylated base (the counts of Rastair 2.2 and earlier)


###### **Processing Options:**

* `-@`, `--threads <TOTAL_THREADS>` — Total number of threads to use (e.g. for parallel compression)

  Default value: `18`
  [env: `RASTAIR_THREADS`]



## `rastair mbias`

Measure methylation by distance from the read ends (M-bias)

Prints the `--nOT` and `--nOB` arguments for `rastair call` that mask the read ends where methylation is biased, measured from each read's own ends as `call` applies them. `--table` writes the measurements.

**Usage:** `rastair mbias [OPTIONS] --fasta-file <FASTA_FILE> <BAM_FILE>`

###### **Arguments:**

* `<BAM_FILE>` — Path to a BAM or CRAM file: sorted and indexed for `call` and `per-read`; `bam` takes any order, and SAM, and only `--region` there needs the index

###### **Filter Options:**

* `-f`, `--include-flags <INCLUDE_FLAGS>` — Include reads that match all of these bit-flags

  Default value: `3`
* `-F`, `--exclude-flags <EXCLUDE_FLAGS>` — Exclude reads that match any of these bit-flags

  Default value: `3852`
* `-q`, `--min-mapq <MIN_MAPQ>` — Minimum mapping quality to consider a read

  Default value: `1`
* `-Q`, `--min-baseq <MIN_BASEQ>` — Minimum base quality to consider a base

  Default value: `10`
* `--unpaired` — Enable unpaired mode, as for `rastair call`

   Unpaired reads are accepted and strand assignment uses only the read's alignment direction (forward=OT, reverse=OB).

###### **Input Options:**

* `-r`, `--fasta-file <FASTA_FILE>` — Path to sorted and indexed (via samtools faidx) FASTA file. Can be bgzip compressed, but requires both a gzi index and a fai index
* `-l`, `--region <REGIONS>` — Restrict processing to specific genomic regions.

   Accepts either space-separated region strings or a single BED file: - Region strings: `chr`, `chr:start`, `chr:start-end` (1-based inclusive) - Multiple regions separated by whitespace: `"chr1 chr2:100-200"` - BED files with `@` prefix: `@targets.bed`
* `--calls <CALLS>` — BED file `rastair call` wrote, to count de-novo CpGs too

###### **Output Options:**

* `--table <TSV>` — Write methylation per strand, read and distance from each read end

   A tab-separated table with the columns `strand`, `read` (`R1`/`R2` as in `--nOT`/`--nOB`), `end` (`5p`/`3p`), `distance` (0 is the last base of the read at that end), `methylated`, `unmethylated`, `beta`, `ci_low` and `ci_high` (99.9% Clopper–Pearson).

###### **Processing Options:**

* `--guess-read-orientation` — Guess OT/OB read orientation from mismatch motifs, as for `rastair call`
* `--segment-max-length <SEGMENT_MAX_LENGTH>` — Maximum length of a segment in bases

   Used for splitting work between threads. Between 1,000 and 1,000,000.

  Default value: `100000`
* `-@`, `--threads <THREADS>` — Number of threads to use. Will use all available threads when not specified

  Default value: `18`



## `rastair qc`

Generate a QC report

This will produce a `qc_report.html` file with M-bias, V-bias, GC/CpG bias and off-target conversion plots.

Please note that this is currently implemented as an R script. Unless you're using the official Docker image, you need to install R and the necessary packages yourself.

**Usage:** `rastair qc [OPTIONS] --reference <REFERENCE> <BAM_FILE>`

###### **Arguments:**

* `<BAM_FILE>` — Path to a sorted and indexed BAM or CRAM file

###### **Filter Options:**

* `-l`, `--region <REGION>` — Genomic region
* `--include-flag <INCLUDE_FLAG>` — Include bitflag as integer

  Default value: `3`
* `--exclude-flag <EXCLUDE_FLAG>` — Exclude bitflag as integer

  Default value: `3852`
* `--read-length <READ_LENGTH>` — Read length as integer, for the GC/CpG bias windows

   The longest read when not set.

###### **Input Options:**

* `-r`, `--reference <REFERENCE>` — Path to the indexed reference FASTA file

###### **Options:**

* `--r-script-dir <R_SCRIPT_DIR>` — Override directory to find R scripts

   When not set, tries to look for `$rastair_path/scripts` and `./scripts`
  [env: `R_SCRIPT_DIR`]

###### **Output Options:**

* `--output-prefix <OUTPUT_PREFIX>` — Output path prefix

  Default value: `.`

###### **Processing Options:**

* `--no-vbias` — Do not generate V-bias plots (faster)
* `--no-gc` — Do not generate GC/CpG bias plots
* `--no-off-target` — Do not estimate off-target conversion
* `--rastair-path <RASTAIR_PATH>` — Path to rastair executable

  Default value: `rastair`
* `--threads <THREADS>` — Number of threads to use

  Default value: `1`
* `--wgbs` — Treat the input as inverted, i.e. mod=unmod and unmod=mod



## `rastair license`

Show license -- rastair is licensed under a non-commercial use licence

**Usage:** `rastair license`



<hr/>

<small><i>
    This document was generated automatically by
    <a href="https://crates.io/crates/clap-markdown"><code>clap-markdown</code></a>.
</i></small>
