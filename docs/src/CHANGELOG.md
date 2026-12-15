# Changelog

This is the changelog for Rastair 2.

## Unreleased

Calling:

- The model's feature rows are written from one strand per site, so a variant and the same variant read from the other strand get the same score; `PIR` counts from a read's 5′ end as sequenced. Both bundled models are retrained, also with the overlapping-mate and pair-HMM read-count changes below (the TAPS one provisionally, on another NA12878 TAPS library): on chr20 and chr12 of HG001 they make 0.1–4.2% fewer SNV errors than the same recipe trained without the three on 11 of 12 sets, and 0.04% more on the twelfth.
- `MQ0` counts the reads at a position that only their MAPQ of 0 keeps out of the pileup. Under the default `-q 1` it was always 0, as was the model feature built from it.
- The bundled model is retrained on a deeper library (53x), read at four depths from 5x to its own, on sites drawn across GIAB's difficulty categories. On HG001 (the autosomes not trained on, bwa-mem3 alignments), SNV errors fall by 4% at 5x and 10x, 2% at 15x and 3% at 29x; indels are unchanged.
- A second model, trained on Illumina 5-base data, is built in: `--model 5base` selects it, `--model taps` (the default) the TAPS one, and any other value is a model file. On a 5-base HG001 library it makes 60% fewer SNV errors than the TAPS model at 49x, 47% fewer at 30x and 3% fewer at 10x.
- The model features count reads relative to the run's depth (the median depth of 64 index bins spread over the alignment file, measured once before calling, so neither `-l` nor where segments are cut changes a call): `pos_mapq0_rel`, `pos_depth_rel`, `ev_margin_rel`, `ev_ad_ref_rel` and `ev_ad_alt_rel` replace the raw counts, so a model reads a library of another depth alike.
- `ml train` reads every BAM at four depths spaced log-evenly from 5x to the BAM's own, keeping a nested share of its read pairs, and samples sites, each with its rows at every depth: `--n-positive` and `--n-negative` count sites. A model trained at one depth made twice the false SNVs at a third of it.
- `ml train` spreads each class's sites over difficulty categories in proportion to how often it met them, positives at least a twentieth of the draw in each: `--difficult-regions NAME=BED` names a category (GIAB's stratifications, for example), and without any it derives `low_mappability`, `repeats` and `extreme_gc` from the reads and the reference. This replaces the twentieth of low-mappability examples drawn on top.
- `ml train` grows 200 trees per forest by default instead of 800: the bundled models are a quarter of the size, and each makes 0.0–0.6% more SNV errors than its 800-tree version. The 800-tree models are published separately.
- `ml train --min-samples-leaf` takes effect: the forest library ignored it, and grew every leaf to one sample. Its default is now 1, the trees the bundled models have always had; leaves of 10 halve a model for 1–5% more SNV errors from 20x up.
- Read pairs linking a biallelic homozygous alternate SNP or indel to independent heterozygous markers can correct its genotype to heterozygous. The linked likelihood must favour one alternate copy by at least tenfold over both homozygotes. Markers in separate phase blocks contribute together, each block oriented on its own. An SNP at a column more than twice the run's depth keeps its genotype: there a collapsed duplication is likelier than a hidden allele.
- The same linked fragments can revise an unphased indel's genotype in any direction: an uncalled indel becomes `0/1`, a het becomes `0/0` or `1/1`, or two lengths at one position become one `1/2`. In long repeats PCR stutter makes read counts ambiguous, but stutter falls on both chromosomes and an allele on one. The linked likelihood must favour the new genotype by at least tenfold over every other, which the reads alone do not. On HG001, indel F1 rises from 0.98146 to 0.98248 at 30x and from 0.91279 to 0.91561 at 10x, with SNV calls unchanged.
- Where two overlapping mates cover a position, the one with the higher base quality there is counted, read 1 when the qualities are equal, whether or not they show the same base. Read 1's base was counted whatever its quality where they disagreed, and the mate further left where they agreed, which is the other mate when the same molecule is read from the other strand.
- Where the pair-HMM scores SNVs without an indel candidate, its read counts (the model features `ev_ad_ref_rel` and `ev_ad_alt_rel`) leave out every read of a strand on which TAPS can turn one allele into the other: OT at a `C>T` in a reference CpG, where a methylated reference reads as the alt, and the converting strand at an SNV that makes a CpG, where a methylated alt reads as the reference. The methylated ones among those reads were counted for the wrong allele.
- With `--conversion-efficiency 0`, no strand is left out of those read counts: TAPS then converts no methylated `C`, so methylation turns no allele into another.
- Pileups are read by [seqair](https://github.com/Softleif/seqair) instead of htslib.
  Along with some other changes, this should be another great performance improvement for Rastair.
- `call` calls indels in every run, with a TAPS-aware pair-HMM instead of the ML model; `--experimental-indels` is gone, and the bundled model no longer contains indel models.
  Indels at most 20 bp apart, or in one tandem repeat of three copies or more (so both ends of a long repeat), are called together, against haplotypes carrying every combination of them, with positions showing a nearby SNV left open.
  A cluster is scored on the reads over the bases its candidates change, not over every column it chains: a read starting inside a repeat bounds its length only from below and often carries the slipped flank as a soft clip, and such reads pushed a two-allele call to homozygous, or a homozygous deletion to two alleles.
  An indel allele needs at least 5% of the column's depth, besides `--min-indel-ao`, to be scored.
- The pair-HMM scores both reads of a pair as one fragment, drawn from one haplotype, where it scored only the read reaching further: the other read's bases count, and a pair whose reads each cover one of two candidates links them.
  Where the reads overlap they are registered against each other from their bases and joined into one read at that offset, adapter bases left out; a base both reads show is scored at their combined quality (their sum plus 5, up to Q38, when they agree, the difference for the better base when they disagree), so each base of the molecule counts once; an overlap whose bases fit another offset about as well (as inside a tandem repeat), one too short to check or disagreeing, and reads whose aligned bases run past each other's start are not joined, and the read covering more of the candidates and their repeat is scored (of two alike, the one reaching further). A joined read longer than either read is scored in two pieces, cut at the edge of the overlap further from the candidates, so that no piece is longer than a read. `--keep-overlapping-reads` scores both reads whole instead.
- A cluster scores up to four indel alleles, not three: in a repeat tract the aligner's stutter spellings and the TAPS twins of one event took the slots, and a real fourth allele was never scored.
- An insertion's bases are spelled from the strand TAPS does not convert at each CpG: a methylated CpG inside an insertion was counted as `TG` on OT reads and `CA` on OB reads, two candidates that split the reads and were written as the converted sequence, so about half of the insertions carrying a CpG were missed.
- When conversion shifts an indel's CIGAR placement differently on OT and OB, `call` reconstructs the shared genomic allele and scores it alongside the observed placements. This can recover an allele even when neither strand's CIGAR spells it directly.
- An SNV and an indel at one position can sit on the same haplotype, as a complex allele often is spelled; reads carrying both were charged against every haplotype.
- An indel record's `GT` is the likeliest genotype of its own `PL` among those carrying a called allele, so `GT`, `GQ` and `PL` agree.
  Its `AD` counts the reads that favour the record's reference and each of its alleles, and `DP` those plus the reads of another allele at the same position; a read that fits two alleles about equally counts for neither.
- Removed `--min-indel-depth`, `--indel-error-rate`, `--indel-max-mismatches` and `--indel-end-of-read-cutoff`.
- The pair-HMM expects PCR stutter as often as TAPS libraries show it: in homopolymers of 6–9 bases 10–20 times less often than before, in dinucleotide and longer repeats more often, deletions more than insertions; a slipped read is priced at the tract's length in the sample rather than in the read.
  Indel F1 rises by 0.004–0.006 at 10x–26x (insertions and deletions alike) and stays put at 73x.
- An indel that makes or holds a methylated CpG is often aligned at a different place on each strand, so that no read spells it (`CAT>C` at `GACATGTG` reads as deleting `AC` on the top strand and `TG` on the bottom one). A candidate only top-strand reads carry and one only bottom-strand reads carry that the two strands' conversions turn into one indel are scored as that indel, with the reads of both; where reads spell it too, a spelling of three reads or more is dropped.
  Indel F1 rises by 0.0005–0.0016 for insertions and 0.0006–0.0022 for deletions on all seven of our sets (10x–73x); missed indels with a CpG within 3 bp fall by 5–16%.
- A read whose alignment writes an indel beside a mismatch that a methylated CpG of another indel explains is counted for that indel: deleting the `A` of `CAG` makes `CG`, which methylated top-strand reads show as `TG` and the aligner writes as the `C` deleted with an `A>T` mismatch. On chr20 and chr12 of HG001, indel F1 rises by 0.0017–0.0026 on two TAPS libraries at full depth and 10x, with 356 more true and 216 fewer false indel alleles over all sets, and is unchanged on 5-base.
- An indel allele that some fragments spell or read as it under TAPS, but too few to reach the floor, is recounted over every fragment near it: a true indel's second fragment often holds it in a soft clip, as mismatches, or ends inside its repeat, so the aligner writes no indel. Each fragment that fits the allele better than the reference by `--indel-recount` (log10, default 3.5; `off` turns the recount off), its MAPQ / 10 capping that, counts as support. It applies where the floor is `--min-indel-ao` at both the run's median depth and the column's, up to 40x at the default; an allele overlapping one that reached the floor is not recounted, and a recounted one never takes a spelled allele's place in its cluster.
  On chr20 and chr12 of HG001 (TAPS and 5-base, three libraries), indel F1 rises by 0.005–0.008 at 10x (insertions by 0.006–0.011, deletions by 0.004–0.007) and by 0.0004–0.0009 at 20x; libraries deeper than 40x are unchanged, and SNV calls do not move.
- In dinucleotide repeats a read that slipped by two or more units is expected as often as libraries show it, where it was priced about ten times too rare; indel F1 rises by up to 0.002 at 26x, stays put at 73x and falls by 0.0006 at 10x.
- Homopolymer slips of two or more bases are expected as often as libraries show them, and insertions and deletions each at their own rate in homopolymers and dinucleotide repeats. Deletion F1 rises by 0.004–0.012 at 26x and 1 ng and by 0.002 at 10x, and stays put at 73x; insertion F1 moves by −0.001 to +0.003. Hets in homopolymers of 13 or more are called homozygous a little more often. `call` takes up to 7 % more CPU.
- The `indel_strand` FILTER is replaced by `low_indel_qual`.
- The pair-HMM also re-scores the model's SNV candidates: alts the model scores at 0.005 or more, the two it scores highest at a position, are scored against the haplotypes, and a second set of forests in the bundled model scores them again with that evidence. On by default; `--snv-engine=false` scores with the first forests alone.
- SNV genotypes come from the same pair-HMM; the read-count genotyper is gone. An SNV's `GT` is the likeliest genotype of its own `PL` among those carrying a called alt, so `GT`, `GQ` and `PL` agree.
- Each SNV candidate is scored by the pair-HMM together with its nearest neighbours within 20 bp, on either side. Runs of more than three candidates were cut left to right, so an SNV's `GQ` and `PL` depended on where the cut fell: one scored beside a linked neighbour has `0/0` far less likely than one scored alone.
- An SNV alternate is called only when the model passes it and the pair-HMM's genotype holds a copy: when the model passes two alternates but the genotype holds one, when it passes a third, or when the pair-HMM could not score it (an `N` reference, no usable read), it is not in the passing record; under `--all` it is written separately with the new `no_genotype_copy` FILTER.
- Two called SNVs next to each other that form a CpG (`TA>CG`) are a de-novo CpG, for genotyping, methylation and `CPGnovo` alike, when the pair-HMM puts the two on the same allele. A called SNV makes no CpG with a reference neighbour whose own called SNV the pair-HMM puts on the same allele (`TG>CA`, `CA>TG`).
- A reference CpG that the called SNVs leave on no allele (a homozygous `C>T` or `G>A`, a `1/2`, or a `C>T` and `G>A` on different alleles) has no `M5mC`. Both its positions are still written, as reference CpGs with an empty `M5mC` and the new INFO flag `CPGlost`. They were written as `M5mC` 0 under a homozygous SNP and often as 1 for the split pair.
- At a het CpG, `M5mC` subtracts the reads a het `T` (or `A`) explains only where that allele has the CpG partner beside it, as the pair-HMM phases them. A half-methylated `TA>CG` on one allele, or a reference CpG whose `C>T` and `G>A` are on the same allele, was written as β 0.
- A heterozygous `C>T` and `G>A` at the two positions of a CpG that no phase block or pair-HMM cluster phases are taken to read `CG` and `TA`, so neither side's `M5mC` subtracts reads. The CpG was kept, yet its methylated reads were also halved, as if the variant's `T` sat beside the `G`.
- A called insertion that puts a `C` before a reference `G`, or a `G` after its reference `C` anchor, makes a de-novo CpG as a called SNV does: the reference base gets `CPGnovo` and an `M5mC` from the reads whose neighbour is the inserted base, and the model scores a `G>A` or `C>T` there as methylation, not as an SNV. Such a site's methylation was called a PASS `G>A` or `C>T`. A deletion joining a `C` and a `G` makes no CpG yet.
- `call` links heterozygous variants that share read pairs into phase blocks, written as phased genotypes (`0|1`) with new `PS` and `PQ` FORMAT fields; each block has its own `PS`. Each read's vote comes from the pair-HMM's likelihoods, so a converted read at a CpG casts none. `--phase-min-switch-quality` sets where a block is cut.
- With `--gpu`, the pair-HMM scores on the GPU as well; the calls are the same as on the CPU.
- After a GPU failure (an error, a crash of the inference thread, or fewer scores than it was sent), the region and the rest of the run are scored on the CPU. An alt whose features cannot be computed is left unscored (`low_ml_score`).
- Removed `--no-ml`. Without the model the pair-HMM had to decide every SNV, which was slower than the model (2.6x the wall time at 26x) and less accurate (−0.04 SNV F1 at 26x, −0.07 at 10x).
- The model alone decides which alleles pass. Removed the hard thresholds `--v-min-depth`, `--m-vaf-min`, `--m-min-depth`, `--m-bq-ratio-min`, `--m-read-position-min`, `--m-read-position-max` and the four `--cpg-novo-min-*` options, and their FILTER codes (`lowDp`, `m_vaf`, `m_bq_ratio`, `m_pos`, `dnCpG_*`). Rejected records under `--all` carry `pre_ml` or `low_ml_score`, and one with too little evidence to score no longer carries both.
- `--m-max-coverage` stays, and a methylation candidate (a `C>T` at a CpG's `C`, a `G>A` at its `G`) that more reads show is rejected as `m_highDp` whatever the model scores it. It was a FILTER code next to the model's verdict, so such an alt could pass.
- The default `--ml` threshold is 0.4 instead of 0.5, which recovers SNVs at low depth (+0.0024 SNV F1 at 10x) and is neutral at 26x and 73x.
- `--ml` below 0.005 is an error: an SNV is called only with the pair-HMM's genotype, and the pair-HMM scores only alts the model scores that high.
- `ml train` and `call` score the same rows: training skips the alts `call` filters before the model and rows with an infinite feature, and both take a neighbouring column only when it is the adjacent position.
- Three of the model's features at a CpG's neighbour read the wrong strand or column: at a de-novo `X>G` CpG both β features read the strand that shows no methylation there, at a reference CpG's `G` the β was 1−β, and the neighbour's alt score weighed its reference reads by this position's base quality.
- The model's β feature at a de-novo CpG counts the converted reads also where they read as the reference: it was 0 at every `T>C` and `A>G` de-novo CpG.
- The bundled model is retrained on the fixes above and the pair-HMM's evidence, in a flat file format: a model trained with an earlier version cannot be loaded and has to be retrained with `rastair ml train`.
- `ml train` no longer accepts `--ml-features`; the standard features are the only set.
- `ml train` takes one or more BAMs before the truth VCF, pooled into one training collection, so one library down-sampled to several depths trains one model.
- `ml train` keeps the population's class ratio in the calibration holdout when the training draw has taken every site of a rare category: such a category shrank the holdout to one row per class. Training stops with an error when the holdout has fewer than two sites of either class, instead of writing a model calibrated on one.
- A mapping quality of 255 ("not available" in the SAM spec) counts as 60 in `MQ`, `AMQ`, the model's features and the pair-HMM; it counted as a near-certain mapping. The per-read BED still writes 255.
- `--max-coverage` counts the reads that pass the flag, mapping-quality and tag filters, so a pileup of MAPQ 0 reads cannot crowd out the usable ones; `0` means no limit.
- `--require-tags` compares the value as the tag's SAM type: integers and floats by value (`NM=0` matches `NM:i:0`), strings exactly. It compared every tag as a string, so a typed tag such as `HP:i:1` matched no read.
- With `--guess-read-orientation`, an aligned base outside the reference window is skipped, as `per-read` does; it discarded the read's whole guess, so reads longer than the segment overlap fell back to their flag strand.
- New `--rescue-soft-clip-cpg`: a single soft-clipped base that is the missing partner of a reference CpG is counted as a normal observation.
- New `--segment-max-bytes`: a segment whose index-estimated size exceeds this budget is read in smaller pieces.
- `--segment-max-length` accepts 1,000 to 1,000,000; 0 made `per-read` and `bam` allocate without bound.
- Removed `--linear-dedup-threshold`: it only tuned the htslib pileup path.

Output:

- The `GL` and `GC` FORMAT fields are replaced by the standard `GQ` (Integer, capped at 99) and `PL` (`Number=G`), which vcfeval, hap.py, GLnexus and imputation tools read. Both come from one vector, the record's genotype likelihoods over its own alleles: `GQ` is the chance the written genotype is wrong among all of them, `0/0` included, so a genotype the reads doubt says so; a two-alt record has one `GQ` over its six genotypes. A reference-only record has no `PL`, and its `GQ` is the chance it is het or hom-alt, from its reads. The BED `gt_p_score` column repeats `gt_conf_score`, which takes the `GQ`. `--vcf-format-fields GL` and `GC` are errors.
- A position with no reads to weigh (an uncovered CpG under `--all`) is written `./.` with no `GQ` or `QUAL`, instead of a confident `0/0`; `call --bed` and `convert` write its `GQ` as 0.
- The `0/0` `GQ` at the partner of a de-novo CpG candidate weighs the CpG's reads only once that candidate is called; at the partner of a rejected candidate every read weighs, as anywhere else.
- `QUAL` is the confidence of whatever decided the record: the model's score for an SNV record, the pair-HMM's margin for an indel record (a likelihood ratio, not a probability), and for a reference-only record its `GQ` instead of a constant 99.
- `ML` is `.` for an alt the model did not score, instead of 0.
- Multi-allelic records list their `ALT` alleles by read depth, deepest first.
- `M5mC` (and `DPM5mC`, `ADM5mC`) are written exactly where `CPG` or `CPGnovo` is set ([#12](https://github.com/bsbludwig/rastair/issues/12)).
- Reference-only records (`ALT=.`) are only written at CpG and de-novo CpG positions.
- `M5mC`, `DPM5mC` and `ADM5mC` hold one value per CpG a position takes part in, the reference CpG first and the de-novo one second. A reference CpG without reads dropped its slot, so the de-novo CpG's β was read as the reference one's.
- A CpG that no read shows has no β: `M5mC` is `.` and the BED `beta_est` is empty, instead of 0, so averaging no longer counts it unmethylated. `DPM5mC` and `ADM5mC` stay 0. `bam` and `per-read` read such a BED row as a CpG without a β.
- The unmodified and modified counts of `M5mC_Strands` and the BED `unmod` and `mod` columns are the reads β is computed from, those whose neighbour in the read is the CpG partner. They counted every read with that base on the strand, so β could not be recomputed from them.
- `M5mC_Strands` is `0,0,0,0` at a position that is no CpG, next to a de-novo candidate that was not called, and at a de-novo CpG it counts the side the called alt creates.
- Whether the sample has a CpG beside a variant follows the written genotypes, so both positions of a CpG agree on it. It followed the pair-HMM's reading of the two positions, which can differ from the genotypes. Beside a homozygous variant that removes a CpG (a `1/1` `C>T`, say), the other position could still report a β and reads; it is now `CPGlost` too. A CpG that the genotypes leave on an allele (a `0/1` beside a `0/0`) could be `CPGlost`, and one that they create (a `1/1` `A>G` after a `0/1` `C>T`) could be missing; both are now reported. Few positions change, mostly in collapsed repeats, where reads of several copies pile up.
- **Breaking:** `DPM5mC`, `ADM5mC` and the BED `unmod` and `mod` columns count the reads of the alleles that carry the CpG, so that tools working on read counts (most differential methylation tools) can use them. At a heterozygous variant that reads like a methylated base (a `C>T` at the `C`, a `G>A` at the `G`) they leave out the reads expected from the variant allele, as β does; they counted all reads there, so `mod / (unmod + mod)` overstated the methylation. No other position changes. Counts are whole reads and β is not rounded, so at such a position with an odd depth the two can differ by up to half a read. `M5mC_Strands` still counts the reads as observed, and `--bed-counts raw` (`call` and `convert`) writes those to the BED. `convert` of a VCF written by an earlier version writes that version's counts either way.
- `--all` reports every reference CpG, also those without coverage and also without `--cpgs-only`; with `--cpgs-only` it reports the de-novo CpGs that were called, not the rejected candidates. `call --bed-include-empty` is gone: `--all` writes the uncovered CpGs to the BED as to the VCF.
- CpG-only output (`-c`, or `--bed` alone) reports exactly the CpGs of a full run: it does the work of a full run and drops the other records only when writing. It writes no indel records.
- `convert` no longer accepts `--error-model`, `--all`, `-c`/`--cpgs-only` and `--bed-ml`, which it never used.
- `convert` takes `M5mC` as the VCF writes it; it set it to 0 at a CpG with a heterozygous C>T or G>A SNV. It writes one BED row per position, also from an `--all` VCF, which gave duplicates.
- `convert` writes the `strand` of the CpG a BED row measures, as `call --bed` does: `.` where the sample has lost the reference CpG, and the de-novo CpG's strand where only that one has a β. It wrote the reference CpG's strand at every reference CpG position.
- Removed the MessagePack output format and the `view` subcommand.
- `call` writes a CSI index next to a `.vcf.gz` or `.bcf` output.
- `bam` replaces existing `XM`, `XR` and `XG` tags instead of failing ([#15](https://github.com/bsbludwig/rastair/issues/15)).
- `bam` takes the VCF or BCF that `call` writes as its calls, besides the BED file, and then also tags each read pair with its haplotype: `HP` (1 or 2) and `PS`, from the phased heterozygous variants the pair shows. A converted base at a CpG and a read ending inside an indel's repeat cast no vote.
- `per-read` no longer writes duplicate rows ([#18](https://github.com/bsbludwig/rastair/issues/18)).
- `bam` annotates a CpG whose BED β is 0. It took every such row for an SNP, so a fully unmethylated CpG had no `XM` (`z`), and a CpG whose few methylated reads round β to `0.00` lost their MM/ML entries. A BED row is a lost CpG only where its strand is `.` or its genotype has no copy of its side's base.
- `bam` and `per-read` take a read's base at a CpG as methylation evidence only on the strand that converts the side of the row's BED strand, and only when the read's neighbouring base is the CpG partner (a `G` after the `C`, a `C` before the `G`): as β takes a read. They took the base alone, on both strands: at a heterozygous `C>T` in a CpG, `bam` tagged the variant's `T` reads methylated and standard mode rewrote them to `C`, erasing the variant, and the variant chromosome's reads at the CpG's `G` were tagged unmethylated. An OT read ending on the CpG's C, or an OB read starting on its G, is no longer annotated there, nor is any read at a lost CpG (BED strand `.`).
- Where the genotype has the converted base as an allele (`C/T` at a CpG's `C`, `A/G` at its `G`), `bam` and `per-read` annotate every unconverted read and a converted read with probability β / (1 + β), drawn by the read's name, so the methylated reads add up to the BED's estimated `mod` count on average. They annotated every converted read methylated.
- `bam`'s calls from a VCF or BCF are those of the BED rows `convert` makes of it (records with `DP=0` included), so a VCF and the BED `convert` makes of it give the same tags. A VCF record's side could disagree with its BED row.
- `bam standard` writes `MM` in explicit mode (`C+m?`, `G-m?`), listing the bases `XM` annotates with an `ML` of 255 (methylated) or 0 (unmethylated). It listed the methylated bases only, so readers such as modkit counted every other `C` of the read, at a CpG or not, as unmethylated.
- `per-read`'s `mod_denovos` and `unmod_denovos` go by each read's base, like `mod_cpgs`, `unmod_cpgs` and `bam`'s tags: `T` or `C` on an OT read, `A` or `G` on an OB read. They listed every read covering a de-novo CpG by the site's β (methylated above 0.5), whatever its base or strand.
- `per-read`'s `num_cpg` counts the de-novo CpGs a read shows as well, and `num_mod` the methylated ones, so a read whose only CpGs are de-novo is written without `--all-reads`. Both counted reference CpGs only.
- `bam` reads its input front to back with [seqair](https://github.com/Softleif/seqair) and writes every record, in input order: the unplaced unmapped reads at the end of a sorted BAM (`*` in `samtools idxstats`) were dropped. It needs no index, and reads unsorted input too, but slowly (sort by coordinate first); `--region` reads a BAM, SAM or CRAM through its index and writes a read overlapping two regions once. `--segment-max-length` is gone from `bam`.
- `bam` tagged a read reaching past the end of a 10 kb segment only up to that end, so `XM` and `MM`/`ML` missed its CpGs beyond it.
- A record that is not valid BAM stops `bam` with an error naming it; such a read was skipped with a warning.

Regions:

- A `--region`'s first base is processed (it was skipped, as was the first base of a whole contig), and a G on a region's first base sees the base before it, so a CpG there is found.
- Overlapping or adjacent `--region`s are merged; they were processed, and written, twice.
- A region BED line with fewer than three fields is an error with its line number, like a line with a bad number; it was skipped.
- A BAM contig missing from the FASTA (a decoy or alt contig) is skipped instead of failing the run; one a `--region` names is still an error.

Running:

- The global `--no-license-notice` flag keeps the research-use license notice out of the log.
- `call` warns when the alignment's header has `_alt` contigs but none carries the `AH` tag that bwa writes when it aligns ALT-aware: reads in the regions those contigs copy then likely have mapping quality 0, and their variants are missed. See [Before you start](examples.md#before-you-start).
- Progress is shown in the terminal tab/taskbar (OSC 9;4) in terminals that support it, e.g. Windows Terminal, Ghostty, WezTerm, iTerm2 and Konsole.
- `call`, `per-read` and `bam` write their outputs (and indices) as `<name>.partial` and rename them only when the run succeeded, so a file under its final name is always complete.
- A crash (panic) in any thread, or an error writing the output, stops the run instead of processing the remaining segments; output files are still closed properly, also when the writer itself crashed.
- `call` and `per-read` skipped a segment that failed to process and exited successfully, leaving a gap in the output. They still process all other segments, but exit with an error that says how many segments failed.
- `call`, `per-read` and `bam` no longer accumulate finished segments without limit behind a slow one (deep coverage, a repeat); at most four segments per thread wait to be written.
- Rastair no longer links htslib: `per-read`, `convert`, `verify`, `ml train` and the calls VCF of `bam` are read with [seqair](https://github.com/Softleif/seqair) 0.11.1, like the pileups, and the tabix index of a BED output is written with noodles. Outputs are unchanged. Building needs Rust 1.100.1.
- `per-read` and `bam` need the `.fai` index of the reference, as `call` does; htslib built a missing one on the fly. The error says how to make it.
- `convert`, `verify` and `ml train` stop on a VCF record that cannot be read, instead of skipping it with a warning.
- `convert` between VCF and BCF reads, copies and compresses on `--threads` threads in all (2.8M records, BCF to VCF.gz at `-@ 8`: 0.5 s instead of 4.2 s, output identical), and names the record it fails on, such as one whose INFO key the header does not declare, also from stdin.
- `convert` between VCF and BCF writes a CSI index next to a `.vcf.gz` or `.bcf` output, and writes both under a `.partial` name until it has succeeded, as `call` does.
- `convert` reads the genotype of a phased `GT` in a VCF older than 4.4 (`0|1`); it wrote the reference allele twice to the BED.
- `bam -@ N` compresses its output on `N` threads instead of 3, which had capped it: chr12 at 26x takes 5.7 s instead of 6.9 s at `-@ 8`.
- `bam --compression-level` sets the output's BGZF level, 0–12; it stays 1 by default.
- `bam` and `per-read` stop with an error naming the line when the BED calls file has a line that is not Rastair BED (a VCF under a BED's name, say), instead of warning per line and writing output without methylation tags.
- Crashes and internal errors end with a link to open a pre-filled GitHub issue, with the error, Rastair's version and the region being processed. With `--verbose`, only crashes and internal errors show a backtrace.
- `stutter` counts the same tracts whatever `--segment-max-length` is: it skipped the first 1,000 bases of every segment and the reads starting before a segment, so 1 kb segments found no tracts, and it counted two overlapping tracts once each where a segment boundary fell between their starts. On chr20 of a TAPS library it finds 1% more tracts; the slip rates move by at most 0.04 Phred in homopolymers.

M-bias and the QC report:

- The suggested `--nOT`/`--nOB` now match how `call` applies them ([#37](https://github.com/bsbludwig/rastair/issues/37)): bases are counted from each read's own 5' and 3' end, soft clips included. The report counted from the first aligned base and measured the 3' end from the longest read, so with clipped or adapter-trimmed reads its cutoffs could be off by several bases.
- **Breaking:** the QC report is now `rastair qc <BAM> -r <FASTA>` (it was `rastair mbias`). The BAM is its first argument and the reference is required; `--bed` and `--tabix-path` are gone.
- `rastair mbias <BAM> -r <FASTA>` is a new command that measures M-bias without R and prints the suggested `--nOT`/`--nOB` for `call`. It takes `call`'s region and read filters, `--calls` to count de-novo CpGs, and `--table` to write the measurements.
- The cutoffs are suggested once for the whole run (or `--region`), not per contig: the report writes them to `mbias_cutoffs.txt` instead of `{contig}_cutoffs.txt`, and plots M-bias from both read ends.
- `per-read` without `--count-clipped` no longer subtracts hard clips from read positions; positions after a hard clip were too small, or the segment failed.
- A new section estimates off-target conversion: per trinucleotide context, the rate of `C>T`, `C>A` and `C>G` mismatches at non-CpG positions without a called variant, on the converted strand and on the complementary strand as a control. Mismatches come from `call --all`, coverage from the read pairs in the BAM, over `--region` or the whole input. `--no-off-target` skips it.
- The GC/CpG-bias heatmaps are replaced by a per-read plot: how much more or less often reads cover a given number of CpGs, or have a given GC content, than all read-long windows of the reference, as expected under random fragmentation; and the CpG effect that remains after accounting for GC content. A third panel does the same by the number of CpGs a read presumably holds methylated, from the CpGs' methylation levels. The plots of methylation against GC content and CpG density are gone, and the section no longer runs `call` or needs `bcftools`; the report no longer takes `--vcf` or `--bcftools-path`.

## Version 2.2.0 (2026-08-24)

Highlights:

- The reported beta values might change when updating to rastair 2.2. Methylation beta is now calculated by taking into account both positions of a CpG, meaning only reads containing `TG`/`CA` are counted as methylated.
- Reporting insertion and deletion calls.
  This is not enabled by default, while we're refining the model. Enable with `--experimental-indels`.
- Support guessing the read orientation using `--guess-read-orientation`

Further changes:

- Filtering reads by multiple tags now means a read needs to have _all_ of the specified tags.
- Support CRAM input for `rastair bam legacy` rewrites.

## Version 2.1.1 (2026-04-15)

Fixes for mbias plots.

## Version 2.1 (2026-03-19)

Highlights:

- Running Rastair's calling model on GPU.
  Using `--gpu` gives a significant speedup and works cross-platform (tested with Vulkan on Linux and Metal on macOS).
  (Other optimizations also improve CPU-only performance.)
- A new subcommand, `rastair bam` to add methylation annotations to exiting BAM files.

Further changes:

- Support single-stranded reads
- Support filtering reads by tags
- Fix BED output sometimes reporting misleading beta values

## Version 2.0 (2026-02-05)

This is a complete rewrite of Rastair.
While supporting the same methylation calling output, the main new addition is **variant calling** (outputting VCF/BCF).
Rastair now uses a bundles ML model to produce accurate calls while still being very performant.
