# Model provenance

Two models are compiled into the binary (`include_bytes!` in `src/call/ml.rs`):
`rastair_default.rff.mpk.lz4`, trained on TAPS (`--model taps`, the default), and
`rastair_5base.rff.mpk.lz4`, trained on Illumina 5-base (`--model 5base`). Each is a
`RastairFlatModel` holding one feature-layout fingerprint and two `ForestSet`s of three forests
(`cpg`, `denovo`, `other`), each with its own Platt scaling: `forests`, which score every alt,
and `snv_engine`, which `call --snv-engine` re-scores the engine's SNV candidates with. Indels
have no model; the pair-HMM calls them.

Both are grown with 200 trees per forest. The same recipes with `--n-trees 800`,
`rastair_taps_800trees.rff.mpk.lz4` and `rastair_5base_800trees.rff.mpk.lz4`, are published for
download separately (they are four times the size, and kept out of git); pass one with
`--model PATH`.

## Recipe

A seqair release build, every flag at its default except those shown:

```
rastair ml train --snv-engine \
  -r hg38.fa.gz \
  --difficult-regions low_mappability=GRCh38_alllowmapandsegdupregions.bed \
  --difficult-regions repeats=GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed \
  --difficult-regions extreme_gc=GRCh38_gclt25orgt65_slop50.bed \
  --difficult-regions other_difficult=GRCh38_allOtherDifficultregions.bed \
  NA12878_TAPS_EA.bam \
  HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
  -R HG001_GRCh38_1_22_v4.2.1_benchmark.bed \
  -l "chr1 chr6 chr11" --seed 20260820 -o models/rastair_default.rff.mpk.lz4 -@ 16
```

The 5-base model takes `Demo-5base-gDNA-Sample1-NA12878-100ng-B-B01.bam` in place of the TAPS
BAM.

- **BAMs**: `NA12878_TAPS_EA.bam` (library `b79e1d35…`), an NA12878 TAPS library aligned with
  bwa-mem3 `--meth`, 52x after the read filters. `Demo-5base-gDNA-Sample1-NA12878-100ng-B-B01.bam`,
  Illumina's NA12878 5-base demo library aligned with DRAGEN 4.4, 54x after the read filters.
- **Depths**: `ml train` reads each BAM at 5x, 11x, 24x and its own depth (`train::depth_grid`),
  and draws sites with their rows at every depth. Each depth's read counts are taken relative to
  its own run depth (`call::process::RunDepth`, the median over 64 index bins), as `call`
  measures it. Depth has to reach past the depths the model
  is used at: trained on a 21x library (`NA12878_TAPS_10ng_IB1.bam`), the same recipe made 8–10%
  more SNV errors at 30x than the full-depth model, and a model trained at 53x alone made twice
  the SNV errors at 10x and half again at 5x.
- **Sites**: 8,000 positive and 200,000 negative sites per model, spread over the four GIAB
  categories and `easy` (`train::difficulty`, `train::reservoir`): negatives in proportion to the
  rows collected in each, positives too but at least a twentieth of the draw in each category.
  Of the TAPS `other` forest's positives, 521 sites are low-mappability, 411 repeats, 407 extreme
  GC, 393 other difficult and 6,267 easy.
- **Truth**: GIAB HG001 v4.2.1, with its confident BED as `-R`; `ml train` needs the VCF's
  `.csi` (`tmp/1000genomes/` has one). Plain-text BEDs: the GIAB stratifications are gzipped.
- **Defaults**: 200 trees, `--max-features 4`, `--max-depth 40`, `--min-samples-leaf 1`.
  biosphere ignored `min_samples_leaf` until rastair took its fix (the `[patch]` in
  `Cargo.toml`); every leaf was grown to one sample whatever the option said.
  Leaves of at least 10 halve the files but add SNV errors, more the deeper the library:
  +0.6% / +1.1% / +1.9% at 10x / 20x / 30x on DRAGEN alignments, and +0.2% / +2.9% / +5.0%
  for the 5-base model at 10x / 30x / 49x.
- The top-level forests come from the engine-off collection. The engine forests are fitted on
  the second, cascade-shaped collection: every alt the first stage scores at
  `CASCADE_MIN_SCORE` or more, whatever its read count.
- Both collections take a candidate's row through `call::process::ml_row`, the gate `call`
  scores through.

## Evaluation

SNV errors (false negatives plus false positives) on the HG001 autosomes not trained on
(aardvark against GIAB v4.2.1), on NA12878 TAPS libraries aligned with bwa-mem3 `--meth`: the
rastair benchmark's subsamples `bams_v2/taps_{5,10,15}x_rep1.bam` (19 autosomes) and the full
`NA12878_TAPS_10ng_1.bam`, which `call` measures at 29x (18 autosomes: on chr13 the build of
83f678d and the segment-depth one loop forever placing a cluster of indels):

| model                                      | 5x      | 10x     | 15x    | 29x    |
| ------------------------------------------ | ------- | ------- | ------ | ------ |
| 83f678d                                    | 492,636 | 136,541 | 71,858 | 66,261 |
| segment depth, 200 trees                   | 473,283 | 130,325 | 70,223 | 63,797 |
| TAPS, 200 trees (`rastair_default`)        | 470,874 | 130,538 | 70,816 | 64,286 |
| TAPS, 800 trees                            | 470,752 | 130,212 | 70,375 | 64,090 |
| TAPS, 200 trees, trained on bwa-mem2 reads | 478,682 | 134,755 | 73,973 | 66,349 |

The segment-depth model took read counts relative to each segment's median depth, which made a
call depend on where segments were cut. The bwa-mem2 row is the same recipe on the same library
(`b79e1d352d594619aaec6226bd2c2d96.bam`, bwa-mem2 2.2.1, also 52x): it makes 3–12% more false
positives on these bwa-mem3 alignments. Indel errors of all five are within 0.2% of each other.

The 5-base model on `Demo-5base-gDNA-Sample9-NA12878-100ng-B-F01.bam`, another NA12878 5-base
demo library (49x, subsampled to 30x and 10x):

| model                                 | 10x     | 30x    | 49x    |
| ------------------------------------- | ------- | ------ | ------ |
| TAPS model, segment depth, 800 trees  | 275,739 | 39,950 | 33,814 |
| 5-base, segment depth, 200 trees      | 267,435 | 21,255 | 13,400 |
| 5-base, 200 trees (`rastair_5base`)   | 266,547 | 21,189 | 13,315 |
| 5-base, 800 trees                     | 265,641 | 21,063 | 13,262 |

Indel errors are within 0.3% of the segment-depth 5-base model's, and within 1.7% of the TAPS
model's.

## Cost and files

On the cluster (`-@ 16`), the TAPS model took 764 s wall, 10,192 CPU-s user and 48.7 GiB peak
RSS; the 800-tree one 1,261 s. TAPS pools for the top-level forests (positive / negative rows,
all depths): other 1,779,926 / 100,999,471, cpg 311,290 / 25,816,987, denovo 352,775 /
11,211,679; for the engine forests other 1,747,993 / 510,664, cpg 290,871 / 74,938, denovo
349,110 / 67,330. The 5-base model took 666 s wall, 9,491 CPU-s user and 46.0 GiB peak RSS; the
800-tree one 1,145 s. 5-base pools for the top-level forests: other 1,814,236 / 92,347,890, cpg
317,271 / 26,602,269, denovo 364,642 / 3,487,138; for the engine forests other 1,786,651 /
342,587, cpg 301,305 / 45,095, denovo 361,651 / 58,052.

| file                                 | size   | md5                                |
| ------------------------------------ | ------ | ---------------------------------- |
| `rastair_default.rff.mpk.lz4`        | 69 MB  | `d04f20fc660e924361a0dbdc0c9511c1` |
| `rastair_5base.rff.mpk.lz4`          | 59 MB  | `48c3e378de3dbaf473f10a34f0ec7fd7` |
| `rastair_taps_800trees.rff.mpk.lz4`  | 275 MB | `2860ee27032bcd4d10a90d13276ecce0` |
| `rastair_5base_800trees.rff.mpk.lz4` | 237 MB | `84071e0f8418402493824912d9b5c923` |
