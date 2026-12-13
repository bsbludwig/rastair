# Model provenance

Two models are compiled into the binary (`include_bytes!` in `src/call/ml.rs`):
`rastair_default.rff.mpk.lz4`, trained on TAPS (`--model taps`, the default), and
`rastair_5base.rff.mpk.lz4`, trained on Illumina 5-base (`--model 5base`). Each is a
`RastairFlatModel` holding one feature-layout fingerprint and two `ForestSet`s of three forests
(`cpg`, `denovo`, `other`), each with its own Platt scaling: `forests`, which score every alt,
and `snv_engine`, which `call --snv-engine` re-scores the engine's SNV candidates with. Indels
have no model; the pair-HMM calls them.

Both are grown with 200 trees per forest, on feature rows written in one strand orientation per
site (`metrics::ml::features::orientation`), from columns that keep the overlapping mate of higher
base quality (`drops_overlapping_mate`) and engine read counts that leave out a strand unable to
tell an SNV apart (`pair_hmm::scoring::confounded_strands`).

**The TAPS model is provisional.** It was trained on a stand-in library (below), not on
`NA12878_TAPS_EA.bam`; retrain it with the recipe on that library.

The 800-tree models published for download (`rastair_taps_800trees.rff.mpk.lz4`,
`rastair_5base_800trees.rff.mpk.lz4`) were fitted on the earlier, reference-oriented layout;
this build refuses them until they are retrained with `--n-trees 800`.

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
BAM, with `GRCh38_full_analysis_set_plus_decoy_hla.fa`, the reference it was aligned to, as `-r`.

As run for the bundled models: a release build of a7a79bda7 (2026-12-13); `-@ 8`; the stratifications of GIAB's genome-stratifications
v3.1 release (`GRCh38/{Union,LowComplexity,GCcontent,OtherDifficult}/`), gunzipped; and for
TAPS, `SV168_15_deep.bam` in place of `NA12878_TAPS_EA.bam`.

- **BAMs**: `NA12878_TAPS_EA.bam` (library `b79e1d35…`), an NA12878 TAPS library aligned with
  bwa-mem3 `--meth`, 52x after the read filters. The stand-in, `SV168_15_deep.bam`, an NA12878
  TAPS library of Watchmaker's `na12878_dnamix_deep` set aligned with bwa-mem, about 73x.
  `Demo-5base-gDNA-Sample1-NA12878-100ng-B-B01.bam`, Illumina's NA12878 5-base demo library
  aligned with DRAGEN 4.4, 54x after the read filters.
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
- **Truth**: GIAB HG001 v4.2.1, with its confident BED as `-R`; `ml train` needs the VCF's
  `.csi` (`tmp/1000genomes/` has one). Plain-text BEDs: the GIAB stratifications are gzipped.
- **Defaults**: 200 trees, `--max-features 4`, `--max-depth 40`, `--min-samples-leaf 1`.
  biosphere ignored `min_samples_leaf` until rastair took its fix (the `[patch]` in
  `Cargo.toml`); every leaf was grown to one sample whatever the option said.
  Leaves of at least 10 halve the files but add SNV errors, more the deeper the library:
  +0.6% / +1.1% / +1.9% at 10x / 20x / 30x on DRAGEN alignments, and +0.2% / +2.9% / +5.0%
  for the 5-base model at 10x / 30x / 49x (measured on the reference-oriented layout).
- The top-level forests come from the engine-off collection. The engine forests are fitted on
  the second, cascade-shaped collection: every alt the first stage scores at
  `CASCADE_MIN_SCORE` or more, whatever its read count.
- Both collections take a candidate's row through `call::process::ml_row`, the gate `call`
  scores through.

## Evaluation

HG001 chromosomes 20 and 12, which neither model was trained on, scored with aardvark against
GIAB v4.2.1 in its confident regions (`docs/measuring-accuracy.md`), each library at its own
depth and subsampled to about 10x (`samtools view -s`). Every arm is a release build without
PGO, run with `--gpu -@ 8`. *Control*: the same recipe, seed and inputs on the build before rows
were strand-oriented; *oriented*: the same on strand-oriented rows, before overlapping mates were
chosen by quality and confounded strands left out of the engine read counts; *bundled*: these
models; *previous*: the models before strand orientation (TAPS: trained on
`NA12878_TAPS_EA.bam`). SNV errors are false negatives plus false positives; genotype errors are
aardvark's `truth_fn_gt` plus `query_fp_gt`.

5-base, on `Demo-5base-gDNA-Sample9-NA12878-100ng-B-F01.bam` (another library than the
training one, 49x after the read filters):

| set       | SNV errors previous | control | oriented | bundled | SNV F1 control | oriented | bundled | genotype errors control | oriented | bundled |
| --------- | ------------------- | ------- | -------- | ------- | -------------- | -------- | ------- | ----------------------- | -------- | ------- |
| chr20 49x | 293                 | 297     | 286      | 289     | 0.99786        | 0.99794  | 0.99791 | 42                      | 41       | 40      |
| chr12 49x | 683                 | 696     | 684      | 667     | 0.99776        | 0.99780  | 0.99785 | 165                     | 160      | 161     |
| chr20 10x | 6,999               | 7,023   | 6,947    | 6,926   | 0.94785        | 0.94845  | 0.94860 | 1,308                   | 1,302    | 1,301   |
| chr12 10x | 15,722              | 15,713  | 15,462   | 15,572  | 0.94795        | 0.94884  | 0.94846 | 3,139                   | 3,125    | 3,125   |

TAPS, on `SV168_16_deep.bam` (a replicate library of the stand-in, about 73x) and
`aaf06a50d5be4e349ced8a29133b61a2.bam` (an NA12878 TAPS library of its own, about 26x):

| set                | SNV errors previous | control | oriented | bundled | SNV F1 control | oriented | bundled | genotype errors control | oriented | bundled |
| ------------------ | ------------------- | ------- | -------- | ------- | -------------- | -------- | ------- | ----------------------- | -------- | ------- |
| SV168_16 chr20 73x | 1,353               | 1,205   | 1,203    | 1,193   | 0.99125        | 0.99126  | 0.99133 | 69                      | 70       | 75      |
| SV168_16 chr12 73x | 4,451               | 4,095   | 4,073    | 4,091   | 0.98667        | 0.98675  | 0.98669 | 227                     | 225      | 229     |
| SV168_16 chr20 10x | 8,130               | 8,092   | 8,083    | 8,041   | 0.93952        | 0.93959  | 0.93993 | 1,449                   | 1,445    | 1,441   |
| SV168_16 chr12 10x | 19,489              | 19,422  | 19,373   | 19,382  | 0.93495        | 0.93510  | 0.93510 | 3,212                   | 3,204    | 3,211   |
| aaf06a50 chr20 26x | 2,659               | 2,553   | 2,513    | 2,503   | 0.98142        | 0.98172  | 0.98179 | 344                     | 339      | 341     |
| aaf06a50 chr12 26x | 6,155               | 5,853   | 5,847    | 5,819   | 0.98098        | 0.98100  | 0.98109 | 831                     | 844      | 843     |
| aaf06a50 chr20 10x | 14,942              | 14,720  | 14,711   | 14,699  | 0.88714        | 0.88722  | 0.88743 | 2,788                   | 2,794    | 2,782   |
| aaf06a50 chr12 10x | 33,913              | 33,650  | 33,579   | 33,662  | 0.88439        | 0.88466  | 0.88451 | 6,005                   | 6,017    | 6,002   |

Against the oriented models, the bundled ones make fewer SNV errors on 7 of the 12 sets and more
on 5, 83 more in all (112,844 against 112,761), and 15 fewer genotype errors.
Indels have no forest and move only with the SNV calls beside them: the oriented models' indel
errors are within 5 records (1.2%) of the control's on every set, and the bundled models' within
9 records (0.9%) of the oriented models', 3 fewer in all. Run time and peak memory of `call`
show no consistent change between control and oriented.

## Cost and files

On a 14-core, 48 GiB Apple-silicon machine (`-@ 8`): the 5-base model took 2,034 s wall,
11,113 CPU-s user and 18.1 GB peak RSS, the TAPS model 1,057 s, 7,819 CPU-s and 21.5 GB.
5-base pools (positive / negative rows, all depths) for the top-level forests: other
1,814,236 / 92,347,890, cpg 317,271 / 26,602,269, denovo 364,642 / 3,487,138; for the engine
forests other 1,787,086 / 321,727, cpg 301,239 / 43,598, denovo 361,548 / 53,117. TAPS pools for
the top-level forests: other 1,739,078 / 31,121,058, cpg 304,452 / 26,480,489, denovo 345,622 /
2,740,306; for the engine forests other 1,717,268 / 276,168, cpg 289,089 / 47,971, denovo
343,343 / 62,535.

| file                          | size  | md5                                |
| ----------------------------- | ----- | ---------------------------------- |
| `rastair_default.rff.mpk.lz4` | 63 MB | `3df2be77aab1f0c044fd394d0070c059` |
| `rastair_5base.rff.mpk.lz4`   | 61 MB | `103638e557756a9b31eb2a690605aa9e` |
