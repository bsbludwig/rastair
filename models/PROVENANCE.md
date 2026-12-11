# Model provenance

`rastair_default.rff.mpk.lz4` is the model compiled into the binary (`include_bytes!` in
`src/call/ml.rs`): a `RastairFlatModel` holding one feature-layout fingerprint and two
`ForestSet`s of three forests (`cpg`, `denovo`, `other`), each with its own Platt scaling:
`forests`, which score every alt, and `snv_engine`, which `call --snv-engine` re-scores the
engine's SNV candidates with. Indels have no model; the pair-HMM calls them.

## Recipe

A seqair release build, every flag at its default except those shown:

```
rastair ml train --snv-engine \
  -r hg38.fa.gz \
  NA12878_TAPS_10ng_IB1.bam \
  HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
  -R HG001_GRCh38_1_22_v4.2.1_benchmark.bed \
  -l "chr1 chr6 chr11" --seed 20260820 -o models/rastair_default.rff.mpk.lz4 -@ 16
```

- **BAM**: `NA12878_TAPS_10ng_IB1.bam` (library `aaf06a50…`), a ~26x NA12878 TAPS library
  aligned with bwa-mem3 `--meth TAPS`. `bench/harness/data/aaf_train_26x.bam`
  (rastair2-merge-bench) holds chr1, chr6 and chr11 of the same library aligned with the older
  bwa-mem. Scored on the DRAGEN alignments of HG001 at 30x and 10x, a uniform retrain on the
  bwa-mem3 file made 630 fewer SNV errors at 30x and 4,265 more at 10x than the model trained
  on the bwa-mem file, and it drops more true SNVs within 20 bp of an indel. A 73x-trained SNV model was worse at 26x
  (crossover near 45x), so the model is trained at the depth it is mostly used at. The second
  library, `cc655007…`, is a hold-out; chr12, chr19 and chr20 are out of sample.
- **Truth**: GIAB HG001 v4.2.1, with its confident BED as `-R`; `ml train` needs the VCF's
  `.csi` (`tmp/1000genomes/` has one).
- **Defaults**: 800 trees, `--max-features 4`, `--max-depth 40`, `--min-samples-leaf 10`,
  8,000 positive / 200,000 negative examples per model, uniquely mapped; low-mappability
  examples (column RMS MAPQ under 40, or MAPQ-0 reads at least a tenth of the column) are drawn
  on top, a twentieth of each class (`train::reservoir`). SNV errors on HG001 (30x / 10x, 22
  autosomes) by share: 0 46,093 / 177,692; 0.05 43,594 / 177,726; 0.10 42,524 / 180,821; 0.15
  42,755 / 185,894; 0.25 43,643 / 189,258 (the earlier model: 46,723 / 173,427). The 10x loss
  comes with the bwa-mem3 BAM, not the share; 0.05 is the largest share that adds none to it.
- The top-level forests come from the engine-off collection. The engine forests are fitted on
  the second, cascade-shaped collection: every alt the first stage scores at
  `CASCADE_MIN_SCORE` or more, whatever its read count. Its negative pools are small (other
  23.4k, cpg 10.0k, denovo 6.9k), so their fits take seconds.
- Both collections take a candidate's row through `call::process::ml_row`, the gate `call`
  scores through.
- Cost on the cluster (`-@ 16`): 275 s wall, 3,721 CPU-s user, 16.6 GiB peak RSS. File 33.9 MB.

The file was trained at the commit that adds it, the first whose `pos_mapq0` counts the reads
`-q` leaves out (it was 0 for every column before, so the earlier model never used it). Pools
(positive / negative, the low-mappability part in brackets): top-level other 462,630 (13,184) /
17,545,624 (290,793), cpg 80,592 (2,817) / 7,110,760 (188,897), denovo 93,771 (3,375) /
2,037,291 (35,040); engine other 458,962 (12,227) / 23,395 (2,515), cpg 78,943 (2,425) / 9,964
(1,285), denovo 92,847 (3,228) / 6,894 (759). md5 `dbe564455b62905263c5f8210de6cc9a`.
