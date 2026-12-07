# Indel accuracy experiments, December 2026

What was tried to close the indel gap between rastair and DRAGEN, what each change
measured, and what the measurements say about where the remaining errors come from.
Read this before touching candidate generation, the pair-HMM gap model or the verdict
for indels: most of the obvious levers have been pulled and measured.

## Starting point

The error analysis of 2026-12-07 (`20261207_indel_error_analysis.html`) compared rastair
build 76a9dea with DRAGEN on the same NA12878 TAPS alignments (~30x, GIAB HG001 v4.2.1).
rastair made about 2.6 times DRAGEN's false indels and 1.4 times its missed ones.
Alignment was not the cause: the error profile was the same on bwa-mem3 and DRAGEN BAMs.
The excess over DRAGEN, one cause per error:

| cause                                                        | excess | share |
| ------------------------------------------------------------ | -----: | ----: |
| missed: scored, rejected by the pair-HMM                     |  4 336 |  38 % |
| wrong version: TAPS conversion written into the allele       |  2 365 |  21 % |
| zygosity wrong, allele right                                 |  2 298 |  20 % |
| wrong version: length off by whole repeat units              |  1 228 |  11 % |
| false: extra indel beside correctly called variants          |  1 199 |  10 % |
| false: no real variant, allele in < 20 % of reads            |  1 175 |  10 % |
| missed: candidate not scored (cluster slot limit)            |    695 |   6 % |
| missed: only in soft-clipped reads                           |    671 |   6 % |
| missed: placed at different positions or spelled differently |    598 |   5 % |

The plan (`~/.claude/plans/have-a-look-at-purring-lagoon.md`) turned the report's five
recommendations into seven steps, ordered by effort, each evaluated the same way.

## Method

- Data: `/mnt/lustre/users/bschuster/WM_GIAB/Results/3.0/Alignments/NA12878_TAPS_10ng_2.bam`,
  reference `hg38_full_gatk_HPV_HBV_HCV_spike-ins_v2`, truth GIAB HG001 v4.2.1 (VCF and
  confident-region BED).
- Each arm is one binary, `tmp/bench/rastair-<arm>`, run by `tmp/bench/bench.sh` under
  `sbatch` on chr20 (fast) and chr12 (larger, the calibration contig); hap.py vcfeval gives
  recall and precision of the INDEL PASS row, aardvark splits genotype errors from allele
  errors, `tmp/bench/errors.py table` and `diff` list the loci an arm fixed or broke, and
  `tmp/bench/scratch/tract_hist.py` buckets them by the repeat count of the indel's own unit
  at the site. Every number below is from `tmp/bench/RESULTS.md`.
- Keep rule: a step stays only if recall and precision do not trade against each other and
  the SNV rows are unchanged. A step that improves one column at the other's expense is a
  tuning knob, not a fix, and is rejected; its diff is kept as a patch in `tmp/bench`.
- Diagnostics added for the work: `RASTAIR_LOG=rastair::pair_hmm::verdict=debug` prints each
  cluster's events, every fragment's log10 row per haplotype and the top accounts;
  `--all` writes scored-but-uncalled alleles as `0/0 low_indel_qual`.

## Results

INDEL PASS recall and precision on chr20 and chr12; TP and FP changes are against the
previous kept arm.

| step | change                                                       | chr20 recall / precision | chr12 recall / precision | verdict  |
| ---- | ------------------------------------------------------------ | ------------------------ | ------------------------ | -------- |
| 0    | baseline (`feat/fragment_hmm`)                               | 0.8954 / 0.9082          | 0.8910 / 0.9107          |          |
| 1    | `MAX_EVENTS` 3 → 4 (SNV clusters stay 3)                     | 0.8956 / 0.9087          | 0.8913 / 0.9106          | kept     |
| 2a   | CpG-spelling consensus, CpG prior without faithful reads     | 0.8944 / 0.9071          | 0.8892 / 0.9089          | rejected |
| 2b   | CpG-spelling consensus, literal majority without faithful reads | 0.8969 / 0.9095       | 0.8930 / 0.9118          | kept     |
| 3    | pool an indel's placements in a tract into one candidate     | identical records        | identical records        | neutral  |
| 4a   | gap-open floor Q15 / Q25 / Q30 (Q20 is the baseline)         | 0.7998 / 0.9123, 0.8949 / 0.8350, 0.8807 / 0.7780 |   | rejected |
| 4b   | artefact fraction 0.2 / 0.3 in tracts of 7+ repeats          | 0.8946 / 0.9110, 0.8922 / 0.9110 |                  | rejected |
| 6    | soft-clip insertion candidates (best cut, `step6z`)          | 0.8978 / 0.9086          | 0.8933 / 0.9107          | rejected by the user |
| 7    | stutter table fitted to the library, mean rate               | 0.9004 / 0.8869          | 0.9005 / 0.8948          | rejected |
| 7q   | stutter table fitted, 95th percentile of the per-locus rate  | 0.8905 / 0.9127          | 0.8905 / 0.9161          | rejected by the user |

Steps 1 and 2b are committed as 3220c14 on `feat/reduce_indel_error`. Together they moved
chr20 from 0.8954 / 0.9082 to 0.8969 / 0.9095 and chr12 from 0.8910 / 0.9107 to
0.8930 / 0.9118, with the SNV rows unchanged (one hap.py-decomposed FP fewer).

### Step 1: a fourth cluster slot

Trivial change, small gain: +2 TP / −5 FP on chr20, +7 TP / +3 FP on chr12. Six of ten
example loci whose truth allele had been crowded out now carry it as PASS. The slot limit
was a smaller cause than the report's 695 suggested, because most clusters with four
candidates hold stutter spellings of one event, which step 3 showed are rarely distinct
placements.

### Step 2: TAPS-aware insertion bases

The per-column, strand-aware consensus of insertion spellings (TG on OT, CA on OB and CG
observations pool into one allele spelled from the faithful strand) is the one real fix
found. The first cut (2a) spelled every column by the CpG prior when no faithful-strand
read voted, and rewrote ordinary T-before-G and A-after-C insertions covered by one strand:
65 FN fixed but 55 broken. The kept version (2b) lets the literal majority spelling stand
without a faithful-strand majority: 41 FN and 33 FP fixed on chr12 against 2 and 3 broken,
insertion recall 0.882 → 0.886, precision 0.954 → 0.957.

Lesson for later work: a column covered by OB reads only is spelled by the CpG prior, so any
later logic that treats a spelling with fewer TAPS conversions as "more faithful" picks the
prior, not the reads (this broke the first cut of step 6).

### Step 3: pooling placements

bwa-mem places a tract indel at the same position in every read, so no pooled candidate ever
reached the 5 % floor that a single placement had missed: all 37 318 chr20 indel records
were byte-equal to step 2b. The "placed differently" cause in the report comes from the
pair-HMM choosing between spellings, not from the aligner scattering them.

### Step 4: the stutter floor and the artefact fraction

The gap model is GATK's PCR indel curve, Q45 outside a repeat falling to a floor at seven
repetitions; rastair floors it at Q20. Moving the floor only slides errors between the
columns: Q25 fixed 210 FN and 107 FP on chr20 but broke 230 FN and 978 FP; Q15 broke
1 086 FN. The ratio is the same (about 1 FN fixed per 5 FP broken) at every tract length the
floor reaches, so a length-dependent floor would not separate them either. A larger
artefact fraction in long tracts (4b) trades recall for precision in the same way
(−23 TP / −18 FP at 0.2).

The score dumps show why: the typical rejected true het has 3 to 5 alt reads in 10 to 18,
and 0/1 beats 0/0 by only 0.2 to 0.7 log10, because at a Q20 floor summed over the tract's
placements a reference read costs only about 0.8 log10 under the alt haplotype. A 30 % het
in a long homopolymer is a coin flip against hom-ref. The artefact accounts are not what
rejects them.

### Step 6: soft-clip insertion candidates

Candidates from reads whose soft clip starts at a column, realigned against the downstream
reference, found the long insertions the report counted as clip-only (insertion base-pair
recall 0.889 → 0.905 on chr20), but every cut added more false insertions than true ones:
the best, `step6z` (exact pooling of placements, most-reads representative, strict single
split, placements pooled with one mismatch per 10 inserted bases as connected components),
measured +9 TP / +10 FP on chr20 and +6 TP / +28 FP on chr12. The broken FPs are long
insertions (16 to 44 bp) in tandem repeats of 2 to 4 copies spelled a base off the truth:
one copy of a duplication carries a variant or read error, the placements pool into a
spelling without it, and the pair-HMM cannot choose between spellings a base apart once
they are one candidate, nor call either when they are two (chr12:12011487: 1/1 q99 became
0/0 with PL 219,60,0 because two spellings split the reads). The user rejected the step;
`tmp/bench/step6_tree.patch` and `tmp/bench/scratch/clips.rs.step6` hold the code.

### Step 7: a stutter table fitted to the library

A pre-pass over 100 sampled segments counted, at every tandem tract of the reference (two or
more repetitions of a primitive unit of up to 8 bases), the reads spanning it with 5 bases
of flank and those whose alignment carried a whole-unit indel there, left out tracts where
more than 40 % of reads did (variants), and turned each (unit length, repetition count)
cell into a gap-open quality, `δ = p / 2L`. The table was written to the VCF header and
loadable with `--stutter-table`.

Priced at the cell's **mean** per-read stutter rate the table is far stricter than the
curve where it matters (Q31 at 7 bp homopolymers against Q20), which lowers the allele
fraction a het needs from about 30 % to 15 %: +35 TP / +254 FP on chr20, +175 TP / +453 FP
on chr12.

A per-locus dump of chr20:20-30 Mb (`RASTAIR_LOG=rastair::stutter::loci=debug`, kept as
`tmp/bench/scratch/stutter_loci.txt`) explains it. Loci do not stutter at one rate: at 7 to
8 bp homopolymers 1 to 4 % of loci carry a stutter in 15 % or more of their reads where the
binomial at the cell's mean predicts none. A beta-binomial with intra-class correlation
0.05 to 0.1 fits every cell. Pricing a cell at the **95th percentile** of its per-locus rate
gives, for homopolymers of 2 to 12 repeats, Q44, 44, 44, 35, 29, 24, 22, 20, 20, 19, 19:
the curve's Q20 floor is that quantile for homopolymers of 9 or more repeats. The curve was
already the right statistic for this library. The fit differs only for dinucleotide and
tetranucleotide repeats of 4 to 6 copies, where it is much more lenient (Q28 / 25 / 23
against 39 / 35 / 28), and that region measured neutral (chr12: 28 loci fixed, 35 broken).
Overall the 95th-percentile fit lost 64 TP for 40 FP on chr20 and 59 TP for 113 FP on
chr12, all of it in homopolymers of 10 or more repeats where Q19 replaced Q20.

The user rejected the step; `tmp/bench/step7_tree.patch` holds the whole implementation
(module `src/call/pair_hmm/stutter.rs`, the `internal stutter-table` subcommand, tests).
One lesson is reusable: a fit gated on a minimum sample (20 000 records) is needed for the
metamorphic test that reads elsewhere on the contig do not change a patch's calls.

## Where the remaining errors are

By the repeat count of the indel's unit at the site, chr20 after step 2b:

| repeats | none | 1-3 | 4-6 | 7-9 | 10-12 | 13-15 | 16+ |
| ------- | ---: | --: | --: | --: | ----: | ----: | --: |
| FN      |   69 | 140 | 110 | 154 |   174 |   171 | 210 |
| FP      |   55 |  98 |  77 | 140 |   128 |   184 | 228 |

About 70 % of both columns lie in tracts of 7 or more repeats, where the gap model sits at
its floor. There, true hets show 3 alt reads in 14 and true homozygotes 3 reference reads
in 10: stutter has scrambled the read counts themselves. Steps 4 and 7 establish that no
per-tract gap-open quality, fixed or fitted, can separate them, because the stutter rate at
a locus is not a property of its unit and length (PCR jackpots). What distinguishes a
jackpot from a het is not available to a model that prices each read independently.

## What could still move the numbers

Not measured; listed so the next attempt starts here rather than at steps 3 to 7.

- **Locus-level stutter evidence.** A jackpot is one PCR lineage: its stutter reads share a
  length and often a fragment start, and duplicate marking has already removed the exact
  copies. A het's alt reads come from independent fragments of one allele. Counting distinct
  fragment start positions (or UMIs where present) per allele in long tracts, and letting
  the verdict require independent support, targets the overdispersion directly.
- **Spelling chosen by the HMM.** Step 6's remaining errors and the report's "length off by
  whole units" are spellings a base or a unit off the truth. Scoring every spelling of a
  pooled candidate and keeping the best would fix them; read counts cannot.
- **Step 5 as planned**: the diagnosis of scored-but-rejected true indels was folded into
  step 4's score dumps, which explained the long-tract rejections. The rejections in
  unique sequence and short tracts (about 300 FN on chr20) were not characterised.
- **Zygosity in long tracts** (20 % of the excess) is the same read-count problem; GQ in
  tracts of 7+ repeats is what any locus-level evidence should feed.

## Files

- `tmp/bench/RESULTS.md`: every arm with its numbers and loci diffs.
- `tmp/bench/bench.sh`, `errors.py`, `loci_run.sh`, `loci_diff.py`, `scratch/tract_hist.py`:
  the harness (`docs/measuring-accuracy.md` describes the tools it wraps).
- `tmp/bench/loci/*.bed`: the example loci per cause (`cpg_ins`, `slot_limit`, `rejected`,
  `stutter_fp`, `clip_only`).
- `tmp/bench/step3.patch`, `step4b.patch`, `step6_tree.patch`, `step7_tree.patch`: the
  rejected code; `tmp/bench/rastair-<arm>`: the binaries.
- `tmp/bench/scratch/stutter_loci.txt`, `stutter_chr20_10mb*.tsv`: per-locus stutter counts
  and the two fitted tables for chr20:20-30 Mb.
