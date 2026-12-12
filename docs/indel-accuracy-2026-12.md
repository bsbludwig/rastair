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

## Joint placement on the HG001 report BAMs

Reconstruction (arm C) now runs on every `rastair call`. The arm names and the `--indel-placement` switch below describe the archived comparison binaries. The baseline already scores both strands against each diploid pair. The experiment changes which genomic placements the fragments can compare. It uses the original candidates and scores wherever the two strand-specific spellings cannot be reconciled or a regional comparison exceeds the limits. The limit is 96 bp for the anchor span and edit length, with four candidate events and two per anchor. The same pair-HMM, conversion model, gap penalties, MAPQ treatment and tenfold event threshold apply throughout.

### Four reported loci

In the diagnostic replay the GIAB edit was offered alongside the CIGAR alternatives. The entries below are log10 likelihood margins for the **correct diploid genotype** over its best competing genotype, including the caller's artefact alternatives. Independent production calls used only the BAM and reference for discovery.

| GRCh38 anchor and truth | OT / OB fragments | OT only | OB only | Joint | Production reconstruction |
| --- | ---: | ---: | ---: | ---: | --- |
| chr3:143429763 `A>AGCG`, het | 10 / 17 | −1.27 | −2.23 | +2.35 | PASS 0/1, QUAL 23 |
| chr4:105258297 `CAT>C`, het | 22 / 19 | −3.82 | −1.91 | +2.07 | PASS 0/1, QUAL 21 |
| chr14:81315518 `A>ACGC`, hom-alt | 14 / 21 | −2.45 | −6.35 | −0.17 | Filtered. The correct homozygote loses to a compound genotype. |
| chr3:63964073 `AACAC>A`, hom-alt | 20 / 18 | +4.53 | −0.56 | +5.16 | PASS 1/1. The second call 33 bp away disappears. |

At chr3:143429763, OT supplies `+GTG` and OB supplies `+AGC` one base left. The baseline calls the OB spelling. Placing both edits on the same flanks reconstructs `+GCG`, which makes the heterozygote about 223 times likelier than its best rival. With total depth fixed at ten fragments, the true pair won **95 of 100** five-OT/five-OB draws, versus **0 of 100** with either strand alone. The corresponding win counts at chr4 were **99/100, 0/100 and 0/100** at 18 fragments. At chr14 only **45/100** mixed draws selected the correct dosage. These draws overlap and describe sensitivity to fragment composition.

At chr3:63964073, seven OB fragments had their CIGAR deletion at the false right anchor. Each fit the true left deletion about 3.11 log10 units better than reference, while preferring the right deletion to the left by only 0.32. The joint genotype can explain these fragments with one real left deletion. Widening the CPU band to 256 preserved the best joint genotype at all four sites. For the first three the displayed joint margin stayed the same to four decimals. For the tract it moved from 5.1619 to 5.1616.

The archived replay records the original CIGAR anchors, haplotype likelihoods and each fragment's contribution to the best diploid pair versus its runner-up. Summing the strand-specific contributions reproduced the joint likelihood. Regrouping the baseline fragment rows reproduced the event margins and diploid scores within 1e−8. [Replay output](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/suite/verified-oracle.log>)

### Development and arm selection

Five development autosomes (3, 4, 12, 14 and 20) included all four hand-picked examples. All arms used the same DRAGEN-aligned nominal 30× TAPS library. Counts are from the genotype-level aardvark JointIndel row.

| Arm | Recall | Precision | F1 | Truth FN | Query FP |
| --- | ---: | ---: | ---: | ---: | ---: |
| Frozen baseline A | 0.974526 | 0.979612 | 0.977063 | 3,135 | 2,490 |
| B, common window with observed placements | 0.974502 | 0.980591 | 0.977537 | 3,138 | 2,368 |
| C, add reconstructed placements | 0.975062 | 0.981133 | 0.978088 | 3,069 | 2,302 |
| D, also require group and exact-pair resolution | 0.975062 | 0.980771 | 0.977908 | 3,069 | 2,347 |

Arm C qualified on both recall and precision and had the highest F1. Its binary, budgets and mode were frozen before running the 17 held-out autosomes. Development produced 2,362 triggered region evaluations per arm, including segment overlaps. B retained baseline in 25, C in 39, and D in 337 (124 failed a budget or group constraint and 213 lacked a resolved verdict). The successful and attempted regional matrices used 5,804 / 5,881 / 5,541 candidate entries and 108,859 / 108,309 / 104,257 overlapping input alignment records in B / C / D, respectively. The accepted regional matrices contained 82,112 / 81,703 / 71,802 fragment rows. A fragment can contribute to successive regions or segment overlaps.

The development comparison fixed 70 truth FN and 189 query FP and introduced four FN and one FP. One regression was chr12:39058826. The baseline called both real deletion lengths as `1/2`, plus a false deletion 37 bp away. C removed the distant call but called the shorter deletion homozygous. At chr3:2917350, outside the GIAB padded tandem-repeat track, C corrected the insertion from `G>GGGAGAT` to the truth `G>GGGAGAC`. These counts compare error records within the union of the two runs' comparison-region spans. [Development differences](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/dev-changes.tsv>)

### Held-out and whole-autosome results on DRAGEN alignments

On the 17 held-out autosomes, genotype-aware indel F1 increased by **0.10963 percentage points** (paired 95% interval **0.09953 to 0.12006**, 427 genomic blocks). Recall and precision both improved. The paired estimate on all 22 autosomes was +0.10787 points (95% interval 0.09899 to 0.11694). [Paired results](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/dragen-paired.log>)

| Set | Arm | Recall | Precision | F1 | Truth FN | Query FP |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 17 held-out autosomes | Baseline | 0.972289 | 0.978113 | 0.975192 | 10,306 | 8,073 |
| 17 held-out autosomes | Reconstruction | 0.972862 | 0.979740 | 0.976289 | 10,093 | 7,465 |
| All autosomes | Baseline | 0.972845 | 0.978486 | 0.975657 | 13,441 | 10,563 |
| All autosomes | Reconstruction | 0.973409 | 0.980086 | 0.976736 | 13,162 | 9,767 |

Both indel classes contributed. The two rightmost columns give aardvark's genotype-error counts on the truth and query sides.

| All autosomes | Recall, baseline → C | Precision, baseline → C | F1, baseline → C | Truth FN due to GT | Query FP due to GT |
| --- | --- | --- | --- | ---: | ---: |
| Insertions | 0.963138 → 0.963899 | 0.983209 → 0.984543 | 0.973070 → 0.974112 | 1,524 → 1,528 | 1,114 → 1,113 |
| Deletions | 0.982022 → 0.982400 | 0.974140 → 0.975981 | 0.978065 → 0.979180 | 989 → 989 | 1,195 → 1,196 |
| Joint indels | 0.972845 → 0.973409 | 0.978486 → 0.980086 | 0.975657 → 0.976736 | 2,513 → 2,517 | 2,309 → 2,309 |

Every evaluation row of the fresh baseline reproduced the archived run exactly. With the feature disabled, every normalized autosomal VCF record and field matched the frozen binary (record SHA-256 `0494057122a56d3c36568247a80ec7fee75542824a39e1df2e7019b150c00ec7`). The calling jobs processed chr1–22, X and Y. Baseline and reconstruction respectively took 18m01s and 17m24s, with peak RSS of 3.57 and 3.62 GiB, on separate 32-core jobs. This single timing pair provides an operating cost, without establishing a speed difference. [Baseline timing](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/A/timing.txt>) · [Reconstruction timing](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/dragen-reconstruct/timing.txt>)

#### Which calls changed

Across 651 changed comparison regions on the held-out autosomes, C fixed **237 FN and 618 FP** and introduced **24 FN and 10 FP**. Across all autosomes it fixed 307 FN and 807 FP and introduced 28 FN and 11 FP. Error records are counted separately on the truth and query sides. Replacing one wrong allele with the correct allele can fix both types. Comparison-region IDs belong to each evaluator run, so regions were matched by the union of their genomic spans across both arms. [All changed DRAGEN error records](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/dragen-changed.tsv>)

| Held-out error records | CpG, inside repeat | Other, inside repeat | CpG, outside repeat | Other, outside repeat |
| --- | ---: | ---: | ---: | ---: |
| Fixed | 440 | 61 | 198 | 156 |
| Introduced | 13 | 20 | 1 | 0 |

For this table, an error record is CpG-adjacent if its REF or ALT, with two reference bases flanking each end, contains `CG`. Repeat membership tests its VCF anchor against GIAB's tandem-repeat and homopolymer track with the published 5 bp padding. The competing record in a shifted pair can have a different annotation.

- Within a repeat at chr1:1030100, C replaced `GCA>G` one base left with the true `CAT>C` heterozygote. Both runs kept the neighboring real insertion. Outside the repeat track at chr1:6236627, C corrected the inserted spelling from `G>GGTTT` to `G>GGTTC`.
- At chr1:61196898 the truth carries two different GT-repeat deletions. The baseline recovered both. C lost the longer deletion and called the shorter one homozygous. At chr8:117505372, outside the repeat track, the baseline's `A>AGTG` insertion two bases left and its neighboring `T>C` together matched the truth insertion `T>TGGC`. C removed the insertion and the remaining SNV became an evaluator FP.

The two arms have identical sites and unphased genotypes for **all 3,804,456 normalized autosomal SNV alleles** on the DRAGEN BAM. Aardvark nevertheless classified ten more query SNVs as FP when the neighboring indel calls changed. The truth SNV TP and FN counts stayed identical. [Normalized SNV comparison](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/dragen-snvs.log>)

### bwa-mem3 sensitivity check

The same frozen arm improved held-out F1 by **0.10711 percentage points** (95% interval **0.09707 to 0.11754**) when the same library was aligned with bwa-mem3. Held-out recall rose from 0.972552 to 0.973128 and precision from 0.976284 to 0.977855. On all autosomes F1 rose from 0.974915 to 0.975973, a gain of 0.10586 points (95% interval 0.09687 to 0.11488). [Paired results](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/bwa-paired.log>)

| All autosomes | Recall, baseline → C | Precision, baseline → C | F1, baseline → C | Truth FN due to GT | Query FP due to GT |
| --- | --- | --- | --- | ---: | ---: |
| Insertions | 0.964103 → 0.964847 | 0.981473 → 0.982803 | 0.972710 → 0.973742 | 1,502 → 1,510 | 1,051 → 1,049 |
| Deletions | 0.981559 → 0.981967 | 0.972418 → 0.974167 | 0.976967 → 0.978051 | 1,011 → 1,010 | 1,182 → 1,184 |
| Joint indels | 0.973075 → 0.973647 | 0.976761 → 0.978310 | 0.974915 → 0.975973 | 2,513 → 2,520 | 2,233 → 2,233 |

Among the 17 held-out autosomes, 236 truth FN and 600 query FP were fixed, while 22 FN and 11 FP were introduced across 634 changed comparison regions. Across all autosomes the corresponding counts were 307 and 784 fixed, 24 and 11 introduced. All 3,871,110 normalized autosomal SNV alleles and their unphased genotypes matched. Aardvark counted eight additional query SNV FP under the revised haplotype matches. [All changed bwa-mem3 error records](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/bwa-changed.tsv>) · [Normalized SNV comparison](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/bwa-snvs.log>)

On these 32-core jobs, baseline used 28m22s and 3.95 GiB peak RSS, and reconstruction used 27m53s and 3.93 GiB. These are repeat analyses of one HG001 library. The paired intervals quantify variation across its genomic blocks. [Baseline timing](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/bwa-A/timing.txt>) · [Reconstruction timing](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/bwa-reconstruct/timing.txt>)

### Frequency and cost of regional rescoring

These counts are per regional evaluation on chr1–22. The same fragment can occur in more than one region. A fallback preserves the entire baseline region. No autosomal reconstruction region failed the final score-window completeness check on either BAM.

| Alignment | Triggered | Retained baseline | Scored | Candidate entries | Overlapping records | Scored fragment rows |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| DRAGEN | 10,164 | 172 (1.69%) | 9,992 | 25,357 | 468,259 | 353,143 |
| bwa-mem3 | 10,269 | 202 (1.97%) | 10,067 | 25,838 | 476,935 | 358,643 |

### Reproduction

The frozen baseline is `2a0c9113f7f8fd05f23d9e42b6324072393812e7` (binary SHA-256 `e8a9b92cb6abb91d11e678f1e796a8d88e88c03d61d0515b362b7d6c6f23f576`). The experimental binary SHA-256 is `b6f22dc436e92bed1c5b1a902101885a4f5b515be4b943f60c367ac86f199372`. All accuracy runs used 32 CPU threads, the report's GRCh38 FASTA, HG001 v4.2.1 confident BED and truth VCF, and the report's `taps_30x_rep1` BAM for the named aligner. Calls were split and normalized with bcftools 1.18, retaining PASS or unfiltered records on chr1–22, and scored with aardvark `1.1.0-9ffb1c8`. Each arm's `timing.txt` contains its exact invocation. [Input paths](</users/ludwig/ikb109/sharedscratch/rastair2_paper/Code/indel_errors/config.sh>) · [Call and evaluation script](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/bench.sh>) · [Frozen selection rule](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/selection.txt>)

The paired comparison checked all-autosome truth TP/FN and query TP/FP against the evaluator, joined 5 Mb blocks wherever a comparison region crossed a boundary in either arm, and resampled the paired confident blocks 10,000 times (seed 20261208). The intervals are percentile intervals for this genome and library. The archived source patch contains the comparison script. [Source patch](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/implementation.patch>)

The four report windows also ran on a Quadro RTX 6000. All three experimental arms produced identical complete indel VCF records on CPU and GPU, including the filtered records under `--all`. The GPU trace recorded 30 pair-HMM launches. [GPU trace](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/gpu-37396687.log>)

The final release binary adds fragment-count diagnostics and explicitly retains the baseline if the scorer drops a declared event at a window edge. Both are downstream of the frozen discovery, caps, likelihoods and thresholds. Its SHA-256 is `ee743acc0920f5a1eede02996b7614321732f702669f1ba5703d9e3ada58bafe`. The validation suite passed 904 active tests, including a deliberately split BAM index, shuffled inputs, read overlap, genuine linked indels on the same and opposite alleles, and whole-region fallback when the fifth candidate would displace a baseline candidate. Both optional HG001 tests were also run explicitly. [Source patch and binary fingerprints](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/fingerprints.txt>) · [Source patch](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/implementation.patch>) · [Test results](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/suite/verified-nextest.log>)

Replaying every triggered segment with the final release binary reproduced all VCF records and fields from the frozen experimental binary on both alignments (8,189 DRAGEN segments and 8,282 bwa-mem3 segments, including X and Y). The observed and resolved development controls also reproduced every record. [DRAGEN verification](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/check-trigger-dragen-retry.log>) · [bwa-mem3 verification](</users/ludwig/ikb109/sharedscratch/placement-WVAyumyf/check-trigger-bwa-retry.log>)

After removing the experiment switch, a plain `rastair call` reproduced all 13,180,060 VCF data records from arm C on the five development autosomes (chr3, chr4, chr12, chr14 and chr20). The four report windows also matched under `--all`, including filtered calls. [Development record hashes](</users/ludwig/ikb109/sharedscratch/placement-default-JvfqPksx/records.hashes>) · [Report-window record hashes](</users/ludwig/ikb109/sharedscratch/placement-default-JvfqPksx/loci.hashes>)

## Insertions split between OT and OB in the 8 December report (section 3c)

At chr19:18,140,240 the DRAGEN-aligned HG001 TAPS reads carry a homozygous `C>CGT`. OT places `+GT` two bases to the left and reads a converted T in the aligned flank. OB places `+AT` at the truth anchor. Filling the aligned flank from the FASTA changes the OT spelling from `AGGTGTG` to `AGGTGCG`. The latter cannot be reconciled with the observed OB sequence `AGGCATG`. The two sequenced strings agree with the single genomic sequence `AGGCGTG` after strand-specific conversion at its new CpG.

With the sequenced flanks offered to placement discovery, the pair-HMM calls `C>CGT` as `1/1` (QUAL 70, PL 255,114,0). Both former passing heterozygotes score `0/0` under `--all`. A self-contained CLI regression generates the converted reads and shifted CIGARs for the heterozygous and homozygous genotypes. A second exercises two distinct insertions in trans with opposite-strand support.

The report's wrong-allele table contains 30 homozygous truth insertions with two nearby, opposite-phase false insertions of the same length, at least one of which differs from truth only by CpG conversion. On 601 bp windows around these selected errors, the report binary (`fa47c81`) called the correct normalized homozygote at 0/30 sites and the revised caller at 24/30. At all 24, both original false alleles disappeared. Of the other six, three truth alleles were scored and filtered, two windows exceeded the regional placement limits, and one had no reconstructed call. On the same 30 sites with the bwa-mem3 alignment, recovery rose from 1/30 to 23/30. This panel measures recovery of the selected error pattern. No homozygous deletion in the report table met the same conversion and phase criteria.

The genome-wide comparison used the same DRAGEN-aligned HG001 library, CPU caller settings, GRCh38 reference, normalized PASS calls, confident regions and aardvark genotype-level evaluation as the report. All 22 autosomes were included.

| JointIndel metric | Report build | Sequenced flanks |
| --- | ---: | ---: |
| Recall | 0.973686 | 0.973914 |
| Precision | 0.980332 | 0.980576 |
| F1 | 0.976997 | 0.977234 |
| Truth false negatives | 13,025 | 12,912 |
| Query false positives | 9,647 | 9,527 |
| Truth genotype errors | 2,519 | 2,524 |
| Query genotype errors | 2,312 | 2,316 |

The F1 gain was **0.02363 percentage points** (paired 5 Mb block bootstrap, 10,000 draws, seed 20261208, 95% interval **0.01888 to 0.02880**). Excluding the example chromosome, chr19, gave a gain of 0.02283 points (0.01819 to 0.02780). Insertion F1 rose from 0.974655 to 0.975144. Deletion and SNV benchmark counts were identical between builds. All 3,804,442 normalized autosomal SNV alleles had the same sites and unphased genotypes. At 18, the GT field changed only in phase or phasing status. These intervals quantify within-genome variation for this library.

Of the 113 recovered truth alleles, the report classified 60 as conversion errors, 26 as spelling errors, 24 as wrong bases, two as placement errors and one as rare. The full evaluation also confirmed that 24 of the 30 selected truth alleles changed from FN to TP.

## Homozygous insertions with competing spellings (8 December report, section 4a)

At chr14:81,315,518 the 3c caller (`75d81e8`) offered the true `A>ACGC`. Its two CpGs allow OT and OB fragments to spell the same genomic sequence in four ways, with gaps at three anchors. Leaving out the true candidate still allowed two shifted insertions in trans to explain nearly all fragments. The true insertion scored QUAL 7, and all three candidates were filtered.

The placement caller now checks the collective evidence for one insertion on each allele, then redistributes each ambiguous fragment's likelihood among the equal-length insertion haplotypes compatible with its sequenced bases and strand. A CpG at the edge of the observed interval can use its genomic neighbour outside that interval. The caller accepts a revised homozygote only when it beats every competing diploid genotype by at least tenfold. A synthetic BAM reproduces the original no-call. Adding OB fragments with a distinguishing T and OT fragments with a distinguishing A makes the caller report the two distinct insertions in trans.

The DRAGEN report had three homozygous truth insertions classified as spelling errors for which the exact truth allele appeared under `--all` with `low_indel_qual`. All three were filtered by the 3c caller on both alignments. With fragment likelihood pooling, each passed with the correct `1/1` genotype on 601 bp windows.

| GRCh38 truth allele | QUAL on DRAGEN alignments | QUAL on bwa-mem3 alignments |
| --- | ---: | ---: |
| chr2:222,923,789 A>AGTAGTTTC | 77 | 80 |
| chr14:81,315,518 A>ACGC | 94 | 94 |
| chr15:63,980,798 A>ACG | 66 | 66 |

Against HG001 v4.2.1 on all 22 autosomes of the same DRAGEN-aligned library, the change recovered five additional truth insertions. Insertion F1 rose from 0.975144 to 0.975155. Joint indel false negatives fell from 12,912 to 12,907, and the same 9,527 indel calls were false positives in both runs. Deletion and SNV benchmark counts were identical.

| Joint indel F1 | 3c caller | With spelling resolution | Gain in percentage points | Paired 95% interval, percentage points |
| --- | ---: | ---: | ---: | ---: |
| All 22 autosomes | 0.97723365 | 0.97723884 | 0.000518 | 0.000104 to 0.001027 |
| Excluding chr2, chr14 and chr15 | 0.97720965 | 0.97721208 | 0.000243 | 0 to 0.000613 |

The intervals come from 10,000 paired resamples of 5 Mb genomic blocks, joining blocks crossed by an evaluation region. The two held-out recoveries were homozygous insertions at chr16:70,046,952 T>TGGC and chr18:13,593,405 T>TGTCC. The report had classified both as placement errors. The held-out interval includes zero, so this library gives limited evidence for a broader F1 gain. All 3,804,442 normalized autosomal SNV alleles and their genotypes, including phase, matched between runs.

## Reconciling the two indel branches

`feat/reduce_indel_error` (`a0563ca`) and `indels/report-linear-ben` (`5200068`) share `158eb06` as their merge base. The latter already ports the former's first joint-placement change. The implementation decisions below refer to the commits on those branches.

| Changes | Merge decision |
| --- | --- |
| Joined reads, `538585e`, `c98bf9a`, `bcfa348` | Use Pascal's ordered merge of mate placements and split long joined rows away from the event and its repeat tract. Both rows still score one fragment. |
| Stutter, `6932fbb`, `9c1af14`, `aa6f163`, `7098423` | Use the measured gap-opening and extension rates and the split insertion/deletion tracks. Keep the calibration command and the compair revision pinned in the lockfile. |
| Indel clusters and read selection, `86f1c1a`, `2d81455`, `1f1d24c` | Use tandem-tract chains for indels, favour the mate covering more of the event when joining fails, and select reads over the affected bases. Regional placement uses the same indel chains and read-selection rule. SNVs retain their position-based context. |
| Candidate discovery, `b75db0f`, `5a5e4f7` | Use Pascal's per-strand fragment counts and within-cluster nomination before the candidate cap. A left-normalised allele can own a record before the first retained pileup column. |
| Joint placement, `750cc92`, `5200068`, `75d81e8`, `a0563ca` | Keep one regional pass. Ben's sequenced-flank reconstruction and fragment likelihood pooling extend the port. Both discovery stages use the same CpG spelling check. |
| Regression tests, `ed6b1dd`, `fa47c81` | Use Pascal's haplotype-specific CIGAR shifts and the planted genotypes for the linked-indel scenario. Keep both branches' distinct synthetic tests, including the cross-store and two-allele controls. All fixtures run without the authors' HG001 files. |

Pascal's per-commit measurements informed the choices for changes unique to his branch. The ordered merge produced identical calls. Splitting long joined rows traded small F1 differences for lower GPU cost, and keeping the split outside the repeat retained evidence for its length. The measured gap opens improved insertion and deletion F1 on all seven reported datasets. Dinucleotide extensions had a small loss at 10×. Direction-specific homopolymer extensions improved deletion precision, with some heterozygous deletions lost in long runs. The comparison below tests these choices together in the HG001 library.

All four builds called the same DRAGEN-aligned HG001 library on CPU. The evaluation used normalized passing calls, GIAB v4.2.1 confident regions, and aardvark genotype matching across chr1–22. The comparison build without early nomination disabled only `strand_merged_alleles` in candidate selection and otherwise used the combined implementation. That build was confined to the experiment.

| Implementation | Indel recall | Indel precision | Indel F1 | Truth FN | Query FP | Truth FN due to GT | Query FP due to GT |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ben, `a0563ca` | 0.973924 | 0.980576 | 0.977239 | 12,907 | 9,527 | 2,524 | 2,316 |
| Pascal, `5200068` | 0.976967 | 0.985205 | 0.981069 | 11,401 | 7,225 | 1,393 | 2,541 |
| Combined without early nomination | 0.976847 | 0.985228 | 0.981020 | 11,460 | 7,213 | 1,409 | 2,553 |
| Merged | 0.977227 | 0.985478 | 0.981335 | 11,272 | 7,092 | 1,397 | 2,536 |

Keeping early nomination in the combined caller fixes a net 188 truth FN and 121 query FP. Against Pascal's tip the merged caller fixes a net 129 truth FN and 133 query FP. Its insertion F1 rises from 0.977971 to 0.978486 and deletion F1 from 0.983974 to 0.984007. Relative to Ben's tip, query FP due to genotype increase by 220 despite the overall gain in precision.

Across 10,000 paired resamples of 5 Mb genomic blocks, the merged indel F1 gain in percentage points is 0.4096 over Ben's tip (95% interval 0.3857 to 0.4338), 0.0267 over Pascal's tip (0.0214 to 0.0323), and 0.0315 over the build without early nomination (0.0259 to 0.0372). These intervals describe genomic variation within this one sample and library.

On the report's targeted examples, the merged caller retains exactly Ben's 24/30 section 3c and 3/3 section 4a homozygous insertions. Pascal's tip recovers 1/30 and 1/3. On an NVIDIA L4 the merged caller's 130 indel VCF records across those windows matched the CPU call in every field, including the filtered alternatives under `--all`. The merged and Pascal runs both have SNV F1 0.992735, compared with 0.992715 for Ben's tip. All 3,802,820 normalized autosomal SNV alleles and unphased genotypes match Pascal's run. At 70, the GT field differs only in phase or phasing status.

## Phase-informed genotype audit (9 December report, section 5b)

A homozygous call has no phase vote of its own. Fragments reaching another heterozygous SNP or indel can still distinguish a true homozygote with stutter from two repeat lengths that segregate on opposite alleles. The diagnostic runs during segment phasing, before overlap trimming and phase-dependent CpG calling. Enable the debug target `RASTAIR_LOG=rastair::phasing::dosage=debug`. Each tab-separated `dosage` row contains the contig, 1-based anchor, REF, ALT, first-pass copies, number of assigned fragments, and unlinked then linked log10 likelihoods for zero, one and two copies. Only candidates with retained pair-HMM rows can be audited.

The audit reuses the phaser's trusted markers and excludes markers whose scored event span overlaps the candidate cluster. With several remaining markers it refits their relative phase if the exclusion removed a marker. A single marker can assign fragments directly. Across disconnected blocks it uses the block reaching the most informative fragments, with ties resolved by site order before reading the target allele preferences. Within the chosen block each fragment uses the strongest vote on either side, capped by vote and phase quality. The pair-HMM scores each fragment once with those haplotype weights and averages the two possible block orientations **after** summing fragment log likelihoods. It retains the existing CpG, mismapping and artefact accounts and conditions each candidate's dosage on the other events' first-pass HMM presence. Unassigned fragments keep their ordinary equal mixture.

Other callers bring haplotype evidence into genotyping at different points. GATK HaplotypeCaller scores locally assembled haplotypes and marginalizes read likelihoods to the alleles at a site. Octopus infers genotype posteriors over haplotypes, the closest precedent for evaluating competing diploid explanations. DeepVariant's long-read small models use allele features calculated separately for each read haplotype. Here the extra information comes from short TAPS fragments linking a candidate to a marker outside its local cluster. [GATK likelihood calculation](https://gatk.broadinstitute.org/hc/en-us/articles/360036227632-Evaluating-the-evidence-for-haplotypes-and-variant-alleles-HaplotypeCaller-and-Mutect2) · [Octopus methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7611855/) · [DeepVariant small model](https://github.com/google/deepvariant/blob/r1.10/docs/deepvariant-small-model-details.md)

**Benchmark.** The nominal 30× DRAGEN-aligned HG001 BAM is the report sample. A second run used the nominal 10× replicate 1 with the same aligner and genome. All 22 autosomes were scored against GIAB v4.2.1 with aardvark. On both inputs every emitted VCF data row, including GT, PS and PQ, matched the corresponding archived caller. Candidate changes were evaluated in separate genotype-only VCFs. A change required agreement between first-pass dosage and the unlinked likelihood winner, a different linked winner and a tenfold lead over each alternative. The replay abstained at incompatible or ambiguous same-position edits. The dosage-only arm allowing both directions was added after examination of the two predefined arms. [Selection and replay scripts](/users/ludwig/ikb109/sharedscratch/block-dosage-ldlXCvmQ/final/selection.txt) · [Per-allele proposals and evaluation](/users/ludwig/ikb109/sharedscratch/block-dosage-ldlXCvmQ/final) · [10× evaluation](/users/ludwig/ikb109/sharedscratch/block-dosage-ldlXCvmQ/10x)

| Depth | Projected changes | 5b remaining | 5a remaining | Joint indel FN / FP | Joint indel F1 | SNV F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 30× | First pass | 2,536 | 1,397 | 11,272 / 7,092 | 0.981335 | 0.992735 |
| 30× | Homozygous indel to heterozygous only | 2,413 | 1,398 | 11,273 / 6,969 | 0.981459 | 0.992735 |
| 30× | Both dosage directions, called SNVs and indels | 2,443 | 1,362 | 11,237 / 6,999 | 0.981465 | 0.992795 |
| 30× | All eligible changes, including allele presence | 2,443 | 1,359 | 11,120 / 6,999 | 0.981586 | 0.992815 |
| 10× | First pass | 14,137 | 4,519 | 55,975 / 27,498 | 0.912527 | 0.972861 |
| 10× | Homozygous indel to heterozygous only | 13,887 | 4,520 | 55,977 / 27,248 | 0.912783 | 0.972861 |
| 10× | Both dosage directions, called SNVs and indels | 13,914 | 4,453 | 55,911 / 27,276 | 0.912825 | 0.972971 |
| 10× | All eligible changes, including allele presence | 13,914 | 4,453 | 55,736 / 27,134 | 0.913161 | 0.973005 |

On the 30× input, 869,924 of 2,006,477 scored indel candidates and 2,140,211 of 4,230,481 scored SNV candidates had at least one assigned fragment. Revising only homozygous indels recovered 123 of the report's 2,536 excess-copy errors, including 89 in homopolymers of at least 10 bases. It introduced one opposite error, chr18:76,920,551 C>CA, where six linked fragments favored the heterozygote by 11:1. Allowing both dosage directions fixed 123 and introduced 30 type-5b errors, and fixed 36 and introduced one type-5a error. On this input the set of indel errors due to absent or spurious alleles was identical in the dosage-only replay. With allele presence open, the replay rescued 138 true indel promotions and added 72 false alleles among the newly promoted indels that could be matched in the confident regions. [Error changes](/users/ludwig/ikb109/sharedscratch/block-dosage-ldlXCvmQ/final/error-diff.tsv) · [Promotion classifications](/users/ludwig/ikb109/sharedscratch/block-dosage-ldlXCvmQ/final/promotions.tsv)

At chr20:8,402,678 CA>C, 27 assigned fragments moved the log10 heterozygote/homozygote likelihood ratio from −0.44 to +3.44. At chr20:1,100,084 only one fragment passed the anchor gates. At the report example chr14:80,526,986, zero qualified. The 30× replay with all eligible changes retained the 24/30 section 3c and 3/3 section 4a recoveries, and passing variant genotypes in all 12 pinned example windows matched baseline. On the 18 autosomes excluding chr3, chr12, chr14 and chr20, joint indel F1 gained 0.0248 percentage points with all eligible changes (paired 95% interval 0.0209 to 0.0287), and 0.0132 points with the two-direction dosage change (0.0102 to 0.0157). These intervals resample whole autosomes 5,000 times and describe variation within HG001. [Protected examples](/users/ludwig/ikb109/sharedscratch/block-dosage-ldlXCvmQ/final/protected.tsv) · [Paired intervals](/users/ludwig/ikb109/sharedscratch/block-dosage-ldlXCvmQ/final/paired.tsv)

For the two-direction dosage projection, a separate run of the production phaser measured switches between adjacent Platinum Genomes heterozygous SNPs in each emitted phase set. Revised SNPs went through the usual phasing gates. Indels revised to homozygous lost their phase votes, and newly heterozygous indels were excluded as bridges. At 30× the baseline had 210 switches in 926,095 pairs and the refit had 191 in 926,349. Of 925,644 pairs present in both runs, two gained a switch and none lost one. At 10× the corresponding totals were 92 in 608,595 and 90 in 608,702, with one switch gained and none lost among 608,449 common pairs. The lower totals reflect changes in which pairs are assessable after re-genotyping. The refitted heterozygous SNP sets matched the projected genotype edits on all 22 autosomes at each depth. This test covers SNP phase with conservative indel bridging. Methylation accuracy and switch rates for the allele-presence projection were outside this experiment. [Switch counts](/users/ludwig/ikb109/sharedscratch/block-dosage-ldlXCvmQ/final/phase/switch-summary.tsv) · [Platinum Genomes truth release](https://github.com/Illumina/PlatinumGenomes/blob/master/files/2017-1.0.files)

**Implemented one-way rule.** The default caller now applies the biallelic `1/1 → 0/1` rule to both SNPs and indels. The first-pass markers supply all revision evidence. Revised SNPs go through the final phasing gates, and revised indels stay unphased. CpG calling reads the revised genotypes. Where two adjacent heterozygotes include a revised SNP, their common phase set decides their pairing if available. The local pair-HMM otherwise compares pairs compatible with their written dosage.

On the same 22 HG001 autosomes at 30× and 10×, the release binary made exactly the predicted edits. Every revised VCF record had the heterozygote at PL 0 and both homozygotes at PL ≥10. At 30×, SNPs had 395 fewer false homozygotes and 11 more false heterozygotes, and indels had 123 fewer and one more, respectively. At 10× the corresponding changes were 553 fewer and nine more for SNPs, 250 fewer and one more for indels. No SNP pair phased in both runs gained a switch at either depth. All 12 pinned windows retained their passing genotypes at 30×, section 3c retained 24/30 recoveries and section 4a retained 3/3. [Caller comparison](/users/ludwig/ikb109/sharedscratch/one-way-caller-B80lDhjb/production/summary.tsv) · [Phase counts](/users/ludwig/ikb109/sharedscratch/one-way-caller-B80lDhjb/production/verification.txt) · [Regression panels](/users/ludwig/ikb109/sharedscratch/one-way-caller-B80lDhjb/production/protected.tsv)

**All blocks.** Every block reaching at least two of a candidate's fragments now contributes, each with its own orientation averaged out, rather than only the block reaching the most fragments. A homozygous call casts no phase vote, so a true heterozygote often sits between two blocks that only it would join. A component is solved again only when a left-out site shares it with two or more reached markers, and the last refit is reused by the next candidate. On all 22 HG001 autosomes the build made 36 new `1/1 → 0/1` revisions at 30× and dropped 13 of the one-way caller's; at 10× it made 44 and dropped 22. Genotype errors fell by 16 SNVs and no indels at 30×, and by 10 SNVs and 3 indels at 10×. SNV F1 moved from 0.992794 to 0.992797 at 30×, and indel F1 was unchanged at 0.981459. Three alternating chr20 runs per build on one node took 72.8–73.5 s against 72.9–73.0 s, with peak RSS 1.16 GB against 1.13–1.16 GB; the dosage review is below 0.1 % of CPU samples. [Summary](/users/ludwig/ikb109/sharedscratch/dosage-allblocks-oqjN7u/summary.tsv) · [Changed calls](/users/ludwig/ikb109/sharedscratch/dosage-allblocks-oqjN7u/changes.tsv) · [Timing](/users/ludwig/ikb109/sharedscratch/dosage-allblocks-oqjN7u/timing/times.tsv)

## Two lengths at one anchor

**Where the errors were.** On all 22 HG001 autosomes at 30× after the all-blocks build, 1,804 of the 2,413 false homozygous indels sat in a comparison region whose truth held a second indel allele the caller missed, a two-length heterozygote called as one length. The missed allele shared the called one's anchor in 1,632 cases, differed from it by 1–2 bp in 1,144 of 1,850, and was the longer of the two twice as often. At chr20:12,905,494 (`A>ATT`/`A>ATTT` in a T run) the verdict's best pair was the true `+TT/+TTT` heterozygote, but only 0.94 log10 above `+TT/+TT`, because each read prefers its own length by about 0.65 log10. The second allele missed `Margin::PRESENT`, and `+TT` was written `1/1`. On chr20, 21 of 40 such missed alleles were scored and rejected, and 19 were never candidates.

**Change.** The phase-linked review gained a second revision: a homozygous indel with one uncalled indel at its anchor becomes a `1/2` record when the linked genotype likelihoods over the two put `1/2` tenfold above every other genotype and the unlinked ones do not. Stutter lands on both haplotypes and a second allele on one, so linkage separates them where read counts cannot. The record's `QUAL` is the lower of the called allele's margin and the second allele's linked presence. `RASTAIR_LOG=rastair::phasing::compound=debug` writes each candidate the linked fragments reach, with its six unlinked and six linked genotype likelihoods.

**Results** (aardvark, genotype level, against the all-blocks build 49ed69c):

| Depth | Type | Truth FN | Query FP | False homozygotes | False heterozygotes | F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 30× | Indel | 11,273 → 11,101 | 6,969 → 6,801 | 2,413 → 2,223 | 1,398 → 1,404 | 0.981459 → 0.981808 |
| 30× | Insertion | 7,138 → 7,053 | 3,074 → 3,003 | 1,269 → 1,183 | 851 → 855 | 0.978561 → 0.978892 |
| 30× | Deletion | 4,135 → 4,048 | 3,895 → 3,798 | 1,144 → 1,040 | 547 → 549 | 0.984177 → 0.984543 |
| 10× | Indel | 55,977 → 55,632 | 27,245 → 26,920 | 13,884 → 13,520 | 4,520 → 4,534 | 0.912786 → 0.913516 |

SNV rows were identical at both depths. Indel errors fell on 20 of 22 autosomes at 30× (one rose, one was unchanged) and on all 22 at 10×. Linked fragments reached 21,198 candidates at 30× and 7,178 at 10×, and 813 and 780 were revised. Of the revised records inside the confident regions, 177 became correct and 6 became wrong at 30×, against 350 and 15 at 10×; 612 and 383 revisions lay outside the regions, mostly in long tracts GIAB leaves out. None of the 45 protected loci (sections 3c and 4a and the 12 pinned windows) changed. The reach is bounded by linkage: at the chr20 example no fragment reached a marker. chr20 at 30× took 1:23 with 1.12 GB peak RSS on a node other than the baseline's, so this is not a timing comparison; the review only computes the two-allele likelihoods for homozygous indels with a sibling at their anchor. [Summary](</users/ludwig/ikb109/sharedscratch/compound-enT9rA/summary.tsv>) · [Changed calls](</users/ludwig/ikb109/sharedscratch/compound-enT9rA/changes.tsv>) · [Classification](</users/ludwig/ikb109/sharedscratch/compound-enT9rA/classify.log>)

## Phase review of every indel genotype

**Why phase, not a better stutter model.** After the two-length change, 5,716 homopolymer tracts of 10 or more bases were still wrong at 30× in the confident regions, and rastair already made fewer errors there than DRAGEN on the same alignments (7,096 against 7,513 in runs of 10+ at 30×; 40,598 against 43,967 at 10×). The spanning reads favoured rastair's wrong alleles at 2,432 of those tracts and were even at 692, and a genotyper counting read lengths alone did worse than rastair. In A/T runs of 13–15 bases 26 % of fragments show a wrong length, at 16–18 bases 37 %, at 19–21 bases 44 %, more often one unit short than one long. The two mates of a fragment agree on the wrong length (they disagree at 2–6 % of fragments in runs of 10 or more), so it is PCR stutter in the molecule, not sequencing error. Its rate varies between loci far beyond the binomial, and 1–3 bp of flanking sequence explains only 15–33 % of that. Duplicates are marked (5 % of reads), and the 5×–40× replicates are downsamples of one library pool, so per-locus rates could not be checked across libraries. Phase is the evidence outside the read counts: stutter falls on both chromosomes, an allele on one. [Homopolymer strata](</users/ludwig/ikb109/sharedscratch/hp-GNkbv7/strat.log>) · [Stutter by locus](</users/ludwig/ikb109/sharedscratch/hp-GNkbv7/stutter_var.log>) · [Mates](</users/ludwig/ikb109/sharedscratch/hp-GNkbv7/mates.log>)

**Change.** Every indel column that is not itself a phase site and has no called SNV is reviewed: over the reference and its scored indels (one record, up to two alleles at one anchor), the linked genotype likelihoods replace the first pass's genotype with their likeliest when it leads every other tenfold and does not on the reads alone. This includes the one-way `1/1 → 0/1` rule and the two-length rule above. The reference sequence is not available to the phasing step, so the review is not limited to repeats; outside them the reads usually decide alone. `RASTAIR_LOG=rastair::phasing::indels=debug` writes each reviewed column with its unlinked and linked likelihoods.

**Results** (aardvark, genotype level, against the two-length build):

| Depth | Type | Truth FN | Query FP | False homozygotes | False heterozygotes | F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 30× | Indel | 11,101 → 10,327 | 6,801 → 6,929 | 2,223 → 2,229 | 1,404 → 1,386 | 0.981808 → 0.982478 |
| 30× | Insertion | 7,053 → 6,675 | 3,003 → 3,077 | 1,183 → 1,186 | 855 → 841 | 0.978892 → 0.979547 |
| 30× | Deletion | 4,048 → 3,652 | 3,798 → 3,852 | 1,040 → 1,043 | 549 → 545 | 0.984543 → 0.985228 |
| 10× | Indel | 55,632 → 53,584 | 26,920 → 27,136 | 13,520 → 13,548 | 4,534 → 4,480 | 0.913516 → 0.915612 |

SNV rows changed only by aardvark's matching (2 and 3 fewer FP). Indel errors fell on all 22 autosomes at both depths. By direction, with the error records within 5 bp before and after each change (most changes lie outside the confident regions, where nothing is counted):

| Depth | Change | Records changed | Outside the regions | Errors before → after |
| --- | --- | ---: | ---: | ---: |
| 30× | `0/0 → 0/1` | 4,565 | 3,703 | 789 → 231 |
| 30× | `0/1 → 0/0` | 446 | 392 | 57 → 15 |
| 30× | `0/1 → 1/1` | 288 | 261 | 22 → 8 |
| 30× | `0/1 → 1/2` or `0/0 → 1/2` | 361 | 296 | 69 → 41 |
| 30× | in runs of 10+, any | 3,093 | 2,530 | 509 → 127 |
| 10× | `0/0 → 0/1` | 4,887 | 2,634 | 2,029 → 439 |
| 10× | `0/1 → 0/0` | 461 | 291 | 182 → 18 |
| 10× | `0/1 → 1/1` | 316 | 222 | 87 → 54 |
| 10× | `0/1 → 1/2` or `0/0 → 1/2` | 238 | 153 | 88 → 45 |
| 10× | in runs of 10+, any | 4,053 | 2,264 | 1,634 → 347 |

Every direction removes errors; promotions of an uncalled indel to `0/1` carry most of the gain and add most of the 128 (30×) and 216 (10×) new false calls. Three alternating chr20 runs per build on one node took 73.1–76.3 s against 73.1–76.4 s for the two-length build, peak RSS 1.13–1.15 GB for both. Methylation output beside revised indels was not evaluated. [Summary](</users/ludwig/ikb109/sharedscratch/fullreview-1E3SEW/report.log>) · [Changed calls](</users/ludwig/ikb109/sharedscratch/fullreview-1E3SEW/changes.tsv>) · [By direction](</users/ludwig/ikb109/sharedscratch/fullreview-1E3SEW/directions.tsv>) · [Timing](</users/ludwig/ikb109/sharedscratch/fullreview-1E3SEW/timing/times.tsv>)
