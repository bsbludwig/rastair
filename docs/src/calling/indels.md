# Indel Calling

As of version 2.3.0, rastair will calling @indel:pl variants in the `call` workflow automatically. See the [CLI reference][cli-indels] for the options.

[cli-indels]: ../cli.md#indel-options

## How Indels Are Called

Rastair uses a methylation-aware pair hidden Markov model (pairHMM) and haplotyping approach for indel calling.

Indel positions at most 20 bases apart are called together, as one cluster: an aligner often spells one event differently in different reads, and one allele can carry two events close together.
A cluster's initial candidates are its observed indel alleles with at least `--min-indel-ao` reads and 5% of the position's depth, the best supported first, at most four per cluster and at most two at one position.
An inserted sequence is counted as the reads of both strands spell it together: TAPS reads a methylated CpG inside an insertion as `TG` on the top strand and `CA` on the bottom, and the three spellings of one insertion are one candidate, spelled from the strand that does not convert each base (the bottom strand's `C`, the top strand's `G`); a real `TG` or `CA` stays itself when the reads of that strand show it.

An indel that makes or holds a methylated CpG can also be aligned at different places on the two strands: deleting `AT` from `GACATG` makes `GACGTG`, which top-strand reads show as `GATGTG` (the reference without `AC`) and bottom-strand reads as `GACATG` (without `TG`), so no read spells the deletion itself.
Within a cluster, a candidate (nearly) only top-strand reads carry and one (nearly) only bottom-strand reads carry that add or remove the same number of bases are merged into the one sequence both strands would read that way (a top-strand `T` against a bottom-strand `C` before a `G` is a methylated `C`, a top-strand `G` against a bottom-strand `A` after a `C` a methylated `G`). If that is a single indel, it is scored too, with the reads of both; the reads of one strand alone never make one. Each candidate is merged once, with the partner that gives the most reads. When reads also spell the merged indel, a spelling with three reads or more is dropped as its converted reading; otherwise the spellings stay candidates.
A candidate some reads spell but too few for that floor is recounted where the floor is `--min-indel-ao` both at the run's median depth and at its position (up to 40× at the default): the aligner often writes no indel in a true indel's other reads, but a soft clip, mismatches, or a read ending inside its repeat. Rastair scores the read pairs near the candidate that could carry it against the reference with and without it, and each that fits it better by `--indel-recount` (log10, default 3.5), its MAPQ / 10 capping that, counts for it. A recounted candidate ranks after every candidate that reached the floor, and one overlapping such a candidate is not recounted, since that candidate's clipped reads fit its parts as well.
Rastair builds a local haplotype for every combination of candidates one allele can carry: the reference, each candidate, and candidates at different positions together (two at the same position, or a deletion over another candidate's position, cannot be on the same allele).
Every read covering the cluster is then aligned to each haplotype by a pairHMM that takes into a account the possibility of chemical conversion when calculating the probability of a read given a haplotype.
We also discount gaps inside tandem repeats within a read, where polymerase slippage makes them more common.
Both reads of a pair are scored together, as one fragment: they come from one molecule, so a haplotype has to explain both, and a pair whose reads each cover one of two candidates says which allele carries both.
Where the two reads overlap, Rastair first registers them against each other from their bases: it finds the offset at which the two sequences agree best, and refuses when the bases fit another offset about as well, as inside a tandem repeat (a unit of up to 64 bases) whose flanks the overlap does not reach, where the length of the tract between the reads cannot be known.
Two reads whose aligned bases run at least 12 bases past each other's start face outward and are not joined either.
A registered pair is joined into one read, so each base of the molecule counts once and a repeat tract that one read ends in is still seen whole through the other; bases past a read's partner's start, adapter in a pair whose fragment is shorter than a read, are left out.
In a pair whose reverse read was trimmed at its 5' end before alignment the forward read's genomic bases past it are left out as well.
A joined read that none of the cluster's haplotypes can explain, such as one carrying an indel that is not a candidate, is left out of the cluster with its pair.
A base both reads show is scored at a quality that combines theirs: where they agree, the sum of the two qualities plus 5 (two independent errors would have to agree on one of three wrong bases), but no higher than Q38, the rate at which both reads of a pair agree on a wrong base in our TAPS libraries, and never lower than the better read's own; where they disagree, the base with the higher quality at the difference of the two qualities, or neither when they are equal.
A pair that does not register is scored as the read reaching further, or as two reads when they share no base.
`--keep-overlapping-reads` scores both reads whole instead.
Only reads with a mapping quality of at least the `call` minimum and a known strand are used.

Near the cluster, positions where at least five reads show a non-reference base that TAPS conversion cannot explain, most likely a SNV, match any base in every haplotype, so that such a SNV does not count against the reads carrying it.

From these alignments, Rastair calls the cluster in three steps:

1. **Genotype.** It finds the pair of haplotypes, one for each copy of the region, that best explains the reads.
2. **Call.** A candidate is called when the reads are at least ten times likelier with it than without it.
   "Without it" also allows a small share of the reads (10 %) to carry the candidate as an artefact, at a hundredfold prior penalty, so that a weak minority allele is not called as heterozygous.
   This likelihood ratio, as a Phred score, is the record's `QUAL`, which is therefore at least 10.
3. **Record.** `PL` scores every genotype of the record's alleles, with nearby called candidates held fixed; `GT` is the likeliest genotype that contains an alternative allele, and `GQ` is computed as for SNVs (see [Genotyping](genotyping.md)).
   Two alleles called at one position share one record with a `1/2` genotype.
   `AD` assigns each read to the allele whose best haplotype explains it at least 1.6 times better than any haplotype with another allele at that position; reads that fit both about equally count towards neither `AD` nor `DP`.

On chr12 of NA12878, indel calling reaches an F1 of 0.905 (insertions) and 0.923 (deletions) at ~26x against Platinum Genomes, and 0.971 and 0.980 at ~73x against GIAB.

Indels have no strand filter and no @ML model, so `--ml` does not affect them.
Under `--all`, an allele that was evaluated but not called is written as `0/0` with the `low_indel_qual` filter.
Heterozygous indels are phased along with the SNVs (see [genotyping](genotyping.md#phasing)).

## Joint placement across strands

Rastair uses OT and OB reads together to resolve indels whose CIGAR placement differs across a converted CpG. Rastair compares the flanking sequences of two observed indels of the same length, up to 96 bp apart, when different strands predominate at their anchors. If the strand-specific differences can arise from conversion at CpGs on a shared edited sequence, Rastair scores that sequence alongside the original candidates and reference. Every diploid pair is evaluated on the same fragments. This can recover an insertion spelling or deletion anchor that neither strand supplies directly.

A read whose CIGAR indel needs a mismatch beside the gap is counted for another indel of the same kind and length when one methylated CpG of that indel explains the mismatch, and no other indel explains the read. Deleting the `A` of `CAG` makes `CG`, which methylated OT reads show as `TG`; the aligner often writes them as the `C` deleted with an `A>T` mismatch, while OB reads, which show `CA`, are written as the `G` deleted. Counted as the deletion of `A`, the OT reads join the OB spelling as above. A read whose bases spell another indel without any conversion is left as the aligner wrote it.

If two insertion spellings occur exclusively on opposite strands, conversion can also change a base aligned beside the gap. When the reference flanks cannot explain both spellings, Rastair checks fragments carrying each insertion and spanning both flanks. A strict majority on each strand must agree on its sequence and meet the usual support threshold. Overlapping mates count once. If the two sequences identify a single insertion through CpG conversion, the pair-HMM scores it alongside the observed alleles.

Sometimes the fragments strongly support an insertion on each allele, yet every individual spelling falls below the calling threshold. In a joint window of equal-length insertions, Rastair checks which candidate sequences could produce each spanning fragment through CpG conversion on its strand. A distinguishing base keeps its original evidence. For a fragment that fits multiple spellings, Rastair moves their likelihoods toward their mean in proportion to the configured conversion efficiency, conserving the fragment's total likelihood across those spellings. Overlapping mates must agree on the alternatives. This step requires ambiguous fragments on both strands and tenfold support for an insertion on each allele before pooling. Rastair emits a homozygous insertion only if the resulting likelihood for that particular genotype beats every other diploid explanation by at least tenfold.

Rastair keeps every observed candidate when building the joint window. If the full comparison exceeds 96 bp, four candidate events, or two events per anchor, or if the available reads do not span the candidates, the calls from the original clusters stand.

A recovered allele can have alternate `AD=0`: an OT fragment can fit both the genomic allele and the OT spelling, and an OB fragment can fit both the genomic allele and the OB spelling. Together they can favor the genomic genotype even when no single fragment distinguishes its allele from every rival at that anchor.

In the HG001 nominal 30× TAPS library aligned with DRAGEN, reconstruction raised indel F1 from 0.975192 to 0.976289 on 17 held-out autosomes. The gain was 0.1096 percentage points (paired genomic-block 95% interval 0.0995 to 0.1201).
