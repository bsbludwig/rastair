pub mod cpg;
pub mod denovo_cpg;
pub mod others;

pub use cpg::CpgFeatures;
pub use denovo_cpg::DenovoCpgFeatures;
pub use others::OthersFeatures;

#[cfg(test)]
mod tests {
    use super::{CpgFeatures, DenovoCpgFeatures};
    use crate::{
        call::{
            process::{Unscored, ml_row},
            tests::{
                pileup::{PositionInRead, SimpleRead, SimpleReads},
                utils::{ReadLine, create_pileups},
            },
            variant_calling::ReadDirection,
        },
        metrics::{PileupMetrics, ml::types::MlModel},
        utils::MappingQuality,
    };
    use hegel::{TestCase, generators as gs};
    use seqair_types::{Base, Base::*, Strand};

    const BASES: [Base; 4] = [A, C, G, T];

    /// Reads over two columns: each read's two bases and its strand.
    type Reads = Vec<([Base; 2], Strand)>;

    fn complement(base: Base) -> Base {
        match base {
            A => T,
            C => G,
            G => C,
            T => A,
            other => other,
        }
    }

    /// The same molecule read from the other strand: the reference and every
    /// read reverse-complemented, OT and OB swapped.
    fn mirror(reference: [Base; 2], reads: &Reads) -> ([Base; 2], Reads) {
        let flip = |[a, b]: [Base; 2]| [complement(b), complement(a)];
        let other = |strand| match strand {
            Strand::OT => Strand::OB,
            Strand::OB => Strand::OT,
        };
        (
            flip(reference),
            reads.iter().map(|&(bases, strand)| (flip(bases), other(strand))).collect(),
        )
    }

    /// The two columns, with this column's reads at `quality` where given.
    fn columns(
        reference: [Base; 2],
        reads: &Reads,
        quality: Option<(usize, u8)>,
    ) -> [PileupMetrics; 2] {
        let lines = reads
            .iter()
            .map(|&(bases, strand)| ReadLine { bases: bases.to_vec(), strand })
            .collect();
        let (segment, mut pileups) = create_pileups(reference.to_vec(), lines);
        if let Some((column, qual)) = quality
            && let Some(pileup) = pileups.get_mut(column)
        {
            pileup.reads = SimpleReads(
                pileup.reads.iter().map(|read| SimpleRead { qual, ..read.clone() }).collect(),
            );
        }
        [0, 1].map(|i| pileups[i].metrics(&segment).expect("metrics"))
    }

    /// `n` reads over two columns, the first carrying `alt` in the first.
    #[hegel::composite]
    fn reads(tc: &TestCase, alt: Base) -> Reads {
        let n = tc.draw(gs::integers::<usize>().min_value(1).max_value(12));
        (0..n)
            .map(|i| {
                let first = if i == 0 { alt } else { tc.draw(gs::sampled_from(BASES.as_slice())) };
                let second = tc.draw(gs::sampled_from(BASES.as_slice()));
                ([first, second], tc.draw(gs::sampled_from([Strand::OT, Strand::OB].as_slice())))
            })
            .collect()
    }

    #[track_caller]
    fn assert_close(name: &str, one: f32, other: f32, reads: &Reads) {
        assert!((one - other).abs() < 1e-5, "{name}: {one} against {other}, {reads:?}");
    }

    /// One read over five reference positions, the scored column in the middle.
    #[derive(Debug, Clone)]
    struct FullRead {
        bases: [Base; 5],
        strand: Strand,
        direction: ReadDirection,
        /// The middle base's offset in the stored sequence.
        qpos: u32,
        length: u32,
        qual: u8,
        mapq: u8,
    }

    impl FullRead {
        /// The read from the other strand: reverse-complemented, its stored
        /// sequence reversed, so the base keeps its distance from the 5′ end.
        fn mirrored(&self) -> Self {
            let mut bases = self.bases.map(complement);
            bases.reverse();
            Self {
                bases,
                strand: match self.strand {
                    Strand::OT => Strand::OB,
                    Strand::OB => Strand::OT,
                },
                direction: match self.direction {
                    ReadDirection::Forward => ReadDirection::Reverse,
                    ReadDirection::Reverse => ReadDirection::Forward,
                },
                qpos: self.length - 1 - self.qpos,
                ..self.clone()
            }
        }
    }

    #[hegel::composite]
    fn full_reads(tc: &TestCase, reference: [Base; 5]) -> Vec<FullRead> {
        let n = tc.draw(gs::integers::<usize>().min_value(2).max_value(16));
        let base = || gs::sampled_from(BASES.as_slice());
        (0..n)
            .map(|_| {
                let length = tc.draw(gs::integers::<u32>().min_value(5).max_value(151));
                let qpos = tc.draw(gs::integers::<u32>().min_value(2).max_value(length - 3));
                // Mostly the reference, so that columns look like columns.
                let bases = reference.map(|reference| {
                    if tc.draw(gs::integers::<u8>().max_value(3)) == 0 {
                        tc.draw(base())
                    } else {
                        reference
                    }
                });
                FullRead {
                    bases,
                    strand: tc.draw(gs::sampled_from([Strand::OT, Strand::OB].as_slice())),
                    direction: tc.draw(gs::sampled_from(
                        [ReadDirection::Forward, ReadDirection::Reverse].as_slice(),
                    )),
                    qpos,
                    length,
                    qual: tc.draw(gs::integers::<u8>().min_value(2).max_value(41)),
                    mapq: tc.draw(gs::integers::<u8>().min_value(0).max_value(60)),
                }
            })
            .collect()
    }

    /// Columns 1, 2 and 3 of `reference` under `reads`.
    fn full_columns(reference: [Base; 5], reads: &[FullRead]) -> [PileupMetrics; 3] {
        let (segment, mut pileups) = create_pileups(reference.to_vec(), Vec::new());
        [1u32, 2, 3].map(|offset| {
            let column = offset as usize;
            let pileup = pileups.get_mut(column).expect("a column");
            pileup.reads = SimpleReads(
                reads
                    .iter()
                    .map(|read| SimpleRead {
                        base: read.bases[column],
                        qual: read.qual,
                        mapq: MappingQuality::from_byte(read.mapq),
                        strand: read.strand,
                        direction: read.direction,
                        position: PositionInRead {
                            pos: read.qpos + offset - 2,
                            read_length: read.length,
                        },
                        before_base: Some(read.bases[column - 1]),
                        after_base: Some(read.bases[column + 1]),
                        ..SimpleRead::default()
                    })
                    .collect(),
            );
            pileup.metrics(&segment).expect("metrics")
        })
    }

    /// The forests see a site and its strand mirror as one: every alt's row,
    /// and the forest that scores it, are the mirrored alt's, bit for bit.
    #[hegel::test]
    fn canonical_rows_are_mirror_invariant(tc: TestCase) {
        let reference: [Base; 5] =
            std::array::from_fn(|_| tc.draw(gs::sampled_from(BASES.as_slice())));
        let reads = tc.draw(full_reads(reference));
        let mut mirrored_reference = reference.map(complement);
        mirrored_reference.reverse();
        let mirrored: Vec<FullRead> = reads.iter().map(FullRead::mirrored).collect();

        let [before, at, after] = full_columns(reference, &reads);
        let [m_before, m_at, m_after] = full_columns(mirrored_reference, &mirrored);
        let bits = |row: Result<(MlModel, ndarray::Array2<f32>), Unscored>| {
            row.map(|(model, row)| (model, row.iter().map(|v| v.to_bits()).collect::<Vec<_>>()))
        };
        for alt in &at.alts {
            let here = at.alt_metrics(alt.base).expect("the alt");
            let there = m_at.alt_metrics(complement(alt.base)).expect("the mirrored alt");
            assert_eq!(
                bits(ml_row(&here, Some(&before), Some(&after))),
                bits(ml_row(&there, Some(&m_before), Some(&m_after))),
                "alt {} over {reference:?}, {reads:?}",
                alt.base,
            );
        }
    }

    /// TAPS reads a methylated CpG as a `T` at its `C` on OT and as an `A` at
    /// its `G` on OB, so the CpG model's features at a `C>T` with the `G` after
    /// are those at the `G>A`, `C` before, of the same reads from the other
    /// strand.
    #[hegel::test]
    fn cpg_features_are_strand_symmetric(tc: TestCase) {
        let reads = tc.draw(reads(T));
        let [c, g] = columns([C, G], &reads, None);
        let ([mc, mg], mirrored) = mirror([C, G], &reads);
        let [before, at] = columns([mc, mg], &mirrored, None);

        let here = CpgFeatures::extract(&c.alt_metrics(T).expect("the alt"), None, Some(&g))
            .expect("features");
        let there = CpgFeatures::extract(&at.alt_metrics(A).expect("the alt"), Some(&before), None)
            .expect("features");
        assert_close("alt_ad_adj", here.alt_ad_adj, there.alt_ad_adj, &reads);
        assert_close("alt_score_adj", here.alt_score_adj, there.alt_score_adj, &reads);
        assert_close("beta_ratio", here.beta_ratio, there.beta_ratio, &reads);
    }

    /// The de-novo model's features at an `X>C` before a reference `G` are
    /// those at the complementary `X>G` after a reference `C`, of the same
    /// reads from the other strand.
    #[hegel::test]
    fn denovo_features_are_strand_symmetric(tc: TestCase) {
        let reference = [tc.draw(gs::sampled_from([A, G, T].as_slice())), G];
        let reads = tc.draw(reads(C));
        let [x, g] = columns(reference, &reads, None);
        let (mirrored_reference, mirrored) = mirror(reference, &reads);
        let [before, at] = columns(mirrored_reference, &mirrored, None);

        let here = DenovoCpgFeatures::extract(&x.alt_metrics(C).expect("the alt"), None, Some(&g))
            .expect("features");
        let there =
            DenovoCpgFeatures::extract(&at.alt_metrics(G).expect("the alt"), Some(&before), None)
                .expect("features");
        assert_close("alt_ad_adj", here.alt_ad_adj, there.alt_ad_adj, &reads);
        assert_close("alt_score_adj", here.alt_score_adj, there.alt_score_adj, &reads);
        assert_close("sb_adj", here.sb_adj, there.sb_adj, &reads);
        assert_close("beta_ratio", here.beta_ratio, there.beta_ratio, &reads);
    }

    /// A de-novo CpG's `beta_center` is the share of `T` among the `C` and `T`
    /// reads on OT at an `X>C` (of `A` among `G` and `A` on OB at an `X>G`),
    /// also where that base is the reference: at a `T>C` the methylated reads
    /// of the new `C` read as the reference `T`. A strand mirror cannot show
    /// this: it turns a `T>C` into an `A>G`, which loses the same reads.
    #[hegel::test]
    fn the_denovo_beta_counts_converted_reads_of_the_reference_base(tc: TestCase) {
        let reference = tc.draw(gs::sampled_from([A, G, T].as_slice()));
        let n = tc.draw(gs::integers::<usize>().min_value(1).max_value(12));
        let reads: Vec<Base> = (0..n)
            .map(|i| if i == 0 { C } else { tc.draw(gs::sampled_from([C, T].as_slice())) })
            .collect();
        denovo_beta_counts_converted_reads(reference, &reads);
    }

    /// The case [`the_denovo_beta_counts_converted_reads_of_the_reference_base`]
    /// draws only a third of the time: a `T>C`, half its reads converted.
    #[test]
    fn a_t_to_c_denovo_beta_counts_the_reads_that_read_as_t() {
        denovo_beta_counts_converted_reads(T, &[C, T, C, T]);
    }

    /// OT reads showing `bases` at a de-novo `reference>C` CpG; at least one
    /// must be the `C`, so that there is an alt.
    fn denovo_beta_counts_converted_reads(reference: Base, bases: &[Base]) {
        let reference = [reference, G];
        // The partner `G` reads as itself, so it has no alt and `beta_ratio`
        // is `beta_center`'s alone.
        let reads: Reads = bases.iter().map(|&at| ([at, G], Strand::OT)).collect();
        let converted = bases.iter().filter(|&&at| at == T).count() as f32;
        let expected = (converted / bases.len() as f32 + 1.0).log2();

        let [x, g] = columns(reference, &reads, None);
        let here = DenovoCpgFeatures::extract(&x.alt_metrics(C).expect("the alt"), None, Some(&g))
            .expect("features");
        assert_close("beta_ratio at X>C", here.beta_ratio, expected, &reads);

        let (mirrored_reference, mirrored) = mirror(reference, &reads);
        let [before, at] = columns(mirrored_reference, &mirrored, None);
        let there =
            DenovoCpgFeatures::extract(&at.alt_metrics(G).expect("the alt"), Some(&before), None)
                .expect("features");
        assert_close("beta_ratio at X>G", there.beta_ratio, expected, &reads);
    }

    /// `alt_score_adj` is the CpG partner's alt score, its reads at its own
    /// base qualities, as the de-novo model has it: this column's base
    /// qualities do not enter it. A strand mirror cannot show this: the
    /// mirror takes this column's qualities along.
    #[hegel::test]
    fn the_partner_alt_score_ignores_this_columns_qualities(tc: TestCase) {
        let reads = tc.draw(reads(T));
        let quality = tc.draw(gs::integers::<u8>().min_value(2).max_value(39));
        let at_c = |quality| {
            let [c, g] = columns([C, G], &reads, quality);
            CpgFeatures::extract(&c.alt_metrics(T).expect("the alt"), None, Some(&g))
                .expect("features")
                .alt_score_adj
        };
        assert_close("alt_score_adj", at_c(None), at_c(Some((0, quality))), &reads);

        let ([mc, mg], mirrored) = mirror([C, G], &reads);
        let at_g = |quality| {
            let [before, at] = columns([mc, mg], &mirrored, quality);
            CpgFeatures::extract(&at.alt_metrics(A).expect("the alt"), Some(&before), None)
                .expect("features")
                .alt_score_adj
        };
        assert_close("alt_score_adj", at_g(None), at_g(Some((1, quality))), &reads);
    }
}
