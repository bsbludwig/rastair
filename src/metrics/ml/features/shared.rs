use super::define_features;
use super::orientation::{Orientation, Oriented};
use super::utils::{one_hot_encode_base, safe_div};
use crate::{
    metrics::{AlleleMetrics, MetricsForAlt, PileupMetrics, PositionMetrics},
    utils::{IntoF32 as _, SequenceContext},
};
use seqair_types::Base;

/// A site's inputs to the [`common_sections`], in its row's [`Orientation`].
pub struct OrientedSite<'a> {
    pub reference: Oriented<Base>,
    pub context: Oriented<SequenceContext>,
    pub reference_allele: Oriented<AlleleMetrics>,
    pub alt: Oriented<AlleleMetrics>,
    /// Holds no strand.
    pub position: &'a PositionMetrics,
    pub engine: [f32; 5],
}

impl<'a> OrientedSite<'a> {
    pub fn new(current: &MetricsForAlt<'a>) -> Self {
        let orientation = Orientation::of(current);
        let column = current.metrics;
        let position = &column.pos_metrics;
        Self {
            reference: orientation.orient(&column.reference_base),
            context: orientation.orient(&column.context),
            reference_allele: orientation.orient(&column.ref_metrics),
            alt: orientation.orient(current.alt),
            position,
            engine: engine_features(column, current.alt.base, position.expected_depth),
        }
    }
}

/// The features every ML model shares, in two sections separated by
/// per-model features.
pub fn common_sections(site: &OrientedSite<'_>) -> (CommonSectionA, CommonSectionB) {
    let OrientedSite { reference, context, reference_allele: r, alt, position: pos, engine } = site;
    let depth = pos.depth.f();
    // Prevent division by zero resulting in NaN values
    let depth = if depth > 0.0 { depth } else { 1.0 };
    // Read counts enter relative to the run's depth, not as counts, so that a
    // model trained at one depth reads a library of another alike.
    let expected = pos.expected_depth;

    let (p1a, p1c, p1g, p1t) = one_hot_encode_base(context.before_2);
    let (p2a, p2c, p2g, p2t) = one_hot_encode_base(context.before_1);
    let (p4a, p4c, p4g, p4t) = one_hot_encode_base(context.after_1);
    let (p5a, p5c, p5g, p5t) = one_hot_encode_base(context.after_2);

    let (ref_a, ref_c, ref_g, ref_t) = one_hot_encode_base(**reference);
    let (alt_a, alt_c, alt_g, alt_t) = one_hot_encode_base(alt.base);

    let a = CommonSectionA {
        base_encoding: [ref_a, ref_c, ref_g, ref_t, alt_a, alt_c, alt_g, alt_t],
        position_metrics: [
            pos.mapq.f(),
            safe_div(pos.mapq0.f(), expected),
            safe_div(pos.depth.f(), expected),
        ],
        context_encoding: [
            p1a, p1c, p1g, p1t, p2a, p2c, p2g, p2t, p4a, p4c, p4g, p4t, p5a, p5c, p5g, p5t,
        ],
        region_entropy: pos.region_entropy.f(),
        depth_ratios: [
            r.depth.f() / depth,
            alt.depth.f() / depth,
            r.strand_count.ot.f() / depth,
            r.strand_count.ob.f() / depth,
            alt.strand_count.ot.f() / depth,
            alt.strand_count.ob.f() / depth,
        ],
    };
    let b = CommonSectionB {
        base_quality_metrics: [
            r.baseq.f(),
            alt.baseq.f(),
            r.baseq_s.ot.f(),
            r.baseq_s.ob.f(),
            alt.baseq_s.ot.f(),
            alt.baseq_s.ob.f(),
        ],
        mapping_quality_metrics: [
            r.mapq_s.ot.f(),
            r.mapq_s.ob.f(),
            alt.mapq_s.ot.f(),
            alt.mapq_s.ob.f(),
            r.mapq.f(),
            alt.mapq.f(),
        ],
        read_metrics: [
            r.position_in_read.f(),
            alt.position_in_read.f(),
            r.num_aligned_bases.f(),
            alt.num_aligned_bases.f(),
            r.num_indels.f(),
            alt.num_indels.f(),
        ],
        engine: *engine,
    };
    (a, b)
}

/// `ev_presence` (1 − P(no copy)), `ev_margin_rel`, `ev_ad_ref_rel`,
/// `ev_ad_alt_rel` and `ev_events` of `alt`'s substitution event, or zeros
/// when no cluster scored it: always in the cascade's first stage, never in
/// the second, which scores only engine-scored alts. Both stages share the
/// layout; the first stage's forests never split on the constant zeros.
///
/// The margin, a log10 likelihood ratio, and the read counts grow with depth,
/// so they enter over the `expected` depth.
fn engine_features(column: &PileupMetrics, alt: Base, expected: f32) -> [f32; 5] {
    let Some(scores) = column.snv_scores.as_deref() else { return [0.0; 5] };
    let Some(event) = scores.base_event_at(column.pos, alt) else { return [0.0; 5] };
    // 1 − P(no copy), written as the sum of the others because all three
    // are zero when no pair explains the reads.
    let [_, one, two] = scores.copy_posteriors(event);
    let presence = one + two;
    let margin = scores.verdict().margin(event).map_or(0.0, |m| m.log10());
    let support = scores.reads_over(&[event]).ad;
    let reads = |i: usize| support.get(i).copied().unwrap_or(0).f();
    [
        presence.f(),
        safe_div(margin.f(), expected),
        safe_div(reads(0), expected),
        safe_div(reads(1), expected),
        scores.cluster().events().len().f(),
    ]
}

define_features! {
    /// First contiguous block of the [`common_sections`] (34 features).
    ///
    /// The alt-based models interleave a model-specific scalar (`alt_score`)
    /// between this section and [`CommonSectionB`], which is why the common
    /// features are split into two `#[repr(C)]` pieces instead of one.
    ///
    /// Written in the site's [`Orientation`]: bases and context as that
    /// strand reads them, `sense` the strand that reads it (OT when it is the
    /// reference's), `anti` the other.
    pub struct CommonSectionA {
        array base_encoding: 8 = [
            "ref_A", "ref_C", "ref_G", "ref_T", "alt_A", "alt_C", "alt_G", "alt_T",
        ];
        array position_metrics: 3 = ["pos_mapq", "pos_mapq0_rel", "pos_depth_rel"];
        array context_encoding: 16 = [
            "ctx_before_2_A", "ctx_before_2_C", "ctx_before_2_G", "ctx_before_2_T",
            "ctx_before_1_A", "ctx_before_1_C", "ctx_before_1_G", "ctx_before_1_T",
            "ctx_after_1_A", "ctx_after_1_C", "ctx_after_1_G", "ctx_after_1_T",
            "ctx_after_2_A", "ctx_after_2_C", "ctx_after_2_G", "ctx_after_2_T",
        ];
        scalar region_entropy;
        array depth_ratios: 6 = [
            "depth_ratio_ref", "depth_ratio_alt",
            "depth_ratio_ref_sense", "depth_ratio_ref_anti",
            "depth_ratio_alt_sense", "depth_ratio_alt_anti",
        ];
    }
}

define_features! {
    /// Second contiguous block of the [`common_sections`] (23 features).
    pub struct CommonSectionB {
        array base_quality_metrics: 6 = [
            "baseq_ref", "baseq_alt",
            "baseq_ref_sense", "baseq_ref_anti", "baseq_alt_sense", "baseq_alt_anti",
        ];
        array mapping_quality_metrics: 6 = [
            "mapq_ref_sense", "mapq_ref_anti", "mapq_alt_sense", "mapq_alt_anti",
            "mapq_ref", "mapq_alt",
        ];
        array read_metrics: 6 = [
            "pos_from_5p_ref", "pos_from_5p_alt",
            "num_aligned_ref", "num_aligned_alt",
            "num_indels_ref", "num_indels_alt",
        ];
        array engine: 5 = [
            "ev_presence", "ev_margin_rel", "ev_ad_ref_rel", "ev_ad_alt_rel", "ev_events",
        ];
    }
}

/// Calculate `alt_score` for methylation-aware contexts (CpG and denovo CpG)
///
/// This uses strand-specific calculations:
/// - For C bases: uses OB (original bottom) strand
/// - For G bases: uses OT (original top) strand
pub fn alt_score_methylation_aware(
    alt: &AlleleMetrics,
    r: &AlleleMetrics,
    check_base: Base,
) -> f32 {
    use Base::*;

    if check_base == C {
        (alt.strand_count.ob.f() * alt.baseq_s.ob.f() + 1.0).log2()
            - (r.strand_count.ob.f() * r.baseq_s.ob.f() + 1.0).log2()
    } else {
        // For G or any other base, use OT strand
        (alt.strand_count.ot.f() * alt.baseq_s.ot.f() + 1.0).log2()
            - (r.strand_count.ot.f() * r.baseq_s.ot.f() + 1.0).log2()
    }
}

/// Calculate `alt_score` for non-methylation contexts
///
/// This uses combined strand data (total depth * average base quality)
pub fn alt_score_generic(alt: &AlleleMetrics, r: &AlleleMetrics) -> f32 {
    (alt.depth.f() * alt.baseq.f() + 1.0).log2() - (r.depth.f() * r.baseq.f() + 1.0).log2()
}
