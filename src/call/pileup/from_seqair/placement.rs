//! A gap can cross a converted CpG while retaining its length. Put both
//! CIGAR spellings on the same flanked reference before comparing their
//! bases. Only the complementary strand can distinguish C from converted T,
//! or G from converted A. The joined spelling must itself contain the CpG
//! and must be realisable as one reference edit. A strand-specific gap may
//! also misplace a converted base in the aligned flank. In that case
//! insertion discovery can supply the fragment sequences at the same flanks.

use crate::call::{pair_hmm::Event, pileup::indels::IndelAllele};
use crate::sequence::Segment;
use seqair_types::{Base, Pos0};

/// Genomic distance between the outer observed anchors. The common window
/// also includes the deleted bases and one reference flank on each side.
pub(crate) const MAX_PLACEMENT_SPAN: u32 = 96;

pub(crate) fn reconcile(
    segment: &Segment,
    top: &Event,
    bottom: &Event,
    read_spellings: impl FnOnce(Pos0, Pos0) -> Option<(Vec<Base>, Vec<Base>)>,
) -> Option<Event> {
    let top_allele = top.allele.as_indel()?;
    let bottom_allele = bottom.allele.as_indel()?;
    let length = top_allele.len();
    let insertion = matches!(top_allele, IndelAllele::Insertion(_));
    if top.anchor == bottom.anchor
        || top.anchor.as_u32().abs_diff(bottom.anchor.as_u32()) > MAX_PLACEMENT_SPAN
        || length == 0
        || length > MAX_PLACEMENT_SPAN as usize
        || bottom_allele.len() != length
        || matches!(bottom_allele, IndelAllele::Insertion(_)) != insertion
    {
        return None;
    }
    let first = top.anchor.min(bottom.anchor);
    let last = top.anchor.max(bottom.anchor);
    let start = segment.pos_to_idx(first).ok()?.checked_sub(1)?;
    let end = segment.pos_to_idx(last).ok()? + if insertion { 2 } else { length + 2 };
    let reference: Vec<_> = segment.sequence.get(start..end)?.iter().map(Base::from).collect();
    if reference.contains(&Base::Unknown) {
        return None;
    }
    let offset = |anchor| segment.pos_to_idx(anchor).ok()?.checked_sub(start)?.checked_add(1);
    let spell = |anchor, allele: &IndelAllele| -> Option<Vec<Base>> {
        let cut = offset(anchor)?;
        let mut seq = reference.get(..cut)?.to_vec();
        match allele {
            IndelAllele::Insertion(bases) => {
                seq.extend_from_slice(bases);
                seq.extend_from_slice(reference.get(cut..)?);
            }
            IndelAllele::Deletion(bases) => {
                if reference.get(cut..cut + length)? != bases.as_ref() {
                    return None;
                }
                seq.extend_from_slice(reference.get(cut + length..)?);
            }
        }
        Some(seq)
    };
    let ot = spell(top.anchor, top_allele)?;
    let ob = spell(bottom.anchor, bottom_allele)?;
    let infer =
        |ot: &[Base], ob: &[Base]| infer_edit(&reference, first, last, length, insertion, ot, ob);
    infer(&ot, &ob).or_else(|| {
        if !insertion {
            return None;
        }
        let left = Pos0::new(first.as_u32().checked_sub(1)?)?;
        let right = Pos0::new(last.as_u32().checked_add(1)?)?;
        let (ot, ob) = read_spellings(left, right)?;
        infer(&ot, &ob)
    })
}

fn infer_edit(
    reference: &[Base],
    first: Pos0,
    last: Pos0,
    length: usize,
    insertion: bool,
    ot: &[Base],
    ob: &[Base],
) -> Option<Event> {
    if ot == ob || ot.len() != ob.len() {
        return None;
    }
    let joined: Vec<_> = ot
        .iter()
        .zip(ob)
        .map(|(&t, &b)| match (t, b) {
            (Base::Unknown, _) | (_, Base::Unknown) => None,
            (a, b) if a == b => Some(a),
            (Base::T, Base::C) => Some(Base::C),
            (Base::G, Base::A) => Some(Base::G),
            _ => None,
        })
        .collect::<Option<_>>()?;
    for (i, (&t, &b)) in ot.iter().zip(ob).enumerate().filter(|(_, (t, b))| t != b) {
        let cpg = match (t, b) {
            (Base::T, Base::C) => joined.get(i + 1) == Some(&Base::G),
            (Base::G, Base::A) => i.checked_sub(1).and_then(|j| joined.get(j)) == Some(&Base::C),
            _ => false,
        };
        if !cpg {
            return None;
        }
    }
    for pos in first.as_u32()..=last.as_u32() {
        let anchor = Pos0::new(pos)?;
        // The window starts one base before the first anchor.
        let cut = usize::try_from(pos - first.as_u32()).ok()? + 2;
        if reference.get(..cut)? != joined.get(..cut)? {
            continue;
        }
        let allele = if insertion {
            if reference.get(cut..)? != joined.get(cut + length..)? {
                continue;
            }
            IndelAllele::Insertion(joined.get(cut..cut + length)?.iter().copied().collect())
        } else {
            if reference.get(cut + length..)? != joined.get(cut..)? {
                continue;
            }
            IndelAllele::Deletion(reference.get(cut..cut + length)?.iter().copied().collect())
        };
        return Some(Event { anchor, allele: allele.into() });
    }
    None
}

/// Rotate an indel through exactly identical reference sequence, preserving
/// its genomic haplotype. Comparing these keys also catches an inferred
/// placement that already occurs under a different CIGAR anchor.
pub(crate) fn canonical(segment: &Segment, event: &Event) -> Option<Event> {
    let allele = event.allele.as_indel()?;
    let (mut bases, insertion) = match allele {
        IndelAllele::Insertion(bases) => (bases.clone(), true),
        IndelAllele::Deletion(bases) => (bases.clone(), false),
    };
    let mut anchor = event.anchor;
    while anchor != Pos0::ZERO {
        let idx = segment.pos_to_idx(anchor).ok()?;
        if segment.sequence.get(idx).map(Base::from) != bases.last().copied() {
            break;
        }
        if event.anchor.as_u32() - anchor.as_u32() == MAX_PLACEMENT_SPAN {
            return None;
        }
        anchor = Pos0::new(anchor.as_u32() - 1)?;
        bases.rotate_right(1);
    }
    let allele =
        if insertion { IndelAllele::Insertion(bases) } else { IndelAllele::Deletion(bases) };
    Some(Event { anchor, allele: allele.into() })
}
