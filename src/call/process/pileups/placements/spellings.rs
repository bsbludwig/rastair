//! Two different genomic insertions can spell the same sequenced fragment
//! after CpG conversion. Only that fragment shares their likelihood. A read
//! carrying a distinguishing base still separates the diploid alternatives.

use super::*;
use crate::call::{
    pair_hmm::{EventIdx, HapIdx, HaplotypeScores},
    phasing::FragmentId,
};
use seqair_types::Probability;

struct Window {
    left: Pos0,
    right: Pos0,
    haplotypes: Vec<(HapIdx, Vec<Base>)>,
}

impl Window {
    fn new(segment: &Segment, scores: &HaplotypeScores) -> Option<Self> {
        let events = scores.cluster().events();
        let first = events.iter().map(|e| e.anchor).min()?;
        let last = events.iter().map(|e| e.anchor).max()?;
        let left = Pos0::new(first.as_u32().checked_sub(1)?)?;
        let right = Pos0::new(last.as_u32().checked_add(1)?)?;
        let start = segment.pos_to_idx(left).ok()?;
        let end = segment.pos_to_idx(right).ok()?;
        let reference = segment.sequence.get(start..=end)?;
        // A flank can itself convert at a CpG whose partner lies outside
        // the observed interval. Only its genomic neighbour is needed.
        let neighbor = |i: Option<usize>| {
            i.and_then(|i| segment.sequence.get(i)).map_or(Base::Unknown, Base::from)
        };
        let preceding = neighbor(start.checked_sub(1));
        let following = neighbor(end.checked_add(1));
        let length = events.first()?.allele.as_indel()?.len();
        let mut haplotypes = Vec::new();
        for (i, event) in events.iter().enumerate() {
            let IndelAllele::Insertion(bases) = event.allele.as_indel()? else { return None };
            if bases.len() != length {
                return None;
            }
            let h = HapIdx::of_event(EventIdx::new(i)?);
            if !scores.cluster().haplotypes().contains(&h) {
                continue;
            }
            let cut = usize::try_from(event.anchor.as_u32() - left.as_u32()).ok()? + 1;
            let (before, after) = reference.split_at_checked(cut)?;
            let seq = std::iter::once(preceding)
                .chain(before.iter().map(Base::from))
                .chain(bases.iter().copied())
                .chain(after.iter().map(Base::from))
                .chain(std::iter::once(following))
                .collect();
            haplotypes.push((h, seq));
        }
        Some(Self { left, right, haplotypes })
    }

    fn matches(
        &self,
        rec: RecordRef<'_, RastairReadExtras>,
        strand: Strand,
    ) -> Option<Vec<HapIdx>> {
        let mut pairs = rec
            .slim()
            .aligned_pairs(rec.store())
            .inspect_err(|error| warn!(?error, "Could not read insertion flanks"))
            .ok()?
            .matches_only();
        let left = pairs.find(|p| p.rpos >= self.left)?;
        let right = pairs.find(|p| p.rpos >= self.right)?;
        if left.rpos != self.left || right.rpos != self.right {
            return None;
        }
        let seq = rec.seq().get(left.qpos.as_usize()..=right.qpos.as_usize())?;
        Some(
            self.haplotypes
                .iter()
                .filter(|(_, hap)| spells(hap, seq, strand))
                .map(|(h, _)| *h)
                .collect(),
        )
    }
}

fn spells(hap: &[Base], observed: &[IupacBase], strand: Strand) -> bool {
    let contexts = hap.array_windows::<3>();
    contexts.len() == observed.len()
        && contexts.zip(observed).all(|(&[left, base, right], b)| {
            match (base, b.to_base(), strand) {
                (Base::Unknown, _, _) => false,
                (a, b, _) if a == b => true,
                (Base::C, Base::T, Strand::OT) => right == Base::G,
                (Base::G, Base::A, Strand::OB) => left == Base::C,
                _ => false,
            }
        })
}

pub(super) fn resolve<'a>(
    scores: &HaplotypeScores,
    segment: &Segment,
    records: impl Iterator<Item = RecordRef<'a, RastairReadExtras>>,
    efficiency: Probability,
) -> Option<HaplotypeScores> {
    if !scores.verdict().unresolved_insertions_on_both_alleles() || *efficiency == 0.0 {
        return None;
    }
    let window = Window::new(segment, scores)?;
    let mut fragments = HashMap::new();
    for rec in records {
        let Some(id) = rec.qname_hash().map(FragmentId::of) else { continue };
        let strand = rec.extra().strand;
        let compatible = strand.and_then(|s| window.matches(rec, s)).unwrap_or_default();
        // A partial or disagreeing overlapping mate can distinguish the
        // alleles. Pool only alternatives compatible with the whole fragment.
        fragments
            .entry(id)
            .and_modify(|(s, h): &mut (_, Vec<HapIdx>)| {
                h.retain(|hap| *s == strand && compatible.contains(hap));
            })
            .or_insert((strand, compatible));
    }
    let mut reads = scores.reads().to_vec();
    let mut ot = false;
    let mut ob = false;
    for read in &mut reads {
        if let Some((Some(strand), haps)) = read.fragment.and_then(|id| fragments.get(&id))
            && haps.len() > 1
            && read.pool_insertions(haps, efficiency)
        {
            match strand {
                Strand::OT => ot = true,
                Strand::OB => ob = true,
            }
        }
    }
    if !ot || !ob {
        return None;
    }
    let pooled = HaplotypeScores::new(scores.cluster().clone(), reads.into())?;
    pooled.verdict().resolved_single_event_homozygote().then_some(pooled)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn converted_flanks_use_the_genomic_neighbor_outside_the_read_window() {
        let hap = Base::from_ascii_vec(b"CGACG".to_vec());
        let top = IupacBase::from_ascii_slice(b"GAT");
        let bottom = IupacBase::from_ascii_slice(b"AAC");
        assert!(spells(&hap, &top, Strand::OT));
        assert!(spells(&hap, &bottom, Strand::OB));
        assert!(!spells(&hap, &top, Strand::OB));
        assert!(!spells(&hap, &bottom, Strand::OT));
        let no_cpg = Base::from_ascii_vec(b"AGACT".to_vec());
        assert!(!spells(&no_cpg, &top, Strand::OT));
        assert!(!spells(&no_cpg, &bottom, Strand::OB));
    }
}
