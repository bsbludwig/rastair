use crate::{
    call::{
        pair_hmm::HaplotypeScores,
        variant_calling::indel_calling::{IndelRecords, call_on_pair_hmm},
    },
    utils::{Base, ByStrand},
};
use seqair_types::{Pos0, SmallVec, Strand};
use std::sync::Arc;

/// A specific indel allele observed in reads.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum IndelAllele {
    /// Bases inserted after the anchor position (not including the anchor).
    Insertion(SmallVec<Base, 4>),
    /// Reference bases deleted after the anchor position.
    Deletion(SmallVec<Base, 4>),
}

impl IndelAllele {
    pub fn len(&self) -> usize {
        match self {
            Self::Insertion(bases) | Self::Deletion(bases) => bases.len(),
        }
    }

    /// The last inserted base: the one the column after the anchor follows.
    pub fn last_inserted(&self) -> Option<Base> {
        match self {
            Self::Insertion(bases) => bases.last().copied(),
            Self::Deletion(_) => None,
        }
    }

    /// The strand-independent spelling of an insertion: every `T` that a
    /// `G` follows (the next inserted base, or the reference base after the
    /// anchor) is read as a methylated `C` an OT read converted, and every
    /// `A` that a `C` precedes (the previous inserted base, or the anchor) as
    /// a methylated `G` an OB read converted. Both read as a CpG, so TG, CA
    /// and CG spellings of one inserted CpG make one key; the triggers (the
    /// `C` before, the `G` after) are never rewritten, so one pass is a
    /// fixpoint. `N` neither triggers nor is rewritten. A deletion is itself.
    #[must_use]
    pub fn cpg_spelling(&self, flanks: InsertionFlanks) -> Self {
        let Self::Insertion(bases) = self else {
            return self.clone();
        };
        let at = |i: usize| bases.get(i).copied();
        let spelled = (0..bases.len())
            .map(|i| {
                let base = at(i).unwrap_or(Base::Unknown);
                let before = i.checked_sub(1).map_or(Some(flanks.anchor), at);
                let after = at(i + 1).or(flanks.after);
                match base {
                    Base::T if after == Some(Base::G) => Base::C,
                    Base::A if before == Some(Base::C) => Base::G,
                    other => other,
                }
            })
            .collect();
        Self::Insertion(spelled)
    }

    /// The positions of a [`Self::cpg_spelling`] where a faithful strand
    /// tells the CpG from its twin: each `C` a `G` follows (the twin is `T`,
    /// OB reads do not convert it) and each `G` a `C` precedes (the twin is
    /// `A`, OT reads do not convert it).
    fn twin_positions(&self, flanks: InsertionFlanks) -> SmallVec<TwinPosition, 4> {
        let Self::Insertion(bases) = self else {
            return SmallVec::new();
        };
        let at = |i: usize| bases.get(i).copied();
        (0..bases.len())
            .filter_map(|i| {
                let before = i.checked_sub(1).map_or(Some(flanks.anchor), at);
                let after = at(i + 1).or(flanks.after);
                match at(i)? {
                    Base::C if after == Some(Base::G) => {
                        Some(TwinPosition { index: i, faithful: Strand::OB, twin: Base::T })
                    }
                    Base::G if before == Some(Base::C) => {
                        Some(TwinPosition { index: i, faithful: Strand::OT, twin: Base::A })
                    }
                    _ => None,
                }
            })
            .collect()
    }

    fn inserted(&self) -> &[Base] {
        match self {
            Self::Insertion(bases) | Self::Deletion(bases) => bases,
        }
    }
}

/// A base of a CpG spelling that one strand reads faithfully.
#[derive(Debug, Clone, Copy)]
struct TwinPosition {
    index: usize,
    faithful: Strand,
    twin: Base,
}

/// Whether reads of `strand` can show `sequence` as `read` after TAPS: equal
/// but where OT reads show a methylated CpG's `C` as `T`, or OB reads its
/// `G` as `A`, the conversions the pair-HMM's emission scores at the CpG's
/// level rather than as errors. A CpG is a `C` before a `G` of `sequence`,
/// as compair's `CpgRole`s are.
#[must_use]
fn taps_reads_as(sequence: &[Base], read: &[Base], strand: Strand) -> bool {
    let at = |i: usize| sequence.get(i).copied();
    sequence.len() == read.len()
        && sequence.iter().zip(read).enumerate().all(|(i, (&base, &read))| {
            base == read
                || match (base, read, strand) {
                    (Base::C, Base::T, Strand::OT) => at(i + 1) == Some(Base::G),
                    (Base::G, Base::A, Strand::OB) => {
                        i.checked_sub(1).and_then(at) == Some(Base::C)
                    }
                    _ => false,
                }
        })
}

/// The one sequence OT reads would show as `ot` and OB reads as `ob`
/// (`taps_reads_as`), the methylated CpGs the two spell differently
/// restored; `None` when no sequence explains both. Where they differ, only a
/// `T` against a `C` (a CpG's `C` that OT converted) and a `G` against an `A`
/// (a CpG's `G` that OB converted) can be one base.
#[must_use]
pub fn strand_merged(ot: &[Base], ob: &[Base]) -> Option<Vec<Base>> {
    let merged: Vec<Base> = ot
        .iter()
        .zip(ob)
        .map(|(&ot, &ob)| match (ot, ob) {
            (Base::T, Base::C) => Base::C,
            (Base::G, Base::A) => Base::G,
            (ot, _) => ot,
        })
        .collect();
    (taps_reads_as(&merged, ot, Strand::OT) && taps_reads_as(&merged, ob, Strand::OB))
        .then_some(merged)
}

/// The reference bases around an insertion: the anchor, and the base after
/// it (`None` at the end of the segment).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct InsertionFlanks {
    pub anchor: Base,
    pub after: Option<Base>,
}

/// An indel allele as one fragment's alignment spells it, with the strand
/// the fragment was read on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IndelObservation {
    pub allele: IndelAllele,
    pub strand: Option<Strand>,
}

/// One spelling group of a column's observations while they are counted.
struct SpellingGroup {
    key: IndelAllele,
    total: u32,
    strands: ByStrand<u32>,
    votes: SmallVec<TwinVotes, 4>,
}

/// The reads' bases at one twin position of a group's key.
#[derive(Debug, Clone, Copy)]
struct TwinVotes {
    position: TwinPosition,
    /// Reads of either strand showing the key's base, which TAPS never
    /// makes, and faithful-strand reads showing the twin.
    faithful: [u32; 2],
    /// Every read showing the key's base, and the twin, as read.
    literal: [u32; 2],
}

impl TwinVotes {
    fn new(position: TwinPosition) -> Self {
        Self { position, faithful: [0; 2], literal: [0; 2] }
    }

    /// One read showing the key's base (`twin` false) or the twin.
    fn record(&mut self, twin: bool, faithful: bool) {
        let slot = usize::from(twin);
        if let Some(count) = self.literal.get_mut(slot) {
            *count += 1;
        }
        if let Some(count) = self.faithful.get_mut(slot).filter(|_| faithful) {
            *count += 1;
        }
    }

    /// Whether the twin is spelled: by the majority of the reads that tell
    /// the two apart, else by every read's, so that a CpG they do not decide
    /// is spelled as it was read, as it would be without the pooling.
    fn twin_wins(&self) -> bool {
        let [kept, twin] = self.faithful;
        if kept != twin {
            return twin > kept;
        }
        let [kept, twin] = self.literal;
        twin > kept
    }
}

/// The indel alleles a column's reads carry, one observation per fragment.
/// They decide which alleles the pair-HMM scores; the record's evidence is
/// the pair-HMM's.
#[derive(Debug, Clone, Default)]
pub struct IndelCounts {
    pub alleles: SmallVec<IndelAlleleCounts, 2>,
}

impl IndelCounts {
    #[cfg(test)]
    pub fn total_indel_reads(&self) -> u32 {
        self.alleles.iter().map(|a| a.total).sum()
    }

    /// Observations counted by [`IndelAllele::cpg_spelling`], so the TG, CA
    /// and CG spellings of one inserted CpG are one allele. Each group is
    /// spelled by the reads that tell the CpG from its twin. A read showing
    /// the CpG's own base is a vote for it on either strand, because TAPS
    /// makes no `C` and no `G`; a read showing the twin is a vote only on the
    /// faithful strand (OT reads of a real TG are no vote, OB reads of it
    /// are). The twin wins with more votes. At a tie, which no vote at all
    /// is, every read's literal base decides, so an insertion only OT reads
    /// carry as TG is spelled as they read it: a `T` before a `G` is far more often a `T` than a methylated `C`,
    /// and the pooling must not invent CpGs. The grouping key and the vote
    /// sums do not depend on the order of the observations.
    pub(crate) fn aggregate(observations: &[IndelObservation], flanks: InsertionFlanks) -> Self {
        let mut groups: SmallVec<SpellingGroup, 2> = SmallVec::new();
        for observed in observations {
            let key = observed.allele.cpg_spelling(flanks);
            let index = match groups.iter().position(|g| g.key == key) {
                Some(i) => i,
                None => {
                    let votes =
                        key.twin_positions(flanks).into_iter().map(TwinVotes::new).collect();
                    groups.push(SpellingGroup {
                        key,
                        total: 0,
                        strands: ByStrand::default(),
                        votes,
                    });
                    groups.len() - 1
                }
            };
            let Some(group) = groups.get_mut(index) else { continue };
            group.total += 1;
            match observed.strand {
                Some(Strand::OT) => group.strands.ot += 1,
                Some(Strand::OB) => group.strands.ob += 1,
                None => {}
            }
            let literal = observed.allele.inserted();
            for votes in &mut group.votes {
                let position = votes.position;
                let twin = match literal.get(position.index) {
                    Some(base) if *base == position.twin => true,
                    Some(base)
                        if Some(*base) == group.key.inserted().get(position.index).copied() =>
                    {
                        false
                    }
                    _ => continue,
                };
                votes.record(twin, !twin || observed.strand == Some(position.faithful));
            }
        }
        let alleles = groups
            .into_iter()
            .map(|group| {
                let allele = match group.key {
                    IndelAllele::Insertion(mut bases) => {
                        for votes in group.votes.iter().filter(|v| v.twin_wins()) {
                            if let Some(slot) = bases.get_mut(votes.position.index) {
                                *slot = votes.position.twin;
                            }
                        }
                        IndelAllele::Insertion(bases)
                    }
                    deletion @ IndelAllele::Deletion(_) => deletion,
                };
                IndelAlleleCounts { allele, total: group.total, strands: group.strands }
            })
            .collect();
        Self { alleles }
    }
}

#[derive(Debug, Clone)]
pub struct IndelAlleleCounts {
    pub allele: IndelAllele,
    pub total: u32,
    /// Of `total`, the fragments read on each strand.
    pub strands: ByStrand<u32>,
}

#[derive(Debug, Clone, Default)]
pub struct IndelData {
    pub counts: IndelCounts,
    /// `None` when no allele had the support to be scored, or no read to score it on.
    pub scored: Option<Scored>,
}

/// The pair-HMM's scores of a column's leading alleles, and the calls made on them.
#[derive(Debug, Clone)]
pub struct Scored {
    pub scores: Arc<HaplotypeScores>,
    pub records: IndelRecords,
}

impl Scored {
    /// The column at `pos`'s records over `scores`, which may have been
    /// scored together with neighbouring columns' alleles.
    pub fn new(scores: Arc<HaplotypeScores>, pos: Pos0) -> Self {
        let records = call_on_pair_hmm(&scores, pos);
        Self { scores, records }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use hegel::{TestCase, generators as gs};

    fn bases(ascii: &[u8]) -> SmallVec<Base, 4> {
        ascii.iter().map(|&b| Base::from(b)).collect()
    }

    fn insertion(ascii: &[u8]) -> IndelAllele {
        IndelAllele::Insertion(bases(ascii))
    }

    fn observed(ascii: &[u8], strand: Option<Strand>) -> IndelObservation {
        IndelObservation { allele: insertion(ascii), strand }
    }

    /// An anchor `A` followed by a reference `T`: no CpG across the flanks.
    const PLAIN: InsertionFlanks = InsertionFlanks { anchor: Base::A, after: Some(Base::T) };

    fn counted(
        observations: &[IndelObservation],
        flanks: InsertionFlanks,
    ) -> Vec<(IndelAllele, u32)> {
        IndelCounts::aggregate(observations, flanks)
            .alleles
            .into_iter()
            .map(|a| (a.allele, a.total))
            .collect()
    }

    /// The TG an OT read inserts and the CA an OB read inserts are the one
    /// methylated CpG, spelled CG.
    #[test]
    fn the_converted_spellings_of_an_inserted_cpg_are_one_allele() {
        let reads = [observed(b"TG", Some(Strand::OT)), observed(b"CA", Some(Strand::OB))];
        assert_eq!(counted(&reads, PLAIN), [(insertion(b"CG"), 2)]);
        let reads = [observed(b"TG", Some(Strand::OT)), observed(b"CG", Some(Strand::OB))];
        assert_eq!(counted(&reads, PLAIN), [(insertion(b"CG"), 2)]);
    }

    /// A TG that OB reads, which do not convert a `C`, also show is a TG.
    #[test]
    fn the_faithful_strand_keeps_a_real_tg_or_ca() {
        let reads = [observed(b"TG", Some(Strand::OT)), observed(b"TG", Some(Strand::OB))];
        assert_eq!(counted(&reads, PLAIN), [(insertion(b"TG"), 2)]);
        let reads = [observed(b"TG", Some(Strand::OB))];
        assert_eq!(counted(&reads, PLAIN), [(insertion(b"TG"), 1)]);
        let reads = [observed(b"CA", Some(Strand::OT)), observed(b"CA", Some(Strand::OB))];
        assert_eq!(counted(&reads, PLAIN), [(insertion(b"CA"), 2)]);
    }

    /// Without a faithful read, or at a faithful tie, the reads' literal
    /// majority stands: OT reads alone cannot tell an inserted `T` before a
    /// `G` from a methylated `C`, and they spell it as they read it.
    #[test]
    fn without_a_faithful_majority_the_literal_spelling_stands() {
        let reads = [observed(b"TG", Some(Strand::OT)), observed(b"TG", None)];
        assert_eq!(counted(&reads, PLAIN), [(insertion(b"TG"), 2)]);
        let reads = [observed(b"CG", Some(Strand::OT)), observed(b"TG", None)];
        assert_eq!(counted(&reads, PLAIN), [(insertion(b"CG"), 2)]);
        let reads = [observed(b"TG", Some(Strand::OB)), observed(b"CG", Some(Strand::OB))];
        assert_eq!(counted(&reads, PLAIN), [(insertion(b"CG"), 2)]);
        let reads = [
            observed(b"TG", Some(Strand::OB)),
            observed(b"CG", Some(Strand::OB)),
            observed(b"TG", Some(Strand::OT)),
        ];
        assert_eq!(counted(&reads, PLAIN), [(insertion(b"TG"), 3)]);
    }

    /// The reference flanks complete a CpG: a last `T` before a reference
    /// `G`, a first `A` after an anchor `C`.
    #[test]
    fn the_flanks_complete_a_cpg() {
        let before_g = InsertionFlanks { anchor: Base::A, after: Some(Base::G) };
        assert_eq!(insertion(b"AT").cpg_spelling(before_g), insertion(b"AC"));
        let after_c = InsertionFlanks { anchor: Base::C, after: Some(Base::T) };
        assert_eq!(insertion(b"AT").cpg_spelling(after_c), insertion(b"GT"));
        let segment_end = InsertionFlanks { anchor: Base::A, after: None };
        assert_eq!(insertion(b"AT").cpg_spelling(segment_end), insertion(b"AT"));
        assert_eq!(insertion(b"TN").cpg_spelling(before_g), insertion(b"TN"));
        assert_eq!(deleted(b"TG").cpg_spelling(before_g), deleted(b"TG"));
    }

    fn deleted(ascii: &[u8]) -> IndelAllele {
        IndelAllele::Deletion(bases(ascii))
    }

    /// Spelling is per position: a long insertion with two CpGs, each
    /// decided by its own faithful reads, past the inline capacity.
    #[test]
    fn each_cpg_of_a_long_insertion_is_spelled_on_its_own() {
        let reads = [
            observed(b"TGATGA", Some(Strand::OT)),
            observed(b"CAATGA", Some(Strand::OB)),
            observed(b"CAATGA", Some(Strand::OB)),
        ];
        assert_eq!(counted(&reads, PLAIN), [(insertion(b"CGATGA"), 3)]);
    }

    fn ot_converted(bases: &[Base], flanks: InsertionFlanks) -> SmallVec<Base, 4> {
        let at = |i: usize| bases.get(i).copied();
        (0..bases.len())
            .map(|i| match at(i) {
                Some(Base::C) if at(i + 1).or(flanks.after) == Some(Base::G) => Base::T,
                Some(b) => b,
                None => Base::Unknown,
            })
            .collect()
    }

    fn ob_converted(bases: &[Base], flanks: InsertionFlanks) -> SmallVec<Base, 4> {
        let at = |i: usize| bases.get(i).copied();
        (0..bases.len())
            .map(|i| match at(i) {
                Some(Base::G)
                    if i.checked_sub(1).map_or(Some(flanks.anchor), at) == Some(Base::C) =>
                {
                    Base::A
                }
                Some(b) => b,
                None => Base::Unknown,
            })
            .collect()
    }

    /// Any inserted sequence, read methylated on both strands, is counted
    /// back as itself; the spelling is idempotent and keeps the length; and
    /// the order of the observations changes nothing.
    #[hegel::test]
    fn methylated_reads_of_both_strands_recover_the_insertion(tc: TestCase) {
        let acgt = [Base::A, Base::C, Base::G, Base::T];
        let len = tc.draw(gs::integers::<usize>().min_value(1).max_value(8));
        let inserted: SmallVec<Base, 4> =
            (0..len).map(|_| tc.draw(gs::sampled_from(&acgt))).collect();
        let flanks = InsertionFlanks {
            anchor: tc.draw(gs::sampled_from(&acgt)),
            after: Some(tc.draw(gs::sampled_from(&acgt))),
        };
        let allele = IndelAllele::Insertion(inserted.clone());
        let spelled = allele.cpg_spelling(flanks);
        assert_eq!(spelled.len(), allele.len());
        assert_eq!(spelled.cpg_spelling(flanks), spelled);

        let ot = IndelObservation {
            allele: IndelAllele::Insertion(ot_converted(&inserted, flanks)),
            strand: Some(Strand::OT),
        };
        let ob = IndelObservation {
            allele: IndelAllele::Insertion(ob_converted(&inserted, flanks)),
            strand: Some(Strand::OB),
        };
        let forwards = counted(&[ot.clone(), ob.clone()], flanks);
        assert_eq!(forwards, [(allele, 2)]);
        assert_eq!(counted(&[ob, ot], flanks), forwards);
    }

    /// A read showing the CpG's own base proves it on either strand: five
    /// OB reads of `GTTAT` after an anchor `C` outvote six methylated `ATTAT`
    /// (chr12:101825699), and six OT reads of `..GTGC` before a reference `G`
    /// outvote seven methylated `..GTGT` (chr12:2396505).
    #[test]
    fn an_unconverted_read_proves_the_cpg_on_either_strand() {
        let after_c = InsertionFlanks { anchor: Base::C, after: Some(Base::T) };
        let mut reads: Vec<_> = (0..6).map(|_| observed(b"ATTAT", Some(Strand::OB))).collect();
        reads.extend((0..5).map(|_| observed(b"GTTAT", Some(Strand::OB))));
        assert_eq!(counted(&reads, after_c), [(insertion(b"GTTAT"), 11)]);
        let before_g = InsertionFlanks { anchor: Base::G, after: Some(Base::G) };
        let mut reads: Vec<_> = (0..7).map(|_| observed(b"GGAATGTGT", Some(Strand::OT))).collect();
        reads.extend((0..6).map(|_| observed(b"GGAATGTGC", Some(Strand::OT))));
        assert_eq!(counted(&reads, before_g), [(insertion(b"GGAATGTGC"), 13)]);
    }

    /// The strand of a read showing the CpG's own base changes nothing: it
    /// is the same vote on OT, on OB and unstranded.
    #[hegel::test]
    fn the_strand_of_an_unconverted_read_changes_nothing(tc: TestCase) {
        let mut reads = Vec::new();
        let mut unconverted_on_ob = Vec::new();
        for strand in [Some(Strand::OT), Some(Strand::OB), None] {
            for _ in 0..tc.draw(gs::integers::<usize>().min_value(0).max_value(6)) {
                reads.push(observed(b"TG", strand));
                unconverted_on_ob.push(observed(b"TG", strand));
            }
            for _ in 0..tc.draw(gs::integers::<usize>().min_value(0).max_value(6)) {
                reads.push(observed(b"CG", strand));
                unconverted_on_ob.push(observed(b"CG", Some(Strand::OB)));
            }
        }
        assert_eq!(counted(&reads, PLAIN), counted(&unconverted_on_ob, PLAIN));
    }

    /// `sequence` read on `strand` with each CpG converted where `methylated`
    /// says so.
    fn taps_read(sequence: &[Base], strand: Strand, methylated: &[bool]) -> Vec<Base> {
        let at = |i: usize| sequence.get(i).copied();
        (0..sequence.len())
            .map(|i| {
                let converts = methylated.get(i).copied().unwrap_or(false);
                match (at(i), strand) {
                    (Some(Base::C), Strand::OT) if converts && at(i + 1) == Some(Base::G) => {
                        Base::T
                    }
                    (Some(Base::G), Strand::OB)
                        if converts && i.checked_sub(1).and_then(at) == Some(Base::C) =>
                    {
                        Base::A
                    }
                    (base, _) => base.unwrap_or(Base::Unknown),
                }
            })
            .collect()
    }

    fn acgt(tc: &TestCase, len: usize) -> Vec<Base> {
        let acgt = [Base::A, Base::C, Base::G, Base::T];
        (0..len).map(|_| tc.draw(gs::sampled_from(&acgt))).collect()
    }

    /// Any sequence read on OT and on OB, each CpG methylated or not on
    /// each strand, merges back into itself, and each strand reads as it.
    #[hegel::test]
    fn both_strands_readings_merge_back_into_the_sequence(tc: TestCase) {
        let len = tc.draw(gs::integers::<usize>().min_value(1).max_value(40));
        let sequence = acgt(&tc, len);
        let methylated =
            |tc: &TestCase| -> Vec<bool> { (0..len).map(|_| tc.draw(gs::booleans())).collect() };
        let ot = taps_read(&sequence, Strand::OT, &methylated(&tc));
        let ob = taps_read(&sequence, Strand::OB, &methylated(&tc));
        assert!(taps_reads_as(&sequence, &ot, Strand::OT));
        assert!(taps_reads_as(&sequence, &ob, Strand::OB));
        assert_eq!(strand_merged(&ot, &ob), Some(sequence));
    }

    /// Two strands' readings of a sequence merge back into it, and one
    /// difference TAPS cannot make (anything but an OT `T` against an OB `C`
    /// or an OT `G` against an OB `A`) stops the merge.
    #[hegel::test]
    fn only_taps_differences_merge(tc: TestCase) {
        let len = tc.draw(gs::integers::<usize>().min_value(1).max_value(20));
        let sequence = acgt(&tc, len);
        let methylated = || -> Vec<bool> { (0..len).map(|_| tc.draw(gs::booleans())).collect() };
        let (on_ot, on_ob) = (methylated(), methylated());
        let ot = taps_read(&sequence, Strand::OT, &on_ot);
        let mut ob = taps_read(&sequence, Strand::OB, &on_ob);
        assert_eq!(strand_merged(&ot, &ob), Some(sequence.clone()));
        assert_eq!(strand_merged(&ot, ob.get(1..).unwrap_or_default()), None);
        let at = tc.draw(gs::integers::<usize>().min_value(0).max_value(len - 1));
        let (Some(&ot_base), Some(slot)) = (ot.get(at), ob.get_mut(at)) else { return };
        let foreign: Vec<Base> = [Base::A, Base::C, Base::G, Base::T]
            .into_iter()
            .filter(|&b| {
                b != ot_base && !matches!((ot_base, b), (Base::T, Base::C) | (Base::G, Base::A))
            })
            .collect();
        *slot = tc.draw(gs::sampled_from(&foreign));
        assert_eq!(strand_merged(&ot, &ob), None);
    }

    /// A `T` against a `C` with no `G` after it is no CpG, nor is an OB `T`
    /// against an OT `C`; OB reads never show a `C` as `T`, and no one
    /// strand converts both bases of a CpG.
    #[test]
    fn a_conversion_outside_a_cpg_does_not_merge() {
        let seq = |ascii: &[u8]| -> Vec<Base> { ascii.iter().map(|&b| Base::from(b)).collect() };
        assert_eq!(strand_merged(&seq(b"ATA"), &seq(b"ACA")), None);
        assert_eq!(strand_merged(&seq(b"ACG"), &seq(b"ATG")), None);
        assert_eq!(strand_merged(&seq(b"ATGA"), &seq(b"ACAA")), Some(seq(b"ACGA")));
        assert!(!taps_reads_as(&seq(b"ACGA"), &seq(b"ATGA"), Strand::OB));
        assert!(!taps_reads_as(&seq(b"ACGA"), &seq(b"ATAA"), Strand::OT));
        assert!(!taps_reads_as(&seq(b"ACGA"), &seq(b"ATAA"), Strand::OB));
    }
}
