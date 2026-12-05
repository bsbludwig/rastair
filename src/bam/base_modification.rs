use color_eyre::eyre::{Context, Result};
use rustc_hash::FxHashMap;
use seqair::bam::{AuxData, RawBamRecord};
use seqair_types::SmallVec;
use seqair_types::{Base, Strand};

/// Methylation context for XM tag annotation.
///
/// Determines which letter pair is used in the Bismark-style XM string:
/// - CpG → `z`/`Z`
/// - CHG → `x`/`X`
/// - CHH → `h`/`H`
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MethylationContext {
    CpG,
    CHG,
    CHH,
}

impl MethylationContext {
    fn xm_char(self, methylated: bool) -> char {
        match (self, methylated) {
            (Self::CpG, true) => 'Z',
            (Self::CpG, false) => 'z',
            (Self::CHG, true) => 'X',
            (Self::CHG, false) => 'x',
            (Self::CHH, true) => 'H',
            (Self::CHH, false) => 'h',
        }
    }
}

/// Determine the methylation context for a cytosine at a given reference position.
///
/// For OT strand (C on top strand at `pos`):
/// - ref[pos+1] == G → CpG
/// - ref[pos+1] != G but ref[pos+2] == G → CHG
/// - otherwise → CHH
///
/// For OB strand (G on top strand at `pos`, i.e. C on bottom strand):
/// - ref[pos-1] == C → CpG
/// - ref[pos-1] != C but ref[pos-2] == C → CHG
/// - otherwise → CHH
pub fn determine_context(
    pos: u32,
    strand: Strand,
    ref_base: impl Fn(u32) -> Option<Base>,
) -> MethylationContext {
    match strand {
        Strand::OT => {
            if pos.checked_add(1).and_then(&ref_base) == Some(Base::G) {
                MethylationContext::CpG
            } else if pos.checked_add(2).and_then(&ref_base) == Some(Base::G) {
                MethylationContext::CHG
            } else {
                MethylationContext::CHH
            }
        }
        Strand::OB => {
            if pos > 0 && ref_base(pos - 1) == Some(Base::C) {
                MethylationContext::CpG
            } else if pos > 1 && ref_base(pos - 2) == Some(Base::C) {
                MethylationContext::CHG
            } else {
                MethylationContext::CHH
            }
        }
    }
}

/// Conversion type for XR/XG tags (CT or GA)
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConversionType {
    CT,
    GA,
}

impl ConversionType {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::CT => "CT",
            Self::GA => "GA",
        }
    }
}

/// The CpG bases of a read that MM/ML describe, in explicit mode (`C+m?`):
/// a listed base is methylated (ML 255) or not (ML 0), and one not listed is
/// unknown rather than unmethylated, so a reader such as modkit counts the
/// reads `XM` annotates.
#[derive(Debug, Clone)]
pub struct MethylatedPositions {
    /// Unmodified "fundamental" base (on top strand)
    pub base: Base,
    pub strand: Strand,
    /// The listed bases, from the uncomplemented 5’ end of the SEQ field.
    pub listed: SmallVec<ListedBase, 10>,
}

/// One base MM lists.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ListedBase {
    /// How many bases of the stated base type to skip before this one.
    pub skip: u32,
    pub methylated: bool,
}

impl ListedBase {
    /// Its ML value.
    fn likelihood(self) -> u8 {
        if self.methylated { 255 } else { 0 }
    }
}

impl MethylatedPositions {
    /// The tags for the CpG bases at `cpgs`, indices into `seq` (in the
    /// orientation MM counts in) with whether each is methylated.
    pub fn new(strand: Strand, seq: &[u8], cpgs: &[(u32, bool)]) -> Self {
        let base = match strand {
            Strand::OT => Base::C,
            Strand::OB => Base::G,
        };
        Self { base, strand, listed: calculate_mm_skips(seq, base, cpgs) }
    }

    /// Apply the MM/ML modification tags to a BAM record.
    ///
    /// A read without a CpG base gets neither tag: in explicit mode an absent
    /// MM means the same as an empty list, and writing `C+m?;` or an empty
    /// `ML:B:C` array makes modbedtools segfault.
    pub fn apply_to_record(&self, record: &mut RawBamRecord) -> Result<()> {
        if self.listed.is_empty() {
            return remove_modifications(record);
        }

        let likelihoods: SmallVec<u8, 10> =
            self.listed.iter().map(|listed| listed.likelihood()).collect();
        edit_aux(record, |aux| {
            aux.set_string(*b"MM", self.to_mod_string().as_bytes())?;
            aux.set_array_u8(*b"ML", &likelihoods)
        })
    }

    /// The MM string: `BASE STRAND m ? , DELTA , DELTA , ... ;`
    ///
    /// See [SAM tags], ch. 1.7.
    ///
    /// [SAM tags]: https://samtools.github.io/hts-specs/SAMtags.pdf
    pub fn to_mod_string(&self) -> String {
        let mut mods = format!("{}{}m?", self.base.as_char(), self.strand.as_symbol());
        for listed in &self.listed {
            mods.push(',');
            mods.push_str(&listed.skip.to_string());
        }
        mods.push(';');
        mods
    }
}

/// The bases of `base` at `cpgs` (indices into `seq`, with whether each is
/// methylated) as MM lists them; an index not holding `base` is left out.
fn calculate_mm_skips(seq: &[u8], base: Base, cpgs: &[(u32, bool)]) -> SmallVec<ListedBase, 10> {
    let mut cpgs: SmallVec<(u32, bool), 10> = cpgs.iter().copied().collect();
    cpgs.sort_unstable();
    let mut cpgs = cpgs.into_iter().peekable();
    let mut listed = SmallVec::new();
    let mut skipped = 0;
    for (index, _) in seq.iter().enumerate().filter(|(_, b)| base == **b) {
        while cpgs.next_if(|&(at, _)| (at as usize) < index).is_some() {}
        match cpgs.next_if(|&(at, _)| at as usize == index) {
            Some((_, methylated)) => {
                listed.push(ListedBase { skip: skipped, methylated });
                skipped = 0;
            }
            None => skipped += 1,
        }
    }
    listed
}

/// Generate XM tag string for a rewritten sequence (standard mode)
#[cfg(test)]
fn generate_xm_string(
    seq: &[u8],
    strand: Strand,
    methylated_positions: &[u32],
    methylated_set: &mut rustc_hash::FxHashSet<usize>,
) -> String {
    methylated_set.clear();
    methylated_set.extend(methylated_positions.iter().map(|&pos| pos as usize));

    let target_base = match strand {
        Strand::OT => Base::C,
        Strand::OB => Base::G,
    };

    seq.iter()
        .enumerate()
        .map(|(i, &b)| {
            let base = Base::from(b);
            if base == target_base {
                if methylated_set.contains(&i) { 'Z' } else { 'z' }
            } else {
                '.'
            }
        })
        .collect()
}

/// Per-position annotation for a CpG site in the XM string.
#[derive(Debug, Clone, Copy)]
pub struct XmAnnotation {
    pub methylated: bool,
    pub context: MethylationContext,
}

/// Generate XM tag string for legacy mode (original, unrewritten sequence).
///
/// In legacy mode the SEQ is not rewritten, so methylated positions still show
/// T (OT) or A (OB). The XM tag uses context-dependent letters:
/// - CpG: `z`/`Z` (unmethylated/methylated)
/// - CHG: `x`/`X`
/// - CHH: `h`/`H`
/// - `.` for non-CpG positions
pub fn generate_xm_string_legacy(
    seq_len: usize,
    annotations: &FxHashMap<usize, XmAnnotation>,
) -> String {
    (0..seq_len)
        .map(|i| match annotations.get(&i) {
            Some(ann) => ann.context.xm_char(ann.methylated),
            None => '.',
        })
        .collect()
}

/// XR/XG/XM tags for legacy methylation format
#[derive(Debug, Clone)]
pub struct XrTags {
    /// XR:Z tag - read conversion (CT or GA)
    pub xr: ConversionType,
    /// XG:Z tag - reference conversion (CT or GA)
    pub xg: ConversionType,
    /// XM:Z tag - methylation call string
    pub xm: String,
}

impl XrTags {
    /// Create XR/XG/XM tags for legacy mode (original, unrewritten seq)
    pub fn new_legacy(
        seq_len: usize,
        strand: Strand,
        is_first_in_pair: bool,
        annotations: &FxHashMap<usize, XmAnnotation>,
    ) -> Self {
        let (xr, xg) = xr_xg(strand, is_first_in_pair);
        let xm = generate_xm_string_legacy(seq_len, annotations);
        Self { xr, xg, xm }
    }

    /// Tags for a read of unknown strand: no XM call anywhere, and XG,
    /// which has no unknown value, as CT.
    pub fn unknown_strand(seq_len: usize, is_first_in_pair: bool) -> Self {
        Self { xr: xr(is_first_in_pair), xg: ConversionType::CT, xm: ".".repeat(seq_len) }
    }

    /// Apply XR/XG/XM tags to a BAM record
    pub fn apply_to_record(&self, record: &mut RawBamRecord) -> Result<()> {
        edit_aux(record, |aux| {
            aux.set_string(*b"XR", self.xr.as_str().as_bytes())?;
            aux.set_string(*b"XG", self.xg.as_str().as_bytes())?;
            aux.set_string(*b"XM", self.xm.as_bytes())
        })
    }
}

/// Remove MM and ML, which is what a read without methylated positions gets.
pub(super) fn remove_modifications(record: &mut RawBamRecord) -> Result<()> {
    // Most reads carry neither, and an edit copies the aux block; the scan
    // still fails on malformed tags, as an edit would.
    let mut tags = record.aux().iter_checked();
    let present = tags.try_fold(false, |present, tag| {
        tag.map(|(tag, _)| present || tag == *b"MM" || tag == *b"ML")
    });
    if !present.wrap_err("could not write the methylation tags")? {
        return Ok(());
    }
    edit_aux(record, |aux| {
        aux.remove(*b"MM");
        aux.remove(*b"ML");
        Ok(())
    })
}

/// Setting a tag replaces it, moved after the others.
fn edit_aux(
    record: &mut RawBamRecord,
    edit: impl FnOnce(&mut AuxData) -> Result<(), seqair::bam::AuxDataError>,
) -> Result<()> {
    record.edit_aux(edit).wrap_err("could not write the methylation tags")
}

fn xr_xg(strand: Strand, is_first_in_pair: bool) -> (ConversionType, ConversionType) {
    let xr = xr(is_first_in_pair);
    let xg = match strand {
        Strand::OT => ConversionType::CT,
        Strand::OB => ConversionType::GA,
    };
    (xr, xg)
}

/// XR for a mate of `is_first_in_pair`.
fn xr(is_first_in_pair: bool) -> ConversionType {
    if is_first_in_pair { ConversionType::CT } else { ConversionType::GA }
}

#[cfg(test)]
mod tests {
    use super::*;
    use color_eyre::eyre::{ContextCompat as _, ensure};
    use insta::{assert_compact_debug_snapshot, assert_snapshot};
    use rustc_hash::FxHashSet;
    use seqair::{
        bam::aux::{AuxValue, find_tag},
        reader::AlignmentStream,
    };
    use std::iter::repeat_n;

    fn string_tag(record: &RawBamRecord, tag: &[u8; 2]) -> Result<String> {
        match find_tag(record.aux().as_bytes(), *tag)
            .wrap_err_with(|| format!("missing {} tag", tag.escape_ascii()))?
        {
            AuxValue::String(value) => Ok(String::from_utf8(value.to_vec())?),
            other => {
                color_eyre::eyre::bail!("{} is not a string tag: {other:?}", tag.escape_ascii())
            }
        }
    }

    /// An unmapped read with the given SAM tag fields, read through the stream
    /// reader since a record has no public constructor.
    fn record_with_tags(tags: &str) -> Result<RawBamRecord> {
        let sam = format!("@HD\tVN:1.6\nread\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\t{tags}\n");
        let mut stream = AlignmentStream::from_reader(std::io::Cursor::new(sam.into_bytes()))?;
        let mut record = RawBamRecord::default();
        ensure!(stream.read_record(&mut record)?, "the SAM text holds a record");
        Ok(record)
    }

    /// An aligner (or an earlier rastair run) may already have written XR/XG/XM,
    /// and re-annotating must overwrite them rather than fail on the read
    /// (issue #15).
    #[test]
    fn legacy_tags_overwrite_existing_ones() -> Result<()> {
        let mut record = record_with_tags("XR:Z:GA\tXG:Z:GA\tXM:Z:ZZZZ\tNM:i:3")?;

        let tags = XrTags::new_legacy(4, Strand::OT, true, &FxHashMap::default());
        tags.apply_to_record(&mut record)?;

        assert_eq!(string_tag(&record, b"XR")?, "CT");
        assert_eq!(string_tag(&record, b"XG")?, "CT");
        assert_eq!(string_tag(&record, b"XM")?, "....");
        assert_eq!(
            find_tag(record.aux().as_bytes(), *b"NM").and_then(|nm| nm.as_i64()),
            Some(3),
            "unrelated tags must survive"
        );
        Ok(())
    }

    #[test]
    fn standard_tags_overwrite_or_drop_existing_ones() -> Result<()> {
        let mut record = record_with_tags("MM:Z:C+m,0,1;\tML:B:C,1,2")?;

        MethylatedPositions::new(Strand::OT, b"ACGTC", &[(1, true), (4, false)])
            .apply_to_record(&mut record)?;
        assert_eq!(string_tag(&record, b"MM")?, "C+m?,0,0;");
        let Some(AuxValue::ArrayU8(ml)) = find_tag(record.aux().as_bytes(), *b"ML") else {
            color_eyre::eyre::bail!("ML")
        };
        assert_eq!(ml, [255, 0]);

        MethylatedPositions::new(Strand::OT, b"ACGT", &[]).apply_to_record(&mut record)?;
        let aux = record.aux();
        assert!(
            find_tag(aux.as_bytes(), *b"MM").is_none(),
            "stale MM must be dropped when no CpG base is listed"
        );
        assert!(
            find_tag(aux.as_bytes(), *b"ML").is_none(),
            "stale ML must be dropped when no CpG base is listed"
        );
        Ok(())
    }

    /// Each listed base's skip, and whether it is methylated.
    fn skips(seq: &[u8], base: Base, cpgs: &[(u32, bool)]) -> Vec<(u32, bool)> {
        calculate_mm_skips(seq, base, cpgs)
            .into_iter()
            .map(|listed| (listed.skip, listed.methylated))
            .collect()
    }

    #[test]
    fn skip_list() {
        let skip_list = skips(b"CCCCC", Base::C, &[(2, false), (1, true)]);
        assert_compact_debug_snapshot!(skip_list, @"[(1, true), (0, false)]");

        let skip_list = skips(
            &repeat_n(b'A', 10).chain(repeat_n(b'C', 10)).collect::<Vec<u8>>(),
            Base::C,
            &[(10, true), (15, true)],
        );
        assert_compact_debug_snapshot!(skip_list, @"[(0, true), (4, true)]");
    }

    #[test]
    fn skip_list_edge_cases() {
        // not the base
        let skip_list = skips(b"AAAAAA", Base::C, &[(1, true), (2, false)]);
        assert_compact_debug_snapshot!(skip_list, @"[]");

        // past the end
        let skip_list = skips(b"", Base::C, &[(1, true)]);
        assert_compact_debug_snapshot!(skip_list, @"[]");

        let skip_list = skips(b"CCCCC", Base::C, &[]);
        assert_compact_debug_snapshot!(skip_list, @"[]");
    }

    #[test]
    fn mod_string() {
        let meth_pos = MethylatedPositions::new(Strand::OT, b"CCCCCCC", &[(3, true), (4, false)]);
        let mod_str = meth_pos.to_mod_string();
        assert_snapshot!(mod_str, @"C+m?,3,0;");
    }

    /// Reading MM/ML back gives the listed bases of the stated base and
    /// whether each is methylated; other indices are left out.
    #[hegel::test]
    fn mm_and_ml_read_back_as_written(tc: hegel::TestCase) {
        use hegel::generators as gs;
        let seq: Vec<u8> = tc.draw(gs::vecs(gs::sampled_from(b"ACGT".to_vec())).max_size(40));
        // Per index, past the read's end too: listed, and whether methylated.
        let listed: Vec<Option<bool>> =
            tc.draw(gs::vecs(gs::optional(gs::booleans())).min_size(45).max_size(45));
        let mut cpgs: Vec<(u32, bool)> =
            (0u32..).zip(listed).filter_map(|(at, methylated)| Some((at, methylated?))).collect();
        cpgs.reverse();
        let tags = MethylatedPositions::new(Strand::OT, &seq, &cpgs);

        let of_base: Vec<usize> = (0..seq.len()).filter(|&i| seq.get(i) == Some(&b'C')).collect();
        let mut next = 0;
        let mut read: Vec<(u32, bool)> = Vec::new();
        for listed in &tags.listed {
            next += listed.skip as usize;
            let at = *of_base.get(next).expect("MM skips within the read");
            read.push((u32::try_from(at).expect("short read"), listed.methylated));
            next += 1;
        }
        let mut expected: Vec<(u32, bool)> =
            cpgs.into_iter().filter(|&(at, _)| seq.get(at as usize) == Some(&b'C')).collect();
        expected.sort_unstable();
        assert_eq!(read, expected);
    }

    #[test]
    fn test_xm_string_generation() {
        // Test XM tag generation for OT strand
        // Sequence: ACGTCGATCG with Cs at positions 1, 4, 8
        // Methylated positions: 1, 8 (C at index 1 and 8)
        let seq = b"ACGTCGATCG";
        let methylated_positions = vec![1, 8];
        let mut methylated_set = FxHashSet::default();
        let xm = generate_xm_string(seq, Strand::OT, &methylated_positions, &mut methylated_set);
        // Expected: .Z..z...Z. (Z = methylated CpG C, z = unmethylated CpG C, . = non-C)
        assert_snapshot!(xm, @".Z..z...Z.");
    }

    #[test]
    fn test_xm_string_ob_strand() {
        // Test XM tag generation for OB strand
        // Sequence: GCGATATGCG with Gs at positions 0, 2, 7, 9
        // Methylated positions: 0, 7 (G at index 0 and 7)
        let seq = b"GCGATATGCG";
        let methylated_positions = vec![0, 7];
        let mut methylated_set = FxHashSet::default();
        let xm = generate_xm_string(seq, Strand::OB, &methylated_positions, &mut methylated_set);
        // Expected: Z.z...Z.z. (Z = methylated CpG G, z = unmethylated CpG G, . = non-G)
        assert_snapshot!(xm, @"Z.z....Z.z");
    }

    #[test]
    fn test_xm_string_no_methylation() {
        // Test XM tag generation with no methylation
        let seq = b"ACGTCGATCG";
        let methylated_positions = vec![];
        let mut methylated_set = FxHashSet::default();
        let xm = generate_xm_string(seq, Strand::OT, &methylated_positions, &mut methylated_set);
        // All Cs should be lowercase z (unmethylated)
        assert_snapshot!(xm, @".z..z...z.");
    }

    #[test]
    fn test_xm_string_all_methylated() {
        // Test XM tag generation with all positions methylated
        let seq = b"CGCGCG";
        let methylated_positions = vec![0, 2, 4];
        let mut methylated_set = FxHashSet::default();
        let xm = generate_xm_string(seq, Strand::OT, &methylated_positions, &mut methylated_set);
        // All Cs should be uppercase Z (methylated)
        assert_snapshot!(xm, @"Z.Z.Z.");
    }

    #[test]
    fn context_ot_cpg() {
        // Reference: C at pos 10, G at pos 11 → CpG
        use Base::*;
        let ref_bases = FxHashMap::from_iter([(10, C), (11, G), (12, A)]);
        let lookup = |p: u32| ref_bases.get(&p).copied();
        assert_eq!(determine_context(10, Strand::OT, lookup), MethylationContext::CpG);
    }

    #[test]
    fn context_ot_chg() {
        // Reference: C at pos 10, A at pos 11, G at pos 12 → CHG
        use Base::*;
        let ref_bases = FxHashMap::from_iter([(10, C), (11, A), (12, G)]);
        let lookup = |p: u32| ref_bases.get(&p).copied();
        assert_eq!(determine_context(10, Strand::OT, lookup), MethylationContext::CHG);
    }

    #[test]
    fn context_ot_chh() {
        // Reference: C at pos 10, A at pos 11, T at pos 12 → CHH
        use Base::*;
        let ref_bases = FxHashMap::from_iter([(10, C), (11, A), (12, T)]);
        let lookup = |p: u32| ref_bases.get(&p).copied();
        assert_eq!(determine_context(10, Strand::OT, lookup), MethylationContext::CHH);
    }

    #[test]
    fn context_ob_cpg() {
        // Reference: G at pos 10, C at pos 9 → CpG on bottom strand
        use Base::*;
        let ref_bases = FxHashMap::from_iter([(9, C), (10, G)]);
        let lookup = |p: u32| ref_bases.get(&p).copied();
        assert_eq!(determine_context(10, Strand::OB, lookup), MethylationContext::CpG);
    }

    #[test]
    fn context_ob_chg() {
        // Reference: G at pos 10, T at pos 9, C at pos 8 → CHG on bottom strand
        use Base::*;
        let ref_bases = FxHashMap::from_iter([(8, C), (9, T), (10, G)]);
        let lookup = |p: u32| ref_bases.get(&p).copied();
        assert_eq!(determine_context(10, Strand::OB, lookup), MethylationContext::CHG);
    }

    #[test]
    fn context_ob_chh() {
        // Reference: G at pos 10, T at pos 9, A at pos 8 → CHH on bottom strand
        use Base::*;
        let ref_bases = FxHashMap::from_iter([(8, A), (9, T), (10, G)]);
        let lookup = |p: u32| ref_bases.get(&p).copied();
        assert_eq!(determine_context(10, Strand::OB, lookup), MethylationContext::CHH);
    }

    #[test]
    fn xm_legacy_context_letters() {
        let mut annotations = FxHashMap::default();
        // pos 0: methylated CpG → Z
        annotations.insert(0, XmAnnotation { methylated: true, context: MethylationContext::CpG });
        // pos 2: unmethylated CpG → z
        annotations.insert(2, XmAnnotation { methylated: false, context: MethylationContext::CpG });
        // pos 4: methylated CHG → X
        annotations.insert(4, XmAnnotation { methylated: true, context: MethylationContext::CHG });
        // pos 6: unmethylated CHH → h
        annotations.insert(6, XmAnnotation { methylated: false, context: MethylationContext::CHH });
        // pos 8: methylated CHH → H
        annotations.insert(8, XmAnnotation { methylated: true, context: MethylationContext::CHH });

        let xm = generate_xm_string_legacy(10, &annotations);
        assert_snapshot!(xm, @"Z.z.X.h.H.");
    }
}
