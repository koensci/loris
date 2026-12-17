//! Single-pass unmapped-read microbial, viral, cross-species, and 17-cassette PerturbAtlas
//! engineering/selection vector screening backed by [`genomics_qc::microbial`] and
//! [`genomics_qc::vector_cassettes`], plus Loris's mapped-read `--filter-xspecies` / fused
//! `.lann` + `.xeno` cross-species exclusion helper.

use crate::lann::format::{
    MicrobialCategory, MmapAnn, TAXON_SHARED_BACTERIA, TAXON_SHARED_CROSS_SPECIES,
    TAXON_SHARED_MYCOPLASMA, TAXON_SHARED_VIRUS,
};
pub use crate::vector_cassettes::BUILTIN_VECTOR_CASSETTES;
pub use genomics_core::seq::{for_each_sampled_canonical_kmer, is_informative_kmer, mix64};
pub use genomics_qc::microbial::{
    builtin_microbial_panel, builtin_microbial_screen, write_microbial_tsv, MicrobialAccum,
    MicrobialPanelView, MicrobialQcReport, MicrobialTaxonInfo, MicrobialTaxonSummary,
    OwnedMicrobialPanel, SpikeInSpecies,
};
use rustc_hash::FxHashSet;
use smallvec::SmallVec;

/// Default k-mer length for the `.lann` microbial/viral/cross-species panel (`25 bp`).
pub const DEFAULT_MICROBIAL_K: u8 = 25;
/// Default hash-subsampling shift (`3` -> keep `1/8 = 12.5%` of canonical k-mers).
pub const DEFAULT_MICROBIAL_STRIDE_SHIFT: u8 = 3;

const BASE_2BIT_LUT: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

#[inline]
fn taxon_code_category(tc: u16, cats: &[MicrobialCategory]) -> Option<MicrobialCategory> {
    if (tc as usize) < cats.len() {
        Some(cats[tc as usize])
    } else {
        match tc {
            TAXON_SHARED_MYCOPLASMA => Some(MicrobialCategory::Mycoplasma),
            TAXON_SHARED_VIRUS => Some(MicrobialCategory::Virus),
            TAXON_SHARED_CROSS_SPECIES => Some(MicrobialCategory::CrossSpecies),
            TAXON_SHARED_BACTERIA => Some(MicrobialCategory::BacteriaOther),
            _ => None,
        }
    }
}

/// Build a [`MicrobialPanelView`] from an open [`MmapAnn`] (returns `None` when the DB has no
/// microbial/viral/cross-species k-mer panel).
pub fn panel_view_from_ann<'a>(ann: &'a MmapAnn) -> Option<MicrobialPanelView<'a>> {
    let kmers = ann.microbial_kmers();
    let taxa_recs = ann.microbial_taxa();
    if kmers.is_empty() || taxa_recs.is_empty() {
        return None;
    }
    let taxa: Vec<MicrobialTaxonInfo> = taxa_recs
        .iter()
        .map(|t| MicrobialTaxonInfo {
            name: ann.get_str(t.name).to_owned(),
            accession: ann.get_str(t.accession).to_owned(),
            category: MicrobialCategory::from_u32(t.category),
            indexed_kmers: t.indexed_kmers,
        })
        .collect();
    Some(MicrobialPanelView {
        k: ann.microbial_k(),
        stride_shift: ann.microbial_stride_shift().min(12) as u8,
        taxa,
        kmers,
    })
}

/// Build a metadata-only [`MicrobialPanelView`] (`kmers: &[]`) from an open [`MmapAnn`] for
/// zero-allocation [`summarize_microbial_with_optional_ann`] reporting.
fn meta_panel_view_from_ann(ann: &MmapAnn) -> Option<MicrobialPanelView<'static>> {
    let taxa_recs = ann.microbial_taxa();
    if taxa_recs.is_empty() {
        return None;
    }
    let taxa: Vec<MicrobialTaxonInfo> = taxa_recs
        .iter()
        .map(|t| MicrobialTaxonInfo {
            name: ann.get_str(t.name).to_owned(),
            accession: ann.get_str(t.accession).to_owned(),
            category: MicrobialCategory::from_u32(t.category),
            indexed_kmers: t.indexed_kmers,
        })
        .collect();
    Some(MicrobialPanelView {
        k: ann.microbial_k(),
        stride_shift: ann.microbial_stride_shift().min(12) as u8,
        taxa,
        kmers: &[],
    })
}

enum ScreenBackend<'a> {
    Owned(genomics_qc::microbial::MicrobialScreenIndex<'a>),
    Static(&'static genomics_qc::microbial::MicrobialScreenIndex<'static>),
}

impl<'a> ScreenBackend<'a> {
    #[inline]
    fn as_ref(&self) -> &genomics_qc::microbial::MicrobialScreenIndex<'_> {
        match self {
            ScreenBackend::Owned(qc) => qc,
            ScreenBackend::Static(qc) => qc,
        }
    }
}

/// Fast runtime contamination screen wrapping [`genomics_qc::microbial::MicrobialScreenIndex`]
/// plus Loris's mapped-read `--filter-xspecies` / fused `.lann` + `.xeno` cross-species filter.
pub struct MicrobialScreenIndex<'a> {
    inner: Option<ScreenBackend<'a>>,
    k: usize,
    stride_shift: u32,
    stride_mask: u64,
    has_kmers: bool,
    taxa_categories: Vec<MicrobialCategory>,
}

impl<'a> MicrobialScreenIndex<'a> {
    /// Disabled empty screen (neither built-in vector cassettes nor microbial/viral panel active).
    pub fn empty() -> Self {
        Self {
            inner: None,
            k: DEFAULT_MICROBIAL_K as usize,
            stride_shift: DEFAULT_MICROBIAL_STRIDE_SHIFT as u32,
            stride_mask: (1u64 << DEFAULT_MICROBIAL_STRIDE_SHIFT) - 1,
            has_kmers: false,
            taxa_categories: Vec::new(),
        }
    }

    /// Zero-copy runtime screen backed by the lazy-loaded built-in GRCh38 microbial + viral +
    /// 17-cassette PerturbAtlas vector panel ([`builtin_microbial_screen`]).
    pub fn from_builtin() -> Self {
        let panel = builtin_microbial_panel();
        let stride_shift = (panel.stride_shift.min(12)) as u32;
        Self {
            inner: Some(ScreenBackend::Static(builtin_microbial_screen())),
            k: panel.k.clamp(15, 25),
            stride_shift,
            stride_mask: (1u64 << stride_shift) - 1,
            has_kmers: !panel.kmers.is_empty(),
            taxa_categories: panel.taxa.iter().map(|t| t.category).collect(),
        }
    }

    /// Build the runtime microbial + 17-cassette PerturbAtlas vector screen from an optional
    /// [`MmapAnn`] (always enabling the built-in 17-cassette screen).
    pub fn from_ann(ann: Option<&'a MmapAnn>) -> Self {
        let panel = ann.and_then(panel_view_from_ann);
        let (k, stride_shift, stride_mask, has_kmers, taxa_categories) =
            if let Some(ref p) = panel {
                let k = p.k.clamp(15, 25);
                let stride_shift = (p.stride_shift.min(12)) as u32;
                let stride_mask = (1u64 << stride_shift) - 1;
                let has_kmers = !p.kmers.is_empty();
                let taxa_categories: Vec<MicrobialCategory> =
                    p.taxa.iter().map(|t| t.category).collect();
                (k, stride_shift, stride_mask, has_kmers, taxa_categories)
            } else {
                (
                    DEFAULT_MICROBIAL_K as usize,
                    DEFAULT_MICROBIAL_STRIDE_SHIFT as u32,
                    (1u64 << DEFAULT_MICROBIAL_STRIDE_SHIFT) - 1,
                    false,
                    Vec::new(),
                )
            };

        let inner = Some(ScreenBackend::Owned(
            genomics_qc::microbial::MicrobialScreenIndex::new(panel, |_, _| None),
        ));

        Self {
            inner,
            k,
            stride_shift,
            stride_mask,
            has_kmers,
            taxa_categories,
        }
    }

    #[inline]
    pub fn inner(&self) -> Option<&genomics_qc::microbial::MicrobialScreenIndex<'_>> {
        self.inner.as_ref().map(ScreenBackend::as_ref)
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.inner.is_none()
    }

    #[inline]
    pub fn num_taxa(&self) -> usize {
        self.taxa_categories.len()
    }

    #[inline]
    pub(crate) fn k(&self) -> usize {
        self.k
    }

    #[inline]
    pub(crate) fn stride_shift(&self) -> u32 {
        self.stride_shift
    }

    #[inline]
    pub(crate) fn has_lann_kmers(&self) -> bool {
        self.has_kmers
    }

    #[inline]
    fn ensure_accum_capacity(&self, acc: &mut MicrobialAccum) {
        let nt = self.taxa_categories.len();
        if acc.taxon_reads.len() < nt {
            acc.taxon_reads.resize(nt, 0);
            acc.taxon_unique_kmers.resize_with(nt, FxHashSet::default);
            acc.spikein_dedup_hashes.resize_with(nt, FxHashSet::default);
        }
        let nv = BUILTIN_VECTOR_CASSETTES.len();
        if acc.vector_reads.len() < nv {
            acc.vector_reads.resize(nv, 0);
            acc.vector_unique_kmers.resize_with(nv, FxHashSet::default);
        }
    }

    /// Screen an unmapped paired-end fragment `(s1, s2)` via [`genomics_qc::microbial`].
    #[inline]
    pub fn classify_pair(&self, s1: &[u8], s2: &[u8], acc: &mut MicrobialAccum) {
        if let Some(qc) = self.inner() {
            qc.screen_unmapped_pair(s1, s2, acc);
        }
    }

    /// Screen an unmapped single-end read `s` via [`genomics_qc::microbial`].
    #[inline]
    pub fn classify_single(&self, s: &[u8], acc: &mut MicrobialAccum) {
        if let Some(qc) = self.inner() {
            qc.screen_unmapped_pair(s, &[], acc);
        }
    }

    fn tally_xspecies_hits(&self, hits: &[(u32, u16)], acc: &mut MicrobialAccum) {
        self.ensure_accum_capacity(acc);
        let xsp_bucket = MicrobialCategory::CrossSpecies.lca_bucket();
        let mut sp_best: Option<(u16, usize)> = None;
        let mut sp_total = 0usize;
        for &(_, tc) in hits {
            if (tc as usize) < self.taxa_categories.len()
                && self.taxa_categories[tc as usize] == MicrobialCategory::CrossSpecies
            {
                sp_total += 1;
                let cnt = hits.iter().filter(|&&(_, t)| t == tc).count();
                if sp_best.is_none_or(|(bt, bc)| cnt > bc || (cnt == bc && tc < bt)) {
                    sp_best = Some((tc, cnt));
                }
            }
        }
        if let Some((tid, cnt)) = sp_best {
            if cnt >= 1 && cnt * 2 >= sp_total {
                let ti = tid as usize;
                acc.taxon_reads[ti] = acc.taxon_reads[ti].saturating_add(1);
                for &(kidx, tc) in hits {
                    if tc == tid {
                        acc.taxon_unique_kmers[ti].insert(kidx);
                    } else if taxon_code_category(tc, &self.taxa_categories)
                        == Some(MicrobialCategory::CrossSpecies)
                    {
                        acc.shared_unique_kmers[xsp_bucket].insert(kidx);
                    }
                }
                return;
            }
        }
        acc.shared_reads[xsp_bucket] = acc.shared_reads[xsp_bucket].saturating_add(1);
        for &(kidx, tc) in hits {
            if taxon_code_category(tc, &self.taxa_categories)
                == Some(MicrobialCategory::CrossSpecies)
            {
                acc.shared_unique_kmers[xsp_bucket].insert(kidx);
            }
        }
    }

    /// Check whether a mapped read pair carrying mismatches or soft-clips originates from a
    /// human-subtracted `CrossSpecies` contaminant (e.g., *Mus musculus* PDX stroma).
    #[inline]
    pub fn filter_mapped_cross_species_pair(
        &self,
        s1: &[u8],
        s2: &[u8],
        acc: &mut MicrobialAccum,
    ) -> bool {
        let Some(qc) = self.inner() else {
            return false;
        };
        if !self.has_kmers {
            return false;
        }
        let mut hits: SmallVec<[(u32, u16); 16]> = SmallVec::new();
        for seq in [s1, s2] {
            for_each_sampled_canonical_kmer(seq, self.k, self.stride_mask, |canon| {
                if let Some(hit) = qc.lookup_kmer(canon) {
                    if !hits.iter().any(|&(idx, _)| idx == hit.0) {
                        hits.push(hit);
                    }
                }
            });
        }
        let xsp_hits = hits
            .iter()
            .filter(|&&(_, tc)| {
                taxon_code_category(tc, &self.taxa_categories)
                    == Some(MicrobialCategory::CrossSpecies)
            })
            .count();
        if xsp_hits >= 2 {
            self.tally_xspecies_hits(&hits, acc);
            true
        } else {
            false
        }
    }

    /// Single-end counterpart of [`Self::filter_mapped_cross_species_pair`].
    #[inline]
    pub fn filter_mapped_cross_species_single(&self, s: &[u8], acc: &mut MicrobialAccum) -> bool {
        self.filter_mapped_cross_species_pair(s, &[], acc)
    }

    /// Probe a pre-extracted sampled 25-mer buffer `(canon, mix64(canon), packed_pos)` against
    /// the `.lann` cross-species panel (fused `.lann` + `.xeno` single-scan path).
    #[inline]
    pub(crate) fn filter_mapped_cross_species_from_buf(
        &self,
        buf: &[(u64, u64, u32)],
        acc: &mut MicrobialAccum,
    ) -> bool {
        let Some(qc) = self.inner() else {
            return false;
        };
        if !self.has_kmers || buf.is_empty() {
            return false;
        }
        let mut hits: SmallVec<[(u32, u16); 16]> = SmallVec::new();
        for &(canon, _, _) in buf {
            if let Some(hit) = qc.lookup_kmer(canon) {
                if !hits.iter().any(|&(idx, _)| idx == hit.0) {
                    hits.push(hit);
                }
            }
        }
        let xsp_hits = hits
            .iter()
            .filter(|&&(_, tc)| {
                taxon_code_category(tc, &self.taxa_categories)
                    == Some(MicrobialCategory::CrossSpecies)
            })
            .count();
        if xsp_hits >= 2 {
            self.tally_xspecies_hits(&hits, acc);
            true
        } else {
            false
        }
    }
}

/// Extract hash-subsampled canonical 25-mers together with their cached `mix64(canon)` hash and
/// packed `(mate_tag << 31) | pos` coordinate in strictly ascending `pos` order.
#[inline]
pub(crate) fn collect_sampled_k25_with_pos(
    seq: &[u8],
    stride_mask: u64,
    mate_tag: u32,
    out: &mut Vec<(u64, u64, u32)>,
) {
    let len = seq.len();
    if len < 25 {
        return;
    }
    const K_MASK: u64 = (1u64 << 50) - 1;
    let tag_hi = mate_tag << 31;
    let mut fwd = 0u64;
    let mut rc = 0u64;
    let mut valid = 0usize;
    let mut i = 0usize;

    while i < len {
        if valid == 0 && i + 24 <= len {
            let mut f = 0u64;
            let mut r = 0u64;
            let mut bad = 0u8;
            let mut j = i;
            let end = i + 24;
            while j < end {
                let c0 = BASE_2BIT_LUT[seq[j] as usize];
                let c1 = BASE_2BIT_LUT[seq[j + 1] as usize];
                let c2 = BASE_2BIT_LUT[seq[j + 2] as usize];
                let c3 = BASE_2BIT_LUT[seq[j + 3] as usize];
                bad |= c0 | c1 | c2 | c3;
                let u0 = (c0 & 3) as u64;
                let u1 = (c1 & 3) as u64;
                let u2 = (c2 & 3) as u64;
                let u3 = (c3 & 3) as u64;
                f = (f << 8) | (u0 << 6) | (u1 << 4) | (u2 << 2) | u3;
                r = (r >> 8)
                    | ((u0 ^ 3) << 42)
                    | ((u1 ^ 3) << 44)
                    | ((u2 ^ 3) << 46)
                    | ((u3 ^ 3) << 48);
                j += 4;
            }
            if bad < 4 {
                fwd = f;
                rc = r;
                valid = 24;
                i = end;
            }
        }
        while valid < 24 && i < len {
            let code = BASE_2BIT_LUT[seq[i] as usize];
            i += 1;
            if code >= 4 {
                fwd = 0;
                rc = 0;
                valid = 0;
            } else {
                let c = code as u64;
                fwd = ((fwd << 2) | c) & K_MASK;
                rc = (rc >> 2) | ((c ^ 3) << 48);
                valid += 1;
            }
        }
        if valid < 24 {
            break;
        }
        while i + 8 <= len {
            let c0 = BASE_2BIT_LUT[seq[i] as usize];
            let c1 = BASE_2BIT_LUT[seq[i + 1] as usize];
            let c2 = BASE_2BIT_LUT[seq[i + 2] as usize];
            let c3 = BASE_2BIT_LUT[seq[i + 3] as usize];
            let c4 = BASE_2BIT_LUT[seq[i + 4] as usize];
            let c5 = BASE_2BIT_LUT[seq[i + 5] as usize];
            let c6 = BASE_2BIT_LUT[seq[i + 6] as usize];
            let c7 = BASE_2BIT_LUT[seq[i + 7] as usize];
            if (c0 | c1 | c2 | c3 | c4 | c5 | c6 | c7) >= 4 {
                break;
            }
            let base_pos = i;
            i += 8;
            let cs = [c0, c1, c2, c3, c4, c5, c6, c7];
            let mut ks = [0u64; 8];
            let mut hs = [0u64; 8];
            for (lane, &c) in cs.iter().enumerate() {
                let u = c as u64;
                fwd = ((fwd << 2) | u) & K_MASK;
                rc = (rc >> 2) | ((u ^ 3) << 48);
                let canon = fwd.min(rc);
                ks[lane] = canon;
                hs[lane] = mix64(canon);
            }
            let mut tmp = [(0u64, 0u64, 0u32); 8];
            let mut m = 0usize;
            for lane in 0..8 {
                let h = hs[lane];
                tmp[m] = (ks[lane], h, tag_hi | ((base_pos + lane) as u32 & 0x7FFF_FFFF));
                m += ((h & stride_mask) == 0) as usize;
            }
            if m > 0 {
                out.extend_from_slice(&tmp[..m]);
            }
        }
        while i < len {
            let pos = i;
            let code = BASE_2BIT_LUT[seq[i] as usize];
            i += 1;
            if code >= 4 {
                fwd = 0;
                rc = 0;
                valid = 0;
                break;
            }
            let c = code as u64;
            fwd = ((fwd << 2) | c) & K_MASK;
            rc = (rc >> 2) | ((c ^ 3) << 48);
            let canon = fwd.min(rc);
            let h = mix64(canon);
            if (h & stride_mask) == 0 {
                out.push((canon, h, tag_hi | ((pos as u32) & 0x7FFF_FFFF)));
            }
        }
    }
}

/// Return the number of uniquely indexed, GRCh38-subtracted canonical 21-mers per built-in
/// engineering/selection cassette in [`BUILTIN_VECTOR_CASSETTES`] order.
pub fn builtin_vector_indexed_kmers() -> Vec<u32> {
    builtin_microbial_screen().vector_indexed_kmers().to_vec()
}

/// Summarize [`MicrobialAccum`] against the built-in GRCh38 microbial + viral + 17-cassette
/// PerturbAtlas vector panel ([`builtin_microbial_screen`]).
pub fn summarize_microbial_builtin(acc: &MicrobialAccum, total_reads: u64) -> MicrobialQcReport {
    genomics_qc::microbial::summarize_microbial(
        builtin_microbial_screen(),
        acc,
        total_reads,
        SpikeInSpecies::None,
        u64::MAX,
    )
}

/// Summarize [`MicrobialAccum`] into a [`MicrobialQcReport`] via
/// [`genomics_qc::microbial::summarize_microbial`].
pub fn summarize_microbial(
    ann: &MmapAnn,
    acc: &MicrobialAccum,
    total_reads: u64,
) -> MicrobialQcReport {
    summarize_microbial_with_optional_ann(Some(ann), acc, total_reads)
}

/// Summarize [`MicrobialAccum`] with an optional `.lann`/`.sann` DB (enables built-in vector
/// cassette reporting even when `--db` is not supplied).
pub fn summarize_microbial_with_optional_ann(
    ann: Option<&MmapAnn>,
    acc: &MicrobialAccum,
    total_reads: u64,
) -> MicrobialQcReport {
    let meta_panel = ann.and_then(meta_panel_view_from_ann);
    let qc = genomics_qc::microbial::MicrobialScreenIndex::new(meta_panel, |_, _| None);
    genomics_qc::microbial::summarize_microbial(
        &qc,
        acc,
        total_reads,
        SpikeInSpecies::None,
        u64::MAX,
    )
}
