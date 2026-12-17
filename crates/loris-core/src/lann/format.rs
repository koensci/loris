//! `.lann v1` / `.sann v1` companion annotation database wrapper backed by
//! [`genomics_anno::ann`] and [`genomics_core`] (`#![forbid(unsafe_code)]`).
//!
//! Preserves 100% binary compatibility with Loris `.lann v1` (`LORISAN1`) while also supporting
//! Spurfowl `.sann v1` (`SPURAN01`) companion databases seamlessly, enforcing full per-section
//! CRC32 verification on [`MmapAnn::open`], and providing `.lidx v2` binding + REF validation.

use crate::error::{LorisError, Result};
pub use genomics_anno::ann::{
    write_lann, AnnDbKind, AnnSectionEntry, AnnSummary, CellLineRecord, FpSnpRecord,
    GnomadSnpRecord, HotspotRecord, LannBuffers, LannChromRecord as AnnChromRecord,
    LannHeader as AnnHeader, LannSectionTag as AnnSectionTag, MaskedRegionKind, MaskedRegionRecord,
    MicrobialTaxonRecord, PonSiteRecord, RediSiteRecord, SannChromRecord, SpliceFlankRecord,
    StrRef, ANN_VERSION as LANN_VERSION, CELLLINE_FLAG_MSI_HIGH, CELLLINE_SEX_MASK,
    CELLLINE_SEX_UNKNOWN, CELLLINE_SEX_XX, CELLLINE_SEX_XY, FLAG_HAS_CELL_LINES,
    FLAG_HAS_SECTION_CRC32, FP_FLAG_3P_ENRICHED, FP_FLAG_CHRX, GNOMAD_FLAG_COMMON_BAF,
    GNOMAD_FLAG_INDEL_ANCHOR, GNOMAD_FLAG_POP_BALANCED, HOTSPOT_FLAG_CANCER_HOTSPOT,
    HOTSPOT_FLAG_CIVIC, HOTSPOT_FLAG_CLINVAR_PATH, HOTSPOT_FLAG_CUSTOM, HOTSPOT_FLAG_INDEL,
    HOTSPOT_FLAG_TSG_NMD_RESCUE, LANN_FLAG_HAS_MICROBIAL, LANN_FLAG_HAS_SPLICE_FLANKS, LANN_MAGIC,
    SANN_MAGIC, SECTION_ALIGN,
};
pub use genomics_core::seq::{
    canonical_chrom_bare as canonical_chrom, complement_base, decode_base_2bit,
};
pub use genomics_core::types::{
    pack_microbial_entry, unpack_microbial_kmer, unpack_microbial_taxon, CellLineGenotype,
    MicrobialCategory, MICROBIAL_TAXON_BITS, MICROBIAL_TAXON_MASK, TAXON_SHARED_BACTERIA,
    TAXON_SHARED_CROSS_SPECIES, TAXON_SHARED_MYCOPLASMA, TAXON_SHARED_VIRUS,
};
use langur_core::index::MmapIndex;
use rustc_hash::FxHashMap;
use std::path::Path;

/// Encode an ASCII DNA base (`A/C/G/T`, case-insensitive) into 2-bit (`0..=3`), returning `None`
/// for `N`, `U`, or any other byte.
#[inline]
pub const fn encode_base_2bit(b: u8) -> Option<u8> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Zero-copy memory-mapped `.lann v1` / `.sann v1` companion database backed by
/// [`genomics_anno::ann::MmapAnn`] (100% `#![forbid(unsafe_code)]` via
/// [`genomics_core::container::ReadOnlyMmap`]).
pub struct MmapAnn {
    inner: genomics_anno::ann::MmapAnn,
}

impl MmapAnn {
    /// Open and validate a `.lann v1` (`LORISAN1`) or `.sann v1` (`SPURAN01`) companion database,
    /// verifying both header CRC32 and all per-section CRC32 checksums.
    pub fn open(path: &Path) -> Result<Self> {
        let map_err = |e: genomics_anno::AnnoError| match e {
            genomics_anno::AnnoError::Io(source) => LorisError::IoPath {
                path: path.to_path_buf(),
                source,
            },
            other => LorisError::InvalidAnn(other.to_string()),
        };
        let inner = genomics_anno::ann::MmapAnn::open(path).map_err(map_err)?;
        inner.verify_section_crcs().map_err(map_err)?;
        Ok(Self { inner })
    }

    #[inline]
    pub fn inner(&self) -> &genomics_anno::ann::MmapAnn {
        &self.inner
    }

    #[inline]
    pub fn kind(&self) -> AnnDbKind {
        self.inner.kind()
    }

    #[inline]
    pub fn summary(&self) -> AnnSummary {
        self.inner.summary()
    }

    #[inline]
    pub fn file_size_bytes(&self) -> usize {
        self.inner.file_size_bytes()
    }

    #[inline]
    pub fn get_str(&self, sref: StrRef) -> &str {
        self.inner.get_str(sref)
    }

    #[inline]
    pub fn chrom_names(&self) -> &[String] {
        self.inner.chrom_names()
    }

    #[inline]
    pub fn chrom_canonical_names(&self) -> &[String] {
        self.inner.chrom_canonical_names()
    }

    /// `.lann v1` per-chromosome directory slice (`&[]` when opened from a `.sann v1` file).
    #[inline]
    pub fn chroms(&self) -> &[AnnChromRecord] {
        self.inner.lann_chroms()
    }

    #[inline]
    pub fn gnomad_snps(&self) -> &[GnomadSnpRecord] {
        self.inner.gnomad_snps()
    }

    #[inline]
    pub fn redi_sites(&self) -> &[RediSiteRecord] {
        self.inner.redi_sites()
    }

    #[inline]
    pub fn hotspots(&self) -> &[HotspotRecord] {
        self.inner.hotspots()
    }

    #[inline]
    pub fn pon_sites(&self) -> &[PonSiteRecord] {
        self.inner.pon_sites()
    }

    #[inline]
    pub fn fp_snps(&self) -> &[FpSnpRecord] {
        self.inner.fp_snps()
    }

    #[inline]
    pub fn cell_lines(&self) -> &[CellLineRecord] {
        self.inner.cell_lines()
    }

    #[inline]
    pub fn cell_line_genotypes(&self) -> &[u8] {
        self.inner.cell_line_genotypes()
    }

    #[inline]
    pub fn masked_regions(&self) -> &[MaskedRegionRecord] {
        self.inner.masked_regions()
    }

    #[inline]
    pub fn splice_flanks(&self) -> &[SpliceFlankRecord] {
        self.inner.splice_flanks()
    }

    #[inline]
    pub fn microbial_taxa(&self) -> &[MicrobialTaxonRecord] {
        self.inner.microbial_taxa()
    }

    #[inline]
    pub fn microbial_kmers(&self) -> &[u64] {
        self.inner.microbial_kmers()
    }

    #[inline]
    pub fn microbial_k(&self) -> usize {
        self.inner.microbial_k()
    }

    #[inline]
    pub fn microbial_stride_shift(&self) -> u32 {
        self.inner.microbial_stride_shift() as u32
    }

    #[inline]
    pub fn cell_line_flags(&self, cell_line_idx: usize) -> u32 {
        self.inner.cell_line_flags(cell_line_idx)
    }

    #[inline]
    pub fn masked_region_kind(&self, rec: &MaskedRegionRecord) -> MaskedRegionKind {
        self.inner.masked_region_kind(rec)
    }

    /// Return the packed 2-bit genotype slice for `cell_line_idx` (works for both `.lann` and `.sann`).
    #[inline]
    pub fn cell_line_gt_slice(&self, cell_line_idx: usize) -> &[u8] {
        let stride = self.inner.gt_stride_bytes();
        let gts = self.inner.cell_line_genotypes();
        let off = match self.inner.kind() {
            AnnDbKind::LannV1 => self
                .inner
                .cell_lines()
                .get(cell_line_idx)
                .map_or(gts.len(), |cl| cl.lann_gt_byte_offset() as usize),
            AnnDbKind::SannV1 => cell_line_idx.saturating_mul(stride),
        };
        let end = off.saturating_add(stride).min(gts.len());
        if off <= end {
            &gts[off..end]
        } else {
            &[]
        }
    }

    /// Decode one cell line's genotype at fingerprint SNP index `fp_idx`.
    #[inline]
    pub fn cell_line_genotype(&self, cell_line_idx: usize, fp_idx: usize) -> CellLineGenotype {
        self.inner.cell_line_genotype(cell_line_idx, fp_idx)
    }

    #[inline]
    pub fn chrom_gnomad_snps(&self, ann_chrom_id: u32) -> &[GnomadSnpRecord] {
        let lann_chroms = self.inner.lann_chroms();
        if let Some(c) = lann_chroms.get(ann_chrom_id as usize) {
            let s = c.gnomad_offset as usize;
            return &self.gnomad_snps()[s..s + c.gnomad_count as usize];
        }
        let all = self.gnomad_snps();
        let lo = all.partition_point(|r| r.chrom_id < ann_chrom_id);
        let hi = lo + all[lo..].partition_point(|r| r.chrom_id == ann_chrom_id);
        &all[lo..hi]
    }

    #[inline]
    pub fn chrom_redi_sites(&self, ann_chrom_id: u32) -> &[RediSiteRecord] {
        let lann_chroms = self.inner.lann_chroms();
        if let Some(c) = lann_chroms.get(ann_chrom_id as usize) {
            let s = c.redi_offset as usize;
            return &self.redi_sites()[s..s + c.redi_count as usize];
        }
        let all = self.redi_sites();
        let lo = all.partition_point(|r| r.chrom_id < ann_chrom_id);
        let hi = lo + all[lo..].partition_point(|r| r.chrom_id == ann_chrom_id);
        &all[lo..hi]
    }

    #[inline]
    pub fn chrom_hotspots(&self, ann_chrom_id: u32) -> &[HotspotRecord] {
        let lann_chroms = self.inner.lann_chroms();
        if let Some(c) = lann_chroms.get(ann_chrom_id as usize) {
            let s = c.hotspot_offset as usize;
            return &self.hotspots()[s..s + c.hotspot_count as usize];
        }
        let all = self.hotspots();
        let lo = all.partition_point(|r| r.chrom_id < ann_chrom_id);
        let hi = lo + all[lo..].partition_point(|r| r.chrom_id == ann_chrom_id);
        &all[lo..hi]
    }

    #[inline]
    pub fn chrom_fp_snps(&self, ann_chrom_id: u32) -> &[FpSnpRecord] {
        let lann_chroms = self.inner.lann_chroms();
        if let Some(c) = lann_chroms.get(ann_chrom_id as usize) {
            let s = c.fp_offset as usize;
            return &self.fp_snps()[s..s + c.fp_count as usize];
        }
        let all = self.fp_snps();
        let lo = all.partition_point(|r| r.chrom_id < ann_chrom_id);
        let hi = lo + all[lo..].partition_point(|r| r.chrom_id == ann_chrom_id);
        &all[lo..hi]
    }

    #[inline]
    pub fn chrom_splice_flanks(&self, ann_chrom_id: u32) -> &[SpliceFlankRecord] {
        let lann_chroms = self.inner.lann_chroms();
        if let Some(c) = lann_chroms.get(ann_chrom_id as usize) {
            let s = c.flank_offset as usize;
            return &self.splice_flanks()[s..s + c.flank_count as usize];
        }
        let all = self.splice_flanks();
        let lo = all.partition_point(|r| r.chrom_id < ann_chrom_id);
        let hi = lo + all[lo..].partition_point(|r| r.chrom_id == ann_chrom_id);
        &all[lo..hi]
    }

    #[inline]
    pub fn chrom_masked_regions(&self, ann_chrom_id: u32) -> &[MaskedRegionRecord] {
        let lann_chroms = self.inner.lann_chroms();
        if let Some(c) = lann_chroms.get(ann_chrom_id as usize) {
            let s = c.mask_offset as usize;
            return &self.masked_regions()[s..s + c.mask_count as usize];
        }
        let all = self.masked_regions();
        let lo = all.partition_point(|r| r.chrom_id < ann_chrom_id);
        let hi = lo + all[lo..].partition_point(|r| r.chrom_id == ann_chrom_id);
        &all[lo..hi]
    }

    /// Binary-search for a gnomAD SNP at `(ann_chrom_id, pos, alt_base)`.
    pub fn lookup_gnomad(
        &self,
        ann_chrom_id: u32,
        pos: u32,
        alt_base: u8,
    ) -> Option<&GnomadSnpRecord> {
        let slice = self.chrom_gnomad_snps(ann_chrom_id);
        let start = slice.partition_point(|r| r.pos < pos);
        for rec in &slice[start..] {
            if rec.pos != pos {
                break;
            }
            if rec.alt_base() == alt_base {
                return Some(rec);
            }
        }
        None
    }

    /// Binary-search for a REDIportal RNA editing site at `(ann_chrom_id, pos, alt_base)`.
    pub fn lookup_redi(
        &self,
        ann_chrom_id: u32,
        pos: u32,
        alt_base: u8,
    ) -> Option<&RediSiteRecord> {
        let slice = self.chrom_redi_sites(ann_chrom_id);
        let start = slice.partition_point(|r| r.pos < pos);
        for rec in &slice[start..] {
            if rec.pos != pos {
                break;
            }
            if rec.alt_base() == alt_base {
                return Some(rec);
            }
        }
        None
    }

    /// Check if `(ann_chrom_id, pos)` falls inside a biological masked region (imprinted/HLA/Ig/TCR/etc.).
    pub fn lookup_masked_region(
        &self,
        ann_chrom_id: u32,
        pos: u32,
    ) -> Option<&MaskedRegionRecord> {
        let slice = self.chrom_masked_regions(ann_chrom_id);
        for rec in slice {
            if rec.start > pos {
                break;
            }
            if pos >= rec.start && pos <= rec.end {
                return Some(rec);
            }
        }
        None
    }
}

/// Verified runtime binding between a `.lann` / `.sann` database and a `.lidx v2` splice-graph index.
#[derive(Clone, Debug)]
pub struct LannBinding {
    /// For each `.lidx` `chrom_id`, the matching companion DB `chrom_id` (if present).
    pub lidx_to_ann_chrom: Vec<Option<u32>>,
    /// For each companion DB `chrom_id`, the matching `.lidx` `chrom_id` (if present).
    pub ann_to_lidx_chrom: Vec<Option<u32>>,
    /// Number of DB REF bases checked against `idx.csg_seq()`.
    pub ref_sites_checked: usize,
    /// Number of REF mismatches detected during startup validation.
    pub ref_sites_mismatched: usize,
}

/// Lookup the canonical `+`-strand reference base at 1-based `(lidx_chrom_id, pos)` from `.lidx`'s
/// CSG nodes (handling `-`-strand genes via `off = nd.genomic_coord + nd.len - 1 - pos` + complement).
fn lookup_lidx_ref_base(idx: &MmapIndex, lidx_chrom_id: u32, pos: u32) -> Option<u8> {
    let chrom = &idx.chroms()[lidx_chrom_id as usize];
    let g_start = chrom.first_gene as usize;
    let g_end = g_start + chrom.num_genes as usize;
    let genes = idx.genes();
    let pmax = idx.gene_prefix_max_end();

    let mut lo = g_start;
    let mut hi = g_end;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if pmax[mid] < pos {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }

    for (gid, g) in genes.iter().enumerate().take(g_end).skip(lo) {
        if g.genomic_start > pos {
            break;
        }
        if g.genomic_end < pos {
            continue;
        }
        let is_pos = g.is_pos_strand();
        let nodes = idx.gene_nodes(gid as u32);
        let gene_seq = idx.gene_seq(gid as u32);
        for nd in nodes {
            if nd.len == 0 {
                continue;
            }
            let nd_end = nd.genomic_coord + nd.len - 1;
            if pos >= nd.genomic_coord && pos <= nd_end {
                let off = if is_pos {
                    (pos - nd.genomic_coord) as usize
                } else {
                    (nd_end - pos) as usize
                };
                let b = gene_seq[(nd.gene_seq_offset as usize) + off];
                let canon = if is_pos { b } else { complement_base(b) };
                if matches!(canon, b'A' | b'C' | b'G' | b'T') {
                    return Some(canon);
                }
            }
        }
    }
    None
}

/// Bind a `.lann v1` or `.sann v1` database to a `.lidx v2` index via bare canonical chromosome
/// names and validate REF alleles directly against `idx.csg_seq()` (catching GRCh37/GRCh38
/// genome build mismatches at startup).
pub fn bind_lann_to_lidx(ann: &MmapAnn, idx: &MmapIndex) -> Result<LannBinding> {
    let mut ann_by_canon: FxHashMap<&str, u32> = FxHashMap::default();
    for (aid, canon) in ann.chrom_canonical_names().iter().enumerate() {
        ann_by_canon.insert(canon.as_str(), aid as u32);
    }

    let n_lidx = idx.chroms().len();
    let n_ann = ann.chrom_canonical_names().len();
    let mut lidx_to_ann_chrom = vec![None; n_lidx];
    let mut ann_to_lidx_chrom = vec![None; n_ann];

    for (lid, c) in idx.chroms().iter().enumerate() {
        let canon = canonical_chrom(idx.get_str(c.name));
        if let Some(&aid) = ann_by_canon.get(canon.as_str()) {
            lidx_to_ann_chrom[lid] = Some(aid);
            ann_to_lidx_chrom[aid as usize] = Some(lid as u32);
        }
    }

    // Validate REF bases across FpSnps (all) and sampled/full GnomadSnps (up to 4,096 sites).
    let mut checked = 0usize;
    let mut mismatched = 0usize;
    let max_checks = 4_096usize;

    for fp in ann.fp_snps() {
        if checked >= max_checks {
            break;
        }
        let Some(lid) = ann_to_lidx_chrom
            .get(fp.chrom_id as usize)
            .copied()
            .flatten()
        else {
            continue;
        };
        if let Some(lidx_ref) = lookup_lidx_ref_base(idx, lid, fp.pos) {
            checked += 1;
            if lidx_ref != fp.ref_base() {
                mismatched += 1;
            }
        }
    }

    if checked < max_checks && !ann.gnomad_snps().is_empty() {
        let snps = ann.gnomad_snps();
        let step = (snps.len() / (max_checks - checked).max(1)).max(1);
        for rec in snps.iter().step_by(step) {
            if checked >= max_checks {
                break;
            }
            let Some(lid) = ann_to_lidx_chrom
                .get(rec.chrom_id as usize)
                .copied()
                .flatten()
            else {
                continue;
            };
            if let Some(lidx_ref) = lookup_lidx_ref_base(idx, lid, rec.pos) {
                checked += 1;
                if lidx_ref != rec.ref_base() {
                    mismatched += 1;
                }
            }
        }
    }

    if (checked >= 20 && mismatched * 100 > checked)
        || ((5..20).contains(&checked) && mismatched * 5 > checked)
    {
        return Err(LorisError::RefMismatch(format!(
            "{mismatched}/{checked} ({:.1}%) companion DB REF bases disagree with .lidx CsgSeq (check genome build, e.g. GRCh38 vs GRCh37)",
            100.0 * (mismatched as f64) / (checked as f64)
        )));
    }

    Ok(LannBinding {
        lidx_to_ann_chrom,
        ann_to_lidx_chrom,
        ref_sites_checked: checked,
        ref_sites_mismatched: mismatched,
    })
}
