//! Binary `.lann` v1 container format: 64-byte-aligned sections, `bytemuck::Pod`
//! zero-copy structs, header + per-section CRC32 verification, `memmap2` reader,
//! and startup `.lann` <-> `.lidx` coordinate binding + REF-base verification.

use crate::error::{LorisError, Result};
use bytemuck::{Pod, Zeroable};
use langur_core::index::MmapIndex;
use memmap2::Mmap;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

pub const LANN_MAGIC: [u8; 8] = *b"LORISAN1";
pub const LANN_VERSION: u32 = 1;
pub const SECTION_ALIGN: u64 = 64;

pub const FLAG_HAS_SECTION_CRC32: u32 = 1 << 0;
pub const FLAG_HAS_CELL_LINES: u32 = 1 << 1;
pub const FLAG_HAS_SPLICE_FLANKS: u32 = 1 << 2;
pub const FLAG_HAS_MICROBIAL: u32 = 1 << 3;

/// Reserved 14-bit taxon codes in `MicrobialKmers` for intra-category conserved LCA k-mers.
pub const TAXON_SHARED_MYCOPLASMA: u16 = 0x3FF0;
pub const TAXON_SHARED_VIRUS: u16 = 0x3FF1;
pub const TAXON_SHARED_CROSS_SPECIES: u16 = 0x3FF2;
pub const TAXON_SHARED_BACTERIA: u16 = 0x3FF3;
pub const MICROBIAL_TAXON_MASK: u64 = 0x3FFF;
pub const MICROBIAL_TAXON_BITS: u32 = 14;

/// Category of an indexed microbial, viral, or cross-species contamination panel entry.
#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum MicrobialCategory {
    Mycoplasma = 0,
    Virus = 1,
    CrossSpecies = 2,
    BacteriaOther = 3,
    VectorCassette = 4,
}

impl MicrobialCategory {
    #[inline]
    pub const fn from_u32(v: u32) -> Self {
        match v {
            0 => Self::Mycoplasma,
            1 => Self::Virus,
            2 => Self::CrossSpecies,
            4 => Self::VectorCassette,
            _ => Self::BacteriaOther,
        }
    }

    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Mycoplasma => "Mycoplasma",
            Self::Virus => "Virus",
            Self::CrossSpecies => "Cross_Species",
            Self::BacteriaOther => "Bacteria_Other",
            Self::VectorCassette => "Vector_Cassette",
        }
    }

    #[inline]
    pub const fn shared_taxon_code(self) -> u16 {
        match self {
            Self::Mycoplasma => TAXON_SHARED_MYCOPLASMA,
            Self::Virus => TAXON_SHARED_VIRUS,
            Self::CrossSpecies => TAXON_SHARED_CROSS_SPECIES,
            Self::BacteriaOther | Self::VectorCassette => TAXON_SHARED_BACTERIA,
        }
    }

    pub fn parse_label(s: &str) -> Option<Self> {
        let lower = s.trim().to_ascii_lowercase();
        if lower.starts_with("myco") || lower.contains("mollicut") || lower.contains("acholeplasma") {
            Some(Self::Mycoplasma)
        } else if lower.starts_with("vir") {
            Some(Self::Virus)
        } else if lower.starts_with("cross")
            || lower.contains("mouse")
            || lower.contains("mus")
            || lower.contains("dros")
            || lower.contains("species")
            || lower.contains("host")
        {
            Some(Self::CrossSpecies)
        } else if lower.starts_with("bact") || lower.starts_with("other") {
            Some(Self::BacteriaOther)
        } else {
            None
        }
    }
}

/// Pack a canonical k-mer (`k <= 25`, <= 50 bits) and 14-bit taxon code into one sortable `u64`.
#[inline]
pub const fn pack_microbial_entry(canon_kmer: u64, taxon_code: u16) -> u64 {
    (canon_kmer << MICROBIAL_TAXON_BITS) | ((taxon_code as u64) & MICROBIAL_TAXON_MASK)
}

#[inline]
pub const fn unpack_microbial_kmer(entry: u64) -> u64 {
    entry >> MICROBIAL_TAXON_BITS
}

#[inline]
pub const fn unpack_microbial_taxon(entry: u64) -> u16 {
    (entry & MICROBIAL_TAXON_MASK) as u16
}

/// `GnomadSnpRecord::alleles_flags` bit flags.
pub const GNOMAD_FLAG_COMMON_BAF: u32 = 1 << 4;
pub const GNOMAD_FLAG_POP_BALANCED: u32 = 1 << 5;
pub const GNOMAD_FLAG_INDEL_ANCHOR: u32 = 1 << 6;

/// `FpSnpRecord::alleles_flags` bit flags.
pub const FP_FLAG_CHRX: u32 = 1 << 4;
pub const FP_FLAG_3P_ENRICHED: u32 = 1 << 5;

/// `HotspotRecord::flags` bit flags.
pub const HOTSPOT_FLAG_CLINVAR_PATH: u32 = 1 << 0;
pub const HOTSPOT_FLAG_CANCER_HOTSPOT: u32 = 1 << 1;
pub const HOTSPOT_FLAG_CIVIC: u32 = 1 << 2;
pub const HOTSPOT_FLAG_TSG_NMD_RESCUE: u32 = 1 << 3;
pub const HOTSPOT_FLAG_INDEL: u32 = 1 << 4;
pub const HOTSPOT_FLAG_CUSTOM: u32 = 1 << 5;

/// `CellLineRecord::flags` bit masks / flags.
pub const CELLLINE_SEX_MASK: u32 = 0x03; // 0 = Unknown, 1 = XX, 2 = XY
pub const CELLLINE_SEX_UNKNOWN: u32 = 0;
pub const CELLLINE_SEX_XX: u32 = 1;
pub const CELLLINE_SEX_XY: u32 = 2;
pub const CELLLINE_FLAG_MSI_HIGH: u32 = 1 << 2;

#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum AnnSectionTag {
    StringPool = 1,
    Chroms = 2,
    GnomadSnps = 3,
    RediSites = 4,
    Hotspots = 5,
    FpSnps = 6,
    CellLines = 7,
    CellLineGenotypes = 8,
    MaskedRegions = 9,
    SpliceFlanks = 10,
    MicrobialTaxa = 11,
    MicrobialKmers = 12,
}

impl AnnSectionTag {
    pub const COUNT: usize = 12;
    pub const LEGACY_V1_COUNT: usize = 10;

    pub fn from_u32(v: u32) -> Option<Self> {
        match v {
            1 => Some(Self::StringPool),
            2 => Some(Self::Chroms),
            3 => Some(Self::GnomadSnps),
            4 => Some(Self::RediSites),
            5 => Some(Self::Hotspots),
            6 => Some(Self::FpSnps),
            7 => Some(Self::CellLines),
            8 => Some(Self::CellLineGenotypes),
            9 => Some(Self::MaskedRegions),
            10 => Some(Self::SpliceFlanks),
            11 => Some(Self::MicrobialTaxa),
            12 => Some(Self::MicrobialKmers),
            _ => None,
        }
    }
}

pub const LANN_SECTION_ORDER: [AnnSectionTag; AnnSectionTag::COUNT] = [
    AnnSectionTag::StringPool,
    AnnSectionTag::Chroms,
    AnnSectionTag::GnomadSnps,
    AnnSectionTag::RediSites,
    AnnSectionTag::Hotspots,
    AnnSectionTag::FpSnps,
    AnnSectionTag::CellLines,
    AnnSectionTag::CellLineGenotypes,
    AnnSectionTag::MaskedRegions,
    AnnSectionTag::SpliceFlanks,
    AnnSectionTag::MicrobialTaxa,
    AnnSectionTag::MicrobialKmers,
];

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct StrRef {
    pub offset: u32,
    pub len: u32,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct AnnHeader {
    pub magic: [u8; 8],
    pub format_version: u32,
    pub flags: u32,
    pub section_count: u16,
    pub _pad0: u16,
    pub num_chroms: u32,
    pub num_gnomad_snps: u32,
    pub num_redi_sites: u32,
    pub num_hotspots: u32,
    pub num_fp_snps: u32,
    pub num_cell_lines: u32,
    pub num_masked_regions: u32,
    pub num_splice_flanks: u32,
    pub gt_stride_bytes: u32,
    pub header_crc32: u32,
    pub num_microbial_taxa: u32,
    pub num_microbial_kmers: u32,
    /// Bits `[0..8]` = k (default 25), bits `[8..16]` = stride_shift (default 3 => stride 8).
    pub microbial_params: u32,
    pub _reserved: [u32; 6],
}

const _: () = assert!(std::mem::size_of::<AnnHeader>() == 96);
const _: () = assert!(std::mem::size_of::<AnnSectionEntry>() == 32);

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct AnnSectionEntry {
    pub tag: u32,
    pub crc32: u32,
    pub byte_offset: u64,
    pub byte_len: u64,
    pub elem_count: u64,
}

/// Per-chromosome directory with half-open slice ranges `[offset .. offset + count)` into each track.
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct AnnChromRecord {
    pub name: StrRef,
    pub canonical_name: StrRef,
    pub gnomad_offset: u32,
    pub gnomad_count: u32,
    pub redi_offset: u32,
    pub redi_count: u32,
    pub hotspot_offset: u32,
    pub hotspot_count: u32,
    pub fp_offset: u32,
    pub fp_count: u32,
    pub mask_offset: u32,
    pub mask_count: u32,
    pub flank_offset: u32,
    pub flank_count: u32,
}

/// Compact 16-byte gnomAD exonic biallelic SNP record (sorted by `(chrom_id, pos, alleles)`).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct GnomadSnpRecord {
    pub chrom_id: u32,
    /// 1-based canonical genomic coordinate.
    pub pos: u32,
    /// Popmax allele frequency (`0.0..=1.0`).
    pub af_popmax: f32,
    /// Bits `[0..2]` = ref 2-bit (A=0,C=1,G=2,T=3), `[2..4]` = alt 2-bit, `[4..]` = flags.
    pub alleles_flags: u32,
}

impl GnomadSnpRecord {
    #[inline]
    pub const fn new(chrom_id: u32, pos: u32, af_popmax: f32, ref_2b: u8, alt_2b: u8, flags: u32) -> Self {
        Self {
            chrom_id,
            pos,
            af_popmax,
            alleles_flags: ((ref_2b as u32) & 0x03) | (((alt_2b as u32) & 0x03) << 2) | (flags & !0x0F),
        }
    }

    #[inline]
    pub const fn ref_base(&self) -> u8 {
        decode_base_2bit((self.alleles_flags & 0x03) as u8)
    }

    #[inline]
    pub const fn alt_base(&self) -> u8 {
        decode_base_2bit(((self.alleles_flags >> 2) & 0x03) as u8)
    }

    #[inline]
    pub const fn is_common_baf(&self) -> bool {
        (self.alleles_flags & GNOMAD_FLAG_COMMON_BAF) != 0
    }
}

/// Compact 12-byte REDIportal RNA editing site record (sorted by `(chrom_id, pos)`).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct RediSiteRecord {
    pub chrom_id: u32,
    /// 1-based canonical genomic coordinate.
    pub pos: u32,
    /// Bits `[0..2]` = ref 2-bit, `[2..4]` = alt 2-bit, `[4..6]` = strand (0=unk,1=+,2=-), bit 6 = Alu.
    pub edit_flags: u32,
}

impl RediSiteRecord {
    pub const STRAND_UNKNOWN: u32 = 0;
    pub const STRAND_POS: u32 = 1;
    pub const STRAND_NEG: u32 = 2;
    pub const FLAG_ALU: u32 = 1 << 6;

    #[inline]
    pub const fn new(
        chrom_id: u32,
        pos: u32,
        ref_2b: u8,
        alt_2b: u8,
        strand_code: u32,
        is_alu: bool,
    ) -> Self {
        let f = ((ref_2b as u32) & 0x03)
            | (((alt_2b as u32) & 0x03) << 2)
            | ((strand_code & 0x03) << 4)
            | (if is_alu { Self::FLAG_ALU } else { 0 });
        Self {
            chrom_id,
            pos,
            edit_flags: f,
        }
    }

    #[inline]
    pub const fn ref_base(&self) -> u8 {
        decode_base_2bit((self.edit_flags & 0x03) as u8)
    }

    #[inline]
    pub const fn alt_base(&self) -> u8 {
        decode_base_2bit(((self.edit_flags >> 2) & 0x03) as u8)
    }

    #[inline]
    pub const fn is_alu(&self) -> bool {
        (self.edit_flags & Self::FLAG_ALU) != 0
    }
}

/// Curated open-license hotspot / pathogenic variant record (SNV, MNV, or indel).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct HotspotRecord {
    pub chrom_id: u32,
    /// 1-based left-normalized canonical genomic coordinate.
    pub pos: u32,
    pub ref_seq: StrRef,
    pub alt_seq: StrRef,
    pub gene_name: StrRef,
    pub label: StrRef,
    pub flags: u32,
    pub _pad: u32,
}

/// High-MAF, LD-pruned, editing-free cell-line & cohort fingerprinting SNP record.
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct FpSnpRecord {
    pub chrom_id: u32,
    /// 1-based canonical genomic coordinate.
    pub pos: u32,
    /// Minimum population MAF across reference ancestries (or global MAF).
    pub maf: f32,
    /// Bits `[0..2]` = ref 2-bit, `[2..4]` = alt 2-bit, `[4..]` = `FP_FLAG_*`.
    pub alleles_flags: u32,
}

impl FpSnpRecord {
    #[inline]
    pub const fn new(chrom_id: u32, pos: u32, maf: f32, ref_2b: u8, alt_2b: u8, flags: u32) -> Self {
        Self {
            chrom_id,
            pos,
            maf,
            alleles_flags: ((ref_2b as u32) & 0x03) | (((alt_2b as u32) & 0x03) << 2) | (flags & !0x0F),
        }
    }

    #[inline]
    pub const fn ref_base(&self) -> u8 {
        decode_base_2bit((self.alleles_flags & 0x03) as u8)
    }

    #[inline]
    pub const fn alt_base(&self) -> u8 {
        decode_base_2bit(((self.alleles_flags >> 2) & 0x03) as u8)
    }

    #[inline]
    pub const fn is_chrx(&self) -> bool {
        (self.alleles_flags & FP_FLAG_CHRX) != 0
    }
}

/// 2-bit packed genotype value inside `CellLineGenotypes`.
#[repr(u8)]
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum CellLineGenotype {
    HomRef = 0,
    Het = 1,
    HomAlt = 2,
    Missing = 3,
}

impl CellLineGenotype {
    #[inline]
    pub const fn from_2bit(v: u8) -> Self {
        match v & 0x03 {
            0 => Self::HomRef,
            1 => Self::Het,
            2 => Self::HomAlt,
            _ => Self::Missing,
        }
    }
}

/// Reference cell line metadata (DepMap/CCLE, ENCODE, Cellosaurus).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct CellLineRecord {
    pub model_id: StrRef,
    pub name: StrRef,
    /// Donor/patient cluster ID (groups Cellosaurus synonyms & same-donor pairs like HCC1395/BL).
    pub patient_id: StrRef,
    pub lineage: StrRef,
    /// Semicolon-separated synonyms (e.g., `HEp-2;KB`).
    pub synonyms: StrRef,
    /// Byte offset into `CellLineGenotypes` (stride = `header.gt_stride_bytes`, 4-byte aligned).
    pub gt_byte_offset: u32,
    pub flags: u32,
}

/// Biological monoallelic / problematic region category for CNV/cnLOH & ASE masking.
#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum MaskedRegionKind {
    Imprinted = 1,
    Hla = 2,
    IgTcr = 3,
    ChrXClonal = 4,
    LowMappability = 5,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct MaskedRegionRecord {
    pub chrom_id: u32,
    /// 1-based inclusive genomic start.
    pub start: u32,
    /// 1-based inclusive genomic end.
    pub end: u32,
    pub kind: u32,
    pub label: StrRef,
}

/// Optional `±20 bp` canonical intronic splice flank (for Phase 4 RI/soft-clip splice-site calling).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct SpliceFlankRecord {
    pub chrom_id: u32,
    /// 1-based genomic coordinate of the first intronic base (`+1` donor or `-1` acceptor).
    pub intron_pos: u32,
    /// Packed 2-bit sequence of up to 20 intronic bases (40 bits, LSB-first, outward sense strand).
    pub seq_2bit: u64,
    /// Bits `[0..8]` = length (`0..=20`), bit `8` = `is_pos_strand`, bit `9` = `is_donor`.
    pub meta: u32,
    pub _pad: u32,
}

impl SpliceFlankRecord {
    pub const FLAG_POS_STRAND: u32 = 1 << 8;
    pub const FLAG_IS_DONOR: u32 = 1 << 9;

    /// Pack up to 20 outward transcript-sense intronic bases (`>= 10` clean ACGT bases required).
    pub fn new(
        chrom_id: u32,
        intron_pos: u32,
        is_pos_strand: bool,
        is_donor: bool,
        outward_sense_seq: &[u8],
    ) -> Option<Self> {
        let len = outward_sense_seq.len().min(20);
        if len < 10 {
            return None;
        }
        let mut seq_2bit = 0u64;
        for (i, &b) in outward_sense_seq.iter().take(len).enumerate() {
            let code = encode_base_2bit(b)? as u64;
            seq_2bit |= code << (2 * i);
        }
        let meta = (len as u32)
            | if is_pos_strand { Self::FLAG_POS_STRAND } else { 0 }
            | if is_donor { Self::FLAG_IS_DONOR } else { 0 };
        Some(Self {
            chrom_id,
            intron_pos,
            seq_2bit,
            meta,
            _pad: 0,
        })
    }

    #[inline]
    pub const fn seq_len(&self) -> usize {
        (self.meta & 0xFF) as usize
    }

    #[inline]
    pub const fn is_pos_strand(&self) -> bool {
        (self.meta & Self::FLAG_POS_STRAND) != 0
    }

    #[inline]
    pub const fn is_donor(&self) -> bool {
        (self.meta & Self::FLAG_IS_DONOR) != 0
    }

    pub fn decode_outward_seq(&self) -> Vec<u8> {
        let len = self.seq_len().min(20);
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            out.push(decode_base_2bit(((self.seq_2bit >> (2 * i)) & 0x03) as u8));
        }
        out
    }
}

/// Optional microbial, viral, or cross-species contamination panel taxon record.
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct MicrobialTaxonRecord {
    pub name: StrRef,
    pub accession: StrRef,
    pub category: u32,
    pub indexed_kmers: u32,
}

/// Encode ASCII DNA base (`A/C/G/T`, case-insensitive) to 2-bit code (`0..=3`).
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

/// Decode 2-bit DNA code (`0..=3`) to uppercase ASCII `A/C/G/T`.
#[inline]
pub const fn decode_base_2bit(code: u8) -> u8 {
    match code & 0x03 {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        _ => b'T',
    }
}

/// Reverse-complement a single ASCII DNA base.
#[inline]
pub const fn complement_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        _ => b'N',
    }
}

/// Normalize a chromosome name for cross-file matching (`chr1` -> `1`, `chrM`/`MT` -> `MT`).
pub fn canonical_chrom(name: &str) -> String {
    let trimmed = name.trim();
    let stripped = if trimmed.len() >= 3 && trimmed[..3].eq_ignore_ascii_case("chr") {
        &trimmed[3..]
    } else {
        trimmed
    };
    if stripped.eq_ignore_ascii_case("M") || stripped.eq_ignore_ascii_case("MT") {
        "MT".to_string()
    } else if stripped.eq_ignore_ascii_case("X") {
        "X".to_string()
    } else if stripped.eq_ignore_ascii_case("Y") {
        "Y".to_string()
    } else {
        stripped.to_string()
    }
}

#[inline]
fn align_up(v: u64, align: u64) -> u64 {
    let rem = v % align;
    if rem == 0 {
        v
    } else {
        v + (align - rem)
    }
}

/// Complete owned buffers ready to serialize into a `.lann` v1 file.
#[derive(Clone, Debug)]
pub struct LannBuffers {
    pub flags: u32,
    pub gt_stride_bytes: u32,
    pub string_pool: Vec<u8>,
    pub chroms: Vec<AnnChromRecord>,
    pub gnomad_snps: Vec<GnomadSnpRecord>,
    pub redi_sites: Vec<RediSiteRecord>,
    pub hotspots: Vec<HotspotRecord>,
    pub fp_snps: Vec<FpSnpRecord>,
    pub cell_lines: Vec<CellLineRecord>,
    pub cell_line_genotypes: Vec<u8>,
    pub masked_regions: Vec<MaskedRegionRecord>,
    pub splice_flanks: Vec<SpliceFlankRecord>,
    pub microbial_k: u8,
    pub microbial_stride_shift: u8,
    pub microbial_taxa: Vec<MicrobialTaxonRecord>,
    pub microbial_kmers: Vec<u64>,
}

/// Write a validated, 64-byte-aligned `.lann` v1 file atomically (via write + rename).
pub fn write_lann(path: &Path, buf: &LannBuffers) -> Result<u64> {
    let section_bytes: [(AnnSectionTag, &[u8], u64); AnnSectionTag::COUNT] = [
        (
            AnnSectionTag::StringPool,
            &buf.string_pool,
            buf.string_pool.len() as u64,
        ),
        (
            AnnSectionTag::Chroms,
            bytemuck::cast_slice(&buf.chroms),
            buf.chroms.len() as u64,
        ),
        (
            AnnSectionTag::GnomadSnps,
            bytemuck::cast_slice(&buf.gnomad_snps),
            buf.gnomad_snps.len() as u64,
        ),
        (
            AnnSectionTag::RediSites,
            bytemuck::cast_slice(&buf.redi_sites),
            buf.redi_sites.len() as u64,
        ),
        (
            AnnSectionTag::Hotspots,
            bytemuck::cast_slice(&buf.hotspots),
            buf.hotspots.len() as u64,
        ),
        (
            AnnSectionTag::FpSnps,
            bytemuck::cast_slice(&buf.fp_snps),
            buf.fp_snps.len() as u64,
        ),
        (
            AnnSectionTag::CellLines,
            bytemuck::cast_slice(&buf.cell_lines),
            buf.cell_lines.len() as u64,
        ),
        (
            AnnSectionTag::CellLineGenotypes,
            &buf.cell_line_genotypes,
            buf.cell_line_genotypes.len() as u64,
        ),
        (
            AnnSectionTag::MaskedRegions,
            bytemuck::cast_slice(&buf.masked_regions),
            buf.masked_regions.len() as u64,
        ),
        (
            AnnSectionTag::SpliceFlanks,
            bytemuck::cast_slice(&buf.splice_flanks),
            buf.splice_flanks.len() as u64,
        ),
        (
            AnnSectionTag::MicrobialTaxa,
            bytemuck::cast_slice(&buf.microbial_taxa),
            buf.microbial_taxa.len() as u64,
        ),
        (
            AnnSectionTag::MicrobialKmers,
            bytemuck::cast_slice(&buf.microbial_kmers),
            buf.microbial_kmers.len() as u64,
        ),
    ];

    let hdr_size = std::mem::size_of::<AnnHeader>() as u64;
    let table_size = (AnnSectionTag::COUNT * std::mem::size_of::<AnnSectionEntry>()) as u64;
    let mut cur_off = align_up(hdr_size + table_size, SECTION_ALIGN);

    let mut entries = [AnnSectionEntry::zeroed(); AnnSectionTag::COUNT];
    for (i, &(tag, bytes, elem_count)) in section_bytes.iter().enumerate() {
        let crc32 = crc32fast::hash(bytes);
        let byte_len = bytes.len() as u64;
        entries[i] = AnnSectionEntry {
            tag: tag as u32,
            crc32,
            byte_offset: cur_off,
            byte_len,
            elem_count,
        };
        cur_off = align_up(cur_off + byte_len, SECTION_ALIGN);
    }

    let mut flags = buf.flags | FLAG_HAS_SECTION_CRC32;
    if !buf.cell_lines.is_empty() {
        flags |= FLAG_HAS_CELL_LINES;
    }
    if !buf.splice_flanks.is_empty() {
        flags |= FLAG_HAS_SPLICE_FLANKS;
    }
    if !buf.microbial_taxa.is_empty() && !buf.microbial_kmers.is_empty() {
        flags |= FLAG_HAS_MICROBIAL;
    }

    let microbial_params = (buf.microbial_k as u32) | ((buf.microbial_stride_shift as u32) << 8);

    let mut header = AnnHeader {
        magic: LANN_MAGIC,
        format_version: LANN_VERSION,
        flags,
        section_count: AnnSectionTag::COUNT as u16,
        _pad0: 0,
        num_chroms: buf.chroms.len() as u32,
        num_gnomad_snps: buf.gnomad_snps.len() as u32,
        num_redi_sites: buf.redi_sites.len() as u32,
        num_hotspots: buf.hotspots.len() as u32,
        num_fp_snps: buf.fp_snps.len() as u32,
        num_cell_lines: buf.cell_lines.len() as u32,
        num_masked_regions: buf.masked_regions.len() as u32,
        num_splice_flanks: buf.splice_flanks.len() as u32,
        gt_stride_bytes: buf.gt_stride_bytes,
        header_crc32: 0,
        num_microbial_taxa: buf.microbial_taxa.len() as u32,
        num_microbial_kmers: buf.microbial_kmers.len() as u32,
        microbial_params,
        _reserved: [0u32; 6],
    };

    let mut hasher = crc32fast::Hasher::new();
    hasher.update(bytemuck::bytes_of(&header));
    hasher.update(bytemuck::cast_slice(&entries));
    header.header_crc32 = hasher.finalize();

    let tmp_path = path.with_extension("lann.tmp");
    let file = File::create(&tmp_path).map_err(|source| LorisError::IoPath {
        path: tmp_path.clone(),
        source,
    })?;
    let mut w = BufWriter::with_capacity(256 * 1024, file);
    let zeros = [0u8; SECTION_ALIGN as usize];

    let write_res: Result<()> = (|| {
        w.write_all(bytemuck::bytes_of(&header))?;
        w.write_all(bytemuck::cast_slice(&entries))?;
        let mut pos = hdr_size + table_size;

        for (entry, &(_, bytes, _)) in entries.iter().zip(section_bytes.iter()) {
            let pad = (entry.byte_offset - pos) as usize;
            if pad > 0 {
                w.write_all(&zeros[..pad])?;
                pos += pad as u64;
            }
            w.write_all(bytes)?;
            pos += bytes.len() as u64;
        }
        let end_pad = (cur_off - pos) as usize;
        if end_pad > 0 {
            w.write_all(&zeros[..end_pad])?;
        }
        w.flush()?;
        Ok(())
    })();

    if let Err(e) = write_res {
        drop(w);
        let _ = std::fs::remove_file(&tmp_path);
        return Err(e);
    }
    drop(w);
    std::fs::rename(&tmp_path, path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    Ok(cur_off)
}

/// Zero-copy memory-mapped `.lann` v1 database.
pub struct MmapAnn {
    mmap: Mmap,
    header: AnnHeader,
    sections: [AnnSectionEntry; AnnSectionTag::COUNT + 1],
}

impl MmapAnn {
    /// Open and fully verify a `.lann` v1 file (header CRC32, section bounds, alignment padding,
    /// parallel per-section CRC32s, and cross-table bounds).
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path).map_err(|source| LorisError::IoPath {
            path: path.to_path_buf(),
            source,
        })?;
        // SAFETY: `.lann` files are immutable read-only artifacts once built; magic, version,
        // section alignment/bounds, padding bytes, and CRC32s are verified immediately below.
        #[allow(unsafe_code)]
        let mmap = unsafe { Mmap::map(&file)? };
        Self::from_mmap(mmap)
    }

    fn from_mmap(mmap: Mmap) -> Result<Self> {
        let hdr_len = std::mem::size_of::<AnnHeader>();
        if mmap.len() < hdr_len {
            return Err(LorisError::InvalidAnn("file smaller than AnnHeader".into()));
        }
        let header: AnnHeader = *bytemuck::try_from_bytes(&mmap[..hdr_len])
            .map_err(|e| LorisError::InvalidAnn(format!("header cast error: {e}")))?;

        if header.magic != LANN_MAGIC {
            return Err(LorisError::InvalidAnn(
                "invalid magic bytes (expected LORISAN1)".into(),
            ));
        }
        if header.format_version != LANN_VERSION {
            return Err(LorisError::InvalidAnn(format!(
                "unsupported .lann version {} (expected {})",
                header.format_version, LANN_VERSION
            )));
        }

        let sec_count = header.section_count as usize;
        if sec_count != AnnSectionTag::COUNT && sec_count != AnnSectionTag::LEGACY_V1_COUNT {
            return Err(LorisError::InvalidAnn(format!(
                "unexpected section count {} (expected {} or {})",
                sec_count,
                AnnSectionTag::COUNT,
                AnnSectionTag::LEGACY_V1_COUNT
            )));
        }
        let table_bytes = sec_count * std::mem::size_of::<AnnSectionEntry>();
        let hdr_and_table = hdr_len + table_bytes;
        if mmap.len() < hdr_and_table {
            return Err(LorisError::InvalidAnn("truncated section table".into()));
        }
        let table_slice: &[AnnSectionEntry] =
            bytemuck::try_cast_slice(&mmap[hdr_len..hdr_and_table])
                .map_err(|e| LorisError::InvalidAnn(format!("section table cast error: {e}")))?;

        let mut hdr_zero = header;
        hdr_zero.header_crc32 = 0;
        let mut hasher = crc32fast::Hasher::new();
        hasher.update(bytemuck::bytes_of(&hdr_zero));
        hasher.update(bytemuck::cast_slice(table_slice));
        let computed = hasher.finalize();
        if computed != header.header_crc32 {
            return Err(LorisError::InvalidAnn(format!(
                "header CRC32 mismatch (expected {:#010x}, got {:#010x})",
                header.header_crc32, computed
            )));
        }

        let min_sec_off = align_up(hdr_and_table as u64, SECTION_ALIGN);
        let file_len = mmap.len() as u64;
        let mut max_end = min_sec_off;
        let mut sections = [AnnSectionEntry::zeroed(); AnnSectionTag::COUNT + 1];
        let mut seen = [false; AnnSectionTag::COUNT + 1];

        for entry in table_slice {
            if entry.byte_offset % SECTION_ALIGN != 0 {
                return Err(LorisError::InvalidAnn(format!(
                    "section {} offset {} not {}-byte aligned",
                    entry.tag, entry.byte_offset, SECTION_ALIGN
                )));
            }
            if entry.byte_offset < min_sec_off {
                return Err(LorisError::InvalidAnn(format!(
                    "section {} overlaps header/table",
                    entry.tag
                )));
            }
            let end = entry
                .byte_offset
                .checked_add(entry.byte_len)
                .ok_or_else(|| LorisError::InvalidAnn("section length overflow".into()))?;
            if end > file_len {
                return Err(LorisError::InvalidAnn(format!(
                    "section {} extends past EOF",
                    entry.tag
                )));
            }
            let tag = AnnSectionTag::from_u32(entry.tag)
                .ok_or_else(|| LorisError::InvalidAnn(format!("unknown section tag {}", entry.tag)))?;
            if seen[tag as usize] {
                return Err(LorisError::InvalidAnn(format!(
                    "duplicate section tag {:?}",
                    tag
                )));
            }
            seen[tag as usize] = true;
            sections[tag as usize] = *entry;
            if end > max_end {
                max_end = end;
            }
        }
        if seen[1..=sec_count].iter().any(|&s| !s) {
            return Err(LorisError::InvalidAnn("missing required section".into()));
        }
        let expected_eof = align_up(max_end, SECTION_ALIGN);
        if file_len != expected_eof {
            return Err(LorisError::InvalidAnn(format!(
                "unexpected file length {} (expected {})",
                file_len, expected_eof
            )));
        }

        // Verify inter-section and trailing padding bytes are zero.
        let mut spans: Vec<(u64, u64)> = sections[1..=sec_count]
            .iter()
            .map(|e| (e.byte_offset, e.byte_offset + e.byte_len))
            .collect();
        spans.sort_unstable();
        let mut pad_pos = hdr_and_table as u64;
        for &(s, e) in &spans {
            if s < pad_pos {
                return Err(LorisError::InvalidAnn("overlapping section byte ranges".into()));
            }
            if mmap[pad_pos as usize..s as usize].iter().any(|&b| b != 0) {
                return Err(LorisError::InvalidAnn("corrupt non-zero padding byte".into()));
            }
            pad_pos = e;
        }
        if mmap[pad_pos as usize..expected_eof as usize]
            .iter()
            .any(|&b| b != 0)
        {
            return Err(LorisError::InvalidAnn("corrupt trailing padding byte".into()));
        }

        if (header.flags & FLAG_HAS_SECTION_CRC32) == 0 {
            return Err(LorisError::InvalidAnn("missing FLAG_HAS_SECTION_CRC32".into()));
        }
        let crc_err = sections[1..=sec_count].par_iter().find_map_any(|e| {
            let s = e.byte_offset as usize;
            let len = e.byte_len as usize;
            let got = crc32fast::hash(&mmap[s..s + len]);
            if got != e.crc32 {
                Some((e.tag, e.crc32, got))
            } else {
                None
            }
        });
        if let Some((tag, exp, got)) = crc_err {
            return Err(LorisError::InvalidAnn(format!(
                "section {tag} CRC32 mismatch (expected {exp:#010x}, got {got:#010x})"
            )));
        }

        let ann = Self {
            mmap,
            header,
            sections,
        };

        // Validate casts and element counts.
        let chroms = ann.try_slice_checked::<AnnChromRecord>(AnnSectionTag::Chroms)?;
        let gnomad = ann.try_slice_checked::<GnomadSnpRecord>(AnnSectionTag::GnomadSnps)?;
        let redi = ann.try_slice_checked::<RediSiteRecord>(AnnSectionTag::RediSites)?;
        let hotspots = ann.try_slice_checked::<HotspotRecord>(AnnSectionTag::Hotspots)?;
        let fp_snps = ann.try_slice_checked::<FpSnpRecord>(AnnSectionTag::FpSnps)?;
        let cell_lines = ann.try_slice_checked::<CellLineRecord>(AnnSectionTag::CellLines)?;
        let masks = ann.try_slice_checked::<MaskedRegionRecord>(AnnSectionTag::MaskedRegions)?;
        let flanks = ann.try_slice_checked::<SpliceFlankRecord>(AnnSectionTag::SpliceFlanks)?;
        let microbial_taxa = if sec_count >= AnnSectionTag::COUNT {
            ann.try_slice_checked::<MicrobialTaxonRecord>(AnnSectionTag::MicrobialTaxa)?
        } else {
            &[]
        };
        let microbial_kmers = if sec_count >= AnnSectionTag::COUNT {
            ann.try_slice_checked::<u64>(AnnSectionTag::MicrobialKmers)?
        } else {
            &[]
        };
        let gt_bytes = ann.raw_section(AnnSectionTag::CellLineGenotypes);

        if chroms.len() != header.num_chroms as usize
            || gnomad.len() != header.num_gnomad_snps as usize
            || redi.len() != header.num_redi_sites as usize
            || hotspots.len() != header.num_hotspots as usize
            || fp_snps.len() != header.num_fp_snps as usize
            || cell_lines.len() != header.num_cell_lines as usize
            || masks.len() != header.num_masked_regions as usize
            || flanks.len() != header.num_splice_flanks as usize
            || microbial_taxa.len() != header.num_microbial_taxa as usize
            || microbial_kmers.len() != header.num_microbial_kmers as usize
        {
            return Err(LorisError::InvalidAnn(
                "inconsistent section element counts vs header".into(),
            ));
        }

        let min_stride = fp_snps.len().div_ceil(4);
        if !cell_lines.is_empty() && (header.gt_stride_bytes as usize) < min_stride {
            return Err(LorisError::InvalidAnn(format!(
                "gt_stride_bytes {} < required {}",
                header.gt_stride_bytes, min_stride
            )));
        }

        let pool_len = ann.string_pool().len();
        let check_str = |s: StrRef| -> Result<()> {
            let end = (s.offset as usize)
                .checked_add(s.len as usize)
                .ok_or_else(|| LorisError::InvalidAnn("StrRef overflow".into()))?;
            if end > pool_len {
                return Err(LorisError::InvalidAnn("StrRef out of bounds".into()));
            }
            Ok(())
        };

        let check_range = |off: u32, cnt: u32, total: usize, name: &str| -> Result<()> {
            let end = (off as usize)
                .checked_add(cnt as usize)
                .ok_or_else(|| LorisError::InvalidAnn(format!("{name} range overflow")))?;
            if end > total {
                return Err(LorisError::InvalidAnn(format!("{name} range OOB")));
            }
            Ok(())
        };

        for c in chroms {
            check_str(c.name)?;
            check_str(c.canonical_name)?;
            check_range(c.gnomad_offset, c.gnomad_count, gnomad.len(), "gnomad")?;
            check_range(c.redi_offset, c.redi_count, redi.len(), "redi")?;
            check_range(c.hotspot_offset, c.hotspot_count, hotspots.len(), "hotspot")?;
            check_range(c.fp_offset, c.fp_count, fp_snps.len(), "fp_snps")?;
            check_range(c.mask_offset, c.mask_count, masks.len(), "masked_regions")?;
            check_range(c.flank_offset, c.flank_count, flanks.len(), "splice_flanks")?;
        }
        for h in hotspots {
            check_str(h.ref_seq)?;
            check_str(h.alt_seq)?;
            check_str(h.gene_name)?;
            check_str(h.label)?;
        }
        for cl in cell_lines {
            check_str(cl.model_id)?;
            check_str(cl.name)?;
            check_str(cl.patient_id)?;
            check_str(cl.lineage)?;
            check_str(cl.synonyms)?;
            let gt_end = (cl.gt_byte_offset as usize)
                .checked_add(header.gt_stride_bytes as usize)
                .ok_or_else(|| LorisError::InvalidAnn("cell_line gt offset overflow".into()))?;
            if gt_end > gt_bytes.len() {
                return Err(LorisError::InvalidAnn(
                    "cell_line gt slice exceeds CellLineGenotypes".into(),
                ));
            }
        }
        for m in masks {
            check_str(m.label)?;
        }
        for mt in microbial_taxa {
            check_str(mt.name)?;
            check_str(mt.accession)?;
        }

        Ok(ann)
    }

    fn try_slice_checked<T: Pod>(&self, tag: AnnSectionTag) -> Result<&[T]> {
        let s: &[T] = bytemuck::try_cast_slice(self.raw_section(tag))
            .map_err(|e| LorisError::InvalidAnn(format!("section {:?} cast failed: {e}", tag)))?;
        let expected = self.sections[tag as usize].elem_count;
        if (s.len() as u64) != expected {
            return Err(LorisError::InvalidAnn(format!(
                "section {:?} count {} != declared {}",
                tag,
                s.len(),
                expected
            )));
        }
        Ok(s)
    }

    #[inline]
    fn raw_section(&self, tag: AnnSectionTag) -> &[u8] {
        let e = self.sections[tag as usize];
        let s = e.byte_offset as usize;
        &self.mmap[s..s + e.byte_len as usize]
    }

    #[inline]
    fn slice<T: Pod>(&self, tag: AnnSectionTag) -> &[T] {
        bytemuck::cast_slice(self.raw_section(tag))
    }

    #[inline]
    pub fn header(&self) -> &AnnHeader {
        &self.header
    }

    #[inline]
    pub fn file_size_bytes(&self) -> usize {
        self.mmap.len()
    }

    #[inline]
    pub fn string_pool(&self) -> &[u8] {
        self.raw_section(AnnSectionTag::StringPool)
    }

    #[inline]
    pub fn get_str(&self, s: StrRef) -> &str {
        let pool = self.string_pool();
        let start = s.offset as usize;
        let end = start + (s.len as usize);
        std::str::from_utf8(&pool[start..end]).unwrap_or("")
    }

    #[inline]
    pub fn chroms(&self) -> &[AnnChromRecord] {
        self.slice(AnnSectionTag::Chroms)
    }

    #[inline]
    pub fn gnomad_snps(&self) -> &[GnomadSnpRecord] {
        self.slice(AnnSectionTag::GnomadSnps)
    }

    #[inline]
    pub fn redi_sites(&self) -> &[RediSiteRecord] {
        self.slice(AnnSectionTag::RediSites)
    }

    #[inline]
    pub fn hotspots(&self) -> &[HotspotRecord] {
        self.slice(AnnSectionTag::Hotspots)
    }

    #[inline]
    pub fn fp_snps(&self) -> &[FpSnpRecord] {
        self.slice(AnnSectionTag::FpSnps)
    }

    #[inline]
    pub fn cell_lines(&self) -> &[CellLineRecord] {
        self.slice(AnnSectionTag::CellLines)
    }

    #[inline]
    pub fn cell_line_genotypes(&self) -> &[u8] {
        self.raw_section(AnnSectionTag::CellLineGenotypes)
    }

    #[inline]
    pub fn masked_regions(&self) -> &[MaskedRegionRecord] {
        self.slice(AnnSectionTag::MaskedRegions)
    }

    #[inline]
    pub fn splice_flanks(&self) -> &[SpliceFlankRecord] {
        self.slice(AnnSectionTag::SpliceFlanks)
    }

    #[inline]
    pub fn microbial_taxa(&self) -> &[MicrobialTaxonRecord] {
        self.slice(AnnSectionTag::MicrobialTaxa)
    }

    #[inline]
    pub fn microbial_kmers(&self) -> &[u64] {
        self.slice(AnnSectionTag::MicrobialKmers)
    }

    #[inline]
    pub fn microbial_k(&self) -> usize {
        let k = (self.header.microbial_params & 0xFF) as usize;
        if k == 0 {
            25
        } else {
            k
        }
    }

    #[inline]
    pub fn microbial_stride_shift(&self) -> u32 {
        (self.header.microbial_params >> 8) & 0xFF
    }

    /// Return the packed 2-bit genotype slice for `cell_line_idx`.
    #[inline]
    pub fn cell_line_gt_slice(&self, cell_line_idx: usize) -> &[u8] {
        let cl = &self.cell_lines()[cell_line_idx];
        let off = cl.gt_byte_offset as usize;
        let stride = self.header.gt_stride_bytes as usize;
        &self.cell_line_genotypes()[off..off + stride]
    }

    /// Decode one cell line's genotype at fingerprint SNP index `fp_idx`.
    #[inline]
    pub fn cell_line_genotype(&self, cell_line_idx: usize, fp_idx: usize) -> CellLineGenotype {
        let bytes = self.cell_line_gt_slice(cell_line_idx);
        let b = bytes[fp_idx >> 2];
        let shift = (fp_idx & 3) * 2;
        CellLineGenotype::from_2bit((b >> shift) & 0x03)
    }

    #[inline]
    pub fn chrom_gnomad_snps(&self, ann_chrom_id: u32) -> &[GnomadSnpRecord] {
        let c = &self.chroms()[ann_chrom_id as usize];
        let s = c.gnomad_offset as usize;
        &self.gnomad_snps()[s..s + c.gnomad_count as usize]
    }

    #[inline]
    pub fn chrom_redi_sites(&self, ann_chrom_id: u32) -> &[RediSiteRecord] {
        let c = &self.chroms()[ann_chrom_id as usize];
        let s = c.redi_offset as usize;
        &self.redi_sites()[s..s + c.redi_count as usize]
    }

    #[inline]
    pub fn chrom_hotspots(&self, ann_chrom_id: u32) -> &[HotspotRecord] {
        let c = &self.chroms()[ann_chrom_id as usize];
        let s = c.hotspot_offset as usize;
        &self.hotspots()[s..s + c.hotspot_count as usize]
    }

    #[inline]
    pub fn chrom_fp_snps(&self, ann_chrom_id: u32) -> &[FpSnpRecord] {
        let c = &self.chroms()[ann_chrom_id as usize];
        let s = c.fp_offset as usize;
        &self.fp_snps()[s..s + c.fp_count as usize]
    }

    #[inline]
    pub fn chrom_splice_flanks(&self, ann_chrom_id: u32) -> &[SpliceFlankRecord] {
        let c = &self.chroms()[ann_chrom_id as usize];
        let s = c.flank_offset as usize;
        &self.splice_flanks()[s..s + c.flank_count as usize]
    }

    #[inline]
    pub fn chrom_masked_regions(&self, ann_chrom_id: u32) -> &[MaskedRegionRecord] {
        let c = &self.chroms()[ann_chrom_id as usize];
        let s = c.mask_offset as usize;
        &self.masked_regions()[s..s + c.mask_count as usize]
    }

    /// Binary-search for a gnomAD SNP at `(ann_chrom_id, pos, alt_base)`.
    pub fn lookup_gnomad(&self, ann_chrom_id: u32, pos: u32, alt_base: u8) -> Option<&GnomadSnpRecord> {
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
    pub fn lookup_redi(&self, ann_chrom_id: u32, pos: u32, alt_base: u8) -> Option<&RediSiteRecord> {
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
    pub fn lookup_masked_region(&self, ann_chrom_id: u32, pos: u32) -> Option<&MaskedRegionRecord> {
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

/// Verified runtime binding between a `.lann` database and a `.lidx v2` splice-graph index.
#[derive(Clone, Debug)]
pub struct LannBinding {
    /// For each `.lidx` `chrom_id`, the matching `.lann` `chrom_id` (if present).
    pub lidx_to_ann_chrom: Vec<Option<u32>>,
    /// For each `.lann` `chrom_id`, the matching `.lidx` `chrom_id` (if present).
    pub ann_to_lidx_chrom: Vec<Option<u32>>,
    /// Number of `.lann` REF bases checked against `idx.csg_seq()`.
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

    // First gene with prefix_max_end >= pos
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

/// Bind a `.lann` database to a `.lidx v2` index via canonical chromosome names and validate
/// `.lann` REF alleles directly against `idx.csg_seq()` (catching GRCh37/GRCh38 mismatches).
pub fn bind_lann_to_lidx(ann: &MmapAnn, idx: &MmapIndex) -> Result<LannBinding> {
    let mut ann_by_canon: FxHashMap<String, u32> = FxHashMap::default();
    for (aid, c) in ann.chroms().iter().enumerate() {
        let canon = ann.get_str(c.canonical_name);
        ann_by_canon.insert(canon.to_owned(), aid as u32);
    }

    let n_lidx = idx.chroms().len();
    let n_ann = ann.chroms().len();
    let mut lidx_to_ann_chrom = vec![None; n_lidx];
    let mut ann_to_lidx_chrom = vec![None; n_ann];

    for (lid, c) in idx.chroms().iter().enumerate() {
        let canon = canonical_chrom(idx.get_str(c.name));
        if let Some(&aid) = ann_by_canon.get(&canon) {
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
        let Some(lid) = ann_to_lidx_chrom[fp.chrom_id as usize] else {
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
            let Some(lid) = ann_to_lidx_chrom[rec.chrom_id as usize] else {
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

    // Fail loudly on clear reference build mismatch (e.g., GRCh37 vs GRCh38 gives ~70-75% mismatches).
    if (checked >= 20 && mismatched * 100 > checked)
        || ((5..20).contains(&checked) && mismatched * 5 > checked)
    {
        return Err(LorisError::RefMismatch(format!(
            "{mismatched}/{checked} ({:.1}%) .lann REF bases disagree with .lidx CsgSeq (check genome build, e.g. GRCh38 vs GRCh37)",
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
