//! Open-license `.lann` v1 database compiler (`loris build-db`).
//!
//! Ingests openly licensed reference inputs (gnomAD VCF/TSV, REDIportal TSV, ClinVar VCF,
//! CancerHotspots/CIViC TSV, DepMap/CCLE `Model.csv` + genotype VCF/TSV + Cellosaurus synonyms,
//! and biological monoallelic masked regions) into a single 64-byte-aligned `.lann` file.

use crate::error::{LorisError, Result};
use crate::lann::format::{
    canonical_chrom, complement_base, encode_base_2bit, pack_microbial_entry, write_lann,
    AnnChromRecord, CellLineGenotype, CellLineRecord, FpSnpRecord, GnomadSnpRecord, HotspotRecord,
    LannBuffers, MaskedRegionKind, MaskedRegionRecord, MicrobialCategory, MicrobialTaxonRecord,
    RediSiteRecord, SpliceFlankRecord, StrRef, CELLLINE_FLAG_MSI_HIGH, CELLLINE_SEX_UNKNOWN,
    CELLLINE_SEX_XX, CELLLINE_SEX_XY, FLAG_HAS_MICROBIAL, FLAG_HAS_SPLICE_FLANKS,
    FP_FLAG_3P_ENRICHED, FP_FLAG_CHRX, GNOMAD_FLAG_COMMON_BAF, GNOMAD_FLAG_POP_BALANCED,
    HOTSPOT_FLAG_CANCER_HOTSPOT, HOTSPOT_FLAG_CIVIC, HOTSPOT_FLAG_CLINVAR_PATH,
    HOTSPOT_FLAG_CUSTOM, HOTSPOT_FLAG_INDEL, HOTSPOT_FLAG_TSG_NMD_RESCUE,
};
use crate::microbial::{
    for_each_sampled_canonical_kmer, is_informative_kmer, mix64, DEFAULT_MICROBIAL_K,
    DEFAULT_MICROBIAL_STRIDE_SHIFT,
};
use flate2::read::MultiGzDecoder;
use langur_core::index::MmapIndex;
use langur_core::io::fasta::StreamingFastaReader;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

/// Configuration for `loris build-db`.
#[derive(Clone, Debug)]
pub struct BuildDbConfig {
    /// Optional `.lidx v2` index used to restrict gnomAD/REDIportal tracks to exonic CSG intervals
    /// and (when paired with `fasta_path`) extract `±20 bp` intronic splice-flank reference sequences.
    pub lidx_path: Option<PathBuf>,
    /// Optional reference genome FASTA (plain or `.fa.gz`) used with `lidx_path` to populate `.lann` `SpliceFlanks`.
    pub fasta_path: Option<PathBuf>,
    /// Optional gnomAD exonic VCF or TSV (`chrom pos ref alt af_popmax`).
    pub gnomad_path: Option<PathBuf>,
    /// Minimum popmax AF for retaining a gnomAD SNP (default `1e-4`).
    pub min_gnomad_af: f32,
    /// Minimum MAF for marking a gnomAD SNP as a common BAF/ASE site (default `0.01`).
    pub common_baf_min_af: f32,
    /// Optional REDIportal RNA editing table (TSV/gz).
    pub rediportal_path: Option<PathBuf>,
    /// Optional ClinVar pathogenic VCF or TSV.
    pub clinvar_path: Option<PathBuf>,
    /// Optional open-license hotspots TSV (`chrom pos ref alt gene label [flags]`).
    pub hotspots_path: Option<PathBuf>,
    /// Optional explicit fingerprint SNP list TSV (`chrom pos ref alt maf [3p_enriched]`).
    /// If omitted when `cell_lines_gt_path` is provided, SNP loci are extracted from the genotype file.
    pub fp_snps_path: Option<PathBuf>,
    /// Optional DepMap/CCLE metadata CSV/TSV (`ModelID,PatientID,CellLineName,OncotreeLineage,Sex,...`).
    pub cell_lines_meta_path: Option<PathBuf>,
    /// Optional Cellosaurus synonym TSV (`cell_line_name \t patient_id \t synonyms`).
    pub cellosaurus_synonyms_path: Option<PathBuf>,
    /// Optional cell-line genotype matrix (multi-sample VCF or wide TSV/CSV).
    pub cell_lines_gt_path: Option<PathBuf>,
    /// Optional custom masked regions BED/TSV (chrom, start_0based_or_1based, end, kind, label).
    pub masked_regions_path: Option<PathBuf>,
    /// Include built-in GRCh38 canonical imprinted + HLA + Ig/TCR masked regions (default `true`).
    pub include_builtin_grch38_masks: bool,
    /// Purge any fingerprint SNP that overlaps a REDIportal RNA editing site (default `true`).
    pub purge_editing_fp_snps: bool,
    /// Padding (bp) around CSG node intervals when filtering whole-genome gnomAD/REDIportal via `.lidx` (default `25`).
    pub csg_filter_pad_bp: u32,
    /// Optional microbial/viral/cross-species contamination panel manifest TSV
    /// (`Name \t Category \t Accession \t Fasta_Path`).
    pub microbial_manifest_path: Option<PathBuf>,
    /// Canonical k-mer length for microbial panel (`15..=25`, default `25`).
    pub microbial_k: u8,
    /// Log2 hash-subsampling stride for microbial panel (`0..=8`, default `3` => stride `8`).
    pub microbial_stride_shift: u8,
}

impl Default for BuildDbConfig {
    fn default() -> Self {
        Self {
            lidx_path: None,
            fasta_path: None,
            gnomad_path: None,
            min_gnomad_af: 1e-4,
            common_baf_min_af: 0.01,
            rediportal_path: None,
            clinvar_path: None,
            hotspots_path: None,
            fp_snps_path: None,
            cell_lines_meta_path: None,
            cellosaurus_synonyms_path: None,
            cell_lines_gt_path: None,
            masked_regions_path: None,
            include_builtin_grch38_masks: true,
            purge_editing_fp_snps: true,
            csg_filter_pad_bp: 25,
            microbial_manifest_path: None,
            microbial_k: DEFAULT_MICROBIAL_K,
            microbial_stride_shift: DEFAULT_MICROBIAL_STRIDE_SHIFT,
        }
    }
}

/// Build statistics returned by `build_lann_from_files`.
#[derive(Clone, Debug, Default)]
pub struct BuildDbStats {
    pub num_chroms: usize,
    pub num_gnomad_snps: usize,
    pub num_common_baf_snps: usize,
    pub num_redi_sites: usize,
    pub num_hotspots: usize,
    pub num_fp_snps: usize,
    pub num_fp_snps_purged_editing: usize,
    pub num_cell_lines: usize,
    pub num_masked_regions: usize,
    pub num_splice_flanks: usize,
    pub num_microbial_taxa: usize,
    pub num_microbial_kmers: usize,
    pub num_microbial_kmers_subtracted_human: usize,
    pub file_size_bytes: u64,
}

/// Open a plain or gzipped text file as a UTF-8 line reader (strips UTF-8 BOM on line 1).
fn open_text_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let mut f = File::open(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let is_gz = n == 2 && magic == [0x1F, 0x8B];
    drop(f);

    let f2 = File::open(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    if is_gz {
        Ok(Box::new(BufReader::with_capacity(
            256 * 1024,
            MultiGzDecoder::new(BufReader::with_capacity(256 * 1024, f2)),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(256 * 1024, f2)))
    }
}

struct StringPoolBuilder {
    bytes: Vec<u8>,
    cache: FxHashMap<String, StrRef>,
}

impl StringPoolBuilder {
    fn new() -> Self {
        Self {
            bytes: Vec::new(),
            cache: FxHashMap::default(),
        }
    }

    fn intern(&mut self, s: &str) -> StrRef {
        if let Some(&r) = self.cache.get(s) {
            return r;
        }
        let off = self.bytes.len() as u32;
        self.bytes.extend_from_slice(s.as_bytes());
        let r = StrRef {
            offset: off,
            len: s.len() as u32,
        };
        self.cache.insert(s.to_owned(), r);
        r
    }
}

struct ChromRegistry {
    /// canonical chrom -> temp id
    canon_to_id: FxHashMap<String, u32>,
    /// (raw_name, canonical_name)
    entries: Vec<(String, String)>,
}

impl ChromRegistry {
    fn new() -> Self {
        Self {
            canon_to_id: FxHashMap::default(),
            entries: Vec::new(),
        }
    }

    fn get_or_insert(&mut self, raw: &str) -> u32 {
        let canon = canonical_chrom(raw);
        if let Some(&id) = self.canon_to_id.get(&canon) {
            return id;
        }
        let id = self.entries.len() as u32;
        self.canon_to_id.insert(canon.clone(), id);
        self.entries.push((raw.trim().to_owned(), canon));
        id
    }
}

/// Merged 1-based inclusive CSG intervals per canonical chrom for filtering whole-genome VCFs.
struct CsgIntervalFilter {
    by_canon: FxHashMap<String, Vec<(u32, u32)>>,
}

impl CsgIntervalFilter {
    fn from_lidx(idx: &MmapIndex, pad_bp: u32) -> Self {
        let mut by_canon: FxHashMap<String, Vec<(u32, u32)>> = FxHashMap::default();
        let chroms = idx.chroms();
        for c in chroms {
            let canon = canonical_chrom(idx.get_str(c.name));
            let g_start = c.first_gene as usize;
            let g_end = g_start + c.num_genes as usize;
            let mut ivs: Vec<(u32, u32)> = Vec::new();
            for gid in g_start..g_end {
                for nd in idx.gene_nodes(gid as u32) {
                    if nd.len == 0 {
                        continue;
                    }
                    let s = nd.genomic_coord.saturating_sub(pad_bp).max(1);
                    let e = nd.genomic_coord.saturating_add(nd.len - 1).saturating_add(pad_bp);
                    ivs.push((s, e));
                }
            }
            if !ivs.is_empty() {
                ivs.sort_unstable();
                let mut merged = Vec::with_capacity(ivs.len());
                let mut cur = ivs[0];
                for &(s, e) in &ivs[1..] {
                    if s <= cur.1.saturating_add(1) {
                        cur.1 = cur.1.max(e);
                    } else {
                        merged.push(cur);
                        cur = (s, e);
                    }
                }
                merged.push(cur);
                by_canon.insert(canon, merged);
            }
        }
        Self { by_canon }
    }

    #[inline]
    fn contains(&self, canon_chrom: &str, pos: u32) -> bool {
        let Some(ivs) = self.by_canon.get(canon_chrom) else {
            return false;
        };
        let i = ivs.partition_point(|&(_, e)| e < pos);
        i < ivs.len() && pos >= ivs[i].0 && pos <= ivs[i].1
    }
}

#[derive(Clone, Debug)]
struct RawHotspot {
    chrom_id: u32,
    pos: u32,
    ref_seq: String,
    alt_seq: String,
    gene_name: String,
    label: String,
    flags: u32,
}

#[derive(Clone, Debug)]
struct RawMaskedRegion {
    chrom_id: u32,
    start: u32,
    end: u32,
    kind: u32,
    label: String,
}

#[derive(Clone, Debug, Default)]
struct CellLineMeta {
    model_id: String,
    name: String,
    patient_id: String,
    lineage: String,
    synonyms: String,
    flags: u32,
}

fn strip_bom(s: &str) -> &str {
    s.strip_prefix('\u{feff}').unwrap_or(s)
}

fn parse_info_float(info: &str, key: &str) -> Option<f32> {
    for part in info.split(';') {
        if let Some(val) = part.strip_prefix(key) {
            if let Some(v) = val.strip_prefix('=') {
                let first = v.split(',').next().unwrap_or(v);
                if let Ok(x) = first.parse::<f32>() {
                    if x.is_finite() {
                        return Some(x);
                    }
                }
            }
        }
    }
    None
}

fn parse_info_str<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    for part in info.split(';') {
        if let Some(val) = part.strip_prefix(key) {
            if let Some(v) = val.strip_prefix('=') {
                return Some(v);
            }
        }
    }
    None
}

fn ingest_gnomad(
    path: &Path,
    cfg: &BuildDbConfig,
    csg_filter: Option<&CsgIntervalFilter>,
    chroms: &mut ChromRegistry,
    out: &mut Vec<GnomadSnpRecord>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    while rdr.read_line(&mut line)? > 0 {
        let s = if first {
            first = false;
            strip_bom(line.trim_end_matches(&['\r', '\n'][..]))
        } else {
            line.trim_end_matches(&['\r', '\n'][..])
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        // Skip TSV header line if present
        if cols.len() >= 2 && cols[1].eq_ignore_ascii_case("pos") {
            line.clear();
            continue;
        }
        let (raw_chrom, pos_s, ref_s, alt_s, af) = if cols.len() >= 8 {
            // Standard VCF format: CHROM POS ID REF ALT QUAL FILTER INFO
            let filter = cols[6];
            if filter != "." && filter != "PASS" {
                line.clear();
                continue;
            }
            let info = cols[7];
            let af = parse_info_float(info, "AF_popmax")
                .or_else(|| parse_info_float(info, "AF_grpmax"))
                .or_else(|| parse_info_float(info, "AF"))
                .unwrap_or(0.0);
            (cols[0], cols[1], cols[3], cols[4], af)
        } else if cols.len() >= 5 {
            // Lightweight TSV: chrom pos ref alt af_popmax
            let af = cols[4].parse::<f32>().unwrap_or(0.0);
            (cols[0], cols[1], cols[2], cols[3], af)
        } else {
            line.clear();
            continue;
        };

        if !af.is_finite() || af < cfg.min_gnomad_af {
            line.clear();
            continue;
        }
        let Ok(pos) = pos_s.parse::<u32>() else {
            line.clear();
            continue;
        };
        let canon = canonical_chrom(raw_chrom);
        if let Some(f) = csg_filter {
            if !f.contains(&canon, pos) {
                line.clear();
                continue;
            }
        }
        if ref_s.len() != 1 {
            line.clear();
            continue;
        }
        let Some(ref_2b) = encode_base_2bit(ref_s.as_bytes()[0]) else {
            line.clear();
            continue;
        };
        // Support comma-separated ALT in VCF by taking single-base ACGT alts
        for alt in alt_s.split(',') {
            if alt.len() != 1 {
                continue;
            }
            let Some(alt_2b) = encode_base_2bit(alt.as_bytes()[0]) else {
                continue;
            };
            if alt_2b == ref_2b {
                continue;
            }
            let mut flags = 0u32;
            if af >= cfg.common_baf_min_af && af <= (1.0 - cfg.common_baf_min_af) {
                flags |= GNOMAD_FLAG_COMMON_BAF;
            }
            if (0.05..=0.95).contains(&af) {
                flags |= GNOMAD_FLAG_POP_BALANCED;
            }
            let cid = chroms.get_or_insert(raw_chrom);
            out.push(GnomadSnpRecord::new(cid, pos, af, ref_2b, alt_2b, flags));
        }
        line.clear();
    }
    Ok(())
}

fn ingest_rediportal(
    path: &Path,
    csg_filter: Option<&CsgIntervalFilter>,
    chroms: &mut ChromRegistry,
    out: &mut Vec<RediSiteRecord>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    while rdr.read_line(&mut line)? > 0 {
        let s = if first {
            first = false;
            strip_bom(line.trim_end_matches(&['\r', '\n'][..]))
        } else {
            line.trim_end_matches(&['\r', '\n'][..])
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 4
            || cols[0].eq_ignore_ascii_case("Region")
            || cols[0].eq_ignore_ascii_case("chrom")
        {
            line.clear();
            continue;
        }
        let Ok(pos) = cols[1].parse::<u32>() else {
            line.clear();
            continue;
        };
        let canon = canonical_chrom(cols[0]);
        if let Some(f) = csg_filter {
            if !f.contains(&canon, pos) {
                line.clear();
                continue;
            }
        }
        if cols[2].len() != 1 || cols[3].len() != 1 {
            line.clear();
            continue;
        }
        let (Some(ref_2b), Some(alt_2b)) = (
            encode_base_2bit(cols[2].as_bytes()[0]),
            encode_base_2bit(cols[3].as_bytes()[0]),
        ) else {
            line.clear();
            continue;
        };
        let strand_code = match cols.get(4).copied().unwrap_or("") {
            "+" => RediSiteRecord::STRAND_POS,
            "-" => RediSiteRecord::STRAND_NEG,
            _ => RediSiteRecord::STRAND_UNKNOWN,
        };
        let is_alu = cols.iter().skip(5).any(|c| {
            c.eq_ignore_ascii_case("ALU")
                || c.eq_ignore_ascii_case("true")
                || c.starts_with("Alu")
        });
        let cid = chroms.get_or_insert(cols[0]);
        out.push(RediSiteRecord::new(
            cid,
            pos,
            ref_2b,
            alt_2b,
            strand_code,
            is_alu,
        ));
        line.clear();
    }
    Ok(())
}

fn ingest_clinvar(
    path: &Path,
    chroms: &mut ChromRegistry,
    out: &mut Vec<RawHotspot>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    while rdr.read_line(&mut line)? > 0 {
        let s = if first {
            first = false;
            strip_bom(line.trim_end_matches(&['\r', '\n'][..]))
        } else {
            line.trim_end_matches(&['\r', '\n'][..])
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 8 {
            line.clear();
            continue;
        }
        let Ok(pos) = cols[1].parse::<u32>() else {
            line.clear();
            continue;
        };
        let info = cols[7];
        let clnsig = parse_info_str(info, "CLNSIG").unwrap_or("");
        let onc = parse_info_str(info, "ONC").unwrap_or("");
        let is_path = clnsig.contains("Pathogenic") || clnsig.contains("Likely_pathogenic");
        let is_onc = onc.contains("Oncogenic") || onc.contains("Likely_oncogenic");
        if !is_path && !is_onc {
            line.clear();
            continue;
        }
        let gene = parse_info_str(info, "GENEINFO")
            .and_then(|g| g.split(':').next())
            .unwrap_or(".")
            .to_owned();
        let ref_seq = cols[3].to_ascii_uppercase();
        let alt_seq = cols[4].split(',').next().unwrap_or("").to_ascii_uppercase();
        if ref_seq.is_empty() || alt_seq.is_empty() || alt_seq == "." {
            line.clear();
            continue;
        }
        let mut flags = 0u32;
        if is_path {
            flags |= HOTSPOT_FLAG_CLINVAR_PATH;
        }
        if is_onc {
            flags |= HOTSPOT_FLAG_CANCER_HOTSPOT;
        }
        if ref_seq.len() != alt_seq.len() {
            flags |= HOTSPOT_FLAG_INDEL;
        }
        let label = if is_onc && !is_path {
            onc.to_owned()
        } else {
            clnsig.to_owned()
        };
        let cid = chroms.get_or_insert(cols[0]);
        out.push(RawHotspot {
            chrom_id: cid,
            pos,
            ref_seq,
            alt_seq,
            gene_name: gene,
            label,
            flags,
        });
        line.clear();
    }
    Ok(())
}

fn ingest_hotspots_tsv(
    path: &Path,
    chroms: &mut ChromRegistry,
    out: &mut Vec<RawHotspot>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    while rdr.read_line(&mut line)? > 0 {
        let s = if first {
            first = false;
            strip_bom(line.trim_end_matches(&['\r', '\n'][..]))
        } else {
            line.trim_end_matches(&['\r', '\n'][..])
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 4 || cols[1].eq_ignore_ascii_case("pos") {
            line.clear();
            continue;
        }
        let Ok(pos) = cols[1].parse::<u32>() else {
            line.clear();
            continue;
        };
        let ref_seq = cols[2].to_ascii_uppercase();
        let alt_seq = cols[3].to_ascii_uppercase();
        let gene_name = cols.get(4).copied().unwrap_or(".").to_owned();
        let label = cols.get(5).copied().unwrap_or("Hotspot").to_owned();
        let tag_str = cols.get(6).copied().unwrap_or("");
        let mut flags = HOTSPOT_FLAG_CANCER_HOTSPOT;
        if ref_seq.len() != alt_seq.len() {
            flags |= HOTSPOT_FLAG_INDEL;
        }
        for tok in tag_str.split(&[',', ';', '|'][..]) {
            match tok.trim().to_ascii_lowercase().as_str() {
                "clinvar" => flags |= HOTSPOT_FLAG_CLINVAR_PATH,
                "civic" => flags |= HOTSPOT_FLAG_CIVIC,
                "tsg" | "nmd_rescue" | "tsg_nmd" => flags |= HOTSPOT_FLAG_TSG_NMD_RESCUE,
                "custom" => flags |= HOTSPOT_FLAG_CUSTOM,
                _ => {}
            }
        }
        let cid = chroms.get_or_insert(cols[0]);
        out.push(RawHotspot {
            chrom_id: cid,
            pos,
            ref_seq,
            alt_seq,
            gene_name,
            label,
            flags,
        });
        line.clear();
    }
    Ok(())
}

/// Split a CSV line respecting double-quoted fields (for DepMap `Model.csv`).
fn split_csv_line(line: &str) -> Vec<String> {
    let mut fields = Vec::new();
    let mut cur = String::new();
    let mut in_quotes = false;
    let mut chars = line.chars().peekable();
    while let Some(ch) = chars.next() {
        match ch {
            '"' => {
                if in_quotes && chars.peek() == Some(&'"') {
                    cur.push('"');
                    chars.next();
                } else {
                    in_quotes = !in_quotes;
                }
            }
            ',' if !in_quotes => {
                fields.push(std::mem::take(&mut cur));
            }
            _ => cur.push(ch),
        }
    }
    fields.push(cur);
    fields
}

fn ingest_depmap_meta(path: &Path) -> Result<FxHashMap<String, CellLineMeta>> {
    let mut rdr = open_text_reader(path)?;
    let mut header_line = String::new();
    if rdr.read_line(&mut header_line)? == 0 {
        return Ok(FxHashMap::default());
    }
    let header_trimmed = strip_bom(header_line.trim_end_matches(&['\r', '\n'][..]));
    let is_tsv = header_trimmed.contains('\t');
    let headers: Vec<String> = if is_tsv {
        header_trimmed.split('\t').map(|s| s.trim().to_owned()).collect()
    } else {
        split_csv_line(header_trimmed)
    };

    let find_col = |names: &[&str]| -> Option<usize> {
        headers.iter().position(|h| {
            names
                .iter()
                .any(|n| h.eq_ignore_ascii_case(n))
        })
    };

    let idx_model = find_col(&["ModelID", "DepMap_ID", "model_id", "sample_id"]).unwrap_or(0);
    let idx_name = find_col(&[
        "CellLineName",
        "StrippedCellLineName",
        "cell_line_name",
        "name",
    ]);
    let idx_patient = find_col(&["PatientID", "patient_id", "donor_id"]);
    let idx_lineage = find_col(&["OncotreeLineage", "lineage", "primary_disease"]);
    let idx_sex = find_col(&["Sex", "sex"]);
    let idx_msi = find_col(&["MSIStatus", "msi_status", "MSI"]);
    let idx_syn = find_col(&["Synonyms", "synonyms"]);

    let mut map = FxHashMap::default();
    let mut line = String::new();
    while rdr.read_line(&mut line)? > 0 {
        let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() {
            line.clear();
            continue;
        }
        let cols: Vec<String> = if is_tsv {
            trimmed.split('\t').map(|s| s.trim().to_owned()).collect()
        } else {
            split_csv_line(trimmed)
        };
        let Some(model_id) = cols.get(idx_model).filter(|s| !s.is_empty()) else {
            line.clear();
            continue;
        };
        let name = idx_name
            .and_then(|i| cols.get(i))
            .filter(|s| !s.is_empty())
            .cloned()
            .unwrap_or_else(|| model_id.clone());
        let patient_id = idx_patient
            .and_then(|i| cols.get(i))
            .filter(|s| !s.is_empty())
            .cloned()
            .unwrap_or_else(|| model_id.clone());
        let lineage = idx_lineage
            .and_then(|i| cols.get(i))
            .cloned()
            .unwrap_or_default();
        let synonyms = idx_syn
            .and_then(|i| cols.get(i))
            .cloned()
            .unwrap_or_default();
        let mut flags = match idx_sex
            .and_then(|i| cols.get(i))
            .map(|s| s.trim().to_ascii_lowercase())
            .as_deref()
        {
            Some("female" | "f" | "xx") => CELLLINE_SEX_XX,
            Some("male" | "m" | "xy") => CELLLINE_SEX_XY,
            _ => CELLLINE_SEX_UNKNOWN,
        };
        if let Some(msi) = idx_msi.and_then(|i| cols.get(i)) {
            if msi.eq_ignore_ascii_case("MSI-H")
                || msi.eq_ignore_ascii_case("MSI")
                || msi.eq_ignore_ascii_case("high")
                || msi.eq_ignore_ascii_case("true")
            {
                flags |= CELLLINE_FLAG_MSI_HIGH;
            }
        }
        let meta = CellLineMeta {
            model_id: model_id.clone(),
            name: name.clone(),
            patient_id,
            lineage,
            synonyms,
            flags,
        };
        map.insert(model_id.clone(), meta.clone());
        if name != *model_id {
            map.entry(name).or_insert(meta);
        }
        line.clear();
    }
    Ok(map)
}

fn apply_cellosaurus_synonyms(
    path: &Path,
    meta_map: &mut FxHashMap<String, CellLineMeta>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    while rdr.read_line(&mut line)? > 0 {
        let s = if first {
            first = false;
            strip_bom(line.trim_end_matches(&['\r', '\n'][..]))
        } else {
            line.trim_end_matches(&['\r', '\n'][..])
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 3 || cols[0].eq_ignore_ascii_case("cell_line_name") {
            line.clear();
            continue;
        }
        let key = cols[0].trim();
        let patient_cluster = cols[1].trim();
        let syns = cols[2].trim();
        for m in meta_map.values_mut() {
            if m.name.eq_ignore_ascii_case(key) || m.model_id.eq_ignore_ascii_case(key) {
                if !patient_cluster.is_empty() {
                    m.patient_id = patient_cluster.to_owned();
                }
                if !syns.is_empty() {
                    if m.synonyms.is_empty() {
                        m.synonyms = syns.to_owned();
                    } else {
                        m.synonyms.push(';');
                        m.synonyms.push_str(syns);
                    }
                }
            }
        }
        line.clear();
    }
    Ok(())
}

fn parse_gt_token(tok: &str) -> CellLineGenotype {
    let gt = tok.split(':').next().unwrap_or(tok).trim();
    match gt {
        "0" | "0/0" | "0|0" => CellLineGenotype::HomRef,
        "1" | "0/1" | "1/0" | "0|1" | "1|0" => CellLineGenotype::Het,
        "2" | "1/1" | "1|1" => CellLineGenotype::HomAlt,
        _ => CellLineGenotype::Missing,
    }
}

fn ingest_fp_snps_tsv(
    path: &Path,
    chroms: &mut ChromRegistry,
    out: &mut Vec<FpSnpRecord>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    while rdr.read_line(&mut line)? > 0 {
        let s = if first {
            first = false;
            strip_bom(line.trim_end_matches(&['\r', '\n'][..]))
        } else {
            line.trim_end_matches(&['\r', '\n'][..])
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 4 || cols[1].eq_ignore_ascii_case("pos") {
            line.clear();
            continue;
        }
        let Ok(pos) = cols[1].parse::<u32>() else {
            line.clear();
            continue;
        };
        if cols[2].len() != 1 || cols[3].len() != 1 {
            line.clear();
            continue;
        }
        let (Some(ref_2b), Some(alt_2b)) = (
            encode_base_2bit(cols[2].as_bytes()[0]),
            encode_base_2bit(cols[3].as_bytes()[0]),
        ) else {
            line.clear();
            continue;
        };
        let maf = cols
            .get(4)
            .and_then(|v| v.parse::<f32>().ok())
            .filter(|v| v.is_finite())
            .unwrap_or(0.35);
        let canon = canonical_chrom(cols[0]);
        let mut flags = 0u32;
        if canon == "X" {
            flags |= FP_FLAG_CHRX;
        }
        if cols.get(5).is_some_and(|v| v.eq_ignore_ascii_case("true") || *v == "1") {
            flags |= FP_FLAG_3P_ENRICHED;
        }
        let cid = chroms.get_or_insert(cols[0]);
        out.push(FpSnpRecord::new(cid, pos, maf, ref_2b, alt_2b, flags));
        line.clear();
    }
    Ok(())
}

/// Ingest cell-line genotypes from a multi-sample VCF or wide TSV/CSV matrix.
/// Returns `(sample_ids, per_sample_gts_aligned_to_fp_snps)`.
fn ingest_cell_line_genotypes(
    path: &Path,
    chroms: &mut ChromRegistry,
    fp_snps: &mut Vec<FpSnpRecord>,
    fp_locked: bool,
) -> Result<(Vec<String>, Vec<Vec<CellLineGenotype>>)> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    let mut sample_ids: Vec<String> = Vec::new();
    let mut is_vcf = false;
    let mut is_csv = false;

    // Build lookup if fp_snps was explicitly pre-supplied
    let mut fp_index: FxHashMap<(u32, u32, u8, u8), usize> = FxHashMap::default();
    if fp_locked {
        for (i, s) in fp_snps.iter().enumerate() {
            fp_index.insert((s.chrom_id, s.pos, s.ref_base(), s.alt_base()), i);
        }
    }

    let mut per_sample_gts: Vec<Vec<CellLineGenotype>> = Vec::new();

    while rdr.read_line(&mut line)? > 0 {
        let s = if first {
            first = false;
            strip_bom(line.trim_end_matches(&['\r', '\n'][..]))
        } else {
            line.trim_end_matches(&['\r', '\n'][..])
        };
        if s.is_empty() || s.starts_with("##") {
            line.clear();
            continue;
        }
        if sample_ids.is_empty() {
            if s.starts_with("#CHROM") {
                is_vcf = true;
                let cols: Vec<&str> = s.split('\t').collect();
                if cols.len() < 10 {
                    return Err(LorisError::Parse(
                        "cell-line genotype VCF has no sample columns".into(),
                    ));
                }
                sample_ids = cols[9..].iter().map(|c| c.trim().to_owned()).collect();
            } else {
                is_csv = !s.contains('\t') && s.contains(',');
                let cols: Vec<String> = if is_csv {
                    split_csv_line(s)
                } else {
                    s.split('\t').map(|c| c.trim().to_owned()).collect()
                };
                if cols.len() < 5 {
                    return Err(LorisError::Parse(
                        "cell-line genotype matrix requires chrom,pos,ref,alt,<samples...>".into(),
                    ));
                }
                sample_ids = cols[4..].to_vec();
            }
            let init_len = if fp_locked { fp_snps.len() } else { 0 };
            per_sample_gts = vec![vec![CellLineGenotype::Missing; init_len]; sample_ids.len()];
            line.clear();
            continue;
        }

        let owned_cols: Vec<String>;
        let cols_ref: Vec<&str>;
        let (raw_chrom, pos_s, ref_s, alt_s, gt_start) = if is_vcf {
            cols_ref = s.split('\t').collect();
            if cols_ref.len() < 9 + sample_ids.len() {
                line.clear();
                continue;
            }
            (cols_ref[0], cols_ref[1], cols_ref[3], cols_ref[4], 9usize)
        } else if is_csv {
            owned_cols = split_csv_line(s);
            if owned_cols.len() < 4 + sample_ids.len() {
                line.clear();
                continue;
            }
            cols_ref = owned_cols.iter().map(String::as_str).collect();
            (cols_ref[0], cols_ref[1], cols_ref[2], cols_ref[3], 4usize)
        } else {
            cols_ref = s.split('\t').collect();
            if cols_ref.len() < 4 + sample_ids.len() {
                line.clear();
                continue;
            }
            (cols_ref[0], cols_ref[1], cols_ref[2], cols_ref[3], 4usize)
        };

        let Ok(pos) = pos_s.parse::<u32>() else {
            line.clear();
            continue;
        };
        if ref_s.len() != 1 || alt_s.len() != 1 {
            line.clear();
            continue;
        }
        let (Some(ref_2b), Some(alt_2b)) = (
            encode_base_2bit(ref_s.as_bytes()[0]),
            encode_base_2bit(alt_s.as_bytes()[0]),
        ) else {
            line.clear();
            continue;
        };
        let cid = chroms.get_or_insert(raw_chrom);
        let ref_b = ref_s.as_bytes()[0].to_ascii_uppercase();
        let alt_b = alt_s.as_bytes()[0].to_ascii_uppercase();

        let snp_idx = if fp_locked {
            let Some(&idx) = fp_index.get(&(cid, pos, ref_b, alt_b)) else {
                line.clear();
                continue;
            };
            idx
        } else {
            // Compute empirical MAF across called cell lines
            let mut alt_alleles = 0u32;
            let mut tot_alleles = 0u32;
            for tok in &cols_ref[gt_start..gt_start + sample_ids.len()] {
                match parse_gt_token(tok) {
                    CellLineGenotype::HomRef => tot_alleles += 2,
                    CellLineGenotype::Het => {
                        alt_alleles += 1;
                        tot_alleles += 2;
                    }
                    CellLineGenotype::HomAlt => {
                        alt_alleles += 2;
                        tot_alleles += 2;
                    }
                    CellLineGenotype::Missing => {}
                }
            }
            let af = if tot_alleles > 0 {
                (alt_alleles as f32) / (tot_alleles as f32)
            } else {
                0.5
            };
            let maf = af.min(1.0 - af);
            let mut flags = 0u32;
            if canonical_chrom(raw_chrom) == "X" {
                flags |= FP_FLAG_CHRX;
            }
            let idx = fp_snps.len();
            fp_snps.push(FpSnpRecord::new(cid, pos, maf, ref_2b, alt_2b, flags));
            for v in &mut per_sample_gts {
                v.push(CellLineGenotype::Missing);
            }
            idx
        };

        for (si, tok) in cols_ref[gt_start..gt_start + sample_ids.len()]
            .iter()
            .enumerate()
        {
            per_sample_gts[si][snp_idx] = parse_gt_token(tok);
        }
        line.clear();
    }

    Ok((sample_ids, per_sample_gts))
}

fn builtin_grch38_masked_regions(chroms: &mut ChromRegistry) -> Vec<RawMaskedRegion> {
    // Canonical GRCh38 biological monoallelic / highly polymorphic regions for CNV/cnLOH & ASE masking.
    const REGIONS: &[(&str, u32, u32, MaskedRegionKind, &str)] = &[
        ("chr2", 88_857_361, 90_235_368, MaskedRegionKind::IgTcr, "IGK"),
        ("chr6", 28_510_120, 33_480_577, MaskedRegionKind::Hla, "HLA_6p21"),
        ("chr6", 143_900_000, 144_200_000, MaskedRegionKind::Imprinted, "PLAGL1_6q24"),
        ("chr7", 38_240_024, 38_368_055, MaskedRegionKind::IgTcr, "TRG"),
        ("chr7", 130_400_000, 130_700_000, MaskedRegionKind::Imprinted, "MEST_7q32"),
        ("chr7", 142_299_011, 142_813_287, MaskedRegionKind::IgTcr, "TRB"),
        ("chr11", 1_900_000, 3_000_000, MaskedRegionKind::Imprinted, "H19_IGF2_KCNQ1_11p15"),
        ("chr14", 21_621_904, 22_552_132, MaskedRegionKind::IgTcr, "TRA_TRD"),
        ("chr14", 100_600_000, 101_200_000, MaskedRegionKind::Imprinted, "DLK1_MEG3_14q32"),
        ("chr14", 105_586_437, 106_879_844, MaskedRegionKind::IgTcr, "IGH"),
        ("chr15", 23_500_000, 25_800_000, MaskedRegionKind::Imprinted, "SNRPN_UBE3A_15q11_13"),
        ("chr20", 58_800_000, 59_000_000, MaskedRegionKind::Imprinted, "GNAS_20q13"),
        ("chr22", 22_026_076, 22_922_913, MaskedRegionKind::IgTcr, "IGL"),
    ];
    REGIONS
        .iter()
        .map(|&(ch, s, e, kind, lbl)| RawMaskedRegion {
            chrom_id: chroms.get_or_insert(ch),
            start: s,
            end: e,
            kind: kind as u32,
            label: lbl.to_owned(),
        })
        .collect()
}

fn ingest_masked_regions(
    path: &Path,
    chroms: &mut ChromRegistry,
    out: &mut Vec<RawMaskedRegion>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    while rdr.read_line(&mut line)? > 0 {
        let s = if first {
            first = false;
            strip_bom(line.trim_end_matches(&['\r', '\n'][..]))
        } else {
            line.trim_end_matches(&['\r', '\n'][..])
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 3 || cols[1].eq_ignore_ascii_case("start") {
            line.clear();
            continue;
        }
        let (Ok(start), Ok(end)) = (cols[1].parse::<u32>(), cols[2].parse::<u32>()) else {
            line.clear();
            continue;
        };
        let label = cols.get(3).copied().unwrap_or("Masked").to_owned();
        let kind = match cols
            .get(4)
            .or_else(|| cols.get(3))
            .copied()
            .unwrap_or("")
            .to_ascii_lowercase()
            .as_str()
        {
            s if s.contains("imprint") => MaskedRegionKind::Imprinted as u32,
            s if s.contains("hla") || s.contains("mhc") => MaskedRegionKind::Hla as u32,
            s if s.contains("ig") || s.contains("tcr") => MaskedRegionKind::IgTcr as u32,
            s if s.contains("chrx") => MaskedRegionKind::ChrXClonal as u32,
            _ => MaskedRegionKind::LowMappability as u32,
        };
        out.push(RawMaskedRegion {
            chrom_id: chroms.get_or_insert(cols[0]),
            start: start.max(1),
            end,
            kind,
            label,
        });
        line.clear();
    }
    Ok(())
}

/// Extract `±20 bp` intronic splice-flank reference sequences for all multi-exon splice junctions
/// in `idx` using a single streaming pass over `fasta_path` (plain or `.fa.gz`).
fn extract_splice_flanks_from_lidx_fasta(
    idx: &MmapIndex,
    fasta_path: &Path,
    chroms: &mut ChromRegistry,
) -> Result<Vec<SpliceFlankRecord>> {
    // Map canonical chromosome name -> list of `(intron_pos_1based, is_pos_strand, is_donor)`
    type FlankQuery = (u32, bool, bool);
    let mut by_canon: FxHashMap<String, Vec<FlankQuery>> = FxHashMap::default();
    let mut canon_raw_name: FxHashMap<String, String> = FxHashMap::default();

    let lchroms = idx.chroms();
    for (gid, g) in idx.genes().iter().enumerate() {
        let nodes = idx.gene_nodes(gid as u32);
        if nodes.len() < 2 {
            continue;
        }
        let edges = idx.gene_anno_junctions(gid as u32);
        if edges.is_empty() {
            continue;
        }
        let raw_cname = idx.get_str(lchroms[g.chrom_id as usize].name);
        let canon = canonical_chrom(raw_cname);
        canon_raw_name
            .entry(canon.clone())
            .or_insert_with(|| raw_cname.to_owned());
        let is_pos = g.is_pos_strand();
        let list = by_canon.entry(canon).or_default();

        for e in edges {
            let s_nd = &nodes[e.src_node as usize];
            let d_nd = &nodes[e.dst_node as usize];
            if s_nd.len == 0 || d_nd.len == 0 {
                continue;
            }
            if is_pos {
                let donor_exon_end = s_nd.genomic_coord + s_nd.len - 1;
                let acc_exon_start = d_nd.genomic_coord;
                if acc_exon_start <= donor_exon_end + 20 {
                    continue;
                }
                list.push((donor_exon_end + 1, true, true));
                list.push((acc_exon_start - 1, true, false));
            } else {
                let donor_exon_end = s_nd.genomic_coord; // lowest genomic base of 5' exon on - strand
                let acc_exon_start = d_nd.genomic_coord + d_nd.len - 1; // highest genomic base of 3' exon on - strand
                if donor_exon_end <= acc_exon_start + 20 {
                    continue;
                }
                list.push((donor_exon_end - 1, false, true));
                list.push((acc_exon_start + 1, false, false));
            }
        }
    }

    for list in by_canon.values_mut() {
        list.sort_unstable();
        list.dedup();
    }

    let mut out: Vec<SpliceFlankRecord> = Vec::new();
    let mut rdr = StreamingFastaReader::open(fasta_path)?;
    let mut flank_buf = [0u8; 20];

    while let Some(rec) = rdr.next_record()? {
        let hdr_str = std::str::from_utf8(rec.id).unwrap_or("");
        let cname_tok = hdr_str.split_whitespace().next().unwrap_or(hdr_str);
        let canon = canonical_chrom(cname_tok);
        let Some(queries) = by_canon.get(&canon) else {
            continue;
        };
        let raw_name = canon_raw_name
            .get(&canon)
            .map(String::as_str)
            .unwrap_or(cname_tok);
        let ann_cid = chroms.get_or_insert(raw_name);
        let seq = rec.seq;
        let slen = seq.len();

        for &(intron_pos, is_pos, is_donor) in queries {
            if intron_pos == 0 || (intron_pos as usize) > slen {
                continue;
            }
            let p0 = (intron_pos - 1) as usize;
            // Outward direction in genomic coordinates:
            // - + strand donor  -> increasing genomic (+0..+19), sense = genomic
            // - + strand accept -> decreasing genomic (-0..-19), sense = genomic
            // - - strand donor  -> decreasing genomic (-0..-19), sense = complement(genomic)
            // - - strand accept -> increasing genomic (+0..+19), sense = complement(genomic)
            let step_forward = is_pos == is_donor;
            let mut n = 0usize;
            for (d, slot) in flank_buf.iter_mut().enumerate() {
                let gi = if step_forward {
                    let i = p0 + d;
                    if i >= slen {
                        break;
                    }
                    i
                } else {
                    if d > p0 {
                        break;
                    }
                    p0 - d
                };
                let gb = seq[gi].to_ascii_uppercase();
                *slot = if is_pos { gb } else { complement_base(gb) };
                n += 1;
            }
            if let Some(sf) = SpliceFlankRecord::new(ann_cid, intron_pos, is_pos, is_donor, &flank_buf[..n])
            {
                out.push(sf);
            }
        }
    }

    Ok(out)
}

/// Build a `.lann` v1 binary annotation & cell-line fingerprint database from open-license inputs.
pub fn build_lann_from_files(out_path: &Path, cfg: &BuildDbConfig) -> Result<BuildDbStats> {
    let idx_opt = if let Some(ref lp) = cfg.lidx_path {
        Some(MmapIndex::open_no_decoys(lp)?)
    } else {
        None
    };
    let csg_filter = idx_opt
        .as_ref()
        .map(|idx| CsgIntervalFilter::from_lidx(idx, cfg.csg_filter_pad_bp));

    let mut chroms = ChromRegistry::new();
    let mut gnomad_snps: Vec<GnomadSnpRecord> = Vec::new();
    let mut redi_sites: Vec<RediSiteRecord> = Vec::new();
    let mut raw_hotspots: Vec<RawHotspot> = Vec::new();
    let mut fp_snps: Vec<FpSnpRecord> = Vec::new();
    let mut raw_masks: Vec<RawMaskedRegion> = Vec::new();

    if let Some(ref p) = cfg.gnomad_path {
        ingest_gnomad(p, cfg, csg_filter.as_ref(), &mut chroms, &mut gnomad_snps)?;
    }
    if let Some(ref p) = cfg.rediportal_path {
        ingest_rediportal(p, csg_filter.as_ref(), &mut chroms, &mut redi_sites)?;
    }
    if let Some(ref p) = cfg.clinvar_path {
        ingest_clinvar(p, &mut chroms, &mut raw_hotspots)?;
    }
    if let Some(ref p) = cfg.hotspots_path {
        ingest_hotspots_tsv(p, &mut chroms, &mut raw_hotspots)?;
    }

    let fp_locked = if let Some(ref p) = cfg.fp_snps_path {
        ingest_fp_snps_tsv(p, &mut chroms, &mut fp_snps)?;
        true
    } else {
        false
    };

    let mut meta_map = if let Some(ref p) = cfg.cell_lines_meta_path {
        ingest_depmap_meta(p)?
    } else {
        FxHashMap::default()
    };
    if let Some(ref p) = cfg.cellosaurus_synonyms_path {
        apply_cellosaurus_synonyms(p, &mut meta_map)?;
    }

    let (sample_ids, mut per_sample_gts) = if let Some(ref p) = cfg.cell_lines_gt_path {
        ingest_cell_line_genotypes(p, &mut chroms, &mut fp_snps, fp_locked)?
    } else {
        (Vec::new(), Vec::new())
    };

    let mut splice_flanks: Vec<SpliceFlankRecord> = match (idx_opt.as_ref(), cfg.fasta_path.as_ref()) {
        (Some(idx), Some(fp)) => extract_splice_flanks_from_lidx_fasta(idx, fp, &mut chroms)?,
        _ => Vec::new(),
    };

    if cfg.include_builtin_grch38_masks {
        raw_masks.extend(builtin_grch38_masked_regions(&mut chroms));
    }
    if let Some(ref p) = cfg.masked_regions_path {
        ingest_masked_regions(p, &mut chroms, &mut raw_masks)?;
    }

    // Purge any fingerprint SNPs colliding with REDIportal RNA editing sites (audit guardrail).
    let mut purged_editing = 0usize;
    if cfg.purge_editing_fp_snps && !redi_sites.is_empty() && !fp_snps.is_empty() {
        let redi_set: FxHashSet<(u32, u32)> =
            redi_sites.iter().map(|r| (r.chrom_id, r.pos)).collect();
        let mut keep_indices = Vec::with_capacity(fp_snps.len());
        for (i, s) in fp_snps.iter().enumerate() {
            if redi_set.contains(&(s.chrom_id, s.pos)) {
                purged_editing += 1;
            } else {
                keep_indices.push(i);
            }
        }
        if purged_editing > 0 {
            fp_snps = keep_indices.iter().map(|&i| fp_snps[i]).collect();
            for gts in &mut per_sample_gts {
                *gts = keep_indices.iter().map(|&i| gts[i]).collect();
            }
        }
    }

    // Canonical chromosome ordering (lexicographic by canonical_name for deterministic builds).
    let mut chrom_order: Vec<usize> = (0..chroms.entries.len()).collect();
    chrom_order.sort_by(|&a, &b| chroms.entries[a].1.cmp(&chroms.entries[b].1));
    let mut old_to_new_chrom = vec![0u32; chroms.entries.len()];
    for (new_id, &old_id) in chrom_order.iter().enumerate() {
        old_to_new_chrom[old_id] = new_id as u32;
    }

    for r in &mut gnomad_snps {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }
    for r in &mut redi_sites {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }
    for r in &mut raw_hotspots {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }
    for r in &mut fp_snps {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }
    for r in &mut raw_masks {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }
    for r in &mut splice_flanks {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }

    // Sort and deduplicate tracks deterministically.
    gnomad_snps.sort_unstable_by_key(|r| (r.chrom_id, r.pos, r.alleles_flags & 0x0F));
    gnomad_snps.dedup_by(|a, b| {
        a.chrom_id == b.chrom_id && a.pos == b.pos && (a.alleles_flags & 0x0F) == (b.alleles_flags & 0x0F)
    });

    redi_sites.sort_unstable_by_key(|r| (r.chrom_id, r.pos, r.edit_flags & 0x0F));
    redi_sites.dedup_by(|a, b| {
        a.chrom_id == b.chrom_id && a.pos == b.pos && (a.edit_flags & 0x0F) == (b.edit_flags & 0x0F)
    });

    raw_hotspots.sort_by(|a, b| {
        (a.chrom_id, a.pos, &a.ref_seq, &a.alt_seq).cmp(&(b.chrom_id, b.pos, &b.ref_seq, &b.alt_seq))
    });

    // Sort fp_snps while keeping cell-line genotype columns aligned.
    let mut fp_perm: Vec<usize> = (0..fp_snps.len()).collect();
    fp_perm.sort_by_key(|&i| {
        let r = fp_snps[i];
        (r.chrom_id, r.pos, r.alleles_flags & 0x0F)
    });
    let sorted_fp: Vec<FpSnpRecord> = fp_perm.iter().map(|&i| fp_snps[i]).collect();

    raw_masks.sort_by_key(|r| (r.chrom_id, r.start, r.end));
    splice_flanks.sort_unstable_by_key(|r| (r.chrom_id, r.intron_pos, r.meta));
    splice_flanks.dedup_by(|a, b| {
        a.chrom_id == b.chrom_id && a.intron_pos == b.intron_pos && a.meta == b.meta
    });

    // Build string pool & materialized records.
    let mut pool = StringPoolBuilder::new();
    let hotspots: Vec<HotspotRecord> = raw_hotspots
        .iter()
        .map(|h| HotspotRecord {
            chrom_id: h.chrom_id,
            pos: h.pos,
            ref_seq: pool.intern(&h.ref_seq),
            alt_seq: pool.intern(&h.alt_seq),
            gene_name: pool.intern(&h.gene_name),
            label: pool.intern(&h.label),
            flags: h.flags,
            _pad: 0,
        })
        .collect();

    let masked_regions: Vec<MaskedRegionRecord> = raw_masks
        .iter()
        .map(|m| MaskedRegionRecord {
            chrom_id: m.chrom_id,
            start: m.start,
            end: m.end,
            kind: m.kind,
            label: pool.intern(&m.label),
        })
        .collect();

    // Pack cell-line 2-bit genotypes (4-byte aligned stride per line).
    let raw_stride = sorted_fp.len().div_ceil(4);
    let gt_stride_bytes = ((raw_stride + 3) & !3) as u32;
    let mut cell_lines: Vec<CellLineRecord> = Vec::with_capacity(sample_ids.len());
    let mut cell_line_genotypes: Vec<u8> =
        Vec::with_capacity(sample_ids.len() * (gt_stride_bytes as usize));

    for (si, sid) in sample_ids.iter().enumerate() {
        let meta = meta_map.get(sid).cloned().unwrap_or_else(|| CellLineMeta {
            model_id: sid.clone(),
            name: sid.clone(),
            patient_id: sid.clone(),
            lineage: String::new(),
            synonyms: String::new(),
            flags: CELLLINE_SEX_UNKNOWN,
        });
        let gt_byte_offset = cell_line_genotypes.len() as u32;
        let mut packed = vec![0xFFu8; gt_stride_bytes as usize]; // default Missing (0b11)
        let src_gts = &per_sample_gts[si];
        for (new_idx, &old_idx) in fp_perm.iter().enumerate() {
            let gt = src_gts[old_idx] as u8;
            let byte_i = new_idx >> 2;
            let shift = (new_idx & 3) * 2;
            packed[byte_i] = (packed[byte_i] & !(0x03 << shift)) | ((gt & 0x03) << shift);
        }
        cell_line_genotypes.extend_from_slice(&packed);

        cell_lines.push(CellLineRecord {
            model_id: pool.intern(&meta.model_id),
            name: pool.intern(&meta.name),
            patient_id: pool.intern(&meta.patient_id),
            lineage: pool.intern(&meta.lineage),
            synonyms: pool.intern(&meta.synonyms),
            gt_byte_offset,
            flags: meta.flags,
        });
    }

    // Build per-chrom index slices.
    let n_chroms = chrom_order.len();
    let mut chrom_recs: Vec<AnnChromRecord> = Vec::with_capacity(n_chroms);
    for (new_cid, &old_cid) in chrom_order.iter().enumerate() {
        let cid = new_cid as u32;
        let (ref raw_name, ref canon_name) = chroms.entries[old_cid];

        let (g_off, g_cnt) = chrom_range(&gnomad_snps, cid, |r| r.chrom_id);
        let (r_off, r_cnt) = chrom_range(&redi_sites, cid, |r| r.chrom_id);
        let (h_off, h_cnt) = chrom_range(&hotspots, cid, |r| r.chrom_id);
        let (f_off, f_cnt) = chrom_range(&sorted_fp, cid, |r| r.chrom_id);
        let (m_off, m_cnt) = chrom_range(&masked_regions, cid, |r| r.chrom_id);
        let (fl_off, fl_cnt) = chrom_range(&splice_flanks, cid, |r| r.chrom_id);

        chrom_recs.push(AnnChromRecord {
            name: pool.intern(raw_name),
            canonical_name: pool.intern(canon_name),
            gnomad_offset: g_off,
            gnomad_count: g_cnt,
            redi_offset: r_off,
            redi_count: r_cnt,
            hotspot_offset: h_off,
            hotspot_count: h_cnt,
            fp_offset: f_off,
            fp_count: f_cnt,
            mask_offset: m_off,
            mask_count: m_cnt,
            flank_offset: fl_off,
            flank_count: fl_cnt,
        });
    }

    let num_common_baf = gnomad_snps.iter().filter(|r| r.is_common_baf()).count();

    // Optional microbial / viral / cross-species k-mer contamination panel (human-subtracted).
    let (microbial_taxa, microbial_kmers, microbial_subtracted) =
        if let Some(ref manifest) = cfg.microbial_manifest_path {
            build_microbial_section(
                manifest,
                cfg.microbial_k,
                cfg.microbial_stride_shift,
                cfg.lidx_path.as_deref(),
                cfg.fasta_path.as_deref(),
                &mut pool,
            )?
        } else {
            (Vec::new(), Vec::new(), 0)
        };

    let mut flags = if !splice_flanks.is_empty() {
        FLAG_HAS_SPLICE_FLANKS
    } else {
        0
    };
    if !microbial_taxa.is_empty() && !microbial_kmers.is_empty() {
        flags |= FLAG_HAS_MICROBIAL;
    }
    let bufs = LannBuffers {
        flags,
        gt_stride_bytes,
        string_pool: pool.bytes,
        chroms: chrom_recs,
        gnomad_snps,
        redi_sites,
        hotspots,
        fp_snps: sorted_fp,
        cell_lines,
        cell_line_genotypes,
        masked_regions,
        splice_flanks,
        microbial_k: cfg.microbial_k,
        microbial_stride_shift: cfg.microbial_stride_shift,
        microbial_taxa,
        microbial_kmers,
    };

    let file_size_bytes = write_lann(out_path, &bufs)?;

    Ok(BuildDbStats {
        num_chroms: bufs.chroms.len(),
        num_gnomad_snps: bufs.gnomad_snps.len(),
        num_common_baf_snps: num_common_baf,
        num_redi_sites: bufs.redi_sites.len(),
        num_hotspots: bufs.hotspots.len(),
        num_fp_snps: bufs.fp_snps.len(),
        num_fp_snps_purged_editing: purged_editing,
        num_cell_lines: bufs.cell_lines.len(),
        num_masked_regions: bufs.masked_regions.len(),
        num_splice_flanks: bufs.splice_flanks.len(),
        num_microbial_taxa: bufs.microbial_taxa.len(),
        num_microbial_kmers: bufs.microbial_kmers.len(),
        num_microbial_kmers_subtracted_human: microbial_subtracted,
        file_size_bytes,
    })
}

/// Build the human-subtracted, complexity-filtered microbial/viral/cross-species k-mer panel.
fn build_microbial_section(
    manifest_path: &Path,
    k_u8: u8,
    stride_shift: u8,
    lidx_path: Option<&Path>,
    fasta_path: Option<&Path>,
    pool: &mut StringPoolBuilder,
) -> Result<(Vec<MicrobialTaxonRecord>, Vec<u64>, usize)> {
    const TAXON_DROP: u16 = 0xFFFF;
    let k = (k_u8 as usize).clamp(15, 25);
    let stride_mask = (1u64 << (stride_shift.min(12) as u32)) - 1;

    struct ManifestEntry {
        name: String,
        category: MicrobialCategory,
        accession: String,
        fasta_path: PathBuf,
    }

    let manifest_dir = manifest_path.parent().unwrap_or_else(|| Path::new("."));
    let mut reader = open_text_reader(manifest_path)?;
    let mut line = String::new();
    let mut entries: Vec<ManifestEntry> = Vec::new();
    let mut first_line = true;

    while reader.read_line(&mut line)? > 0 {
        let s = if first_line {
            first_line = false;
            strip_bom(&line).trim()
        } else {
            line.trim()
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 4 {
            line.clear();
            continue;
        }
        if cols[0].eq_ignore_ascii_case("name") || cols[0].eq_ignore_ascii_case("taxon") {
            line.clear();
            continue;
        }
        let name = cols[0].trim().to_owned();
        let category = MicrobialCategory::parse_label(cols[1]).ok_or_else(|| {
            LorisError::InvalidParam(format!(
                "unknown microbial category '{}' for taxon '{}'",
                cols[1].trim(),
                name
            ))
        })?;
        let accession = cols[2].trim().to_owned();
        let raw_path = PathBuf::from(cols[3].trim());
        let resolved_path = if raw_path.is_absolute() {
            raw_path
        } else {
            manifest_dir.join(raw_path)
        };
        entries.push(ManifestEntry {
            name,
            category,
            accession,
            fasta_path: resolved_path,
        });
        line.clear();
    }

    if entries.is_empty() {
        return Ok((Vec::new(), Vec::new(), 0));
    }
    if entries.len() >= 0x3FE0 {
        return Err(LorisError::InvalidParam(format!(
            "too many microbial taxa ({}; max 16351)",
            entries.len()
        )));
    }

    let taxa_cats: Vec<MicrobialCategory> = entries.iter().map(|e| e.category).collect();
    let mut kmer_map: FxHashMap<u64, u16> = FxHashMap::default();

    for (tid, entry) in entries.iter().enumerate() {
        let tid_u16 = tid as u16;
        let my_cat = entry.category;
        let mut fa = StreamingFastaReader::open(&entry.fasta_path).map_err(|e| {
            LorisError::InvalidParam(format!(
                "failed to open microbial FASTA {} for {}: {e}",
                entry.fasta_path.display(),
                entry.name
            ))
        })?;
        while let Some(rec) = fa
            .next_record()
            .map_err(|e| LorisError::InvalidParam(format!("FASTA read error: {e}")))?
        {
            for_each_sampled_canonical_kmer(rec.seq, k, stride_mask, |canon| {
                if !is_informative_kmer(canon, k) {
                    return;
                }
                match kmer_map.get_mut(&canon) {
                    None => {
                        kmer_map.insert(canon, tid_u16);
                    }
                    Some(slot) => {
                        let prev = *slot;
                        if prev == tid_u16 || prev == TAXON_DROP {
                            return;
                        }
                        let prev_cat = if (prev as usize) < taxa_cats.len() {
                            Some(taxa_cats[prev as usize])
                        } else if prev == my_cat.shared_taxon_code() {
                            Some(my_cat)
                        } else {
                            None
                        };
                        if prev_cat == Some(my_cat) {
                            *slot = my_cat.shared_taxon_code();
                        } else {
                            *slot = TAXON_DROP;
                        }
                    }
                }
            });
        }
    }

    // Remove cross-category collisions before building the human-subtraction Bloom pre-filter.
    kmer_map.retain(|_, &mut v| v != TAXON_DROP);
    if kmer_map.is_empty() {
        return Ok((Vec::new(), Vec::new(), 0));
    }

    // Build a fast 2-probe Bloom pre-filter so scanning 3.1 Gb GRCh38 + .lidx takes only seconds.
    let target_bits = (kmer_map.len().saturating_mul(16)).clamp(1 << 19, 1 << 27);
    let bloom_bits = target_bits.next_power_of_two();
    let bloom_mask = (bloom_bits as u64) - 1;
    let mut bloom = vec![0u64; bloom_bits >> 6];
    for &kmer in kmer_map.keys() {
        let h = mix64(kmer);
        let b1 = (h & bloom_mask) as usize;
        let b2 = ((h >> 32) & bloom_mask) as usize;
        bloom[b1 >> 6] |= 1u64 << (b1 & 63);
        bloom[b2 >> 6] |= 1u64 << (b2 & 63);
    }

    let mut subtracted = 0usize;
    let mut subtract_seq = |seq: &[u8]| {
        for_each_sampled_canonical_kmer(seq, k, stride_mask, |canon| {
            let h = mix64(canon);
            let b1 = (h & bloom_mask) as usize;
            if (bloom[b1 >> 6] & (1u64 << (b1 & 63))) == 0 {
                return;
            }
            let b2 = ((h >> 32) & bloom_mask) as usize;
            if (bloom[b2 >> 6] & (1u64 << (b2 & 63))) == 0 {
                return;
            }
            if kmer_map.remove(&canon).is_some() {
                subtracted += 1;
            }
        });
    };

    // 1. Subtract every CSG exonic sequence and annotated exon-exon splice junction in `.lidx`
    if let Some(lp) = lidx_path {
        let idx = MmapIndex::open_no_decoys(lp)?;
        let n_genes = idx.genes().len();
        let mut jnc_buf: Vec<u8> = Vec::with_capacity(2 * k);
        let flank = k.saturating_sub(1);
        for gid in 0..n_genes {
            let gseq = idx.gene_seq(gid as u32);
            subtract_seq(gseq);
            let nodes = idx.gene_nodes(gid as u32);
            for jnc in idx.gene_anno_junctions(gid as u32) {
                let Some(src_nd) = nodes.get(jnc.src_node as usize) else {
                    continue;
                };
                let Some(dst_nd) = nodes.get(jnc.dst_node as usize) else {
                    continue;
                };
                let src_start = src_nd.gene_seq_offset as usize;
                let src_end = src_start + (src_nd.len as usize);
                let dst_start = dst_nd.gene_seq_offset as usize;
                let dst_end = dst_start + (dst_nd.len as usize);
                if src_end <= gseq.len() && dst_end <= gseq.len() {
                    let s_take = flank.min(src_end - src_start);
                    let d_take = flank.min(dst_end - dst_start);
                    jnc_buf.clear();
                    jnc_buf.extend_from_slice(&gseq[src_end - s_take..src_end]);
                    jnc_buf.extend_from_slice(&gseq[dst_start..dst_start + d_take]);
                    subtract_seq(&jnc_buf);
                }
            }
        }
    }

    // 2. Subtract every canonical k-mer from the reference human genome FASTA (GRCh38)
    if let Some(fp) = fasta_path {
        let mut fa = StreamingFastaReader::open(fp).map_err(|e| {
            LorisError::InvalidParam(format!(
                "failed to open reference FASTA {} for human k-mer subtraction: {e}",
                fp.display()
            ))
        })?;
        while let Some(rec) = fa
            .next_record()
            .map_err(|e| LorisError::InvalidParam(format!("reference FASTA read error: {e}")))?
        {
            // Skip viral decoy contigs bundled in GRCh38 analysis sets (e.g., `chrEBV`) so
            // genuine viral targets like EBV are not subtracted away as "human".
            let cname = std::str::from_utf8(rec.id)
                .unwrap_or("")
                .split_whitespace()
                .next()
                .unwrap_or("");
            if cname.eq_ignore_ascii_case("chrEBV")
                || cname.eq_ignore_ascii_case("EBV")
                || cname.starts_with("NC_007605")
                || cname.starts_with("AJ507799")
            {
                continue;
            }
            subtract_seq(rec.seq);
        }
    }

    let mut per_taxon_counts = vec![0u32; entries.len()];
    let mut packed: Vec<u64> = Vec::with_capacity(kmer_map.len());
    for (kmer, tcode) in kmer_map {
        if (tcode as usize) < per_taxon_counts.len() {
            per_taxon_counts[tcode as usize] = per_taxon_counts[tcode as usize].saturating_add(1);
        }
        packed.push(pack_microbial_entry(kmer, tcode));
    }
    packed.sort_unstable();

    let taxa_recs: Vec<MicrobialTaxonRecord> = entries
        .iter()
        .enumerate()
        .map(|(i, e)| MicrobialTaxonRecord {
            name: pool.intern(&e.name),
            accession: pool.intern(&e.accession),
            category: e.category as u32,
            indexed_kmers: per_taxon_counts[i],
        })
        .collect();

    Ok((taxa_recs, packed, subtracted))
}

fn chrom_range<T>(slice: &[T], cid: u32, key: impl Fn(&T) -> u32) -> (u32, u32) {
    let start = slice.partition_point(|x| key(x) < cid);
    let end = slice[start..].partition_point(|x| key(x) == cid) + start;
    (start as u32, (end - start) as u32)
}
