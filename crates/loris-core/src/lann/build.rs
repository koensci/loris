//! Canonical `.gann v1` (`GENANN01`) companion database compiler (`loris build-db`) backed by
//! [`genomics_anno::build::build_gann_from_files_with_hooks`].
//!
//! Delegates all reference file parsing (gnomAD, REDIportal, ClinVar, CancerHotspots/CIViC, PoN,
//! DepMap/CCLE metadata + Cellosaurus synonyms + genotype matrices, biological masked regions, and
//! microbial/viral/cross-species/vector k-mer panels) to `genomics-anno`, retaining only Loris's
//! `.lidx v2`-specific hooks:
//! - CSG exonic interval `locus_filter` (`CsgIntervalFilter`)
//! - CSG exon + annotated splice-junction human k-mer subtraction (`extra_human_kmer_seqs`)
//! - `±20 bp` outward transcript-sense intronic splice-flank extraction (`extra_splice_flanks`)

use crate::error::Result;
use crate::lann::format::{canonical_chrom, complement_base};
use crate::microbial::{DEFAULT_MICROBIAL_K, DEFAULT_MICROBIAL_STRIDE_SHIFT};
use genomics_anno::build::{
    build_gann_from_files_with_hooks as anno_build_gann_with_hooks, BuildGannConfig,
    BuildGannHooks, RawSpliceFlank,
};
pub use genomics_anno::build::BuildGannStats as BuildDbStats;
use langur_core::index::MmapIndex;
use langur_core::io::fasta::StreamingFastaReader;
use rustc_hash::FxHashMap;
use std::path::{Path, PathBuf};

/// Configuration for `loris build-db` (emits canonical `.gann v1` / `GENANN01`).
#[derive(Clone, Debug)]
pub struct BuildDbConfig {
    /// Optional `.lidx v2` index used to restrict gnomAD/REDIportal tracks to exonic CSG intervals,
    /// subtract CSG exon/junction k-mers from microbial panels, and (when paired with `fasta_path`)
    /// extract `±20 bp` intronic splice-flank reference sequences.
    pub lidx_path: Option<PathBuf>,
    /// Optional reference genome FASTA (plain or `.fa.gz`) used with `lidx_path` to populate
    /// `SpliceFlanks` and subtract human reference k-mers from microbial panels.
    pub fasta_path: Option<PathBuf>,
    /// Optional human GTF2.2 annotation (plain or `.gtf.gz`) paired with `fasta_path` to subtract
    /// spliced human exon-exon junction and 1-bp exonic k-mers from the microbial/cross-species panel.
    pub gtf_path: Option<PathBuf>,
    /// Optional gnomAD exonic VCF or TSV (`chrom pos ref alt af_popmax`).
    pub gnomad_path: Option<PathBuf>,
    /// Minimum popmax AF for retaining a gnomAD SNP (default `1e-4`).
    pub min_gnomad_af: f32,
    /// Minimum MAF for marking a gnomAD SNP as a common BAF/ASE site (default `0.01`).
    pub common_baf_min_af: f32,
    /// Optional REDIportal RNA editing table (TSV/gz).
    pub rediportal_path: Option<PathBuf>,
    /// Optional ClinVar pathogenic/oncogenic VCF (plain or `.gz`).
    pub clinvar_path: Option<PathBuf>,
    /// Optional open-license hotspots TSV (`chrom pos ref alt gene label [flags]`).
    pub hotspots_path: Option<PathBuf>,
    /// Optional Panel-of-Normals recurrent artifact VCF or TSV (`chrom pos ref alt [count]`).
    pub pon_path: Option<PathBuf>,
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
    /// Log2 hash-subsampling stride for microbial panel (`0..=12`, default `3` => stride `8`).
    pub microbial_stride_shift: u8,
}

impl Default for BuildDbConfig {
    fn default() -> Self {
        Self {
            lidx_path: None,
            fasta_path: None,
            gtf_path: None,
            gnomad_path: None,
            min_gnomad_af: 1e-4,
            common_baf_min_af: 0.01,
            rediportal_path: None,
            clinvar_path: None,
            hotspots_path: None,
            pon_path: None,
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
                    let e = nd
                        .genomic_coord
                        .saturating_add(nd.len - 1)
                        .saturating_add(pad_bp);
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

/// Extract outward transcript-sense `±20 bp` intronic splice flanks from `.lidx` annotated
/// junctions and a reference genome FASTA for inclusion in `.gann v1`.
fn extract_raw_splice_flanks_from_lidx_fasta(
    idx: &MmapIndex,
    fasta_path: &Path,
) -> Result<Vec<RawSpliceFlank>> {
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
                let donor_exon_end = s_nd.genomic_coord;
                let acc_exon_start = d_nd.genomic_coord + d_nd.len - 1;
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

    let mut out: Vec<RawSpliceFlank> = Vec::new();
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
        let seq = rec.seq;
        let slen = seq.len();

        for &(intron_pos, is_pos, is_donor) in queries {
            if intron_pos == 0 || (intron_pos as usize) > slen {
                continue;
            }
            let p0 = (intron_pos - 1) as usize;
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
            if n >= 10 {
                out.push(RawSpliceFlank {
                    chrom: raw_name.to_owned(),
                    intron_pos,
                    is_pos_strand: is_pos,
                    is_donor,
                    outward_sense_seq: flank_buf[..n].to_vec(),
                });
            }
        }
    }

    Ok(out)
}

/// Stream every CSG exonic sequence and annotated exon-exon junction sequence in `idx` into
/// `genomics-anno`'s microbial human-kmer subtraction pass.
fn emit_lidx_human_kmer_seqs(idx: &MmapIndex, k: usize, emit: &mut dyn FnMut(&[u8])) {
    let n_genes = idx.genes().len();
    let mut jnc_buf: Vec<u8> = Vec::with_capacity(2 * k);
    let flank = k.saturating_sub(1);
    for gid in 0..n_genes {
        let gseq = idx.gene_seq(gid as u32);
        emit(gseq);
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
                emit(&jnc_buf);
            }
        }
    }
}

/// Build a canonical `.gann v1` (`GENANN01`) companion annotation & cell-line fingerprint database
/// from open-license inputs via [`genomics_anno::build::build_gann_from_files_with_hooks`].
pub fn build_gann_from_files(out_path: &Path, cfg: &BuildDbConfig) -> Result<BuildDbStats> {
    let idx_opt = if let Some(ref lp) = cfg.lidx_path {
        Some(MmapIndex::open_no_decoys(lp)?)
    } else {
        None
    };

    let extra_splice_flanks = match (&idx_opt, &cfg.fasta_path) {
        (Some(idx), Some(fp)) => extract_raw_splice_flanks_from_lidx_fasta(idx, fp)?,
        _ => Vec::new(),
    };

    let gann_cfg = BuildGannConfig {
        fasta_path: cfg.fasta_path.clone(),
        gtf_path: cfg.gtf_path.clone(),
        gnomad_path: cfg.gnomad_path.clone(),
        min_gnomad_af: cfg.min_gnomad_af,
        common_baf_min_af: cfg.common_baf_min_af,
        rediportal_path: cfg.rediportal_path.clone(),
        clinvar_path: cfg.clinvar_path.clone(),
        hotspots_path: cfg.hotspots_path.clone(),
        pon_path: cfg.pon_path.clone(),
        fp_snps_path: cfg.fp_snps_path.clone(),
        cell_lines_meta_path: cfg.cell_lines_meta_path.clone(),
        cellosaurus_synonyms_path: cfg.cellosaurus_synonyms_path.clone(),
        cell_lines_gt_path: cfg.cell_lines_gt_path.clone(),
        masked_regions_path: cfg.masked_regions_path.clone(),
        include_builtin_grch38_masks: cfg.include_builtin_grch38_masks,
        purge_editing_fp_snps: cfg.purge_editing_fp_snps,
        microbial_manifest_path: cfg.microbial_manifest_path.clone(),
        microbial_k: cfg.microbial_k,
        microbial_stride_shift: cfg.microbial_stride_shift,
        extra_splice_flanks,
        ..BuildGannConfig::default()
    };

    if let Some(ref idx) = idx_opt {
        let csg_filter = CsgIntervalFilter::from_lidx(idx, cfg.csg_filter_pad_bp);
        let k = (cfg.microbial_k as usize).clamp(15, 25);
        let locus_fn = |canon_chrom: &str, pos: u32| csg_filter.contains(canon_chrom, pos);
        let mut kmer_fn = |emit: &mut dyn FnMut(&[u8])| emit_lidx_human_kmer_seqs(idx, k, emit);
        let hooks = BuildGannHooks {
            locus_filter: Some(&locus_fn),
            extra_human_kmer_seqs: Some(&mut kmer_fn),
        };
        Ok(anno_build_gann_with_hooks(out_path, &gann_cfg, hooks)?)
    } else {
        Ok(anno_build_gann_with_hooks(
            out_path,
            &gann_cfg,
            BuildGannHooks::default(),
        )?)
    }
}

/// Alias for [`build_gann_from_files`] retained for library source compatibility (emits canonical `.gann v1`).
#[inline]
pub fn build_lann_from_files(out_path: &Path, cfg: &BuildDbConfig) -> Result<BuildDbStats> {
    build_gann_from_files(out_path, cfg)
}
