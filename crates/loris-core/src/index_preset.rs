//! Variant-grade `.lidx v2` index builder preset (`loris index`).
//!
//! Produces 100% Langur-compatible `.lidx v2` files with tightened selective genomic decoy
//! parameters so short single-exon paralogs, diverged processed pseudogenes (`PTENP1`, `KRASP1`,
//! `PMS2CL`, `PIK3CAP1`), and multi-isoform paralog families (where `CsgNode + AnnoJunction`
//! postings exceed Langur's default `decoy_max_csg_occ = 16`) are captured cleanly.

use crate::error::{LorisError, Result};
pub use langur_core::annotation::{SjFormat, SjSupplementOptions};
use langur_core::index::{build_index_from_files, DecoyMode, IndexBuildConfig, IndexBuildStats};
use std::path::{Path, PathBuf};

/// Variant-grade `.lidx v2` builder configuration for `loris index`, combining Loris's tightened
/// selective genomic decoy defaults with optional `--sj` / `--pas` novel splice-junction and
/// PAS-bounded spliced-IPA supplementation (matching `langur index`).
#[derive(Clone, Debug)]
pub struct LorisIndexConfig {
    pub minimizer_k: usize,
    pub minimizer_w: usize,
    pub decoy_window_pad: usize,
    pub decoy_min_cluster_hits: usize,
    pub decoy_max_csg_occ: usize,
    pub max_decoy_occ: usize,
    pub sj_paths: Vec<PathBuf>,
    pub sj_min_reads: usize,
    pub sj_min_frac: f64,
    pub sj_both_novel: bool,
    pub sj_format: SjFormat,
    pub pas_bed: Option<PathBuf>,
    pub pas_min_score: f64,
}

impl Default for LorisIndexConfig {
    fn default() -> Self {
        let base = variant_grade_index_config();
        Self {
            minimizer_k: base.minimizer_k,
            minimizer_w: base.minimizer_w,
            decoy_window_pad: base.decoy_window_pad,
            decoy_min_cluster_hits: base.decoy_min_cluster_hits,
            decoy_max_csg_occ: base.decoy_max_csg_occ,
            max_decoy_occ: base.max_decoy_occ,
            sj_paths: Vec::new(),
            sj_min_reads: 1,
            sj_min_frac: 0.0,
            sj_both_novel: false,
            sj_format: SjFormat::Auto,
            pas_bed: None,
            pas_min_score: 0.0,
        }
    }
}

impl LorisIndexConfig {
    /// Validate parameters and convert into a [`langur_core::index::IndexBuildConfig`] while
    /// preserving Loris's tightened variant-grade decoy settings.
    pub fn to_index_build_config(&self) -> Result<IndexBuildConfig> {
        if !(13..=31).contains(&self.minimizer_k) || (self.minimizer_k & 1) == 0 {
            return Err(LorisError::InvalidParam(format!(
                "invalid --k value {} (expected odd integer in 13..=31)",
                self.minimizer_k
            )));
        }
        if self.minimizer_w == 0 || self.minimizer_w > 64 {
            return Err(LorisError::InvalidParam(format!(
                "invalid --w value {} (expected integer in 1..=64)",
                self.minimizer_w
            )));
        }
        if !self.sj_min_frac.is_finite() || !(0.0..=1.0).contains(&self.sj_min_frac) {
            return Err(LorisError::InvalidParam(format!(
                "--sj-min-frac must be finite and in 0.0..=1.0, got {}",
                self.sj_min_frac
            )));
        }
        if !self.pas_min_score.is_finite() || self.pas_min_score < 0.0 {
            return Err(LorisError::InvalidParam(format!(
                "--pas-min-score must be finite and >= 0, got {}",
                self.pas_min_score
            )));
        }
        if let Some(ref pas_path) = self.pas_bed {
            if !pas_path.is_file() {
                return Err(LorisError::InvalidParam(format!(
                    "--pas BED file not found: '{}'",
                    pas_path.display()
                )));
            }
        }

        let mut cfg = variant_grade_index_config();
        cfg.minimizer_k = self.minimizer_k;
        cfg.minimizer_w = self.minimizer_w;
        cfg.decoy_window_pad = self.decoy_window_pad;
        cfg.decoy_min_cluster_hits = self.decoy_min_cluster_hits;
        cfg.decoy_max_csg_occ = self.decoy_max_csg_occ;
        cfg.max_decoy_occ = self.max_decoy_occ;
        cfg.sj_paths = self.sj_paths.clone();
        cfg.sj_opts = SjSupplementOptions {
            min_reads: self.sj_min_reads,
            min_frac: self.sj_min_frac,
            allow_both_novel: self.sj_both_novel,
            format: self.sj_format,
            pas_bed: self.pas_bed.clone(),
            pas_min_score: self.pas_min_score,
        };
        Ok(cfg)
    }
}

/// Build an `IndexBuildConfig` pre-configured with Loris's variant-grade decoy preset.
///
/// Key differences from Langur's quantification defaults (`120 / 4 / 80 / 16 / 32`):
/// - `decoy_window_pad = 250` (captures full 2×150 bp PE pairs around pseudogene boundaries)
/// - `decoy_min_cluster_hits = 2` (catches shorter or ~90-93% identity paralogs)
/// - `decoy_cluster_span_bp = 150`
/// - `decoy_max_csg_occ = 128` (prevents multi-isoform `CsgNode + AnnoJunction` genes from
///   being excluded from `SelectiveCsgFilter`)
/// - `max_decoy_occ = 64` (reduces decoy posting truncation in multi-copy pseudogene families)
pub fn variant_grade_index_config() -> IndexBuildConfig {
    IndexBuildConfig {
        decoy_mode: DecoyMode::SelectiveGenome,
        decoy_window_pad: 250,
        decoy_min_cluster_hits: 2,
        decoy_cluster_span_bp: 150,
        decoy_max_csg_occ: 128,
        max_decoy_occ: 64,
        ..IndexBuildConfig::default()
    }
}

/// Build a variant-grade `.lidx v2` index from genome FASTA + GTF2.2.
pub fn build_variant_index(
    fasta_path: &Path,
    gtf_path: &Path,
    out_idx_path: &Path,
    cfg: &IndexBuildConfig,
) -> Result<IndexBuildStats> {
    cfg.validate()?;
    let stats = build_index_from_files(fasta_path, gtf_path, out_idx_path, cfg)?;
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::tempdir;

    #[test]
    fn loris_index_config_forwards_sj_pas_and_preserves_variant_decoy_defaults() {
        let dir = tempdir().unwrap();
        let pas_path = dir.path().join("pas.bed");
        std::fs::write(&pas_path, "chr1\t1000\t1010\tPAS1\t5.0\t+\n").unwrap();
        let sj_path = dir.path().join("novel.sj.tsv");
        std::fs::write(&sj_path, "chr1\t401\t800\t+\t10\n").unwrap();

        let lcfg = LorisIndexConfig {
            sj_paths: vec![sj_path.clone()],
            sj_min_reads: 3,
            sj_min_frac: 0.02,
            sj_both_novel: true,
            sj_format: SjFormat::Tsv,
            pas_bed: Some(pas_path.clone()),
            pas_min_score: 2.5,
            ..LorisIndexConfig::default()
        };
        let cfg = lcfg.to_index_build_config().unwrap();

        // Tightened variant-grade decoy defaults preserved
        assert_eq!(cfg.decoy_mode, DecoyMode::SelectiveGenome);
        assert_eq!(cfg.decoy_window_pad, 250);
        assert_eq!(cfg.decoy_min_cluster_hits, 2);
        assert_eq!(cfg.decoy_cluster_span_bp, 150);
        assert_eq!(cfg.decoy_max_csg_occ, 128);
        assert_eq!(cfg.max_decoy_occ, 64);

        // SJ + PAS supplementation fields forwarded cleanly
        assert_eq!(cfg.sj_paths, vec![sj_path]);
        assert_eq!(cfg.sj_opts.min_reads, 3);
        assert!((cfg.sj_opts.min_frac - 0.02).abs() < 1e-12);
        assert!(cfg.sj_opts.allow_both_novel);
        assert_eq!(cfg.sj_opts.format, SjFormat::Tsv);
        assert_eq!(cfg.sj_opts.pas_bed.as_deref(), Some(pas_path.as_path()));
        assert!((cfg.sj_opts.pas_min_score - 2.5).abs() < 1e-12);
    }
}
