//! Variant-grade `.lidx v2` index builder preset (`loris index`).
//!
//! Produces 100% Langur-compatible `.lidx v2` files with tightened selective genomic decoy
//! parameters so short single-exon paralogs, diverged processed pseudogenes (`PTENP1`, `KRASP1`,
//! `PMS2CL`, `PIK3CAP1`), and multi-isoform paralog families (where `CsgNode + AnnoJunction`
//! postings exceed Langur's default `decoy_max_csg_occ = 16`) are captured cleanly.

use crate::error::Result;
use langur_core::index::{build_index_from_files, DecoyMode, IndexBuildConfig, IndexBuildStats};
use std::path::Path;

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
