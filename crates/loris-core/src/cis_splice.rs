//! Single-pass cis-linked splice-altering / allele-specific transcript splicing (ASTS) caller.
//!
//! Directly tests whether a variant's `Alt` allele vs `Ref` allele shifts splice-junction choice
//! (`J1` vs competing `J2` sharing the same donor `src_node` or same acceptor `dst_node`) on the
//! exact same aligned RNA-seq fragments, using:
//! - Distance-matched per-junction fragment reach histograms (`25 bp` bins up to `300 bp`, ~15 MB RAM)
//! - Distinct fragment-coordinate PCR-stack soft-capping (`UniqueStartTracker`)
//! - Exact two-sided Fisher's exact test (`ln_gamma` hypergeometric summation) + BH FDR!

use crate::ase::{benjamini_hochberg, find_clustered_and_editing_keys};
use crate::cnv::builtin_masked_loci_label;
use crate::error::Result;
use crate::lann::format::{canonical_chrom, decode_base_2bit};
use crate::pileup::{unpack_genomic_key, AlleleObsStore, ProfileResult, UniqueStartTracker};
use flate2::write::GzEncoder;
use flate2::Compression;
use langur_core::index::MmapIndex;
use rustc_hash::FxHashMap;
use statrs::function::gamma::ln_gamma;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Number of `25 bp` distance bins upstream/downstream of a splice junction (`12 * 25 = 300 bp`).
pub const CIS_REACH_BINS: usize = 12;
pub const CIS_REACH_BIN_BP: u32 = 25;

/// Canonical splice junction identifier within a gene's CSG.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub struct SpliceJncKey {
    pub gene_id: u32,
    pub src_node: u16,
    pub dst_node: u16,
}

/// Compact 100-byte fragment reach histogram for one expressed splice junction.
#[derive(Copy, Clone, Debug, Default)]
pub struct JncReachHist {
    pub total_frags: u32,
    /// `left_reach[b]` = fragments traversing `(src, dst)` reaching at least `b * 25` bp upstream of `src_end`.
    pub left_reach: [u32; CIS_REACH_BINS],
    /// `right_reach[b]` = fragments traversing `(src, dst)` reaching at least `b * 25` bp downstream of `dst_start`.
    pub right_reach: [u32; CIS_REACH_BINS],
}

impl JncReachHist {
    #[inline]
    pub fn record_reach(&mut self, left_bp: u32, right_bp: u32) {
        self.total_frags = self.total_frags.saturating_add(1);
        let lb = ((left_bp / CIS_REACH_BIN_BP) as usize).min(CIS_REACH_BINS - 1);
        for slot in self.left_reach.iter_mut().take(lb + 1) {
            *slot = slot.saturating_add(1);
        }
        let rb = ((right_bp / CIS_REACH_BIN_BP) as usize).min(CIS_REACH_BINS - 1);
        for slot in self.right_reach.iter_mut().take(rb + 1) {
            *slot = slot.saturating_add(1);
        }
    }

    pub fn merge_from(&mut self, other: &Self) {
        self.total_frags = self.total_frags.saturating_add(other.total_frags);
        for b in 0..CIS_REACH_BINS {
            self.left_reach[b] = self.left_reach[b].saturating_add(other.left_reach[b]);
            self.right_reach[b] = self.right_reach[b].saturating_add(other.right_reach[b]);
        }
    }

    /// Estimated total fragments traversing this junction that covered signed CSG offset `signed_dist`
    /// (`< 0` upstream of `src_end`, `>= 0` downstream of `dst_start`).
    #[inline]
    pub fn reach_at_dist(&self, signed_dist: i16) -> u32 {
        let abs_d = signed_dist.unsigned_abs() as u32;
        let bin = ((abs_d / CIS_REACH_BIN_BP) as usize).min(CIS_REACH_BINS - 1);
        if signed_dist < 0 {
            self.left_reach[bin]
        } else {
            self.right_reach[bin]
        }
    }
}

/// Cis-phased ALT allele support on one splice junction `(var_key, alt_2b, jnc_key)`.
#[derive(Clone, Debug, Default)]
pub struct CisAltObs {
    pub raw_frags: u32,
    pub unique_frags: UniqueStartTracker,
    /// Signed CSG distance from junction (`< 0` upstream of `src_end`, `>= 0` downstream of `dst_start`).
    pub signed_dist: i16,
    pub ref_base: u8,
}

impl CisAltObs {
    pub fn merge_from(&mut self, other: &Self) {
        self.raw_frags = self.raw_frags.saturating_add(other.raw_frags);
        self.unique_frags.merge_from(&other.unique_frags);
        if self.ref_base == 0 {
            self.ref_base = other.ref_base;
            self.signed_dist = other.signed_dist;
        }
    }
}

/// Configuration for cis-linked splice-altering variant calling.
#[derive(Clone, Debug)]
pub struct CisSpliceConfig {
    /// Minimum distinct fragment starts supporting the ALT allele across competing junctions (default `3`).
    pub min_unique_alt_frags: u32,
    /// Minimum total fragments covering the variant distance on the primary+alt junctions (default `15`).
    pub min_total_jnc_frags: u32,
    /// Minimum absolute `|DeltaPsi_Cis|` to call a cis splice-altering hit (default `0.15`).
    pub min_abs_dpsi: f64,
    /// Benjamini-Hochberg FDR cutoff (default `0.05`).
    pub fdr_cut: f64,
    /// Maximum PCR amplification factor allowed per distinct fragment coordinate (soft-cap; default `3`).
    pub max_pcr_mult: u32,
}

impl Default for CisSpliceConfig {
    fn default() -> Self {
        Self {
            min_unique_alt_frags: 3,
            min_total_jnc_frags: 15,
            min_abs_dpsi: 0.15,
            fdr_cut: 0.05,
            max_pcr_mult: 3,
        }
    }
}

/// One tested cis-linked variant × competing splice-junction association.
#[derive(Clone, Debug)]
pub struct CisSpliceCall {
    pub chrom: String,
    pub pos: u32,
    pub ref_base: char,
    pub alt_base: char,
    pub gene_id: String,
    pub gene_name: String,
    pub anchor_kind: &'static str, // "Shared_Donor" or "Shared_Acceptor"
    pub jnc1_coords: String,
    pub jnc2_coords: String,
    pub ref_j1: u32,
    pub alt_j1: u32,
    pub ref_j2: u32,
    pub alt_j2: u32,
    pub psi_ref: f64,
    pub psi_alt: f64,
    pub delta_psi_cis: f64,
    pub pvalue: f64,
    pub fdr: f64,
    pub significant: bool,
}

#[inline]
fn ln_choose(n: u32, k: u32) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    ln_gamma((n + 1) as f64) - ln_gamma((k + 1) as f64) - ln_gamma((n - k + 1) as f64)
}

/// Exact two-sided Fisher's exact test p-value for a 2×2 contingency table `[[a, b], [c, d]]`.
pub fn fisher_exact_2x2(a: u32, b: u32, c: u32, d: u32) -> f64 {
    let r1 = a + b;
    let r2 = c + d;
    let c1 = a + c;
    let n = r1 + r2;
    if n == 0 || r1 == 0 || r2 == 0 || c1 == 0 || (b + d) == 0 {
        return 1.0;
    }
    let lo = c1.saturating_sub(r2);
    let hi = r1.min(c1);
    let denom = ln_choose(n, c1);
    let ln_p_obs = ln_choose(r1, a) + ln_choose(r2, c1 - a) - denom;

    let mut p_sum = 0.0f64;
    for x in lo..=hi {
        let ln_p = ln_choose(r1, x) + ln_choose(r2, c1 - x) - denom;
        if ln_p <= ln_p_obs + 1e-12 {
            p_sum += ln_p.exp();
        }
    }
    p_sum.clamp(1e-300, 1.0)
}

fn format_jnc_genomic(idx: &MmapIndex, jnc: SpliceJncKey) -> String {
    let g = &idx.genes()[jnc.gene_id as usize];
    let nodes = idx.gene_nodes(jnc.gene_id);
    let n_src = &nodes[jnc.src_node as usize];
    let n_dst = &nodes[jnc.dst_node as usize];
    if g.is_pos_strand() {
        format!("{}-{}", n_src.genomic_coord + n_src.len - 1, n_dst.genomic_coord)
    } else {
        format!("{}-{}", n_dst.genomic_coord + n_dst.len - 1, n_src.genomic_coord)
    }
}

/// Identify cis-linked splice-altering / ASTS variants directly from single-pass `ProfileResult`.
pub fn call_cis_splice_variants<A: AlleleObsStore>(
    idx: &MmapIndex,
    profile: &ProfileResult<A>,
    cfg: &CisSpliceConfig,
) -> Vec<CisSpliceCall> {
    if profile.cis_alt_jnc.is_empty() || profile.jnc_reach.is_empty() {
        return Vec::new();
    }

    // Index all expressed junctions by shared donor `(gene_id, src_node)` and shared acceptor `(gene_id, dst_node)`
    let mut by_donor: FxHashMap<(u32, u16), Vec<SpliceJncKey>> = FxHashMap::default();
    let mut by_acceptor: FxHashMap<(u32, u16), Vec<SpliceJncKey>> = FxHashMap::default();
    for (&jnc, hist) in &profile.jnc_reach {
        if hist.total_frags < 5 {
            continue;
        }
        by_donor.entry((jnc.gene_id, jnc.src_node)).or_default().push(jnc);
        by_acceptor
            .entry((jnc.gene_id, jnc.dst_node))
            .or_default()
            .push(jnc);
    }
    for v in by_donor.values_mut() {
        v.sort_unstable();
    }
    for v in by_acceptor.values_mut() {
        v.sort_unstable();
    }

    let (clustered_35bp, adar_150bp) = find_clustered_and_editing_keys(idx, profile);

    // Group observed ALT-junction associations by `(var_key, alt_2b, gene_id)`
    type CisVarMap<'a> = FxHashMap<(u64, u8, u32), Vec<(SpliceJncKey, &'a CisAltObs)>>;
    let mut by_var: CisVarMap<'_> = FxHashMap::default();
    for (&(var_key, alt_2b, jnc), obs) in &profile.cis_alt_jnc {
        if clustered_35bp.contains(&var_key) || adar_150bp.contains(&var_key) {
            continue;
        }
        by_var
            .entry((var_key, alt_2b, jnc.gene_id))
            .or_default()
            .push((jnc, obs));
    }

    let chroms = idx.chroms();
    let genes = idx.genes();
    let mut calls: Vec<CisSpliceCall> = Vec::new();
    let mut seen_tests: rustc_hash::FxHashSet<(u64, u8, SpliceJncKey, SpliceJncKey)> =
        rustc_hash::FxHashSet::default();

    let mut var_keys: Vec<(u64, u8, u32)> = by_var.keys().copied().collect();
    var_keys.sort_unstable();

    for (var_key, alt_2b, gene_id) in var_keys {
        let hits = &by_var[&(var_key, alt_2b, gene_id)];
        let (cid, pos) = unpack_genomic_key(var_key);
        let cname = idx.get_str(chroms[cid as usize].name);
        let canon = canonical_chrom(cname);
        if builtin_masked_loci_label(&canon, pos).is_some() {
            continue;
        }
        let g = &genes[gene_id as usize];
        let g_nodes = idx.gene_nodes(gene_id);
        let is_pos_strand = g.is_pos_strand();
        let g_id_s = idx.get_str(g.gene_id);
        let g_name_s = idx.get_str(g.gene_name);
        let alt_char = decode_base_2bit(alt_2b) as char;

        // Helper: genomic intron interval `(lo, hi)` spanned by splice junction `jk`
        let jnc_intron_span = |jk: SpliceJncKey| -> (u32, u32) {
            let s = &g_nodes[jk.src_node as usize];
            let d = &g_nodes[jk.dst_node as usize];
            let a = if is_pos_strand {
                s.genomic_coord + s.len.saturating_sub(1)
            } else {
                s.genomic_coord
            };
            let b = if is_pos_strand {
                d.genomic_coord
            } else {
                d.genomic_coord + d.len.saturating_sub(1)
            };
            if a <= b { (a, b) } else { (b, a) }
        };

        // Build lookup from jnc -> &CisAltObs for this variant
        let mut alt_map: FxHashMap<SpliceJncKey, &CisAltObs> = FxHashMap::default();
        for &(j, o) in hits {
            alt_map.insert(j, o);
        }

        for &(jnc_hit, obs_hit) in hits {
            let ref_char = obs_hit.ref_base as char;
            // Enforce exact shared-flank geometry so BOTH competing junctions physically span
            // the variant position at the exact same CSG distance from the shared splice anchor:
            // - Shared_Donor (src1 == src2): variant MUST lie upstream of the shared donor (signed_dist < 0)
            // - Shared_Acceptor (dst1 == dst2): variant MUST lie downstream of the shared acceptor (signed_dist >= 0)
            let candidate_groups: [(&'static str, Option<&Vec<SpliceJncKey>>); 2] = [
                (
                    "Shared_Donor",
                    if obs_hit.signed_dist < 0 {
                        by_donor.get(&(gene_id, jnc_hit.src_node))
                    } else {
                        None
                    },
                ),
                (
                    "Shared_Acceptor",
                    if obs_hit.signed_dist >= 0 {
                        by_acceptor.get(&(gene_id, jnc_hit.dst_node))
                    } else {
                        None
                    },
                ),
            ];

            for (anchor_kind, group_opt) in candidate_groups {
                let Some(group) = group_opt else {
                    continue;
                };
                if group.len() < 2 {
                    continue;
                }
                for &jnc_other in group {
                    if jnc_other == jnc_hit {
                        continue;
                    }
                    let (j1, j2) = if jnc_hit < jnc_other {
                        (jnc_hit, jnc_other)
                    } else {
                        (jnc_other, jnc_hit)
                    };
                    if !seen_tests.insert((var_key, alt_2b, j1, j2)) {
                        continue;
                    }
                    // Reject if variant lies inside either junction's spliced-out intron interval!
                    let (i1_lo, i1_hi) = jnc_intron_span(j1);
                    let (i2_lo, i2_hi) = jnc_intron_span(j2);
                    if (pos > i1_lo && pos < i1_hi) || (pos > i2_lo && pos < i2_hi) {
                        continue;
                    }

                    let Some(h1) = profile.jnc_reach.get(&j1) else {
                        continue;
                    };
                    let Some(h2) = profile.jnc_reach.get(&j2) else {
                        continue;
                    };

                    // PCR-soft-capped ALT counts using UniqueStartTracker
                    let soft_cap = |o_opt: Option<&&CisAltObs>| -> (u32, u32) {
                        match o_opt {
                            Some(o) => {
                                let u = o.unique_frags.count();
                                let capped = if u >= 32 {
                                    o.raw_frags
                                } else {
                                    o.raw_frags.min(u.saturating_mul(cfg.max_pcr_mult))
                                };
                                (capped, u)
                            }
                            None => (0, 0),
                        }
                    };

                    let (alt_j1, u1) = soft_cap(alt_map.get(&j1));
                    let (alt_j2, u2) = soft_cap(alt_map.get(&j2));
                    if u1 + u2 < cfg.min_unique_alt_frags {
                        continue;
                    }

                    let dist1 = alt_map
                        .get(&j1)
                        .map(|o| o.signed_dist)
                        .unwrap_or(obs_hit.signed_dist);
                    let dist2 = alt_map
                        .get(&j2)
                        .map(|o| o.signed_dist)
                        .unwrap_or(obs_hit.signed_dist);

                    let tot_j1 = h1.reach_at_dist(dist1).max(alt_j1);
                    let tot_j2 = h2.reach_at_dist(dist2).max(alt_j2);
                    if tot_j1 + tot_j2 < cfg.min_total_jnc_frags {
                        continue;
                    }
                    let ref_j1 = tot_j1.saturating_sub(alt_j1);
                    let ref_j2 = tot_j2.saturating_sub(alt_j2);
                    if ref_j1 + ref_j2 < 5 {
                        continue;
                    }

                    let psi_ref = (ref_j1 as f64) / ((ref_j1 + ref_j2) as f64);
                    let psi_alt = (alt_j1 as f64) / ((alt_j1 + alt_j2) as f64);
                    let delta_psi = psi_alt - psi_ref;
                    let pval = fisher_exact_2x2(ref_j1, alt_j1, ref_j2, alt_j2);

                    calls.push(CisSpliceCall {
                        chrom: cname.to_owned(),
                        pos,
                        ref_base: ref_char,
                        alt_base: alt_char,
                        gene_id: g_id_s.to_owned(),
                        gene_name: g_name_s.to_owned(),
                        anchor_kind,
                        jnc1_coords: format_jnc_genomic(idx, j1),
                        jnc2_coords: format_jnc_genomic(idx, j2),
                        ref_j1,
                        alt_j1,
                        ref_j2,
                        alt_j2,
                        psi_ref,
                        psi_alt,
                        delta_psi_cis: delta_psi,
                        pvalue: pval,
                        fdr: 1.0,
                        significant: false,
                    });
                }
            }
        }
    }

    let pvals: Vec<f64> = calls.iter().map(|c| c.pvalue).collect();
    let fdrs = benjamini_hochberg(&pvals);
    for (c, q) in calls.iter_mut().zip(fdrs) {
        c.fdr = q;
        c.significant = q <= cfg.fdr_cut && c.delta_psi_cis.abs() >= cfg.min_abs_dpsi;
    }

    calls.sort_by(|a, b| {
        a.pvalue
            .total_cmp(&b.pvalue)
            .then_with(|| a.chrom.cmp(&b.chrom))
            .then_with(|| a.pos.cmp(&b.pos))
    });
    calls
}

/// Write cis-linked splice-altering variant table (`<prefix>.cis_splice.tsv.gz`).
pub fn write_cis_splice_tsv_gz(path: &Path, calls: &[CisSpliceCall]) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(GzEncoder::new(f, Compression::fast()));
    writeln!(
        w,
        "Chrom\tPos\tRef\tAlt\tGene_ID\tGene_Name\tAnchor_Kind\tJnc1\tJnc2\tRef_J1\tAlt_J1\tRef_J2\tAlt_J2\tPSI_Ref\tPSI_Alt\tDeltaPsi_Cis\tPvalue\tFDR\tSignificant"
    )?;
    for c in calls {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.3e}\t{:.3e}\t{}",
            c.chrom,
            c.pos,
            c.ref_base,
            c.alt_base,
            c.gene_id,
            c.gene_name,
            c.anchor_kind,
            c.jnc1_coords,
            c.jnc2_coords,
            c.ref_j1,
            c.alt_j1,
            c.ref_j2,
            c.alt_j2,
            c.psi_ref,
            c.psi_alt,
            c.delta_psi_cis,
            c.pvalue,
            c.fdr,
            c.significant,
        )?;
    }
    w.flush()?;
    Ok(())
}
