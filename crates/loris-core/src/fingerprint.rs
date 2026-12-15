//! RNA-aware cell-line SNP fingerprinting, 2-line mixture / cross-contamination detection,
//! reference-free contamination QC, cohort pairwise kinship/sample-swap matrix, and genetic sex QC.

use crate::ase::find_clustered_and_editing_keys;
use crate::error::{LorisError, Result};
use crate::lann::format::{canonical_chrom, CellLineGenotype, MmapAnn};
use crate::pileup::{
    unpack_genomic_key, AlleleObsStore, CompactCoverageMask, ProfileResult, TrackedSiteCounts,
};
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use langur_core::index::MmapIndex;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use statrs::function::gamma::ln_gamma;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

/// Statistical parameters for the RNA-aware Beta-Binomial cell-line fingerprinting model.
#[derive(Clone, Debug)]
pub struct FingerprintConfig {
    /// Minimum read depth at a fingerprint SNP to include in matching (default `5`).
    pub min_dp: u32,
    /// Minimum read depth for opposite-homozygote and mixture-contamination sites (default `10`).
    pub min_hom_dp: u32,
    /// Baseline sequencing error rate (default `0.002`).
    pub seq_err: f64,
    /// Beta-Binomial overdispersion `rho` for heterozygous RNA-seq allele balance (default `0.04`).
    pub het_rho: f64,
    /// Symmetric probability of `Het -> Hom` LOH/ASE allelic dropout in cancer RNA-seq (default `0.15`).
    pub het_dropout_prob: f64,
    /// Tolerance probability for `Hom -> Het` (MSI-high drift, aneuploidy, or reference call noise; default `0.008`).
    pub hom_het_tol: f64,
    /// Minimum number of covered fingerprint SNPs to emit a confident match (default `30`).
    pub min_sites_for_call: usize,
    /// Minimum delta-BIC above null (`alpha = 0`) to call a 2-line cross-contamination mixture (default `10.0`).
    pub min_mixture_delta_bic: f64,
    /// Minimum number of independent `A=Hom, B!=A` supporting loci for a mixture call (default `15`).
    pub min_mixture_loci: usize,
    /// Minimum contaminant fraction `alpha` to flag cross-contamination (default `0.02`).
    pub min_mixture_alpha: f64,
    /// Number of top single-line matches to retain in the report (default `5`).
    pub top_k: usize,
}

impl Default for FingerprintConfig {
    fn default() -> Self {
        Self {
            min_dp: 5,
            min_hom_dp: 10,
            seq_err: 0.002,
            het_rho: 0.04,
            het_dropout_prob: 0.15,
            hom_het_tol: 0.008,
            min_sites_for_call: 30,
            min_mixture_delta_bic: 10.0,
            min_mixture_loci: 15,
            min_mixture_alpha: 0.02,
            top_k: 5,
        }
    }
}

/// Match status for a cell-line fingerprinting call.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum FingerprintStatus {
    ConfirmedMatch,
    SameDonorSubline,
    CrossContaminated,
    NovelOrUnlisted,
    InsufficientCoverage,
}

impl FingerprintStatus {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::ConfirmedMatch => "Confirmed_Match",
            Self::SameDonorSubline => "Same_Donor_Subline",
            Self::CrossContaminated => "Cross_Contaminated",
            Self::NovelOrUnlisted => "Novel_or_Unlisted",
            Self::InsufficientCoverage => "Insufficient_Coverage",
        }
    }
}

/// One ranked candidate cell-line match.
#[derive(Clone, Debug)]
pub struct CellLineMatch {
    pub cell_line_idx: usize,
    pub model_id: String,
    pub name: String,
    pub patient_id: String,
    pub lineage: String,
    pub synonyms: String,
    /// Log10-likelihood ratio vs. HWE unrelated human null.
    pub lod_score: f64,
    /// Fraction of covered sites concordant with the reference genotype (allowing Het->Hom LOH).
    pub concordance: f64,
    /// Opposite-homozygote count (`Ref/Ref` vs `Alt/Alt` at `DP >= min_hom_dp`).
    pub opp_hom_count: usize,
    /// Total high-depth homozygous sites evaluated for opposite-homozygote discordance.
    pub opp_hom_tested: usize,
    pub opp_hom_rate: f64,
    /// Number of fingerprint SNPs with `DP >= min_dp` and non-missing reference genotype.
    pub sites_compared: usize,
}

/// Detected 2-line cross-contamination mixture `(1 - alpha) * primary + alpha * contaminant`.
#[derive(Clone, Debug)]
pub struct MixtureCall {
    pub primary_model_id: String,
    pub primary_name: String,
    pub contaminant_model_id: String,
    pub contaminant_name: String,
    pub alpha: f64,
    pub delta_bic: f64,
    pub supporting_loci: usize,
    pub informative_loci: usize,
}

/// Reference-free contamination estimate from homozygous-site minor-allele excess.
#[derive(Clone, Debug, Default)]
pub struct RefFreeContamReport {
    /// Estimated human-to-human contamination fraction (`0.0..=0.50`).
    pub estimated_alpha: f64,
    /// Number of high-depth homozygous sites (`DP >= 20`, VAF <= 0.25 or >= 0.75) evaluated.
    pub hom_sites_tested: usize,
    /// Number of homozygous sites with `>= 2` minor-allele reads (`VAF >= 0.02`).
    pub hom_sites_with_minor: usize,
    /// Mean minor-allele fraction across tested homozygous sites.
    pub mean_hom_minor_frac: f64,
}

/// Genetic sex inference result combining `chrY` expression, `XIST` expression, and `chrX` het-SNP rate.
#[derive(Clone, Debug)]
pub struct SexQcReport {
    pub inferred_sex: &'static str,
    pub chry_tpm_sum: f64,
    pub xist_tpm: f64,
    pub chrx_het_snps: usize,
    pub chrx_covered_snps: usize,
    pub chrx_het_rate: f64,
}

/// Complete cell-line fingerprinting + contamination + genetic sex report for one sample.
#[derive(Clone, Debug)]
pub struct SampleFingerprintReport {
    pub status: FingerprintStatus,
    pub sites_covered: usize,
    pub total_fp_snps: usize,
    pub top_matches: Vec<CellLineMatch>,
    pub mixture: Option<MixtureCall>,
    pub ref_free_contam: RefFreeContamReport,
    pub sex_qc: SexQcReport,
}

#[inline]
fn ln_binom_coeff(n: u32, k: u32) -> f64 {
    ln_gamma((n + 1) as f64) - ln_gamma((k + 1) as f64) - ln_gamma((n - k + 1) as f64)
}

#[inline]
fn ln_binom_pmf(k: u32, n: u32, p: f64) -> f64 {
    let p_c = p.clamp(1e-12, 1.0 - 1e-12);
    ln_binom_coeff(n, k) + (k as f64) * p_c.ln() + ((n - k) as f64) * (1.0 - p_c).ln()
}

/// Exact Beta-Binomial log-PMF parameterized by mean `mu` and overdispersion `rho`.
#[inline]
pub fn ln_betabinom_pmf(k: u32, n: u32, mu: f64, rho: f64) -> f64 {
    if rho <= 1e-9 {
        return ln_binom_pmf(k, n, mu);
    }
    let mu_c = mu.clamp(1e-9, 1.0 - 1e-9);
    let m = (1.0 - rho) / rho;
    let a = mu_c * m;
    let b = (1.0 - mu_c) * m;
    ln_binom_coeff(n, k)
        + ln_gamma((k as f64) + a)
        + ln_gamma(((n - k) as f64) + b)
        - ln_gamma((n as f64) + a + b)
        - ln_gamma(a)
        - ln_gamma(b)
        + ln_gamma(a + b)
}

#[inline]
fn log_sum_exp2(a: f64, b: f64) -> f64 {
    let m = a.max(b);
    if !m.is_finite() {
        return m;
    }
    m + ((a - m).exp() + (b - m).exp()).ln()
}

#[inline]
fn log_sum_exp3(a: f64, b: f64, c: f64) -> f64 {
    let m = a.max(b).max(c);
    if !m.is_finite() {
        return m;
    }
    m + ((a - m).exp() + (b - m).exp() + (c - m).exp()).ln()
}

/// Precomputed per-site log-likelihoods `[ll_homref, ll_het, ll_homalt, ll_null]` for one covered FP SNP.
#[derive(Copy, Clone, Debug)]
struct SiteLogLiks {
    fp_idx: usize,
    k_alt: u32,
    n: u32,
    ll_homref: f64,
    ll_het: f64,
    ll_homalt: f64,
    ll_null: f64,
}

fn precompute_site_logliks(
    ann: &MmapAnn,
    fp_counts: &[TrackedSiteCounts],
    cfg: &FingerprintConfig,
) -> Vec<SiteLogLiks> {
    let fp_snps = ann.fp_snps();
    let mut out = Vec::new();
    let ln_1_minus_tol = (1.0 - cfg.hom_het_tol).ln();
    let ln_tol = cfg.hom_het_tol.ln();
    let ln_1_minus_drop = (1.0 - cfg.het_dropout_prob).ln();
    let ln_half_drop = (0.5 * cfg.het_dropout_prob).ln();

    for (i, (c, fp)) in fp_counts.iter().zip(fp_snps.iter()).enumerate() {
        let n = c.depth();
        if n < cfg.min_dp {
            continue;
        }
        let k = c.alt_total();
        // Overdispersed Beta-Binomial homozygous emission (rho=0.015) tolerates PCR bursts and
        // 5-20% cross-contamination without collapsing the primary cell line's LOD, while still
        // strongly penalizing true opposite homozygotes (VAF ~ 0.99 vs HomRef).
        let ll_b_ref = ln_betabinom_pmf(k, n, cfg.seq_err.max(0.005), 0.015);
        let ll_b_alt = ln_betabinom_pmf(k, n, 1.0 - cfg.seq_err.max(0.005), 0.015);
        let ll_bb_het = ln_betabinom_pmf(k, n, 0.5, cfg.het_rho);

        let ll_homref = log_sum_exp2(ln_1_minus_tol + ll_b_ref, ln_tol + ll_bb_het);
        let ll_homalt = log_sum_exp2(ln_1_minus_tol + ll_b_alt, ln_tol + ll_bb_het);
        let ll_het = log_sum_exp3(
            ln_1_minus_drop + ll_bb_het,
            ln_half_drop + ll_b_ref,
            ln_half_drop + ll_b_alt,
        );

        let q = (fp.maf as f64).clamp(0.05, 0.50);
        let p_rr = (1.0 - q) * (1.0 - q);
        let p_ra = 2.0 * q * (1.0 - q);
        let p_aa = q * q;
        let ll_null = log_sum_exp3(
            p_rr.ln() + ll_homref,
            p_ra.ln() + ll_het,
            p_aa.ln() + ll_homalt,
        );

        out.push(SiteLogLiks {
            fp_idx: i,
            k_alt: k,
            n,
            ll_homref,
            ll_het,
            ll_homalt,
            ll_null,
        });
    }
    out
}

/// Evaluate a 2-line mixture `(1 - alpha)*A + alpha*B` strictly at `A = HomRef | HomAlt` sites.
fn solve_mixture_for_primary(
    ann: &MmapAnn,
    primary_idx: usize,
    sites: &[SiteLogLiks],
    cfg: &FingerprintConfig,
) -> Option<MixtureCall> {
    let cell_lines = ann.cell_lines();
    let n_lines = cell_lines.len();
    if n_lines < 2 {
        return None;
    }
    let primary_cl = &cell_lines[primary_idx];
    let primary_pid = ann.get_str(primary_cl.patient_id);

    // Collect informative A=Hom sites with DP >= min_hom_dp
    let mut a_hom_sites: Vec<(usize, u32, u32, bool)> = Vec::new(); // (fp_idx, k_alt, n, a_is_hom_alt)
    let mut ll_null_sum = 0.0f64;
    for s in sites {
        if s.n < cfg.min_hom_dp {
            continue;
        }
        match ann.cell_line_genotype(primary_idx, s.fp_idx) {
            CellLineGenotype::HomRef => {
                a_hom_sites.push((s.fp_idx, s.k_alt, s.n, false));
                ll_null_sum += ln_binom_pmf(s.k_alt, s.n, cfg.seq_err);
            }
            CellLineGenotype::HomAlt => {
                a_hom_sites.push((s.fp_idx, s.k_alt, s.n, true));
                ll_null_sum += ln_binom_pmf(s.k_alt, s.n, 1.0 - cfg.seq_err);
            }
            _ => {}
        }
    }
    if a_hom_sites.len() < cfg.min_mixture_loci {
        return None;
    }

    let bic_penalty = 2.0 * (n_lines as f64).ln() + (a_hom_sites.len() as f64).ln();

    // Score every candidate contaminant line B (from a different PatientID) in parallel
    let best: Option<(usize, f64, f64, usize, usize)> = (0..n_lines)
        .into_par_iter()
        .filter_map(|b_idx| {
            if b_idx == primary_idx {
                return None;
            }
            let b_cl = &cell_lines[b_idx];
            if !primary_pid.is_empty() && ann.get_str(b_cl.patient_id) == primary_pid {
                return None;
            }

            // Count informative (B != A) and directionally supporting loci
            let mut informative = 0usize;
            let mut supporting = 0usize;
            for &(fp_idx, k_alt, n, a_is_alt) in &a_hom_sites {
                let gb = ann.cell_line_genotype(b_idx, fp_idx);
                let differs = matches!(
                    (a_is_alt, gb),
                    (false, CellLineGenotype::Het | CellLineGenotype::HomAlt)
                        | (true, CellLineGenotype::Het | CellLineGenotype::HomRef)
                );
                if differs {
                    informative += 1;
                    let minor = if a_is_alt { n - k_alt } else { k_alt };
                    if minor >= 1 && (minor as f64) / (n as f64) >= 0.015 {
                        supporting += 1;
                    }
                }
            }
            if informative < cfg.min_mixture_loci || supporting < cfg.min_mixture_loci {
                return None;
            }

            let eval_alpha = |alpha: f64| -> f64 {
                let mut ll = 0.0f64;
                for &(fp_idx, k_alt, n, a_is_alt) in &a_hom_sites {
                    let gb = ann.cell_line_genotype(b_idx, fp_idx);
                    let p_true = match (a_is_alt, gb) {
                        (false, CellLineGenotype::HomRef | CellLineGenotype::Missing) => 0.0,
                        (false, CellLineGenotype::Het) => 0.5 * alpha,
                        (false, CellLineGenotype::HomAlt) => alpha,
                        (true, CellLineGenotype::HomAlt | CellLineGenotype::Missing) => 1.0,
                        (true, CellLineGenotype::Het) => 1.0 - 0.5 * alpha,
                        (true, CellLineGenotype::HomRef) => 1.0 - alpha,
                    };
                    let p_obs = p_true * (1.0 - cfg.seq_err) + (1.0 - p_true) * cfg.seq_err;
                    ll += ln_binom_pmf(k_alt, n, p_obs);
                }
                ll
            };

            // Coarse grid scan over [0.02, 0.50] followed by golden-section refinement
            let mut best_a = 0.02f64;
            let mut best_ll = f64::NEG_INFINITY;
            for step in 1..=25 {
                let a = (step as f64) * 0.02;
                let ll = eval_alpha(a);
                if ll > best_ll {
                    best_ll = ll;
                    best_a = a;
                }
            }
            let mut lo = (best_a - 0.02).max(0.005);
            let mut hi = (best_a + 0.02).min(0.50);
            let phi = 0.618_033_988_75;
            for _ in 0..16 {
                let m1 = hi - phi * (hi - lo);
                let m2 = lo + phi * (hi - lo);
                if eval_alpha(m1) > eval_alpha(m2) {
                    hi = m2;
                } else {
                    lo = m1;
                }
            }
            let alpha_hat = 0.5 * (lo + hi);
            let ll_hat = eval_alpha(alpha_hat);
            let delta_bic = 2.0 * (ll_hat - ll_null_sum) - bic_penalty;

            if alpha_hat >= cfg.min_mixture_alpha && delta_bic >= cfg.min_mixture_delta_bic {
                Some((b_idx, alpha_hat, delta_bic, supporting, informative))
            } else {
                None
            }
        })
        .reduce_with(|a, b| if a.2 >= b.2 { a } else { b });

    best.map(|(b_idx, alpha, delta_bic, supporting, informative)| {
        let b_cl = &cell_lines[b_idx];
        MixtureCall {
            primary_model_id: ann.get_str(primary_cl.model_id).to_owned(),
            primary_name: ann.get_str(primary_cl.name).to_owned(),
            contaminant_model_id: ann.get_str(b_cl.model_id).to_owned(),
            contaminant_name: ann.get_str(b_cl.name).to_owned(),
            alpha,
            delta_bic,
            supporting_loci: supporting,
            informative_loci: informative,
        }
    })
}

/// Reference-free contamination estimator from minor-allele excess at high-depth homozygous FP SNPs.
pub fn estimate_ref_free_contamination(
    ann: &MmapAnn,
    fp_counts: &[TrackedSiteCounts],
    seq_err: f64,
) -> RefFreeContamReport {
    let fp_snps = ann.fp_snps();
    let mut hom_sites = Vec::new();
    let mut minor_frac_sum = 0.0f64;
    let mut with_minor = 0usize;

    for (c, fp) in fp_counts.iter().zip(fp_snps.iter()) {
        let n = c.depth();
        if n < 20 {
            continue;
        }
        let k = c.alt_total();
        let vaf = (k as f64) / (n as f64);
        if vaf <= 0.20 || vaf >= 0.80 {
            let minor = k.min(n - k);
            let mf = (minor as f64) / (n as f64);
            minor_frac_sum += mf;
            if minor >= 2 && mf >= 0.02 {
                with_minor += 1;
            }
            let q = (fp.maf as f64).clamp(0.05, 0.50);
            // Expected fraction of foreign alleles differing from a homozygous host at MAF q:
            // Under HWE, E[foreign allele != host] = q (if host HomRef) or 1-q (if host HomAlt).
            let p_diff = if vaf <= 0.20 { q } else { 1.0 - q };
            hom_sites.push((minor, n, p_diff));
        }
    }

    if hom_sites.is_empty() {
        return RefFreeContamReport::default();
    }

    // 1D MLE for contamination fraction alpha in [0.0, 0.50]
    let eval_ll = |alpha: f64| -> f64 {
        let mut ll = 0.0f64;
        for &(minor, n, p_diff) in &hom_sites {
            let p_obs = (alpha * p_diff) * (1.0 - seq_err) + (1.0 - alpha * p_diff) * seq_err;
            ll += ln_binom_pmf(minor, n, p_obs);
        }
        ll
    };
    let mut lo = 0.0f64;
    let mut hi = 0.50f64;
    let phi = 0.618_033_988_75;
    for _ in 0..24 {
        let m1 = hi - phi * (hi - lo);
        let m2 = lo + phi * (hi - lo);
        if eval_ll(m1) > eval_ll(m2) {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    let alpha_hat = if eval_ll(0.5 * (lo + hi)) > eval_ll(0.0) + 2.0 {
        0.5 * (lo + hi)
    } else {
        0.0
    };

    RefFreeContamReport {
        estimated_alpha: alpha_hat,
        hom_sites_tested: hom_sites.len(),
        hom_sites_with_minor: with_minor,
        mean_hom_minor_frac: minor_frac_sum / (hom_sites.len() as f64),
    }
}

/// Infer genetic sex from `chrY` male-specific gene TPMs, `XIST` TPM, and `chrX` het-SNP rate.
pub fn infer_genetic_sex<A: AlleleObsStore>(
    idx: &MmapIndex,
    profile: &ProfileResult<A>,
    ann: Option<&MmapAnn>,
) -> SexQcReport {
    const CHRY_MARKERS: &[&str] = &["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "ZFY"];
    // Exclude GRCh38 diploid pseudoautosomal regions PAR1 (<= 2,781,479) and PAR2 (>= 155,701,383)
    const CHRX_NON_PAR_START: u32 = 2_781_480;
    const CHRX_NON_PAR_END: u32 = 155_701_382;
    let mut chry_tpm_sum = 0.0f64;
    let mut xist_tpm = 0.0f64;

    for (gid, g) in idx.genes().iter().enumerate() {
        let gname = idx.get_str(g.gene_name);
        if gname.eq_ignore_ascii_case("XIST") {
            xist_tpm += profile.vbem.gene_tpm[gid];
        } else if CHRY_MARKERS
            .iter()
            .any(|m| gname.eq_ignore_ascii_case(m))
        {
            chry_tpm_sum += profile.vbem.gene_tpm[gid];
        }
    }

    let (mut chrx_het, mut chrx_cov) = (0usize, 0usize);
    if let Some(a) = ann {
        for (c, fp) in profile.fp_counts.iter().zip(a.fp_snps().iter()) {
            if !fp.is_chrx() || c.depth() < 15 {
                continue;
            }
            if !(CHRX_NON_PAR_START..=CHRX_NON_PAR_END).contains(&fp.pos) {
                continue;
            }
            chrx_cov += 1;
            let vaf = (c.alt_total() as f64) / (c.depth() as f64);
            if (0.20..=0.80).contains(&vaf) {
                chrx_het += 1;
            }
        }
    }

    // Fall back to panel-free non-PAR chrX het/(het+hom_alt) whenever `--db` is omitted OR the
    // fingerprint panel covers fewer than 20 non-PAR chrX SNPs (e.g., autosome-only `.lann` panels).
    if chrx_cov < 20 {
        chrx_het = 0;
        chrx_cov = 0;
        let chrx_ids: Vec<u32> = idx
            .chroms()
            .iter()
            .enumerate()
            .filter(|(_, c)| canonical_chrom(idx.get_str(c.name)) == "X")
            .map(|(i, _)| i as u32)
            .collect();
        if !chrx_ids.is_empty() {
            let (clustered_35bp, adar_150bp) = find_clustered_and_editing_keys(idx, profile);
            profile.allele_obs.for_each_summary(4, |key, obs| {
                if clustered_35bp.contains(&key) || adar_150bp.contains(&key) {
                    return;
                }
                let (cid, pos) = unpack_genomic_key(key);
                if !chrx_ids.contains(&cid)
                    || !(CHRX_NON_PAR_START..=CHRX_NON_PAR_END).contains(&pos)
                {
                    return;
                }
                let max_alt = obs.best_cnt;
                if obs.best_uniq_starts < 2 {
                    return;
                }
                let mean_bq = (obs.best_bq_sum as f64) / (max_alt as f64);
                let mean_ed = (obs.best_end_dist_sum as f64) / (max_alt as f64);
                if mean_bq < 25.0 || mean_ed < 8.0 {
                    return;
                }
                let dp = profile.depths.genomic_depth(idx, cid, pos);
                if dp < 20 {
                    return;
                }
                let vaf = (max_alt as f64) / (dp as f64);
                if vaf >= 0.20 {
                    chrx_cov += 1;
                    if vaf <= 0.80 {
                        chrx_het += 1;
                    }
                }
            });
        }
    }

    let chrx_het_rate = if chrx_cov > 0 {
        (chrx_het as f64) / (chrx_cov as f64)
    } else {
        0.0
    };

    let inferred_sex = if chry_tpm_sum >= 5.0 {
        "XY_Male"
    } else if xist_tpm >= 5.0 || (chrx_cov >= 20 && chrx_het_rate >= 0.25) {
        "XX_Female"
    } else if chry_tpm_sum < 1.0 && xist_tpm < 1.0 && chrx_cov >= 20 && chrx_het_rate < 0.12 {
        "XO_or_LOY"
    } else {
        "Indeterminate"
    };

    SexQcReport {
        inferred_sex,
        chry_tpm_sum,
        xist_tpm,
        chrx_het_snps: chrx_het,
        chrx_covered_snps: chrx_cov,
        chrx_het_rate,
    }
}

/// Authenticate a sample against the `.lann` cell-line database (Beta-Binomial LOD + 2-line mixture + sex QC).
pub fn fingerprint_sample<A: AlleleObsStore>(
    idx: &MmapIndex,
    ann: &MmapAnn,
    profile: &ProfileResult<A>,
    cfg: &FingerprintConfig,
) -> SampleFingerprintReport {
    let sex_qc = infer_genetic_sex(idx, profile, Some(ann));
    let ref_free_contam = estimate_ref_free_contamination(ann, &profile.fp_counts, cfg.seq_err);
    let sites = precompute_site_logliks(ann, &profile.fp_counts, cfg);
    let total_fp_snps = ann.fp_snps().len();
    let sites_covered = sites.len();
    let cell_lines = ann.cell_lines();

    if sites_covered < cfg.min_sites_for_call || cell_lines.is_empty() {
        return SampleFingerprintReport {
            status: FingerprintStatus::InsufficientCoverage,
            sites_covered,
            total_fp_snps,
            top_matches: Vec::new(),
            mixture: None,
            ref_free_contam,
            sex_qc,
        };
    }

    let ln10 = 10.0_f64.ln();
    let mut scored: Vec<CellLineMatch> = (0..cell_lines.len())
        .into_par_iter()
        .filter_map(|ci| {
            let mut lod_nat = 0.0f64;
            let mut compared = 0usize;
            let mut concordant = 0usize;
            let mut opp_hom = 0usize;
            let mut opp_tested = 0usize;

            for s in &sites {
                let gt = ann.cell_line_genotype(ci, s.fp_idx);
                let ll = match gt {
                    CellLineGenotype::HomRef => s.ll_homref,
                    CellLineGenotype::Het => s.ll_het,
                    CellLineGenotype::HomAlt => s.ll_homalt,
                    CellLineGenotype::Missing => continue,
                };
                lod_nat += ll - s.ll_null;
                compared += 1;

                let vaf = (s.k_alt as f64) / (s.n as f64);
                let is_concordant = match gt {
                    CellLineGenotype::HomRef => vaf <= 0.15,
                    CellLineGenotype::HomAlt => vaf >= 0.85,
                    CellLineGenotype::Het => true, // LOH/ASE allowed on Het in cancer RNA
                    CellLineGenotype::Missing => false,
                };
                if is_concordant {
                    concordant += 1;
                }
                if s.n >= cfg.min_hom_dp && matches!(gt, CellLineGenotype::HomRef | CellLineGenotype::HomAlt) {
                    opp_tested += 1;
                    if (gt == CellLineGenotype::HomRef && vaf >= 0.85)
                        || (gt == CellLineGenotype::HomAlt && vaf <= 0.15)
                    {
                        opp_hom += 1;
                    }
                }
            }

            if compared == 0 {
                return None;
            }
            let cl = &cell_lines[ci];
            Some(CellLineMatch {
                cell_line_idx: ci,
                model_id: ann.get_str(cl.model_id).to_owned(),
                name: ann.get_str(cl.name).to_owned(),
                patient_id: ann.get_str(cl.patient_id).to_owned(),
                lineage: ann.get_str(cl.lineage).to_owned(),
                synonyms: ann.get_str(cl.synonyms).to_owned(),
                lod_score: lod_nat / ln10,
                concordance: (concordant as f64) / (compared as f64),
                opp_hom_count: opp_hom,
                opp_hom_tested: opp_tested,
                opp_hom_rate: if opp_tested > 0 {
                    (opp_hom as f64) / (opp_tested as f64)
                } else {
                    0.0
                },
                sites_compared: compared,
            })
        })
        .collect();

    scored.sort_by(|a, b| {
        b.lod_score
            .total_cmp(&a.lod_score)
            .then_with(|| a.model_id.cmp(&b.model_id))
    });
    scored.truncate(cfg.top_k.max(1));

    // Check 2-line cross-contamination around the best hit (even when heavy contamination depresses single-line LOD)
    let mixture = scored
        .first()
        .filter(|m| m.lod_score > 0.0 && m.opp_hom_rate <= 0.05)
        .and_then(|top| solve_mixture_for_primary(ann, top.cell_line_idx, &sites, cfg));

    let status = if let Some(top) = scored.first() {
        if mixture.is_some() {
            FingerprintStatus::CrossContaminated
        } else if top.lod_score < 15.0 || top.opp_hom_rate > 0.08 {
            FingerprintStatus::NovelOrUnlisted
        } else if let Some(second) = scored.get(1) {
            if !top.patient_id.is_empty()
                && top.patient_id == second.patient_id
                && (top.lod_score - second.lod_score) < 10.0
            {
                FingerprintStatus::SameDonorSubline
            } else {
                FingerprintStatus::ConfirmedMatch
            }
        } else {
            FingerprintStatus::ConfirmedMatch
        }
    } else {
        FingerprintStatus::NovelOrUnlisted
    };

    SampleFingerprintReport {
        status,
        sites_covered,
        total_fp_snps,
        top_matches: scored,
        mixture,
        ref_free_contam,
        sex_qc,
    }
}

/// Pairwise sample-identity / swap comparison result between two samples in a cohort.
#[derive(Clone, Debug)]
pub struct PairwiseKinshipRow {
    pub sample_a: String,
    pub sample_b: String,
    pub shared_sites: usize,
    pub concordant_sites: usize,
    pub concordance: f64,
    pub hom_both_count: usize,
    pub opp_hom_count: usize,
    pub opp_hom_rate: f64,
    pub relationship: &'static str,
}

/// Shared monotonic donor-identity classifier for `cohort-qc` / `cohort-merge` pairwise kinship.
/// Requires `shared_sites >= 20` AND `hom_both_count > 0` so zero homozygous overlap is never
/// misinterpreted as a `0.0` opposite-homozygote match.
pub fn classify_cohort_relationship(
    shared_sites: usize,
    hom_both_count: usize,
    concordance: f64,
    opp_hom_count: usize,
    opp_hom_rate: f64,
) -> &'static str {
    if shared_sites < 20 || hom_both_count == 0 {
        return "Insufficient_Overlap";
    }
    let swap_supported = opp_hom_rate >= 0.05 && (hom_both_count >= 25 || opp_hom_count >= 2);
    if swap_supported || concordance < 0.50 {
        "Distinct"
    } else if opp_hom_rate <= 0.02 && concordance >= 0.88 {
        "Same_Donor_or_CellLine"
    } else {
        "Related_or_Contaminated"
    }
}

/// Shared monotonic paired-sample donor-identity classifier for `loris compare`.
/// Uses the same `hom_both_count > 0` and monotonic `opp_hom_rate` boundaries (`<= 0.02` same donor,
/// `(0.02, 0.05)` `Related_or_Contaminated`, `>= 0.05` `SAMPLE_SWAP_MISMATCH`) as cohort kinship.
pub fn classify_compare_identity(
    shared_sites: usize,
    hom_both_count: usize,
    concordance: f64,
    opp_hom_count: usize,
    opp_hom_rate: f64,
) -> &'static str {
    if shared_sites < 20 || hom_both_count == 0 {
        return "Insufficient_Shared_Sites";
    }
    let swap_supported = opp_hom_rate >= 0.05 && (hom_both_count >= 25 || opp_hom_count >= 2);
    if swap_supported || concordance < 0.50 {
        "SAMPLE_SWAP_MISMATCH"
    } else if opp_hom_rate <= 0.015 && concordance >= 0.95 {
        "Same_Donor_Confirmed"
    } else if opp_hom_rate <= 0.025 && concordance >= 0.85 {
        "Same_Donor_Subline"
    } else if opp_hom_rate <= 0.025 && concordance >= 0.50 {
        // Severe somatic LOH / FFPE dropout converts AB -> AA/BB (lowering genotype concordance
        // toward ~0.55-0.80) without generating AA vs BB opposite homozygotes.
        "Same_Donor_High_LOH"
    } else {
        "Related_or_Contaminated"
    }
}

/// Compact per-sample expressed SNP genotype vector for panel-free OR panel-based cohort swap QC.
#[derive(Clone, Debug)]
pub struct SampleGenotypeVector {
    pub sample_name: String,
    /// Map from canonical genomic key `((chrom_id << 32) | pos)` -> `(gt_call, vaf, depth)`.
    pub calls: FxHashMap<u64, (CellLineGenotype, f32, u32)>,
}

impl SampleGenotypeVector {
    /// Extract a panel-free expressed SNP genotype vector directly from `ProfileResult`
    /// (retains sites with `DP >= min_dp` where an alt base has `alt_cnt >= 3` and `unique_starts >= 2`,
    /// or `HomRef` calls when evaluated against a cohort union of variable sites).
    pub fn from_profile_panel_free<A: AlleleObsStore>(
        sample_name: impl Into<String>,
        idx: &MmapIndex,
        profile: &ProfileResult<A>,
        min_dp: u32,
    ) -> Self {
        let mut calls = FxHashMap::default();
        profile.allele_obs.for_each_summary(3, |key, obs| {
            let (cid, pos) = unpack_genomic_key(key);
            let best_alt = obs.best_cnt;
            if obs.best_uniq_starts < 2 {
                return;
            }
            let dp = profile.depths.genomic_depth(idx, cid, pos);
            if dp < min_dp {
                return;
            }
            let vaf = (best_alt as f32) / (dp as f32);
            let gt = if vaf >= 0.85 {
                CellLineGenotype::HomAlt
            } else if vaf >= 0.20 {
                CellLineGenotype::Het
            } else {
                return;
            };
            calls.insert(key, (gt, vaf, dp));
        });
        Self {
            sample_name: sample_name.into(),
            calls,
        }
    }

    /// Fill `HomRef` genotypes at every site in `union_keys` that is well-covered (`DP >= min_dp`)
    /// in `profile` without an ALT call, enabling exact opposite-homozygote (`HomRef` vs `HomAlt`)
    /// cohort pairwise comparison even without an external `.lann` SNP panel!
    pub fn backfill_homref_at_sites<A: AlleleObsStore>(
        &mut self,
        idx: &MmapIndex,
        profile: &ProfileResult<A>,
        union_keys: &[u64],
        min_dp: u32,
    ) {
        for &key in union_keys {
            if self.calls.contains_key(&key) {
                continue;
            }
            let (cid, pos) = unpack_genomic_key(key);
            let dp = profile.depths.genomic_depth(idx, cid, pos);
            if dp >= min_dp {
                let alt_max = profile
                    .allele_obs
                    .get_ref_and_counts(key)
                    .map(|(_, c)| c.iter().copied().max().unwrap_or(0))
                    .unwrap_or(0);
                let vaf = (alt_max as f32) / (dp as f32);
                if vaf <= 0.10 {
                    self.calls.insert(key, (CellLineGenotype::HomRef, vaf, dp));
                }
            }
        }
    }

    /// Memory-bounded HomRef backfilling using a `CompactCoverageMask` (`~10 MB` per sample
    /// instead of retaining full `ProfileResult` depth arrays across an entire cohort).
    pub fn backfill_homref_from_mask(
        &mut self,
        idx: &MmapIndex,
        mask: &CompactCoverageMask,
        union_keys: &[u64],
    ) {
        for &key in union_keys {
            if self.calls.contains_key(&key) {
                continue;
            }
            let (cid, pos) = unpack_genomic_key(key);
            if mask.is_covered(idx, cid, pos) {
                self.calls.insert(key, (CellLineGenotype::HomRef, 0.0, 20));
            }
        }
    }
}

/// Emit a compact gzipped per-sample genotype table (`<prefix>.fp_sites.tsv.gz`) for
/// post-hoc scatter/gather cohort kinship merging (`loris cohort-merge`).
///
/// When a `.lann` DB with fingerprint SNPs is loaded, emits all covered panel SNPs (`DP >= min_dp`,
/// including `HomRef = 0`, `Het = 1`, `HomAlt = 2`) for exact opposite-homozygote kinship without
/// retaining per-sample coverage masks. Otherwise falls back to panel-free expressed SNP calls.
pub fn write_fp_sites_tsv_gz<A: AlleleObsStore>(
    path: &Path,
    idx: &MmapIndex,
    ann: Option<&MmapAnn>,
    profile: &ProfileResult<A>,
    min_dp: u32,
) -> Result<usize> {
    let f = File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BufWriter::new(GzEncoder::new(f, Compression::fast()));
    writeln!(w, "Chrom\tPos\tGT\tVAF\tDP")?;
    let mut written = 0usize;

    if let Some(a) = ann.filter(|a| !a.fp_snps().is_empty()) {
        let chroms = a.chroms();
        for (c, fp) in profile.fp_counts.iter().zip(a.fp_snps().iter()) {
            let dp = c.depth();
            if dp < min_dp {
                continue;
            }
            let vaf = (c.alt_total() as f64) / (dp as f64);
            let gt_code: u8 = if vaf <= 0.10 {
                0
            } else if (0.20..=0.80).contains(&vaf) {
                1
            } else if vaf >= 0.85 {
                2
            } else {
                continue;
            };
            let cname = a.get_str(chroms[fp.chrom_id as usize].name);
            writeln!(w, "{cname}\t{}\t{gt_code}\t{vaf:.4}\t{dp}", fp.pos)?;
            written += 1;
        }
    } else {
        let gv = SampleGenotypeVector::from_profile_panel_free("", idx, profile, min_dp.max(20));
        let chroms = idx.chroms();
        let mut items: Vec<(u32, u32, CellLineGenotype, f32, u32)> = gv
            .calls
            .into_iter()
            .map(|(k, (gt, vaf, dp))| {
                let (cid, pos) = unpack_genomic_key(k);
                (cid, pos, gt, vaf, dp)
            })
            .collect();
        items.sort_unstable_by_key(|&(cid, pos, _, _, _)| (cid, pos));
        for (cid, pos, gt, vaf, dp) in items {
            let gt_code: u8 = match gt {
                CellLineGenotype::HomRef => 0,
                CellLineGenotype::Het => 1,
                CellLineGenotype::HomAlt => 2,
                CellLineGenotype::Missing => continue,
            };
            let cname = idx.get_str(chroms[cid as usize].name);
            writeln!(w, "{cname}\t{pos}\t{gt_code}\t{vaf:.4}\t{dp}")?;
            written += 1;
        }
    }

    w.flush()?;
    Ok(written)
}

/// Load a per-sample `.fp_sites.tsv.gz` (or plain TSV) emitted by `loris profile` into a
/// `SampleGenotypeVector`, interning canonical chromosome names into `chrom_intern` so
/// `loris cohort-merge` requires neither `.lidx` nor `.lann`.
pub fn read_fp_sites_tsv_gz(
    path: &Path,
    sample_name: impl Into<String>,
    chrom_intern: &mut FxHashMap<String, u32>,
    min_dp: u32,
) -> Result<SampleGenotypeVector> {
    let mut f = File::open(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    f.seek(SeekFrom::Start(0))?;
    let reader: Box<dyn BufRead> = if n == 2 && magic == [0x1F, 0x8B] {
        Box::new(BufReader::new(MultiGzDecoder::new(BufReader::new(f))))
    } else {
        Box::new(BufReader::new(f))
    };

    let mut calls = FxHashMap::default();
    let mut line = String::new();
    let mut br = reader;
    loop {
        line.clear();
        if br.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("Chrom\t") {
            continue;
        }
        let mut it = s.split('\t');
        let (Some(chrom), Some(pos_s), Some(gt_s), Some(vaf_s), Some(dp_s)) =
            (it.next(), it.next(), it.next(), it.next(), it.next())
        else {
            continue;
        };
        let Ok(pos) = pos_s.parse::<u32>() else {
            continue;
        };
        let Ok(dp) = dp_s.parse::<u32>() else {
            continue;
        };
        if dp < min_dp {
            continue;
        }
        let gt = match gt_s {
            "0" => CellLineGenotype::HomRef,
            "1" => CellLineGenotype::Het,
            "2" => CellLineGenotype::HomAlt,
            _ => continue,
        };
        let vaf = vaf_s.parse::<f32>().unwrap_or(0.0);
        let canon = canonical_chrom(chrom);
        let cid = if let Some(&id) = chrom_intern.get(&canon) {
            id
        } else {
            let id = chrom_intern.len() as u32;
            chrom_intern.insert(canon, id);
            id
        };
        let key = ((cid as u64) << 32) | (pos as u64);
        calls.insert(key, (gt, vaf, dp));
    }

    Ok(SampleGenotypeVector {
        sample_name: sample_name.into(),
        calls,
    })
}

/// Compute all-vs-all pairwise kinship / sample-swap metrics across a cohort of samples (parallelized,
/// deterministic `(i, j)` order).
pub fn compute_cohort_pairwise_kinship(samples: &[SampleGenotypeVector]) -> Vec<PairwiseKinshipRow> {
    (0..samples.len())
        .into_par_iter()
        .map(|i| {
            let a = &samples[i];
            let mut local = Vec::with_capacity(samples.len().saturating_sub(i + 1));
            for b in &samples[i + 1..] {
                let (small, large) = if a.calls.len() <= b.calls.len() {
                    (&a.calls, &b.calls)
                } else {
                    (&b.calls, &a.calls)
                };

                let mut shared = 0usize;
                let mut concordant = 0usize;
                let mut opp_hom = 0usize;
                let mut hom_both = 0usize;

                for (&k, &(ga, _, _)) in small {
                    let Some(&(gb, _, _)) = large.get(&k) else {
                        continue;
                    };
                    if ga == CellLineGenotype::Missing || gb == CellLineGenotype::Missing {
                        continue;
                    }
                    shared += 1;
                    if ga == gb {
                        concordant += 1;
                    }
                    if matches!(ga, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                        && matches!(gb, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                    {
                        hom_both += 1;
                        if ga != gb {
                            opp_hom += 1;
                        }
                    }
                }

                let concordance = if shared > 0 {
                    (concordant as f64) / (shared as f64)
                } else {
                    0.0
                };
                let opp_hom_rate = if hom_both > 0 {
                    (opp_hom as f64) / (hom_both as f64)
                } else {
                    0.0
                };
                let relationship = classify_cohort_relationship(
                    shared,
                    hom_both,
                    concordance,
                    opp_hom,
                    opp_hom_rate,
                );

                local.push(PairwiseKinshipRow {
                    sample_a: a.sample_name.clone(),
                    sample_b: b.sample_name.clone(),
                    shared_sites: shared,
                    concordant_sites: concordant,
                    concordance,
                    hom_both_count: hom_both,
                    opp_hom_count: opp_hom,
                    opp_hom_rate,
                    relationship,
                });
            }
            local
        })
        .collect::<Vec<Vec<PairwiseKinshipRow>>>()
        .into_iter()
        .flatten()
        .collect()
}
