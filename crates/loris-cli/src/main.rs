//! Loris CLI: single-pass zero-BAM genomic profiling directly from bulk RNA-seq FASTQs.

#![deny(unsafe_code)]

use clap::{Parser, Subcommand};
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use langur_core::align::StrandMode;
use langur_core::discover::DiscoverConfig;
use langur_core::index::MmapIndex;
use langur_core::io::QuantConfig;
use langur_core::quant::ApaConfig;
use loris_core::align_filter::DecoyNodeMask;
use loris_core::ase::{call_ase, write_ase_genes_tsv_gz, write_ase_snps_tsv_gz, AseConfig};
use loris_core::cis_splice::{
    call_cis_splice_variants, call_cis_splice_variants_with_jnc, write_cis_splice_tsv_gz,
    CisSpliceConfig,
};
use loris_core::cnv::{
    call_cnv_and_amplicons, write_cnv_amplicons_tsv, write_cnv_arms_tsv, write_cnv_segments_tsv,
    CnvBaseline, CnvConfig, CnvState,
};
use loris_core::compare::{
    compare_profiles, write_compare_ase_tsv_gz, write_compare_deg_tsv_gz,
    write_compare_loh_arms_tsv, write_compare_qc_tsv, write_compare_variants_tsv_gz,
    write_compare_variants_vcf_gz, CompareConfig, CompareVariantClass,
};
use loris_core::fingerprint::{
    compute_cohort_pairwise_kinship, fingerprint_sample, infer_genetic_sex, read_fp_sites_tsv_gz,
    write_fp_sites_tsv_gz, FingerprintConfig, PairwiseKinshipRow, SampleFingerprintReport,
    SampleGenotypeVector, SexQcReport,
};
use loris_core::fusion::{
    extract_fusion_candidates, finalize_fusion_candidates, write_fusions_tsv, FusionConfig,
    StagedFusionCandidates,
};
use loris_core::index_preset::{build_variant_index, variant_grade_index_config};
use loris_core::joint::{
    run_single_pass_joint_compact_deferred, JointDiscoverOptions, JointOptions,
};
use loris_core::lann::{
    bind_lann_to_lidx, build_lann_from_files, BuildDbConfig, LannBinding, MicrobialCategory, MmapAnn,
};
use loris_core::microbial::{
    summarize_microbial, summarize_microbial_with_optional_ann, write_microbial_tsv,
    MicrobialScreenIndex, DEFAULT_MICROBIAL_STRIDE_SHIFT,
};
use loris_core::orf::OrfAnnotator;
use loris_core::pileup::{
    run_single_pass_profile_compact, CompactAlleleObsMap, PendingPostPass, ProfileConfig,
    ProfileResult, TrackedSiteIndex,
};
use loris_core::variants::{
    extract_variant_candidates, finalize_variant_candidates, write_variants_tsv_gz,
    write_variants_vcf_gz, StagedVariantCandidates, VariantCallConfig, VariantSiteSet,
};
use loris_core::xeno::{build_xeno_file, XenoFilterIndex};
use loris_core::{LorisError, Result};
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::Arc;
use std::time::Instant;

#[derive(Parser)]
#[command(
    name = "loris",
    version,
    about = "Single-pass zero-BAM genomic profiling directly from bulk RNA-seq FASTQs"
)]
struct Cli {
    /// Number of worker threads (default: all available logical CPUs).
    #[arg(short = 't', long = "threads", global = true)]
    threads: Option<usize>,

    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Build a variant-grade `.lidx v2` splice-graph index (100% Langur-compatible with tightened decoys).
    Index {
        /// Reference genome FASTA (plain or `.fa.gz`).
        #[arg(long = "fasta")]
        fasta: PathBuf,
        /// Reference GTF2.2 annotation (plain or `.gtf.gz`).
        #[arg(long = "gtf")]
        gtf: PathBuf,
        /// Output `.lidx` path.
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Minimizer k-mer size (odd, 13..=31, default 17).
        #[arg(long = "k", default_value_t = 17)]
        k: usize,
        /// Minimizer window size (default 8).
        #[arg(long = "w", default_value_t = 8)]
        w: usize,
        /// Decoy window padding in bp (variant-grade default: 250).
        #[arg(long = "decoy-pad", default_value_t = 250)]
        decoy_pad: usize,
        /// Minimum distinct CSG-colliding minimizers per decoy cluster (variant-grade default: 2).
        #[arg(long = "decoy-min-hits", default_value_t = 2)]
        decoy_min_hits: usize,
        /// Maximum CSG postings per minimizer eligible to seed decoys (variant-grade default: 128).
        #[arg(long = "decoy-max-csg-occ", default_value_t = 128)]
        decoy_max_csg_occ: usize,
        /// Maximum decoy postings per minimizer (variant-grade default: 64).
        #[arg(long = "max-decoy-occ", default_value_t = 64)]
        max_decoy_occ: usize,
    },

    /// Compile open-license annotation & DepMap/CCLE cell-line fingerprint tracks into a `.lann` v1 mmap DB.
    BuildDb {
        /// Output `.lann` database path.
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Optional `.lidx v2` index to restrict gnomAD/REDIportal tracks to exonic CSG intervals.
        #[arg(long = "index")]
        lidx: Option<PathBuf>,
        /// Optional reference genome FASTA (plain or `.fa.gz`) used with `--index` to populate `±20 bp` intronic splice flanks.
        #[arg(long = "fasta")]
        fasta: Option<PathBuf>,
        /// Optional gnomAD exonic VCF or TSV (`chrom pos ref alt af_popmax`).
        #[arg(long = "gnomad")]
        gnomad: Option<PathBuf>,
        /// Minimum popmax AF for retaining a gnomAD SNP (default: 1e-4).
        #[arg(long = "min-gnomad-af", default_value_t = 1e-4)]
        min_gnomad_af: f32,
        /// Minimum MAF for flagging a common BAF/ASE SNP (default: 0.01).
        #[arg(long = "common-baf-min-af", default_value_t = 0.01)]
        common_baf_min_af: f32,
        /// Optional REDIportal RNA editing table (TSV or `.gz`).
        #[arg(long = "rediportal")]
        rediportal: Option<PathBuf>,
        /// Optional ClinVar VCF (retains Pathogenic / Likely_pathogenic entries).
        #[arg(long = "clinvar")]
        clinvar: Option<PathBuf>,
        /// Optional open-license hotspot TSV (CancerHotspots / CIViC / TSG NMD-rescue).
        #[arg(long = "hotspots")]
        hotspots: Option<PathBuf>,
        /// Optional explicit fingerprint SNP list TSV.
        #[arg(long = "fp-snps")]
        fp_snps: Option<PathBuf>,
        /// Optional DepMap/CCLE cell-line metadata CSV/TSV (`Model.csv`).
        #[arg(long = "cell-lines-meta")]
        cell_lines_meta: Option<PathBuf>,
        /// Optional Cellosaurus synonym / PatientID cluster TSV.
        #[arg(long = "cellosaurus-synonyms")]
        cellosaurus_synonyms: Option<PathBuf>,
        /// Optional cell-line genotype matrix (multi-sample VCF or wide TSV/CSV).
        #[arg(long = "cell-lines-gt")]
        cell_lines_gt: Option<PathBuf>,
        /// Optional custom biological masked regions BED/TSV.
        #[arg(long = "masked-regions")]
        masked_regions: Option<PathBuf>,
        /// Disable built-in GRCh38 imprinted/HLA/Ig/TCR masked regions.
        #[arg(long = "no-builtin-masks")]
        no_builtin_masks: bool,
        /// Keep fingerprint SNPs even if they overlap REDIportal editing sites.
        #[arg(long = "keep-editing-fp-snps")]
        keep_editing_fp_snps: bool,
        /// Optional microbial/viral/cross-species contamination panel manifest TSV
        /// (`Name \t Category \t Accession \t Fasta_Path`).
        #[arg(long = "microbial-manifest")]
        microbial_manifest: Option<PathBuf>,
        /// Log2 hash-subsampling stride for microbial k-mers (default 3 => stride 8 = 12.5% density).
        #[arg(long = "microbial-stride-shift", default_value_t = DEFAULT_MICROBIAL_STRIDE_SHIFT)]
        microbial_stride_shift: u8,
    },

    /// Inspect a `.lann` v1 database and optionally validate REF-base compatibility against a `.lidx v2` index.
    InspectDb {
        /// Path to `.lann` file.
        #[arg(short = 'd', long = "db")]
        db: PathBuf,
        /// Optional `.lidx v2` index to verify chromosome binding and REF-base agreement.
        #[arg(short = 'x', long = "index")]
        lidx: Option<PathBuf>,
    },

    /// Build a compact human-subtracted `.xeno v1` full-transcriptome cross-species read filter
    /// (e.g., full Ensembl `Mus musculus` GRCm39 transcriptome for PDX / MEF-feeder / index-hopping).
    BuildXeno {
        /// One or more non-human reference FASTA files (plain or `.fa.gz`).
        #[arg(long = "fasta", required = true)]
        fasta: Vec<PathBuf>,
        /// Optional human reference genome FASTA (plain or `.fa.gz`) to subtract exact human 25-mers.
        #[arg(long = "human-fasta")]
        human_fasta: Option<PathBuf>,
        /// Optional human `.lidx v2` index to subtract CSG exonic and spliced exon-exon junction 25-mers.
        #[arg(short = 'x', long = "lidx")]
        lidx: Option<PathBuf>,
        /// Species label stored in header (max 28 ASCII bytes, default `Mus_musculus_GRCm39`).
        #[arg(long = "label", default_value = "Mus_musculus_GRCm39")]
        label: String,
        /// Log2 hash-subsampling stride (`3` => 1/8 = 12.5% density, ~20 MB for full mouse cDNA).
        #[arg(long = "stride-shift", default_value_t = DEFAULT_MICROBIAL_STRIDE_SHIFT)]
        stride_shift: u8,
        /// Output `.xeno` file path.
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
    },

    /// Run single-pass zero-BAM genomic profiling (pileup, expressed SNVs, TPMs, sex & cell-line QC).
    Profile {
        /// Path to `.lidx v2` splice-graph index.
        #[arg(short = 'x', long = "index")]
        index: PathBuf,
        /// Optional `.lann v1` companion annotation & cell-line fingerprint DB.
        #[arg(short = 'd', long = "db")]
        db: Option<PathBuf>,
        /// Optional reference GTF2.2 for standalone ORF / protein HGVS / 50-nt EJC NMD + NMD_Escape annotation.
        #[arg(long = "gtf")]
        gtf: Option<PathBuf>,
        /// Optional matched normal VCF/TSV for somatic subtraction.
        #[arg(long = "normal")]
        normal: Option<PathBuf>,
        /// Optional Panel of Normals (PoN) VCF/TSV artifact blacklist.
        #[arg(long = "pon")]
        pon: Option<PathBuf>,
        /// Optional diploid normal/panel gene TPM baseline TSV (plain or `.gz`) for CNV log2-ratio calibration.
        #[arg(long = "cnv-baseline")]
        cnv_baseline: Option<PathBuf>,
        /// R1 (or single-end, or interleaved paired-end) FASTQ file(s): plain, `.fastq.gz`,
        /// comma-separated multi-lane paths (`L1_R1.fq.gz,L2_R1.fq.gz`), or `-` for stdin.
        #[arg(short = '1', long = "r1")]
        r1: PathBuf,
        /// Optional R2 paired-end FASTQ file(s): plain, `.fastq.gz`, or comma-separated multi-lane paths.
        #[arg(short = '2', long = "r2")]
        r2: Option<PathBuf>,
        /// Treat `-1` as an interleaved paired-end FASTQ stream (`R1, R2, R1, R2, ...`; e.g., piped from `sracha fastq --split interleaved -Z --no-gzip`).
        #[arg(long = "interleaved", conflicts_with = "r2")]
        interleaved: bool,
        /// Output file prefix (emits `.qc.tsv`, `.fp_sites.tsv.gz`, `.gene.tpm.tsv.gz`, `.variants.{tsv,vcf}.gz`, etc.).
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Optional explicit sample name for VCF header, `.qc.tsv`, and `cohort-merge` (defaults to `-o` filename).
        #[arg(long = "sample-name")]
        sample_name: Option<String>,
        /// Library strandedness (`auto`, `fr`, `rf`, `unstranded`; default `auto`).
        #[arg(long = "stranded", default_value = "auto")]
        stranded: String,
        /// Minimum Phred base quality (default 20).
        #[arg(long = "min-bq", default_value_t = 20)]
        min_bq: u8,
        /// Minimum total depth for variant calling (default 10).
        #[arg(long = "min-dp", default_value_t = 10)]
        min_dp: u32,
        /// Minimum ALT read count for variant calling (default 3).
        #[arg(long = "min-alt", default_value_t = 3)]
        min_alt: u32,
        /// Minimum VAF for baseline PASS calls (default 0.05; guarded NMD rescue reaches 0.03).
        #[arg(long = "min-vaf", default_value_t = 0.05)]
        min_vaf: f64,
        /// Minimum gnomAD popmax AF to classify non-hotspot SNVs as `Likely_Germline` (default 0.001).
        #[arg(long = "germline-gnomad-af", default_value_t = 0.001)]
        germline_gnomad_af: f32,
        /// Minimum alignment-score margin over paralogs (default 6).
        #[arg(long = "paralog-margin", default_value_t = 6)]
        paralog_margin: i32,
        /// Minimum alignment-score margin over genomic decoys (default 6).
        #[arg(long = "decoy-margin", default_value_t = 6)]
        decoy_margin: i32,
        /// Exclude mapped reads carrying mismatches (`>= 2`) or soft-clips (`>= 8 bp`) that match
        /// `>= 2` human-subtracted cross-species k-mers in `.lann` (e.g., *Mus musculus* PDX/feeder/index-hopping)
        /// before pileup, variants, ASE, and TPM/Langur quantification.
        #[arg(long = "filter-xspecies", default_value_t = false)]
        filter_xspecies: bool,
        /// Optional compact full-transcriptome `.xeno v1` cross-species read filter (built via `loris build-xeno`).
        #[arg(long = "xeno-filter")]
        xeno_filter: Option<PathBuf>,
        /// Optional Langur `quant` output prefix to emit splicing PSI, gene/isoform TPM, junctions,
        /// and library QC (`.psi.gz`, `.gene.tpm.gz`, `.isoform.tpm.gz`, `.jnc.gz`, `.map.gz`, plus
        /// `.apa.gz` with `--apa-bed`) in the exact same single alignment pass.
        #[arg(long = "emit-langur-quant")]
        emit_langur_quant: Option<PathBuf>,
        /// Optional 3'-UTR PAS BED/TSV file for Langur APA quantification (requires `--emit-langur-quant`).
        #[arg(long = "apa-bed")]
        apa_bed: Option<PathBuf>,
        /// Enable Langur 5'-hexamer + GC bias correction when `--emit-langur-quant` is set.
        #[arg(long = "bias-correct", default_value_t = false)]
        bias_correct: bool,
        /// Number of complex-event Gibbs posterior draws for Langur PSI (default 100; 0 disables Gibbs).
        #[arg(long = "gibbs-samples", default_value_t = 100)]
        gibbs_samples: usize,
        /// Optional single-pass novel cryptic splice-junction TSV output (requires `--genome-fasta`; no `.lidx` rebuild).
        #[arg(long = "emit-novel-sj")]
        emit_novel_sj: Option<PathBuf>,
        /// Optional single-pass de novo poly(A) cleavage-site BED output (requires `--genome-fasta`; no `.lidx` rebuild).
        #[arg(long = "emit-novel-pas")]
        emit_novel_pas: Option<PathBuf>,
        /// Reference genome FASTA (ideally with companion `.fai`) for Pass-2 resolution of `--emit-novel-sj` / `--emit-novel-pas`.
        #[arg(long = "genome-fasta")]
        genome_fasta: Option<PathBuf>,
        /// Minimum supporting reads per discovered novel junction/PAS (default 3).
        #[arg(long = "discover-min-reads", default_value_t = 3)]
        discover_min_reads: u32,
    },

    /// Run multi-sample cohort profiling + pairwise sample-swap kinship matrix (mmap `.lidx` once).
    CohortQc {
        /// Path to `.lidx v2` splice-graph index.
        #[arg(short = 'x', long = "index")]
        index: PathBuf,
        /// Optional `.lann v1` companion annotation & cell-line fingerprint DB.
        #[arg(short = 'd', long = "db")]
        db: Option<PathBuf>,
        /// Optional reference GTF2.2 for standalone ORF / protein HGVS / NMD annotation across the cohort.
        #[arg(long = "gtf")]
        gtf: Option<PathBuf>,
        /// Sample sheet TSV (`sample_name \t r1_path [\t r2_path]`).
        #[arg(short = 's', long = "samples")]
        samples: PathBuf,
        /// Output directory.
        #[arg(short = 'o', long = "out-dir")]
        out_dir: PathBuf,
        /// Library strandedness (`auto`, `fr`, `rf`, `unstranded`; default `auto`).
        #[arg(long = "stranded", default_value = "auto")]
        stranded: String,
        /// Minimum depth for panel-free pairwise kinship SNPs (default 15).
        #[arg(long = "kinship-min-dp", default_value_t = 15)]
        kinship_min_dp: u32,
        /// Optional diploid normal/panel gene TPM baseline TSV (plain or `.gz`) for per-sample CNV calling.
        #[arg(long = "cnv-baseline")]
        cnv_baseline: Option<PathBuf>,
        /// Exclude mapped reads matching human-subtracted cross-species k-mers in `.lann` (PDX/feeder/index-hopping).
        #[arg(long = "filter-xspecies", default_value_t = false)]
        filter_xspecies: bool,
        /// Optional compact full-transcriptome `.xeno v1` cross-species read filter (built via `loris build-xeno`).
        #[arg(long = "xeno-filter")]
        xeno_filter: Option<PathBuf>,
    },

    /// Merge distributed `loris profile` outputs into `cohort_summary.tsv`, `cohort_pairwise_kinship.tsv`,
    /// and `cohort_median_baseline.tsv` (scatter/gather without re-reading FASTQs, `.lidx`, or `.lann`).
    CohortMerge {
        /// One or more directories containing `*.qc.tsv`, sample output prefixes, `.qc.tsv` files,
        /// or a manifest text file listing one sample output prefix per line.
        #[arg(short = 'i', long = "inputs", required = true, num_args = 1..)]
        inputs: Vec<PathBuf>,
        /// Output directory for merged cohort tables (`cohort_summary.tsv`, `cohort_pairwise_kinship.tsv`, `cohort_median_baseline.tsv`).
        #[arg(short = 'o', long = "out-dir")]
        out_dir: PathBuf,
        /// Minimum site depth in `.fp_sites.tsv.gz` for pairwise kinship (default 15).
        #[arg(long = "kinship-min-dp", default_value_t = 15)]
        kinship_min_dp: u32,
    },

    /// Compare a Case vs. Control RNA-seq pair (drug-resistant vs. parental cell line, tumor vs. matched normal, or relapse vs. primary).
    Compare {
        /// Path to `.lidx v2` splice-graph index.
        #[arg(short = 'x', long = "index")]
        index: PathBuf,
        /// Optional `.lann v1` companion annotation & cell-line/microbial DB.
        #[arg(short = 'd', long = "db")]
        db: Option<PathBuf>,
        /// Optional reference GTF2.2 for standalone ORF / protein HGVS / NMD annotation.
        #[arg(long = "gtf")]
        gtf: Option<PathBuf>,
        /// Optional Panel of Normals (PoN) VCF/TSV artifact blacklist.
        #[arg(long = "pon")]
        pon: Option<PathBuf>,
        /// Case sample label (e.g., `HCC827_GR` or `Tumor`, default `CASE`).
        #[arg(long = "case-name", default_value = "CASE")]
        case_name: String,
        /// Case R1 (or single-end) FASTQ file.
        #[arg(long = "case-r1")]
        case_r1: PathBuf,
        /// Optional Case R2 paired-end FASTQ file.
        #[arg(long = "case-r2")]
        case_r2: Option<PathBuf>,
        /// Control sample label (e.g., `HCC827_Par` or `Normal`, default `CONTROL`).
        #[arg(long = "control-name", default_value = "CONTROL")]
        control_name: String,
        /// Control R1 (or single-end) FASTQ file.
        #[arg(long = "control-r1")]
        control_r1: PathBuf,
        /// Optional Control R2 paired-end FASTQ file.
        #[arg(long = "control-r2")]
        control_r2: Option<PathBuf>,
        /// Output prefix (emits `.compare.qc.tsv`, `.compare.variants.{tsv,vcf}.gz`, `.compare.loh.arms.tsv`, `.compare.cnv.{arms,segments,amplicons}.tsv`, `.compare.ase.tsv.gz`, `.compare.deg.tsv.gz`).
        #[arg(short = 'o', long = "out")]
        out: PathBuf,
        /// Library strandedness (`auto`, `fr`, `rf`, `unstranded`; default `auto`).
        #[arg(long = "stranded", default_value = "auto")]
        stranded: String,
        /// Minimum Phred base quality (default 20).
        #[arg(long = "min-bq", default_value_t = 20)]
        min_bq: u8,
        /// Minimum total depth for variant calling (default 10).
        #[arg(long = "min-dp", default_value_t = 10)]
        min_dp: u32,
        /// Minimum ALT read count for variant calling (default 3).
        #[arg(long = "min-alt", default_value_t = 3)]
        min_alt: u32,
        /// Minimum VAF for baseline PASS calls (default 0.05).
        #[arg(long = "min-vaf", default_value_t = 0.05)]
        min_vaf: f64,
        /// Minimum gnomAD popmax AF to classify non-hotspot SNVs as `Likely_Germline` (default 0.001).
        #[arg(long = "germline-gnomad-af", default_value_t = 0.001)]
        germline_gnomad_af: f32,
        /// Minimum alignment-score margin over paralogs (default 6).
        #[arg(long = "paralog-margin", default_value_t = 6)]
        paralog_margin: i32,
        /// Minimum alignment-score margin over genomic decoys (default 6).
        #[arg(long = "decoy-margin", default_value_t = 6)]
        decoy_margin: i32,
        /// Exclude mapped reads matching human-subtracted cross-species k-mers in `.lann` (PDX/feeder/index-hopping).
        #[arg(long = "filter-xspecies", default_value_t = false)]
        filter_xspecies: bool,
        /// Optional compact full-transcriptome `.xeno v1` cross-species read filter (built via `loris build-xeno`).
        #[arg(long = "xeno-filter")]
        xeno_filter: Option<PathBuf>,
    },
}

struct CohortSampleSummary {
    sample: String,
    total_reads: u64,
    mapped_pct: f64,
    variant_pass_pct: f64,
    strand: String,
    inferred_sex: String,
    fp_status: String,
    fp_top_match: String,
    fp_top_lod: String,
    fp_mixture: String,
    contam_alpha: String,
    myco_status: String,
    myco_rpm: String,
    top_myco: String,
    viral_hits: String,
    cross_species_hits: String,
    vector_hits: String,
    pass_snvs: usize,
    pass_indels: usize,
    pass_fusions: usize,
    top_fusion: String,
    sig_ase_genes: usize,
    sig_cis_asts: usize,
    altered_cnv_arms: usize,
    focal_amplicons: usize,
    top_amplicon: String,
    elapsed_secs: f64,
}

#[derive(Copy, Clone)]
struct ProfileQcMetrics {
    total_reads: u64,
    mapped_reads: u64,
    variant_pass_reads: u64,
    paralog_filtered_reads: u64,
    decoy_filtered_reads: u64,
    xspecies_filtered_reads: u64,
    overlapping_gene_tie_reads: u64,
    resolved_strand_mode: StrandMode,
    mean_read_len: f64,
    mean_frag_len: Option<f64>,
    allocated_depth_genes: usize,
    elapsed_secs: f64,
}

impl ProfileQcMetrics {
    fn from_profile<A>(profile: &ProfileResult<A>) -> Self {
        Self {
            total_reads: profile.total_reads,
            mapped_reads: profile.mapped_reads,
            variant_pass_reads: profile.variant_pass_reads,
            paralog_filtered_reads: profile.paralog_filtered_reads,
            decoy_filtered_reads: profile.decoy_filtered_reads,
            xspecies_filtered_reads: profile.xspecies_filtered_reads,
            overlapping_gene_tie_reads: profile.overlapping_gene_tie_reads,
            resolved_strand_mode: profile.resolved_strand_mode,
            mean_read_len: profile.mean_read_len,
            mean_frag_len: profile.mean_frag_len,
            allocated_depth_genes: profile.depths.allocated_genes,
            elapsed_secs: profile.elapsed_secs,
        }
    }
}

struct StagedProfileOutputs {
    metrics: ProfileQcMetrics,
    eff_var_cfg: VariantCallConfig,
    staged_variants: StagedVariantCandidates,
    staged_fusions: StagedFusionCandidates,
    fp_rep_opt: Option<SampleFingerprintReport>,
    sex_opt: Option<SexQcReport>,
    ase_null_alt_frac: f64,
    ase_estimated_rho: f64,
    ase_snps_len: usize,
    sig_ase_genes: usize,
    cis_calls_len: usize,
    sig_cis_hits: usize,
    cnv_baseline_mode: &'static str,
    altered_arms: usize,
    cnv_arms_len: usize,
    focal_amps: usize,
    top_amplicon: String,
    has_micro_rep: bool,
    myco_status: String,
    myco_reads: u64,
    myco_rpm: String,
    myco_unique_kmers: usize,
    top_myco: String,
    viral_hits: String,
    cross_species_hits: String,
    vector_hits: String,
}

fn verify_readable_file(path: &Path) -> Result<()> {
    let _ = File::open(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    Ok(())
}

fn drop_profile_parallel<A: Send>(profile: ProfileResult<A>) {
    let ProfileResult {
        allele_obs,
        indel_obs,
        jnc_reach,
        cis_alt_jnc,
        clip_clusters,
        fp_counts,
        microbial,
        fusions,
        depths,
        vbem,
        ..
    } = profile;
    rayon::scope(|s| {
        s.spawn(|_| drop(depths));
        s.spawn(|_| drop(allele_obs));
        s.spawn(|_| {
            drop(indel_obs);
            drop(clip_clusters);
        });
        drop(jnc_reach);
        drop(cis_alt_jnc);
        drop(fp_counts);
        drop(microbial);
        drop(fusions);
        drop(vbem);
    });
}

struct NonOrfTailSummary {
    eff_var_cfg: VariantCallConfig,
    fp_rep_opt: Option<SampleFingerprintReport>,
    sex_opt: Option<SexQcReport>,
    ase_null_alt_frac: f64,
    ase_estimated_rho: f64,
    ase_snps_len: usize,
    sig_ase_genes: usize,
    cis_calls_len: usize,
    sig_cis_hits: usize,
    cnv_baseline_mode: &'static str,
    altered_arms: usize,
    cnv_arms_len: usize,
    focal_amps: usize,
    top_amplicon: String,
    has_micro_rep: bool,
    myco_status: String,
    myco_reads: u64,
    myco_rpm: String,
    myco_unique_kmers: usize,
    top_myco: String,
    viral_hits: String,
    cross_species_hits: String,
    vector_hits: String,
}

fn write_gene_tpm_tsv_gz(
    tpm_path: &Path,
    idx: &MmapIndex,
    profile: &ProfileResult<CompactAlleleObsMap>,
) -> Result<()> {
    let f = File::create(tpm_path)?;
    let mut w = BufWriter::new(GzEncoder::new(f, Compression::fast()));
    writeln!(w, "Gene_ID\tGene_Name\tChrom\tStrand\tCounts\tTPM")?;
    let chroms = idx.chroms();
    for (gid, g) in idx.genes().iter().enumerate() {
        let strand = if g.is_pos_strand() { '+' } else { '-' };
        let cname = idx.get_str(chroms[g.chrom_id as usize].name);
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.3}\t{:.4}",
            idx.get_str(g.gene_id),
            idx.get_str(g.gene_name),
            cname,
            strand,
            profile.vbem.gene_counts[gid],
            profile.vbem.gene_tpm[gid]
        )?;
    }
    w.flush()?;
    Ok(())
}

struct MicroTailSummary {
    has_micro_rep: bool,
    myco_status: String,
    myco_reads: u64,
    myco_rpm: String,
    myco_unique_kmers: usize,
    top_myco: String,
    viral_hits: String,
    cross_species_hits: String,
    vector_hits: String,
}

struct AseCnvTailSummary {
    ase_null_alt_frac: f64,
    ase_estimated_rho: f64,
    ase_snps_len: usize,
    sig_ase_genes: usize,
    cnv_baseline_mode: &'static str,
    altered_arms: usize,
    cnv_arms_len: usize,
    focal_amps: usize,
    top_amplicon: String,
}

/// Run all post-pass stages and file writers that read `ProfileResult` without requiring
/// `OrfAnnotator` or modifying `ProfileResult`, optionally in parallel across the Rayon pool.
#[allow(clippy::too_many_arguments)]
fn run_non_orf_tail_outputs(
    out_prefix: &Path,
    idx: &MmapIndex,
    ann: Option<&MmapAnn>,
    binding: Option<&LannBinding>,
    cnv_baseline: Option<&CnvBaseline>,
    profile: &ProfileResult<CompactAlleleObsMap>,
    pending: Option<&PendingPostPass>,
    var_cfg: &VariantCallConfig,
    split_parallel: bool,
) -> Result<NonOrfTailSummary> {
    let run_micro = || -> Result<MicroTailSummary> {
        let micro_rep_opt = ann.and_then(|a| {
            if a.microbial_taxa().is_empty() || a.microbial_kmers().is_empty() {
                None
            } else {
                Some(summarize_microbial(a, &profile.microbial, profile.total_reads))
            }
        });
        let has_micro_rep = micro_rep_opt.is_some();
        let summary = if let Some(ref mr) = micro_rep_opt {
            let micro_path = PathBuf::from(format!("{}.microbial.tsv", out_prefix.display()));
            write_microbial_tsv(&micro_path, mr)?;
            MicroTailSummary {
                has_micro_rep,
                myco_status: mr.mycoplasma_status.to_owned(),
                myco_reads: mr.mycoplasma_reads,
                myco_rpm: format!("{:.2}", mr.mycoplasma_rpm),
                myco_unique_kmers: mr.mycoplasma_unique_kmers,
                top_myco: mr.top_mycoplasma_species.clone(),
                viral_hits: mr.viral_hits_summary.clone(),
                cross_species_hits: mr.cross_species_hits_summary.clone(),
                vector_hits: mr.vector_hits_summary.clone(),
            }
        } else {
            let vec_mr = summarize_microbial_with_optional_ann(
                None,
                &profile.microbial,
                profile.total_reads,
            );
            if !vec_mr.all_detected.is_empty() {
                let micro_path = PathBuf::from(format!("{}.microbial.tsv", out_prefix.display()));
                write_microbial_tsv(&micro_path, &vec_mr)?;
            }
            MicroTailSummary {
                has_micro_rep,
                myco_status: "NA".to_owned(),
                myco_reads: 0,
                myco_rpm: "NA".to_owned(),
                myco_unique_kmers: 0,
                top_myco: "NA".to_owned(),
                viral_hits: "NA".to_owned(),
                cross_species_hits: "NA".to_owned(),
                vector_hits: vec_mr.vector_hits_summary,
            }
        };
        Ok(summary)
    };

    let run_cis = || -> Result<(usize, usize)> {
        let cis_calls = if let Some(p) = pending {
            let jnc_lookup = p.jnc_reach_lookup();
            call_cis_splice_variants_with_jnc(idx, profile, &jnc_lookup, &CisSpliceConfig::default())
        } else {
            call_cis_splice_variants(idx, profile, &CisSpliceConfig::default())
        };
        let cis_path = PathBuf::from(format!("{}.cis_splice.tsv.gz", out_prefix.display()));
        write_cis_splice_tsv_gz(&cis_path, &cis_calls)?;
        let cis_calls_len = cis_calls.len();
        let sig_cis_hits = cis_calls.iter().filter(|c| c.significant).count();
        Ok((cis_calls_len, sig_cis_hits))
    };

    let run_tpm = || -> Result<()> {
        let tpm_path = PathBuf::from(format!("{}.gene.tpm.tsv.gz", out_prefix.display()));
        write_gene_tpm_tsv_gz(&tpm_path, idx, profile)
    };

    let run_fp = || -> Result<(VariantCallConfig, Option<SampleFingerprintReport>, Option<SexQcReport>)> {
        let mut eff_var_cfg = var_cfg.clone();
        let (fp_rep_opt, sex_opt) = if let Some(a) = ann {
            let fp = fingerprint_sample(idx, a, profile, &FingerprintConfig::default());
            eff_var_cfg.sample_contam_alpha = fp.ref_free_contam.estimated_alpha;
            (Some(fp), None)
        } else {
            (None, Some(infer_genetic_sex(idx, profile, None)))
        };
        let fp_sites_path = PathBuf::from(format!("{}.fp_sites.tsv.gz", out_prefix.display()));
        write_fp_sites_tsv_gz(&fp_sites_path, idx, ann, profile, 10)?;
        Ok((eff_var_cfg, fp_rep_opt, sex_opt))
    };

    let run_ase_cnv = || -> Result<AseCnvTailSummary> {
        let ase_res = call_ase(idx, profile, ann, binding, &AseConfig::default());
        let ase_snps_path = PathBuf::from(format!("{}.ase.snps.tsv.gz", out_prefix.display()));
        let ase_genes_path = PathBuf::from(format!("{}.ase.genes.tsv.gz", out_prefix.display()));

        let write_ase = || -> Result<()> {
            if split_parallel {
                let (s_res, g_res) = rayon::join(
                    || write_ase_snps_tsv_gz(&ase_snps_path, &ase_res),
                    || write_ase_genes_tsv_gz(&ase_genes_path, &ase_res),
                );
                s_res?;
                g_res?;
            } else {
                write_ase_snps_tsv_gz(&ase_snps_path, &ase_res)?;
                write_ase_genes_tsv_gz(&ase_genes_path, &ase_res)?;
            }
            Ok(())
        };

        let run_cnv = || -> Result<(&'static str, usize, usize, usize, String)> {
            let cnv_res = call_cnv_and_amplicons(
                idx,
                profile,
                Some(&ase_res),
                ann,
                binding,
                cnv_baseline,
                &CnvConfig::default(),
            );
            let cnv_seg_path = PathBuf::from(format!("{}.cnv.segments.tsv", out_prefix.display()));
            let cnv_arm_path = PathBuf::from(format!("{}.cnv.arms.tsv", out_prefix.display()));
            let cnv_amp_path = PathBuf::from(format!("{}.cnv.amplicons.tsv", out_prefix.display()));
            write_cnv_segments_tsv(&cnv_seg_path, &cnv_res)?;
            write_cnv_arms_tsv(&cnv_arm_path, &cnv_res)?;
            write_cnv_amplicons_tsv(&cnv_amp_path, &cnv_res)?;
            let cnv_baseline_mode = cnv_res.baseline_mode.as_str();
            let altered_arms = cnv_res
                .arms
                .iter()
                .filter(|a| a.dominant_state != CnvState::Neutral)
                .count();
            let cnv_arms_len = cnv_res.arms.len();
            let focal_amps = cnv_res.amplicons.len();
            let top_amplicon = cnv_res
                .amplicons
                .first()
                .map(|a| format!("{}:{}({:.0}TPM)", a.arm, a.lead_gene, a.lead_tpm))
                .unwrap_or_else(|| "None".to_owned());
            Ok((
                cnv_baseline_mode,
                altered_arms,
                cnv_arms_len,
                focal_amps,
                top_amplicon,
            ))
        };

        let (ase_w_res, cnv_res) = if split_parallel {
            rayon::join(write_ase, run_cnv)
        } else {
            (write_ase(), run_cnv())
        };
        ase_w_res?;
        let (cnv_baseline_mode, altered_arms, cnv_arms_len, focal_amps, top_amplicon) = cnv_res?;
        let ase_null_alt_frac = ase_res.null_alt_frac;
        let ase_estimated_rho = ase_res.estimated_rho;
        let ase_snps_len = ase_res.snps.len();
        let sig_ase_genes = ase_res.genes.iter().filter(|g| g.significant).count();
        Ok(AseCnvTailSummary {
            ase_null_alt_frac,
            ase_estimated_rho,
            ase_snps_len,
            sig_ase_genes,
            cnv_baseline_mode,
            altered_arms,
            cnv_arms_len,
            focal_amps,
            top_amplicon,
        })
    };

    let (micro_res, cis_res, tpm_res, fp_res, ase_cnv_res) = if split_parallel {
        let (ase_cnv_res, (cis_res, (fp_res, (tpm_res, micro_res)))) = rayon::join(
            run_ase_cnv,
            || rayon::join(run_cis, || rayon::join(run_fp, || rayon::join(run_tpm, run_micro))),
        );
        (micro_res, cis_res, tpm_res, fp_res, ase_cnv_res)
    } else {
        let micro_res = run_micro();
        let cis_res = run_cis();
        let tpm_res = run_tpm();
        let fp_res = run_fp();
        let ase_cnv_res = run_ase_cnv();
        (micro_res, cis_res, tpm_res, fp_res, ase_cnv_res)
    };

    let micro = micro_res?;
    let (cis_calls_len, sig_cis_hits) = cis_res?;
    tpm_res?;
    let (eff_var_cfg, fp_rep_opt, sex_opt) = fp_res?;
    let ase_cnv = ase_cnv_res?;

    Ok(NonOrfTailSummary {
        eff_var_cfg,
        fp_rep_opt,
        sex_opt,
        ase_null_alt_frac: ase_cnv.ase_null_alt_frac,
        ase_estimated_rho: ase_cnv.ase_estimated_rho,
        ase_snps_len: ase_cnv.ase_snps_len,
        sig_ase_genes: ase_cnv.sig_ase_genes,
        cis_calls_len,
        sig_cis_hits,
        cnv_baseline_mode: ase_cnv.cnv_baseline_mode,
        altered_arms: ase_cnv.altered_arms,
        cnv_arms_len: ase_cnv.cnv_arms_len,
        focal_amps: ase_cnv.focal_amps,
        top_amplicon: ase_cnv.top_amplicon,
        has_micro_rep: micro.has_micro_rep,
        myco_status: micro.myco_status,
        myco_reads: micro.myco_reads,
        myco_rpm: micro.myco_rpm,
        myco_unique_kmers: micro.myco_unique_kmers,
        top_myco: micro.top_myco,
        viral_hits: micro.viral_hits,
        cross_species_hits: micro.cross_species_hits,
        vector_hits: micro.vector_hits,
    })
}

fn assemble_staged_outputs(
    metrics: ProfileQcMetrics,
    staged_variants: StagedVariantCandidates,
    staged_fusions: StagedFusionCandidates,
    tail: NonOrfTailSummary,
) -> StagedProfileOutputs {
    StagedProfileOutputs {
        metrics,
        eff_var_cfg: tail.eff_var_cfg,
        staged_variants,
        staged_fusions,
        fp_rep_opt: tail.fp_rep_opt,
        sex_opt: tail.sex_opt,
        ase_null_alt_frac: tail.ase_null_alt_frac,
        ase_estimated_rho: tail.ase_estimated_rho,
        ase_snps_len: tail.ase_snps_len,
        sig_ase_genes: tail.sig_ase_genes,
        cis_calls_len: tail.cis_calls_len,
        sig_cis_hits: tail.sig_cis_hits,
        cnv_baseline_mode: tail.cnv_baseline_mode,
        altered_arms: tail.altered_arms,
        cnv_arms_len: tail.cnv_arms_len,
        focal_amps: tail.focal_amps,
        top_amplicon: tail.top_amplicon,
        has_micro_rep: tail.has_micro_rep,
        myco_status: tail.myco_status,
        myco_reads: tail.myco_reads,
        myco_rpm: tail.myco_rpm,
        myco_unique_kmers: tail.myco_unique_kmers,
        top_myco: tail.top_myco,
        viral_hits: tail.viral_hits,
        cross_species_hits: tail.cross_species_hits,
        vector_hits: tail.vector_hits,
    }
}

/// Execute all post-pass stages that read `ProfileResult` without requiring `OrfAnnotator`,
/// staging raw variant and fusion candidates so the caller can drop `ProfileResult` before
/// loading `OrfAnnotator` from `--gtf`.
#[allow(clippy::too_many_arguments)]
fn stage_non_orf_profile_outputs(
    out_prefix: &Path,
    idx: &MmapIndex,
    ann: Option<&MmapAnn>,
    binding: Option<&LannBinding>,
    normal_set: Option<&VariantSiteSet>,
    pon_set: Option<&VariantSiteSet>,
    cnv_baseline: Option<&CnvBaseline>,
    profile: &mut ProfileResult<CompactAlleleObsMap>,
    mut pending: Option<PendingPostPass>,
    var_cfg: &VariantCallConfig,
    eager_release: bool,
) -> Result<StagedProfileOutputs> {
    if let Some(parent) = out_prefix.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }

    let mut metrics = ProfileQcMetrics::from_profile(profile);

    // 1. Solve deferred VBEM first (right after streaming-only indices were dropped and before
    //    assembling any large post-pass hash maps) so `ec_shards` and `ecs` are freed early.
    if let Some(ref mut p) = pending {
        let t_vbem = Instant::now();
        profile.vbem = p.solve_vbem(idx);
        metrics.elapsed_secs += t_vbem.elapsed().as_secs_f64();
        p.take_deferred_maps(profile);
    }

    let split_parallel = rayon::current_num_threads() > 1;
    let ((staged_fusions, staged_variants), tail_res) = if split_parallel {
        rayon::join(
            || {
                rayon::join(
                    || extract_fusion_candidates(idx, &profile.fusions, &FusionConfig::default()),
                    || {
                        extract_variant_candidates(
                            idx,
                            profile,
                            ann,
                            binding,
                            normal_set,
                            pon_set,
                            var_cfg,
                        )
                    },
                )
            },
            || {
                run_non_orf_tail_outputs(
                    out_prefix,
                    idx,
                    ann,
                    binding,
                    cnv_baseline,
                    profile,
                    pending.as_ref(),
                    var_cfg,
                    true,
                )
            },
        )
    } else {
        let sf = extract_fusion_candidates(idx, &profile.fusions, &FusionConfig::default());
        let sv = extract_variant_candidates(
            idx,
            profile,
            ann,
            binding,
            normal_set,
            pon_set,
            var_cfg,
        );
        let tr = run_non_orf_tail_outputs(
            out_prefix,
            idx,
            ann,
            binding,
            cnv_baseline,
            profile,
            pending.as_ref(),
            var_cfg,
            false,
        );
        ((sf, sv), tr)
    };

    if eager_release {
        profile.microbial = Default::default();
        profile.fusions = Default::default();
        profile.cis_alt_jnc = Default::default();
        profile.jnc_reach = Default::default();
        profile.fp_counts = Vec::new();
        if let Some(mut p) = pending {
            p.drop_jnc_reach();
        }
    }

    let tail = tail_res?;
    Ok(assemble_staged_outputs(metrics, staged_variants, staged_fusions, tail))
}

/// Complete ORF annotation for staged variants and fusions, and emit `.variants.*`,
/// `.fusions.tsv`, `.qc.tsv`, and `.fingerprint.tsv`.
fn finish_orf_profile_outputs(
    out_prefix: &Path,
    sample_name_override: Option<&str>,
    idx: &MmapIndex,
    orf: Option<&OrfAnnotator>,
    staged: StagedProfileOutputs,
) -> Result<(CohortSampleSummary, String)> {
    let StagedProfileOutputs {
        metrics,
        eff_var_cfg,
        staged_variants,
        staged_fusions,
        fp_rep_opt,
        sex_opt,
        ase_null_alt_frac,
        ase_estimated_rho,
        ase_snps_len,
        sig_ase_genes,
        cis_calls_len,
        sig_cis_hits,
        cnv_baseline_mode,
        altered_arms,
        cnv_arms_len,
        focal_amps,
        top_amplicon,
        has_micro_rep,
        myco_status,
        myco_reads,
        myco_rpm,
        myco_unique_kmers,
        top_myco,
        viral_hits,
        cross_species_hits,
        vector_hits,
    } = staged;

    let sample_name = sample_name_override
        .filter(|s| !s.trim().is_empty())
        .or_else(|| out_prefix.file_name().and_then(|s| s.to_str()))
        .unwrap_or("SAMPLE");

    // 1. Finalize ORF-annotated variants & fusions -> `.variants.{tsv,vcf}.gz` & `.fusions.tsv`
    let calls = finalize_variant_candidates(idx, staged_variants, orf, &eff_var_cfg);
    let tsv_path = PathBuf::from(format!("{}.variants.tsv.gz", out_prefix.display()));
    let vcf_path = PathBuf::from(format!("{}.variants.vcf.gz", out_prefix.display()));
    let fusions_path = PathBuf::from(format!("{}.fusions.tsv", out_prefix.display()));
    let ((tsv_res, vcf_res), fusion_res) = rayon::join(
        || {
            rayon::join(
                || write_variants_tsv_gz(&tsv_path, &calls),
                || write_variants_vcf_gz(&vcf_path, sample_name, idx, &calls),
            )
        },
        || -> Result<(usize, String)> {
            let fusion_calls = finalize_fusion_candidates(staged_fusions, orf);
            write_fusions_tsv(&fusions_path, &fusion_calls)?;
            let pass_fusions = fusion_calls.iter().filter(|f| f.is_pass()).count();
            let top_fusion = fusion_calls
                .iter()
                .find(|f| f.is_pass())
                .map(|f| {
                    format!(
                        "{}-{}({}s/{}p,{})",
                        f.gene_5p, f.gene_3p, f.split_reads, f.spanning_pairs, f.reading_frame
                    )
                })
                .unwrap_or_else(|| "None".to_owned());
            Ok((pass_fusions, top_fusion))
        },
    );
    tsv_res?;
    vcf_res?;
    let (pass_fusions, top_fusion) = fusion_res?;

    let emitted_total = calls.len();
    let pass_snvs = calls.iter().filter(|c| c.is_pass() && !c.is_indel).count();
    let pass_indels = calls.iter().filter(|c| c.is_pass() && c.is_indel).count();
    drop(calls);

    // 3. Sex QC + optional Cell-Line Fingerprinting report (`<prefix>.qc.tsv` & `<prefix>.fingerprint.tsv`)
    let qc_path = PathBuf::from(format!("{}.qc.tsv", out_prefix.display()));
    let summary_line;
    let summary_row;
    {
        let mut w = BufWriter::new(File::create(&qc_path)?);
        let mapped_pct = if metrics.total_reads > 0 {
            100.0 * (metrics.mapped_reads as f64) / (metrics.total_reads as f64)
        } else {
            0.0
        };
        let pass_pct = if metrics.total_reads > 0 {
            100.0 * (metrics.variant_pass_reads as f64) / (metrics.total_reads as f64)
        } else {
            0.0
        };

        if let Some(fp_rep) = fp_rep_opt {
            let top_name = fp_rep
                .top_matches
                .first()
                .map(|m| m.name.as_str())
                .unwrap_or("NA");
            let top_lod = fp_rep
                .top_matches
                .first()
                .map(|m| format!("{:.2}", m.lod_score))
                .unwrap_or_else(|| "NA".to_owned());
            let mix_str = fp_rep
                .mixture
                .as_ref()
                .map(|m| format!("{}:{:.3}", m.contaminant_name, m.alpha))
                .unwrap_or_else(|| "None".to_owned());

            writeln!(
                w,
                "Metric\tValue\n\
                 Sample_Name\t{}\n\
                 Total_Reads\t{}\n\
                 Mapped_Reads\t{} ({:.2}%)\n\
                 Variant_Pass_Reads\t{} ({:.2}%)\n\
                 Paralog_Filtered\t{}\n\
                 Decoy_Filtered\t{}\n\
                 XSpecies_Filtered\t{}\n\
                 Overlapping_Gene_Ties\t{}\n\
                 Resolved_Strand\t{}\n\
                 Mean_Read_Len\t{:.1}\n\
                 Mean_Frag_Len\t{}\n\
                 Allocated_Depth_Genes\t{}\n\
                 Emitted_Variants\t{} (PASS_SNVs={} PASS_Indels={})\n\
                 PASS_Fusions\t{} (top={})\n\
                 ASE_Null_P0_Rho\t{:.4} / {:.4} (het_SNPs={} sig_genes={})\n\
                 Cis_Splice_Tests\t{} (sig_ASTS={})\n\
                 CNV_Baseline_Mode\t{} (altered_arms={}/{} focal_amplicons={})\n\
                 Top_Amplicon\t{}\n\
                 Inferred_Sex\t{}\n\
                 ChrY_TPM_Sum\t{:.2}\n\
                 XIST_TPM\t{:.2}\n\
                 ChrX_Het_Rate\t{:.4} ({}/{})\n\
                 FP_Status\t{}\n\
                 FP_Sites_Covered\t{}/{}\n\
                 FP_Top_Match\t{}\n\
                 FP_Top_LOD\t{}\n\
                 FP_Mixture\t{}\n\
                 RefFree_Contam_Alpha\t{:.4}\n\
                 Mycoplasma_Status\t{}\n\
                 Mycoplasma_Reads\t{}\n\
                 Mycoplasma_RPM\t{}\n\
                 Mycoplasma_Unique_Kmers\t{}\n\
                 Top_Mycoplasma_Species\t{}\n\
                 Viral_Hits\t{}\n\
                 Cross_Species_Hits\t{}\n\
                 Vector_Hits\t{}\n\
                 Elapsed_Secs\t{:.2}",
                sample_name,
                metrics.total_reads,
                metrics.mapped_reads,
                mapped_pct,
                metrics.variant_pass_reads,
                pass_pct,
                metrics.paralog_filtered_reads,
                metrics.decoy_filtered_reads,
                metrics.xspecies_filtered_reads,
                metrics.overlapping_gene_tie_reads,
                metrics.resolved_strand_mode.short_code(),
                metrics.mean_read_len,
                metrics
                    .mean_frag_len
                    .map(|v| format!("{v:.1}"))
                    .unwrap_or_else(|| "NA".to_owned()),
                metrics.allocated_depth_genes,
                emitted_total,
                pass_snvs,
                pass_indels,
                pass_fusions,
                top_fusion,
                ase_null_alt_frac,
                ase_estimated_rho,
                ase_snps_len,
                sig_ase_genes,
                cis_calls_len,
                sig_cis_hits,
                cnv_baseline_mode,
                altered_arms,
                cnv_arms_len,
                focal_amps,
                top_amplicon,
                fp_rep.sex_qc.inferred_sex,
                fp_rep.sex_qc.chry_tpm_sum,
                fp_rep.sex_qc.xist_tpm,
                fp_rep.sex_qc.chrx_het_rate,
                fp_rep.sex_qc.chrx_het_snps,
                fp_rep.sex_qc.chrx_covered_snps,
                fp_rep.status.as_str(),
                fp_rep.sites_covered,
                fp_rep.total_fp_snps,
                top_name,
                top_lod,
                mix_str,
                fp_rep.ref_free_contam.estimated_alpha,
                myco_status,
                myco_reads,
                myco_rpm,
                myco_unique_kmers,
                top_myco,
                viral_hits,
                cross_species_hits,
                vector_hits,
                metrics.elapsed_secs,
            )?;

            let fp_path = PathBuf::from(format!("{}.fingerprint.tsv", out_prefix.display()));
            let mut fw = BufWriter::new(File::create(&fp_path)?);
            writeln!(
                fw,
                "Rank\tModel_ID\tCell_Line\tPatient_ID\tLineage\tSynonyms\tLOD\tConcordance\tOpp_Hom\tOpp_Hom_Rate\tSites_Compared\tStatus"
            )?;
            for (rank, m) in fp_rep.top_matches.iter().enumerate() {
                writeln!(
                    fw,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.4}\t{}\t{:.4}\t{}\t{}",
                    rank + 1,
                    m.model_id,
                    m.name,
                    m.patient_id,
                    m.lineage,
                    m.synonyms,
                    m.lod_score,
                    m.concordance,
                    m.opp_hom_count,
                    m.opp_hom_rate,
                    m.sites_compared,
                    fp_rep.status.as_str(),
                )?;
            }
            fw.flush()?;

            summary_row = CohortSampleSummary {
                sample: sample_name.to_owned(),
                total_reads: metrics.total_reads,
                mapped_pct,
                variant_pass_pct: pass_pct,
                strand: metrics.resolved_strand_mode.short_code().to_owned(),
                inferred_sex: fp_rep.sex_qc.inferred_sex.to_owned(),
                fp_status: fp_rep.status.as_str().to_owned(),
                fp_top_match: top_name.to_owned(),
                fp_top_lod: top_lod.clone(),
                fp_mixture: mix_str.clone(),
                contam_alpha: format!("{:.4}", fp_rep.ref_free_contam.estimated_alpha),
                myco_status: myco_status.clone(),
                myco_rpm: myco_rpm.clone(),
                top_myco: top_myco.clone(),
                viral_hits: viral_hits.clone(),
                cross_species_hits: cross_species_hits.clone(),
                vector_hits: vector_hits.clone(),
                pass_snvs,
                pass_indels,
                pass_fusions,
                top_fusion: top_fusion.clone(),
                sig_ase_genes,
                sig_cis_asts: sig_cis_hits,
                altered_cnv_arms: altered_arms,
                focal_amplicons: focal_amps,
                top_amplicon,
                elapsed_secs: metrics.elapsed_secs,
            };

            let micro_tag = if has_micro_rep {
                format!(
                    " myco={}({}RPM) virus={} xspec={} vec={}",
                    myco_status, myco_rpm, viral_hits, cross_species_hits, vector_hits
                )
            } else if vector_hits != "None" {
                format!(" vec={}", vector_hits)
            } else {
                String::new()
            };
            summary_line = format!(
                "sex={} fp={} ({} LOD={}) mix={}{} pass_snvs={} pass_indels={} fusions={} ase_genes={} cis_asts={} cnv_arms={} amps={}",
                fp_rep.sex_qc.inferred_sex,
                fp_rep.status.as_str(),
                top_name,
                top_lod,
                mix_str,
                micro_tag,
                pass_snvs,
                pass_indels,
                pass_fusions,
                sig_ase_genes,
                sig_cis_hits,
                altered_arms,
                focal_amps,
            );
        } else {
            let sex = sex_opt.expect("sex_opt populated when ann is None");
            writeln!(
                w,
                "Metric\tValue\n\
                 Sample_Name\t{}\n\
                 Total_Reads\t{}\n\
                 Mapped_Reads\t{} ({:.2}%)\n\
                 Variant_Pass_Reads\t{} ({:.2}%)\n\
                 Paralog_Filtered\t{}\n\
                 Decoy_Filtered\t{}\n\
                 XSpecies_Filtered\t{}\n\
                 Overlapping_Gene_Ties\t{}\n\
                 Resolved_Strand\t{}\n\
                 Mean_Read_Len\t{:.1}\n\
                 Mean_Frag_Len\t{}\n\
                 Allocated_Depth_Genes\t{}\n\
                 Emitted_Variants\t{} (PASS_SNVs={} PASS_Indels={})\n\
                 PASS_Fusions\t{} (top={})\n\
                 ASE_Null_P0_Rho\t{:.4} / {:.4} (het_SNPs={} sig_genes={})\n\
                 Cis_Splice_Tests\t{} (sig_ASTS={})\n\
                 CNV_Baseline_Mode\t{} (altered_arms={}/{} focal_amplicons={})\n\
                 Top_Amplicon\t{}\n\
                 Inferred_Sex\t{}\n\
                 ChrY_TPM_Sum\t{:.2}\n\
                 XIST_TPM\t{:.2}\n\
                 ChrX_Het_Rate\t{:.4} ({}/{})\n\
                 Vector_Hits\t{}\n\
                 Elapsed_Secs\t{:.2}",
                sample_name,
                metrics.total_reads,
                metrics.mapped_reads,
                mapped_pct,
                metrics.variant_pass_reads,
                pass_pct,
                metrics.paralog_filtered_reads,
                metrics.decoy_filtered_reads,
                metrics.xspecies_filtered_reads,
                metrics.overlapping_gene_tie_reads,
                metrics.resolved_strand_mode.short_code(),
                metrics.mean_read_len,
                metrics
                    .mean_frag_len
                    .map(|v| format!("{v:.1}"))
                    .unwrap_or_else(|| "NA".to_owned()),
                metrics.allocated_depth_genes,
                emitted_total,
                pass_snvs,
                pass_indels,
                pass_fusions,
                top_fusion,
                ase_null_alt_frac,
                ase_estimated_rho,
                ase_snps_len,
                sig_ase_genes,
                cis_calls_len,
                sig_cis_hits,
                cnv_baseline_mode,
                altered_arms,
                cnv_arms_len,
                focal_amps,
                top_amplicon,
                sex.inferred_sex,
                sex.chry_tpm_sum,
                sex.xist_tpm,
                sex.chrx_het_rate,
                sex.chrx_het_snps,
                sex.chrx_covered_snps,
                vector_hits,
                metrics.elapsed_secs,
            )?;
            let vec_tag = if vector_hits != "None" {
                format!(" vec={}", vector_hits)
            } else {
                String::new()
            };
            summary_row = CohortSampleSummary {
                sample: sample_name.to_owned(),
                total_reads: metrics.total_reads,
                mapped_pct,
                variant_pass_pct: pass_pct,
                strand: metrics.resolved_strand_mode.short_code().to_owned(),
                inferred_sex: sex.inferred_sex.to_owned(),
                fp_status: "NoDB".to_owned(),
                fp_top_match: "NA".to_owned(),
                fp_top_lod: "NA".to_owned(),
                fp_mixture: "NA".to_owned(),
                contam_alpha: "NA".to_owned(),
                myco_status,
                myco_rpm,
                top_myco,
                viral_hits,
                cross_species_hits,
                vector_hits,
                pass_snvs,
                pass_indels,
                pass_fusions,
                top_fusion: top_fusion.clone(),
                sig_ase_genes,
                sig_cis_asts: sig_cis_hits,
                altered_cnv_arms: altered_arms,
                focal_amplicons: focal_amps,
                top_amplicon,
                elapsed_secs: metrics.elapsed_secs,
            };
            summary_line = format!(
                "sex={} (chrY={:.1} XIST={:.1} chrX_het={:.2}){} pass_snvs={} pass_indels={} fusions={} ase_genes={} cis_asts={} cnv_arms={} amps={}",
                sex.inferred_sex,
                sex.chry_tpm_sum,
                sex.xist_tpm,
                sex.chrx_het_rate,
                vec_tag,
                pass_snvs,
                pass_indels,
                pass_fusions,
                sig_ase_genes,
                sig_cis_hits,
                altered_arms,
                focal_amps,
            );
        }
        w.flush()?;
    }

    Ok((summary_row, summary_line))
}

#[allow(clippy::too_many_arguments)]
fn write_profile_outputs(
    out_prefix: &Path,
    sample_name_override: Option<&str>,
    idx: &MmapIndex,
    ann: Option<&MmapAnn>,
    binding: Option<&LannBinding>,
    orf: Option<&OrfAnnotator>,
    normal_set: Option<&VariantSiteSet>,
    pon_set: Option<&VariantSiteSet>,
    cnv_baseline: Option<&CnvBaseline>,
    profile: &mut ProfileResult<CompactAlleleObsMap>,
    var_cfg: &VariantCallConfig,
) -> Result<(CohortSampleSummary, String)> {
    let staged = stage_non_orf_profile_outputs(
        out_prefix,
        idx,
        ann,
        binding,
        normal_set,
        pon_set,
        cnv_baseline,
        profile,
        None,
        var_cfg,
        false,
    )?;
    finish_orf_profile_outputs(out_prefix, sample_name_override, idx, orf, staged)
}

fn write_cohort_summary_tsv(path: &Path, summaries: &[CohortSampleSummary]) -> Result<()> {
    let mut sw = BufWriter::new(File::create(path)?);
    writeln!(
        sw,
        "Sample\tTotal_Reads\tMapped_Pct\tVariant_Pass_Pct\tStrand\tInferred_Sex\tFP_Status\tFP_Top_Match\tFP_LOD\tFP_Mixture\tContam_Alpha\tMycoplasma_Status\tMycoplasma_RPM\tTop_Mycoplasma\tViral_Hits\tCross_Species_Hits\tVector_Hits\tPASS_SNVs\tPASS_Indels\tPASS_Fusions\tTop_Fusion\tSig_ASE_Genes\tSig_Cis_ASTS\tAltered_CNV_Arms\tFocal_Amplicons\tTop_Amplicon\tElapsed_Secs"
    )?;
    for r in summaries {
        writeln!(
            sw,
            "{}\t{}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}",
            r.sample,
            r.total_reads,
            r.mapped_pct,
            r.variant_pass_pct,
            r.strand,
            r.inferred_sex,
            r.fp_status,
            r.fp_top_match,
            r.fp_top_lod,
            r.fp_mixture,
            r.contam_alpha,
            r.myco_status,
            r.myco_rpm,
            r.top_myco,
            r.viral_hits,
            r.cross_species_hits,
            r.vector_hits,
            r.pass_snvs,
            r.pass_indels,
            r.pass_fusions,
            r.top_fusion,
            r.sig_ase_genes,
            r.sig_cis_asts,
            r.altered_cnv_arms,
            r.focal_amplicons,
            r.top_amplicon,
            r.elapsed_secs,
        )?;
    }
    sw.flush()?;
    Ok(())
}

fn write_cohort_baseline_tsv(path: &Path, med_base: &CnvBaseline) -> Result<()> {
    let mut bw = BufWriter::new(File::create(path)?);
    writeln!(bw, "Gene_ID\tMedian_TPM")?;
    let mut keys: Vec<&String> = med_base.gene_tpm.keys().collect();
    keys.sort_unstable();
    for k in keys {
        writeln!(bw, "{}\t{:.4}", k, med_base.gene_tpm[k])?;
    }
    bw.flush()?;
    Ok(())
}

fn write_cohort_kinship_tsv(path: &Path, kinship: &[PairwiseKinshipRow]) -> Result<()> {
    let mut kw = BufWriter::new(File::create(path)?);
    writeln!(
        kw,
        "Sample_A\tSample_B\tShared_Sites\tConcordant\tConcordance\tOpp_Hom\tOpp_Hom_Rate\tRelationship"
    )?;
    for row in kinship {
        writeln!(
            kw,
            "{}\t{}\t{}\t{}\t{:.4}\t{}\t{:.4}\t{}",
            row.sample_a,
            row.sample_b,
            row.shared_sites,
            row.concordant_sites,
            row.concordance,
            row.opp_hom_count,
            row.opp_hom_rate,
            row.relationship,
        )?;
    }
    kw.flush()?;
    Ok(())
}

fn resolve_cohort_merge_prefixes(inputs: &[PathBuf]) -> Result<Vec<PathBuf>> {
    let mut prefixes: Vec<PathBuf> = Vec::new();
    let mut seen: FxHashSet<PathBuf> = FxHashSet::default();
    let mut push_unique = |p: PathBuf| {
        if seen.insert(p.clone()) {
            prefixes.push(p);
        }
    };

    for inp in inputs {
        if inp.is_dir() {
            let mut dir_prefixes = Vec::new();
            for ent in std::fs::read_dir(inp)? {
                let path = ent?.path();
                if let Some(s) = path.to_str() {
                    if let Some(stem) = s.strip_suffix(".qc.tsv") {
                        if !stem.ends_with(".compare") {
                            dir_prefixes.push(PathBuf::from(stem));
                        }
                    }
                }
            }
            dir_prefixes.sort();
            for p in dir_prefixes {
                push_unique(p);
            }
        } else if let Some(stem) = inp.to_str().and_then(|s| s.strip_suffix(".qc.tsv")) {
            push_unique(PathBuf::from(stem));
        } else if PathBuf::from(format!("{}.qc.tsv", inp.display())).exists() {
            push_unique(inp.clone());
        } else if inp.is_file() {
            // Treat as a manifest file with one sample output prefix (or `.qc.tsv` path) per line.
            let txt = std::fs::read_to_string(inp)?;
            for line in txt.lines() {
                let s = line.trim();
                if s.is_empty()
                    || s.starts_with('#')
                    || s.eq_ignore_ascii_case("prefix")
                    || s.eq_ignore_ascii_case("sample")
                {
                    continue;
                }
                let col = s.split('\t').next().unwrap_or(s).trim();
                let stem = col.strip_suffix(".qc.tsv").unwrap_or(col);
                if !stem.is_empty() {
                    push_unique(PathBuf::from(stem));
                }
            }
        } else {
            return Err(LorisError::InvalidParam(format!(
                "cohort-merge input not found (neither directory, prefix with .qc.tsv, nor manifest file): {}",
                inp.display()
            )));
        }
    }
    Ok(prefixes)
}

fn extract_paren_pct(s: &str) -> f64 {
    if let Some(start) = s.find('(') {
        if let Some(end) = s[start + 1..].find('%') {
            return s[start + 1..start + 1 + end].trim().parse::<f64>().unwrap_or(0.0);
        }
    }
    0.0
}

fn extract_kv_usize(s: &str, key: &str) -> usize {
    if let Some(idx) = s.find(key) {
        let rest = &s[idx + key.len()..];
        let num_str: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
        return num_str.parse::<usize>().unwrap_or(0);
    }
    0
}

fn parse_qc_tsv_to_summary(qc_path: &Path, fallback_sample: &str) -> Result<CohortSampleSummary> {
    let txt = std::fs::read_to_string(qc_path).map_err(|source| LorisError::IoPath {
        path: qc_path.to_path_buf(),
        source,
    })?;
    let mut kv: FxHashMap<&str, &str> = FxHashMap::default();
    for line in txt.lines() {
        let s = line.trim();
        if s.is_empty() || s.starts_with("Metric\t") {
            continue;
        }
        if let Some((k, v)) = s.split_once('\t') {
            kv.insert(k.trim(), v.trim());
        }
    }

    let get = |k: &str, default: &str| -> String {
        kv.get(k).copied().unwrap_or(default).to_owned()
    };

    let emitted_val = kv.get("Emitted_Variants").copied().unwrap_or("");
    let fusions_val = kv.get("PASS_Fusions").copied().unwrap_or("");
    let pass_fusions = fusions_val
        .split_whitespace()
        .next()
        .and_then(|t| t.parse::<usize>().ok())
        .unwrap_or(0);
    let top_fusion = fusions_val
        .find("top=")
        .map(|i| {
            let rest = &fusions_val[i + 4..];
            rest.strip_suffix(')').unwrap_or(rest).to_owned()
        })
        .unwrap_or_else(|| "None".to_owned());

    let ase_val = kv.get("ASE_Null_P0_Rho").copied().unwrap_or("");
    let cis_val = kv.get("Cis_Splice_Tests").copied().unwrap_or("");
    let cnv_val = kv.get("CNV_Baseline_Mode").copied().unwrap_or("");

    Ok(CohortSampleSummary {
        sample: get("Sample_Name", fallback_sample),
        total_reads: kv
            .get("Total_Reads")
            .and_then(|v| v.parse::<u64>().ok())
            .unwrap_or(0),
        mapped_pct: extract_paren_pct(kv.get("Mapped_Reads").copied().unwrap_or("")),
        variant_pass_pct: extract_paren_pct(kv.get("Variant_Pass_Reads").copied().unwrap_or("")),
        strand: get("Resolved_Strand", "U"),
        inferred_sex: get("Inferred_Sex", "Indeterminate"),
        fp_status: get("FP_Status", "NoDB"),
        fp_top_match: get("FP_Top_Match", "NA"),
        fp_top_lod: get("FP_Top_LOD", "NA"),
        fp_mixture: get("FP_Mixture", "NA"),
        contam_alpha: get("RefFree_Contam_Alpha", "NA"),
        myco_status: get("Mycoplasma_Status", "NA"),
        myco_rpm: get("Mycoplasma_RPM", "NA"),
        top_myco: get("Top_Mycoplasma_Species", "NA"),
        viral_hits: get("Viral_Hits", "NA"),
        cross_species_hits: get("Cross_Species_Hits", "NA"),
        vector_hits: get("Vector_Hits", "None"),
        pass_snvs: extract_kv_usize(emitted_val, "PASS_SNVs="),
        pass_indels: extract_kv_usize(emitted_val, "PASS_Indels="),
        pass_fusions,
        top_fusion,
        sig_ase_genes: extract_kv_usize(ase_val, "sig_genes="),
        sig_cis_asts: extract_kv_usize(cis_val, "sig_ASTS="),
        altered_cnv_arms: extract_kv_usize(cnv_val, "altered_arms="),
        focal_amplicons: extract_kv_usize(cnv_val, "focal_amplicons="),
        top_amplicon: get("Top_Amplicon", "None"),
        elapsed_secs: kv
            .get("Elapsed_Secs")
            .and_then(|v| v.parse::<f64>().ok())
            .unwrap_or(0.0),
    })
}

fn read_gene_tpm_file(path: &Path) -> Result<Vec<(String, String, f64)>> {
    let mut f = File::open(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    f.seek(SeekFrom::Start(0))?;
    let mut br: Box<dyn BufRead> = if n == 2 && magic == [0x1F, 0x8B] {
        Box::new(BufReader::new(MultiGzDecoder::new(BufReader::new(f))))
    } else {
        Box::new(BufReader::new(f))
    };

    let mut out = Vec::new();
    let mut line = String::new();
    loop {
        line.clear();
        if br.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with("Gene_ID\t") {
            continue;
        }
        let mut it = s.split('\t');
        let (Some(gid), Some(gname), Some(_chrom), Some(_strand), Some(_cnt), Some(tpm_s)) = (
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
        ) else {
            continue;
        };
        if let Ok(tpm) = tpm_s.parse::<f64>() {
            out.push((gid.to_owned(), gname.to_owned(), tpm));
        }
    }
    Ok(out)
}

fn run(cli: Cli) -> Result<()> {
    if let Some(t) = cli.threads {
        if t > 0 {
            let _ = rayon::ThreadPoolBuilder::new()
                .num_threads(t)
                .build_global();
        }
    }

    match cli.command {
        Commands::Index {
            fasta,
            gtf,
            out,
            k,
            w,
            decoy_pad,
            decoy_min_hits,
            decoy_max_csg_occ,
            max_decoy_occ,
        } => {
            if !(13..=31).contains(&k) || k % 2 == 0 {
                return Err(LorisError::InvalidParam(format!(
                    "invalid --k value {k} (expected odd integer in 13..=31)"
                )));
            }
            if w == 0 || w > 64 {
                return Err(LorisError::InvalidParam(format!(
                    "invalid --w value {w} (expected integer in 1..=64)"
                )));
            }
            let mut cfg = variant_grade_index_config();
            cfg.minimizer_k = k;
            cfg.minimizer_w = w;
            cfg.decoy_window_pad = decoy_pad;
            cfg.decoy_min_cluster_hits = decoy_min_hits;
            cfg.decoy_max_csg_occ = decoy_max_csg_occ;
            cfg.max_decoy_occ = max_decoy_occ;

            let stats = build_variant_index(&fasta, &gtf, &out, &cfg)?;
            println!(
                "Built variant-grade .lidx v2: {} ({:.2} MB) | chroms={} genes={} nodes={} decoys={} keys={}",
                out.display(),
                (stats.file_size_bytes as f64) / (1024.0 * 1024.0),
                stats.num_chroms,
                stats.num_genes,
                stats.num_nodes,
                stats.num_decoys,
                stats.num_min_keys,
            );
        }

        Commands::BuildDb {
            out,
            lidx,
            fasta,
            gnomad,
            min_gnomad_af,
            common_baf_min_af,
            rediportal,
            clinvar,
            hotspots,
            fp_snps,
            cell_lines_meta,
            cellosaurus_synonyms,
            cell_lines_gt,
            masked_regions,
            no_builtin_masks,
            keep_editing_fp_snps,
            microbial_manifest,
            microbial_stride_shift,
        } => {
            let cfg = BuildDbConfig {
                lidx_path: lidx,
                fasta_path: fasta,
                gnomad_path: gnomad,
                min_gnomad_af,
                common_baf_min_af,
                rediportal_path: rediportal,
                clinvar_path: clinvar,
                hotspots_path: hotspots,
                fp_snps_path: fp_snps,
                cell_lines_meta_path: cell_lines_meta,
                cellosaurus_synonyms_path: cellosaurus_synonyms,
                cell_lines_gt_path: cell_lines_gt,
                masked_regions_path: masked_regions,
                include_builtin_grch38_masks: !no_builtin_masks,
                purge_editing_fp_snps: !keep_editing_fp_snps,
                microbial_manifest_path: microbial_manifest,
                microbial_stride_shift,
                ..BuildDbConfig::default()
            };
            let stats = build_lann_from_files(&out, &cfg)?;
            println!(
                "Built .lann v1: {} ({:.2} MB) | chroms={} gnomad={} (common_baf={}) redi={} hotspots={} fp_snps={} (purged_editing={}) cell_lines={} masks={} flanks={} microbial_taxa={} microbial_kmers={} (human_subtracted={})",
                out.display(),
                (stats.file_size_bytes as f64) / (1024.0 * 1024.0),
                stats.num_chroms,
                stats.num_gnomad_snps,
                stats.num_common_baf_snps,
                stats.num_redi_sites,
                stats.num_hotspots,
                stats.num_fp_snps,
                stats.num_fp_snps_purged_editing,
                stats.num_cell_lines,
                stats.num_masked_regions,
                stats.num_splice_flanks,
                stats.num_microbial_taxa,
                stats.num_microbial_kmers,
                stats.num_microbial_kmers_subtracted_human,
            );
        }

        Commands::InspectDb { db, lidx } => {
            let ann = MmapAnn::open(&db)?;
            let h = ann.header();
            println!(
                "Loris .lann v{} ({:.2} MB) | chroms={} gnomad={} redi={} hotspots={} fp_snps={} cell_lines={} masks={} flanks={} microbial_taxa={} microbial_kmers={} (k={} stride={})",
                h.format_version,
                (ann.file_size_bytes() as f64) / (1024.0 * 1024.0),
                h.num_chroms,
                h.num_gnomad_snps,
                h.num_redi_sites,
                h.num_hotspots,
                h.num_fp_snps,
                h.num_cell_lines,
                h.num_masked_regions,
                h.num_splice_flanks,
                h.num_microbial_taxa,
                h.num_microbial_kmers,
                ann.microbial_k(),
                1u32 << ann.microbial_stride_shift().min(12),
            );
            if !ann.microbial_taxa().is_empty() {
                for t in ann.microbial_taxa() {
                    println!(
                        "  microbial_taxon: {} [{}] ({}) indexed_kmers={}",
                        ann.get_str(t.name),
                        MicrobialCategory::from_u32(t.category).as_str(),
                        ann.get_str(t.accession),
                        t.indexed_kmers,
                    );
                }
            }
            if let Some(lp) = lidx {
                let idx = MmapIndex::open_no_decoys(&lp)?;
                let binding = bind_lann_to_lidx(&ann, &idx)?;
                let matched_chroms = binding.ann_to_lidx_chrom.iter().filter(|x| x.is_some()).count();
                println!(
                    "Index binding OK: matched_chroms={}/{} | ref_sites_checked={} ref_mismatches={}",
                    matched_chroms,
                    h.num_chroms,
                    binding.ref_sites_checked,
                    binding.ref_sites_mismatched,
                );
            }
        }

        Commands::BuildXeno {
            fasta,
            human_fasta,
            lidx,
            label,
            stride_shift,
            out,
        } => {
            let t0 = Instant::now();
            let sum = build_xeno_file(
                &fasta,
                human_fasta.as_deref(),
                lidx.as_deref(),
                &label,
                stride_shift,
                &out,
            )?;
            println!(
                "Built .xeno v1 in {:.2}s: {} ({:.2} MB) | label={} stride={} raw_kmers={} human_subtracted={} retained_kmers={}",
                t0.elapsed().as_secs_f64(),
                out.display(),
                (sum.file_bytes as f64) / 1_048_576.0,
                sum.label,
                1u32 << sum.stride_shift,
                sum.raw_candidate_kmers,
                sum.human_subtracted,
                sum.retained_kmers,
            );
        }

        Commands::Profile {
            index,
            db,
            gtf,
            normal,
            pon,
            cnv_baseline,
            r1,
            r2,
            interleaved,
            out,
            sample_name,
            stranded,
            min_bq,
            min_dp,
            min_alt,
            min_vaf,
            germline_gnomad_af,
            paralog_margin,
            decoy_margin,
            filter_xspecies,
            xeno_filter,
            emit_langur_quant,
            apa_bed,
            bias_correct,
            gibbs_samples,
            emit_novel_sj,
            emit_novel_pas,
            genome_fasta,
            discover_min_reads,
        } => {
            if !min_vaf.is_finite() || !(0.0..=1.0).contains(&min_vaf) {
                return Err(LorisError::InvalidParam(format!(
                    "invalid --min-vaf value {min_vaf} (expected finite value in 0.0..=1.0)"
                )));
            }
            if !germline_gnomad_af.is_finite() || !(0.0..=1.0).contains(&germline_gnomad_af) {
                return Err(LorisError::InvalidParam(format!(
                    "invalid --germline-gnomad-af value {germline_gnomad_af} (expected finite value in 0.0..=1.0)"
                )));
            }
            if paralog_margin < 0 || decoy_margin < 0 {
                return Err(LorisError::InvalidParam(format!(
                    "invalid alignment margins (--paralog-margin={paralog_margin}, --decoy-margin={decoy_margin}; expected >= 0)"
                )));
            }
            let strand_mode = StrandMode::parse_keyword(&stranded).ok_or_else(|| {
                LorisError::InvalidParam(format!(
                    "invalid --stranded value '{stranded}' (expected auto|fr|rf|unstranded)"
                ))
            })?;
            if apa_bed.is_some() && emit_langur_quant.is_none() {
                return Err(LorisError::InvalidParam(
                    "--apa-bed requires --emit-langur-quant <prefix>".into(),
                ));
            }
            if (emit_novel_sj.is_some() || emit_novel_pas.is_some()) && genome_fasta.is_none() {
                return Err(LorisError::InvalidParam(
                    "--emit-novel-sj / --emit-novel-pas requires --genome-fasta <path>".into(),
                ));
            }
            if let Some(ref gp) = gtf {
                verify_readable_file(gp)?;
            }
            if let Some(ref np) = normal {
                verify_readable_file(np)?;
            }
            if let Some(ref pp) = pon {
                verify_readable_file(pp)?;
            }
            if let Some(ref bp) = cnv_baseline {
                verify_readable_file(bp)?;
            }
            if let Some(ref ap) = apa_bed {
                verify_readable_file(ap)?;
            }
            if let Some(ref fa) = genome_fasta {
                verify_readable_file(fa)?;
            }
            let (idx_res, (ann_res, xeno_res)) = rayon::join(
                || MmapIndex::open(&index),
                || {
                    rayon::join(
                        || db.as_ref().map(|p| MmapAnn::open(p)).transpose(),
                        || {
                            xeno_filter
                                .as_ref()
                                .map(|xp| XenoFilterIndex::open(xp).map(Arc::new))
                                .transpose()
                        },
                    )
                },
            );
            let idx = idx_res?;
            let ann_opt = ann_res?;
            let (decoy_mask, (bind_tracked_res, microbial_screen)) = rayon::join(
                || DecoyNodeMask::build(&idx),
                || {
                    rayon::join(
                        || -> Result<(Option<LannBinding>, TrackedSiteIndex)> {
                            if let Some(ref ann) = ann_opt {
                                let binding = bind_lann_to_lidx(ann, &idx)?;
                                let tr = TrackedSiteIndex::build(&idx, ann, &binding);
                                Ok((Some(binding), tr))
                            } else {
                                Ok((None, TrackedSiteIndex::empty()))
                            }
                        },
                        || MicrobialScreenIndex::from_ann(ann_opt.as_ref()),
                    )
                },
            );
            let (binding_opt, tracked) = bind_tracked_res?;
            let xeno_idx = xeno_res?;
            let mut cfg = ProfileConfig {
                r1: r1.clone(),
                r2: r2.clone(),
                interleaved,
                min_bq,
                paralog_margin,
                decoy_margin,
                filter_xspecies,
                xeno_filter: xeno_idx,
                ..ProfileConfig::default()
            };
            cfg.align.strand_mode = strand_mode;

            let n_threads = rayon::current_num_threads().max(1);
            let joint_quant = emit_langur_quant.map(|q_prefix| {
                let mut qcfg = QuantConfig {
                    r1: r1.clone(),
                    r2: r2.clone(),
                    interleaved,
                    out_prefix: q_prefix,
                    index_label: index
                        .file_name()
                        .and_then(|s| s.to_str())
                        .unwrap_or("graph.lidx")
                        .to_owned(),
                    bias_correct,
                    chunk_size: 16_384,
                    chunks_per_wave: n_threads.clamp(4, 16),
                    ..QuantConfig::default()
                };
                qcfg.align.strand_mode = strand_mode;
                qcfg.events.gibbs_samples = gibbs_samples;
                if let Some(ref pas_path) = apa_bed {
                    qcfg.apa = ApaConfig {
                        enabled: true,
                        pas_bed: Some(pas_path.clone()),
                        ..ApaConfig::default()
                    };
                }
                qcfg
            });
            let joint_discover = if emit_novel_sj.is_some() || emit_novel_pas.is_some() {
                Some(JointDiscoverOptions {
                    genome_fasta: genome_fasta.expect("validated above"),
                    sj_out: emit_novel_sj,
                    pas_out: emit_novel_pas.clone(),
                    config: DiscoverConfig {
                        strand_mode,
                        min_reads: discover_min_reads,
                        discover_pas: emit_novel_pas.is_some(),
                        ..DiscoverConfig::default()
                    },
                })
            } else {
                None
            };
            let joint_opts = JointOptions {
                quant: joint_quant,
                discover: joint_discover,
            };

            let (mut profile, mut pending_vbem, mut pending_joint) =
                run_single_pass_joint_compact_deferred(
                    &idx,
                    &decoy_mask,
                    &tracked,
                    Some(&microbial_screen),
                    &cfg,
                    &joint_opts,
                )?;
            // Streaming-only pre-pass indices are never read in post-pass; drop immediately.
            drop(microbial_screen);
            drop(tracked);
            drop(decoy_mask);

            if let Some(parent) = out.parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent)?;
                }
            }

            let normal_opt = if let Some(ref np) = normal {
                Some(VariantSiteSet::load(np)?)
            } else {
                None
            };
            let pon_opt = if let Some(ref pp) = pon {
                Some(VariantSiteSet::load(pp)?)
            } else {
                None
            };
            let cnv_base_opt = if let Some(ref bp) = cnv_baseline {
                Some(CnvBaseline::from_tsv(bp)?)
            } else {
                None
            };
            let var_cfg = VariantCallConfig {
                min_dp,
                min_alt,
                min_vaf,
                germline_gnomad_af,
                ..VariantCallConfig::default()
            };

            let mut metrics = ProfileQcMetrics::from_profile(&profile);
            // 1. Solve deferred VBEM first so `ec_shards` and `ecs` are freed early before
            //    assembling the remaining sharded maps.
            {
                let t_vbem = Instant::now();
                profile.vbem = pending_vbem.solve_vbem(&idx);
                metrics.elapsed_secs += t_vbem.elapsed().as_secs_f64();
            }
            pending_vbem.take_deferred_maps(&mut profile);

            // 2. Stage raw variant and fusion candidates concurrently so `OrfAnnotator::from_gtf_for_loci`
            //    can overlap with all independent non-ORF post-pass stages, file writers, and cleanup.
            let (staged_fusions, staged_variants) = rayon::join(
                || extract_fusion_candidates(&idx, &profile.fusions, &FusionConfig::default()),
                || {
                    extract_variant_candidates(
                        &idx,
                        &profile,
                        ann_opt.as_ref(),
                        binding_opt.as_ref(),
                        normal_opt.as_ref(),
                        pon_opt.as_ref(),
                        &var_cfg,
                    )
                },
            );
            profile.fusions = Default::default();
            profile.indel_obs = Default::default();
            profile.clip_clusters = Default::default();
            drop(normal_opt);
            drop(pon_opt);

            let (tail, orf_opt) = if let Some(ref gp) = gtf {
                if rayon::current_num_threads() > 1 {
                    let split_tail = rayon::current_num_threads() >= 3;
                    let mut tail_slot: Option<Result<NonOrfTailSummary>> = None;
                    let mut orf_slot: Option<Result<OrfAnnotator>> = None;
                    rayon::in_place_scope(|s| {
                        let tail_out = &mut tail_slot;
                        let idx_ref = &idx;
                        let out_ref = &out;
                        let var_cfg_ref = &var_cfg;
                        s.spawn(move |_| {
                            let res = run_non_orf_tail_outputs(
                                out_ref,
                                idx_ref,
                                ann_opt.as_ref(),
                                binding_opt.as_ref(),
                                cnv_base_opt.as_ref(),
                                &profile,
                                Some(&pending_vbem),
                                var_cfg_ref,
                                split_tail,
                            );
                            drop_profile_parallel(profile);
                            drop(pending_vbem);
                            drop(cnv_base_opt);
                            drop(binding_opt);
                            drop(ann_opt);
                            *tail_out = Some(res);
                        });
                        // Calling thread remains outside the Rayon pool (`current_thread_index().is_none()`),
                        // enabling pipelined `.gtf.gz` decompression + parallel slab parsing while Rayon
                        // workers concurrently finish the non-ORF tail and release `ProfileResult`.
                        orf_slot = Some(OrfAnnotator::from_gtf_for_loci(
                            gp,
                            &idx,
                            &staged_variants,
                            &staged_fusions,
                        ));
                    });
                    let tail = tail_slot.expect("non-orf post-pass task ran")?;
                    let orf = orf_slot.expect("orf load ran")?;
                    (tail, Some(orf))
                } else {
                    let res = run_non_orf_tail_outputs(
                        &out,
                        &idx,
                        ann_opt.as_ref(),
                        binding_opt.as_ref(),
                        cnv_base_opt.as_ref(),
                        &profile,
                        Some(&pending_vbem),
                        &var_cfg,
                        false,
                    );
                    drop_profile_parallel(profile);
                    drop(pending_vbem);
                    drop(cnv_base_opt);
                    drop(binding_opt);
                    drop(ann_opt);
                    let tail = res?;
                    let orf = OrfAnnotator::from_gtf_for_loci(
                        gp,
                        &idx,
                        &staged_variants,
                        &staged_fusions,
                    )?;
                    (tail, Some(orf))
                }
            } else {
                let split_tail = rayon::current_num_threads() > 1;
                let res = run_non_orf_tail_outputs(
                    &out,
                    &idx,
                    ann_opt.as_ref(),
                    binding_opt.as_ref(),
                    cnv_base_opt.as_ref(),
                    &profile,
                    Some(&pending_vbem),
                    &var_cfg,
                    split_tail,
                );
                drop_profile_parallel(profile);
                drop(pending_vbem);
                drop(cnv_base_opt);
                drop(binding_opt);
                drop(ann_opt);
                (res?, None)
            };

            let staged = assemble_staged_outputs(metrics, staged_variants, staged_fusions, tail);
            let (_, summary) = finish_orf_profile_outputs(
                &out,
                sample_name.as_deref(),
                &idx,
                orf_opt.as_ref(),
                staged,
            )?;
            drop(orf_opt);
            println!(
                "Loris profile done in {:.2}s | reads={} mapped={:.1}% variant_pass={:.1}% (paralog_drop={} decoy_drop={} xsp_drop={} overlap_ties={}) strand={} | {}",
                metrics.elapsed_secs,
                metrics.total_reads,
                100.0 * (metrics.mapped_reads as f64) / (metrics.total_reads.max(1) as f64),
                100.0 * (metrics.variant_pass_reads as f64) / (metrics.total_reads.max(1) as f64),
                metrics.paralog_filtered_reads,
                metrics.decoy_filtered_reads,
                metrics.xspecies_filtered_reads,
                metrics.overlapping_gene_tie_reads,
                metrics.resolved_strand_mode.short_code(),
                summary,
            );
            // Run Langur post-passes sequentially AFTER all Loris heap is released so Peak #2 never overlaps.
            if let Some(qsum) = pending_joint.finish_quant(&idx)? {
                println!(
                    "Langur quant (joint) done | events={} apa_genes={} strand={} (vbem={:.2}s events={:.2}s write={:.2}s)",
                    qsum.num_events,
                    qsum.num_apa_genes,
                    qsum.resolved_strand_mode.short_code(),
                    qsum.vbem_secs,
                    qsum.events_secs,
                    qsum.write_secs,
                );
            }
            if let Some((jncs, pas, dsum)) = pending_joint.finish_discover(&idx)? {
                println!(
                    "Langur discover (joint) done | novel_sj={} novel_pas={} (clips={} polya={} pass2={:.2}s)",
                    jncs.len(),
                    pas.len(),
                    dsum.boundary_clips_collected,
                    dsum.polya_clips_collected,
                    dsum.pass2_secs,
                );
            }
        }

        Commands::CohortQc {
            index,
            db,
            gtf,
            samples,
            out_dir,
            stranded,
            kinship_min_dp,
            cnv_baseline,
            filter_xspecies,
            xeno_filter,
        } => {
            let strand_mode = StrandMode::parse_keyword(&stranded).ok_or_else(|| {
                LorisError::InvalidParam(format!(
                    "invalid --stranded value '{stranded}' (expected auto|fr|rf|unstranded)"
                ))
            })?;
            std::fs::create_dir_all(&out_dir)?;

            let idx = MmapIndex::open(&index)?;
            let decoy_mask = DecoyNodeMask::build(&idx);
            let (ann_opt, binding_opt, tracked) = if let Some(ref db_path) = db {
                let ann = MmapAnn::open(db_path)?;
                let binding = bind_lann_to_lidx(&ann, &idx)?;
                let tr = TrackedSiteIndex::build(&idx, &ann, &binding);
                (Some(ann), Some(binding), tr)
            } else {
                (None, None, TrackedSiteIndex::empty())
            };

            let sheet = std::fs::read_to_string(&samples)?;
            let mut entries: Vec<(String, PathBuf, Option<PathBuf>)> = Vec::new();
            for line in sheet.lines() {
                let s = line.trim();
                if s.is_empty() || s.starts_with('#') {
                    continue;
                }
                let cols: Vec<&str> = s.split('\t').collect();
                if cols.len() < 2
                    || cols[0].eq_ignore_ascii_case("sample")
                    || cols[0].eq_ignore_ascii_case("sample_name")
                    || cols[0].eq_ignore_ascii_case("sample_id")
                {
                    continue;
                }
                let name = cols[0].trim().to_owned();
                let r1 = PathBuf::from(cols[1].trim());
                let r2 = cols.get(2).filter(|c| !c.trim().is_empty()).map(|c| PathBuf::from(c.trim()));
                entries.push((name, r1, r2));
            }

            let orf_opt = if let Some(ref gp) = gtf {
                Some(OrfAnnotator::from_gtf(gp, &idx)?)
            } else {
                None
            };
            let cnv_base_opt = if let Some(ref bp) = cnv_baseline {
                Some(CnvBaseline::from_tsv(bp)?)
            } else {
                None
            };
            let mut cov_masks = Vec::with_capacity(entries.len());
            let mut gt_vecs: Vec<SampleGenotypeVector> = Vec::with_capacity(entries.len());
            let mut cohort_tpms: Vec<Vec<f64>> = Vec::with_capacity(entries.len());
            let mut cohort_summaries: Vec<CohortSampleSummary> = Vec::with_capacity(entries.len());

            let xeno_idx = match xeno_filter {
                Some(ref xp) => Some(Arc::new(XenoFilterIndex::open(xp)?)),
                None => None,
            };
            let microbial_screen = MicrobialScreenIndex::from_ann(ann_opt.as_ref());
            for (name, r1, r2) in entries {
                let mut cfg = ProfileConfig {
                    r1,
                    r2,
                    filter_xspecies,
                    xeno_filter: xeno_idx.clone(),
                    ..ProfileConfig::default()
                };
                cfg.align.strand_mode = strand_mode;
                let mut profile = run_single_pass_profile_compact(
                    &idx,
                    &decoy_mask,
                    &tracked,
                    Some(&microbial_screen),
                    &cfg,
                )?;
                let prefix = out_dir.join(&name);
                let (srow, summary) = write_profile_outputs(
                    &prefix,
                    Some(name.as_str()),
                    &idx,
                    ann_opt.as_ref(),
                    binding_opt.as_ref(),
                    orf_opt.as_ref(),
                    None,
                    None,
                    cnv_base_opt.as_ref(),
                    &mut profile,
                    &VariantCallConfig::default(),
                )?;
                cohort_summaries.push(srow);
                println!(
                    "[{name}] {:.2}s | reads={} mapped={:.1}% pass={:.1}% strand={} | {}",
                    profile.elapsed_secs,
                    profile.total_reads,
                    100.0 * (profile.mapped_reads as f64) / (profile.total_reads.max(1) as f64),
                    100.0 * (profile.variant_pass_reads as f64) / (profile.total_reads.max(1) as f64),
                    profile.resolved_strand_mode.short_code(),
                    summary,
                );
                let gv = SampleGenotypeVector::from_profile_panel_free(
                    &name,
                    &idx,
                    &profile,
                    kinship_min_dp,
                );
                let mask = profile.to_homref_eligible_mask(&idx, kinship_min_dp);
                gt_vecs.push(gv);
                cov_masks.push(mask);
                cohort_tpms.push(profile.vbem.gene_tpm.clone());
                // `profile` drops here immediately, keeping cohort peak RSS flat across 100+ samples!
            }

            write_cohort_summary_tsv(&out_dir.join("cohort_summary.tsv"), &cohort_summaries)?;

            // Emit cohort-median diploid TPM baseline when >= 3 samples are profiled
            if let Some(med_base) = CnvBaseline::from_cohort_tpms(&idx, &cohort_tpms) {
                write_cohort_baseline_tsv(&out_dir.join("cohort_median_baseline.tsv"), &med_base)?;
            }

            let mut union_set: FxHashSet<u64> = FxHashSet::default();
            for gv in &gt_vecs {
                union_set.extend(gv.calls.keys().copied());
            }
            let mut union_keys: Vec<u64> = union_set.into_iter().collect();
            union_keys.sort_unstable();
            for (gv, mask) in gt_vecs.iter_mut().zip(cov_masks.iter()) {
                gv.backfill_homref_from_mask(&idx, mask, &union_keys);
            }

            let kinship = compute_cohort_pairwise_kinship(&gt_vecs);
            let kin_path = out_dir.join("cohort_pairwise_kinship.tsv");
            write_cohort_kinship_tsv(&kin_path, &kinship)?;
            println!(
                "Wrote cohort pairwise kinship ({} pairs, {} union SNP loci): {}",
                kinship.len(),
                union_keys.len(),
                kin_path.display()
            );
        }

        Commands::CohortMerge {
            inputs,
            out_dir,
            kinship_min_dp,
        } => {
            std::fs::create_dir_all(&out_dir)?;
            let prefixes = resolve_cohort_merge_prefixes(&inputs)?;
            if prefixes.is_empty() {
                return Err(LorisError::InvalidParam(
                    "cohort-merge found no sample prefixes (*.qc.tsv) in --inputs".into(),
                ));
            }

            let mut summaries: Vec<CohortSampleSummary> = Vec::with_capacity(prefixes.len());
            let mut gt_vecs: Vec<SampleGenotypeVector> = Vec::with_capacity(prefixes.len());
            let mut chrom_intern: FxHashMap<String, u32> = FxHashMap::default();
            let mut gene_index: FxHashMap<String, usize> = FxHashMap::default();
            let mut gene_tpms: Vec<(String, String, Vec<f64>)> = Vec::new();
            let mut tpm_samples_loaded = 0usize;

            for prefix in &prefixes {
                let qc_path = PathBuf::from(format!("{}.qc.tsv", prefix.display()));
                let fallback_name = prefix
                    .file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or("SAMPLE");
                let summary = parse_qc_tsv_to_summary(&qc_path, fallback_name)?;
                let sample_name = summary.sample.clone();
                summaries.push(summary);

                let fp_sites_path = PathBuf::from(format!("{}.fp_sites.tsv.gz", prefix.display()));
                if fp_sites_path.exists() {
                    let gv = read_fp_sites_tsv_gz(
                        &fp_sites_path,
                        &sample_name,
                        &mut chrom_intern,
                        kinship_min_dp,
                    )?;
                    gt_vecs.push(gv);
                }

                let tpm_path = PathBuf::from(format!("{}.gene.tpm.tsv.gz", prefix.display()));
                if tpm_path.exists() {
                    let rows = read_gene_tpm_file(&tpm_path)?;
                    for (gid, gname, tpm) in rows {
                        if let Some(&slot) = gene_index.get(&gid) {
                            gene_tpms[slot].2.push(tpm);
                        } else {
                            let slot = gene_tpms.len();
                            gene_index.insert(gid.clone(), slot);
                            let mut v = Vec::with_capacity(prefixes.len());
                            v.push(tpm);
                            gene_tpms.push((gid, gname, v));
                        }
                    }
                    tpm_samples_loaded += 1;
                }
            }

            let sum_path = out_dir.join("cohort_summary.tsv");
            write_cohort_summary_tsv(&sum_path, &summaries)?;

            let mut baseline_genes = 0usize;
            if tpm_samples_loaded >= 3 {
                if let Some(med_base) = CnvBaseline::from_named_cohort_tpms(&gene_tpms) {
                    baseline_genes = med_base.gene_tpm.len();
                    write_cohort_baseline_tsv(
                        &out_dir.join("cohort_median_baseline.tsv"),
                        &med_base,
                    )?;
                }
            }

            let kinship = compute_cohort_pairwise_kinship(&gt_vecs);
            let kin_path = out_dir.join("cohort_pairwise_kinship.tsv");
            write_cohort_kinship_tsv(&kin_path, &kinship)?;
            println!(
                "Merged {} samples into {} | summary={} | kinship={} pairs ({} samples with fp_sites) | baseline_genes={}",
                summaries.len(),
                out_dir.display(),
                sum_path.display(),
                kinship.len(),
                gt_vecs.len(),
                baseline_genes,
            );
        }

        Commands::Compare {
            index,
            db,
            gtf,
            pon,
            case_name,
            case_r1,
            case_r2,
            control_name,
            control_r1,
            control_r2,
            out,
            stranded,
            min_bq,
            min_dp,
            min_alt,
            min_vaf,
            germline_gnomad_af,
            paralog_margin,
            decoy_margin,
            filter_xspecies,
            xeno_filter,
        } => {
            if !min_vaf.is_finite() || !(0.0..=1.0).contains(&min_vaf) {
                return Err(LorisError::InvalidParam(format!(
                    "invalid --min-vaf value {min_vaf} (expected finite value in 0.0..=1.0)"
                )));
            }
            if !germline_gnomad_af.is_finite() || !(0.0..=1.0).contains(&germline_gnomad_af) {
                return Err(LorisError::InvalidParam(format!(
                    "invalid --germline-gnomad-af value {germline_gnomad_af} (expected finite value in 0.0..=1.0)"
                )));
            }
            if paralog_margin < 0 || decoy_margin < 0 {
                return Err(LorisError::InvalidParam(format!(
                    "invalid alignment margins (--paralog-margin={paralog_margin}, --decoy-margin={decoy_margin}; expected >= 0)"
                )));
            }
            let strand_mode = StrandMode::parse_keyword(&stranded).ok_or_else(|| {
                LorisError::InvalidParam(format!(
                    "invalid --stranded value '{stranded}' (expected auto|fr|rf|unstranded)"
                ))
            })?;
            if let Some(parent) = out.parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent)?;
                }
            }

            if let Some(ref gp) = gtf {
                verify_readable_file(gp)?;
            }
            if let Some(ref pp) = pon {
                verify_readable_file(pp)?;
            }
            let idx = MmapIndex::open(&index)?;
            let decoy_mask = DecoyNodeMask::build(&idx);
            let (ann_opt, binding_opt, tracked) = if let Some(ref db_path) = db {
                let ann = MmapAnn::open(db_path)?;
                let binding = bind_lann_to_lidx(&ann, &idx)?;
                let tr = TrackedSiteIndex::build(&idx, &ann, &binding);
                (Some(ann), Some(binding), tr)
            } else {
                (None, None, TrackedSiteIndex::empty())
            };
            let microbial_screen = MicrobialScreenIndex::from_ann(ann_opt.as_ref());

            let xeno_idx = match xeno_filter {
                Some(ref xp) => Some(Arc::new(XenoFilterIndex::open(xp)?)),
                None => None,
            };
            let mut ctrl_cfg = ProfileConfig {
                r1: control_r1,
                r2: control_r2,
                min_bq,
                paralog_margin,
                decoy_margin,
                filter_xspecies,
                xeno_filter: xeno_idx.clone(),
                ..ProfileConfig::default()
            };
            ctrl_cfg.align.strand_mode = strand_mode;
            let ctrl_prof = run_single_pass_profile_compact(
                &idx,
                &decoy_mask,
                &tracked,
                Some(&microbial_screen),
                &ctrl_cfg,
            )?;

            let mut case_cfg = ProfileConfig {
                r1: case_r1,
                r2: case_r2,
                min_bq,
                paralog_margin,
                decoy_margin,
                filter_xspecies,
                xeno_filter: xeno_idx,
                ..ProfileConfig::default()
            };
            case_cfg.align.strand_mode = strand_mode;
            let case_prof = run_single_pass_profile_compact(
                &idx,
                &decoy_mask,
                &tracked,
                Some(&microbial_screen),
                &case_cfg,
            )?;
            drop(microbial_screen);
            drop(tracked);
            drop(decoy_mask);

            let orf_opt = if let Some(ref gp) = gtf {
                Some(OrfAnnotator::from_gtf(gp, &idx)?)
            } else {
                None
            };
            let pon_opt = if let Some(ref pp) = pon {
                Some(VariantSiteSet::load(pp)?)
            } else {
                None
            };

            let mut cmp_cfg = CompareConfig::default();
            cmp_cfg.var_cfg.min_dp = min_dp;
            cmp_cfg.var_cfg.min_alt = min_alt;
            cmp_cfg.var_cfg.min_vaf = min_vaf;
            cmp_cfg.var_cfg.germline_gnomad_af = germline_gnomad_af;

            let cmp = compare_profiles(
                &idx,
                &case_name,
                &control_name,
                &case_prof,
                &ctrl_prof,
                ann_opt.as_ref(),
                binding_opt.as_ref(),
                orf_opt.as_ref(),
                pon_opt.as_ref(),
                &cmp_cfg,
            );

            write_compare_qc_tsv(
                &PathBuf::from(format!("{}.compare.qc.tsv", out.display())),
                &cmp,
            )?;
            write_compare_variants_tsv_gz(
                &PathBuf::from(format!("{}.compare.variants.tsv.gz", out.display())),
                &cmp.variants,
            )?;
            write_compare_variants_vcf_gz(
                &PathBuf::from(format!("{}.compare.variants.vcf.gz", out.display())),
                &case_name,
                &control_name,
                &idx,
                &cmp.variants,
            )?;
            write_compare_loh_arms_tsv(
                &PathBuf::from(format!("{}.compare.loh.arms.tsv", out.display())),
                &cmp.arm_loh,
            )?;
            write_cnv_arms_tsv(
                &PathBuf::from(format!("{}.compare.cnv.arms.tsv", out.display())),
                &cmp.cnv,
            )?;
            write_cnv_segments_tsv(
                &PathBuf::from(format!("{}.compare.cnv.segments.tsv", out.display())),
                &cmp.cnv,
            )?;
            write_cnv_amplicons_tsv(
                &PathBuf::from(format!("{}.compare.cnv.amplicons.tsv", out.display())),
                &cmp.cnv,
            )?;
            write_compare_ase_tsv_gz(
                &PathBuf::from(format!("{}.compare.ase.tsv.gz", out.display())),
                &cmp.diff_ase,
            )?;
            write_compare_deg_tsv_gz(
                &PathBuf::from(format!("{}.compare.deg.tsv.gz", out.display())),
                &cmp.deg,
            )?;

            let n_acq = cmp
                .variants
                .iter()
                .filter(|v| v.class == CompareVariantClass::Acquired)
                .count();
            let n_exp = cmp
                .variants
                .iter()
                .filter(|v| v.class == CompareVariantClass::ClonalExpansion)
                .count();
            let n_lost = cmp
                .variants
                .iter()
                .filter(|v| v.class == CompareVariantClass::LostOrDepleted)
                .count();
            let n_unexp = cmp
                .variants
                .iter()
                .filter(|v| v.class == CompareVariantClass::ControlUnexpressed)
                .count();
            let n_loh = cmp
                .arm_loh
                .iter()
                .filter(|a| a.status != "Unchanged")
                .count();
            let n_ase = cmp.diff_ase.iter().filter(|a| a.significant).count();

            println!(
                "Loris compare ({} vs {}) done in {:.2}s | identity={} (conc={:.3} opp_hom={:.4} n={}) | acquired={} expanded={} lost={} ctrl_unexpr={} | loh_arms={} amps={} diff_ase={}",
                case_name,
                control_name,
                ctrl_prof.elapsed_secs + case_prof.elapsed_secs,
                cmp.qc.identity_status,
                cmp.qc.concordance,
                cmp.qc.opp_hom_rate,
                cmp.qc.shared_kinship_snps,
                n_acq,
                n_exp,
                n_lost,
                n_unexp,
                n_loh,
                cmp.cnv.amplicons.len(),
                n_ase,
            );
        }
    }
    Ok(())
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match run(cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
