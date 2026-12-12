# Changelog

All notable changes to **Loris** are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2026-12-12

### Added
- **Single-pass, zero-BAM bulk RNA-seq genomic profiler (`loris profile`, `loris cohort-qc`, `loris compare`, `loris index`, `loris build-db`, `loris inspect-db`)** built in safe pure Rust (`#![deny(unsafe_code)]` in `loris-core`) on `langur-core = "1.6.0"`.
- **Expressed SNVs, Indels & Long ITDs (`.variants.tsv.gz`, `.variants.vcf.gz`):**
  - Decoy-margin & paralog-margin gated pileup preserving sense/antisense overlapping genes.
  - Pure-Rust banded Gotoh indel realigner (`±40 bp`) with Tan et al. (2015) genomic left-normalization, `24–180 bp` soft-clip consensus ITD rescue (`FLT3-ITD`), and `±20 bp` canonical intronic splice-flank mutation rescue.
  - Standalone parallel byte-slice GTF + `.lidx` ORF / protein HGVS / 50-nt EJC NMD + Lindeboom `NMD_Escape` annotation and guarded `LOW_VAF_NMD_RESCUE`.
- **Zero-BAM Exon-Boundary Gene Fusions (`.fusions.tsv`):** discordant inter-genic spanning pairs + split-junction unmapped & `>= 20 bp` soft-clipped reads with 17-mer paralog homology, readthrough, pseudogene-root, immune/ribosomal, and promiscuous-partner guards plus ORF reading-frame annotation.
- **Single-Pass CSG-WASP ASE (`.ase.snps.tsv.gz`, `.ase.genes.tsv.gz`):** smart allele-flip verification and sample-calibrated Beta-Binomial SNP/gene ASE calling with monoallelic masking (`Imprinted`, `HLA`, `Ig_TCR`).
- **Arm-Level / Sub-Arm CNV, `cnLOH` & Focal Amplicons (`.cnv.{segments,arms,amplicons}.tsv`):** 7-state Joint Log2-TPM + Beta-Binomial BAF HMM with 3-tier baseline support (normal/panel, cohort median, or tumor-only) and multi-gene focal oncogene amplicon detection.
- **Cis-Linked Splice-Altering / ASTS Variants (`.cis_splice.tsv.gz`):** single-pass phased allele-to-splice-junction Fisher testing with BH FDR.
- **Paired Case-vs-Control Comparison (`loris compare`):** same-donor SNP verification, `Acquired`/`Clonal_Expansion`/`Lost_or_Depleted`/`Control_Unexpressed`/`Shared` variant classification, control-anchored CNV/amplicons + acquired LOH (`Delta_BAF`), `Delta_ASE`, and `DEG`.
- **Biosample Authentication, Swap/Sex QC & 19-Taxon Microbial/Viral/Cross-Species Screening (`.qc.tsv`, `.fingerprint.tsv`, `.microbial.tsv`, `cohort_pairwise_kinship.tsv`):** DepMap/CCLE + Cellosaurus `.lann v1` fingerprinting, BIC 2-line cross-contamination deconvolution, RNA-aware reference-free contamination MLE, non-PAR `chrX`/`chrY`/`XIST` genetic sex inference, and Bloom-accelerated canonical 25-mer unmapped-read screening for 11 *Mycoplasma*/*Acholeplasma* species, 6 viruses (`EBV`, `HPV16`, `HPV18`, `HBV`, `SV40`, `Sendai`), *Mus musculus*, and *Drosophila melanogaster*.

### Performance
- Zero-allocation parallel byte-slice GTF parser + parallel exon sequence extraction (`OrfAnnotator::from_gtf`).
- Persistent streaming worker-pool architecture eliminating inter-wave barriers in `run_single_pass_profile_with_screen`.
- Single-word 5-probe blocked Bloom filter with stride-shifted hashing in `MicrobialScreenIndex`.
- Profiles 6 deep human cancer cell-line RNA-seq libraries (`386.5M` PE pairs = `773M` reads) in `6.06 min` total wall time (`48.8–62.6 s`/sample at `-t 16`, `0 GB` BAMs).
