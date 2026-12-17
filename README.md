# Loris

<img src="docs/figures/loris_logo.png" align="right" width="165" alt="Loris logo" />

**Single-pass, zero-BAM genomic profiling directly from bulk RNA-seq FASTQs.**

Built in safe pure Rust (`#![forbid(unsafe_code)]`, zero direct `memmap2`) on top of [Langur](https://github.com/koensci/langur)'s zero-copy memory-mapped Contiguous Splice Graph (`.lidx v2`) engine (`langur-core = "1.7.1"`, `default-features = false`) and [`genomics-rs`](https://github.com/koensci/genomics-rs) (`0.1.2`), **Loris** consolidates multi-tool `STAR` + BAM + `GATK` + `Arriba` + `STAR-WASP` + `RNAseqCNV` + `Somalier` pipelines into a single streaming FASTQ pass (**`35.47 s` profile on 32.0M `2×150 bp` PE `GM12878` pairs at `-t 12` (`1.79×` faster, `−116 MB` dirty RSS)**; **~14–18 s per 10M PE pairs joint with full Langur `quant` + `--xeno-filter` at `-t 16`**, `~1.34–1.65 GB` dirty footprint / `2.9–3.5 GB` RSS including mmap'd indexes, **0 GB intermediate BAMs**), and supports direct zero-disk piping from `sracha` (`--interleaved -1 -` / `-1 -`).

<br clear="right" />

---

## Installation

### From crates.io
Requires Rust >= 1.87, `cmake`, and a C compiler (for `zlib-ng` decompression):
```bash
cargo install loris
```

### Prebuilt Binaries (Linux & macOS)
Download standalone release archives (`x86_64-unknown-linux-gnu`, `aarch64-unknown-linux-gnu`, `aarch64-apple-darwin`, `x86_64-apple-darwin`) from [GitHub Releases](https://github.com/koensci/loris/releases).

### From Source
```bash
git clone https://github.com/koensci/loris.git
cd loris
cargo build --release
./target/release/loris --help
```

---

## Capabilities

1. **Expressed SNVs, Indels & Long ITDs (`.variants.tsv.gz`, `.variants.vcf.gz`)**
   - Decoy-margin & paralog-margin gated single-pass pileup (with canonical genomic-coordinate uniqueness preserving sense/antisense overlaps such as `TP53`/`WRAP53` and `EGFR`/`EGFR-AS1`) plus optional single-pass cross-species / PDX read exclusion (`--filter-xspecies` and full-transcriptome `loris build-xeno` / `--xeno-filter`).
   - Pure-Rust `±48 bp` midpoint-anchored banded Gotoh indel realigner (`i8` Suzuki-Kasahara / `i16` anti-diagonal kernels, `X-drop = 100`) with single-mate unmapped indel rescue and Tan et al. (2015) genomic left-normalization on both strands (e.g., `EGFR p.E746_A750del`, `RBM10` frameshifts) + soft-clip consensus rescue for `24–180 bp` internal tandem duplications (`FLT3-ITD`) and `±20 bp` canonical splice-flank (`GT/AG`) mutations.
   - Beta-Binomial Phred `QUAL`, length-graded homopolymer and repeat/editing cluster filters (`CLUSTERED_SNV`, `CLUSTERED_INDEL` with dominant clonal rescue, `RNA_EDIT_CLUSTER`, `HOMOPOLYMER_INDEL`), pipelined filtered `.gtf.gz` + `.lidx` ORF / protein HGVS / 50-nt EJC NMD + Lindeboom `NMD_Escape` annotation (VCF 4.2 compliant, `0` `bcftools` warnings), guarded `LOW_VAF_NMD_RESCUE`, and optional `--normal` / `--pon` subtraction.
2. **Allele-Specific Expression (`.ase.snps.tsv.gz`, `.ase.genes.tsv.gz`)**
   - Smart CSG-native WASP allele-flip verification + sample-calibrated Beta-Binomial `(p0_hat, rho_hat)` SNP-level and gene-level ASE calling with biological monoallelic masking (`Imprinted`, `HLA`, `Ig_TCR`).
3. **Arm-Level / Sub-Arm CNV, `cnLOH` & Focal Amplicons (`.cnv.segments.tsv`, `.cnv.arms.tsv`, `.cnv.amplicons.tsv`)**
   - 7-state Joint Log2-TPM (heavy-tailed Student-t) + Exact 2-Component Beta-Binomial BAF + pure-tumor clonal LOH HMM (`HomDel`, `HemDel`, `Neutral`, `cnLOH`, `Gain_2_1`, `BalGain_2_2`, `Amp_High`) with biological-ASE outlier floor and multi-arm diploid anchoring.
   - 3-tier baseline (`--cnv-baseline` matched normal/panel, cohort median, or single-sample tumor-only) + dedicated multi-gene focal oncogene amplicon detector (e.g., `7p11.2 EGFR`, `7q31 MET`, `12q14 CDK4`, `2p24.3 MYCN`).
4. **Cis-Linked Splice-Altering / ASTS Variants (`.cis_splice.tsv.gz`)**
   - Single-pass phased `allele × splice-junction` testing on shared-donor / shared-acceptor flanking exons with distance-matched fragment reach histograms, PCR-stack soft-capping, and exact 2×2 Fisher's exact test + BH FDR.
5. **Zero-BAM Gene Fusion Detection (`.fusions.tsv`)**
   - Screens unmapped and `>= 20 bp` soft-clipped mapped reads for discordant inter-genic spanning mate pairs (independently paralog/decoy-margin gated, strand-oriented to identify 5'→3' partner order) and split-junction breakpoint reads preferring annotated CSG exon boundaries (e.g., `EML4–ALK`).
   - Built-in 17-mer breakpoint-exon paralog homology guard (`HOMOLOGOUS_PARTNERS`), pseudogene-root & paralog-family filter, same-strand cis-neighbor guard (`READTHROUGH`), immune/ribosomal/chrM exclusion (`IMMUNE_OR_RIBO`), promiscuous partner cap, and `OrfAnnotator` reading-frame annotation.
6. **Paired Case-vs-Control Comparison (`loris compare`)**
   - Unified paired engine for **drug-resistant vs. parental cell lines**, **tumor vs. matched normal**, or **relapse vs. primary tumors**: verifies same-donor SNP identity (`Same_Donor_Confirmed`, `Same_Donor_Subline`, `Same_Donor_High_LOH`, `Related_or_Contaminated`, vs. `SAMPLE_SWAP_MISMATCH`), classifies variants into `Acquired`, `Clonal_Expansion`, `Lost_or_Depleted`, `Control_Unexpressed`, and `Shared` (2×2 Fisher + BH FDR), runs control-anchored CNV/focal amplicons + control-het-anchored per-arm `Delta_BAF` acquired LOH, differential ASE (`Delta_ASE`), and differential gene expression (`Log2FC`).
7. **Cell-Line SNP Fingerprinting, Cohort Sample-Swap, Microbial/Cross-Species & Vector Cassette QC (`.qc.tsv`, `.fingerprint.tsv`, `.microbial.tsv`, `cohort_pairwise_kinship.tsv`, `cohort_summary.tsv`)**
   - Ingests openly licensed **DepMap/CCLE** (`Model.csv` + cell-line genotypes) + **Cellosaurus** synonyms/PatientIDs into canonical **`.gann v1` (`GENANN01`)** mmap databases (backwards-compatible with legacy `.lann` / `.sann`).
   - RNA-aware Beta-Binomial LOD cell-line authentication (tolerant of cancer LOH), BIC-penalized 2-line cross-contamination mixture deconvolution, reference-free contamination MLE, non-PAR `chrX` + `chrY` + `XIST` genetic sex inference (rescuing `XIST`-silenced female lines), and O(1)-RAM panel-free cohort pairwise kinship.
   - Single-pass unmapped-read screening for **Mycoplasma/Mollicutes** (11 cell-culture species with species-level & genus LCA calls and exact `Unique_Kmers` genomic breadth), **oncogenic/lab viruses** (`EBV`, `HPV16`, `HPV18`, `HBV`, `SV40`, `Sendai`), and **cross-species contamination** (*Mus musculus* PDX/feeder stroma, *Drosophila melanogaster* spike-in/S2) via an L2-resident Bloom-accelerated human-subtracted canonical 25-mer index.
   - Built-in zero-config **17-cassette engineering / selection / PerturbAtlas vector screen** (`PuroR_pac`, `BlastR_bsd`, `G418R_neo`, `HygroR_hph`, `EGFP`, `mCherry`, `mTagBFP2`, `WPRE`, `SpCas9_core`, `dCas9_Gilbert`, `Firefly_Luc2`, `Cre_P1`, `iCre`, `rtTA3`, `mAID_IAA17`, `3xHA_tag`, `3xFLAG_tag`) via a 64 KiB L1/L2-resident GRCh38-subtracted 21-mer Bloom filter with a `>= 1.0 RPM` index-hopping floor (active even without `--db`, reported in `Vector_Hits` and `.microbial.tsv`).

---

## Benchmark Summary

### 1. GIAB NIST v4.2.1 `GM12878` Gold Standard (`SRR19762225`, 32.0M `2×150 bp` PE Pairs)

Evaluated on native Apple Silicon (`arm64`, 16 CPUs, 64 GB RAM, `-t 16`) against official GIAB NIST v4.2.1 GRCh38 truth intersected with GENCODE v50 exons using a caller-independent `samtools mpileup` (`DP >= 20`, `26.07 Mb`) expressed-variant denominator:

| Caller | Mode | SNV Prec (Non-A>G/T>C) | SNV Rec | SNV F1 | Indel Prec | Indel Rec | Indel F1 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Loris `v0.3.0` + `.xeno`** | Germline-matched (`VAF >= 20%`) | **`95.90%`** (`97.15%`) | `96.31%` | **`96.10%`** | `86.92%` | `87.38%` | **`87.15%`** |
| **Loris `v0.3.0` + `.xeno`** | Default somatic (`VAF >= 5%`) | `84.82%` (`88.09%`) | **`97.13%`** | `90.56%` | `75.33%` | `88.31%` | `81.31%` |
| **`STAR 2.7.11b + GATK HC`** | Diploid germline (`175.9 min`) | `88.45%` (`96.10%`) | `95.83%` | `91.99%` | `56.52%` | **`96.17%`** | `71.20%` |
| **`STAR 2.7.11b + bcftools`** | Diploid germline (`45.2 min`) | `84.57%` (`96.11%`) | `97.36%` | `90.52%` | **`89.99%`** | `79.83%` | `84.61%` |

- **Real-world QC on `GM12878`:** `XX_Female`, `Novel_or_Unlisted` (`LOD = -45.16`), `Mycoplasma = Clean`, **`EBV: 9,276 RPM` (`93.1%` breadth)**, **`Mus_musculus` index-hopping caught** (`123,001` mapped mouse pairs excluded by `--xeno-filter`, cutting `899` SNV FPs at `99.45%` FP purity), **diploid CNV `39/41` (`95.1%`) Neutral with `0/41` false LOH**, and **`0` false vector cassette hits** (both `Detected` and `Trace`) across 10M PE pairs.

### 2. 6 LongBench Human Cancer Cell Lines (`386.5M` PE Pairs)

Measured at `-t 16` across `HCC827`, `H1975`, `H2228`, `H146`, `H69`, and `SHP77` against orthogonal **DepMap 24Q4 DNA somatic mutation, fusion, and absolute copy-number/LOH truth** (caller-independent `samtools mpileup` denominator):

| Task / Metric | **Loris (single-pass, zero-BAM)** | Multi-tool BAM Competitors |
| :--- | :--- | :--- |
| **Total wall-clock (all 6 lines, all modules)** | **`5.9 min`** (`~58.7 s`/line, `v0.2.3`; `1.79×` faster GM12878 profiling in `v0.3.0`) | `56.4 min` (`STAR` alone) / `66.2 min` (`STAR+Arriba`) / `359 min` (`STAR+GATK`) |
| **Peak RAM / Intermediate BAM disk** | **`1.62 GB` dirty (`4.22 GB` RSS incl. mmap) / `0.0 GB` BAMs** | `38–59 GB` RSS / `92.6 GB` BAMs |
| **Callable DNA somatic SNV recall (`DP >= 10`, `n=660`)** | **`96.1%`** (`634/660`, `223.2k` SNVs, `Ti/Tv 2.28`, `33.1%` A>G+T>C) | `STAR+GATK`: `90.5%` (`p = 3.76e-5`, `546.6k` SNVs) · `STAR+bcftools`: `81.4%` (`1.61M` SNVs) |
| **DepMap strong fusions (`J+S >= 20`, `n=34`)** | **`26/34` (`76.5%`)**, `213` PASS total (`EML4::ALK` High In_Frame, `0` blacklist) | `STAR+Arriba v2.4.0`: `25/34` (`73.5%`, `p = 1.0`), `744` PASS (`3.49×` higher burden, 55 MB blacklist) |
| **ASE vs. two-pass `STAR-WASP + ASEReadCounter`** | **`Pearson r = 0.9667`, `MAE = 0.0226`** (`28,786` hets, 0 extra passes) | `78.2 min` + `25.9 GB` extra WASP BAMs (3 lines) |
| **Arm-level CNV / LOH (5 lines, 195 arms, tumor-only)** | **`60.5%` 3-state CNV acc** · **`94.1%` Arm-LOH F1** (`94.7%` rec, `93.5%` prec) | `RNAseqCNV v1.2.2`: `59.5%` 3-state CNV acc (no LOH table) |
| **Biosample QC & Contamination Screen** | **`6/6` DepMap matches (`LOD 66.7–75.9`)**, `0/6` false mixtures or microbial FPs | `Somalier v0.3.7`: `3.7–9.5%` false `CHARR` contam on clean RNA-seq |

---

## Quick Start

### 1. Build & Inspect a Variant-Grade `.lidx v2` Index (100% Langur-Compatible)
```bash
loris index \
  --fasta GRCh38.primary_assembly.genome.fa.gz \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  -o grch38_v50_variant.lidx

loris inspect-index -x grch38_v50_variant.lidx --verify-crc
```

### 2. Compile an Open-License `.gann v1` Annotation & Cell-Line Fingerprint DB (Optional)
```bash
loris build-db \
  -x grch38_v50_variant.lidx \
  --fasta GRCh38.primary_assembly.genome.fa.gz \
  --gnomad gnomad.exomes.v4.sites.tsv.gz \
  --rediportal REDIportal_GRCh38.tsv.gz \
  --clinvar clinvar_grch38.vcf.gz \
  --hotspots cancer_hotspots_open.tsv \
  --cell-lines-meta Model.csv \
  --cellosaurus-synonyms cellosaurus_synonyms.tsv \
  --cell-lines-gt ccle_genotypes.vcf.gz \
  --microbial-manifest microbial_manifest.tsv \
  -o genomics_grch38.gann

loris inspect-db -d genomics_grch38.gann -x grch38_v50_variant.lidx
```

`build-db` emits canonical `.gann v1` (`GENANN01`) databases shared across `loris`, `spurfowl`, and `drongo` (`--db` and `inspect-db` also transparently read legacy `.lann v1` / `.sann v1`), and accepts plain or `.gz` inputs:
- `--gnomad`: 5-column TSV (`chrom`, `pos`, `ref`, `alt`, `af_popmax`) or sites VCF with `AF`/`AF_popmax` in `INFO`.
- `--clinvar`: standard ClinVar GRCh38 VCF (ingests `CLNSIG=Pathogenic`/`Likely_pathogenic` and somatic `ONC=Oncogenic`/`Likely_oncogenic`).
- `--hotspots`: TSV (`chrom`, `pos`, `ref`, `alt`, `gene`, `label`, `flags`).
- `--pon`: optional Panel-of-Normals recurrent artifact VCF or TSV.
- `--cell-lines-gt`: multi-sample VCF or wide genotype TSV (`chrom`, `pos`, `ref`, `alt`, `<sample_1>`, ... with `0/1/2` or `0/0`, `0/1`, `1/1` calls); `--cell-lines-meta`: DepMap `Model.csv`.
- `--microbial-manifest`: TSV (`taxon_name`, `category` [`Mycoplasma`|`Virus`|`Cross_Species`], `accession`, `fasta_path`).
- `--cnv-baseline` (for `profile` / `cohort-qc`): 2-column TSV (`gene_id` or `gene_name`, `median_tpm`) — matches `cohort_median_baseline.tsv` emitted by `cohort-qc`.
- **Optional full-transcriptome xenograft / cross-species filter (`.xeno v1`):**
```bash
loris build-xeno \
  --fasta GRCm39.transcripts.fa.gz \
  --human-fasta GRCh38.primary_assembly.genome.fa.gz \
  -x grch38_v50_variant.lidx \
  --label Mus_musculus \
  -o mus_musculus_grcm39.xeno
```

### 3. Profile a Single Bulk RNA-seq Sample (Zero BAMs, Optional Joint Langur `quant` + Novel SJ/PAS)
```bash
# Zero-setup profiling: built-in DepMap/CCLE cell-line auth (180 GRCh38 SNPs x 1,042 lines),
# VerifyBamID contamination, and 8 Mycoplasma / 6 virus / 17 PerturbAtlas vector cassette QC
# run automatically by default (pass `--no-qc` to disable built-in QC):
loris profile -t 8 \
  -x grch38_v50_variant.lidx \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  -o results/sample1

# Full profiling with external `.gann` companion DB (adds gnomAD, ClinVar, REDIportal RNA-editing,
# canonical splice flanks, and PDX/cross-species screening) + GTF ORF/NMD + joint Langur quant:
loris profile -t 8 \
  -x grch38_v50_variant.lidx \
  -d genomics_grch38.gann \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  --cnv-baseline diploid_normal_tpm.tsv \
  --filter-xspecies \
  --xeno-filter mus_musculus_grcm39.xeno \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  -o results/sample1 \
  --emit-langur-quant results/sample1_langur \
  --emit-novel-sj results/sample1.novel_sj.tsv \
  --emit-novel-pas results/sample1.novel_pas.bed \
  --genome-fasta GRCh38.primary_assembly.genome.fa
```

#### Zero-Disk Streaming Pipe Directly from `sracha` (SRA → Loris + Langur)
```bash
# Paired-end (`-Z` already disables gzip; do not pass `--no-gzip` with `-Z`):
sracha fastq RUN.sra --split interleaved --qual-defline '+' -t 4 -Z --no-progress \
  | loris -t 8 profile \
      -x grch38_v50_variant.lidx \
      -d genomics_grch38.gann \
      --gtf gencode.v50.basic.annotation.gtf \
      --interleaved -1 - \
      --sample-name RUN \
      -o results/RUN \
      --emit-langur-quant results/RUN_langur

# Single-end:
sracha fastq RUN.sra --split split-spot --qual-defline '+' -t 2 -Z --no-progress \
  | loris -t 4 profile \
      -x grch38_v50_variant.lidx \
      -d genomics_grch38.gann \
      --gtf gencode.v50.basic.annotation.gtf \
      -1 - \
      --sample-name RUN \
      -o results/RUN \
      --emit-langur-quant results/RUN_langur
```

### 4. Unified Cross-Assay Cohort QC & Pairwise Sample-Swap Matrix (`cohort-qc`)
```bash
# Merge distributed outputs (directories, prefixes, `.qc.tsv`, `.fp_sites.tsv.gz`, or manifests)
# across ANY combination of `loris` (RNA-seq), `spurfowl` (WES/panel), and `drongo` (ATAC/ChIP/Hi-C)
# via `genomics_qc::cohort::run_cohort_qc` — emits `<out>.cohort_qc.tsv`, `<out>.cohort_kinship.tsv`,
# `<out>.cohort_swaps.tsv`, and optional `<out>.cohort_median_baseline.tsv`:
loris cohort-qc \
  -i results/samples_dir \
  -o results/cohort_merged

# Or batch-profile a FASTQ sample sheet (`sample_name \t r1_path [\t r2_path]`):
loris cohort-qc -t 8 \
  -x grch38_v50_variant.lidx \
  -d genomics_grch38.gann \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  -s samples.tsv \
  -o results/cohort_out
```

### 5. Compare a Paired Case vs. Control (Resistant vs. Parental or Tumor vs. Normal)
```bash
loris compare -t 8 \
  -x grch38_v50_variant.lidx \
  -d genomics_grch38.gann \
  --gtf gencode.v50.basic.annotation.gtf.gz \
  --case-name HCC827_GR --case-r1 res_R1.fastq.gz --case-r2 res_R2.fastq.gz \
  --control-name HCC827_Par --control-r1 par_R1.fastq.gz --control-r2 par_R2.fastq.gz \
  -o results/HCC827_GR_vs_Par
```

---

## Primary Outputs

| File | Description |
| :--- | :--- |
| `<prefix>.variants.tsv.gz` / `.vcf.gz` | Annotated expressed SNVs, indels, and rescued long ITDs with Beta-Binomial `QUAL`, ORF/HGVS, 50-nt EJC NMD + `NMD_Escape`, and artifact filters |
| `<prefix>.fusions.tsv` | Zero-BAM discordant spanning + split-junction exon-boundary gene fusions with ORF reading frame and paralog/readthrough filters |
| `<prefix>.compare.*` | Paired Case-vs-Control QC, `Acquired`/`Clonal_Expansion`/`Lost` variants (`.tsv.gz` & 2-sample `.vcf.gz`), acquired LOH arms, control-normalized CNV/amplicons, `Delta_ASE`, and `DEG` |
| `<prefix>.ase.snps.tsv.gz` / `.ase.genes.tsv.gz` | Calibrated Beta-Binomial SNP-level and gene-level ASE calls |
| `<prefix>.cis_splice.tsv.gz` | Single-pass cis-phased splice-altering (`DeltaPsi_Cis`) ASTS variant calls |
| `<prefix>.cnv.segments.tsv` / `.arms.tsv` / `.amplicons.tsv` | Joint Log2-TPM + BAF 7-state CNV/cnLOH segments, per-arm summaries, and multi-gene focal amplicons |
| `<prefix>.gene.tpm.tsv.gz` | Single-pass VBEM gene counts and TPMs |
| `<prefix>.qc.tsv` / `.fingerprint.tsv` / `.fp_sites.tsv.gz` / `.microbial.tsv` | Unified 2-line deterministic horizontal `.qc.tsv` (10 suite-wide leading columns + RNA-seq metrics), cell-line identity, bare-chrom BGZF `.fp_sites.tsv.gz` for 3-way cross-assay kinship, and Mycoplasma/viral/cross-species/17-cassette vector screening |
| `cohort_summary.tsv` / `cohort_pairwise_kinship.tsv` / `cohort_median_baseline.tsv` | Cross-sample cohort summary, pairwise swap/kinship matrix, and reusable cohort-median CNV baseline |

---

## Limitations & Scope

- **RNA expression dependence:** Variant calling, ASE, and BAF inference only observe expressed exonic and `±20 bp` splice-flank loci; unexpressed genes, deep intronic/intergenic mutations, and strongly NMD-depleted transcripts without sufficient read coverage will not be called from RNA-seq alone.
- **Tumor-only vs. matched-normal somatic status:** Without `--normal` or `loris compare`, gnomAD population filtering (`--germline-gnomad-af`, default `0.001`) tags common SNPs as `Likely_Germline` while rare private germline SNPs and unindexed germline indels remain `Unclassified_Rare`.
- **CNV baseline matching:** Tumor-only CNV calling downweights gene expression relative to BAF (`sigma` widened); supplying a library-protocol-matched `--cnv-baseline` (e.g., poly(A) normals for poly(A) tumors, avoiding cross-protocol capture/3'-bias mismatches) gives full expression-ratio sensitivity. Built-in centromeres and HLA/Ig/imprinted masks target GRCh38 (`--no-builtin-masks` disables them for other assemblies).
- **Short single-end fusions & complex indels:** Short (`<= 75 bp`) single-end 3'-biased libraries cannot generate spanning mate pairs and have reduced split-read sensitivity on 5'-proximal fusion breakpoints. On complex or low-VAF indels, single-pass realigned RNA-seq recall trails local-assembly BAM callers (`GATK HaplotypeCaller`).

---

## License

MIT License — see [LICENSE](https://github.com/koensci/loris/blob/main/LICENSE). Built on top of [`langur-core`](https://github.com/koensci/langur) and [`genomics-rs`](https://github.com/koensci/genomics-rs) (MIT).
