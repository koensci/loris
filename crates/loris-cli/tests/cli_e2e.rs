//! End-to-end CLI smoke test exercising all 5 `loris` subcommands:
//! `index`, `build-db` (with `--fasta` splice flanks + DepMap cell lines), `inspect-db`, `profile`,
//! and `cohort-qc` (`cohort_summary.tsv`, `cohort_pairwise_kinship.tsv`, `cohort_median_baseline.tsv`).

use loris_core::sim::{apply_snv, simulate_pe_reads, write_fastq, Rng64};
use std::process::Command;
use tempfile::tempdir;

#[test]
fn cli_end_to_end_index_build_db_inspect_profile_and_cohort_qc() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_0405);
    let mut chr1 = rng.random_dna(4000);
    chr1[1000] = b'G';
    chr1[1001] = b'T';
    chr1[1998] = b'A';
    chr1[1999] = b'G';
    // Known SNP locus at genomic 700 (offset 199 inside exon 1 [501..1000])
    chr1[699] = b'A';

    let fa_p = dir.path().join("ref.fa");
    let gtf_p = dir.path().join("ref.gtf");
    std::fs::write(&fa_p, format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap())).unwrap();
    std::fs::write(
        &gtf_p,
        "chr1\tsim\texon\t501\t1000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t2001\t2500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_loris");
    let lidx_p = dir.path().join("test.lidx");

    // 1. `loris index`
    let st = Command::new(bin)
        .args([
            "index",
            "--fasta",
            fa_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "--k",
            "13",
            "--w",
            "5",
            "-o",
            lidx_p.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success(), "loris index failed");

    // 2. `loris build-db` (with `--fasta` splice flanks + minimal DepMap cell-line table)
    let gt_p = dir.path().join("gt.tsv");
    std::fs::write(&gt_p, "chrom\tpos\tref\talt\tACH-0001\tACH-0002\nchr1\t700\tA\tG\t2\t0\n").unwrap();
    let meta_p = dir.path().join("Model.csv");
    std::fs::write(
        &meta_p,
        "ModelID,PatientID,CellLineName,OncotreeLineage,Sex\nACH-0001,PT-1,LINE_A,Lung,Female\nACH-0002,PT-2,LINE_B,Lung,Male\n",
    )
    .unwrap();
    let lann_p = dir.path().join("test.lann");
    let st = Command::new(bin)
        .args([
            "build-db",
            "--index",
            lidx_p.to_str().unwrap(),
            "--fasta",
            fa_p.to_str().unwrap(),
            "--cell-lines-meta",
            meta_p.to_str().unwrap(),
            "--cell-lines-gt",
            gt_p.to_str().unwrap(),
            "--no-builtin-masks",
            "-o",
            lann_p.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success(), "loris build-db failed");

    // 3. `loris inspect-db`
    let st = Command::new(bin)
        .args([
            "inspect-db",
            "--db",
            lann_p.to_str().unwrap(),
            "--index",
            lidx_p.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success(), "loris inspect-db failed");

    // Generate 3 synthetic samples for `profile` + `cohort-qc`
    let mut tx_ref = Vec::new();
    tx_ref.extend_from_slice(&chr1[500..1000]);
    tx_ref.extend_from_slice(&chr1[2000..2500]);
    let tx_alt = apply_snv(&tx_ref, 199, b'G');

    let mut sheet = String::from("sample\tr1\tr2\n");
    let mut s1_r1 = std::path::PathBuf::new();
    let mut s1_r2 = std::path::PathBuf::new();
    for (si, tx) in [(&tx_alt), (&tx_ref), (&tx_alt)].iter().enumerate() {
        let (r1, r2) = simulate_pe_reads(&mut rng, tx, 250, 90, 160, 200, true, 0.0, b'I');
        let p1 = dir.path().join(format!("s{si}_R1.fq"));
        let p2 = dir.path().join(format!("s{si}_R2.fq"));
        write_fastq(&p1, &r1, "cli").unwrap();
        write_fastq(&p2, &r2, "cli").unwrap();
        if si == 0 {
            s1_r1 = p1.clone();
            s1_r2 = p2.clone();
        }
        sheet.push_str(&format!("S{si}\t{}\t{}\n", p1.display(), p2.display()));
    }
    let sheet_p = dir.path().join("samples.tsv");
    std::fs::write(&sheet_p, &sheet).unwrap();

    // 4. `loris profile`
    let prof_prefix = dir.path().join("single_s0");
    let st = Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "-d",
            lann_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "--stranded",
            "rf",
            "-1",
            s1_r1.to_str().unwrap(),
            "-2",
            s1_r2.to_str().unwrap(),
            "-o",
            prof_prefix.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success(), "loris profile failed");
    for ext in [
        "qc.tsv",
        "fingerprint.tsv",
        "gene.tpm.tsv.gz",
        "variants.tsv.gz",
        "variants.vcf.gz",
        "ase.snps.tsv.gz",
        "ase.genes.tsv.gz",
        "cis_splice.tsv.gz",
        "cnv.segments.tsv",
        "cnv.arms.tsv",
        "cnv.amplicons.tsv",
    ] {
        let f = dir.path().join(format!("single_s0.{ext}"));
        assert!(f.exists(), "missing expected profile output: {}", f.display());
    }

    // 5. `loris cohort-qc`
    let cohort_dir = dir.path().join("cohort");
    let st = Command::new(bin)
        .args([
            "-t",
            "2",
            "cohort-qc",
            "-x",
            lidx_p.to_str().unwrap(),
            "-d",
            lann_p.to_str().unwrap(),
            "--gtf",
            gtf_p.to_str().unwrap(),
            "--stranded",
            "rf",
            "-s",
            sheet_p.to_str().unwrap(),
            "-o",
            cohort_dir.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success(), "loris cohort-qc failed");
    assert!(cohort_dir.join("cohort_summary.tsv").exists());
    assert!(cohort_dir.join("cohort_pairwise_kinship.tsv").exists());
    assert!(cohort_dir.join("cohort_median_baseline.tsv").exists());

    let summary_txt = std::fs::read_to_string(cohort_dir.join("cohort_summary.tsv")).unwrap();
    assert_eq!(summary_txt.lines().count(), 4, "header + 3 samples in cohort_summary.tsv");
}
