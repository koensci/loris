//! End-to-end CLI smoke test exercising all 5 `loris` subcommands:
//! `index`, `build-db` (with `--fasta` splice flanks + DepMap cell lines), `inspect-db`, `profile`,
//! and `cohort-qc` (`cohort_summary.tsv`, `cohort_pairwise_kinship.tsv`, `cohort_median_baseline.tsv`).

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use loris_core::sim::{apply_snv, simulate_pe_reads, write_fastq, Rng64};
use std::io::{Read, Write};
use std::process::{Command, Stdio};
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

#[test]
fn cli_profile_interleaved_stdin_matches_paired_files() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1212);
    let mut chr1 = rng.random_dna(4000);
    chr1[1000] = b'G';
    chr1[1001] = b'T';
    chr1[1998] = b'A';
    chr1[1999] = b'G';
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

    let mut tx_ref = Vec::new();
    tx_ref.extend_from_slice(&chr1[500..1000]);
    tx_ref.extend_from_slice(&chr1[2000..2500]);
    let tx_alt = apply_snv(&tx_ref, 199, b'G');
    let (r1, r2) = simulate_pe_reads(&mut rng, &tx_alt, 300, 90, 160, 200, true, 0.0, b'I');

    let p1 = dir.path().join("sample_R1.fq");
    let p2 = dir.path().join("sample_R2.fq");
    write_fastq(&p1, &r1, "pipe").unwrap();
    write_fastq(&p2, &r2, "pipe").unwrap();

    // Build interleaved plain + gzipped FASTQ streams matching sracha `--split interleaved -Z`
    let mut inter_plain = Vec::new();
    for (i, ((s1, q1), (s2, q2))) in r1.iter().zip(r2.iter()).enumerate() {
        inter_plain.extend_from_slice(format!("@pipe_{i}/1\n").as_bytes());
        inter_plain.extend_from_slice(s1);
        inter_plain.extend_from_slice(b"\n+\n");
        inter_plain.extend_from_slice(q1);
        inter_plain.push(b'\n');
        inter_plain.extend_from_slice(format!("@pipe_{i}/2\n").as_bytes());
        inter_plain.extend_from_slice(s2);
        inter_plain.extend_from_slice(b"\n+\n");
        inter_plain.extend_from_slice(q2);
        inter_plain.push(b'\n');
    }
    let mut inter_gz = Vec::new();
    {
        let mut enc = GzEncoder::new(&mut inter_gz, Compression::fast());
        enc.write_all(&inter_plain).unwrap();
        enc.finish().unwrap();
    }

    // 1. Baseline separate R1/R2 with `--stranded auto`
    let sep_out = dir.path().join("sep");
    let st = Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "--stranded",
            "auto",
            "-1",
            p1.to_str().unwrap(),
            "-2",
            p2.to_str().unwrap(),
            "-o",
            sep_out.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st.success(), "separate paired profile failed");

    // 2. Piped plain interleaved stdin (`--interleaved -1 -`)
    let pipe_plain_out = dir.path().join("pipe_plain");
    let mut child = Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "--stranded",
            "auto",
            "--interleaved",
            "-1",
            "-",
            "-o",
            pipe_plain_out.to_str().unwrap(),
        ])
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&inter_plain).unwrap();
    assert!(child.wait().unwrap().success(), "piped plain interleaved profile failed");

    // 3. Piped gzipped interleaved stdin (`--interleaved -1 -`)
    let pipe_gz_out = dir.path().join("pipe_gz");
    let mut child = Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "--stranded",
            "auto",
            "--interleaved",
            "-1",
            "-",
            "-o",
            pipe_gz_out.to_str().unwrap(),
        ])
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&inter_gz).unwrap();
    assert!(child.wait().unwrap().success(), "piped gz interleaved profile failed");

    // 4. Verify CLI rejects combining `--interleaved` with `-2`
    let bad = Command::new(bin)
        .args([
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "--interleaved",
            "-1",
            p1.to_str().unwrap(),
            "-2",
            p2.to_str().unwrap(),
            "-o",
            dir.path().join("bad").to_str().unwrap(),
        ])
        .stderr(Stdio::null())
        .status()
        .unwrap();
    assert!(!bad.success(), "--interleaved with -2 should be rejected");

    let read_gz = |p: std::path::PathBuf| {
        let mut dec = MultiGzDecoder::new(std::fs::File::open(p).unwrap());
        let mut s = String::new();
        dec.read_to_string(&mut s).unwrap();
        s
    };
    for ext in ["variants.tsv.gz", "gene.tpm.tsv.gz"] {
        let a = read_gz(dir.path().join(format!("sep.{ext}")));
        let b = read_gz(dir.path().join(format!("pipe_plain.{ext}")));
        let c = read_gz(dir.path().join(format!("pipe_gz.{ext}")));
        assert_eq!(a, b, "mismatch between separate and plain interleaved stdin for {ext}");
        assert_eq!(a, c, "mismatch between separate and gz interleaved stdin for {ext}");
    }
    assert!(
        read_gz(dir.path().join("pipe_plain.variants.tsv.gz")).contains("700\tA\tG"),
        "expected synthetic SNV chr1:700 A>G in interleaved stdin output"
    );
}

#[test]
fn cli_multi_lane_sample_name_bq_floor_and_cohort_merge() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1213);
    let mut chr1 = rng.random_dna(4000);
    chr1[1000] = b'G';
    chr1[1001] = b'T';
    chr1[1998] = b'A';
    chr1[1999] = b'G';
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
    assert!(Command::new(bin)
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
        .unwrap()
        .success());

    let gt_p = dir.path().join("gt.tsv");
    std::fs::write(&gt_p, "chrom\tpos\tref\talt\tACH-0001\tACH-0002\nchr1\t700\tA\tG\t2\t0\n").unwrap();
    let meta_p = dir.path().join("Model.csv");
    std::fs::write(
        &meta_p,
        "ModelID,PatientID,CellLineName,OncotreeLineage,Sex\nACH-0001,PT-1,LINE_A,Lung,Female\nACH-0002,PT-2,LINE_B,Lung,Male\n",
    )
    .unwrap();
    let lann_p = dir.path().join("test.lann");
    assert!(Command::new(bin)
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
        .unwrap()
        .success());

    let mut tx_ref = Vec::new();
    tx_ref.extend_from_slice(&chr1[500..1000]);
    tx_ref.extend_from_slice(&chr1[2000..2500]);
    let tx_alt = apply_snv(&tx_ref, 199, b'G');

    // Scatter 3 profiles into `scattered/`, using comma-separated multi-lane FASTQs + `--sample-name`
    // for the first sample, and also compare QUAL on Q40 vs Q21 bases for the BQ error floor.
    let scattered_dir = dir.path().join("scattered");
    std::fs::create_dir_all(&scattered_dir).unwrap();

    let (r1_a, r2_a) = simulate_pe_reads(&mut rng, &tx_alt, 200, 90, 160, 200, true, 0.0, b'I');
    let l1_r1 = dir.path().join("s0_L1_R1.fq");
    let l1_r2 = dir.path().join("s0_L1_R2.fq");
    let l2_r1_raw = dir.path().join("s0_L2_R1.fq");
    let l2_r2_raw = dir.path().join("s0_L2_R2.fq");
    let l2_r1_gz = dir.path().join("s0_L2_R1.fq.gz");
    let l2_r2_gz = dir.path().join("s0_L2_R2.fq.gz");
    let all_r1 = dir.path().join("s0_ALL_R1.fq");
    let all_r2 = dir.path().join("s0_ALL_R2.fq");
    write_fastq(&l1_r1, &r1_a[..80], "l1").unwrap();
    write_fastq(&l1_r2, &r2_a[..80], "l1").unwrap();
    write_fastq(&l2_r1_raw, &r1_a[80..], "l2").unwrap();
    write_fastq(&l2_r2_raw, &r2_a[80..], "l2").unwrap();
    for (src, dst) in [(&l2_r1_raw, &l2_r1_gz), (&l2_r2_raw, &l2_r2_gz)] {
        let mut enc = GzEncoder::new(std::fs::File::create(dst).unwrap(), Compression::fast());
        enc.write_all(&std::fs::read(src).unwrap()).unwrap();
        enc.finish().unwrap();
    }
    write_fastq(&all_r1, &r1_a, "all").unwrap();
    write_fastq(&all_r2, &r2_a, "all").unwrap();

    let multi_r1 = format!("{},{}", l1_r1.display(), l2_r1_gz.display());
    let multi_r2 = format!("{},{}", l1_r2.display(), l2_r2_gz.display());

    // Sample 0 via multi-lane + explicit `--sample-name`
    let s0_out = scattered_dir.join("run0_out");
    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "-d",
            lann_p.to_str().unwrap(),
            "--stranded",
            "rf",
            "--sample-name",
            "CCLE_ALT_1",
            "-1",
            &multi_r1,
            "-2",
            &multi_r2,
            "-o",
            s0_out.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    // Reference single-file run for Sample 0 -> must match multi-lane bitwise on variants & TPM!
    let s0_ref_out = dir.path().join("s0_ref");
    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "-d",
            lann_p.to_str().unwrap(),
            "--stranded",
            "rf",
            "--sample-name",
            "CCLE_ALT_1",
            "-1",
            all_r1.to_str().unwrap(),
            "-2",
            all_r2.to_str().unwrap(),
            "-o",
            s0_ref_out.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    let read_gz = |p: std::path::PathBuf| {
        let mut dec = MultiGzDecoder::new(std::fs::File::open(p).unwrap());
        let mut s = String::new();
        dec.read_to_string(&mut s).unwrap();
        s
    };
    assert_eq!(
        read_gz(scattered_dir.join("run0_out.variants.tsv.gz")),
        read_gz(dir.path().join("s0_ref.variants.tsv.gz")),
        "multi-lane variants.tsv.gz must match single concatenated run"
    );
    assert_eq!(
        read_gz(scattered_dir.join("run0_out.gene.tpm.tsv.gz")),
        read_gz(dir.path().join("s0_ref.gene.tpm.tsv.gz")),
        "multi-lane gene.tpm.tsv.gz must match single concatenated run"
    );
    let vcf_txt = read_gz(scattered_dir.join("run0_out.variants.vcf.gz"));
    assert!(
        vcf_txt.contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCCLE_ALT_1"),
        "expected --sample-name in VCF header, got:\n{vcf_txt}"
    );
    assert!(scattered_dir.join("run0_out.fp_sites.tsv.gz").exists());

    // Low-BQ (Phred Q20 = '5') check: QUAL must be strictly lower than Q40 ('I') due to BQ error floor!
    let (r1_lowq, r2_lowq) = simulate_pe_reads(&mut rng, &tx_alt, 200, 90, 160, 200, true, 0.0, b'5');
    let lq_r1 = dir.path().join("lq_R1.fq");
    let lq_r2 = dir.path().join("lq_R2.fq");
    write_fastq(&lq_r1, &r1_lowq, "lq").unwrap();
    write_fastq(&lq_r2, &r2_lowq, "lq").unwrap();
    let lq_out = dir.path().join("lq_out");
    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "--stranded",
            "rf",
            "-1",
            lq_r1.to_str().unwrap(),
            "-2",
            lq_r2.to_str().unwrap(),
            "-o",
            lq_out.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());
    let extract_snv_qual = |tsv: &str| -> f64 {
        tsv.lines()
            .find(|l| l.contains("700\tA\tG"))
            .expect("missing chr1:700 A>G")
            .split('\t')
            .nth(8)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    let q_hi = extract_snv_qual(&read_gz(dir.path().join("s0_ref.variants.tsv.gz")));
    let q_lo = extract_snv_qual(&read_gz(dir.path().join("lq_out.variants.tsv.gz")));
    assert!(
        q_lo < q_hi,
        "expected Q20 QUAL ({q_lo}) < Q40 QUAL ({q_hi}) via mean_bq error floor"
    );

    // Profile 2 more scattered samples (one REF, one ALT) into `scattered/`
    for (idx_s, (sname, tx)) in [("CCLE_REF_1", &tx_ref), ("CCLE_ALT_2", &tx_alt)]
        .iter()
        .enumerate()
    {
        let (r1, r2) = simulate_pe_reads(&mut rng, tx, 200, 90, 160, 200, true, 0.0, b'I');
        let p1 = dir.path().join(format!("m{idx_s}_R1.fq"));
        let p2 = dir.path().join(format!("m{idx_s}_R2.fq"));
        write_fastq(&p1, &r1, "sc").unwrap();
        write_fastq(&p2, &r2, "sc").unwrap();
        let out_p = scattered_dir.join(format!("run{}_out", idx_s + 1));
        assert!(Command::new(bin)
            .args([
                "-t",
                "2",
                "profile",
                "-x",
                lidx_p.to_str().unwrap(),
                "-d",
                lann_p.to_str().unwrap(),
                "--stranded",
                "rf",
                "--sample-name",
                sname,
                "-1",
                p1.to_str().unwrap(),
                "-2",
                p2.to_str().unwrap(),
                "-o",
                out_p.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success());
    }

    // Run `loris cohort-merge` directly on `scattered/` (NO `.lidx` and NO `.lann`!)
    let merged_dir = dir.path().join("merged");
    assert!(Command::new(bin)
        .args([
            "-t",
            "2",
            "cohort-merge",
            "--inputs",
            scattered_dir.to_str().unwrap(),
            "-o",
            merged_dir.to_str().unwrap(),
        ])
        .status()
        .unwrap()
        .success());

    let summary_txt = std::fs::read_to_string(merged_dir.join("cohort_summary.tsv")).unwrap();
    assert_eq!(summary_txt.lines().count(), 4, "header + 3 merged samples");
    assert!(summary_txt.contains("CCLE_ALT_1\t"));
    assert!(summary_txt.contains("CCLE_REF_1\t"));
    assert!(summary_txt.contains("CCLE_ALT_2\t"));

    let base_txt = std::fs::read_to_string(merged_dir.join("cohort_median_baseline.tsv")).unwrap();
    assert!(base_txt.contains("G1\t"), "expected G1 in cohort_median_baseline.tsv");

    let kin_txt = std::fs::read_to_string(merged_dir.join("cohort_pairwise_kinship.tsv")).unwrap();
    assert_eq!(kin_txt.lines().count(), 4, "header + 3 pairs");
    // CCLE_ALT_1 vs CCLE_REF_1 must have Opp_Hom = 1; CCLE_ALT_1 vs CCLE_ALT_2 must have Concordant = 1, Opp_Hom = 0
    assert!(
        kin_txt.contains("CCLE_ALT_1\tCCLE_REF_1\t1\t0\t0.0000\t1\t1.0000"),
        "expected HomAlt vs HomRef opp_hom=1, got:\n{kin_txt}"
    );
    assert!(
        kin_txt.contains("CCLE_ALT_1\tCCLE_ALT_2\t1\t1\t1.0000\t0\t0.0000"),
        "expected HomAlt vs HomAlt concordant=1, got:\n{kin_txt}"
    );
}

#[test]
fn cli_joint_emit_langur_quant_and_novel_sj_pe_and_se_stdin() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026_1214);
    let mut chr1 = rng.random_dna(4000);
    // Annotated E1 201..400, E2 1401..2200; cryptic exon 801..880; canonical AATAAA near 1920
    chr1[400..402].copy_from_slice(b"GT");
    chr1[798..800].copy_from_slice(b"AG");
    chr1[880..882].copy_from_slice(b"GT");
    chr1[1398..1400].copy_from_slice(b"AG");
    chr1[1894..1900].copy_from_slice(b"AATAAA");
    chr1[1920..1936].copy_from_slice(b"CGTGCGTGCGTGCGTG");

    let fa_p = dir.path().join("ref.fa");
    let gtf_p = dir.path().join("ref.gtf");
    std::fs::write(
        &fa_p,
        format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap()),
    )
    .unwrap();
    std::fs::write(
        &gtf_p,
        "chr1\tsim\texon\t201\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t1401\t2200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();
    let pas_bed = dir.path().join("pas.bed");
    std::fs::write(
        &pas_bed,
        "chr1\t1740\t1760\tPAS1\t10\t+\nchr1\t2170\t2190\tPAS2\t10\t+\n",
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_loris");
    let lidx_p = dir.path().join("joint.lidx");
    assert!(Command::new(bin)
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
        .unwrap()
        .success());

    let tx: Vec<u8> = [&chr1[200..400], &chr1[1400..2200]].concat();
    let mut inter_pe = Vec::new();
    let mut se_stream = Vec::new();
    for i in 0..80usize {
        let s = (i * 7) % (tx.len() - 220);
        let r1 = &tx[s..s + 80];
        let r2 = langur_core::seq::revcomp(&tx[s + 140..s + 220]);
        let q = "I".repeat(80);
        writeln!(inter_pe, "@p{i}/1\n{}\n+\n{q}", std::str::from_utf8(r1).unwrap()).unwrap();
        writeln!(inter_pe, "@p{i}/2\n{}\n+\n{q}", std::str::from_utf8(&r2).unwrap()).unwrap();
        let se_len = if i % 2 == 0 { 50 } else { 80 };
        let se = &tx[s..s + se_len];
        let qs = "I".repeat(se_len);
        writeln!(se_stream, "@s{i}\n{}\n+\n{qs}", std::str::from_utf8(se).unwrap()).unwrap();
    }
    // Add 5 cryptic donor + 5 poly(A) pairs to the interleaved stream
    let mate_e2 = langur_core::seq::revcomp(&chr1[1500..1580]);
    for i in 0..5usize {
        let mut r1 = Vec::new();
        r1.extend_from_slice(&chr1[335 - i..400]);
        r1.extend_from_slice(&chr1[800..835 - i]);
        let q1 = "I".repeat(r1.len());
        let q2 = "I".repeat(mate_e2.len());
        writeln!(inter_pe, "@c{i}/1\n{}\n+\n{q1}", std::str::from_utf8(&r1).unwrap()).unwrap();
        writeln!(inter_pe, "@c{i}/2\n{}\n+\n{q2}", std::str::from_utf8(&mate_e2).unwrap()).unwrap();

        let mut pa = Vec::new();
        pa.extend_from_slice(&chr1[1845 - i..1920]);
        pa.extend_from_slice(&[b'A'; 20]);
        let qp = "I".repeat(pa.len());
        writeln!(inter_pe, "@pa{i}/1\n{}\n+\n{qp}", std::str::from_utf8(&pa).unwrap()).unwrap();
        writeln!(inter_pe, "@pa{i}/2\n{}\n+\n{q2}", std::str::from_utf8(&mate_e2).unwrap()).unwrap();
    }

    // 1. PE interleaved stdin (`sracha` style) -> Loris + Langur quant + APA + novel SJ/PAS
    let pe_loris = dir.path().join("pe_loris");
    let pe_quant = dir.path().join("pe_quant/sample");
    let pe_sj = dir.path().join("pe_disc/novel_sj.tsv");
    let pe_pas = dir.path().join("pe_disc/novel_pas.bed");
    let mut child = Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "--interleaved",
            "-1",
            "-",
            "--sample-name",
            "SRA_PE",
            "-o",
            pe_loris.to_str().unwrap(),
            "--emit-langur-quant",
            pe_quant.to_str().unwrap(),
            "--apa-bed",
            pas_bed.to_str().unwrap(),
            "--bias-correct",
            "--emit-novel-sj",
            pe_sj.to_str().unwrap(),
            "--emit-novel-pas",
            pe_pas.to_str().unwrap(),
            "--genome-fasta",
            fa_p.to_str().unwrap(),
        ])
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&inter_pe).unwrap();
    assert!(child.wait().unwrap().success(), "PE joint stdin profile failed");

    for suf in [".psi.gz", ".apa.gz", ".gene.tpm.gz", ".isoform.tpm.gz", ".jnc.gz", ".map.gz"] {
        let p = std::path::PathBuf::from(format!("{}{suf}", pe_quant.display()));
        assert!(p.exists(), "missing joint PE quant output {p:?}");
    }
    let sj_txt = std::fs::read_to_string(&pe_sj).unwrap();
    assert!(sj_txt.contains("401\t800"), "expected cryptic junction 401..800 in {sj_txt}");
    let pas_txt = std::fs::read_to_string(&pe_pas).unwrap();
    assert!(pas_txt.contains("chr1\t"), "expected de novo PAS in {pas_txt}");

    // 2. SE stdin (`sracha --split split-spot` style) -> Loris + Langur quant + APA
    let se_loris = dir.path().join("se_loris");
    let se_quant = dir.path().join("se_quant/sample");
    let mut child_se = Command::new(bin)
        .args([
            "-t",
            "2",
            "profile",
            "-x",
            lidx_p.to_str().unwrap(),
            "-1",
            "-",
            "--sample-name",
            "SRA_SE",
            "-o",
            se_loris.to_str().unwrap(),
            "--emit-langur-quant",
            se_quant.to_str().unwrap(),
            "--apa-bed",
            pas_bed.to_str().unwrap(),
            "--bias-correct",
        ])
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    child_se.stdin.take().unwrap().write_all(&se_stream).unwrap();
    assert!(child_se.wait().unwrap().success(), "SE joint stdin profile failed");

    for suf in [".psi.gz", ".apa.gz", ".gene.tpm.gz", ".isoform.tpm.gz", ".jnc.gz", ".map.gz"] {
        let p = std::path::PathBuf::from(format!("{}{suf}", se_quant.display()));
        assert!(p.exists(), "missing joint SE quant output {p:?}");
    }
    assert!(dir.path().join("se_loris.qc.tsv").exists());
}
