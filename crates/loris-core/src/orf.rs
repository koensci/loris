//! Zero-FASTA GTF2.2 ORF, 3'-shifted HGVS `c.`/`p.`, canonical/extended splice-site, and
//! 50-nt EJC NMD/Lindeboom `NMD_Escape` annotation backed by [`genomics_anno::orf`].
//!
//! Implements [`genomics_anno::orf::ExonSeqProvider`] directly over Langur's `.lidx v2`
//! (`MmapIndex::gene_seq`), gaining `genomics-anno`'s transcript-line `MANE_Select` canonical
//! selector and mitochondrial (Table 2) codon translation while retaining Loris's multi-isoform
//! alternative-exon fusion reading-frame annotation (`annotate_fusion_frame`).

use crate::error::{LorisError, Result};
use crate::fusion::StagedFusionCandidates;
use crate::lann::format::{canonical_chrom, complement_base};
use crate::variants::StagedVariantCandidates;
use flate2::read::MultiGzDecoder;
pub use genomics_anno::orf::{
    CanonicalTx, CodingConsequence, ExonSeqProvider, NmdEscape, OrfLocusFilter,
    VariantOrfAnnotation,
};
use langur_core::index::MmapIndex;
use rustc_hash::{FxHashMap, FxHashSet};
use smallvec::SmallVec;
use std::fs::File;
use std::io::{BufReader, Cursor, Read};
use std::path::Path;

/// Zero-FASTA [`ExonSeqProvider`] backed by a `.lidx v2` splice-graph index (`MmapIndex`).
pub struct LidxExonSeqProvider<'a> {
    idx: &'a MmapIndex,
}

impl<'a> LidxExonSeqProvider<'a> {
    #[inline]
    pub fn new(idx: &'a MmapIndex) -> Self {
        Self { idx }
    }
}

impl ExonSeqProvider for LidxExonSeqProvider<'_> {
    fn extract_exon_seq(
        &self,
        chrom_id: u32,
        start_1based: u32,
        end_1based: u32,
        out: &mut Vec<u8>,
    ) -> bool {
        let Some(chrom) = self.idx.chroms().get(chrom_id as usize) else {
            return false;
        };
        if start_1based == 0 || start_1based > end_1based {
            return false;
        }
        let g_start = chrom.first_gene as usize;
        let g_end = g_start + chrom.num_genes as usize;
        let genes = self.idx.genes();
        let pmax = self.idx.gene_prefix_max_end();

        let mut lo = g_start;
        let mut hi = g_end;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if pmax[mid] < start_1based {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }

        let len = (end_1based as u64 - start_1based as u64 + 1) as usize;
        out.clear();
        out.resize(len, 0);
        let mut filled = 0usize;

        for (gid, g) in genes.iter().enumerate().take(g_end).skip(lo) {
            if g.genomic_start > end_1based {
                break;
            }
            if g.genomic_end < start_1based {
                continue;
            }
            let g_pos = g.is_pos_strand();
            let g_seq = self.idx.gene_seq(gid as u32);
            for nd in self.idx.gene_nodes(gid as u32) {
                if nd.len == 0 {
                    continue;
                }
                let ns = nd.genomic_coord;
                let ne = ns + nd.len - 1;
                let ov_s = start_1based.max(ns);
                let ov_e = end_1based.min(ne);
                if ov_s > ov_e {
                    continue;
                }
                for gp in ov_s..=ov_e {
                    let dst_i = (gp - start_1based) as usize;
                    if out[dst_i] != 0 {
                        continue;
                    }
                    let off = if g_pos { gp - ns } else { ne - gp };
                    let raw_b = g_seq[(nd.gene_seq_offset + off) as usize];
                    out[dst_i] = if g_pos { raw_b } else { complement_base(raw_b) };
                    filled += 1;
                }
            }
            if filled == len {
                break;
            }
        }

        filled == len
    }

    fn exon_covered(&self, chrom_id: u32, start_1based: u32, end_1based: u32) -> bool {
        let Some(chrom) = self.idx.chroms().get(chrom_id as usize) else {
            return false;
        };
        if start_1based == 0 || start_1based > end_1based {
            return false;
        }
        let g_start = chrom.first_gene as usize;
        let g_end = g_start + chrom.num_genes as usize;
        let genes = self.idx.genes();
        let pmax = self.idx.gene_prefix_max_end();

        let mut lo = g_start;
        let mut hi = g_end;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if pmax[mid] < start_1based {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }

        let mut covered: SmallVec<[(u32, u32); 8]> = SmallVec::new();
        for (gid, g) in genes.iter().enumerate().take(g_end).skip(lo) {
            if g.genomic_start > end_1based {
                break;
            }
            if g.genomic_end < start_1based {
                continue;
            }
            for nd in self.idx.gene_nodes(gid as u32) {
                if nd.len == 0 {
                    continue;
                }
                let ns = nd.genomic_coord;
                let ne = ns + nd.len - 1;
                let ov_s = start_1based.max(ns);
                let ov_e = end_1based.min(ne);
                if ov_s > ov_e {
                    continue;
                }
                if ov_s == start_1based && ov_e == end_1based {
                    return true;
                }
                covered.push((ov_s, ov_e));
            }
        }

        if covered.is_empty() {
            return false;
        }
        covered.sort_unstable();
        if covered[0].0 != start_1based {
            return false;
        }
        let mut cur_end = covered[0].1;
        for &(s, e) in &covered[1..] {
            if s > cur_end.saturating_add(1) {
                return false;
            }
            if e > cur_end {
                cur_end = e;
                if cur_end >= end_1based {
                    return true;
                }
            }
        }
        cur_end >= end_1based
    }
}

/// Secondary coding isoform retained for alternative-exon fusion reading-frame annotation
/// (e.g., `EML4` exon 6b when absent from the MANE canonical transcript).
#[derive(Clone, Debug)]
struct AltCodingTx {
    is_pos: bool,
    exons_tx_order: Vec<(u32, u32)>,
    exon_tx_offsets: Vec<usize>,
    cds_start_tx: usize,
    cds_end_tx: usize,
    cds_start_phase: u8,
}

/// Canonical transcript ORF/HGVS/NMD & multi-isoform fusion frame annotator backed by
/// [`genomics_anno::orf::OrfAnnotator`].
pub struct OrfAnnotator {
    inner: genomics_anno::orf::OrfAnnotator,
    alt_coding_txs: FxHashMap<(u32, String), Vec<AltCodingTx>>,
    pub num_coding_txs: usize,
    pub num_total_txs: usize,
}

impl OrfAnnotator {
    /// Build an `OrfAnnotator` from a GTF2.2 file (`.gtf` or `.gtf.gz`) and an open `.lidx v2`
    /// index (zero genome FASTA required).
    pub fn from_gtf(gtf_path: &Path, idx: &MmapIndex) -> Result<Self> {
        let chrom_names: Vec<&str> = idx.chroms().iter().map(|c| idx.get_str(c.name)).collect();
        let provider = LidxExonSeqProvider::new(idx);
        let inner = genomics_anno::orf::OrfAnnotator::from_gtf(
            gtf_path,
            &chrom_names,
            &provider,
            rayon::current_num_threads(),
            None,
        )?;
        let alt_coding_txs = collect_alt_coding_txs(gtf_path, idx, None)?;
        let num_coding_txs = inner.num_coding_txs;
        let num_total_txs = inner.num_total_txs;
        Ok(Self {
            inner,
            alt_coding_txs,
            num_coding_txs,
            num_total_txs,
        })
    }

    /// Build a candidate-filtered `OrfAnnotator` retaining only genes overlapping staged variant
    /// loci (±20 bp) or matching split-read fusion partner genes.
    #[doc(hidden)]
    pub fn from_gtf_for_loci(
        gtf_path: &Path,
        idx: &MmapIndex,
        staged_variants: &StagedVariantCandidates,
        staged_fusions: &StagedFusionCandidates,
    ) -> Result<Self> {
        let chrom_names: Vec<&str> = idx.chroms().iter().map(|c| idx.get_str(c.name)).collect();
        let mut variant_loci: Vec<(u32, u32, u32)> = Vec::new();
        staged_variants.for_each_orf_locus(|cid, pos, ref_len| {
            variant_loci.push((cid, pos, ref_len));
        });
        let mut retain_partners: Vec<(u32, String, u32)> = Vec::new();
        staged_fusions.for_each_orf_partner(|cid, gene_name, bp| {
            retain_partners.push((cid, gene_name.to_owned(), bp));
        });
        let locus_filter = OrfLocusFilter::from_loci(
            chrom_names.len(),
            variant_loci,
            retain_partners.iter().map(|(cid, g, _)| (*cid, g.as_str())),
        );
        let provider = LidxExonSeqProvider::new(idx);
        let inner = genomics_anno::orf::OrfAnnotator::from_gtf(
            gtf_path,
            &chrom_names,
            &provider,
            rayon::current_num_threads(),
            Some(&locus_filter),
        )?;
        // Only perform the secondary GTF pass for alternative coding isoforms when at least one
        // protein-coding fusion partner's breakpoint misses all exons of its canonical transcript
        // (e.g. EML4 exon 6b). Non-coding or absent genes have no coding isoforms because
        // `genomics-anno` strictly prioritizes coding over non-coding transcripts per gene.
        let mut missed_fusion_genes: FxHashSet<(u32, String)> = FxHashSet::default();
        for (cid, gname, bp) in retain_partners {
            let txs = inner.canonical_txs(cid);
            let tx_opt = txs
                .iter()
                .find(|tx| tx.gene_name == gname && bp >= tx.tx_start && bp <= tx.tx_end)
                .or_else(|| txs.iter().find(|tx| tx.gene_name == gname));
            let needs_alt_coding = tx_opt.is_some_and(|tx| {
                tx.cds_start_tx.is_some()
                    && tx.cds_end_tx.is_some()
                    && !tx.exons_tx_order.iter().any(|&(es, ee)| bp >= es && bp <= ee)
            });
            if needs_alt_coding {
                missed_fusion_genes.insert((cid, gname));
            }
        }
        let alt_coding_txs = if missed_fusion_genes.is_empty() {
            FxHashMap::default()
        } else {
            collect_alt_coding_txs(gtf_path, idx, Some(&missed_fusion_genes))?
        };
        let num_coding_txs = inner.num_coding_txs;
        let num_total_txs = inner.num_total_txs;
        Ok(Self {
            inner,
            alt_coding_txs,
            num_coding_txs,
            num_total_txs,
        })
    }

    #[inline]
    pub fn inner(&self) -> &genomics_anno::orf::OrfAnnotator {
        &self.inner
    }

    /// Annotate a genomic variant `(lidx_chrom_id, pos_1based, ref_allele, alt_allele)` via
    /// [`genomics_anno::orf::OrfAnnotator::annotate`].
    #[inline]
    pub fn annotate(
        &self,
        lidx_chrom_id: u32,
        pos: u32,
        ref_allele: &[u8],
        alt_allele: &[u8],
    ) -> VariantOrfAnnotation {
        self.inner.annotate(lidx_chrom_id, pos, ref_allele, alt_allele)
    }

    /// Alias for [`Self::annotate`] (kept for source compatibility).
    #[inline]
    pub fn annotate_variant(
        &self,
        lidx_chrom_id: u32,
        pos: u32,
        ref_allele: &[u8],
        alt_allele: &[u8],
    ) -> VariantOrfAnnotation {
        self.annotate(lidx_chrom_id, pos, ref_allele, alt_allele)
    }

    /// Annotate the coding reading frame across a 5'->3' gene fusion breakpoint
    /// `(chrom_a, gene_a, bp_a) -> (chrom_b, gene_b, bp_b)`.
    ///
    /// Checks the MANE/canonical transcript first, then any secondary coding isoforms (resolving
    /// alternative fusion exons such as `EML4` exon 6b), with a `±4 bp` exon-boundary snap
    /// fallback. Returns `"In_Frame"`, `"Out_of_Frame"`, `"5UTR_to_CDS"`, `"CDS_to_5UTR"`,
    /// `"UTR"`, `"NonCoding"`, or `"Unknown"`.
    pub fn annotate_fusion_frame(
        &self,
        chrom_a: u32,
        gene_a: &str,
        bp_a: u32,
        chrom_b: u32,
        gene_b: &str,
        bp_b: u32,
    ) -> &'static str {
        let find_tx = |cid: u32, gname: &str, pos: u32| -> Option<&CanonicalTx> {
            let txs = self.inner.canonical_txs(cid);
            txs.iter()
                .find(|tx| tx.gene_name == gname && pos >= tx.tx_start && pos <= tx.tx_end)
                .or_else(|| txs.iter().find(|tx| tx.gene_name == gname))
        };
        let (Some(tx_a), Some(tx_b)) = (
            find_tx(chrom_a, gene_a, bp_a),
            find_tx(chrom_b, gene_b, bp_b),
        ) else {
            return "Unknown";
        };
        let alts_a: &[AltCodingTx] = self
            .alt_coding_txs
            .get(&(chrom_a, gene_a.to_owned()))
            .map_or(&[], Vec::as_slice);
        let alts_b: &[AltCodingTx] = self
            .alt_coding_txs
            .get(&(chrom_b, gene_b.to_owned()))
            .map_or(&[], Vec::as_slice);

        let resolve_partner =
            |tx: &CanonicalTx, alts: &[AltCodingTx], bp: u32, is_5p_partner: bool| -> Option<(usize, usize, usize, u8)> {
                if let (Some(cs), Some(ce)) = (tx.cds_start_tx, tx.cds_end_tx) {
                    if let Some(off) = genomic_to_tx_offset_tol(
                        &tx.exons_tx_order,
                        &tx.exon_tx_offsets,
                        tx.is_pos,
                        bp,
                        0,
                        is_5p_partner,
                    ) {
                        return Some((off, cs, ce, tx.cds_start_phase));
                    }
                }
                for alt in alts {
                    if let Some(off) = genomic_to_tx_offset_tol(
                        &alt.exons_tx_order,
                        &alt.exon_tx_offsets,
                        alt.is_pos,
                        bp,
                        0,
                        is_5p_partner,
                    ) {
                        return Some((off, alt.cds_start_tx, alt.cds_end_tx, alt.cds_start_phase));
                    }
                }
                if let (Some(cs), Some(ce)) = (tx.cds_start_tx, tx.cds_end_tx) {
                    if let Some(off) = genomic_to_tx_offset_tol(
                        &tx.exons_tx_order,
                        &tx.exon_tx_offsets,
                        tx.is_pos,
                        bp,
                        4,
                        is_5p_partner,
                    ) {
                        return Some((off, cs, ce, tx.cds_start_phase));
                    }
                }
                for alt in alts {
                    if let Some(off) = genomic_to_tx_offset_tol(
                        &alt.exons_tx_order,
                        &alt.exon_tx_offsets,
                        alt.is_pos,
                        bp,
                        4,
                        is_5p_partner,
                    ) {
                        return Some((off, alt.cds_start_tx, alt.cds_end_tx, alt.cds_start_phase));
                    }
                }
                None
            };

        let has_coding_a = tx_a.cds_start_tx.is_some() || !alts_a.is_empty();
        let has_coding_b = tx_b.cds_start_tx.is_some() || !alts_b.is_empty();
        if !has_coding_a || !has_coding_b {
            return "NonCoding";
        }
        let Some((off_a, cs_a, ce_a, phase_start_a)) = resolve_partner(tx_a, alts_a, bp_a, true)
        else {
            return "Unknown";
        };
        let Some((off_b, cs_b, ce_b, phase_start_b)) = resolve_partner(tx_b, alts_b, bp_b, false)
        else {
            return "Unknown";
        };

        let eff_cs_a = cs_a + (phase_start_a as usize);
        let eff_cs_b = cs_b + (phase_start_b as usize);

        if off_a >= ce_a || off_b >= ce_b {
            return "UTR";
        }
        if off_a < eff_cs_a && off_b < eff_cs_b {
            return "UTR";
        }
        if off_a < eff_cs_a {
            return "5UTR_to_CDS";
        }
        if off_b < eff_cs_b {
            return "CDS_to_5UTR";
        }
        let kept_a = (off_a + 1).saturating_sub(eff_cs_a);
        let phase_b = off_b.saturating_sub(eff_cs_b) % 3;
        if kept_a % 3 == phase_b {
            "In_Frame"
        } else {
            "Out_of_Frame"
        }
    }
}

fn genomic_to_tx_offset(
    exons_tx_order: &[(u32, u32)],
    exon_tx_offsets: &[usize],
    is_pos: bool,
    gpos: u32,
) -> Option<usize> {
    for (i, &(es, ee)) in exons_tx_order.iter().enumerate() {
        if gpos >= es && gpos <= ee {
            let local = if is_pos {
                (gpos - es) as usize
            } else {
                (ee - gpos) as usize
            };
            return Some(exon_tx_offsets[i] + local);
        }
    }
    None
}

fn genomic_to_tx_offset_tol(
    exons_tx_order: &[(u32, u32)],
    exon_tx_offsets: &[usize],
    is_pos: bool,
    gpos: u32,
    tol: u32,
    is_5p_partner: bool,
) -> Option<usize> {
    if let Some(off) = genomic_to_tx_offset(exons_tx_order, exon_tx_offsets, is_pos, gpos) {
        return Some(off);
    }
    if tol == 0 {
        return None;
    }
    let mut best: Option<(u32, usize)> = None;
    for (i, &(es, ee)) in exons_tx_order.iter().enumerate() {
        let boundary = match (is_pos, is_5p_partner) {
            (true, true) => ee,
            (true, false) => es,
            (false, true) => es,
            (false, false) => ee,
        };
        let dist = gpos.abs_diff(boundary);
        if dist <= tol {
            let local = if is_pos {
                (boundary - es) as usize
            } else {
                (ee - boundary) as usize
            };
            let off = exon_tx_offsets[i] + local;
            if best.is_none_or(|(bd, _)| dist < bd) {
                best = Some((dist, off));
            }
        }
    }
    best.map(|(_, off)| off)
}

/// Lightweight GTF pass extracting secondary coding isoform exon/CDS coordinates ONLY for
/// fusion partner genes (or all genes when `keep_genes` is `None`).
fn collect_alt_coding_txs(
    gtf_path: &Path,
    idx: &MmapIndex,
    keep_genes: Option<&FxHashSet<(u32, String)>>,
) -> Result<FxHashMap<(u32, String), Vec<AltCodingTx>>> {
    struct MiniTx {
        chrom_id: u32,
        gene_name: String,
        is_pos: bool,
        exons: Vec<(u32, u32)>,
        cds: Vec<(u32, u32, u8)>,
        stops: Vec<(u32, u32)>,
    }

    let mut canon_to_lidx: FxHashMap<String, u32> = FxHashMap::default();
    let keep_cids: Option<FxHashSet<u32>> = keep_genes.map(|ks| ks.iter().map(|(c, _)| *c).collect());
    for (cid, c) in idx.chroms().iter().enumerate() {
        let cid_u32 = cid as u32;
        if keep_cids.as_ref().is_some_and(|kc| !kc.contains(&cid_u32)) {
            continue;
        }
        canon_to_lidx.insert(canonical_chrom(idx.get_str(c.name)), cid_u32);
    }
    if canon_to_lidx.is_empty() {
        return Ok(FxHashMap::default());
    }
    let keep_gene_names: Option<FxHashSet<&str>> =
        keep_genes.map(|ks| ks.iter().map(|(_, g)| g.as_str()).collect());

    let mut f = File::open(gtf_path).map_err(|source| LorisError::IoPath {
        path: gtf_path.to_path_buf(),
        source,
    })?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    let is_gz = n == 2 && magic == [0x1F, 0x8B];
    let chained = Cursor::new(magic).take(n as u64).chain(f);
    let mut rdr: Box<dyn Read> = if is_gz {
        Box::new(MultiGzDecoder::new(BufReader::with_capacity(
            1024 * 1024,
            chained,
        )))
    } else {
        Box::new(BufReader::with_capacity(256 * 1024, chained))
    };

    let mut txs: FxHashMap<String, MiniTx> = FxHashMap::default();
    let mut last_chrom_raw: Vec<u8> = Vec::new();
    let mut last_chrom_cid: Option<u32> = None;
    let mut has_last_chrom = false;
    let mut buf = vec![0u8; 512 * 1024];
    let mut valid = 0usize;

    let mut handle_line = |mut raw: &[u8]| {
        if raw.last() == Some(&b'\r') {
            raw = &raw[..raw.len() - 1];
        }
        if raw.is_empty() || raw[0] == b'#' {
            return;
        }
        let Some(t0) = memchr::memchr(b'\t', raw) else {
            return;
        };
        let chr_b = &raw[..t0];
        let cid = if has_last_chrom && chr_b == last_chrom_raw.as_slice() {
            match last_chrom_cid {
                Some(c) => c,
                None => return,
            }
        } else {
            last_chrom_raw.clear();
            last_chrom_raw.extend_from_slice(chr_b);
            has_last_chrom = true;
            let c = std::str::from_utf8(chr_b)
                .ok()
                .and_then(|s| canon_to_lidx.get(&canonical_chrom(s)).copied());
            last_chrom_cid = c;
            match c {
                Some(c) => c,
                None => return,
            }
        };
        let r1 = &raw[t0 + 1..];
        let Some(t1) = memchr::memchr(b'\t', r1) else {
            return;
        };
        let r2 = &r1[t1 + 1..];
        let Some(t2) = memchr::memchr(b'\t', r2) else {
            return;
        };
        let feat_b = &r2[..t2];
        if feat_b != b"exon" && feat_b != b"CDS" && feat_b != b"stop_codon" {
            return;
        }
        let Ok(s) = std::str::from_utf8(&r2[t2 + 1..]) else {
            return;
        };
        let mut cols = s.split('\t');
        let (Some(st_s), Some(en_s), Some(_sc), Some(strand), Some(frame_s), Some(attrs)) = (
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
        ) else {
            return;
        };
        let gene_name = extract_gtf_attr(attrs, "gene_name")
            .or_else(|| extract_gtf_attr(attrs, "gene_id"))
            .unwrap_or("");
        if let Some(ref kgn) = keep_gene_names {
            if !kgn.contains(gene_name) {
                return;
            }
        }
        let Some(tx_id) = extract_gtf_attr(attrs, "transcript_id") else {
            return;
        };
        let (Ok(start), Ok(end)) = (st_s.parse::<u32>(), en_s.parse::<u32>()) else {
            return;
        };
        if start == 0 || start > end {
            return;
        }
        let is_pos = strand != "-";
        let entry = txs.entry(tx_id.to_owned()).or_insert_with(|| MiniTx {
            chrom_id: cid,
            gene_name: gene_name.to_owned(),
            is_pos,
            exons: Vec::new(),
            cds: Vec::new(),
            stops: Vec::new(),
        });
        match feat_b {
            b"exon" => entry.exons.push((start, end)),
            b"CDS" => {
                let phase = frame_s.parse::<u8>().unwrap_or(0).min(2);
                entry.cds.push((start, end, phase));
            }
            b"stop_codon" => entry.stops.push((start, end)),
            _ => {}
        }
    };

    loop {
        if valid == buf.len() {
            buf.resize(buf.len() * 2, 0);
        }
        let n = rdr.read(&mut buf[valid..])?;
        if n == 0 {
            if valid > 0 {
                handle_line(&buf[..valid]);
            }
            break;
        }
        valid += n;
        if let Some(last_nl) = memchr::memrchr(b'\n', &buf[..valid]) {
            let mut start = 0usize;
            for nl in memchr::memchr_iter(b'\n', &buf[..=last_nl]) {
                handle_line(&buf[start..nl]);
                start = nl + 1;
            }
            let rem = valid - (last_nl + 1);
            if rem > 0 {
                buf.copy_within(last_nl + 1..valid, 0);
            }
            valid = rem;
        }
    }

    let mut out: FxHashMap<(u32, String), Vec<AltCodingTx>> = FxHashMap::default();
    let mut keys: Vec<String> = txs.keys().cloned().collect();
    keys.sort_unstable();
    for tid in keys {
        let mut raw = txs.remove(&tid).unwrap();
        if raw.exons.is_empty() || raw.cds.is_empty() {
            continue;
        }
        raw.exons.sort_unstable();
        raw.exons.dedup();
        if !raw.is_pos {
            raw.exons.reverse();
        }
        let mut exon_tx_offsets = Vec::with_capacity(raw.exons.len() + 1);
        let mut acc_len = 0usize;
        exon_tx_offsets.push(0);
        for &(es, ee) in &raw.exons {
            acc_len += (ee - es + 1) as usize;
            exon_tx_offsets.push(acc_len);
        }
        raw.cds.sort_unstable_by_key(|&(s, e, _)| (s, e));
        let (cds_5p, phase) = if raw.is_pos {
            (raw.cds.first().unwrap().0, raw.cds.first().unwrap().2)
        } else {
            (raw.cds.last().unwrap().1, raw.cds.last().unwrap().2)
        };
        let mut cds_3p = if raw.is_pos {
            raw.cds.last().unwrap().1
        } else {
            raw.cds.first().unwrap().0
        };
        for &(ss, se) in &raw.stops {
            if raw.is_pos {
                cds_3p = cds_3p.max(se);
            } else {
                cds_3p = cds_3p.min(ss);
            }
        }
        let Some(cds_start_tx) =
            genomic_to_tx_offset(&raw.exons, &exon_tx_offsets, raw.is_pos, cds_5p)
        else {
            continue;
        };
        let Some(cds_end_tx) =
            genomic_to_tx_offset(&raw.exons, &exon_tx_offsets, raw.is_pos, cds_3p).map(|p| p + 1)
        else {
            continue;
        };
        out.entry((raw.chrom_id, raw.gene_name))
            .or_default()
            .push(AltCodingTx {
                is_pos: raw.is_pos,
                exons_tx_order: raw.exons,
                exon_tx_offsets,
                cds_start_tx,
                cds_end_tx,
                cds_start_phase: phase,
            });
    }
    Ok(out)
}

#[inline]
fn extract_gtf_attr<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    let mut rest = attrs;
    while let Some(pos) = rest.find(key) {
        let before_ok = pos == 0
            || matches!(
                rest.as_bytes()[pos - 1],
                b' ' | b'\t' | b';'
            );
        let after = &rest[pos + key.len()..];
        if before_ok && after.starts_with(' ') {
            let trimmed = after.trim_start();
            if let Some(quoted) = trimmed.strip_prefix('"') {
                if let Some(end) = quoted.find('"') {
                    return Some(&quoted[..end]);
                }
            }
        }
        rest = after;
    }
    None
}
