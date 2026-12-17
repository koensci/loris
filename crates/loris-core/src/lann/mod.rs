//! `.gann v1` (`GENANN01`) + backwards-compatible `.lann v1` / `.sann v1` companion binary
//! annotation & cell-line fingerprint database.
//!
//! Stores canonical genomic-coordinate tracks (gnomAD exonic SNPs, REDIportal RNA editing sites,
//! ClinVar/CancerHotspots/CIViC hotspots, Panel-of-Normals sites, 3'-enriched cell-line & cohort
//! SNP fingerprint panel with packed 2-bit reference genotypes, monoallelic/problematic masked
//! regions, optional `±20 bp` intronic splice flanks, and human-subtracted microbial/viral/vector
//! k-mer panels) in a 64-byte-aligned `bytemuck::Pod` mmap container.

pub mod build;
pub mod format;

pub use build::{build_gann_from_files, build_lann_from_files, BuildDbConfig, BuildDbStats};
pub use format::{
    bind_lann_to_lidx, bind_lann_to_lidx_with_force, canonical_chrom, complement_base,
    decode_base_2bit, encode_base_2bit, pack_microbial_entry, unpack_microbial_kmer,
    unpack_microbial_taxon, write_gann, write_lann, AnnChromRecord, AnnDbKind, AnnFormat,
    AnnHeader, AnnSectionEntry, AnnSectionTag, AnnSummary, CellLineGenotype, CellLineRecord,
    FpSnpRecord, GannBuffers, GannChromRecord, GannHeader, GannSectionTag, GnomadSnpRecord,
    HotspotRecord, LannBinding, LannBuffers, MaskedRegionKind, MaskedRegionRecord,
    MicrobialCategory, MicrobialTaxonRecord, MmapAnn, PonSiteRecord, RediSiteRecord,
    SpliceFlankRecord, StrRef, GANN_MAGIC, LANN_MAGIC, LANN_VERSION,
};
