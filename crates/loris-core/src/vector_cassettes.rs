//! Built-in PerturbAtlas engineering/selection cassette panel (re-exported from
//! [`genomics_qc::vector_cassettes`]).
//!
//! Covers all 17 canonical lentiviral, CRISPR, degron, reporter, and antibiotic-selection
//! cassettes (`PuroR`, `BlastR`, `HygroR`, `NeoR_G418`, `ZeoR`, `EGFP`, `mCherry`, `mTagBFP2`,
//! `Luc2`, `WPRE`, `SpCas9`, `Cas12a`, `rtTA3`, `Cre`, `mAID`, `FKBP12_F36V`, `OsTIR1`) with
//! exact GRCh38-colliding 21-mer subtraction.

pub use genomics_qc::vector_cassettes::{BUILTIN_VECTOR_CASSETTES, GRCH38_COLLIDING_VECTOR_K21};
