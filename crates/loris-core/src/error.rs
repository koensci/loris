//! Error types for Loris.

use std::path::PathBuf;
use thiserror::Error;

pub type Result<T> = std::result::Result<T, LorisError>;

#[derive(Error, Debug)]
pub enum LorisError {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),

    #[error("I/O error at {path}: {source}")]
    IoPath {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },

    #[error("Langur core error: {0}")]
    Langur(#[from] langur_core::LangurError),

    #[error("invalid .lann database: {0}")]
    InvalidAnn(String),

    #[error("reference genome mismatch between .lann and .lidx: {0}")]
    RefMismatch(String),

    #[error("parse error: {0}")]
    Parse(String),

    #[error("invalid parameter: {0}")]
    InvalidParam(String),
}
