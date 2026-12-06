//! melm as a library: the ELM library cache, motif assignment, masking,
//! FASTA handling, ANCHOR, and the motif statistics used to score matches.
//! The `melm` binary (src/main.rs) and the benchmark (src/bin) build on it.

pub mod anchor;
pub mod assign;
pub mod cassettes;
pub mod charge;
pub mod cli;
pub mod clusters;
pub mod context;
pub mod disorder;
pub mod fasta;
pub mod library;
pub mod repeats;
pub mod stats;
