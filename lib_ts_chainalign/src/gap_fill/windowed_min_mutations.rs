//! Fill the gap between two chained inexact anchors with an optimal alignment that contains no anchor.
//!
//! The aligners are multicriteria Dijkstras over anchor-free alignments, see [`pareto_search`].

pub mod gap_affine;
pub mod pareto_search;
pub mod ts_12_jump;
pub mod ts_34_jump;
