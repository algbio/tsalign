//! Experimental sequence alignment with template switch mutations (TSMs).
//!
//! The performance target is 1,024 bp per sequence. Longer inputs are in scope.
//! Metric v1 permits reverse TSMs and forbids forward events (repeats).

use compact_genome::implementation::alphabets::dna_alphabet::DnaAlphabet;
use generic_a_star::cost::U32Cost;
pub use lib_tsalign::alignment_geometry::AlignmentRange;
use lib_tsalign::{
    alignment_geometry::InvalidAlignmentRange, alignment_result::AlignmentResult,
    config::TemplateSwitchConfig,
};
use thiserror::Error;

/// The fixed scoring metric in the plain tsalign configuration format.
pub const METRIC_V1: &str = include_str!("../metric-v1.tsa");

/// Parsed A/C/G/T metric used by tsaialign.
pub type Metric = TemplateSwitchConfig<DnaAlphabet, U32Cost>;

#[derive(Debug, Error)]
pub enum MetricError {
    #[error("Invalid tsaialign scoring configuration: {0}")]
    Invalid(#[from] lib_tsalign::error::Error),
    #[error("The supplied scoring configuration differs from tsaialign metric v1")]
    Mismatch,
}

/// Errors returned by the experimental full-length aligner.
#[derive(Debug, Error)]
pub enum AlignError {
    #[error(transparent)]
    Metric(#[from] MetricError),
    #[error(transparent)]
    Range(#[from] InvalidAlignmentRange),
    #[error(
        "tsaialign alignment is not implemented yet (reference {reference_name:?}, query {query_name:?})"
    )]
    NotImplemented {
        reference_name: String,
        query_name: String,
    },
}

/// Align both complete DNA sequences, supplied as ASCII bytes.
pub fn align(
    reference: &[u8],
    query: &[u8],
    metric: Option<&str>,
) -> Result<AlignmentResult<U32Cost>, AlignError> {
    let range = AlignmentRange::new_complete(reference.len(), query.len());
    align_in_range("reference", reference, "query", query, &range, metric)
}

/// Align half-open ranges within two complete, ungapped sequences with the given names.
///
/// Metric and range validation precede alignment. The current stub returns
/// [`AlignError::NotImplemented`] after validation.
pub fn align_in_range(
    reference_name: &str,
    reference: &[u8],
    query_name: &str,
    query: &[u8],
    range: &AlignmentRange,
    metric: Option<&str>,
) -> Result<AlignmentResult<U32Cost>, AlignError> {
    resolve_metric(metric)?;
    range.validate(reference.len(), query.len())?;
    Err(AlignError::NotImplemented {
        reference_name: reference_name.to_owned(),
        query_name: query_name.to_owned(),
    })
}

/// Resolve an optional plain-text metric to the bundled v1 configuration.
///
/// Equal costs are accepted regardless of whitespace or redundant step boundaries.
pub fn resolve_metric(explicit: Option<&str>) -> Result<Metric, MetricError> {
    let fixed = METRIC_V1.parse()?;
    if let Some(text) = explicit
        && !same_metric(&text.parse()?, &fixed)
    {
        return Err(MetricError::Mismatch);
    }
    Ok(fixed)
}

fn same_metric(a: &Metric, b: &Metric) -> bool {
    a.base_cost == b.base_cost
        && a.primary_edit_costs == b.primary_edit_costs
        && a.secondary_forward_edit_costs == b.secondary_forward_edit_costs
        && a.secondary_reverse_edit_costs == b.secondary_reverse_edit_costs
        && a.rq_qr_offset_costs.same_values(&b.rq_qr_offset_costs)
        && a.rr_qq_offset_costs.same_values(&b.rr_qq_offset_costs)
        && a.length_costs.same_values(&b.length_costs)
        && a.length_difference_costs
            .same_values(&b.length_difference_costs)
        && a.forward_anti_descendant_gap_costs
            .same_values(&b.forward_anti_descendant_gap_costs)
        && a.reverse_anti_descendant_gap_costs
            .same_values(&b.reverse_anti_descendant_gap_costs)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stub_propagates_metric_errors_before_reporting_its_status() {
        for metric in [None, Some(METRIC_V1)] {
            assert!(matches!(
                align(b"AC", b"AG", metric),
                Err(AlignError::NotImplemented { .. })
            ));
        }
        let changed = METRIC_V1.replace("rrr_cost = 2", "rrr_cost = 3");
        assert!(matches!(
            align(b"AC", b"AG", Some(&changed)),
            Err(AlignError::Metric(MetricError::Mismatch))
        ));
    }

    #[test]
    fn stub_validates_reference_and_query_bounds() {
        for range in [
            AlignmentRange::new(1, 0, 3, 1),
            AlignmentRange::new(3, 2, 3, 2),
        ] {
            assert!(matches!(
                align_in_range("r", b"ACG", "q", b"TT", &range, None),
                Err(AlignError::NotImplemented { .. })
            ));
        }
        for range in [
            AlignmentRange::new(2, 0, 1, 1),
            AlignmentRange::new(0, 0, 3, 3),
        ] {
            assert!(matches!(
                align_in_range("r", b"ACG", "q", b"TT", &range, None),
                Err(AlignError::Range(_))
            ));
        }
    }

    #[test]
    fn only_four_repeat_base_costs_differ_from_chainer() {
        let mut expected: Metric = lib_ts_chainalign::costs::DEFAULT_CONFIG_TSA
            .parse()
            .unwrap();
        let forbidden = u32::MAX.into();
        expected.base_cost.rrf = forbidden;
        expected.base_cost.rqf = forbidden;
        expected.base_cost.qrf = forbidden;
        expected.base_cost.qqf = forbidden;
        assert_eq!(resolve_metric(None).unwrap(), expected);
    }

    #[test]
    fn accepts_equivalent_explicit_metric() {
        let equivalent = METRIC_V1
            .replace("rrr_cost = 2", "rrr_cost = 02")
            .replace("-100 -20 -10 11 21 101", "-100 101")
            .replace("inf    0   0   0  0  0 inf", "inf 0 inf");
        assert_eq!(
            resolve_metric(Some(&equivalent)).unwrap(),
            resolve_metric(None).unwrap()
        );
    }

    #[test]
    fn rejects_changed_costs() {
        for text in [
            METRIC_V1.replace("qrf_cost = inf", "qrf_cost = 30"),
            METRIC_V1.replace("rrr_cost = 2", "rrr_cost = 3"),
            METRIC_V1.replace("-300 301", "-300 302"),
        ] {
            assert!(matches!(
                resolve_metric(Some(&text)),
                Err(MetricError::Mismatch)
            ));
        }
    }

    #[test]
    fn rejects_unparseable_metric() {
        assert!(matches!(
            resolve_metric(Some("invalid")),
            Err(MetricError::Invalid(_))
        ));
    }
}
