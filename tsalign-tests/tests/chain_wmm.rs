//! End-to-end tests of tschainalign with the windowed-min-mutations lower bound for inexact chaining
//! (`--inexact-chaining-lower-bound windowed-min-mutations`).
//!
//! The parameter combinations with inexact anchors of a selection of the files of `chain_test_files` are run through
//! all checks of [`chain_common`] (the exact anchors do not use the inexact lower bound).
//! Additionally, the chain cost is compared with the chain cost with the default `max-match-run` lower bound.
//! The two strategies fill the gaps between anchors under different restrictions, but so far their chain costs
//! have been equal on all inputs (including the larger benchmark inputs of #224),
//! so a difference most likely points to a bug in one of them.

use chain_common::{
    Case, MAX_MATCH_RUN, RunOutcome, WINDOWED_MIN_MUTATIONS, read_pair_fasta, run_cases,
    run_chain_with_lower_bound,
};

mod chain_common;

const FILES: &[&str] = &[
    "test_files/error.pair.fa",
    "test_files/twin_100_0.01.fa",
    "test_files/twin_100_gap10.fa",
    "test_files/twin_10_0.1.fa",
    "test_files/twin_10_0.3.fa",
    "test_files/twin_10_no_anchors.fa",
    "test_files/twin_10_repetitive.fa",
    "test_files/twin_10_ts.fa",
    "test_files/twin_10_ts_only.fa",
    "test_files/twin_20_badends.fa",
    "test_files/twin_a.fa",
    "test_files/twin_double_gap.fa",
    "test_files/twin_in_place_inversion.fa",
    "test_files/twin_intra_forward_jump.fa",
    "test_files/twin_repeat_rr.fa",
    "test_files/twin_show_ts_small.fa",
];

fn inexact_cases() -> Vec<Case> {
    FILES
        .iter()
        .map(|path| {
            let (reference, query) = read_pair_fasta(path, b"");
            let case = Case::new(*path, reference, query);
            let grid: Vec<_> = case
                .grid
                .iter()
                .copied()
                .filter(|&(_, max_anchor_mutations)| max_anchor_mutations > 0)
                .collect();
            case.with_grid(grid)
                .with_inexact_lower_bound(WINDOWED_MIN_MUTATIONS)
        })
        .collect()
}

#[test]
fn windowed_min_mutations_test_files() {
    run_cases(&inexact_cases());
}

#[test]
fn windowed_min_mutations_chain_cost_equals_max_match_run() {
    let mut violations = Vec::new();
    for case in inexact_cases() {
        for &(k, max_anchor_mutations) in &case.grid {
            let chain_cost = |inexact_lower_bound| match run_chain_with_lower_bound(
                &case.reference,
                &case.query,
                k,
                max_anchor_mutations,
                inexact_lower_bound,
            ) {
                RunOutcome::Success(result) => Ok(result.chain_cost),
                other => Err(format!("{inexact_lower_bound}: {other}")),
            };
            let params = format!(
                "{}, k = {k}, max_anchor_mutations = {max_anchor_mutations}",
                case.name
            );
            match (
                chain_cost(WINDOWED_MIN_MUTATIONS),
                chain_cost(MAX_MATCH_RUN),
            ) {
                (Ok(wmm), Ok(mmr)) if wmm != mmr => violations.push(format!(
                    "{params}: chain cost {wmm:?} with {WINDOWED_MIN_MUTATIONS} differs from chain cost {mmr:?} with {MAX_MATCH_RUN}"
                )),
                (Ok(_), Ok(_)) => {}
                (wmm, mmr) => violations.push(format!("{params}: {wmm:?} {mmr:?}")),
            }
        }
    }
    assert!(violations.is_empty(), "{}", violations.join("\n"));
}
