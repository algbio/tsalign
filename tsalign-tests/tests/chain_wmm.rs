//! End-to-end tests of tschainalign with the windowed-min-mutations lower bound for inexact chaining
//! (`--inexact-chaining-lower-bound windowed-min-mutations`).
//!
//! The parameter combinations with inexact anchors of a selection of the files of `chain_test_files` are run through
//! all checks of [`chain_common`] (the exact anchors do not use the inexact lower bound).
//! Additionally, the chain cost is compared with the chain cost with the default `max-match-run` lower bound.
//! The two strategies fill the gaps between anchors under different restrictions, but so far their chain costs
//! have been equal on all inputs (including the larger benchmark inputs of #224),
//! so a difference most likely points to a bug in one of them.
//!
//! Finally, the default of `--inexact-chaining-lower-bound` is tested: windowed-min-mutations for
//! `--max-anchor-mutations >= 2`, max-match-run for `--max-anchor-mutations 1`.

use std::{fs, path::Path};

use chain_common::{
    CONFIG, Case, MAX_MATCH_RUN, RunOutcome, WINDOWED_MIN_MUTATIONS, read_pair_fasta, run_cases,
    run_chain_with_lower_bound, run_tsalign_output, run_tsalign_raw, scratch_path,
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

/// The input of the tests of the default lower bound: short, such that preprocessing is quick for all `m`.
const DEFAULT_INPUT: &str = "test_files/twin_20_badends.fa";

/// The anchor size of the tests of the default lower bound.
const DEFAULT_K: u32 = 9;

/// Run `tsalign align` with tschainalign on [`DEFAULT_INPUT`] and return its log (stdout and stderr), its output
/// file (`-o`) and the names of the cache files that it wrote into a fresh cache directory.
fn align_with_lower_bound(
    max_anchor_mutations: u8,
    inexact_lower_bound: Option<&str>,
) -> (String, String, Vec<String>) {
    let cache_directory = scratch_path("wmm-default-cache");
    fs::create_dir_all(&cache_directory).unwrap();
    let output_file = scratch_path("wmm-default.toml");
    let mut args: Vec<String> = [
        "align",
        "--alignment-method",
        "a-star-chain-ts",
        "--alphabet",
        "dna",
        "-c",
        CONFIG,
        "-l",
        "info",
        "-k",
        &DEFAULT_K.to_string(),
        "--max-anchor-mutations",
        &max_anchor_mutations.to_string(),
        "--cache-directory",
        &cache_directory.display().to_string(),
        "-p",
        DEFAULT_INPUT,
        "-o",
        &output_file.display().to_string(),
    ]
    .map(String::from)
    .into();
    if let Some(inexact_lower_bound) = inexact_lower_bound {
        args.extend([
            "--inexact-chaining-lower-bound".to_string(),
            inexact_lower_bound.to_string(),
        ]);
    }
    let output = run_tsalign_output(&args);
    // The terminal logger writes info messages to stdout and errors to stderr.
    let log = format!(
        "{}{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(
        output.status.success(),
        "m = {max_anchor_mutations}, {inexact_lower_bound:?}: tsalign failed\n{log}"
    );
    // Drop the timings, which differ between runs.
    let result = fs::read_to_string(&output_file)
        .unwrap()
        .lines()
        .filter(|line| !line.contains("seconds = "))
        .collect::<Vec<_>>()
        .join("\n");
    (log, result, cache_file_names(&cache_directory))
}

fn cache_file_names(cache_directory: &Path) -> Vec<String> {
    let mut names: Vec<_> = fs::read_dir(cache_directory)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

/// The lower bound kinds in the names of the cache files (`<hash>-<k>-<m>-<wmm|mmr>-<max_n>.tsc`).
fn cache_file_kinds(names: &[String]) -> Vec<&str> {
    names
        .iter()
        .map(|name| {
            let parts: Vec<_> = name.trim_end_matches(".tsc").split('-').collect();
            assert_eq!(parts.len(), 5, "unexpected cache file name {name}");
            parts[3]
        })
        .collect()
}

/// The CLI default of `--inexact-chaining-lower-bound` is windowed-min-mutations for `--max-anchor-mutations >= 2`
/// and max-match-run for `--max-anchor-mutations 1`.
/// The lower bound in use is visible in the name of the cache file (`wmm` or `mmr`) and in the log,
/// and the default run aligns like a run with the same lower bound given explicitly.
#[test]
fn default_lower_bound_depends_on_max_anchor_mutations() {
    for (max_anchor_mutations, expected, short) in [
        (1, MAX_MATCH_RUN, "mmr"),
        (2, WINDOWED_MIN_MUTATIONS, "wmm"),
        (3, WINDOWED_MIN_MUTATIONS, "wmm"),
    ] {
        let (log, result, cache_files) = align_with_lower_bound(max_anchor_mutations, None);
        assert_eq!(
            cache_file_kinds(&cache_files),
            vec![short],
            "m = {max_anchor_mutations}: {cache_files:?}"
        );
        let log_line = format!(
            "Using inexact chaining lower bound {expected} for k = {DEFAULT_K} and max_anchor_mutations = {max_anchor_mutations}"
        );
        assert!(
            log.contains(&log_line),
            "m = {max_anchor_mutations}: missing log line {log_line:?}\nlog:\n{log}"
        );

        let (_, explicit_result, explicit_cache_files) =
            align_with_lower_bound(max_anchor_mutations, Some(expected));
        assert_eq!(
            explicit_cache_files, cache_files,
            "m = {max_anchor_mutations}"
        );
        assert_eq!(
            explicit_result, result,
            "m = {max_anchor_mutations}: the default run differs from the run with {expected}"
        );
    }
}

/// An explicit `--inexact-chaining-lower-bound` always wins over the default.
#[test]
fn explicit_lower_bound_overrides_default() {
    for (max_anchor_mutations, explicit, short) in [
        (1, WINDOWED_MIN_MUTATIONS, "wmm"),
        (2, MAX_MATCH_RUN, "mmr"),
    ] {
        let (log, _, cache_files) = align_with_lower_bound(max_anchor_mutations, Some(explicit));
        assert_eq!(
            cache_file_kinds(&cache_files),
            vec![short],
            "m = {max_anchor_mutations}, {explicit}: {cache_files:?}"
        );
        assert!(
            log.contains(&format!("Using inexact chaining lower bound {explicit} ")),
            "m = {max_anchor_mutations}, {explicit}\nlog:\n{log}"
        );
    }
}

/// `tsalign preprocess` resolves the default the same way as `tsalign align`, so `align` finds the preprocessed
/// cache files with `--force-no-preprocessing`, and the lower bounds of one kind are never used for the other.
#[test]
fn preprocess_uses_the_same_default_as_align() {
    for (max_anchor_mutations, short, other) in [
        (1, "mmr", WINDOWED_MIN_MUTATIONS),
        (2, "wmm", MAX_MATCH_RUN),
    ] {
        let cache_directory = scratch_path("wmm-default-preprocess-cache");
        let cache = cache_directory.display().to_string();
        let preprocess: Vec<String> = [
            "preprocess",
            "--alphabet",
            "dna",
            "-c",
            CONFIG,
            "-l",
            "warn",
            "-k",
            &DEFAULT_K.to_string(),
            "--max-anchor-mutations",
            &max_anchor_mutations.to_string(),
            "--cache-directory",
            &cache,
            "64",
        ]
        .map(String::from)
        .into();
        let (status, stderr) = run_tsalign_raw(&preprocess);
        assert!(
            status.success(),
            "m = {max_anchor_mutations}\nstderr:\n{stderr}"
        );
        let cache_files = cache_file_names(&cache_directory);
        assert!(
            !cache_files.is_empty()
                && cache_file_kinds(&cache_files)
                    .iter()
                    .all(|kind| *kind == short),
            "m = {max_anchor_mutations}: {cache_files:?}"
        );

        let align = |lower_bound: Option<&str>| {
            let mut args: Vec<String> = [
                "align",
                "--alignment-method",
                "a-star-chain-ts",
                "--alphabet",
                "dna",
                "-c",
                CONFIG,
                "-l",
                "warn",
                "-k",
                &DEFAULT_K.to_string(),
                "--max-anchor-mutations",
                &max_anchor_mutations.to_string(),
                "--cache-directory",
                &cache,
                "--force-no-preprocessing",
                "-p",
                DEFAULT_INPUT,
            ]
            .map(String::from)
            .into();
            if let Some(lower_bound) = lower_bound {
                args.extend([
                    "--inexact-chaining-lower-bound".to_string(),
                    lower_bound.to_string(),
                ]);
            }
            run_tsalign_raw(&args)
        };
        let (status, stderr) = align(None);
        assert!(
            status.success(),
            "m = {max_anchor_mutations}: align did not find the preprocessed default lower bounds\nstderr:\n{stderr}"
        );
        let (status, stderr) = align(Some(other));
        assert!(
            !status.success()
                && stderr.contains("--force-no-preprocessing is set, but no cache file found"),
            "m = {max_anchor_mutations}: align with {other} used the cache of the other lower bound\nstderr:\n{stderr}"
        );
    }
}

/// Without an explicit `--inexact-chaining-lower-bound`, parameters that windowed-min-mutations does not support
/// (k > 127 or `--max-anchor-mutations` >= 4) fall back to max-match-run, in `tsalign align` and in
/// `tsalign preprocess`. An explicit windowed-min-mutations is rejected for them, see `chain_invalid_parameters.rs`.
#[test]
fn default_falls_back_to_max_match_run_if_windowed_min_mutations_is_unsupported() {
    let (log, _, cache_files) = align_with_lower_bound(4, None);
    assert_eq!(
        cache_file_kinds(&cache_files),
        vec!["mmr"],
        "{cache_files:?}"
    );
    let log_line = format!(
        "Using inexact chaining lower bound {MAX_MATCH_RUN} for k = {DEFAULT_K} and max_anchor_mutations = 4"
    );
    assert!(
        log.contains(&log_line),
        "missing log line {log_line:?}\nlog:\n{log}"
    );

    // `None` means that k is inferred from the sequence lengths.
    for (k, max_anchor_mutations) in [
        (Some(128), 1),
        (Some(128), 2),
        (Some(255), 3),
        (Some(9), 4),
        (None, 4),
    ] {
        let cache_directory = scratch_path("wmm-fallback-preprocess-cache");
        let mut args: Vec<String> = [
            "preprocess",
            "--alphabet",
            "dna",
            "-c",
            CONFIG,
            "-l",
            "warn",
        ]
        .map(String::from)
        .into();
        if let Some(k) = k {
            args.extend(["-k".to_string(), k.to_string()]);
        }
        args.extend([
            "--max-anchor-mutations".to_string(),
            max_anchor_mutations.to_string(),
            "--cache-directory".to_string(),
            cache_directory.display().to_string(),
            "16".to_string(),
        ]);
        let (status, stderr) = run_tsalign_raw(&args);
        assert!(
            status.success(),
            "k = {k:?}, m = {max_anchor_mutations}\nstderr:\n{stderr}"
        );
        let cache_files = cache_file_names(&cache_directory);
        assert!(
            !cache_files.is_empty()
                && cache_file_kinds(&cache_files)
                    .iter()
                    .all(|kind| *kind == "mmr"),
            "k = {k:?}, m = {max_anchor_mutations}: {cache_files:?}"
        );
    }
}
