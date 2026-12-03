use std::{path::Path, process::Command};

fn error(fasta: &str, args: &[&str]) -> String {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_tsalign"))
        .current_dir(root)
        .args([
            "align",
            "--alignment-method",
            "tsaialign",
            "--pair-fasta",
            fasta,
        ])
        .args(args)
        .output()
        .unwrap();
    assert!(!output.status.success());
    String::from_utf8(output.stderr).unwrap()
}

const PAIR: &str = "test_files/twin_10_ts_only.fa";
const STUB: &str = "tsaialign alignment is not implemented yet";

#[test]
fn cli_reports_stub_and_metric_errors() {
    assert!(error(PAIR, &[]).contains(STUB));
    assert!(
        error(PAIR, &["-c", "test_files/config/chainalign"])
            .contains("differs from tsaialign metric v1")
    );
}

#[test]
fn cli_accepts_ranges_in_all_shared_formats() {
    assert!(error(PAIR, &["--rq-ranges", "R1..5Q2..6"]).contains(STUB));
    assert!(error(PAIR, &["--reference-limit", "6", "--query-offset", "3"]).contains(STUB));
    assert!(error("test_files/twin_embedded.fa", &["--use-embedded-rq-ranges"]).contains(STUB));
}

#[test]
fn cli_checks_range_bounds_and_conflicting_forms() {
    assert!(error(PAIR, &["--rq-ranges", "Q1..11"]).contains("exceeds the sequences"));
    assert!(
        error(PAIR, &["--rq-ranges", "R1..4", "--reference-limit", "5"])
            .contains("already specifies the reference range")
    );
}

#[test]
fn cli_passes_fasta_names_and_uses_ungapped_coordinates() {
    let fasta = "tsalign/tests/data/tsaialign-gaps.fa";
    let args = ["--skip-characters=-.", "--rq-ranges", "R0..4Q0..2"];
    let result = error(fasta, &args);
    assert!(result.contains(STUB));
    assert!(result.contains(r#"reference "ref1 alpha", query "q2 beta""#));
    assert!(
        error(fasta, &["--skip-characters=-.", "--query-limit", "3"])
            .contains("reference length: 4, query length: 2")
    );
}
