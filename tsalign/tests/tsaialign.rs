use std::{path::Path, process::Command};

fn run(fasta: &str, args: &[&str], success: bool) -> String {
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
    assert_eq!(
        output.status.success(),
        success,
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(if success {
        output.stdout
    } else {
        output.stderr
    })
    .unwrap()
}

fn error(fasta: &str, args: &[&str]) -> String {
    run(fasta, args, false)
}

fn aligned(fasta: &str, args: &[&str]) -> String {
    run(fasta, args, true)
}

const PAIR: &str = "test_files/twin_10_ts_only.fa";

#[test]
fn cli_aligns_and_reports_metric_errors() {
    assert!(aligned(PAIR, &[]).contains("CIGAR:"));
    assert!(
        error(PAIR, &["-c", "test_files/config/chainalign"])
            .contains("differs from tsaialign metric v1")
    );
}

#[test]
fn cli_accepts_ranges_in_all_shared_formats() {
    assert!(aligned(PAIR, &["--rq-ranges", "R1..5Q2..6"]).contains("CIGAR:"));
    assert!(aligned(PAIR, &["--reference-limit", "6", "--query-offset", "3"]).contains("CIGAR:"));
    assert!(
        aligned("test_files/twin_embedded.fa", &["--use-embedded-rq-ranges"]).contains("CIGAR:")
    );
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
fn cli_aligns_in_ungapped_coordinates() {
    let fasta = "tsalign/tests/data/tsaialign-gaps.fa";
    let args = ["--skip-characters=-.", "--rq-ranges", "R0..4Q0..2"];
    let result = aligned(fasta, &args);
    assert!(result.contains("CIGAR: 1=1X2D"));

    assert!(
        error(fasta, &["--skip-characters=-.", "--query-limit", "3"])
            .contains("reference length: 4, query length: 2")
    );
}
