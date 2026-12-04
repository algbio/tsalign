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

#[test]
fn cli_reports_unfinished_aialigner_before_reading_input_or_costs() {
    for fasta in ["test_files/twin_10_ts_only.fa", "missing-input.fa"] {
        let stderr = error(fasta, &["-c", "missing-metric-directory"]);
        assert!(
            stderr.contains("The aialigner is still under development."),
            "{stderr}"
        );
    }
}
