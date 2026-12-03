use std::{path::Path, process::Command};

#[test]
fn cli_reports_stub_and_metric_errors() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let run = |config: Option<&Path>| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_tsalign"));
        command
            .args(["align", "--alignment-method", "tsaialign", "--pair-fasta"])
            .arg(root.join("test_files/twin_10_ts_only.fa"));
        if let Some(directory) = config {
            command.arg("--configuration-directory").arg(directory);
        }
        let output = command.output().unwrap();
        assert!(!output.status.success());
        String::from_utf8(output.stderr).unwrap()
    };
    assert!(run(None).contains("tsaialign alignment is not implemented yet"));
    assert!(
        run(Some(&root.join("test_files/config/chainalign")))
            .contains("differs from tsaialign metric v1")
    );
}
