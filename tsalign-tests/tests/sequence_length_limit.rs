//! The classic aligner stores its coordinates in 16 bits (issue #296), so it supports sequences of at most
//! 65535 characters (after removing the skip characters).
//! Longer sequences are rejected with an error and exit code 1 instead of a panic, also with a short range,
//! because the coordinates refer to the whole sequences.

use std::{
    fs,
    path::{Path, PathBuf},
};

use chain_common::{run_tsalign_output, scratch_path};

mod chain_common;

const MAX_LENGTH: usize = u16::MAX as usize;

/// A pseudo-random DNA sequence of the given length.
fn random_sequence(length: usize) -> String {
    let mut state = 0x2545_f491_4f6c_dd1du64;
    (0..length)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            ['A', 'C', 'G', 'T'][(state % 4) as usize]
        })
        .collect()
}

fn write_pair_fasta(name: &str, reference: &str, query: &str) -> PathBuf {
    let path = scratch_path(name);
    fs::write(&path, format!(">reference\n{reference}\n>query\n{query}\n")).unwrap();
    path
}

fn align(fasta: &Path, extra_args: &[&str]) -> std::process::Output {
    let mut args: Vec<String> = [
        "align",
        "-l",
        "warn",
        "--alignment-method",
        "a-star-template-switch",
        "-p",
    ]
    .iter()
    .map(ToString::to_string)
    .collect();
    args.push(fasta.display().to_string());
    args.extend(extra_args.iter().map(ToString::to_string));
    run_tsalign_output(&args)
}

#[test]
fn classic_aligner_accepts_sequences_of_max_length() {
    let sequence = random_sequence(MAX_LENGTH);
    // Skip characters do not count.
    let gapped = format!("-{sequence}N");
    let fasta = write_pair_fasta("max-length.fa", &gapped, &sequence);

    let output = align(&fasta, &["--skip-characters", "N-"]);
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "tsalign failed ({})\nstderr:\n{stderr}",
        output.status
    );
    assert!(
        stdout.contains(&format!("CIGAR: {MAX_LENGTH}=")),
        "unexpected alignment\nstdout:\n{stdout}"
    );
}

#[test]
fn classic_aligner_rejects_too_long_sequences() {
    let long = random_sequence(MAX_LENGTH + 1);
    let short = &long[..100];

    for (name, reference, query, sequence, extra_args) in [
        ("long-reference.fa", &long[..], short, "Reference", &[][..]),
        ("long-query.fa", short, &long[..], "Query", &[][..]),
        // The coordinates refer to the whole sequences, so a short range does not help.
        (
            "long-reference-range.fa",
            &long[..],
            short,
            "Reference",
            &["--rq-ranges", "R0..10Q0..10"][..],
        ),
    ] {
        let fasta = write_pair_fasta(name, reference, query);
        let output = align(&fasta, extra_args);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            !stderr.contains("panicked"),
            "{name}: tsalign panicked instead of reporting an error\nstderr:\n{stderr}"
        );
        assert_eq!(
            output.status.code(),
            Some(1),
            "{name}: unexpected exit status\nstderr:\n{stderr}"
        );
        let expected = format!(
            "{sequence} is too long for the classic aligner: it has 65536 characters, but at most 65535 are supported"
        );
        assert!(
            stderr.contains(&expected),
            "{name}: the error does not contain {expected:?}\nstderr:\n{stderr}"
        );
        assert!(
            stderr.contains("--alignment-method a-star-chain-ts"),
            "{name}: the error does not mention the chaining aligner\nstderr:\n{stderr}"
        );
    }
}
