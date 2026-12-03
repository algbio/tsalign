//! The aligner API rejects invalid inputs with an error instead of panicking or silently ignoring them (issue #249).

use compact_genome::{
    implementation::{alphabets::dna_alphabet::DnaAlphabet, vec_sequence::VectorGenome},
    interface::sequence::OwnedGenomeSequence,
};

use crate::{
    alignment_geometry::{AlignmentCoordinates, InvalidAlignmentRange},
    error::{AlignerError, SequenceRole},
};

use super::*;

fn align(
    aligner: &Aligner<DnaAlphabet>,
    reference: &[u8],
    query: &[u8],
    range: Option<AlignmentRange>,
    gap_characters: &[u8],
) -> Result<AlignmentResult<U64Cost>, AlignerError> {
    aligner.align(
        "reference",
        reference,
        "query",
        query,
        range,
        gap_characters,
        None,
        None,
        true,
        TSMUncertaintyRangeExtensionMode::None,
    )
}

#[test]
fn accepts_valid_input() {
    let aligner = Aligner::<DnaAlphabet>::default();
    let result = align(&aligner, b"ACGTACGT", b"ACGACGT", None, &[]).unwrap();
    assert!(matches!(result, AlignmentResult::WithTarget { .. }));

    // A range that covers the complete sequences, and an empty range at the end, are valid.
    align(
        &aligner,
        b"ACGT-ACGT",
        b"ACGACGT",
        Some(AlignmentRange::new_complete(8, 7)),
        b"-",
    )
    .unwrap();
    align(
        &aligner,
        b"ACGTACGT",
        b"ACGACGT",
        Some(AlignmentRange::new(8, 7, 8, 7)),
        &[],
    )
    .unwrap();
}

#[test]
fn rejects_non_alphabet_characters() {
    let aligner = Aligner::<DnaAlphabet>::default();

    let error = align(&aligner, b"ACGNACGT", b"ACGACGT", None, &[]).unwrap_err();
    assert!(
        matches!(
            error,
            AlignerError::NonAlphabetCharacter {
                sequence: SequenceRole::Reference,
                ..
            }
        ),
        "{error:?}"
    );
    assert!(
        error
            .to_string()
            .starts_with("Reference contains non-alphabet character")
    );

    let error = align(&aligner, b"ACGTACGT", b"ACG-ACGT", None, &[]).unwrap_err();
    assert!(
        matches!(
            error,
            AlignerError::NonAlphabetCharacter {
                sequence: SequenceRole::Query,
                ..
            }
        ),
        "{error:?}"
    );
    assert!(
        error
            .to_string()
            .starts_with("Query contains non-alphabet character")
    );

    // Gap characters are removed before checking the alphabet.
    align(&aligner, b"ACGTACGT", b"ACG-ACGT", None, b"-").unwrap();
}

#[test]
fn rejects_range_outside_of_sequences() {
    let aligner = Aligner::<DnaAlphabet>::default();

    for range in [
        AlignmentRange::new(0, 0, 9, 7),
        AlignmentRange::new(0, 0, 8, 8),
        AlignmentRange::new(9, 0, 9, 7),
        AlignmentRange::new(0, 100, 8, 200),
    ] {
        let error = align(&aligner, b"ACGTACGT", b"ACGACGT", Some(range.clone()), &[]).unwrap_err();
        assert!(
            matches!(
                error,
                AlignerError::InvalidRange(InvalidAlignmentRange::OutOfBounds { .. })
            ),
            "{range}: {error:?}"
        );
    }

    // The range refers to the sequences without gap characters.
    let error = align(
        &aligner,
        b"ACGT-ACGT",
        b"ACGACGT",
        Some(AlignmentRange::new_complete(9, 7)),
        b"-",
    )
    .unwrap_err();
    assert!(
        matches!(
            error,
            AlignerError::InvalidRange(InvalidAlignmentRange::OutOfBounds { .. })
        ),
        "{error:?}"
    );
}

#[test]
fn rejects_range_with_offset_after_limit() {
    let aligner = Aligner::<DnaAlphabet>::default();

    for range in [
        AlignmentRange::new(5, 0, 4, 7),
        AlignmentRange::new(0, 5, 8, 4),
    ] {
        let error = align(&aligner, b"ACGTACGT", b"ACGACGT", Some(range.clone()), &[]).unwrap_err();
        assert!(
            matches!(
                error,
                AlignerError::InvalidRange(InvalidAlignmentRange::OffsetAfterLimit { .. })
            ),
            "{range}: {error:?}"
        );
    }
}

/// The aligner does not support TSMs that start or end outside of the alignment range yet.
/// It used to panic in this case.
#[test]
fn rejects_unsupported_ts_14_out_of_range() {
    let mut aligner = Aligner::<DnaAlphabet>::default();
    aligner.set_ts_14_out_of_range_strategy(Ts14OutOfRangeStrategy::Allow);

    assert_eq!(
        aligner.validate_settings(),
        Err(AlignerError::Ts14OutOfRangeNotSupported)
    );
    for range in [
        AlignmentRange::new(2, 2, 6, 5),
        // An invalid range is reported as well, but the unsupported setting first.
        AlignmentRange::new(10, 0, 12, 7),
    ] {
        let error = align(&aligner, b"ACGTACGT", b"ACGACGT", Some(range), &[]).unwrap_err();
        assert_eq!(error, AlignerError::Ts14OutOfRangeNotSupported);
    }
}

/// Computing the additional TSM starts and ends used to panic for ranges outside of the sequences.
#[test]
fn additional_tsm_starts_and_ends_reject_invalid_ranges() {
    use crate::aligner::ts_14_out_of_range::AdditionalExplicitTSMStartsAndEndsError;

    for range in [
        AlignmentRange::new(10, 0, 12, 7),
        AlignmentRange::new(0, 8, 8, 9),
        AlignmentRange::new(0, 0, 9, 7),
    ] {
        let error =
            AdditionalExplicitTSMStartsAndEnds::new("AC-GTACGT", "ACGACGT", &range, &['-'], false)
                .err()
                .unwrap();
        assert!(
            matches!(
                error,
                AdditionalExplicitTSMStartsAndEndsError::InvalidRange(
                    InvalidAlignmentRange::OutOfBounds { .. }
                )
            ),
            "{range}: {error:?}"
        );
    }

    // An empty range at the end is valid.
    AdditionalExplicitTSMStartsAndEnds::new(
        "AC-GTACGT",
        "ACGACGT",
        &AlignmentRange::new(8, 7, 8, 7),
        &['-'],
        false,
    )
    .unwrap();

    let error = AdditionalExplicitTSMStartsAndEnds::new(
        "AC|GTA|CGT",
        "ACG|ACGT",
        &AlignmentRange::new(2, 3, 5, 7),
        &[],
        true,
    )
    .err()
    .unwrap();
    assert_eq!(
        error,
        AdditionalExplicitTSMStartsAndEndsError::MissingEmbeddedRangeDelimiter(SequenceRole::Query)
    );
}

#[test]
fn align_sequences_rejects_invalid_range() {
    let aligner = Aligner::<DnaAlphabet>::default();
    let reference = VectorGenome::<DnaAlphabet>::from_slice_u8(b"ACGTACGT").unwrap();
    let query = VectorGenome::<DnaAlphabet>::from_slice_u8(b"ACGACGT").unwrap();

    let error = aligner
        .align_sequences(
            "reference",
            reference.as_genome_subsequence(),
            "query",
            query.as_genome_subsequence(),
            AlignmentRange::new(0, 0, 8, 8),
            AdditionalExplicitTSMStartsAndEnds::default(),
            None,
            None,
            true,
            TSMUncertaintyRangeExtensionMode::None,
        )
        .unwrap_err();
    assert!(
        matches!(
            error,
            AlignerError::InvalidRange(InvalidAlignmentRange::OutOfBounds { .. })
        ),
        "{error:?}"
    );
}

/// Additional TSM starts and ends are only used if TSMs may start and end outside of the range.
#[test]
fn align_sequences_rejects_ignored_additional_tsm_starts_and_ends() {
    let aligner = Aligner::<DnaAlphabet>::default();
    let reference = VectorGenome::<DnaAlphabet>::from_slice_u8(b"ACGTACGT").unwrap();
    let query = VectorGenome::<DnaAlphabet>::from_slice_u8(b"ACGACGT").unwrap();
    let additional_tsm_starts_and_ends = || AdditionalExplicitTSMStartsAndEnds {
        explicit_tsm_starts: vec![AlignmentCoordinates::new(1, 1)],
        explicit_tsm_ends: Vec::new(),
    };
    let align_sequences = |aligner: &Aligner<DnaAlphabet>| {
        aligner.align_sequences(
            "reference",
            reference.as_genome_subsequence(),
            "query",
            query.as_genome_subsequence(),
            AlignmentRange::new(2, 2, 6, 5),
            additional_tsm_starts_and_ends(),
            None,
            None,
            true,
            TSMUncertaintyRangeExtensionMode::None,
        )
    };

    let error = align_sequences(&aligner).unwrap_err();
    assert_eq!(
        error,
        AlignerError::IgnoredAdditionalExplicitTSMStartsAndEnds
    );
}

/// A pseudo-random reference of the given length and a query with every 20th character substituted.
fn arena_test_sequences(length: usize) -> (Vec<u8>, Vec<u8>) {
    let mut state = 0x2545_f491_4f6c_dd1du64;
    let reference: Vec<u8> = (0..length)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state % 4) as usize]
        })
        .collect();
    let query = reference
        .iter()
        .enumerate()
        .map(|(index, &character)| {
            if index % 20 == 10 {
                match character {
                    b'A' => b'C',
                    b'C' => b'G',
                    b'G' => b'T',
                    _ => b'A',
                }
            } else {
                character
            }
        })
        .collect();
    (reference, query)
}

/// If the search needs more nodes at the same time than the arena index type allows,
/// then the aligner returns an error instead of panicking.
/// The same alignment succeeds with the default index type `u32`, and gives the same result with `u64`.
#[test]
fn full_arena_is_an_error() {
    // The search for these sequences needs more than 65535 nodes at the same time (but not for 50 characters).
    let (reference, query) = arena_test_sequences(70);
    let align_with = |arena_index| {
        let mut aligner = Aligner::<DnaAlphabet>::default();
        aligner.set_arena_index(arena_index);
        align(&aligner, &reference, &query, None, &[])
    };

    let error = align_with(ArenaIndexType::U16).unwrap_err();
    assert_eq!(
        error,
        AlignerError::Search(generic_a_star::AStarError::ArenaFull(
            generic_a_star::arena::ArenaFullError {
                capacity: 65_535,
                index_type: "u16"
            }
        ))
    );
    assert_eq!(
        error.to_string(),
        "the A* node arena is full: it can hold at most 65535 nodes with u16 node indices"
    );

    let default = align(
        &Aligner::<DnaAlphabet>::default(),
        &reference,
        &query,
        None,
        &[],
    )
    .unwrap();
    let u32 = align_with(ArenaIndexType::U32).unwrap();
    let u64 = align_with(ArenaIndexType::U64).unwrap();
    assert_eq!(default.cigar(), u32.cigar());
    assert_eq!(default.cigar(), u64.cigar());
    assert_eq!(default.statistics().cost, u64.statistics().cost);
    assert_eq!(
        default.statistics().opened_nodes,
        u64.statistics().opened_nodes
    );
}

/// A pseudo-random DNA sequence of the given length.
fn random_sequence(length: usize, seed: u64) -> Vec<u8> {
    let mut state = seed;
    (0..length)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state % 4) as usize]
        })
        .collect()
}

/// The classic aligner stores its coordinates as [`Coordinate`](crate::aligner::coordinates::Coordinate)s,
/// so sequences of [`MAX_SEQUENCE_LENGTH`](crate::aligner::coordinates::MAX_SEQUENCE_LENGTH) characters work (issue #296).
#[test]
fn accepts_sequences_of_max_length() {
    use crate::aligner::coordinates::MAX_SEQUENCE_LENGTH;
    assert_eq!(MAX_SEQUENCE_LENGTH, usize::from(u16::MAX));

    let aligner = Aligner::<DnaAlphabet>::default();
    let sequence = random_sequence(MAX_SEQUENCE_LENGTH, 0x2545_f491_4f6c_dd1d);

    let result = align(&aligner, &sequence, &sequence, None, &[]).unwrap();
    let AlignmentResult::WithTarget { statistics, .. } = &result else {
        panic!("no alignment: {result:?}");
    };
    assert_eq!(statistics.cost, 0.0);
    assert_eq!(result.cigar(), format!("{MAX_SEQUENCE_LENGTH}="));

    // Gap characters do not count.
    let mut gapped = sequence.clone();
    gapped.insert(100, b'-');
    gapped.push(b'-');
    let result = align(&aligner, &gapped, &sequence, None, b"-").unwrap();
    assert_eq!(result.cigar(), format!("{MAX_SEQUENCE_LENGTH}="));
}

/// A sequence longer than [`MAX_SEQUENCE_LENGTH`](crate::aligner::coordinates::MAX_SEQUENCE_LENGTH)
/// is rejected with an error instead of a panic, even if the range is short (issue #296).
#[test]
fn rejects_too_long_sequences() {
    use crate::aligner::coordinates::MAX_SEQUENCE_LENGTH;

    let aligner = Aligner::<DnaAlphabet>::default();
    let long = random_sequence(MAX_SEQUENCE_LENGTH + 1, 0x2545_f491_4f6c_dd1d);
    let short = &long[..100];

    for (reference, query, range, sequence) in [
        (&long[..], short, None, SequenceRole::Reference),
        (short, &long[..], None, SequenceRole::Query),
        (&long[..], &long[..], None, SequenceRole::Reference),
        // The coordinates refer to the whole sequences, so a short range does not help.
        (
            &long[..],
            short,
            Some(AlignmentRange::new(0, 0, 10, 10)),
            SequenceRole::Reference,
        ),
        (
            short,
            &long[..],
            Some(AlignmentRange::new(0, 0, 10, 10)),
            SequenceRole::Query,
        ),
    ] {
        let error = align(&aligner, reference, query, range, &[]).unwrap_err();
        assert_eq!(
            error,
            AlignerError::SequenceTooLong {
                sequence,
                length: MAX_SEQUENCE_LENGTH + 1,
                max_length: MAX_SEQUENCE_LENGTH,
            }
        );
        assert_eq!(
            error.to_string(),
            format!(
                "{} is too long for the classic aligner: it has 65536 characters, but at most 65535 are supported",
                sequence.capitalised()
            )
        );
    }

    // The lower-level API checks the lengths as well.
    let reference = VectorGenome::<DnaAlphabet>::from_slice_u8(&long).unwrap();
    let query = VectorGenome::<DnaAlphabet>::from_slice_u8(short).unwrap();
    let error = aligner
        .align_sequences(
            "reference",
            reference.as_genome_subsequence(),
            "query",
            query.as_genome_subsequence(),
            AlignmentRange::new(0, 0, 10, 10),
            AdditionalExplicitTSMStartsAndEnds::default(),
            None,
            None,
            true,
            TSMUncertaintyRangeExtensionMode::None,
        )
        .unwrap_err();
    assert!(
        matches!(
            error,
            AlignerError::SequenceTooLong {
                sequence: SequenceRole::Reference,
                ..
            }
        ),
        "{error:?}"
    );
}

/// A template switch at the end of sequences of maximum length, where the coordinates in the nodes are close to
/// [`Coordinate::MAX`](crate::aligner::coordinates::Coordinate).
/// The same alignment is found on a short suffix of the sequences, with the range shifted accordingly.
#[test]
fn template_switch_at_the_end_of_max_length_sequences() {
    use crate::aligner::coordinates::MAX_SEQUENCE_LENGTH;

    let reference = random_sequence(MAX_SEQUENCE_LENGTH, 0x9e37_79b9_7f4a_7c15);
    // Replace a part close to the end of the query by its reverse complement.
    let mut query = reference.clone();
    let inversion = MAX_SEQUENCE_LENGTH - 40..MAX_SEQUENCE_LENGTH - 10;
    let reverse_complement: Vec<u8> = reference[inversion.clone()]
        .iter()
        .rev()
        .map(|c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => unreachable!(),
        })
        .collect();
    query.splice(inversion, reverse_complement);

    let aligner = Aligner::<DnaAlphabet>::default();
    let align_suffix = |offset: usize| {
        aligner
            .align(
                "reference",
                &reference[offset..],
                "query",
                &query[offset..],
                Some(AlignmentRange::new(
                    MAX_SEQUENCE_LENGTH - 100 - offset,
                    MAX_SEQUENCE_LENGTH - 100 - offset,
                    MAX_SEQUENCE_LENGTH - offset,
                    MAX_SEQUENCE_LENGTH - offset,
                )),
                &[],
                None,
                None,
                false,
                TSMUncertaintyRangeExtensionMode::EqualCostIgnoreGeometry,
            )
            .unwrap()
    };

    let full = align_suffix(0);
    let suffix = align_suffix(MAX_SEQUENCE_LENGTH - 1000);
    let (
        AlignmentResult::WithTarget {
            alignment: full_alignment,
            statistics: full_statistics,
        },
        AlignmentResult::WithTarget {
            alignment: suffix_alignment,
            statistics: suffix_statistics,
        },
    ) = (&full, &suffix)
    else {
        panic!("no alignment: {full:?} {suffix:?}");
    };

    assert_eq!(full_statistics.template_switch_amount, 1.0, "{full:?}");
    assert_eq!(full_statistics.cost, suffix_statistics.cost);
    assert_eq!(full.cigar(), suffix.cigar());
    assert_eq!(full_alignment, suffix_alignment);
}
