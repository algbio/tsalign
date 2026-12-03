use generic_a_star::cost::U32Cost;
use num_traits::{Zero, bounds::UpperBounded};

use crate::alignment::AlignmentType;
use crate::alignment::coordinates::{
    AlignmentCoordinates, PrimaryAlignmentCoordinates, SpecificSecondaryAlignmentCoordinates,
};
use crate::alignment::ts_kind::TsKind;
use crate::gap_fill::max_match_run::gap_affine::GapAffineAligner;
use crate::panic_on_extend::PanicOnExtend;
use crate::{alignment::sequences::AlignmentSequences, costs::GapAffineCosts};

fn rc_fn(c: u8) -> u8 {
    match c {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        c => unimplemented!("Unsupported character {c}"),
    }
}

#[test]
fn start_end() {
    let seq1 = b"ACGT".to_vec();
    let seq2 = b"ACGTT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(0, 0);
    let end = AlignmentCoordinates::new_primary(4, 5);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    // The gap can be placed before or after the last T.
    let expected_alignments = [
        vec![(4, AlignmentType::Match), (1, AlignmentType::GapA)],
        vec![
            (3, AlignmentType::Match),
            (1, AlignmentType::GapA),
            (1, AlignmentType::Match),
        ],
    ];
    assert!(
        expected_alignments.contains(&alignment.alignment),
        "{:?}",
        alignment.alignment
    );
    assert_eq!(cost, U32Cost::from(3u8));
}

#[test]
fn partial_alignment() {
    let seq1 = b"ACCGT".to_vec();
    let seq2 = b"ACGGTT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(1, 1);
    let end = AlignmentCoordinates::new_primary(4, 4);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(
        alignment.alignment,
        vec![
            (1, AlignmentType::Match),
            (1, AlignmentType::Substitution),
            (1, AlignmentType::Match)
        ]
    );
    assert_eq!(cost, U32Cost::from(2u8));
}

#[test]
fn gap_directions() {
    let seq1 = b"ACGCCGTGTTCT".to_vec();
    let seq2 = b"ACGGTGTTAACT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(1, 1);
    let end = AlignmentCoordinates::new_primary(11, 11);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(
        alignment.alignment,
        vec![
            (2, AlignmentType::Match),
            (2, AlignmentType::GapB),
            (5, AlignmentType::Match),
            (2, AlignmentType::GapA),
            (1, AlignmentType::Match)
        ]
    );
    assert_eq!(cost, U32Cost::from(8u8));
}

#[test]
fn extremity_gaps() {
    let seq1 = b"ACGCCGTGTTCT".to_vec();
    let seq2 = b"ACGGTGTTAACT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(3, 3);
    let end = AlignmentCoordinates::new_primary(10, 10);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(
        alignment.alignment,
        vec![
            (2, AlignmentType::GapB),
            (5, AlignmentType::Match),
            (2, AlignmentType::GapA),
        ]
    );
    assert_eq!(cost, U32Cost::from(8u8));
}

#[test]
fn extremity_substitutions() {
    let seq1 = b"AGGGA".to_vec();
    let seq2 = b"TGGGT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(0, 0);
    let end = AlignmentCoordinates::new_primary(5, 5);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(
        alignment.alignment,
        vec![
            (1, AlignmentType::Substitution),
            (3, AlignmentType::Match),
            (1, AlignmentType::Substitution),
        ]
    );
    assert_eq!(cost, U32Cost::from(4u8));
}

#[test]
fn substitutions_as_gaps() {
    let seq1 = b"AAAAAAAAAAAAAAAAAAAA".to_vec();
    let seq2 = b"TTTTTTTTTTTTTTTTTTTT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(3u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(0, 0);
    let end = AlignmentCoordinates::new_primary(20, 20);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert!(
        alignment.alignment == vec![(20, AlignmentType::GapA), (20, AlignmentType::GapB),]
            || alignment.alignment == vec![(20, AlignmentType::GapB), (20, AlignmentType::GapA),]
    );
    assert_eq!(cost, U32Cost::from(44u8));
}

#[test]
fn max_match_run_0() {
    let seq1 = b"AAAAAAAAAA".to_vec();
    let seq2 = b"AACAACCAAA".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(1, 1);
    let end = AlignmentCoordinates::new_primary(9, 9);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 0, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert!(
        alignment.alignment == vec![(8, AlignmentType::GapA), (8, AlignmentType::GapB),]
            || alignment.alignment == vec![(8, AlignmentType::GapB), (8, AlignmentType::GapA),],
        "{alignment}",
    );
    assert_eq!(cost, U32Cost::from(20u8));
}

#[test]
fn max_match_run_1() {
    let seq1 = b"AAAAAAAAAA".to_vec();
    let seq2 = b"AACAACCAAA".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(1, 1);
    let end = AlignmentCoordinates::new_primary(9, 9);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 1, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    // The last match and gap can be swapped.
    let prefix = [
        (1, AlignmentType::Match),
        (1, AlignmentType::Substitution),
        (1, AlignmentType::Match),
        (1, AlignmentType::GapB),
        (1, AlignmentType::Match),
        (2, AlignmentType::Substitution),
    ];
    let expected_alignments = [
        [(1, AlignmentType::Match), (1, AlignmentType::GapA)],
        [(1, AlignmentType::GapA), (1, AlignmentType::Match)],
    ]
    .map(|suffix| prefix.iter().chain(&suffix).copied().collect::<Vec<_>>());
    assert!(
        expected_alignments.contains(&alignment.alignment),
        "{:?}",
        alignment.alignment
    );
    assert_eq!(cost, U32Cost::from(12u8));
}

#[test]
fn max_match_run_2() {
    let seq1 = b"AAAAAAAAAA".to_vec();
    let seq2 = b"AACAACCAAA".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(1, 1);
    let end = AlignmentCoordinates::new_primary(9, 9);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 2, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(
        alignment.alignment,
        vec![
            (1, AlignmentType::Match),
            (1, AlignmentType::Substitution),
            (2, AlignmentType::Match),
            (2, AlignmentType::Substitution),
            (2, AlignmentType::Match),
        ]
    );
    assert_eq!(cost, U32Cost::from(6u8));
}

#[test]
fn secondary_12() {
    let seq1 = b"GAAAAAAATG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_secondary(9, 1, TsKind::TS12);
    let end = AlignmentCoordinates::new_secondary(1, 9, TsKind::TS12);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(start, end, &mut PanicOnExtend, &mut Vec::new());

    assert_eq!(
        alignment.alignment,
        vec![(1, AlignmentType::Substitution), (7, AlignmentType::Match)]
    );
    assert_eq!(cost, U32Cost::from(2u8));
}

#[test]
fn secondary_21() {
    let seq1 = b"GAAAAAAATG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_secondary(9, 1, TsKind::TS21);
    let end = AlignmentCoordinates::new_secondary(1, 9, TsKind::TS21);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(start, end, &mut PanicOnExtend, &mut Vec::new());

    assert_eq!(
        alignment.alignment,
        vec![(7, AlignmentType::Match), (1, AlignmentType::Substitution)]
    );
    assert_eq!(cost, U32Cost::from(2u8));
}

#[test]
fn start_end_direct() {
    let seq1 = b"GAAAAAAATG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(5, 5),
        PrimaryAlignmentCoordinates::new(5, 5),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 4, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(
        sequences.primary_start(),
        sequences.primary_end(),
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert_eq!(alignment.alignment, vec![]);
    assert_eq!(cost, 0u8.into());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 4, 0)
        .without_enforced_non_match_next_to_anchors();
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        sequences.primary_start(),
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == sequences.primary_start() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert_eq!(min_cost, 0u8.into());
}

#[test]
fn start_anchor_direct() {
    let seq1 = b"GAAAAAAATG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(5, 5),
        PrimaryAlignmentCoordinates::new(6, 6),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 4, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(
        sequences.primary_start(),
        sequences.primary_start(),
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert_eq!(alignment.alignment, vec![]);
    assert_eq!(cost, 0u8.into());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 4, 0)
        .without_enforced_non_match_next_to_anchors();
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        sequences.primary_start(),
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == sequences.primary_start() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert_eq!(min_cost, 0u8.into());
}

#[test]
fn anchor_end_direct() {
    let seq1 = b"GAAAAAAATG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(5, 5),
        PrimaryAlignmentCoordinates::new(6, 6),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 4, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(
        sequences.primary_end(),
        sequences.primary_end(),
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert_eq!(alignment.alignment, vec![]);
    assert_eq!(cost, 0u8.into());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 4, 0)
        .without_enforced_non_match_next_to_anchors();
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        sequences.primary_end(),
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == sequences.primary_end() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert_eq!(min_cost, 0u8.into());
}

#[test]
fn start_end_indirect_lt_k() {
    let seq1 = b"ATTTTTTTTA".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 8, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(
        sequences.primary_start(),
        sequences.primary_end(),
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert_eq!(alignment.alignment, vec![(8, AlignmentType::Match)]);
    assert_eq!(cost, 0u8.into());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 8, 0)
        .without_enforced_non_match_next_to_anchors();
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        sequences.primary_start(),
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == sequences.primary_end() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert_eq!(min_cost, 0u8.into());
}

#[test]
fn start_end_indirect_geq_k() {
    let seq1 = b"ATTTTTTTTA".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 7, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, _alignment) = aligner.align(
        sequences.primary_start(),
        sequences.primary_end(),
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert!(!cost.is_zero());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 7, 0)
        .without_enforced_non_match_next_to_anchors();
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        sequences.primary_start(),
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == sequences.primary_end() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert!(!min_cost.is_zero());
}

#[test]
fn start_anchor_indirect() {
    let seq1 = b"ATTTTTTTTA".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let end = PrimaryAlignmentCoordinates::new(2, 2);

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, _alignment) = aligner.align(
        sequences.primary_start(),
        end,
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert!(!cost.is_zero());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        sequences.primary_start(),
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(
            |(target, cost)| {
                if target == end { Some(cost) } else { None }
            },
        )
        .min()
        .unwrap();
    assert!(!min_cost.is_zero());
}

#[test]
fn anchor_end_indirect() {
    let seq1 = b"ATTTTTTTTA".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let start = PrimaryAlignmentCoordinates::new(8, 8);

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, _alignment) = aligner.align(
        start,
        sequences.primary_end(),
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert!(!cost.is_zero());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        start,
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == sequences.primary_end() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert!(!min_cost.is_zero());
}

#[test]
fn anchor_anchor_direct_primary() {
    let seq1 = b"ATTTTTTTTA".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let start = PrimaryAlignmentCoordinates::new(5, 5);
    let end = PrimaryAlignmentCoordinates::new(5, 5);

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(alignment.alignment, vec![]);
    assert_eq!(cost, U32Cost::max_value());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        start,
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(
            |(target, cost)| {
                if target == end { Some(cost) } else { None }
            },
        )
        .min()
        .unwrap_or_else(U32Cost::max_value);
    assert_eq!(min_cost, U32Cost::max_value());
}

#[test]
fn anchor_anchor_indirect_primary() {
    let seq1 = b"ATTTTTTTTA".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let start = PrimaryAlignmentCoordinates::new(5, 5);
    let end = PrimaryAlignmentCoordinates::new(6, 6);

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, _alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert!(!cost.is_zero());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        start,
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(
            |(target, cost)| {
                if target == end { Some(cost) } else { None }
            },
        )
        .min()
        .unwrap();
    assert!(!min_cost.is_zero());
}

#[test]
fn anchor_anchor_direct_secondary() {
    let seq1 = b"GAAAAAAAAG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let start = SpecificSecondaryAlignmentCoordinates::new(5, 5, TsKind::TS12);
    let end = SpecificSecondaryAlignmentCoordinates::new(5, 5, TsKind::TS12);

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, alignment) = aligner.align(start, end, &mut PanicOnExtend, &mut Vec::new());

    assert_eq!(alignment.alignment, vec![]);
    assert_eq!(cost, U32Cost::max_value());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let mut additional_secondary_targets = Vec::new();
    aligner.align_until_cost_limit(
        start,
        U32Cost::max_value(),
        &mut PanicOnExtend,
        &mut additional_secondary_targets,
    );

    let min_cost = additional_secondary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == end.into() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap_or_else(U32Cost::max_value);
    assert_eq!(min_cost, U32Cost::max_value());
}

#[test]
fn anchor_anchor_indirect_secondary() {
    let seq1 = b"GAAAAAAAAG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let start = SpecificSecondaryAlignmentCoordinates::new(6, 4, TsKind::TS12);
    let end = SpecificSecondaryAlignmentCoordinates::new(5, 5, TsKind::TS12);

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let (cost, _alignment) = aligner.align(start, end, &mut PanicOnExtend, &mut Vec::new());

    assert!(!cost.is_zero());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, u32::MAX, 0)
        .without_enforced_non_match_next_to_anchors();
    let mut additional_secondary_targets = Vec::new();
    aligner.align_until_cost_limit(
        start,
        U32Cost::max_value(),
        &mut PanicOnExtend,
        &mut additional_secondary_targets,
    );

    let min_cost = additional_secondary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == end.into() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert!(!min_cost.is_zero());
}

/// With exact anchors, alignments must start with a non-match if they start at an anchor
/// and end with a non-match if they end at an anchor.
/// The start and end of the alignment are no anchors.
#[test]
fn enforce_non_match_next_to_anchors() {
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let is_non_match = |alignment_type: &AlignmentType| {
        matches!(
            alignment_type,
            AlignmentType::Substitution | AlignmentType::GapA | AlignmentType::GapB
        )
    };

    for (seq1, seq2) in [
        (b"ACCGTA".to_vec(), b"ACGGTA".to_vec()),
        (b"AAAAAA".to_vec(), b"AAAAA".to_vec()),
        (b"ACGTAC".to_vec(), b"TACGTA".to_vec()),
    ] {
        let sequences = AlignmentSequences::new_complete(seq1.clone(), seq2.clone());
        let primary_start = AlignmentCoordinates::from(sequences.primary_start());
        let primary_end = AlignmentCoordinates::from(sequences.primary_end());

        for start_a in 0..=seq1.len() {
            for start_b in 0..=seq2.len() {
                for end_a in start_a..=seq1.len() {
                    for end_b in start_b..=seq2.len() {
                        let start = AlignmentCoordinates::new_primary(start_a, start_b);
                        let end = AlignmentCoordinates::new_primary(end_a, end_b);
                        if start == end {
                            continue;
                        }

                        let mut enforced =
                            GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 2, 0);
                        let mut unenforced =
                            GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 2, 0)
                                .without_enforced_non_match_next_to_anchors();
                        let (cost, alignment) =
                            enforced.align(start, end, &mut Vec::new(), &mut PanicOnExtend);
                        let (unenforced_cost, _) =
                            unenforced.align(start, end, &mut Vec::new(), &mut PanicOnExtend);
                        let context = format!(
                            "{} vs {} from {start} to {end}: {alignment:?}",
                            String::from_utf8_lossy(&seq1),
                            String::from_utf8_lossy(&seq2)
                        );

                        assert!(cost >= unenforced_cost, "{context}");
                        if start == primary_start && end == primary_end {
                            assert_eq!(cost, unenforced_cost, "{context}");
                        }
                        if cost == U32Cost::max_value() {
                            continue;
                        }

                        let first = alignment.alignment.first().unwrap().1;
                        let last = alignment.alignment.last().unwrap().1;
                        if start != primary_start {
                            assert!(is_non_match(&first), "{context}");
                        }
                        if end != primary_end {
                            assert!(is_non_match(&last), "{context}");
                        }
                    }
                }
            }
        }
    }
}

/// The additional targets that [`GapAffineAligner`] should report, computed from the minimum costs of a search
/// without domination by applying the filters of [`GapAffineAligner::fill_additional_targets`].
fn expected_additional_targets(
    aligner: &GapAffineAligner<'_, '_, '_, U32Cost>,
    context: &super::algo::Context<'_, '_, '_, U32Cost>,
    reference: &std::collections::HashMap<
        crate::gap_fill::max_match_run::alignment_search::reference::State<super::algo::Identifier>,
        super::algo::Node<U32Cost>,
    >,
    start: AlignmentCoordinates,
    cost_limit: U32Cost,
) -> std::collections::HashMap<(PrimaryAlignmentCoordinates, U32Cost), usize> {
    use crate::gap_fill::max_match_run::alignment_search::reference::{
        min_costs_matching, multiset,
    };

    let min_costs = min_costs_matching(reference.values(), |node| {
        context.fulfils_end_condition(node)
    });
    multiset(min_costs.iter().filter_map(|(identifier, &cost)| {
        let coordinates = identifier.coordinates;
        if cost > cost_limit
            || (start == coordinates && !aligner.allow_direct_chaining(start, coordinates))
            || (start != coordinates
                && !identifier.has_non_match
                && !aligner.allow_all_matches(start, coordinates))
        {
            return None;
        }
        let pair_identifier = super::algo::Identifier {
            has_non_match: !identifier.has_non_match,
            ..*identifier
        };
        if min_costs.get(&pair_identifier).is_some_and(|&pair_cost| {
            pair_cost < cost || (pair_cost == cost && !identifier.has_non_match)
        }) {
            return None;
        }
        Some((coordinates.into_primary().unwrap(), cost))
    }))
}

/// The aligner finds the same costs as a search without domination, and returns valid optimal alignments,
/// for random sequences, random costs (including zero costs), random maximum match runs and enforcement offsets.
#[test]
fn costs_match_search_without_domination() {
    use crate::gap_fill::max_match_run::alignment_search::{
        AlignmentContext,
        reference::{check_alignment, multiset, reference_min_nodes},
    };
    use crate::gap_fill::windowed_min_mutations::pareto_search::reference::{
        Rng, random_sequences,
    };
    use generic_a_star::cost::AStarCost;
    use multicriteria_dijkstra::MulticriteriaDijkstraContext;

    use super::algo::Context;

    let mut rng = Rng(0x0224_3a3f);
    for case in 0..1500 {
        let sequences = random_sequences(&mut rng, case, 12);
        let costs = if case % 3 == 0 {
            GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8))
        } else {
            GapAffineCosts::new(
                U32Cost::from_primitive(rng.below(5) as u32),
                U32Cost::from_primitive(rng.below(5) as u32),
                U32Cost::from_primitive(rng.below(5) as u32),
            )
        };
        let max_match_run = rng.below(5) as u32;
        let enforcement_offset = if rng.below(2) == 0 {
            0
        } else {
            1 + rng.below(4) as u8
        };
        let full_end = sequences.primary_end();
        let start = PrimaryAlignmentCoordinates::new(
            rng.below(full_end.a() as u64 + 1) as usize,
            rng.below(full_end.b() as u64 + 1) as usize,
        );
        let end = PrimaryAlignmentCoordinates::new(
            start.a() + rng.below((full_end.a() - start.a()) as u64 + 1) as usize,
            start.b() + rng.below((full_end.b() - start.b()) as u64 + 1) as usize,
        );
        let (start, end) = (
            AlignmentCoordinates::from(start),
            AlignmentCoordinates::from(end),
        );
        let mut aligner = GapAffineAligner::new(
            &sequences,
            &costs,
            &rc_fn,
            max_match_run,
            enforcement_offset,
        );
        if rng.below(4) == 0 {
            aligner = aligner.without_enforced_non_match_next_to_anchors();
        }

        // Align from start to end.
        let context = Context::new(
            &costs,
            &sequences,
            &rc_fn,
            start,
            end,
            aligner.allow_direct_chaining(start, end),
            aligner.allow_all_matches(start, end),
            max_match_run,
            enforcement_offset,
            aligner.enforce_non_match_next_to_anchors(),
        );
        let reference = reference_min_nodes(&context);
        let expected_cost = reference
            .values()
            .filter(|node| context.is_target(node))
            .map(|node| node.cost.cost)
            .min();
        let context_ref = &context;
        assert_eq!(
            expected_cost,
            context
                .target_identifiers()
                .flat_map(|identifier| reference
                    .values()
                    .filter(move |node| node.identifier == identifier
                        && context_ref.fulfils_end_condition(node)))
                .map(|node| node.cost.cost)
                .min()
        );
        let mut additional_targets = Vec::new();
        let (cost, alignment) =
            aligner.align(start, end, &mut additional_targets, &mut PanicOnExtend);
        if let Some(expected_cost) = expected_cost {
            assert_eq!(cost, expected_cost, "case {case}");
            check_alignment(&context, &alignment.alignment, expected_cost);
            assert_eq!(
                multiset(additional_targets),
                expected_additional_targets(&aligner, &context, &reference, start, expected_cost),
                "case {case}"
            );
        } else {
            assert_eq!(cost, U32Cost::max_value(), "case {case}");
            assert!(alignment.alignment.is_empty());
        }

        // Align from start until a cost limit, reusing the aligner.
        let context = Context::new(
            &costs,
            &sequences,
            &rc_fn,
            start,
            full_end.into(),
            true,
            true,
            max_match_run,
            enforcement_offset,
            aligner.enforce_non_match_next_to_anchors(),
        );
        let reference = reference_min_nodes(&context);
        let cost_limit = U32Cost::from_primitive(rng.below(12) as u32);
        let mut additional_targets = Vec::new();
        aligner.align_until_cost_limit(
            start,
            cost_limit,
            &mut additional_targets,
            &mut PanicOnExtend,
        );
        assert_eq!(
            multiset(additional_targets),
            expected_additional_targets(&aligner, &context, &reference, start, cost_limit),
            "case {case}"
        );
    }
}
