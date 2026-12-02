use std::collections::HashMap;

use generic_a_star::cost::U32Cost;

use crate::{
    alignment::{
        AlignmentType,
        coordinates::{PrimaryAlignmentCoordinates, SpecificSecondaryAlignmentCoordinates},
        sequences::AlignmentSequences,
        ts_kind::TsKind,
    },
    costs::{AlignmentCosts, GapAffineCosts, TsLimits},
    gap_fill::windowed_min_mutations::ts_12_jump::Ts12JumpAligner,
};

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
    let seq1 = b"AAGG".to_vec();
    let seq2 = b"ACGTT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table = AlignmentCosts {
        primary_costs: GapAffineCosts::new(
            U32Cost::from(2u8),
            U32Cost::from(3u8),
            U32Cost::from(1u8),
        ),
        secondary_costs: GapAffineCosts::new(
            U32Cost::from(4u8),
            U32Cost::from(6u8),
            U32Cost::from(2u8),
        ),
        ts_base_cost: U32Cost::from(2u8).into(),
        ts_limits: TsLimits {
            inter_jump_12: -100..100,
            intra_jump_12: -100..100,
            jump_34: -100..100,
            length_23: 0..100,
            ancestor_gap: -100..100,
        },
    };

    let start = PrimaryAlignmentCoordinates::new(0, 0);
    let end = SpecificSecondaryAlignmentCoordinates::new(0, 5, TsKind::TS12);
    let mut aligner = Ts12JumpAligner::new(&sequences, &cost_table, &rc_fn, 50, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new());

    assert_eq!(
        alignment.alignment,
        vec![
            (1, AlignmentType::Match),
            (1, AlignmentType::Substitution),
            (1, AlignmentType::Match),
            (
                1,
                AlignmentType::TsStart {
                    jump: -1,
                    ts_kind: TsKind::TS12
                }
            ),
            (2, AlignmentType::Match),
        ]
    );
    assert_eq!(cost, U32Cost::from(4u8));
}

#[test]
fn partial_alignment() {
    let seq1 = b"AAGG".to_vec();
    let seq2 = b"ACGTT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table = AlignmentCosts {
        primary_costs: GapAffineCosts::new(
            U32Cost::from(2u8),
            U32Cost::from(3u8),
            U32Cost::from(1u8),
        ),
        secondary_costs: GapAffineCosts::new(
            U32Cost::from(4u8),
            U32Cost::from(6u8),
            U32Cost::from(2u8),
        ),
        ts_base_cost: U32Cost::from(2u8).into(),
        ts_limits: TsLimits {
            inter_jump_12: -100..100,
            intra_jump_12: -100..100,
            jump_34: -100..100,
            length_23: 0..100,
            ancestor_gap: -100..100,
        },
    };

    let start = PrimaryAlignmentCoordinates::new(1, 1);
    let end = SpecificSecondaryAlignmentCoordinates::new(1, 4, TsKind::TS12);
    let mut aligner = Ts12JumpAligner::new(&sequences, &cost_table, &rc_fn, 50, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new());

    assert_eq!(
        alignment.alignment,
        vec![
            (1, AlignmentType::Substitution),
            (1, AlignmentType::Match),
            (
                1,
                AlignmentType::TsStart {
                    jump: -1,
                    ts_kind: TsKind::TS12
                }
            ),
            (1, AlignmentType::Match),
        ]
    );
    assert_eq!(cost, U32Cost::from(4u8));
}

#[test]
fn gap_directions() {
    let seq1 = b"CCCCCCACCAACAAAAAA".to_vec();
    let seq2 = b"AAAAAACAAGGGGGGAGG".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table = AlignmentCosts {
        primary_costs: GapAffineCosts::new(
            U32Cost::from(10u8),
            U32Cost::from(1u8),
            U32Cost::from(1u8),
        ),
        secondary_costs: GapAffineCosts::new(
            U32Cost::from(10u8),
            U32Cost::from(1u8),
            U32Cost::from(1u8),
        ),
        ts_base_cost: U32Cost::from(2u8).into(),
        ts_limits: TsLimits {
            inter_jump_12: -100..100,
            intra_jump_12: -100..100,
            jump_34: -100..100,
            length_23: 0..100,
            ancestor_gap: -100..100,
        },
    };

    let start = PrimaryAlignmentCoordinates::new(9, 0);
    let end = SpecificSecondaryAlignmentCoordinates::new(0, 18, TsKind::TS12);
    let mut aligner = Ts12JumpAligner::new(&sequences, &cost_table, &rc_fn, 50, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new());

    assert_eq!(
        alignment.alignment,
        vec![
            (2, AlignmentType::Match),
            (1, AlignmentType::GapB),
            (4, AlignmentType::Match),
            (1, AlignmentType::GapA),
            (2, AlignmentType::Match),
            (
                1,
                AlignmentType::TsStart {
                    jump: -9,
                    ts_kind: TsKind::TS12
                }
            ),
            (2, AlignmentType::Match),
            (1, AlignmentType::GapB),
            (4, AlignmentType::Match),
            (1, AlignmentType::GapA),
            (2, AlignmentType::Match),
        ]
    );
    assert_eq!(cost, U32Cost::from(6u8));
}

#[test]
fn max_match_run_0() {
    let seq1 = b"GGAGGAGGAACAACAA".to_vec();
    let seq2 = b"AAAAAAAACCTCCTCC".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table = AlignmentCosts {
        primary_costs: GapAffineCosts::new(
            U32Cost::from(2u8),
            U32Cost::from(3u8),
            U32Cost::from(1u8),
        ),
        secondary_costs: GapAffineCosts::new(
            U32Cost::from(4u8),
            U32Cost::from(6u8),
            U32Cost::from(2u8),
        ),
        ts_base_cost: U32Cost::from(2u8).into(),
        ts_limits: TsLimits {
            inter_jump_12: -100..100,
            intra_jump_12: -100..100,
            jump_34: -100..100,
            length_23: 0..100,
            ancestor_gap: -100..100,
        },
    };

    let start = PrimaryAlignmentCoordinates::new(8, 0);
    let end = SpecificSecondaryAlignmentCoordinates::new(0, 16, TsKind::TS12);
    let mut aligner = Ts12JumpAligner::new(&sequences, &cost_table, &rc_fn, 1, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new());

    assert_eq!(
        alignment.alignment,
        vec![
            (16, AlignmentType::GapA),
            (
                1,
                AlignmentType::TsStart {
                    jump: -8,
                    ts_kind: TsKind::TS12
                }
            ),
        ]
    );
    assert_eq!(cost, U32Cost::from(20u8));
}

#[test]
fn max_match_run_1() {
    let seq1 = b"GGAGGAGGAACAACAA".to_vec();
    let seq2 = b"AAAAAAAACCTCCTCC".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table = AlignmentCosts {
        primary_costs: GapAffineCosts::new(
            U32Cost::from(2u8),
            U32Cost::from(3u8),
            U32Cost::from(1u8),
        ),
        secondary_costs: GapAffineCosts::new(
            U32Cost::from(4u8),
            U32Cost::from(6u8),
            U32Cost::from(2u8),
        ),
        ts_base_cost: U32Cost::from(2u8).into(),
        ts_limits: TsLimits {
            inter_jump_12: -100..100,
            intra_jump_12: -100..100,
            jump_34: -100..100,
            length_23: 0..100,
            ancestor_gap: -100..100,
        },
    };

    let start = PrimaryAlignmentCoordinates::new(8, 0);
    let end = SpecificSecondaryAlignmentCoordinates::new(0, 16, TsKind::TS12);
    let mut aligner = Ts12JumpAligner::new(&sequences, &cost_table, &rc_fn, 2, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new());

    // Both alignments have cost 18 and contain no match run of length 2, so the tie may be broken either way.
    let alternatives = [
        vec![
            (1, AlignmentType::Match),
            (5, AlignmentType::GapA),
            (1, AlignmentType::Match),
            (7, AlignmentType::GapA),
            (1, AlignmentType::Match),
            (
                1,
                AlignmentType::TsStart {
                    jump: -10,
                    ts_kind: TsKind::TS12,
                },
            ),
            (1, AlignmentType::Match),
        ],
        vec![
            (1, AlignmentType::Match),
            (14, AlignmentType::GapA),
            (
                1,
                AlignmentType::TsStart {
                    jump: -8,
                    ts_kind: TsKind::TS12,
                },
            ),
            (1, AlignmentType::Match),
        ],
    ];
    assert!(
        alternatives.contains(&alignment.alignment),
        "{:?}",
        alignment.alignment
    );
    assert_eq!(cost, U32Cost::from(18u8));
}

#[test]
fn max_match_run_2() {
    let seq1 = b"GGAGGAGGAACAACAA".to_vec();
    let seq2 = b"AAAAAAAACCCCCCCC".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table = AlignmentCosts {
        primary_costs: GapAffineCosts::new(
            U32Cost::from(2u8),
            U32Cost::from(30u8),
            U32Cost::from(1u8),
        ),
        secondary_costs: GapAffineCosts::new(
            U32Cost::from(4u8),
            U32Cost::from(60u8),
            U32Cost::from(2u8),
        ),
        ts_base_cost: U32Cost::from(2u8).into(),
        ts_limits: TsLimits {
            inter_jump_12: -100..100,
            intra_jump_12: -100..100,
            jump_34: -100..100,
            length_23: 0..100,
            ancestor_gap: -100..100,
        },
    };

    let start = PrimaryAlignmentCoordinates::new(8, 0);
    let end = SpecificSecondaryAlignmentCoordinates::new(0, 16, TsKind::TS12);
    let mut aligner = Ts12JumpAligner::new(&sequences, &cost_table, &rc_fn, 3, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new());

    assert_eq!(
        alignment.alignment,
        vec![
            (2, AlignmentType::Match),
            (1, AlignmentType::Substitution),
            (2, AlignmentType::Match),
            (1, AlignmentType::Substitution),
            (2, AlignmentType::Match),
            (
                1,
                AlignmentType::TsStart {
                    jump: -8,
                    ts_kind: TsKind::TS12
                }
            ),
            (2, AlignmentType::Match),
            (1, AlignmentType::Substitution),
            (2, AlignmentType::Match),
            (1, AlignmentType::Substitution),
            (2, AlignmentType::Match),
        ]
    );
    assert_eq!(cost, U32Cost::from(14u8));
}

#[test]
fn only_jump() {
    let seq1 = b"ACGTACGTAC".to_vec();
    let seq2 = b"ACGTACGTAC".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table = AlignmentCosts {
        primary_costs: GapAffineCosts::new(
            U32Cost::from(2u8),
            U32Cost::from(3u8),
            U32Cost::from(1u8),
        ),
        secondary_costs: GapAffineCosts::new(
            U32Cost::from(4u8),
            U32Cost::from(6u8),
            U32Cost::from(2u8),
        ),
        ts_base_cost: U32Cost::from(2u8).into(),
        ts_limits: TsLimits {
            inter_jump_12: -100..100,
            intra_jump_12: -100..100,
            jump_34: -100..100,
            length_23: 0..100,
            ancestor_gap: -100..100,
        },
    };

    let start = PrimaryAlignmentCoordinates::new(5, 6);
    let end = SpecificSecondaryAlignmentCoordinates::new(3, 6, TsKind::TS12);
    let mut aligner = Ts12JumpAligner::new(&sequences, &cost_table, &rc_fn, 3, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new());

    assert_eq!(
        alignment.alignment,
        vec![(
            1,
            AlignmentType::TsStart {
                jump: -2,
                ts_kind: TsKind::TS12
            }
        ),]
    );
    assert_eq!(cost, U32Cost::from(2u8));
}

#[test]
fn only_jump_start() {
    let seq1 = b"ACGTACGTAC".to_vec();
    let seq2 = b"ACGTACGTAC".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table = AlignmentCosts {
        primary_costs: GapAffineCosts::new(
            U32Cost::from(2u8),
            U32Cost::from(3u8),
            U32Cost::from(1u8),
        ),
        secondary_costs: GapAffineCosts::new(
            U32Cost::from(4u8),
            U32Cost::from(6u8),
            U32Cost::from(2u8),
        ),
        ts_base_cost: U32Cost::from(2u8).into(),
        ts_limits: TsLimits {
            inter_jump_12: -100..100,
            intra_jump_12: -100..100,
            jump_34: -100..100,
            length_23: 0..100,
            ancestor_gap: -100..100,
        },
    };

    let start = PrimaryAlignmentCoordinates::new(0, 0);
    let end = SpecificSecondaryAlignmentCoordinates::new(0, 0, TsKind::TS12);
    let mut aligner = Ts12JumpAligner::new(&sequences, &cost_table, &rc_fn, 3, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new());

    assert_eq!(
        alignment.alignment,
        vec![(
            1,
            AlignmentType::TsStart {
                jump: 0,
                ts_kind: TsKind::TS12
            }
        ),]
    );
    assert_eq!(cost, U32Cost::from(2u8));
}

#[test]
fn only_jump_end() {
    let seq1 = b"ACGTACGTAC".to_vec();
    let seq2 = b"ACGTACGTAC".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table = AlignmentCosts {
        primary_costs: GapAffineCosts::new(
            U32Cost::from(2u8),
            U32Cost::from(3u8),
            U32Cost::from(1u8),
        ),
        secondary_costs: GapAffineCosts::new(
            U32Cost::from(4u8),
            U32Cost::from(6u8),
            U32Cost::from(2u8),
        ),
        ts_base_cost: U32Cost::from(2u8).into(),
        ts_limits: TsLimits {
            inter_jump_12: -100..100,
            intra_jump_12: -100..100,
            jump_34: -100..100,
            length_23: 0..100,
            ancestor_gap: -100..100,
        },
    };

    let start = PrimaryAlignmentCoordinates::new(10, 10);
    let end = SpecificSecondaryAlignmentCoordinates::new(10, 10, TsKind::TS12);
    let mut aligner = Ts12JumpAligner::new(&sequences, &cost_table, &rc_fn, 3, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new());

    assert_eq!(
        alignment.alignment,
        vec![(
            1,
            AlignmentType::TsStart {
                jump: 0,
                ts_kind: TsKind::TS12
            }
        ),]
    );
    assert_eq!(cost, U32Cost::from(2u8));
}

/// The aligner finds the same costs as a search without domination, and returns valid optimal alignments,
/// for random sequences and random costs whose primary and secondary gap costs differ,
/// including gap extend costs larger than gap open costs in only one of them.
#[test]
fn costs_match_search_without_domination() {
    use generic_a_star::cost::AStarCost;
    use num_traits::bounds::UpperBounded;

    use crate::{
        alignment::coordinates::{AlignmentCoordinates, AnySecondaryAlignmentCoordinates},
        gap_fill::windowed_min_mutations::pareto_search::{
            AlignmentContext,
            reference::{
                Rng, check_additional_targets, check_alignment, min_costs_by_coordinates,
                random_alignment_costs, random_sequences, random_ts_kind, reference_min_costs,
            },
        },
    };

    use super::algo::Context;

    let mut rng = Rng(0x0298_0012);
    for case in 0..600 {
        let anchor_k = 1 + rng.below(6) as u8;
        let max_anchor_mutations = rng.below(4).min(u64::from(anchor_k) - 1) as u8;
        let sequences = random_sequences(&mut rng, case, 12);
        let costs = random_alignment_costs(&mut rng, case);
        let ts_kind = random_ts_kind(&mut rng);
        let full_end = sequences.primary_end();
        // Start in the first half and end in the second half, so that most searches are not trivial.
        let start = PrimaryAlignmentCoordinates::new(
            rng.below(full_end.a() as u64 / 2 + 1) as usize,
            rng.below(full_end.b() as u64 / 2 + 1) as usize,
        );
        let (ancestor_len, descendant_len, start_descendant) = match ts_kind {
            TsKind::TS11 => (full_end.a(), full_end.a(), start.a()),
            TsKind::TS12 => (full_end.a(), full_end.b(), start.b()),
            TsKind::TS21 => (full_end.b(), full_end.a(), start.a()),
            _ => (full_end.b(), full_end.b(), start.b()),
        };
        let end = SpecificSecondaryAlignmentCoordinates::new(
            rng.below(ancestor_len as u64 + 1) as usize,
            descendant_len - rng.below((descendant_len - start_descendant) as u64 / 2 + 1) as usize,
            ts_kind,
        );

        let context = Context::new(
            &costs,
            &sequences,
            &rc_fn,
            start,
            end,
            anchor_k,
            max_anchor_mutations,
        );
        let reference = reference_min_costs(&context);
        let reference_secondary: HashMap<AnySecondaryAlignmentCoordinates, U32Cost> =
            min_costs_by_coordinates(&reference, |identifier| {
                match identifier.coordinates(ts_kind) {
                    AlignmentCoordinates::Secondary(secondary) => Some(secondary.into()),
                    AlignmentCoordinates::Primary(_) => None,
                }
            });
        let expected_cost = context
            .target_identifiers()
            .filter_map(|identifier| reference.get(&identifier).copied())
            .min();
        let mut aligner =
            Ts12JumpAligner::new(&sequences, &costs, &rc_fn, anchor_k, max_anchor_mutations);

        // Align from start to end.
        let mut additional_targets = Vec::new();
        let (cost, alignment) = aligner.align(start, end, &mut additional_targets);
        if let Some(expected_cost) = expected_cost {
            assert_eq!(cost, expected_cost, "case {case}");
            check_alignment(&context, &alignment.alignment, expected_cost);
            check_additional_targets(&additional_targets, &reference_secondary, expected_cost);
        } else {
            assert_eq!(cost, U32Cost::max_value(), "case {case}");
            assert!(alignment.alignment.is_empty());
        }

        // Align from start until a cost limit, reusing the aligner.
        let cost_limit = U32Cost::from_primitive(rng.below(12) as u32);
        let mut additional_targets = Vec::new();
        aligner.align_until_cost_limit(start, end, cost_limit, &mut additional_targets);
        check_additional_targets(&additional_targets, &reference_secondary, cost_limit);
    }
}

/// Storing the cost table in the node cost does not make the nodes larger.
#[test]
fn node_size() {
    use generic_a_star::cost::U64Cost;

    assert_eq!(size_of::<super::algo::Node<U32Cost>>(), 56);
    assert_eq!(size_of::<super::algo::Node<U64Cost>>(), 64);
}
