use std::{
    cmp::Reverse,
    collections::{BinaryHeap, HashMap},
};

use generic_a_star::cost::{AStarCost, U32Cost};
use multicriteria_dijkstra::node::{DominationRelation, MulticriteriaDijkstraCost};

use super::{Context, NodeDomination};
use crate::{
    alignment::{GapType, coordinates::PrimaryAlignmentCoordinates},
    alignment_history::{
        history_alignment_operations::AlignmentHistoryOperation,
        profile::{HistoryProfile, HistoryProfileParameters},
    },
    chaining_lower_bounds::gap_affine::GapAffineLowerBounds,
    config::{ChainingLowerBoundConfig, InexactLowerBoundKind},
    costs::GapAffineCosts,
};

const GAP_TYPES: [GapType; 3] = [GapType::None, GapType::InA, GapType::InB];

fn costs(substitution: u32, gap_open: u32, gap_extend: u32) -> GapAffineCosts<U32Cost> {
    GapAffineCosts::new(
        U32Cost::from_primitive(substitution),
        U32Cost::from_primitive(gap_open),
        U32Cost::from_primitive(gap_extend),
    )
}

/// The cost of a gap operation of type `operation` after an operation with gap type `previous`.
fn gap_cost(costs: &GapAffineCosts<U32Cost>, previous: GapType, operation: GapType) -> i64 {
    i64::from(
        if previous == operation {
            costs.gap_extend
        } else {
            costs.gap_open
        }
        .as_primitive(),
    )
}

/// The domination relation equals its definition:
/// the cost of `x` plus the largest amount that any next operation costs more after `x` than after `y`
/// is at most the cost of `y`.
#[test]
fn domination_penalty_matches_definition() {
    let profile = HistoryProfile::empty();
    for gap_open in 0..4 {
        for gap_extend in 0..4 {
            let costs = costs(1, gap_open, gap_extend);
            let context = Context::new(&costs, 5, 1, 10);
            for x_gap in GAP_TYPES {
                for y_gap in GAP_TYPES {
                    // Matches and substitutions cost the same after both nodes, and so does the empty continuation.
                    let penalty = [GapType::InA, GapType::InB]
                        .into_iter()
                        .map(|operation| {
                            gap_cost(&costs, x_gap, operation) - gap_cost(&costs, y_gap, operation)
                        })
                        .max()
                        .unwrap()
                        .max(0);

                    for x_cost in 0..8 {
                        for y_cost in 0..8 {
                            let coordinates = PrimaryAlignmentCoordinates::new(1, 1);
                            let x = context.node(
                                coordinates,
                                U32Cost::from_primitive(x_cost),
                                profile,
                                x_gap,
                            );
                            let y = context.node(
                                coordinates,
                                U32Cost::from_primitive(y_cost),
                                profile,
                                y_gap,
                            );
                            assert_eq!(
                                context.domination().dominates(&x.cost, &y.cost),
                                i64::from(x_cost) + penalty <= i64::from(y_cost),
                                "open {gap_open} extend {gap_extend}: x = {x} y = {y}"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// The context-free relation of [`MulticriteriaDijkstraCost::dominates`] (the default [`NodeDomination`])
/// lets only nodes with the same gap type dominate each other, and then agrees with the relation for any gap costs.
/// So it is implied by the relation for any gap costs.
#[test]
fn context_free_domination_is_implied_by_relation_with_gap_costs() {
    let profile = HistoryProfile::empty();
    let context_free = NodeDomination::<U32Cost>::context_free();
    for gap_open in 0..4 {
        for gap_extend in 0..4 {
            let costs = costs(1, gap_open, gap_extend);
            let context = Context::new(&costs, 5, 1, 10);
            for x_gap in GAP_TYPES {
                for y_gap in GAP_TYPES {
                    for x_cost in 0..8 {
                        for y_cost in 0..8 {
                            let coordinates = PrimaryAlignmentCoordinates::new(1, 1);
                            let x = context.node(
                                coordinates,
                                U32Cost::from_primitive(x_cost),
                                profile,
                                x_gap,
                            );
                            let y = context.node(
                                coordinates,
                                U32Cost::from_primitive(y_cost),
                                profile,
                                y_gap,
                            );
                            let expected = x_gap == y_gap && x_cost <= y_cost;
                            assert_eq!(x.cost.dominates(&y.cost), expected, "x = {x} y = {y}");
                            assert_eq!(
                                context_free.dominates(&x.cost, &y.cost),
                                expected,
                                "x = {x} y = {y}"
                            );
                            if expected {
                                assert!(
                                    context.domination().dominates(&x.cost, &y.cost),
                                    "open {gap_open} extend {gap_extend}: x = {x} y = {y}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Computes the lower bounds with a plain Dijkstra over the states `(coordinates, gap type, profile)`, without domination.
///
/// This is how the lower bounds were computed before the Pareto prune list.
fn reference_lower_bounds(
    max_n: usize,
    anchor_k: u8,
    max_anchor_mutations: u8,
    costs: &GapAffineCosts<U32Cost>,
) -> Vec<Vec<u32>> {
    let parameters = HistoryProfileParameters::new(anchor_k, max_anchor_mutations);
    let mut lower_bounds = vec![vec![u32::MAX; max_n + 1]; max_n + 1];
    let mut distances = HashMap::new();
    let mut heap = BinaryHeap::new();
    let root = (0usize, 0usize, GapType::None, HistoryProfile::empty());
    distances.insert(root, 0u32);
    heap.push(Reverse((0u32, root)));

    while let Some(Reverse((cost, state))) = heap.pop() {
        if distances[&state] < cost {
            continue;
        }
        let (a, b, gap_type, profile) = state;
        lower_bounds[a][b] = lower_bounds[a][b].min(cost);

        let mut successors = Vec::new();
        if a < max_n && b < max_n {
            successors.push((
                a + 1,
                b + 1,
                GapType::None,
                AlignmentHistoryOperation::Match,
                0,
            ));
            successors.push((
                a + 1,
                b + 1,
                GapType::None,
                AlignmentHistoryOperation::Substitution,
                costs.substitution.as_primitive(),
            ));
        }
        if a < max_n {
            successors.push((
                a + 1,
                b,
                GapType::InB,
                AlignmentHistoryOperation::GapInB,
                gap_cost(costs, gap_type, GapType::InB) as u32,
            ));
        }
        if b < max_n {
            successors.push((
                a,
                b + 1,
                GapType::InA,
                AlignmentHistoryOperation::GapInA,
                gap_cost(costs, gap_type, GapType::InA) as u32,
            ));
        }

        for (a, b, gap_type, operation, operation_cost) in successors {
            if let Some(profile) = profile.try_extend(operation, parameters) {
                let successor = (a, b, gap_type, profile);
                let cost = cost + operation_cost;
                if distances
                    .get(&successor)
                    .is_none_or(|&distance| cost < distance)
                {
                    distances.insert(successor, cost);
                    heap.push(Reverse((cost, successor)));
                }
            }
        }
    }

    lower_bounds
}

/// A small deterministic pseudo-random number generator (splitmix64).
struct Rng(u64);

impl Rng {
    fn below(&mut self, bound: u64) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        (z ^ (z >> 31)) % bound
    }
}

/// The lower bounds equal those of the search without domination, for random costs,
/// including zero costs and gap extend costs larger than gap open costs.
#[test]
fn lower_bounds_match_search_without_domination() {
    let mut rng = Rng(0x0224_0224);
    for case in 0..300 {
        let anchor_k = 1 + rng.below(8) as u8;
        let max_anchor_mutations = rng.below(4).min(u64::from(anchor_k) - 1) as u8;
        let max_n = rng.below(16) as usize;
        let costs = if case % 3 == 0 {
            // The default costs of tschainalign.
            costs(2, 3, 1)
        } else {
            costs(
                rng.below(5) as u32,
                rng.below(5) as u32,
                rng.below(5) as u32,
            )
        };
        let config = ChainingLowerBoundConfig {
            anchor_k: anchor_k.into(),
            max_anchor_mutations,
            inexact_lower_bound: InexactLowerBoundKind::WindowedMinMutations,
        };

        let lower_bounds = GapAffineLowerBounds::new_inexact_anchors(max_n, &config, &costs);
        let expected = reference_lower_bounds(max_n, anchor_k, max_anchor_mutations, &costs);
        for (a, expected) in expected.iter().enumerate() {
            for (b, &expected) in expected.iter().enumerate() {
                assert_eq!(
                    lower_bounds.lower_bound(a, b).as_primitive(),
                    expected,
                    "case {case}: lower bound ({a}, {b}) with k = {anchor_k}, m = {max_anchor_mutations}, \
                     max_n = {max_n}, costs = {costs:?}"
                );
            }
        }
    }
}

/// Storing the cost table in the node cost does not make the nodes larger.
#[test]
fn node_size() {
    use generic_a_star::cost::U64Cost;

    assert_eq!(size_of::<super::Node<U32Cost>>(), 32);
    assert_eq!(size_of::<super::Node<U64Cost>>(), 40);
}
