//! The algorithm for computing lower bounds for the case where the anchors are inexact matches.
//!
//! This is a multicriteria Dijkstra with a [`ParetoPruneList`](multicriteria_dijkstra::pareto_prune_list::ParetoPruneList).
//! A node is an anchor-free alignment of two prefixes, identified by its end coordinates.
//! Its cost consists of the alignment cost, the [`HistoryProfile`] and the gap type of its last operation.
//!
//! Nodes are pruned with the domination relation of the [`profile_cost`](crate::alignment_history::profile_cost) module,
//! which is shared with the windowed-min-mutations gap filling.
//! The gap costs are given to the [`ParetoPruneList`](multicriteria_dijkstra::pareto_prune_list::ParetoPruneList)
//! in a [`NodeDomination`] relation (see [`Context::domination`]).
//!
//! Nodes are closed in increasing order of alignment cost, so the first closed node at some coordinates
//! has the minimum cost of all anchor-free alignments ending there, which is the lower bound.

use std::fmt::Display;

use generic_a_star::cost::AStarCost;
use multicriteria_dijkstra::{
    MulticriteriaDijkstraContext,
    node::{MulticriteriaDijkstraIdentifier, MulticriteriaDijkstraNode},
    prune_list::{IndexedNode, NodeWithIsTarget, NodeWithOptionalPredecessorAndIsTarget},
};

use crate::{
    alignment::{GapType, coordinates::PrimaryAlignmentCoordinates},
    alignment_history::{
        history_alignment_operations::AlignmentHistoryOperation,
        profile::{HistoryProfile, HistoryProfileParameters},
        profile_cost::{CostTable, NodeCost, NodeDomination},
    },
    costs::GapAffineCosts,
    gap_fill::max_match_run::alignment_search::SuccessorOutput,
};

#[cfg(test)]
mod tests;

pub struct Context<'a, Cost> {
    costs: &'a GapAffineCosts<Cost>,
    history_parameters: HistoryProfileParameters,
    domination: NodeDomination<Cost>,
    max_n: usize,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct Node<Cost> {
    pub identifier: Identifier,
    pub cost: NodeCost<Cost>,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash)]
pub struct Identifier {
    pub coordinates: PrimaryAlignmentCoordinates,
}

impl<'a, Cost: AStarCost> Context<'a, Cost> {
    pub fn new(
        costs: &'a GapAffineCosts<Cost>,
        anchor_k: u8,
        max_anchor_mutations: u8,
        max_n: usize,
    ) -> Self {
        Self {
            costs,
            history_parameters: HistoryProfileParameters::new(anchor_k, max_anchor_mutations),
            domination: NodeDomination::new_single(costs),
            max_n,
        }
    }

    /// The domination relation of the nodes, for the [`ParetoPruneList`](multicriteria_dijkstra::pareto_prune_list::ParetoPruneList).
    pub fn domination(&self) -> NodeDomination<Cost> {
        self.domination
    }

    #[inline]
    fn node(
        &self,
        coordinates: PrimaryAlignmentCoordinates,
        cost: Cost,
        profile: HistoryProfile,
        gap_type: GapType,
    ) -> Node<Cost> {
        Node {
            identifier: Identifier { coordinates },
            cost: NodeCost::new(cost, profile, gap_type, CostTable::Primary),
        }
    }
}

impl<Cost: AStarCost> MulticriteriaDijkstraContext for Context<'_, Cost> {
    type Node = Node<Cost>;

    fn generate_root_nodes(&self, output: &mut impl Extend<NodeWithIsTarget<Self::Node>>) {
        output.extend(std::iter::once(NodeWithIsTarget {
            node: self.node(
                PrimaryAlignmentCoordinates::new(0, 0),
                Cost::zero(),
                HistoryProfile::empty(),
                GapType::None,
            ),
            // There are no targets, the search stops when the whole matrix is filled.
            is_target: false,
        }));
    }

    #[inline]
    fn generate_successors<Index: Copy>(
        &self,
        IndexedNode { node, index }: IndexedNode<Self::Node, Index>,
        output: &mut impl Extend<NodeWithOptionalPredecessorAndIsTarget<Self::Node, Index>>,
    ) {
        let output = &mut SuccessorOutput {
            output,
            predecessor_index: index,
        };
        let Node {
            identifier: Identifier { coordinates },
            cost:
                NodeCost {
                    cost,
                    profile,
                    gap_type,
                    ..
                },
        } = node;
        let end = PrimaryAlignmentCoordinates::new(self.max_n, self.max_n);
        let history_parameters = self.history_parameters;

        if coordinates.can_increment_both_primary(end) {
            if let Some(profile) =
                profile.try_extend(AlignmentHistoryOperation::Match, history_parameters)
            {
                output.extend(std::iter::once(self.node(
                    coordinates.increment_both(1),
                    cost,
                    profile,
                    GapType::None,
                )));
            }

            if let Some(profile) =
                profile.try_extend(AlignmentHistoryOperation::Substitution, history_parameters)
            {
                output.extend(std::iter::once(self.node(
                    coordinates.increment_both(1),
                    cost + self.costs.substitution,
                    profile,
                    GapType::None,
                )));
            }
        }

        if coordinates.can_increment_a_primary(end)
            && let Some(profile) =
                profile.try_extend(AlignmentHistoryOperation::GapInB, history_parameters)
        {
            output.extend(std::iter::once(self.node(
                coordinates.increment_a(),
                cost + match gap_type {
                    GapType::InB => self.costs.gap_extend,
                    _ => self.costs.gap_open,
                },
                profile,
                GapType::InB,
            )));
        }

        if coordinates.can_increment_b_primary(end)
            && let Some(profile) =
                profile.try_extend(AlignmentHistoryOperation::GapInA, history_parameters)
        {
            output.extend(std::iter::once(self.node(
                coordinates.increment_b(),
                cost + match gap_type {
                    GapType::InA => self.costs.gap_extend,
                    _ => self.costs.gap_open,
                },
                profile,
                GapType::InA,
            )));
        }
    }

    fn is_target(&self, _node: &Self::Node) -> bool {
        // There are no targets, the search stops when the whole matrix is filled.
        false
    }
}

impl<Cost: AStarCost> MulticriteriaDijkstraNode for Node<Cost> {
    type Identifier = Identifier;

    type Cost = NodeCost<Cost>;

    fn identifier(&self) -> &Self::Identifier {
        &self.identifier
    }

    fn cost(&self) -> &Self::Cost {
        &self.cost
    }
}

impl MulticriteriaDijkstraIdentifier for Identifier {}

impl<Cost: Display> Display for Node<Cost> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "({}, {}, {}, {}): {}",
            self.identifier.coordinates.a(),
            self.identifier.coordinates.b(),
            self.cost.profile,
            self.cost.gap_type,
            self.cost.cost,
        )
    }
}
