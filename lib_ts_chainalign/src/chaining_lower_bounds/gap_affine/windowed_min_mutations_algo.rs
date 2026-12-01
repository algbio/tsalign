//! The algorithm for computing lower bounds for the case where the anchors are inexact matches.
//!
//! This is a multicriteria Dijkstra with a [`ParetoPruneList`](multicriteria_dijkstra::pareto_prune_list::ParetoPruneList).
//! A node is an anchor-free alignment of two prefixes, identified by its end coordinates.
//! Its cost consists of the alignment cost, the [`HistoryProfile`] and the gap type of its last operation.
//!
//! # Domination
//!
//! A node `x` dominates a node `y` at the same coordinates if every anchor-free continuation of `y`
//! is also an anchor-free continuation of `x`, and costs at most as much after `x` as after `y`.
//! * If the profile of `x` is component-wise smaller than or equal to the profile of `y`,
//!   then every anchor-free continuation of `y` is an anchor-free continuation of `x`
//!   (see the [profile module](crate::alignment_history::profile)).
//! * The cost of a continuation differs only in its first operation, since afterwards both nodes have the same gap type.
//!   The first operation is at most `|gap_open - gap_extend|` more expensive after `x`,
//!   namely if it extends the gap of `y` (if `gap_open > gap_extend`) or the gap of `x` (if `gap_extend > gap_open`).
//!
//! So `x` dominates `y` if its profile is component-wise smaller or equal,
//! and its cost plus this penalty is at most the cost of `y` (see [`NodeDomination`]).
//!
//! The penalty depends on the gap costs, which are the same for all nodes.
//! Hence, they are not stored in the nodes, but in the [`NodeDomination`] relation that is given to the
//! [`ParetoPruneList`](multicriteria_dijkstra::pareto_prune_list::ParetoPruneList) at construction
//! (see [`Context::domination`]).
//!
//! # Order
//!
//! The open nodes are processed in increasing order of the alignment cost and then of the sum of the profile entries
//! (see [`NodeCost::key`]).
//! This is a linear extension of the domination relation that is monotone along the edges if all costs are positive,
//! so the search is label-setting: no closed node is dominated by a node that is found later.
//! Since the cost is the first criterion of the order, the first closed node at some coordinates
//! has the minimum cost of all anchor-free alignments ending there, which is the lower bound.

use std::fmt::Display;

use generic_a_star::cost::AStarCost;
use multicriteria_dijkstra::{
    MulticriteriaDijkstraContext,
    node::{
        DominationRelation, MulticriteriaDijkstraCost, MulticriteriaDijkstraIdentifier,
        MulticriteriaDijkstraNode,
    },
    pareto_prune_list::ParetoCost,
    prune_list::{IndexedNode, NodeWithIsTarget, NodeWithOptionalPredecessorAndIsTarget},
};

use crate::{
    alignment::{GapType, coordinates::PrimaryAlignmentCoordinates},
    alignment_history::{
        history_alignment_operations::AlignmentHistoryOperation,
        profile::{HistoryProfile, HistoryProfileParameters},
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

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct NodeCost<Cost> {
    pub cost: Cost,
    profile: HistoryProfile,
    gap_type: GapType,
}

/// The domination relation of the nodes, see the [module documentation](self).
///
/// It depends on the gap costs, which are the same for all nodes.
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct NodeDomination<Cost> {
    /// `max(0, gap_open - gap_extend)`.
    reopen_penalty: Cost,
    /// `max(0, gap_extend - gap_open)`.
    extend_penalty: Cost,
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
            domination: NodeDomination::new(costs),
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
            cost: NodeCost {
                cost,
                profile,
                gap_type,
            },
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

impl<Cost: AStarCost> NodeDomination<Cost> {
    pub fn new(costs: &GapAffineCosts<Cost>) -> Self {
        let (reopen_penalty, extend_penalty) = if costs.gap_open >= costs.gap_extend {
            (costs.gap_open - costs.gap_extend, Cost::zero())
        } else {
            (Cost::zero(), costs.gap_extend - costs.gap_open)
        };

        Self {
            reopen_penalty,
            extend_penalty,
        }
    }
}

/// The relation for unknown gap costs: nodes with different gap types never dominate each other.
///
/// This is required by the [`ParetoPruneList`](multicriteria_dijkstra::pareto_prune_list::ParetoPruneList),
/// but the search always uses the relation for the actual gap costs (see [`Context::domination`]).
impl<Cost: AStarCost> Default for NodeDomination<Cost> {
    fn default() -> Self {
        Self {
            reopen_penalty: Cost::max_value(),
            extend_penalty: Cost::max_value(),
        }
    }
}

impl<Cost: AStarCost> DominationRelation<NodeCost<Cost>> for NodeDomination<Cost> {
    /// Returns true if node cost `x` dominates node cost `y`, see the [module documentation](self).
    #[inline]
    fn dominates(&self, x: &NodeCost<Cost>, y: &NodeCost<Cost>) -> bool {
        let penalty = if x.gap_type == y.gap_type {
            Cost::zero()
        } else {
            // `y` may extend its gap where `x` has to open one.
            let reopen_penalty = if y.gap_type != GapType::None {
                self.reopen_penalty
            } else {
                Cost::zero()
            };
            // `x` may have to extend its gap where `y` can open one.
            let extend_penalty = if x.gap_type != GapType::None {
                self.extend_penalty
            } else {
                Cost::zero()
            };
            // At most one of the two penalties is non-zero, except for the default relation.
            reopen_penalty.max(extend_penalty)
        };

        x.cost.saturating_add(&penalty) <= y.cost && x.profile.is_componentwise_le(&y.profile)
    }
}

impl<Cost: AStarCost> MulticriteriaDijkstraCost for NodeCost<Cost> {
    /// Returns true if this node dominates the other node without knowing the gap costs.
    ///
    /// This is the [default](NodeDomination::default) relation, in which nodes with different gap types never dominate each other.
    /// The search uses [`NodeDomination`] for the actual gap costs instead.
    #[inline]
    fn dominates(&self, other: &Self) -> bool {
        NodeDomination::default().dominates(self, other)
    }
}

impl<Cost: AStarCost> ParetoCost for NodeCost<Cost> {
    type Key = (Cost, u16, bool);

    /// Orders by cost, then by the sum of the profile entries, and then nodes in a gap first.
    ///
    /// The last criterion orders nodes with equal cost and profile such that the dominating ones come first
    /// if `gap_extend <= gap_open`.
    #[inline]
    fn key(&self) -> Self::Key {
        (
            self.cost,
            self.profile.entry_sum(),
            self.gap_type == GapType::None,
        )
    }
}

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
