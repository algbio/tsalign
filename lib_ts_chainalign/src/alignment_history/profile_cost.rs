//! The cost of a node in a multicriteria Dijkstra over anchor-free alignments, and its domination relation.
//!
//! Both the windowed-min-mutations chaining lower bound and the windowed-min-mutations gap filling search
//! anchor-free alignments with a multicriteria Dijkstra and a
//! [`ParetoPruneList`](multicriteria_dijkstra::pareto_prune_list::ParetoPruneList).
//! A node is an anchor-free alignment from a start to the coordinates given by its identifier.
//! Its cost ([`NodeCost`]) consists of the alignment cost, the [`HistoryProfile`] and the gap type of its last operation.
//!
//! # Domination
//!
//! A node `x` dominates a node `y` with the same identifier if every anchor-free continuation of `y`
//! is also an anchor-free continuation of `x`, and costs at most as much after `x` as after `y`.
//! * If the profile of `x` is component-wise smaller than or equal to the profile of `y`,
//!   then every anchor-free continuation of `y` is an anchor-free continuation of `x`
//!   (see the [profile module](crate::alignment_history::profile)).
//! * The cost of a continuation differs only in its first operation, since afterwards both nodes have the same gap type.
//!   The first operation is at most `|gap_open - gap_extend|` more expensive after `x`,
//!   namely if it extends the gap of `y` (if `gap_open > gap_extend`) or the gap of `x` (if `gap_extend > gap_open`).
//!   Operations that are not gaps (matches, substitutions and template switch jumps) cost the same after both nodes.
//!
//! So `x` dominates `y` if its profile is component-wise smaller or equal,
//! and its cost plus this penalty is at most the cost of `y` (see [`NodeDomination`]).
//!
//! The penalty depends on the gap costs, which are the same for all nodes of a search.
//! Hence, they are not stored in the nodes, but in the [`NodeDomination`] relation that is given to the
//! [`ParetoPruneList`](multicriteria_dijkstra::pareto_prune_list::ParetoPruneList) at construction.
//! If a search uses several gap-affine cost tables (e.g. primary and secondary costs for template switches),
//! then the relation uses the largest penalties of all of them (see [`NodeDomination::new_for_all`]),
//! which keeps it sound for all of them.
//!
//! # Order
//!
//! The open nodes are processed in increasing order of the alignment cost and then of the sum of the profile entries
//! (see [`NodeCost::key`](ParetoCost::key)).
//! This is a linear extension of the domination relation.
//! It is monotone along the edges if all costs are positive and the profile is never reset,
//! so then the search is label-setting: no closed node is dominated by a node that is found later.
//! In any case, the alignment cost never decreases along an edge, so nodes are closed in increasing order of alignment cost.

use std::fmt::Display;

use generic_a_star::cost::AStarCost;
use multicriteria_dijkstra::{
    node::{DominationRelation, MulticriteriaDijkstraCost},
    pareto_prune_list::ParetoCost,
};

use crate::{
    alignment::GapType, alignment_history::profile::HistoryProfile, costs::GapAffineCosts,
};

/// The cost of a node, see the [module documentation](self).
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct NodeCost<Cost> {
    /// The alignment cost.
    pub cost: Cost,
    /// The profile of the alignment history.
    pub profile: HistoryProfile,
    /// The gap type of the last alignment operation.
    pub gap_type: GapType,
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

impl<Cost> NodeCost<Cost> {
    pub fn new(cost: Cost, profile: HistoryProfile, gap_type: GapType) -> Self {
        Self {
            cost,
            profile,
            gap_type,
        }
    }
}

impl<Cost: AStarCost> NodeDomination<Cost> {
    /// The relation for a search with the given gap costs.
    pub fn new(costs: &GapAffineCosts<Cost>) -> Self {
        Self::new_for_all([costs])
    }

    /// The relation for a search that uses all the given gap costs.
    ///
    /// Each penalty is the maximum of the penalties of the given costs,
    /// so the relation is sound for each of them.
    pub fn new_for_all<'costs>(
        costs: impl IntoIterator<Item = &'costs GapAffineCosts<Cost>>,
    ) -> Self
    where
        Cost: 'costs,
    {
        let mut reopen_penalty = Cost::zero();
        let mut extend_penalty = Cost::zero();
        for costs in costs {
            if costs.gap_open >= costs.gap_extend {
                reopen_penalty = reopen_penalty.max(costs.gap_open - costs.gap_extend);
            } else {
                extend_penalty = extend_penalty.max(costs.gap_extend - costs.gap_open);
            }
        }

        Self {
            reopen_penalty,
            extend_penalty,
        }
    }

    /// The relation for unknown gap costs: nodes with different gap types never dominate each other.
    ///
    /// The searches always use the relation for the actual gap costs.
    pub fn context_free() -> Self {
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
            // Each next operation can only be affected by one of the two cases.
            reopen_penalty.max(extend_penalty)
        };

        x.cost.saturating_add(&penalty) <= y.cost && x.profile.is_componentwise_le(&y.profile)
    }
}

impl<Cost: AStarCost> MulticriteriaDijkstraCost for NodeCost<Cost> {
    /// Returns true if this node dominates the other node without knowing the gap costs.
    ///
    /// This is the [context-free](NodeDomination::context_free) relation, in which nodes with different gap types never dominate each other.
    /// The searches use [`NodeDomination`] for the actual gap costs instead.
    #[inline]
    fn dominates(&self, other: &Self) -> bool {
        NodeDomination::context_free().dominates(self, other)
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

impl<Cost: Display> Display for NodeCost<Cost> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}, {}: {}", self.profile, self.gap_type, self.cost)
    }
}
