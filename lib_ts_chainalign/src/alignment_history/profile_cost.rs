//! The cost of a node in a multicriteria Dijkstra over anchor-free alignments, and its domination relation.
//!
//! Both the windowed-min-mutations chaining lower bound and the windowed-min-mutations gap filling search
//! anchor-free alignments with a multicriteria Dijkstra and a
//! [`ParetoPruneList`](multicriteria_dijkstra::pareto_prune_list::ParetoPruneList).
//! A node is an anchor-free alignment from a start to the coordinates given by its identifier.
//! Its cost ([`NodeCost`]) consists of the alignment cost, the [`HistoryProfile`], the gap type of its last operation
//! and the [`CostTable`] that prices its next operation.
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
//! # Cost tables
//!
//! The penalty depends on the gap costs of the first operation of the continuation.
//! The searches over template switches use two gap-affine cost tables:
//! the primary costs for the alignment outside of the template switch and the secondary costs inside of it.
//! Which of them prices the next operation of a node is determined by the identifier of the node,
//! and it is stored in the node cost as its [`CostTable`], which is set from the identifier when the node is created.
//! The gap costs themselves are the same for all nodes of a search, so they are not stored in the nodes,
//! but the [`NodeDomination`] relation that is given to the
//! [`ParetoPruneList`](multicriteria_dijkstra::pareto_prune_list::ParetoPruneList) at construction
//! holds the penalties of each cost table, and uses those of the cost table of the compared nodes
//! (see [`NodeDomination::new`]).
//! Searches with a single cost table use the same penalties for both tables (see [`NodeDomination::new_single`]).
//!
//! Nodes with the same identifier have the same cost table.
//! The [`ParetoPruneList`](multicriteria_dijkstra::pareto_prune_list::ParetoPruneList) also compares nodes with
//! *target nodes* at other identifiers, to prune nodes that are dominated by a target ("target pruning").
//! Then the two nodes may have different cost tables.
//! In that case, the relation uses the larger of the penalties of both cost tables,
//! which is the relation that was used for all nodes before the cost tables were stored in the nodes.
//! This is sound for finding the cheapest target, since target pruning only needs that no continuation of the pruned
//! node `y` reaches a target more cheaply than `x` costs:
//! all costs are non-negative, so this already holds if `x.cost <= y.cost`,
//! and any non-negative penalty only makes the relation stricter.
//! (None of the searches reports target nodes to the prune list, because they also output nodes other than the best
//! target, see the [`pareto_search`](crate::gap_fill::windowed_min_mutations::pareto_search) module.
//! So this case does not occur at the moment.)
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

/// The gap-affine cost table that prices the next operation of a node, see the [module documentation](self).
#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash)]
pub enum CostTable {
    /// The primary costs, outside of a template switch.
    Primary,
    /// The secondary costs, inside of a template switch.
    Secondary,
}

/// The cost of a node, see the [module documentation](self).
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct NodeCost<Cost> {
    /// The alignment cost.
    pub cost: Cost,
    /// The profile of the alignment history.
    pub profile: HistoryProfile,
    /// The gap type of the last alignment operation.
    pub gap_type: GapType,
    /// The cost table that prices the next alignment operation.
    ///
    /// It is determined by the identifier of the node.
    pub table: CostTable,
}

// The cost table fits into the padding of the node cost, so it does not make the node cost larger.
const _: () = assert!(size_of::<NodeCost<generic_a_star::cost::U32Cost>>() == 16);
const _: () = assert!(size_of::<NodeCost<generic_a_star::cost::U64Cost>>() == 24);

/// The domination relation of the nodes, see the [module documentation](self).
///
/// It depends on the gap costs, which are the same for all nodes.
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct NodeDomination<Cost> {
    /// The penalties for nodes whose next operation is priced by the primary costs.
    primary: GapPenalties<Cost>,
    /// The penalties for nodes whose next operation is priced by the secondary costs.
    secondary: GapPenalties<Cost>,
}

/// The domination penalties of one gap-affine cost table.
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
struct GapPenalties<Cost> {
    /// `max(0, gap_open - gap_extend)`.
    reopen_penalty: Cost,
    /// `max(0, gap_extend - gap_open)`.
    extend_penalty: Cost,
}

impl<Cost> NodeCost<Cost> {
    pub fn new(cost: Cost, profile: HistoryProfile, gap_type: GapType, table: CostTable) -> Self {
        Self {
            cost,
            profile,
            gap_type,
            table,
        }
    }
}

impl<Cost: AStarCost> GapPenalties<Cost> {
    fn new(costs: &GapAffineCosts<Cost>) -> Self {
        if costs.gap_open >= costs.gap_extend {
            Self {
                reopen_penalty: costs.gap_open - costs.gap_extend,
                extend_penalty: Cost::zero(),
            }
        } else {
            Self {
                reopen_penalty: Cost::zero(),
                extend_penalty: costs.gap_extend - costs.gap_open,
            }
        }
    }

    /// The component-wise maximum of both penalties.
    fn max(self, other: Self) -> Self {
        Self {
            reopen_penalty: self.reopen_penalty.max(other.reopen_penalty),
            extend_penalty: self.extend_penalty.max(other.extend_penalty),
        }
    }
}

impl<Cost: AStarCost> NodeDomination<Cost> {
    /// The relation for a search with the given primary and secondary gap costs.
    ///
    /// Nodes are compared with the penalties of their [`CostTable`].
    pub fn new(
        primary_costs: &GapAffineCosts<Cost>,
        secondary_costs: &GapAffineCosts<Cost>,
    ) -> Self {
        Self {
            primary: GapPenalties::new(primary_costs),
            secondary: GapPenalties::new(secondary_costs),
        }
    }

    /// The relation for a search with a single cost table.
    ///
    /// Both cost tables get the penalties of the given costs, so the [`CostTable`] of the nodes does not matter.
    pub fn new_single(costs: &GapAffineCosts<Cost>) -> Self {
        Self::new(costs, costs)
    }

    /// The relation for unknown gap costs: nodes with different gap types never dominate each other.
    ///
    /// The searches always use the relation for the actual gap costs.
    pub fn context_free() -> Self {
        let penalties = GapPenalties {
            reopen_penalty: Cost::max_value(),
            extend_penalty: Cost::max_value(),
        };
        Self {
            primary: penalties,
            secondary: penalties,
        }
    }

    /// The penalties for comparing nodes with the given cost tables.
    ///
    /// Nodes with the same identifier have the same cost table.
    /// Only target pruning compares nodes with different cost tables,
    /// and then the larger penalties of both are used (see the [module documentation](self)).
    #[inline]
    fn penalties(&self, x: CostTable, y: CostTable) -> GapPenalties<Cost> {
        match (x, y) {
            (CostTable::Primary, CostTable::Primary) => self.primary,
            (CostTable::Secondary, CostTable::Secondary) => self.secondary,
            _ => self.primary.max(self.secondary),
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
            let penalties = self.penalties(x.table, y.table);
            // `y` may extend its gap where `x` has to open one.
            let reopen_penalty = if y.gap_type != GapType::None {
                penalties.reopen_penalty
            } else {
                Cost::zero()
            };
            // `x` may have to extend its gap where `y` can open one.
            let extend_penalty = if x.gap_type != GapType::None {
                penalties.extend_penalty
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
