use std::fmt::Display;

use generic_a_star::cost::AStarCost;
use multicriteria_dijkstra::{
    MulticriteriaDijkstraContext,
    node::{MulticriteriaDijkstraIdentifier, MulticriteriaDijkstraNode},
    prune_list::{IndexedNode, NodeWithIsTarget, NodeWithOptionalPredecessorAndIsTarget},
};

use crate::{
    alignment::{
        AlignmentType, GapType,
        coordinates::{
            AlignmentCoordinates, AnySecondaryAlignmentCoordinates, PrimaryAlignmentCoordinates,
            SpecificSecondaryAlignmentCoordinates,
        },
        sequences::AlignmentSequences,
        ts_kind::TsKind,
    },
    alignment_history::{
        history_alignment_operations::AlignmentHistoryOperation,
        profile::{HistoryProfile, HistoryProfileParameters},
        profile_cost::{CostTable, NodeCost, NodeDomination},
    },
    costs::AlignmentCosts,
    gap_fill::{
        max_match_run::alignment_search::SuccessorOutput,
        windowed_min_mutations::pareto_search::{AlignmentContext, AlignmentNode},
    },
};

pub struct Context<'costs, 'sequences, 'rc_fn, Cost> {
    costs: &'costs AlignmentCosts<Cost>,
    sequences: &'sequences AlignmentSequences,
    rc_fn: &'rc_fn dyn Fn(u8) -> u8,
    start: PrimaryAlignmentCoordinates,
    end: SpecificSecondaryAlignmentCoordinates,
    history_parameters: HistoryProfileParameters,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct Node<Cost> {
    pub identifier: Identifier,
    pub predecessor_alignment_type: Option<AlignmentType>,
    pub cost: NodeCost<Cost>,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq, PartialOrd, Ord, Hash)]
pub enum Identifier {
    Primary {
        coordinates: PrimaryAlignmentCoordinates,
    },
    Jump12 {
        coordinates: AnySecondaryAlignmentCoordinates,
    },
    Secondary {
        coordinates: AnySecondaryAlignmentCoordinates,
    },
}

impl<'costs, 'sequences, 'rc_fn, Cost> Context<'costs, 'sequences, 'rc_fn, Cost> {
    pub fn new(
        costs: &'costs AlignmentCosts<Cost>,
        sequences: &'sequences AlignmentSequences,
        rc_fn: &'rc_fn dyn Fn(u8) -> u8,
        start: PrimaryAlignmentCoordinates,
        end: SpecificSecondaryAlignmentCoordinates,
        anchor_k: u8,
        max_anchor_mutations: u8,
    ) -> Self {
        Self {
            costs,
            sequences,
            rc_fn,
            start,
            end,
            history_parameters: HistoryProfileParameters::new(anchor_k, max_anchor_mutations),
        }
    }

    /// The domination relation of the nodes for the given costs.
    ///
    /// Nodes are compared with the penalties of their [`CostTable`], see [`Identifier::cost_table`].
    pub fn domination(costs: &AlignmentCosts<Cost>) -> NodeDomination<Cost>
    where
        Cost: AStarCost,
    {
        NodeDomination::new(&costs.primary_costs, &costs.secondary_costs)
    }

    pub fn ts_kind(&self) -> TsKind {
        self.end.ts_kind()
    }
}

impl<Cost: AStarCost> MulticriteriaDijkstraContext for Context<'_, '_, '_, Cost> {
    type Node = Node<Cost>;

    fn generate_root_nodes(&self, output: &mut impl Extend<NodeWithIsTarget<Self::Node>>) {
        output.extend(std::iter::once(NodeWithIsTarget {
            node: Node {
                identifier: Identifier::Primary {
                    coordinates: self.start,
                },
                predecessor_alignment_type: None,
                cost: NodeCost::new(
                    self.costs.ts_base_cost.get(self.end.ts_kind()),
                    HistoryProfile::empty(),
                    GapType::None,
                    CostTable::Primary,
                ),
            },
            // Targets are not reported to the prune list, see the `pareto_search` module.
            is_target: false,
        }));
    }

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
            identifier,
            cost:
                NodeCost {
                    cost,
                    profile: history,
                    gap_type,
                    table,
                },
            ..
        } = node;
        debug_assert_eq!(table, identifier.cost_table());

        let gap_affine_costs = match table {
            CostTable::Primary => &self.costs.primary_costs,
            CostTable::Secondary => &self.costs.secondary_costs,
        };

        match identifier {
            Identifier::Primary { coordinates } => {
                // Generate gap-affine successors.
                if coordinates.can_increment_both_secondary(self.end, Some(self.sequences)) {
                    let (ca, cb) = self.sequences.primary_characters(coordinates);
                    let is_match = ca == cb;

                    if is_match {
                        if let Some(history) = history
                            .try_extend(AlignmentHistoryOperation::Match, self.history_parameters)
                        {
                            // Match
                            let new_cost = cost;
                            output.extend(std::iter::once(Node::new(
                                Identifier::new_primary(coordinates.increment_both(1)),
                                AlignmentType::Match,
                                new_cost,
                                history,
                                GapType::None,
                            )));
                        }
                    } else if let Some(history) = history.try_extend(
                        AlignmentHistoryOperation::Substitution,
                        self.history_parameters,
                    ) {
                        // Substitution
                        let new_cost = cost + gap_affine_costs.substitution;
                        output.extend(std::iter::once(Node::new(
                            Identifier::new_primary(coordinates.increment_both(1)),
                            AlignmentType::Substitution,
                            new_cost,
                            history,
                            GapType::None,
                        )));
                    }
                }

                if coordinates.can_increment_a_secondary(self.end, Some(self.sequences)) {
                    if let Some(history) = history
                        .try_extend(AlignmentHistoryOperation::GapInB, self.history_parameters)
                    {
                        // Gap in b
                        let new_cost = cost
                            + match gap_type {
                                GapType::InB => gap_affine_costs.gap_extend,
                                _ => gap_affine_costs.gap_open,
                            };
                        output.extend(std::iter::once(Node::new(
                            Identifier::new_primary(coordinates.increment_a()),
                            AlignmentType::GapB,
                            new_cost,
                            history,
                            GapType::InB,
                        )));
                    }
                }

                if coordinates.can_increment_b_secondary(self.end, Some(self.sequences)) {
                    if let Some(history) = history
                        .try_extend(AlignmentHistoryOperation::GapInA, self.history_parameters)
                    {
                        // Gap in a
                        let new_cost = cost
                            + match gap_type {
                                GapType::InA => gap_affine_costs.gap_extend,
                                _ => gap_affine_costs.gap_open,
                            };
                        output.extend(std::iter::once(Node::new(
                            Identifier::new_primary(coordinates.increment_b()),
                            AlignmentType::GapA,
                            new_cost,
                            history,
                            GapType::InA,
                        )));
                    }
                }

                // Generate jump successors.
                // We do not count the jump costs here, because all paths anyways need to jump at some point.
                // Instead, we count them at the start.
                let new_cost = cost;

                // This generates too many jumps, most of these are gonna be much too far.
                output.extend(
                    coordinates
                        .generate_12_jumps(self.end, self.sequences.full_sequence_end())
                        .map(|(jump, coordinates)| Node {
                            identifier: Identifier::Jump12 { coordinates },
                            predecessor_alignment_type: Some(AlignmentType::TsStart {
                                jump,
                                ts_kind: self.ts_kind(),
                            }),
                            cost: NodeCost::new(
                                new_cost,
                                HistoryProfile::empty(),
                                GapType::None,
                                CostTable::Secondary,
                            ),
                        }),
                );
            }
            Identifier::Jump12 { coordinates } | Identifier::Secondary { coordinates, .. } => {
                let coordinates = coordinates.into_specific(self.ts_kind());

                // Generate gap-affine successors.
                if coordinates.can_increment_both_secondary(self.end) {
                    let (ca, cb) = self.sequences.secondary_characters(coordinates, self.rc_fn);
                    let is_match = ca == cb;

                    if is_match {
                        if let Some(history) = history
                            .try_extend(AlignmentHistoryOperation::Match, self.history_parameters)
                        {
                            // Match
                            let new_cost = cost;
                            output.extend(std::iter::once(Node::new(
                                Identifier::new_secondary(coordinates.increment_both(1).into()),
                                AlignmentType::Match,
                                new_cost,
                                history,
                                GapType::None,
                            )));
                        }
                    } else {
                        if let Some(history) = history.try_extend(
                            AlignmentHistoryOperation::Substitution,
                            self.history_parameters,
                        ) {
                            // Substitution
                            let new_cost = cost + gap_affine_costs.substitution;
                            output.extend(std::iter::once(Node::new(
                                Identifier::new_secondary(coordinates.increment_both(1).into()),
                                AlignmentType::Substitution,
                                new_cost,
                                history,
                                GapType::None,
                            )));
                        }
                    }
                }

                if coordinates.can_increment_ancestor_secondary(self.end) {
                    if let Some(history) = history
                        .try_extend(AlignmentHistoryOperation::GapInB, self.history_parameters)
                    {
                        // Gap in b
                        let new_cost = cost
                            + match gap_type {
                                GapType::InB => gap_affine_costs.gap_extend,
                                _ => gap_affine_costs.gap_open,
                            };
                        output.extend(std::iter::once(Node::new(
                            Identifier::new_secondary(coordinates.increment_ancestor().into()),
                            AlignmentType::GapB,
                            new_cost,
                            history,
                            GapType::InB,
                        )));
                    }
                }

                if coordinates.can_increment_descendant_secondary(self.end) {
                    if let Some(history) = history
                        .try_extend(AlignmentHistoryOperation::GapInA, self.history_parameters)
                    {
                        // Gap in a
                        let new_cost = cost
                            + match gap_type {
                                GapType::InA => gap_affine_costs.gap_extend,
                                _ => gap_affine_costs.gap_open,
                            };
                        output.extend(std::iter::once(Node::new(
                            Identifier::new_secondary(coordinates.increment_descendant().into()),
                            AlignmentType::GapA,
                            new_cost,
                            history,
                            GapType::InA,
                        )));
                    }
                }
            }
        }
    }

    fn is_target(&self, node: &Self::Node) -> bool {
        node.identifier.coordinates(self.ts_kind()) == self.end.into()
    }
}

impl<Cost: AStarCost> AlignmentContext for Context<'_, '_, '_, Cost> {
    fn target_identifiers(&self) -> impl Iterator<Item = Identifier> {
        [
            Identifier::Jump12 {
                coordinates: self.end.into(),
            },
            Identifier::Secondary {
                coordinates: self.end.into(),
            },
        ]
        .into_iter()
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

impl<Cost: AStarCost> AlignmentNode for Node<Cost> {
    type AlignmentCost = Cost;

    fn predecessor_alignment_type(&self) -> Option<AlignmentType> {
        self.predecessor_alignment_type
    }
}

impl<Cost> Node<Cost> {
    #[inline]
    fn new(
        identifier: Identifier,
        alignment_type: AlignmentType,
        cost: Cost,
        profile: HistoryProfile,
        gap_type: GapType,
    ) -> Self {
        Self {
            identifier,
            predecessor_alignment_type: Some(alignment_type),
            cost: NodeCost::new(cost, profile, gap_type, identifier.cost_table()),
        }
    }
}

impl Identifier {
    /// The cost table that prices the alignment operations from a node with this identifier.
    pub fn cost_table(&self) -> CostTable {
        match self {
            Identifier::Primary { .. } => CostTable::Primary,
            Identifier::Jump12 { .. } | Identifier::Secondary { .. } => CostTable::Secondary,
        }
    }

    pub fn new_primary(coordinates: PrimaryAlignmentCoordinates) -> Self {
        Identifier::Primary { coordinates }
    }

    pub fn new_secondary(coordinates: AnySecondaryAlignmentCoordinates) -> Self {
        Identifier::Secondary { coordinates }
    }

    pub fn coordinates(&self, ts_kind: TsKind) -> AlignmentCoordinates {
        match self {
            Identifier::Primary { coordinates, .. } => coordinates.into(),
            Identifier::Jump12 { coordinates, .. } => coordinates.into_specific(ts_kind).into(),
            Identifier::Secondary { coordinates, .. } => coordinates.into_specific(ts_kind).into(),
        }
    }
}

impl<Cost: Display> Display for Node<Cost> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}", self.identifier, self.cost)
    }
}

impl Display for Identifier {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Primary { coordinates } => write!(f, "P({})", coordinates),
            Self::Jump12 { coordinates } => write!(f, "J({})", coordinates),
            Self::Secondary { coordinates } => write!(f, "S({})", coordinates),
        }
    }
}

impl MulticriteriaDijkstraIdentifier for Identifier {}
