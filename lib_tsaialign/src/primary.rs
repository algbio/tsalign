//! Exact primary flank costs. Each cell stores the cheapest path ending in a
//! diagonal, insertion, or deletion, respectively, in the traversal direction.
//! In the reversed table these are the first operations of the forward suffix.
//! Reversing a run preserves its cost because metric v1 has base-independent gaps.

use super::{AlignError, Metric};
use compact_genome::implementation::alphabets::dna_alphabet::DnaAlphabet;
use compact_genome::interface::alphabet::Alphabet;
use generic_a_star::cost::AStarCost;
use lib_tsalign::alignment_result::AlignmentType;

type Base = <DnaAlphabet as Alphabet>::CharacterType;
const DIAG: usize = 0;
const INS: usize = 1;
const DEL: usize = 2;
const INF: u32 = u32::MAX;
type Cell = [u32; 3];

pub(super) struct Table {
    cells: Vec<Cell>,
    width: usize,
}

impl Table {
    pub fn build(
        reference: &[Base],
        query: &[Base],
        metric: &Metric,
        reverse: bool,
    ) -> Result<Self, AlignError> {
        let width = query.len() + 1;
        let size = (reference.len() + 1)
            .checked_mul(width)
            .ok_or(AlignError::TableTooLarge)?;
        let mut cells = Vec::new();
        cells
            .try_reserve_exact(size)
            .map_err(|_| AlignError::TableTooLarge)?;
        cells.resize(size, [INF; 3]);
        cells[0][DIAG] = 0;
        let base = |seq: &[Base], end: usize| seq[if reverse { seq.len() - end } else { end - 1 }];
        let costs = &metric.primary_edit_costs;
        for i in 0..=reference.len() {
            for j in 0..width {
                let k = i * width + j;
                if i > 0 && j > 0 {
                    let edit = costs
                        .match_or_substitution_cost(base(reference, i), base(query, j))
                        .as_u64() as u32;
                    cells[k][DIAG] = cells[k - width - 1]
                        .into_iter()
                        .min()
                        .unwrap()
                        .saturating_add(edit);
                }
                if j > 0 {
                    cells[k][INS] = gap_cost(cells[k - 1], INS, base(query, j), metric).0;
                }
                if i > 0 {
                    cells[k][DEL] = gap_cost(cells[k - width], DEL, base(reference, i), metric).0;
                }
            }
        }
        Ok(Self { cells, width })
    }

    /// Costs by incident operation after consuming these lengths from the
    /// start (prefix table) or end (suffix table) of each requested range.
    pub fn flank(&self, reference_len: usize, query_len: usize) -> Cell {
        self.cells[reference_len * self.width + query_len]
    }

    pub fn end(&self) -> (u32, usize) {
        cheapest(self.flank(self.cells.len() / self.width - 1, self.width - 1))
    }

    /// Trace from the far corner of the reversed table towards its origin,
    /// emitting operations in the order they occur in the input sequences.
    pub fn trace_suffix(
        &self,
        reference: &[Base],
        query: &[Base],
        metric: &Metric,
    ) -> Vec<(usize, AlignmentType)> {
        let (mut i, mut j) = (reference.len(), query.len());
        let mut state = self.end().1;
        let mut runs = Vec::new();
        while i > 0 || j > 0 {
            let k = i * self.width + j;
            let (op, prev) = match state {
                INS => {
                    let base = query[query.len() - j];
                    j -= 1;
                    (
                        AlignmentType::PrimaryInsertion,
                        gap_cost(self.cells[k - 1], INS, base, metric).1,
                    )
                }
                DEL => {
                    let base = reference[reference.len() - i];
                    i -= 1;
                    (
                        AlignmentType::PrimaryDeletion,
                        gap_cost(self.cells[k - self.width], DEL, base, metric).1,
                    )
                }
                _ => {
                    let equal = reference[reference.len() - i] == query[query.len() - j];
                    i -= 1;
                    j -= 1;
                    (
                        if equal {
                            AlignmentType::PrimaryMatch
                        } else {
                            AlignmentType::PrimarySubstitution
                        },
                        cheapest(self.cells[k - self.width - 1]).1,
                    )
                }
            };
            if let Some((count, last)) = runs.last_mut()
                && *last == op
            {
                *count += 1;
            } else {
                runs.push((1, op));
            }
            state = prev;
        }
        runs
    }
}

fn cheapest(cell: Cell) -> (u32, usize) {
    cell.into_iter().zip(0..).min().unwrap()
}

fn gap_cost(mut prev: Cell, state: usize, base: Base, metric: &Metric) -> (u32, usize) {
    let costs = &metric.primary_edit_costs;
    let open = costs.gap_open_cost(base).as_u64() as u32;
    let extend = costs.gap_extend_cost(base).as_u64() as u32;
    for (index, cost) in prev.iter_mut().enumerate() {
        *cost = cost.saturating_add(if index == state { extend } else { open });
    }
    cheapest(prev)
}
