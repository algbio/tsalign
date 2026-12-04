# Planning a bounded template-switch aligner

This draft records a short feasibility discussion for `lib_tsaialign`. Expect substantial revisions after profiling and the first classical baselines.

## Goal and scope

Return a valid, plausible full-length pairwise alignment with an explicit work budget for hard cases. Target performance at 1,024 bp per sequence. Accept longer inputs without a length cutoff at 1,024 bp; good performance beyond the target is a bonus. Classic A* works very well for close pairs, and the anchor-based chainer handles more divergent pairs. Some observed inputs with alignment costs of 50 or more and long dissimilar middles have taken hours. Profile those cases to find where the time goes before choosing what to optimize. Use cost 50 as a benchmark stratum based on a recorded score.

Start with full-length DNA pairs and a shared scoring configuration. Begin with zero or one reverse template switch mutation (TSM) across the ancestor and descendant combinations supported by the chainer. Use four TSMs as a working cap for later experiments and benchmark its effect on runtime and quality.

## Fixed scoring metric

Ship one versioned metric file inside `lib_tsaialign`. Use it by default. When the caller supplies a metric, compare its parsed scoring configuration with the bundled version. Accept an equivalent configuration and return a descriptive error on mismatch before alignment. Use the same metric for scoring, trace validation and benchmark comparisons.

The [v1 metric](../lib_tsaialign/metric-v1.tsa) uses the [chainer default](../lib_ts_chainalign/default_config.tsa) with four changes. The forward events (repeats) RRF, RQF, QRF and QQF have infinite base cost. Reverse template switch mutations (TSMs) retain base cost 2 for all four ancestor/descendant combinations. All remaining chainer settings carry over unchanged.

Acceptance checks:

- Omitted and explicitly equivalent metrics select identical scoring. A changed cost produces a mismatch error.
- Exercise pairs at 1,024 bp and above, including a pair with only one input above the target. Input length alone must not trigger rejection at this threshold.

## Valid output and scoring

Decode to tsalign’s [typed alignment operations](../lib_tsalign/src/alignment_result/alignment_type.rs), including primary and secondary edits and switch entrance and exit operations. Reuse the existing [range checks](../lib_tsalign/src/alignment_geometry.rs), legal transitions, and geometry-aware [scoring and length calculation](../lib_tsalign/src/alignment_result/alignment/template_switch_specifics.rs). Check cursor bounds, allowed offsets, tract length, signed exit gap and primary resumption. Derive matches from the input bases and verify that the alignment reaches both requested endpoints. Recompute the full cost with geometry enabled, then serialize the validated trace using [tsalign’s CIGAR writer](../lib_tsalign/src/alignment_result/alignment.rs).

Keep the exact no-switch alignment as the initial feasible result under the chosen finite primary costs. Return the cheapest complete legal alignment found, including the fallback when the budget expires. Evaluate three outcomes independently: validity under tsalign’s rules, score relative to a reference under the same configuration, and biological or planted event recovery. A lower score can favor a different event than the one that generated the pair.

## Zero and one switch

The zero-switch implementation uses classical gap-affine primary dynamic programming (DP). It stores three costs per prefix and suffix cell, indexed by the incident operation (diagonal, insertion or deletion). The suffix table supports exact traceback. Building both tables takes quadratic time and space and provides interior flank costs for the one-switch search. Reversing a gap run preserves its cost under the base-independent primary gap costs of metric v1. Use compatible boundary states for composition, including the gap state required by the scoring configuration.

For one switch, use those tables to score primary flanks around a secondary alignment. For each secondary endpoint retain multiple legal entry or exit jumps with their primary landing coordinates, offsets, switch kind, boundary state and exact jump cost. The cheapest entry and exit considered independently can be incompatible. Check the combined geometry and score a candidate as its primary prefix, entry jump, secondary alignment, exit jump and primary suffix.

Generate candidates by pairing compatible first and last secondary anchors. Allow an anchor to pair with itself so a single anchor can support a short switch. Bound candidate generation, including in repetitive regions. Use cheap lower bounds where available and delay exact secondary refinement until a candidate warrants the work. Compare endpoint pairs with extending anchors into secondary chains, which can add evidence across interrupted matches at the cost of more proposal work. Measure missed events and overhead for both approaches.

An anchor’s value depends on its partner. If ranking is a bottleneck, explore compact entry and exit embeddings or direct pair scoring using the same candidates. Keep the known jump costs in the exact scoring path.

## Two to four switches

Extend the classical baseline to bounded search. Track completed switches, the current primary coordinates and scoring state, and any open-switch constraints needed for legal continuation, such as kind, entry geometry, and current secondary position. Increment the completed count on a legal exit. Compose switch costs with primary inter-switch bridge costs between compatible landing and departure states. Use the existing [chainer transitions](../lib_ts_chainalign/src/chain_align/chainer.rs) and [gap refinement loop](../lib_ts_chainalign/src/chain_align.rs) as references.

A legal no-switch suffix supplies a feasible completion and therefore an upper bound on the best continuation cost. It is exact for compatible primary states with zero switches remaining. A later switch can lower the cost, so pruning with switches remaining requires a bound valid over those continuations. Compare admissible lower-bound ordering and deterministic lookahead before trying a small shared model conditioned on the remaining switch budget to prioritize states or refinements. Separate models per count are a later experiment.

For cost-based pruning, a total lower bound must be at most the cost of every legal completion represented by the candidate or state, including all permitted switch counts and any pending exact refinements. Certify the incumbent’s cost only if every competing path in the stated graph has been resolved or has an admissible bound at least as high as that cost. State the orientation, anchors, switch cap and other restrictions that define that graph. A certificate on the retained anchor graph applies to its objective and scope. Time cutoffs or hard top-K and beam pruning can miss optima, while exact legal decoding still governs output validity.

## Benchmarks and the learning decision

Compare no-switch DP, refine-all over the same bounded candidate pool, and hand-ranked or pruned search before adding inference. Re-score chainer traces with the shared configuration before comparing reported costs. Use classic A* and small exhaustive cases as references where they finish and their search scope matches the comparison. Record the scope of any optimum and label comparisons against a best-known cost when the optimum is unknown. Use refine-all results to tell whether a gap comes from proposal coverage or candidate ordering.

Hold out the hard real pairs, including the long dissimilar middles. Add synthetic pairs with matched flanks and divergent middles, with and without planted switches. Vary switch count, tract length, edits within the copied tract, repeats and unequal middle lengths. Keep close pairs as a baseline for overhead. Measure end-to-end tail latency and timeouts, candidate counts and generation time, scoring and inference time, refinements and expansions, and cost gaps at matched budgets. Report planted-event recovery with a defined breakpoint tolerance and false calls on no-switch controls. Use the same legality checks for every method.

**Decide whether ML helps.** Profile the classical variants first. If good candidates are present but costly to find or refine in time, benchmark a small learned ranker over the same candidate pool, with training sized for one GPU. Compare quality at equal end-to-end latency and latency at equal quality on held-out data, including inference overhead. Continue with learning only if it improves that trade-off. If the pool itself misses good events, revisit proposal generation first.
