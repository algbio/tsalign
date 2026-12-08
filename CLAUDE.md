# CLAUDE.md

Guidance for Claude Code when working in this repository.

## Working style

- **Hand off longer work to agents.** If a task takes more than a handful of tool calls
  (investigations across many files, long test runs, implementing and testing a feature, triaging issues, ...),
  delegate it to a subagent (or run it in the background) so that the main session stays responsive
  for the user. Give the agent a self-contained brief (goal, relevant files, constraints such as "do not commit"),
  and review its result before reporting or committing it.
- **Agents that change code work in their own git worktree** (`isolation: "worktree"`), so that concurrent agents
  and the main session do not see each other's (temporary) edits or mix them into commits.
  The agent commits on its worktree branch; review the result and merge or cherry-pick it.
  Agents that only read and investigate can use the shared working tree.
  Commit everything an agent needs before starting it, since a worktree only contains committed code.
  New worktrees are created from `main`, not from the current branch, so tell the agent to first
  `git reset --hard <current branch>` in its (unchanged) worktree. Worktrees live in `.claude/worktrees/` (gitignored).
- Long-running commands (e.g. the end-to-end tests, release builds) should run in the background.
- Temporary files (scratch data, logs, prototypes) go into `tmp/` in the repository root, which is gitignored.
  Never use the system `/tmp` (this is a shared server).
- Commit or push only when asked.
  Commit messages are a short imperative summary line ending with a period, followed by an explanatory body.
- Failing tests that document real bugs stay failing; do not mark them `#[ignore]` or weaken them to make CI green.

## Project overview

Rust workspace for aligning two DNA sequences while allowing for template switch mutations (TSMs, four-point model).

| Crate | Purpose |
| --- | --- |
| `lib_tsalign` | Classic aligner: A* over the full template switch alignment graph (exact). Also the alignment/result types and the `.tsa` config format. |
| `lib_ts_chainalign` | tschainalign: anchor (k-mer) based chaining aligner with precomputed lower bounds; supports inexact anchors (`max_anchor_mutations`). |
| `tsalign` | CLI (`tsalign align`, `tsalign preprocess`, `tsalign show`). |
| `lib_tsshow` | Visualisation of alignments (`tsalign show`). |
| `seed_chain` | Seed chaining utilities. |
| `python_bindings` | Python bindings (published to PyPI as `tsalign`). |
| `tsalign-tests` | Integration and end-to-end tests of the CLI. |

Configs are directories with a `config.tsa` (see `sample_tsa_config/`, `test_files/config/*`).
tschainalign uses only reverse TSMs; `test_files/config/chainalign` is the standard config for it.
Without `-c`, the CLI and the Python bindings use built-in defaults embedded from `lib_tsalign/default_config.tsa`
(equal to `sample_tsa_config`) and `lib_ts_chainalign/default_config.tsa` (equal to `test_files/config/chainalign`);
unit tests check that the copies stay equal.
Test inputs are pair fasta files in `test_files/`.

## Building and running

```sh
cargo build                                    # debug
cargo run --release -- align -p test_files/twin_a.fa
cargo run --release -- align --alignment-method a-star-chain-ts -c test_files/config/chainalign \
    --alphabet dna -k 9 --max-anchor-mutations 1 --cache-directory tmp/cache -p <pair.fa>
```

- tschainalign caches preprocessed lower bounds as `.tsc` files; always pass `--cache-directory`
  (otherwise they land in the working directory). `tsalign preprocess -k K --max-anchor-mutations M <max_length>`
  precomputes them; it writes nothing for `max_n < k`.
- The `e2e` cargo profile is release with debug assertions and overflow checks.

## Testing

```sh
cargo test -p lib_tsalign                      # run in debug: a should_panic test needs debug assertions
cargo test -p lib_ts_chainalign
cargo test --no-fail-fast -p tsalign-tests     # end-to-end tests, ~10 minutes; run in the background
cargo clippy --workspace --all-features --tests
cargo fmt --check
```

- CI (`.github/workflows/ci.yml`) uses `RUSTFLAGS=-Dwarnings`, so clippy warnings fail the build.
  The end-to-end tests run in the separate job `rust_e2e_test`.
- Use `--no-fail-fast` for multi-binary test runs, otherwise cargo stops after the first failing test binary.
- End-to-end tests of tschainalign (`tsalign-tests/tests/chain_*.rs`, harness in `chain_common/mod.rs`) build the
  `tsalign` binary with the `e2e` profile and check each result against independent oracles
  (recomputed cost with lib_tsalign, classic aligner with and without TSMs, invariance of TSM-free costs over k and
  max anchor mutations, monotonicity, symmetry, and for inexact anchors the chain cost of a run without pruning
  dominated anchors, `--anchor-pruning none`; and for `--anchor-pruning inexact`, that it succeeds and does not decrease the chain cost). Failing inputs are written to `target/tsalign-e2e/failures/`.
  Environment variables: `TSALIGN_E2E_SEED`, `TSALIGN_E2E_RANDOM_CASES`, `TSALIGN_E2E_TIMEOUT_SECS`.
- Visualisation (`lib_tsshow`, `tsalign show`): `cargo test -p lib_tsshow` runs unit tests, snapshot tests
  (`tests/snapshots.rs`), structural SVG checks (`tests/svg_structure.rs`) and property tests with random alignments
  (`tests/fuzz.rs`; `TSSHOW_FUZZ_SEED`, `TSSHOW_FUZZ_CASES`; known unfixed panics are listed in `KNOWN_BUGS`).
  The inputs are alignment fixtures in `lib_tsshow/tests/fixtures`, created by both aligners with
  `lib_tsshow/tests/fixtures/generate.sh` and committed, so that aligner changes do not change the snapshots.
  The snapshots (`lib_tsshow/tests/snapshots`, plain text and SVG with the embedded fonts replaced by a placeholder)
  are updated deliberately with `TSSHOW_BLESS=1 cargo test -p lib_tsshow --test snapshots`; review their diff.
  On a mismatch, the actual output is written to `<target>/tmp/tsshow-snapshots/`.
  The end-to-end tests of `tsalign show` are in `tsalign-tests/tests/show.rs`, the Python smoke tests of
  `viz_template_switches()` in `python_bindings/tests/test_viz.py`.
- The windowed min mutations lower bound (`--inexact-chaining-lower-bound windowed-min-mutations`, #224) is the default
  for `--max-anchor-mutations >= 2` (`max-match-run` for 1, or if wmm does not support k / m); the default is resolved in
  one place, `InexactLowerBoundKind::default_for` / `ChainingLowerBoundConfig::new` in `lib_ts_chainalign/src/config.rs`,
  which the CLI and the Python bindings use. Its lower bound tables
  (`chaining_lower_bounds/gap_affine/windowed_min_mutations_algo.rs`) and its gap filling
  (`gap_fill/windowed_min_mutations/`) are multicriteria Dijkstras with a `ParetoPruneList`. Their nodes store the
  alignment history as a `HistoryProfile` (`alignment_history/profile.rs`) in the cost; the cost and its domination
  relation are shared (`alignment_history/profile_cost.rs`). The cost also stores the `CostTable` (primary or
  secondary gap costs) that prices the node's next operation, set from the identifier; `NodeDomination` holds the
  gap penalties per table (`NodeDomination::new`; single-table searches use `new_single`). The random tests
  `costs_match_search_without_domination` compare each aligner against a plain search without domination
  (`gap_fill/windowed_min_mutations/pareto_search/reference.rs`).
- The max-match-run lower bound tables (`chaining_lower_bounds/gap_affine/max_match_run_algo.rs`) and gap filling
  (`gap_fill/max_match_run/`) are multicriteria Dijkstras over (alignment cost, match run) with a plain
  `ParetoPruneList` (`alignment_search::PruneList`, key = (cost, match run); the gap type is in the identifier, so the
  domination needs no gap costs). Their random tests against a search without domination are
  `costs_match_search_without_domination` in `gap_fill/max_match_run/*/tests.rs` and
  `max_match_run_matches_search_without_domination` in `chaining_lower_bounds/gap_affine/tests.rs`
  (reference: `gap_fill/max_match_run/alignment_search/reference.rs`).
- The classic aligner's `lower_bound` chaining strategy (`LowerBoundChainingStrategy`) is disabled in the CLI, the
  Python bindings and the public `Aligner` API (#248: too expensive, chain lower bound 0 in practice). Its code and its
  lib-internal tests (`lib_tsalign/src/aligner/configurable/tests.rs`, via a `#[cfg(test)]` selector variant) are kept.
- The classic aligner's A* nodes store sequence positions as `Coordinate = u16` and offsets as `CoordinateOffset = i32`
  (`lib_tsalign/src/aligner/coordinates.rs`, #296), so it rejects sequences longer than 65535 characters
  (`AlignerError::SequenceTooLong`, checked in `template_switch_distance_a_star_align`); the limit applies to the whole
  sequences, not the range. Nodes store the compact `EdgeType` (`aligner/edge_type.rs`), which is converted to
  `AlignmentType` when backtracking. `node_sizes` in `lib_tsalign/src/tests.rs` pins the node size (64 bytes).

## GitHub

- Repository: `algbio/tsalign`. Feature branches are named `<issue number>-<slug>`.
- The installed `gh` is old (2.4.0): `gh issue view` fails (deprecated Projects classic) and `gh issue close` has no
  `--comment`. Use `gh api repos/algbio/tsalign/issues/<n>` (and `.../comments`) instead.
- Releases: each release PR adds a `## X.Y.Z` section with the release notes to `CHANGELOG.md` (newest first).
  dist (`release.yml`) uses it as the text of the GitHub release, above the install/download section
  (see `python_bindings/BUILD.md`).
