# Changelog

Release notes of the tsalign workspace (all crates and the Python package `tsalign` share one version).
Each release adds a `## X.Y.Z` section at the top; the text of the GitHub release is generated from it.
This file starts at 9.0.0; older versions have no release notes besides the commit history.

## 9.0.1

A lockstep patch release of all crates (`seed_chain`, `lib_tsalign`, `lib_ts_chainalign`, `lib_tsaialign`,
`lib_tsshow`, `tsalign`, and the Python package `tsalign` / crate `py_lib_tsalign`), all at version 9.0.1.

**9.0.1 is 9.0.0 plus release packaging and one small API relaxation (#317).** Nothing changes in the aligners,
the CLI options or the Python API that you can use.

**9.0.0 was not released on PyPI, and it has no GitHub release.** Its wheels still contained debug info
(~1.1 GB per release), so the upload hit the PyPI project size limit. If you use the Python package, you go straight from **8.0.0 to 9.0.1**, so all of the [9.0.0 changes](https://github.com/algbio/tsalign/blob/main/CHANGELOG.md#900) apply to you. 9.0.0 is on
crates.io.

### Changes since 9.0.0

- **Small Python wheels** (#313, #315). The wheels are built with `maturin --strip`, which shrinks them from
  ~31–55 MB to ~2 MB (the Linux ones). A new CI check fails if a wheel or the sdist is larger than 10 MB, and
  the PyPI upload uses `--skip-existing`, so a failed upload can be resumed.
- **GitHub Releases with prebuilt binaries** (#312, #314). Each release now has a GitHub release with
  - static `tsalign` binaries for Linux (x86_64, aarch64), binaries for macOS (Apple Silicon, Intel) and
    Windows (x86_64), built with a profile without debug info (`[profile.dist]`);
  - shell and PowerShell installers, sha256 checksums and GitHub build attestations;
  - the same Python wheels and sdist that went to PyPI.

  Install with `curl --proto '=https' --tlsv1.2 -LsSf https://github.com/algbio/tsalign/releases/latest/download/tsalign-installer.sh | sh`,
  or `cargo binstall tsalign`, which now downloads the prebuilt binary instead of compiling.
- **Citation and license** (#314): a `CITATION.cff` (GitHub's "Cite this repository"; Zenodo archives each GitHub
  release with a DOI) and a `LICENSE` file (BSD-2-Clause, as before). The crates' `repository` link now points
  to https://github.com/algbio/tsalign.
- **Bioconda recipes** (#314) for `tsalign` (the CLI) and `python-tsalign` (the Python bindings) in
  `packaging/bioconda/`. They will be submitted to Bioconda for this release.
- **lib_tsalign: unnecessary `Cost: From<u64>` bound removed** (#317). `template_switch_distance_a_star_align` and the
  `AlignmentResult::{extend_beyond_range_without_increasing_cost, compute_ts_uncertainty_ranges}` no longer require it, so they work
  with more cost types. Existing code compiles unchanged.
- **tsaialign** (#308, closes #307): `lib_tsaialign` now computes the exact zero-template-switch (gap-affine)
  alignment under metric v1, as the base of the planned one-switch search. **The aialigner is still not
  usable from the frontends.** `tsalign align --alignment-method tsaialign` still exits with "The aialigner is
  still under development.", and `tsalign.align(..., method="tsaialign")` still raises `NotImplementedError`.
  - `lib_tsaialign` API change: `align`/`align_in_range` return the zero-switch alignment instead of
    `AlignError::NotImplemented`. That variant is replaced by `Sequence`, `TableTooLarge` and `CostOverflow`.
    The crate is experimental and its API unstable, so this ships in the lockstep patch release.

### Upgrade notes

- From 9.0.0: no changes needed.
- From 8.0.0 (all PyPI users): read the [9.0.0 notes](https://github.com/algbio/tsalign/blob/main/CHANGELOG.md#900). In short, results with default costs change, some
  options that were silently ignored are now errors, the classic aligner accepts at most 65,535 characters per
  sequence, and the Rust module paths changed.

## 9.0.0

A coordinated major release of all crates (lockstep version 9.0.0, like 8.0.0):
`seed_chain`, `lib_tsalign`, `lib_ts_chainalign`, `lib_tsaialign` (new), `lib_tsshow`, `tsalign`,
and the Python package `tsalign` (crate `py_lib_tsalign`).
Changes since 8.0.0 (PRs #262–#310).

### Highlights

- **Classic aligner uses much less memory.** A* nodes shrink from 144 to 64 bytes (#306) and live
  in generic_a_star's arena instead of individual boxes (#295); buffers are reused (#288) and the
  binary uses jemalloc (#292). Peak memory on typical inputs is about a third of 8.0.0
  (e.g. twin_100_gap10: 1.67 GB → 0.53 GB) at about the same or better speed.
  - **New input limit:** the classic aligner accepts sequences of at most 65,535 characters
    (after removing gap/skip characters). Longer inputs are rejected with a clear error
    (`AlignerError::SequenceTooLong`; CLI exit code 1, Python `ValueError`) that points to
    tschainalign (`--alignment-method a-star-chain-ts` / `tsalign.ChainAligner`).
  - **Arena index option:** `--arena-index u32|u64` (CLI), `arena_index="u32"|"u64"` (Python),
    `Aligner::set_arena_index` / `AlignmentPerformanceParameters::arena_index` (Rust). The default
    `u32` allows up to 2^32 − 1 nodes; a full arena is a clear error
    (`AStarError::ArenaFull`, Python `tsalign.ArenaFullError`) instead of a panic.
- **Input validation instead of panics** (#271, closes #249). The library APIs of both aligners
  check characters, ranges, sequence lengths and settings and return errors; Python raises
  `ValueError` instead of `PanicException`. The CLI rejects options that the chosen alignment
  method would silently ignore (e.g. tschainalign options with the classic aligner, `--ts-*` with
  `--no-ts`). **Scripts that pass such options now fail and must drop them.**
- **Visualisation fixes** (`tsalign show`, `lib_tsshow`, `viz_template_switches()`): a full test
  suite (#282) with ten bug fixes (panics on TSs at the sequence end, forward TSs against hidden
  characters, `-z`, `-e`, missing files; headers written to stdout; logging to stdout), and fixes
  for the plain text panic with negative anti-descendant gaps (#289, #284), the SVG panic for
  overlapping forward TSs (#290, #285), and wrong SVGs/panics for consecutive TSs that jump back
  in the anti-descendant (#291, #286).
- **tschainalign: windowed-min-mutations (wmm) lower bound is back and the default for
  `--max-anchor-mutations >= 2`** (#297, #298, #299, #302). wmm lower bounds and gap filling now
  use Pareto pruning (multicriteria-dijkstra 0.2.0) and are 5–250× faster than the old wmm, and up
  to 7× faster than max-match-run at m ≥ 2. For m ≤ 1 (or parameters wmm doesn't support:
  k > 127 or m > 3) the default stays max-match-run. An explicit `--inexact-chaining-lower-bound`
  always wins. Cache files are now named by the resolved lower bound (`-wmm-`/`-mmr-`).
- **Built-in default configs** (#283, closes #280; #276). Without `-c`, the CLI and Python use
  configs embedded in the crates (`lib_tsalign::config::DEFAULT_CONFIG_TSA` = `sample_tsa_config`,
  `lib_ts_chainalign::costs::DEFAULT_CONFIG_TSA` = `test_files/config/chainalign`), independent
  of the working directory. **Behaviour change:** `TemplateSwitchConfig::default()` (and therefore
  library `Aligner::new()` and Python `Aligner()` / `tsalign.align()` without costs) now uses the
  values of `sample_tsa_config`, which differ from 8.0.0's hard-coded defaults (forward TS base
  costs 3/2/2/3 instead of 40, different length / anti-descendant-gap costs, secondary edit costs
  8/9/2 instead of 2/3/1, N substitutions free). Pass a config explicitly to keep old results.
- **Classic aligner `lower_bound` chaining strategy disabled** (#262, closes #248): its
  precomputation grew with ~n^4.8 and the bound was 0 in practice. `--ts-chaining-strategy
  lower-bound` is rejected by the CLI, Python raises `ValueError`, and the library variant is
  test-only. The code is kept dormant.
- **Experimental `lib_tsaialign`** (#301, #304, #305, #310): a new crate with the fixed tsaialign
  v1 scoring metric and an `align` entry point that validates the metric and then returns
  `AlignError::NotImplemented`. **No aligner is implemented yet.** Selecting it
  (`tsalign align --alignment-method tsaialign`, `tsalign.align(..., method="tsaialign")`) exits
  with an error / raises `NotImplementedError` before reading inputs. It is published only because
  `tsalign` and the Python bindings depend on it.

### Per crate

#### lib_tsalign (breaking)
- **Module layout flattened** (#266): `lib_tsalign::a_star_aligner` is gone.
  `a_star_aligner::alignment_result` → `alignment_result`, `a_star_aligner::alignment_geometry`
  → `alignment_geometry`, `a_star_aligner::template_switch_distance::{Node, Context, Identifier,
  GapType, TemplateSwitch*, strategies, context, display, lower_bounds}` → `aligner::…`,
  `AlignmentType`/`TSMUncertaintyRange*` → `alignment_result::…`,
  `configurable_a_star_align::{Aligner, *Selector}` → `aligner::configurable::…`
  (`Aligner` also as `lib_tsalign::Aligner`), `allow_ts_14_out_of_range` → `aligner::ts_14_out_of_range`.
- **Single-implementation generics removed** (#268): traits `AlignmentContext` and
  `IAlignmentType` are gone (their methods are inherent); `AlignmentResult<AlignmentType, Cost>`
  → `AlignmentResult<Cost>`, `Alignment<AlignmentType>` → `Alignment`, and the alignment
  iterators lose their type parameter.
- **`Result` return types** (#271, #295, #306): `Aligner::align` / `align_sequences` return
  `Result<AlignmentResult, AlignerError>` (`AlignerError` covers input errors, `Search(AStarError)`
  and `SequenceTooLong`); `AdditionalExplicitTSMStartsAndEnds::new` returns errors. New
  `AlignmentRange::validate`, `Aligner::validate_settings`, `error::sequence_from_ascii`.
- New `Aligner::align_sequences` (lower-level entry point used by the CLI), `set_force_label_correcting`,
  `set_arena_index`; optional `clap` feature for the selector enums (#267).
- **Flanks removed** (#277, closes #275): the flank fields of `TemplateSwitchConfig` and the
  `PrimaryFlank*` alignment types are gone. Old config files with zero flank lengths still parse
  (with a warning); non-zero flank lengths are rejected (`Error::NonZeroFlankLength`).
- `AlignmentStatistics` gains `exceeded_iteration_limit` and `chain_statistics` (tschainalign).
- Memory: #288, #295, #306 (see Highlights). Depends on generic_a_star 9 (its types appear in the
  public API).

#### lib_ts_chainalign (breaking)
- **Internals no longer public** (#264): `alignment`, `alignment_history`, `anchors`,
  `chaining_cost_function`, `panic_on_extend` and the gap-filling modules (renamed
  `max_match_run_chaining`/`windowed_min_mutation_chaining` → crate-private `gap_fill::…`) are
  crate-private; `chain_align::{align, choose_closed_list}` too. The public API is `align`,
  `align_with_limits`, `validate_sequences`, `preprocess`, `cache`, `config`, `costs`, `dna_rc_fn`, `chain_align::{limits,
  performance_parameters}` and `chaining_lower_bounds::ChainingLowerBounds`.
- **Limits** (#270, closes #259): `align_with_limits` with `AlignmentLimits { cost_limit,
  iteration_limit }` (inclusive cost limit on the chain cost; iteration limit on chaining rounds).
- **Validation** (#271): `preprocess` and `align` return `Result`; new `validate_sequences`,
  `ChainingLowerBounds::{try_new, max_n}`; corrupt cache files are I/O errors.
- **Anchor pruning** (#273): `AlignmentPerformanceParameters::prune_dominated_anchors` is replaced
  by `anchor_pruning: AnchorPruning { None, Exact, Inexact }` and `inexact_pruning`
  (switchable inexact pruning rules). New `arena_index` field (#295).
- **Default costs** (#276, #283): `costs::DEFAULT_CONFIG_TSA`. New public module `cache` (#274).
- **wmm**: history profile (#281, #294), Pareto lower bound (#297), Pareto gap filling (#298),
  re-enabled and default for m ≥ 2 (#299); max-match-run uses `ParetoPruneList` (#302).
  `InexactLowerBoundKind::default_for`, `InvalidChainingLowerBoundConfig` is a thiserror error.
- `CostConversionError::NonZeroFlankLength` removed (#277).
- Performance: #272 (cost function initialisation), #287 (inlining, one codegen unit), #288.

#### lib_tsshow (breaking)
- `TSShow` loses its alignment-type parameter (#268).
- New error variants `NoTsAlignmentHasTemplateSwitches` and `NoTsAlignmentHasDifferentSequences`
  (#282) instead of panics/wrong output.
- Bug fixes #282, #289, #290, #291 (see Highlights).

#### lib_tsaialign (new, experimental)
- See Highlights. Published at 9.0.0 to keep the workspace in lockstep; its version number says
  nothing about maturity. The API is unstable.

#### seed_chain
- No API changes (cargo-semver-checks: no update required); bumped to 9.0.0 for the lockstep
  release and generic_a_star 9.

#### tsalign (CLI)
- Options grouped by aligner in `--help` (#265); `--cost-limit` is a common option; new
  `--iteration-limit` (#270), `--anchor-pruning`, `--inexact-pruning-rules`,
  `--exact-overlap-diagonal-distance` (#273; `--no-anchor-domination-pruning` is a deprecated
  alias), `--arena-index` (#295), `--alignment-method tsaialign` (reports "not implemented").
- Options ignored by the chosen method are errors (#271); invalid inputs are errors, not panics.
- Without `-c`, uses the embedded defaults (#276, #283).
- `--ts-total-length-strategy none` is always available; the cargo features
  `strategy_total_length_none`/`strategy_total_length_maximise` are removed (#267).
  `--ts-node-ord-strategy` is a hidden no-op.
- jemalloc global allocator (default feature `jemalloc`, not on Windows) (#292, #300).
- `tsalign show` logs to stderr and reports missing/invalid files as errors (#282).
- Library part of the crate: `align::cli`, `preprocess::cli` take an extra argument,
  `util::infer_tschain_max_n` moved to `lib_ts_chainalign::cache` (#274).

#### Python (`tsalign` on PyPI)
- New `tsalign.ChainAligner` exposes tschainalign, also via `tsalign.align(..., method="a-star-chain-ts")`
  (#274), with built-in default costs `tsalign.CHAIN_ALIGNER_DEFAULT_COSTS` (#276).
- `Aligner()` without costs uses the `sample_tsa_config` values (#283, see Highlights).
- Invalid inputs raise `ValueError` instead of `PanicException` (#271); sequences > 65,535
  characters raise `ValueError` for the classic aligner (#306).
- `arena_index` parameter and `tsalign.ArenaFullError` (#295).
- `chaining_strategy="lower_bound"` raises `ValueError` (#262).
- `method="tsaialign"` raises `NotImplementedError` (#305, #310).
- `viz_template_switches()` gets the lib_tsshow fixes.

### Dependencies
- generic_a_star 8.0 → 9.0.1 (arena node storage with u32/u64 indices, buffer reuse, inlined cost arithmetic; minimum raised to 9.0.1), multicriteria-dijkstra 0.2.0
  (new), inexact-alignment-anchors 3.0.0, tikv-jemallocator (tsalign binary only).

### Upgrade notes
- Rust users: update module paths (#266, #268), handle `Result` from `align`/`preprocess`,
  replace `prune_dominated_anchors` with `anchor_pruning`, drop flank fields.
- CLI users: remove options that the chosen method ignores; drop `--ts-chaining-strategy lower-bound`;
  remove non-zero flank sections from configs; pass `-c` explicitly if you relied on the
  working-directory `sample_tsa_config` (now embedded, same values).
- Library/Python users relying on default costs: results change (new defaults = `sample_tsa_config`).
- Classic aligner inputs longer than 65,535 characters: use tschainalign.
