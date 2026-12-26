# Bioconda recipes

Recipes for [bioconda-recipes](https://github.com/bioconda/bioconda-recipes):

| Recipe | Conda package | Contents |
| --- | --- | --- |
| `tsalign/` | `tsalign` | the `tsalign` command line tool |
| `python-tsalign/` | `python-tsalign` | the Python bindings (`import tsalign`, PyPI package `tsalign`) |

The Python package gets its own name because `tsalign` is the CLI (like `igraph` / `python-igraph` on conda-forge).
Both build from the GitHub source tarball of the `tsalign-vX.Y.Z` tag, not from the PyPI sdist.

Both recipes are in Bioconda since 2026-12-26 ([bioconda/bioconda-recipes#72947](https://github.com/bioconda/bioconda-recipes/pull/72947), first version 9.0.1). These copies match the merged recipes.

## Later releases

The Bioconda autobump bot notices new GitHub releases and opens version-bump pull requests itself.
Only changes to the build (dependencies, build steps) need to be made by hand, as a pull request on
bioconda-recipes; keep these copies in sync. Bioconda's linter requires `{{ stdlib('c') }}` next to
`{{ compiler('c') }}`.
