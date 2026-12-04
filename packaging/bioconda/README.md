# Bioconda recipes

Recipes for [bioconda-recipes](https://github.com/bioconda/bioconda-recipes):

| Recipe | Conda package | Contents |
| --- | --- | --- |
| `tsalign/` | `tsalign` | the `tsalign` command line tool |
| `python-tsalign/` | `python-tsalign` | the Python bindings (`import tsalign`, PyPI package `tsalign`) |

The Python package gets its own name because `tsalign` is the CLI (like `igraph` / `python-igraph` on conda-forge).
Both build from the GitHub source tarball of the `tsalign-vX.Y.Z` tag, not from the PyPI sdist.

## Submitting (first time)

The recipes need a release that contains the `LICENSE` file (added after 9.0.0), so submit them for the first
release after 9.0.0. For version `X.Y.Z`:

1. Get the checksum: `curl -sL https://github.com/algbio/tsalign/archive/refs/tags/tsalign-vX.Y.Z.tar.gz | sha256sum`
2. Set `version` and `sha256` in both `meta.yaml` files.
3. Fork [bioconda/bioconda-recipes](https://github.com/bioconda/bioconda-recipes), copy `tsalign/` and `python-tsalign/`
   to `recipes/` of the fork, and open a pull request (one PR with both recipes is fine).
4. When the Bioconda CI is green, comment `@BiocondaBot please add label` to get a review.

## Later releases

The Bioconda autobump bot notices new GitHub releases and opens version-bump pull requests itself.
Only changes to the build (dependencies, build steps) need to be made by hand; keep these copies in sync.
