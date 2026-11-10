# Vendored upstream packages

The analysis tree calls into two R packages that are not on CRAN: `yeastannot` and
`yeastedit`. They live upstream in their own repositories. Their sources are copied
here so that **this repository is the whole dependency**, and so that the version the
manuscript was built against is fixed by this repository's own history rather than by
whatever happens to be installed.

| package | upstream | pinned commit | what the tree uses it for |
|---|---|---|---|
| `yeastannot` | `git@github.com:theboocock/yeastannot.git` | `4312254f5ae22c9ac093143904764c2cfc00fd9a` (2026-11-03) | `load_sgd_orf_status`, the pinned GO annotation snapshot, the R64-5-1 reference tables under `inst/extdata/` |
| `yeastedit` | `git@github.com:theboocock/yeastedit.git` | `47ade46224ddf5bdb340648ab7dc476a794de5e2` (2026-11-03) | `attach_tiered_burden_z`, `attach_offtarget_flags`, `fit_gene_level_with_controls` |

`yeastedit` consumes a guide array designed elsewhere (`crispr_designer`) and
recomputes the variants actually installed; it does not design the array.

## Installing

    R CMD INSTALL packages/yeastannot
    R CMD INSTALL packages/yeastedit

`_manifest/check_selfcontained.R` will then see both as installed packages. They are
reached by `::`, never by path, which is why vendoring them here does not violate the
self-containment rule — see "The rule is about paths, not packages" in `README.md`.

## What is and is not here

Only the files those repositories track: `R/`, `man/`, `inst/`, `NAMESPACE`,
`DESCRIPTION`. Their own `data/` and `results/` directories are build products and are
gitignored upstream, exactly as `results/` is here.

## Updating

These are copies, not submodules, so they do not update themselves. To refresh one:

    git -C <upstream> archive HEAD | tar -x -C packages/<name>

and update its commit in the table above in the same commit, or the pin is a lie.
