# ms_final5

The manuscript tree, split from the annotation pipeline.

## The contract

**Nothing under `analysis/`, `figures/` or `_scaffolds/` may read a path outside
this directory.** Every input the paper needs is either

- `data/frozen/`   — built by `freeze/`, from the pipeline side of the split
- `data/external/` — vendored published data, never regenerated; not in git (47 MB): deposited on Zenodo with `data/frozen/`

What the deposit contains, with a checksum manifest per source directory, is recorded
in `_manifest/zenodo_deposit.md` — regenerate it with
`_manifest/build_zenodo_manifest.py` whenever an input is added or replaced, since
nothing else in the tree can see `data/` to notice.

`freeze/` is the *only* code here allowed to reach into the parent repo. Run it
once when the pipeline changes; after that this tree builds offline.

Nothing in this repository enforces the rule automatically; it is maintained by
review. Paths are the easy half — an external binary resolved by an absolute
path escapes the tree just as surely, and is not visible to a path check.

### The rule is about paths, not packages

Self-containment stops at the filesystem. The tree also calls two sibling R
packages by namespace, and no amount of path checking will tell you they are
missing:

| package | what it provides here |
|---|---|
| `yeastannot` | general yeast genomics: GO snapshots, the SGD ORF classification, the reference annotation |
| `yeastedit`  | base-editing mechanism: bystander burden tiers, off-target load, the gene-level fit that carries them |

Both are vendored under `packages/` at a pinned upstream commit, so this repository
is the whole dependency. Install with
`R CMD INSTALL packages/yeastannot packages/yeastedit`; see `packages/README.md` for
the pins and how to refresh them. Everything else is CRAN or Bioconductor.

The split between them is the one that matters when deciding where a function
goes: **`yeastannot` knows nothing about base editors, `yeastedit` knows nothing
about this manuscript.** A helper that encodes a choice *this paper* made — which
covariates every adjusted test controls for, say — stays in `_scaffolds/`, so a
reader can see the paper's methods without installing a dependency.

## Why the split

In ms_final4, 143 scripts ran and 114 of them read a path outside the manuscript
tree: 71 into the session cache, the rest into raw data, reference annotation,
feature tables, and two other analysis trees. The dependency was ~27 GB and the
boundary between "annotating variants" and "analysing the screen" was not
expressible. Here it is one directory.

The cache tier is narrower than its size suggests. Across the whole tree 97
scripts read `data/cache`, and 91 of them read one file, `cbe_df.qs`.

## What crosses the line, and what was done about it

| was | now |
|---|---|
| session cache, 10 files, 0.7 GB, read by 97 scripts | 8 frozen tables, 162 MB (`freeze/01`) |
| GFF + txdb under `data/yeast_ref`, read by 9 scripts | the two files vendored, 6.8 MB (`freeze/02`) |
| 7 feature tables, ~690 MB, for 7 scripts | precomputed extracts (`freeze/03`) |
| 26 GB 1011-genomes VCF | one frozen zygosity extract, 4.2 MB (`freeze/05`) |
| glucose arm read from `results/06_fluconazole_081626/` | frozen (`freeze/04`) |
| `rnafold_ncrna`, `08_plate_imaging` outputs | frozen (`freeze/04`) |
| published xls/fasta read from repo root | vendored to `data/external/` |
| `devtools::load_all()` over 85 R/ files | 2 sibling packages, `yeastannot` and `yeastedit` |

## Layout

    freeze/        builds data/frozen from the pipeline. Touches the parent repo.
    data/frozen/   the handoff. Not in git; rebuild with freeze/00_freeze_all.R
    data/external/ vendored published data. Not in git: Zenodo.
    _scaffolds/    shared constants and helpers (units, covariates, paths)
    analysis/      the paper's analyses
    figures/       one script per figure
    load_frozen.R  replaces analysis/00_setup/load_data.R
