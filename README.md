# ms_final5

Every figure, table and number in the base-editor manuscript, and the manuscript
itself. `Rscript run_all.R` rebuilds all of it from `data/`.

## Getting the data

`data/` is not in git — 232 MB, and not reproducible from this tree. It is on
Zenodo, [10.5281/zenodo.24613840](https://doi.org/10.5281/zenodo.24613840).

    unzip frozen.zip   -d data/     # data/frozen/   18 tables, 186 MB
    unzip external.zip -d data/     # data/external/ published inputs, 48 MB

`_manifest/zenodo_deposit.md` lists what should be there, with a checksum manifest
per directory:

    for d in data/external/*/; do ( cd "$d" && md5sum -c --quiet CHECKSUMS ); done

## Install

Two sibling R packages, vendored here at pinned commits so this repository is the
whole dependency:

    R CMD INSTALL packages/yeastannot packages/yeastedit

`yeastannot` provides general yeast genomics (GO snapshots, the SGD ORF
classification, the reference annotation); `yeastedit` provides base-editing
mechanism (bystander burden tiers, off-target load, the gene-level fit). Pins and
how to refresh them are in `packages/README.md`. Everything else is CRAN or
Bioconductor; `environment.yml` and `requirements.txt` pin the rest, and
`base_editor_manifest/containers/` has an Apptainer image of the whole environment.

## Run

    Rscript run_all.R                 # analysis, figures, then knit
    Rscript run_all.R --no-knit       # stop before the render
    Rscript run_all.R --figures-only  # skip analysis, rebuild figures and knit
    Rscript run_all.R --only PAT      # only scripts matching regex PAT
    Rscript run_all.R --skip PAT      # everything except scripts matching PAT

`--skip` keeps the existing output of what it skips rather than standing in for it.
The manuscript still reads those tables, so skipping a script whose `results/`
directory is empty gives a document with holes, not a shorter run.

Output is `manuscript.html`, plus `results/` and `figures_final/`.

To check a render against the authored document:

    ./check_against_document.py path/to/draft.pdf

## Layout

    run_all.R       builds everything
    load_frozen.R   opens data/frozen; defines ms_frozen(), ms_external(), ms_results()
    analysis/       the paper's analyses, by topic
    figures/        one script per figure
    _scaffolds/     shared constants and helpers (units, covariates, paths)
    data/frozen/    the inputs every analysis reads. Not in git
    data/external/  vendored published data, never regenerated. Not in git
    freeze/         rebuilds data/frozen from the upstream pipeline
    packages/       vendored yeastannot and yeastedit
    manuscript.Rmd  the manuscript; METHODS.Rmd is included from it

## Self-containment

Nothing under `analysis/`, `figures/` or `_scaffolds/` reads a path outside this
directory. Every input is `data/frozen/` or `data/external/`, which is why a
Zenodo download plus this repository is enough to rebuild the paper.

`freeze/` is the exception and the only code here that reaches into the upstream
pipeline repository. You do not need it to rebuild the manuscript; it exists to
regenerate `data/frozen/` when that pipeline changes.

Nothing enforces this automatically — it is maintained by review, and an external
binary resolved by an absolute path escapes the tree as surely as a data path does.
The same goes for the two vendored packages: they are called by namespace, so no
path check will tell you they are missing.
