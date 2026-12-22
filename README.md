# Genome-scale base editing reveals the functional effects of variants in yeast

This repository contains the manuscript and analysis code for a genome-wide base-editing screen in *Saccharomyces cerevisiae*. To look up a guide or variant, download the supplementary workbook and the full tables for S5 (guide array) and S13 (variants by condition) from the [Zenodo record](https://doi.org/10.5281/zenodo.24613840).

To reproduce the figures and tables, start with the processed data and run the workflow below. For the experimental methods, read [METHODS.Rmd](METHODS.Rmd).

## Download the analysis data

Download these four files from Zenodo into the root of a fresh checkout. The first two contain the processed screen tables and supporting datasets. The other two contain the Sanger traces used to check individual edits. [Download files](https://doi.org/10.5281/zenodo.24613840)

To check the downloads, take `CHECKSUMS` from the same record and run `sha256sum -c --ignore-missing CHECKSUMS` before extracting. It reports `OK` for each file present and ignores the rest of the record.

```sh
mkdir -p data/external/sanger
unzip -q frozen.zip -d data
unzip -q external.zip -d data
unzip -q table_S8_sanger_traces.zip -d data/external/sanger
unzip -q table_S16_sanger_traces.zip -d data/external/sanger
mv data/external/sanger/table_S8_sanger_traces data/external/sanger/ab1
mv data/external/sanger/table_S16_sanger_traces data/external/sanger/nov0326_ipl1_hdr
```

After extraction, `data/frozen/cbe_df.qs` holds the main screen table. Keep the run directories inside `sanger/ab1/` intact. The genotyping analysis uses their names to identify samples sequenced more than once.

## Set up the software

Use R with the CRAN and Bioconductor packages listed in [requirements.txt](requirements.txt), and install Pandoc to render the manuscript. Install the two project-specific R packages from GitHub in R:

```r
install.packages("remotes")
remotes::install_github("theboocock/yeastannot")
remotes::install_github("theboocock/yeastedit")
```

For a full build, the Python environment also needs the project's `primer3_panel` source directory alongside this checkout. The [Conda environment](environment.yml) installs it from `../primer3_panel` along with PyMOL and the tools for writing the supplementary workbook. With that directory in place, run the following from the manuscript repository:

```sh
conda env create -f environment.yml
conda activate ms_final5
export MS5_PYMOL=pymol
```

The Zenodo record also includes the Apptainer image used for the project. The [build manifest](https://github.com/theboocock/base_editor_manifest) records the package revisions used for the paper and describes how to run the container with its companion packages.

## Reproduce the manuscript

From the repository root, run:

```sh
Rscript run_all.R
```

Open `manuscript.html` to read the rendered paper or `supplementary_tables.xlsx` to browse the tables. The workflow writes the main and supplementary figures to `figures_final/` and the numerical results to `results/`.

| If you want to… | Run |
|---|---|
| Rebuild the analyses, figures, and workbook without rendering the paper | `Rscript run_all.R --no-knit` |
| Redraw the figures and render the paper after a complete run | `Rscript run_all.R --figures-only` |
| Redraw just Figure 1 using existing results | `Rscript run_all.R --only 'figures/main/figure1[.]R$' --no-knit` |
| Compare the rendered prose and numbers with a reference PDF | `./check_against_document.py path/to/draft.pdf` |

The `--only` and `--skip` options match script paths by regular expression. Partial runs reuse earlier outputs, so run the full workflow first if you need to render the whole paper.

## Trace a result back to the reads

Start with the relevant figure script in [figures/](figures/) or the passage in [manuscript.Rmd](manuscript.Rmd). The scripts in [analysis/](analysis/) produce the result tables they read. To trace one of the frozen inputs farther upstream, see [freeze/](freeze/) and the [input inventory](https://github.com/theboocock/base_editor_manifest/blob/master/INPUTS.md).

Upstream, [screenprep](https://github.com/theboocock/screenprep) turns sequencing reads into barcode counts. [screenfit](https://github.com/theboocock/screenfit) estimates guide fitness effects from those counts and combines the two discovery screens. The [build manifest](https://github.com/theboocock/base_editor_manifest) shows how those estimates are joined to the variants inferred by yeastedit and annotated by yeastannot.
