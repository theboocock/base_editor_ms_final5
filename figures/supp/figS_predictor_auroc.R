## Supplementary figure — the eight predictors of nonsynonymous depletion, as AUROC with
## DeLong intervals, essential against non-essential genes.
##
## The constraint paragraph names eight predictors, reports that all eight are associated
## with depletion in the expected direction, and then quotes a single pair of numbers
## (ESM1b and amino-acid diversity at 0.72 in essential genes). This figure is the rest
## of that sentence: the other six, the non-essential stratum the text does not walk, and
## the intervals that say which gaps are real.
##
## The panel file already existed and was orphaned. figures/panels/figS_predictor_auroc.R
## was written 2026-09-28 against results that are still current, but nothing sourced it
## -- it was ported out of a Figure 2 that was rebuilt, and never given a new home. Its
## own header still says it needs one. Nothing in it is changed here; this driver only
## renders it.
##
## AUROC, not a rate. Several of these predictors saturate -- phyloP's top quartile is one
## tied value -- so a top-bin rate measures where the bin edge fell as much as it measures
## the predictor. The panel header carries the longer version of this argument.
##
## Reads:  results/07_coding_biology/04_predictor_auroc/auroc.csv
##           (via the panel; 8 predictors x 3 strata, DeLong CIs, BH-adjusted MWU)
## Output: the manuscript-numbered predictor_auroc figure in figures_final/supplementary/.

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("figures/_setup.R")
source("figures/supplementary.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
setDTthreads(1)


for (f in c("figS_predictor_auroc.R", "figS_predictor_joint.R"))
  source(panel(f))

## Two panels, one row, and the pairing is the point: A is each predictor's own
## discrimination, B is how much of it survives with the other seven in the model. The
## constraint paragraph makes both claims in consecutive sentences and previously cited
## a figure for the first and a `table SX` placeholder for the second.
##
## Side by side on one shared column of names. Both panels are predictor-by-stratum over
## the same eight rows, so B takes A's factor levels (it reads them from A's own
## auroc.csv) and draws no y axis text of its own. Stacked, the names were printed twice
## and the figure ran to 6 in tall; this way a reader tracks one predictor straight
## across -- how well it separates depleted variants alone, then what is left of it
## jointly, in both strata.
##
## Three panels, one row. B and C are the same quantity, a log odds ratio per SD, first
## with each predictor fitted alone and then with all eight in one model, so the
## shrinkage is read straight across between them on a shared x range. A is a different
## currency (AUROC is a rank statistic) and is the panel the text quotes for
## discrimination; it cannot do the job B does, which is why B exists rather than the
## reader being asked to compare an AUROC against a log odds ratio by eye.
##
## A gets the wider slot because it carries the eight predictor names for all three and
## both legends; B and C draw no y axis text.
##
## `out` is a basename under FIG_OUT, not a path, and `heights` are fractions of WIDTH
## (compose does h <- width * sum(heights)), so 0.40 is 9.5 x 3.8 in.
compose(list(A = figS_predictor_auroc(),
             B = figS_predictor_or("marginal"),
             C = figS_predictor_or("joint")),
        layout  = "ABC",
        widths  = c(0.36, 0.32, 0.32),
        heights = 0.40,
        width   = 9.5,
        ## COLLECTED, not left on A. All three panels share the essential/non-essential
        ## scale, and a legend sitting under the leftmost panel alone both repeats a key
        ## the other two also need and makes A look shorter than its neighbours.
        legend  = "bottom",
        out     = supp_figure_stem("predictor_auroc"))
## ms_final4 copied the composed figure on into plots/ as well. There is no plots/ in
## this tree, and compose() writes the numbered figure directly.

cat(sprintf("saved predictor-AUROC supp figure to %s\n", supp_figure_path("predictor_auroc")))
