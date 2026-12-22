## Supplementary figure — measured effect against significance for every scored guide.
##
## SPLIT OUT of 13_arrayed_validation.R on 2026-10-05, where it was panel A. It does not
## belong beside the arrayed validation: this is a per-GUIDE view of all 338,670 scored
## guides, while that figure is 20 individually reconstructed variants. Mixing them put
## two units and two arguments in one figure.
##
## The counts in the text are per variant, not per point. The sentence this supports
## ("17,784 depleted and 225 enriched") is over the 308,461 unique variants left after
## the representative-guide collapse, so it is NOT the number of coloured points here.
## The caption names the denominator; the panel is deliberately not annotated with them.
##
## Output: the manuscript-numbered volcano figure in figures_final/supplementary/.

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("figures/_setup.R")
source("figures/supplementary.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(cowplot) })
setDTthreads(1)


source(panel("figS_volcano_scatter"))
d <- load_screen()
p <- figS_volcano_scatter(d)

ggsave(supp_figure_path("volcano"), p, create.dir = TRUE, width = 9.0, height = 5.0,
       dpi = 300, bg = "white", device = ragg::agg_png)
cat(sprintf("saved volcano supp figure to %s\n", supp_figure_path("volcano")))
