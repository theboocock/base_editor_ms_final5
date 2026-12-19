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
## Output: figures_final/supplementary/figS_volcano.png

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("figures/_setup.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(cowplot) })
setDTthreads(1)

FIG <- file.path("figures_final", "supplementary")

source(panel("figS_volcano_scatter"))
d <- load_screen()
p <- figS_volcano_scatter(d)

ggsave(file.path(FIG, "figS_volcano.png"), p, width = 9.0, height = 5.0,
       dpi = 300, bg = "white", device = ragg::agg_png)
cat(sprintf("saved volcano supp figure to %s/figS_volcano.png\n", FIG))
