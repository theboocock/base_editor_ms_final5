## Supplementary figure — the positive control for the carbon-source comparison.
##
##   the six galactose-utilization genes, variant by variant, in both conditions
##     figures/panels/figS_gal_condition.R
##
## One panel, so no tag, as figureS_act1_intron.R and figureS_nc_vs_missense.R do.
##
## NOT IN FIGURE 4 (user, 2026-10-14: "4 A and B"). The main condition figure is the
## whole-screen scatter and the glucose-specific genes. This is the control for both:
## genes whose requirement the medium is known to impose, so the direction is predicted
## before the screen is consulted. It belongs beside the result rather than inside it.
##
## Run:  source("figures/supp/figS_gal_condition.R")
## Out:  figures_final/supplementary/figS_gal_condition.png

source("figures/_setup.R")
source(panel("figS_gal_condition"))

OUT <- file.path("figures_final", "supplementary")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## 8.6 x 2.5: six facets in one row, each about 1.3 in wide. Both axes carry the same
## 35-point range, so the height is set to make a point take the same number of inches
## per unit in both directions; a taller figure stretches the glucose axis and the
## shared range stops meaning anything.
## Build the plot before opening the device. ggsave() creates the file and only then
## evaluates its `plot` argument, so passing figS_gal_condition() inline left a blank
## 2580x750 PNG on disk whenever the panel errored -- a failed figure that looks built.
p <- figS_gal_condition()
ggsave(file.path(OUT, "figS_gal_condition.png"), p,
       width = 8.6, height = 2.5, dpi = 300, bg = "white", device = ragg::agg_png)
message("[figures] figS_gal_condition -> ", OUT)
