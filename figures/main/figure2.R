## Figure 2: noncoding depletion rates, class effect sizes, and SCR1 validation and
## domain mapping. The SCR1/Srp54p alignment and structural panels are composed in
## figS_scr1_conservation.R.
## Run: source("figures/main/figure2.R")
## Output: figures_final/figure2.png

source("figures/_setup.R")
## Load shared SCR1 coordinates and labels before sourcing panels.
source(lib("scr1"))
for (f in c("fig2A_depletion_rates", "fig2B_class_effects", "fig2D_scr1_map",
            "fig2C_scr1_strains"))
  source(panel(f))

## Each panel reads its own summary table.
panels <- list(
  A = fig2A_depletion_rates(),
  B = fig2B_class_effects(),
  ## The list order sets the panel tags.
  C = fig2C_scr1_strains(),
  D = fig2D_scr1_map()
)

## Assign separate panel margins because the axes and labels differ between rows. Give
## the RNA map a wider cell to fit the subdomain labels.
layout <- "AAAAAAABBBBB
CCCCCDDDDDDD"

widths <- rep(1/12, 12)
## Set row heights as fractions of the figure width.
heights <- c(2.2, 2.15) / 9

figure2 <- compose(panels, layout, heights, out = "figure2", width = 9.0,
                   widths = widths, tag_size = 12, png_device = ragg::agg_png, align = FALSE,
                   ## each panel also written on its own to
                   ## figures_final/figure2_panels/, at its composed size
                   panel_names = c(A = "fig2A_depletion_rates",
                                   B = "fig2B_class_effects",
                                   C = "fig2C_scr1_strains",
                                   D = "fig2D_scr1_map"))
