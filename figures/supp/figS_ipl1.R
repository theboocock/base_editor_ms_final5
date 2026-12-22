## Supplementary figure — IPL1, where an early premature stop is tolerated.
##
## Backs the IPL1 paragraph: W33stop precedes the kinase domain entirely and is enriched,
## Q146stop sits inside the domain and is strongly depleted, and a strain carrying
## W33stop grows faster than an editor-matched control.
##
##   A: per-codon effects across IPL1 with the kinase domain drawn above the axis.
##   B: growth of the reconstructed W33stop strain against its control, with the pooled
##      screen estimate for the same variant beside it.
##
## Moved out of figure 5 on 2026-10-08. Figure 5 was carrying three arguments at once --
## what the 76 opposing-direction genes are, the pheromone cascade, and this -- tied
## together only by its first panel doubling as a contents list. IPL1 is a single-gene
## vignette and reads perfectly well on its own; the main figure keeps the gene set and
## the cascade.
##
## Panels come from figures/panels/, not from a copy. Both are the same functions figure 5
## used, so the supplement and any earlier version of the main figure cannot drift apart.
## fig5_protein_track() keeps its fig5 name for history. This is its ONLY caller --
## figure 5 does not draw a protein track.
##
## Reads:  cbe_df via load_screen(), plus the growth table the panel reads itself
## Output: the manuscript-numbered ipl1 figure in figures_final/supplementary/.
##         (+ separate panels under figures_final/<out>_panels/)

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("figures/_setup.R")   # sources _scaffolds/output_paths.R and units.R
source("figures/supplementary.R")
suppressPackageStartupMessages({ library(patchwork) })
setDTthreads(1)

source(lib("sets_gof"))    # GOF_RES / GOF_MK, which the track reads
source(lib("tracks"))
source(panel("figS_ipl1_growth"))
source(panel("figS_ipl1_traces"))


d <- load_screen()

## The track gets the width it always needed. In figure 5 it had two of three cells on a
## 9 in row and still had to drop its reinitiation marks to fit W33stop's label. Here it
## takes two thirds of a 7.6 in figure with nothing competing for the row's height.
## Panel C dropped (user, 2026-12-17): the Sanger traces. The 2026-10-12 note below
## kept all three on the grounds that panel C was cited this time; it is not cited in
## the current draft, and an uncited panel is the thing the citation audit is for. The
## editing it showed is still reported: IPL1 is one of the 16 targets in the 120-colony
## Sanger set, and figure S11C gives the genotyping outcome per target. What goes with
## the panel is only the R34K bystander at protospacer position 2, seen in 2 of the 8
## colonies -- S11C scores those as partial edits without naming the position. The
## caption drops the genotyping sentence entirely (user, 2026-12-17).
## fig_ipl1_traces() is left in place and still sourced.
p_A <- fig5_protein_track(d, "IPL1", key = TRUE, label = "stops")
p_B <- figS_ipl1_growth()

panels <- list(A = list(p_A, c(5.0, 2.6)), B = list(p_B, c(2.8, 3.0)))
for (nm_ in names(panels)) {
  p <- panels[[nm_]][[1]]; dim <- panels[[nm_]][[2]]
}

## Patchwork, not cowplot::plot_grid. fig5_protein_track() returns a wrapped_patch --
## the residue axis and the domain band already composed -- and plot_grid cannot draw a
## patchwork, so it silently rendered panel A as an empty grey rectangle without error.
##
## One row, B to the right of the track (user, 2026-12-17). With panel C gone there is
## no second row worth having: B on its own under the track left half the figure empty
## whether it was centred or right-aligned. B is two x categories and takes a quarter of
## the width; the track keeps the rest. That is close to the width it had in figure 5,
## which is the width that once forced its annotations off -- so check W33* and Q146*
## still have their labels after any further change here.
fig <- (p_A | p_B) +
  patchwork::plot_layout(widths = c(0.76, 0.24)) +
  patchwork::plot_annotation(tag_levels = "A") &
  ggplot2::theme(plot.tag = ggplot2::element_text(size = 12, face = "bold"))
## agg_png because the track prints P values through psup(), which emits Unicode
## superscripts; the default device drops them silently through mbcsToSbcs
ggsave(supp_figure_path("ipl1"), fig, create.dir = TRUE, width = 8.4, height = 3.2,
       dpi = 300, bg = "white", device = ragg::agg_png)

cat(sprintf("saved IPL1 supp figure to %s\n", supp_figure_path("ipl1")))
