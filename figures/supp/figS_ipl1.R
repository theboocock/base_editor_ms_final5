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
## MOVED OUT OF FIGURE 5 on 2026-10-08. Figure 5 was carrying three arguments at once --
## what the 76 opposing-direction genes are, the pheromone cascade, and this -- tied
## together only by its first panel doubling as a contents list. IPL1 is a single-gene
## vignette and reads perfectly well on its own; the main figure keeps the gene set and
## the cascade.
##
## PANELS COME FROM figures/panels/, not from a copy. Both are the same functions figure 5
## used, so the supplement and any earlier version of the main figure cannot drift apart.
## fig5_protein_track() keeps its fig5 name for history. This is its ONLY caller --
## figure 5 does not draw a protein track.
##
## Reads:  cbe_df via load_screen(), plus the growth table the panel reads itself
## Output: figures_final/supplementary/figS_ipl1.png
##         (+ separate panels under figures_final/<out>_panels/)

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("figures/_setup.R")   # sources _scaffolds/output_paths.R and units.R
suppressPackageStartupMessages({ library(patchwork) })
setDTthreads(1)

source(lib("sets_gof"))    # GOF_RES / GOF_MK, which the track reads
source(lib("tracks"))
source(panel("figS_ipl1_growth"))
source(panel("figS_ipl1_traces"))

FIG <- file.path("figures_final", "supplementary")

d <- load_screen()

## THE TRACK GETS THE WIDTH IT ALWAYS NEEDED. In figure 5 it had two of three cells on a
## 9 in row and still had to drop its reinitiation marks to fit W33stop's label. Here it
## takes two thirds of a 7.6 in figure with nothing competing for the row's height.
## ALL THREE PANELS AGAIN (user, 2026-10-12). IPL1 spent a few hours in figure 5 and
## came back: that figure is the sterile genes now. The vignette is one gene's result,
## its reconstruction and the genotyping behind it, and those three belong together
## wherever they sit. Panel C is cited this time, on "as confirmed by genotyping".
p_A <- fig5_protein_track(d, "IPL1", key = TRUE, label = "stops")
p_B <- figS_ipl1_growth()
p_C <- fig_ipl1_traces()

panels <- list(A = list(p_A, c(5.0, 2.6)), B = list(p_B, c(2.8, 3.0)),
               C = list(p_C, c(2.6, 3.0)))
for (nm_ in names(panels)) {
  p <- panels[[nm_]][[1]]; dim <- panels[[nm_]][[2]]
}

## PATCHWORK, NOT cowplot::plot_grid. fig5_protein_track() returns a wrapped_patch --
## the residue axis and the domain band already composed -- and plot_grid cannot draw a
## patchwork, so it silently rendered panel A as an empty grey rectangle without error.
##
## TWO ROWS. A draws 368 residues and needs the full width; B and C are three x
## categories and eleven protospacer positions and do not. One row of three would put
## the track back at the width it had in figure 5, which is the width that forced its
## annotations off in the first place.
fig <- (p_A / (p_B | p_C)) +
  patchwork::plot_layout(heights = c(0.44, 0.56), widths = 1) +
  patchwork::plot_annotation(tag_levels = "A") &
  ggplot2::theme(plot.tag = ggplot2::element_text(size = 12, face = "bold"))
## agg_png because the track prints P values through psup(), which emits Unicode
## superscripts; the default device drops them silently through mbcsToSbcs
ggsave(file.path(FIG, "figS_ipl1.png"), fig, width = 7.6, height = 5.8,
       dpi = 300, bg = "white", device = ragg::agg_png)

cat(sprintf("saved IPL1 supp figure to %s/figS_ipl1.png\n", FIG))
