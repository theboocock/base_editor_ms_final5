## FIGURE 4 — Variant effects beyond loss of function.
##
## Back in the main text (user, 2026-10-12). It spent a few hours as a supplementary
## figure after the renumbering to four; what made it work as a main figure is that IPL1
## is NOT here. The figure had twice been asked to carry three arguments at once -- what
## the opposing-direction genes are, the pheromone cascade, and IPL1 as a single-gene
## vignette -- tied together only by its first panel doubling as a contents list. With
## the vignette gone it is the cascade and what the screen measured in it.
##
## The GO enrichment panel was tried here and cut again, same day (user). It plots each
## category as a PERCENTAGE OF THE 76, which inverts the result it is making: protein
## kinase is the longest bar at 11.8% and the WEAKEST enrichment (9 observed against 2.9
## expected, 3.1x), while MAPK scaffold, spindle and chromosome segregation are the
## shortest bars and the strongest (20x). Plotting fold instead does not rescue it --
## those expectations are 0.10 genes, so a 20x fold is 2 divided by a rounded tenth and
## is not determined well enough to be a bar length -- and four of the five rows rest on
## exactly two genes. The enrichment is table S13, which carries every term with its
## counts and both tests, and the sentence that cites it needs no bar chart.
## fig5A_opposing_enrichment.R is left in panels/ and is composed by nothing.
##
## And there is no substitute panel for the gene set, which is why it keeps ending up as
## a contents list: 21_pattern_probability puts 25 UP genes against 37.3 expected and 35
## DOWN against 70.0, so both patterns occur LESS often than chance, and
## 31_variant_influence finds no separation from random genes on leave-one-out. The
## conditional GO enrichment is the only thing about the set that survives, and it is a
## table.
##
## This is the ONLY script that builds Figure 5. Everything the figure is made of is
## named below, in panel order. To change a panel, open the file this list points at.
##
##   A  the pheromone cascade, drawn by hand    panels/fig5A_mating_cascade_art.R
##   B  stops vs missense in STE5/STE7/STE11    panels/fig5B_stop_vs_missense.R
##
## The panel files keep their fig5* names: they are keyed to the figure they were written
## for, every other caller still uses those names, and renaming them on every renumbering
## is how a panel ends up built by two files that have drifted apart.
##
## C is the claim that cannot be argued with on grounds of gene classification. The
## pathway-level result rests on sorting genes into positive regulators, brakes and the
## rest, which is three hand-written vectors in 02_mating_pathway_comprehensive.R that were
## revised after the data were seen. C is a within-protein contrast: a gene's own stops
## against its own missense. Nothing about it depends on what role the gene was assigned.
##
## No sequence tracks. Three full residue axes once sat where B and C are, showing by eye
## what C now measures on every scored variant, and no sentence in the Results names a
## residue in STE5, STE7 or STE11 any more.
##
## IPL1 is figures/../analysis/11_supplementary_figures/17_ipl1.R, with its track, its
## reconstruction and its genotyping. A still names IPL1 and TUB1 on its
## chromosome-segregation row, which is not a dangling pointer: the text discusses IPL1 in
## this section and sends the reader to the supplement for it.
##
## Run:  source("figures/main/figure5.R")
## Out:  figures_final/figure5.png

source("figures/_setup.R")
source(lib("sets_gof"))    # GOF_RES / GOF_MK, which fig5A reads
## NOT lib("tracks"): this figure draws the cascade art and the stop-vs-missense
## panel, and calls nothing from it. fig5_protein_track() keeps its fig5 name for
## history, but its only caller is figS_ipl1.R.
source(panel("fig5A_mating_cascade_art"))
source(panel("fig5B_stop_vs_missense"))

## B needs the screen table; A is a raster.
## load_screen() is memoised, so this is free after the first call in a session.
d <- load_screen()

layout  <- "AB"
widths  <- c(0.42, 0.58)
heights <- 0.44

panels <- list(
  A = patchwork::free(fig5A_mating_cascade_art(heights[1] / widths[1])),
  B = patchwork::free(fig5B_stop_vs_missense(d))
)

figure5 <- compose(panels, layout, heights, out = "figure5",
                   width = 9.0,
                   widths = widths, tag_size = 12,
                   png_device = ragg::agg_png,
                   ## each panel also written on its own to
                   ## figures_final/figure5_panels/, at its composed size
                   panel_names = c(A = "fig5B_mating_cascade",
                                   B = "fig5B_stop_vs_missense"))
