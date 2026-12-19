## FIGURE 2 — Noncoding variants carry real, interpretable fitness effects.
##
## This is the ONLY script that builds Figure 2. Everything the figure is made of is
## named below, in panel order. To change a panel, open the file this list points at.
##
##   A  depletion rate by noncoding subclass    figures/panels/fig2A_depletion_rates.R
##   B  effect sizes in the same subclasses     figures/panels/fig2B_class_effects.R
##   C  scR1: variants on the domain model      figures/panels/fig2D_scr1_map.R
##   D  the two rebuilt scR1 variants           figures/panels/fig2C_scr1_strains.R
##
## The conservation block moved to the supplement, 2026-10-12 (user). The RNA alignment,
## the Srp54p alignment and the 2V3C interface were panels E, F and G here and are now
## figures/figureS_scr1_conservation.R, in that order as its A, B and C. They are one
## argument -- the edited bases are conserved and the protein that binds them is too --
## and they were spending two of this figure's four rows on it. The panels themselves are
## unchanged and still live in figures/panels/fig2{E,F,G}_*.R under their original names;
## only the composition they belong to changed.
##
## THE ARGUMENT, in panel order: the noncoding signal is not uniform across the class,
## concentrating in promoters and RNA genes (A); the strongest of those effects are as
## large as a premature stop in an essential gene (B); and one RNA gene shows what such
## an effect is made of -- reproduced in rebuilt strains (C) and localised to a
## protein-binding loop (D). The evolutionary case for that loop is the supplementary
## figure named above.
##
## Split from Figure 2 on 2026-09-28. Figure 2 keeps the class rates and takes the
## protein-level predictors, so each figure now carries one argument; this one opens on
## the noncoding breakdown of Figure 2A's noncoding bar.
##
## PALETTE. Figure 2 spends the Set2 ramp on variant classes; the scR1 block uses greys
## for structural context and one colour per rebuilt variant, so no hue carries two
## meanings. See the palette note in fig2D_scr1_map.R.
##
## Run:  source("figures/main/figure2.R")
## Out:  figures_final/figure2.png

source("figures/_setup.R")
## The scR1 constants, palette and scr1_variant_names() are shared definitions, not a
## panel: three of the four panels below call them. They used to sit at the top of
## fig2D_scr1_map.R, which made the load ORDER of the panels load-bearing; they live in
## _lib/scr1.R now, so sourcing it first is all that is required.
source(lib("scr1"))
for (f in c("fig2A_depletion_rates", "fig2B_class_effects", "fig2D_scr1_map",
            "fig2C_scr1_strains"))
  source(panel(f))

## No shared input: every panel reads a small summary table of its own. Nothing here
## touches cbe_df, which is why this figure rebuilds in seconds.
panels <- list(
  A = fig2A_depletion_rates(),
  B = fig2B_class_effects(),
  ## C is the strains, D is the map -- the reverse of the file names. A panel's tag is
  ## its position in this list, not its file, and the files keep their original names
  ## rather than being renamed across the tree.
  C = fig2C_scr1_strains(),
  D = fig2D_scr1_map()
)

## Four panels in two rows, and no empty cells.
##   A  rate        7/12  |  B  effect       5/12
##   C  strains     5/12  |  D  scR1 map     7/12
##
## The order is the argument: how often noncoding variants deplete (A) and how large the
## effects are (B); then one locus -- we rebuilt both variants and they reproduce (C),
## and both sit in the same element (D). The conservation of that element is the
## supplementary figure.
##
## Validate, then localise, 2026-10-11. This row used to run map-then-validate, on the
## argument that validation earns the right to spend four panels on one locus. The prose
## now reads the other way: the two variants reproduce individually, and only then does
## it say both fall in domain IV, which is what makes the conservation panels land. The
## panels follow the text, so the row flipped with it.
##
## Row 2 splits 5/7, not 7/5. The map needs the wider slot wherever it sits -- eleven
## subdomain boxes with labels across 522 bp -- so flipping the panels meant flipping the
## widths too, and row 2's column break no longer lines up with row 1's. That is already
## true of rows 3 and 4, which split 6/6.
##
## align = FALSE. patchwork's default merges every panel into one gtable and gives the
## corresponding non-panel columns the SAME width across panels sharing grid columns, so
## the widest y-axis text in a column sizes every panel below it. Measured here: A's
## category names were setting a 390 px gutter for C, E and F as well, and shortening A's
## labels moved all three left by 233 px. Nothing in this figure is read against a shared
## axis, so the alignment bought nothing and cost C about 0.9 in of plotting width. See
## the note on compose() in _setup.R.
##
## Nine inches, not eleven. Panel text is set in absolute points, so the figure's width
## decides how legible it is after the journal scales it: at 11 in reduced to a 180 mm
## double column the smallest tick labels land near 1 pt. 9 in is a 1.27x reduction rather
## than 1.55x. If 180 mm is the final size the type sizes need raising regardless.
layout <- "AAAAAAABBBBB
CCCCCDDDDDDD"

widths <- rep(1/12, 12)
## Fractions of the width, not of the figure: compose() sets height = width * sum(heights),
## so these are row inches / 9. Rows 2.2 and 2.15 in -> a 9 x 4.35 in figure. The row
## inches are unchanged from the seven-panel version, so A to D are drawn at exactly the
## size they were before the conservation block moved out.
heights <- c(2.2, 2.15) / 9

figure2 <- compose(panels, layout, heights, out = "figure2", width = 9.0,
                   widths = widths, tag_size = 12, png_device = ragg::agg_png, align = FALSE,
                   ## each panel also written on its own to
                   ## figures_final/figure2_panels/, at its composed size
                   panel_names = c(A = "fig2A_depletion_rates",
                                   B = "fig2B_class_effects",
                                   C = "fig2D_scr1_map",
                                   D = "fig2C_scr1_strains"))
