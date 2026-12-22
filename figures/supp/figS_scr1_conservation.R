## Supplementary figure — the scR1 domain IV interface is conserved across all three
## domains of life.
##
## These three panels were E, F and G of Figure 2 and moved here on 2026-10-12 (user).
## They are one argument and they were spending half of that figure's height on it:
## Figure 2 now stops at the two rebuilt variants and their position on the RNA, and the
## evolutionary case for that position is made here.
##
##   A  the SRP RNA alignment across domain IV  figures/panels/figS_scr1_alignment.R
##   B  the Srp54p residues that hold it        figures/panels/figS_srp54_alignment.R
##   C  the interface in 3D, from 2V3C          figures/panels/figS_srp54_structure.R
##
## The panel files keep their fig2* NAMES. A panel's tag is its position in the list
## below, not its file name, which is already true inside Figure 2 (its C is drawn by
## fig2D_* and its D by fig2C_*). Renaming nine files across the tree to follow one
## composition change would cost more than the mismatch does.
##
## A and B are alignments, not logos, and the logo versions are still here
## (figS_scr1_logo.R, figS_srp54_logo.R) because the choice is a real one. A logo is
## the whole database in one row and asks to be believed; the alignment shows sequences
## spanning the three domains of life and lets the reader check. Side by side the
## alignment won on the thing these panels exist to show: the GG column and the GSG
## contact hold in every row while their neighbours visibly vary, which a logo states but
## does not demonstrate. To go back, swap the two source() names and the two calls below
## -- nothing else refers to them.
##
## Six species, not twelve, and no whole-database annotation. Both were changed on
## 2026-10-08. Twelve rows could not carry 8 pt species names at the row pitch these
## panels have, and the annotations ("G341 invariant in 379 SRP54s" and its Srp54p
## counterpart) were the quantitative backstop for showing only a handful of rows. The
## numbers did not go away: they are live readers in the Results prose, drawn from the
## same SRPDB tables, so the claim is still quantitative and the panel is still the
## illustration of it.
##
## Run:  source("figures/supp/figS_scr1_conservation.R")
## Output: the manuscript-numbered scr1_conservation figure in figures_final/supplementary/.

source("figures/_setup.R")
source("figures/supplementary.R")
## _lib/scr1.R holds the scR1 constants, the palette and scr1_variant_names(), which the
## alignment panel calls. They used to sit at the top of fig2D_scr1_map.R, so this figure
## sourced a 279-line panel it never draws just to reach them. The logo files hold the
## constants the alignment versions read (ALN_MADE_BY, ALN_FIRST_NT, D4_START, BASE_COL /
## SRP54_MADE_BY, AA_COL), so the two versions of a panel cannot disagree about the
## window or the palette.
source(lib("scr1"))
for (f in c("figS_scr1_logo", "figS_scr1_alignment",
            "figS_srp54_logo", "figS_srp54_alignment", "figS_srp54_structure"))
  source(panel(f))

panels <- list(
  A = figS_scr1_alignment(),
  B = figS_srp54_alignment(),
  C = figS_srp54_structure()
)

## The same geometry they had in figure 2, so the panels are drawn at the size they were
## designed and tuned at: two 6/12 columns, A over B on the left at 1.7 in each, C
## spanning both rows on the right. A and B are the two halves of one interface and are
## the same width, directly above one another; C sits beside both because it is the panel
## that joins them.
layout <- "AAAAAACCCCCC
BBBBBBCCCCCC"

widths  <- rep(1/12, 12)
## Row inches / 9, as in figure2.R: 1.7 and 1.7 -> a 9 x 3.4 in figure. Equal because A
## and B are the same kind of plot and an unequal split would imply one matters more.
heights <- c(1.7, 1.7) / 9

figS_scr1_conservation <- compose(
  panels, layout, heights, out = supp_figure_stem("scr1cons"), width = 9.0,
  widths = widths, tag_size = 12, png_device = ragg::agg_png, align = FALSE,
  panel_names = c(A = "figS_scr1_alignment",
                  B = "figS_srp54_alignment",
                  C = "figS_srp54_structure"))
