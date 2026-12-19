## FIGURE 1 — the screen, that it reproduces, and what it found.
##
## This is the ONLY script that builds Figure 1. Everything the figure is made of is
## named below, in panel order. To change a panel, open the file this list points at.
##
## The three-panel build, adopted 2026-09-28. The five-panel version (volcano, plate
## reader, HDR reconstruction) is at figures/_archive/figure1_fivepanel.R; its panel
## files are still in figures/panels/ and still build.
##
##   A  library design and platform      figures/art/figure1/A_library_design.png
##   B  cross-screen replication         figures/panels/fig1B_cross_screen.R
##   C  depletion rate by variant class  figures/panels/fig1C_class_rates.R
##
## C was the volcano until 2026-09-28. The volcano shows 338,670 points and one fact --
## that there is a depleted tail -- which the reader already accepts by the time they
## reach it. The class-rate panel answers the question the tail raises: WHICH variants
## deplete, and by how much more than the non-targeting floor. It is also the vocabulary
## the later figures use, so introducing it here means Figure 2 opens on ESM1b and
## Figure 3 opens on the noncoding split, each straight into its own argument.
##
## C is the side-by-side form: horizontal bars, essential and non-essential as two
## facets, each facet's width proportional to its own range (facet_grid space = "free_x")
## so the two columns share units per inch and a bar length means the same thing in
## either.
##
## One alternative is kept on disk, unused: fig1C_class_rates_vertical.R, the upright
## one-axis form with bracketed essentiality blocks that matches the original
## figures_final/figure1.svg.
##
## A cumulative-distribution inset (fig1C_ecdf_inset.R) sat in C's empty corner as D and
## was deleted 2026-09-28. It was pooled across essentiality while sitting inside the
## Essential facet, it re-made a contrast C already draws, and it covered none of the
## classes C's tallest bar is about.
##
## The same rates are also figure 2A. A panel drawn in two main figures is a
## duplication, not a shared asset, and one of the two has to go.
##
## The two-panel inset variant is gone with the volcano: its premise was that the
## volcano's top-right corner was empty (x > -4, y > 18 held 0 of 338,670 points), which
## is not a property a bar panel has.
##
## Run:  source("figures/main/figure1.R")
## Out:  figures_final/figure1.png

source("figures/_setup.R")
for (f in c("fig1B_cross_screen", "fig1C_class_rates"))
  source(panel(f))

## Schematic across the top, then the two data panels side by side: B is the same guide
## measured twice, C is every scored variant summarised by class, so they read left to
## right as "the measurement is reproducible" then "here is what it found".
##
## C takes the wider slot: it carries two facets, five class names and a rate-plus-count
## label outside every bar. B is square and does not want more than 0.38.
##
## The artwork is 2455 x 469 px, aspect 5.235, so at full width it needs
## 1/5.235 = 0.191 of the figure width in height. It needs a little more than that --
## 0.21 -- because the row is not all drawing area: the plot margin and the gutter the
## panel tag sits in take about 0.23 in off the top and bottom, and rasterGrob keeps the
## native aspect and fits inside whatever is left, so the SHORT side decides.
##
## `align = FALSE` IS WHAT LETS A SPAN THE FULL WIDTH. Aligned, patchwork gives A's
## drawing area the same left and right edges as the PANEL REGIONS of B and C beneath it,
## so the art was squeezed between B's y-axis gutter and C's label margin and came out at
## 6.7 of the 8.7 in available, with white space either side and its baked-in type 23%
## smaller than it had to be. Unaligned, each panel sizes its own gutter and fills its own
## cell. The cost is the thing alignment buys, and nothing here wants it: A is artwork, and
## B and C are different plots with different axes that are not read against each other.
figure1 <- compose(
  list(A = art("figure1/A_library_design.png"),
       B = fig1B_cross_screen(),
       C = fig1C_class_rates()),
  ## B SQUARE (user, 2026-10-12). Both of B's axes are the same quantity on identical
  ## limits, so a square plotting area makes 1 %/gen the same distance on each and the
  ## y = x diagonal sit at a true 45 degrees. It is set HERE, by the cell, not with
  ## coord_equal() in the panel -- that fixes the data aspect and then centres the panel
  ## in whatever space is left, which is the misalignment the note in
  ## fig1B_cross_screen.R records.
  ## Row 2 is heights[2] * 9 = 2.70 in tall. The cell has to carry that plus B's y-axis
  ## title and tick labels for the PLOT AREA to be square. 0.294 was MEASURED, not
  ## guessed: at 0.33 the plot area came out 2.33 x 2.01 in (aspect 1.159), and the
  ## gutter is a fixed width, so the cell loses the excess outright -- 2.97 - 0.32 =
  ## 2.65 in, which is 0.294 of 9. C absorbs the width B gives up and uses it for the
  ## class labels.
  layout = "AA\nBC", heights = c(0.21, 0.30), widths = c(0.294, 0.706),
  out = "figure1", width = 9, png_device = ragg::agg_png, align = FALSE)
