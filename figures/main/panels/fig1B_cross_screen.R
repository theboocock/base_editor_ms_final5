## Figure 1C — cross-screen concordance: the SAME guide measured in the two
## independently executed screens.
##
## This is the strictest replication panel in the figure: guide identity and programmed
## variant are held exactly fixed, so only experimental noise separates the two values.
##
## Reads:  results/02_screen_design/03_gedit_reproducibility/{cross_screen_pairs.csv,
##         cross_screen_concordance.csv}, written by 03_gedit_reproducibility.R
## Returns: a ggplot. Writes nothing.

fig1B_cross_screen <- function() {
  RES   <- ms_results("02_screen_design", "03_gedit_reproducibility")
  pairs <- fread(file.path(RES, "cross_screen_pairs.csv"))
  conc  <- fread(file.path(RES, "cross_screen_concordance.csv"))[scope == "all_guides"]

  ## %/generation, like every other data panel, instead of the raw per-hour ln rate.
  pairs[, `:=`(x = pct_per_gen(estimate_screen_121725),
               y = pct_per_gen(estimate_screen_042326))]

  ## IDENTICAL limits and breaks on both axes, and NO coord_equal(). The two axes are the
  ## same quantity, so equal scaling is the point -- but coord_equal() achieves it by
  ## fixing the data aspect and then CENTRING the panel in whatever space is left, which
  ## put this panel's left edge 4.1 mm right of the two below it and made the right-hand
  ## column impossible to align. Matched scales give the same 1:1 reading, let the panel
  ## fill its slot, and leave the left edge where the layout puts it.
  ## Limits must COVER the data: scale_*_continuous(limits=) DROPS points outside them
  ## rather than zooming. The observed range is -29.85..9.75 on x and -34.59..9.35 on y,
  ## so c(-34, 12) silently removed one guide. Checked, not assumed.
  lim <- c(-36, 12); brk <- seq(-30, 10, by = 10)

  ggplot(pairs, aes(x, y)) +
    geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_hex(bins = 70) +
    scale_fill_viridis_c(trans = "log10", name = "guides") +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40",
                linewidth = 0.4) +
    ## r ALONE, no P (user, 2026-10-12). At n = 338,643 the P underflows to exactly zero
    ## and rp_label() prints the bound "P < 10^-10", which reports the floating-point
    ## floor rather than evidence; the panel is read for the spread around the diagonal,
    ## not for whether r differs from zero. Figures 4A and 4C already drop it for the
    ## same reason. NOT rp_label(): that helper is still correct for figS_plate_reader
    ## and figS_hdr_rates, where n is small enough for the P to mean something.
    annotate("text", x = -Inf, y = Inf, hjust = -0.06, vjust = 1.6, size = 2.81,
             parse = TRUE, label = sprintf("italic(r) == %.2f", conc$pearson)) +
    scale_x_continuous(limits = lim, breaks = brk, labels = fixed_ticks(0, width = 6)) +
    scale_y_continuous(limits = lim, breaks = brk, labels = fixed_ticks(0, width = 6)) +
    labs(x = "screen 1 (%/gen)", y = "screen 2 (%/gen)") +
    theme_fig(10) +
    ## Legend INSIDE the panel, bottom-right. coord_equal() letterboxes this panel in a
    ## slot wider than its 1.09 aspect, so the white space is already paid for; a legend
    ## in the margin on top of that left the panel looking half-empty. Bottom-right is
    ## the emptiest corner -- the cloud runs along the diagonal into the top right, and
    ## the r annotation sits top-left.
    ## Identical y-title geometry to the other two right-column panels, so all three
    ## titles sit at the same distance from the column edge and read as one stack.
    theme(axis.title = element_text(size = 8),
          axis.title.y = element_text(size = 8, vjust = -1.5, margin = margin(r = 1)),
          legend.position = c(0.97, 0.03), legend.justification = c(1, 0),
          legend.direction = "horizontal",
          legend.key.height = unit(0.22, "cm"), legend.key.width = unit(0.5, "cm"),
          legend.title = element_text(size = 8), legend.text = element_text(size = 8))
}
