## Figure 2A — depletion rate by variant class and gene essentiality.
##
## Ported from analysis/07_coding_biology/04_combined_figure.R (panel pA), which itself
## took it from Figure 1D on 2026-09-10 when the volcano took that slot, widened from the
## synonymous-vs-nonsynonymous pair to all four classes plus the non-targeting floor.
##
## ROTATED and split into two columns. Essential premature stops deplete at 49.5% against
## 2.4% for synonymous, so on a vertical axis in a quarter-page panel every class below
## stops flattens into the baseline and the class names have to be angled to fit.
## Horizontal with essential and non-essential side by side, the panel has one reading
## order in each direction: down a column for the severity ordering, across the two
## columns for the essentiality contrast.
##
## The non-targeting control is the bottom row of BOTH columns. It is one number, not a
## per-stratum one, and is repeated deliberately: each column then carries its own
## false-positive baseline, which is what the synonymous bar has to be read against.
##
## Reads:  results/abstract_numbers/per_class_rates.csv -- the same source the text
##         quotes, so panel and prose cannot drift.
## Returns: a ggplot. Writes nothing.

## CLASS_COL lives in _setup.R: two panels draw these rates

fig1C_class_rates <- function() {
  ## abstract_numbers sits one level up from the section/script tree ms_results()
  ## builds, so this path is literal rather than composed.
  pc <- fread(file.path(.MS5_ROOT, "results", "abstract_numbers", "per_class_rates.csv"))
  CLS <- c(PTC = "premature stops", nonsynonymous = "nonsynonymous",
           noncoding = "noncoding", synonymous = "synonymous",
           rguide_control = "non-targeting")
  BLK <- c("Essential", "Non-essential")

  ## the control has no essentiality, so it is copied into both columns as their baseline
  ctl <- pc[class == "rguide_control"]
  pc  <- rbind(pc[class != "rguide_control"],
               rbindlist(lapply(BLK, function(b) copy(ctl)[, essential := b])),
               fill = TRUE)
  pc[, block := factor(fcase(class == "rguide_control", as.character(essential),
                             essential %in% TRUE, "Essential",
                             default = "Non-essential"), levels = BLK)]
  ## severity order, top to bottom, control last; factor levels run bottom-up on a
  ## ggplot y axis, so they are reversed here
  pc[, cls := factor(CLS[class], levels = rev(unname(CLS)))]
  pc[, pct := 100 * n_dep / n_total]
  add_binom_ci(pc)
  ## The essential premature-stops bar is the only one long enough to hold its own label.
  ## Putting it inside matters for more than tidiness: the x expansion is charged to the
  ## shared scale, so the room reserved for the RIGHTMOST label sets the axis for the
  ## whole facet -- and that label belonged to the longest bar. Inside, the reservation
  ## drops from 26 data units to 2 and the essential column loses its dead right third.
  pc[, inside := cls == "premature stops" & block == "Essential"]

  ggplot(pc, aes(pct, cls, fill = cls)) +
    geom_col(width = 0.72, colour = "grey20", linewidth = 0.2) +
    ## The baseline, drawn in BOTH facets. theme_classic's axis line belongs to the axis,
    ## and with facet_grid only the leftmost panel has one -- so the non-essential column
    ## floated with its bars starting in mid-air. Left expansion is zero, so x = 0 is
    ## exactly where that panel's edge is and the two read as one axis.
    geom_vline(xintercept = 0, colour = "black", linewidth = 0.5) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y",
                  width = 0.22, linewidth = 0.3, colour = "grey30") +
    ## Rate AND counts, outside the bar end rather than inside it: every bar but the
    ## essential premature stops is a few percent long and will not hold a label. The
    ## denominators run from 980 non-targeting guides to 132,436 non-essential missense
    ## variants, so two bars of similar length can rest on very different evidence and
    ## the interval alone does not say which.
    geom_text(data = pc[inside == FALSE],
              aes(x = hi, label = sprintf("%.1f%% (%s/%s)", pct,
                                          format(n_dep, big.mark = ",", trim = TRUE),
                                          format(n_total, big.mark = ",", trim = TRUE))),
              hjust = -0.12, size = 2.81, colour = "grey15") +
    geom_text(data = pc[inside == TRUE],
              aes(x = pct, label = sprintf("%.1f%% (%s/%s)", pct,
                                           format(n_dep, big.mark = ",", trim = TRUE),
                                           format(n_total, big.mark = ",", trim = TRUE))),
              ## dark, not white: the premature-stops fill (#66C2A5) is a light green,
              ## so white type on it has far less contrast than the grey used on every
              ## other label -- and using the same ink keeps the two label positions
              ## reading as one series rather than two
              hjust = 1.30, size = 2.81, colour = "grey15") +
    ## no legend: every bar is named on the axis
    scale_fill_manual(values = CLASS_COL, guide = "none") +
    ## FREE SCALE plus FREE SPACE. Free scale alone let each column use its full width,
    ## but it also made a 4% bar and an 11% bar the same length in different facets, so
    ## the essentiality contrast could only be read off the printed numbers. Free SPACE
    ## makes each panel's width proportional to its own range, which puts both columns
    ## back on the same units per inch: bar lengths are comparable across the facets
    ## again, and the non-essential column no longer spends 45 of 60 units on white
    ## space it has no data for.
    facet_grid(. ~ block, scales = "free_x", space = "free_x") +
    ## ADDITIVE headroom for the rate-plus-count labels, not multiplicative: with
    ## space = "free_x" the two panels share units per inch, so a fixed number of data
    ## units is a fixed physical width in both. A multiplicative expansion would give the
    ## non-essential column a fifth of the label room and clip its counts.
    ## Almost no reservation now that the longest bar labels itself. The NON-essential
    ## stops label is still outside and still the rightmost thing in its facet, so it
    ## overruns the panel -- that is what clip = "off" and the wide right plot margin are
    ## for. It overflows into the figure margin, not into the neighbouring facet, because
    ## non-essential is the right-hand column.
    scale_x_continuous(expand = expansion(add = c(0, 2))) +
    coord_cartesian(clip = "off") +
    ## title kept short: two facet columns plus the y labels leave little width
    labs(         x = "% depleted", y = NULL) +
    theme_fig(10) +
    theme(strip.background = element_blank(),
          ## Left-aligned, not centred (user, 2026-10-12). space = "free_x" sizes each
          ## panel by its data range, so the essential panel is about four times the
          ## width of the non-essential one, and a centred title therefore sits in a
          ## visibly different place over each. Non-essential's value labels also
          ## overflow into the right margin, so that column's ink extends past the panel
          ## its title centres on. Anchoring both at their panel's left edge makes the
          ## placement rule the same for both regardless of width or overflow.
          strip.text = element_text(face = "bold", size = 8, hjust = 0),
          ## "Non-essential" at 8 pt bold is wider than its own facet (that facet's width
          ## is proportional to its data range, which is a quarter of the essential one),
          ## so the strip viewport cut it to "on-essentia". Overflow instead: it runs into
          ## the 6 pt panel gap and the right margin, both of which are empty.
          strip.clip = "off",
          panel.spacing.x = unit(6, "pt"),
          axis.text.y = element_text(size = 8),
          ## room for the non-essential stops label, which overruns its panel
          plot.margin = margin(t = 14, r = 95, b = 4, l = 10, unit = "pt"))
}
