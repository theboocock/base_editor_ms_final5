## Figure 1F — effect size, base editing against CRISPR-HDR, for the variants re-made
## one at a time from a repair template.
##
## This is the ATTRIBUTION test, not a reproducibility test: HDR installs the intended
## substitution with no editing window and no bystanders, so agreement here says the
## phenotype belongs to the variant the screen named.
##
## Reads:  results/12_replication/03_coupled_crispr/cch_vs_be_per_variant.csv
##         (imported and tranche-corrected by 12_replication/03_coupled_crispr.R)
## Returns: a ggplot. Writes nothing.

figS_hdr_rates <- function() {
  pv <- fread(file.path(ms_results("12_replication", "03_coupled_crispr"),
                        "cch_vs_be_per_variant.csv"))
  pv <- pv[is.finite(be_est) & is.finite(delta)]

  ## Confirmation is NOMINAL one-sided P < 0.05 in the direction discovery predicted --
  ## the conventional replication threshold, since direction and hypothesis were fixed at
  ## discovery and the multiplicity burden was paid there. BH-correcting again across
  ## these 109 double-corrects. The stored `p` is already one-sided. q < 0.05 is the
  ## conservative variant (53.2% vs 60.6% overall, identical 12/12 in the top decile), so
  ## no claim in the text depends on the choice.
  pv[, tranche := factor(be_tranche, levels = TRANCHE_LV, labels = TRANCHE_LB)]
  if (anyNA(pv$tranche)) stop("[fig1F] unrecognised be_tranche level")
  ## Counts in the keys, worded exactly as in B, so the two legends match key for key --
  ## they describe the same variants split the same way.
  levels(pv$tranche) <- sprintf("%s (n = %d)", TRANCHE_LB, tabulate(pv$tranche))
  pv[, `:=`(x = pct_per_gen(be_est), y = pct_per_gen(delta), confirmed = p < 0.05,
            ## 95% interval on the HDR effect, from the arm's own standard error. Only
            ## the y axis carries bars: the x values are screen estimates whose precision
            ## the volcano already shows through FDR.
            ylo = pct_per_gen(delta - 1.96 * se.delta),
            yhi = pct_per_gen(delta + 1.96 * se.delta))]

  ## Axes are cropped to each variable's OWN range, not to a shared square. Every variant
  ## on the array was chosen because base editing called it depleted, so x can only span
  ## about -16 to -2 %/gen while the HDR arm is free to land anywhere; equal limits over
  ## the union would spend most of the panel on empty space. The identity line is
  ## labelled on the panel because unequal axes mean it is not drawn at 45 degrees.
  padr <- function(v, f = 0.06) { r <- range(v); r + c(-1, 1) * f * diff(r) }
xr <- padr(pv$x); yr <- padr(pv$y)

  ggplot(pv, aes(x, y)) +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    ## identity line kept, but NOT labelled on the panel: the axes are both %/gen now,
    ## so a reader reads it as y = x without being told
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55",
                linewidth = 0.4) +
    ## No regression line. With the identity line now drawn, a second dark line through
    ## the cloud read as another reference rather than as a fit, and the panel makes its
    ## point from r and the scatter about y = x.
    geom_linerange(aes(ymin = ylo, ymax = yhi), colour = "grey78", linewidth = .35) +
    ## TWO channels, because the panel answers two questions about each point. FILL says
    ## how strong the base-editing call was -- the same tranche palette as the diamonds in
    ## B, since these are the same variants -- and SHAPE says whether the HDR arm
    ## confirmed it. Both marks take a fill, so the tranche reads on either.
    ##
    ## This replaces a magenta/grey fill that encoded replication alone. Tying the fill to
    ## B is worth more than keeping a hue B does not use: a reader can now find the same
    ## variant in both panels by colour, and the redundancy that mattered (direction, in
    ## D) is a different panel with a different question.
    geom_point(aes(fill = tranche, shape = confirmed), size = 2.5, stroke = 0.35,
               colour = "grey25", alpha = 0.95) +
    ## The REPLICATED points carry the distinctive mark (filled triangle), not the other
    ## way round: the reader is looking for which calls held up, so the noteworthy class
    ## should be the one that stands out. Circles are the null case.
    scale_shape_manual(values = c(`TRUE` = 24, `FALSE` = 21), name = NULL,
                       labels = c(`TRUE` = "replicated (P < 0.05)",
                                  `FALSE` = "not replicated"),
                       guide = guide_legend(override.aes = list(fill = "grey60"),
                                            order = 1)) +
    scale_fill_manual(values = stats::setNames(unname(TRANCHE_COL), levels(pv$tranche)),
                      name = "base-editing call",
                      guide = guide_legend(override.aes = list(shape = 21), order = 2)) +
    ## top-middle: the legends hold the left and the cloud runs into the bottom-right
    annotate("text", x = xr[1] + 0.62 * diff(xr), y = yr[2], hjust = 0.5, vjust = 1.2, size = 2.7,
             parse = TRUE, label = { .ct <- cor.test(pv$x, pv$y)
                                     rp_label(.ct$estimate, .ct$p.value) }) +
    scale_y_continuous(labels = fixed_ticks(0, width = 6)) +
    coord_cartesian(xlim = xr, ylim = yr) +
    ## Same x axis as E, labelled the same way: both are the screen's estimate for the
    ## variant, and only the y axes differ by how it was re-made.
    labs(x = "pooled screen estimate (%/gen)",
         y = "CRISPR-HDR (%/gen)") +
    ## base_size 10, matching C and E -- see the note in figS_plate_reader.R.
    theme_fig(10) +
    ## Both legends inside, LEFT. There are two now -- shape for replication, fill for the
    ## base-editing tranche -- and the position they inherited (right) sat over the cloud,
    ## which runs bottom-left to top-right.
    theme(axis.title = element_text(size = 8),
          axis.title.y = element_text(size = 8, vjust = -1.5, margin = margin(r = 1)),
          legend.position = c(0.01, 0.99), legend.justification = c(0, 1),
          legend.box = "vertical", legend.box.spacing = unit(1, "pt"),
          legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0),
          legend.key.size = unit(8, "pt"),
          legend.title = element_text(size = 7.5),
          legend.text = element_text(size = 7.5))
}
