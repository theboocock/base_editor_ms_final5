## Figure 1E — individual base editing: plate-reader growth of separately reconstructed
## strains against the pooled screen estimate.
##
## Ported from ms_final3/analysis/14_main_figures/01_missing_panels.R, which the ms_final4
## prune dropped, leaving the panel as an orphan PNG with a clipped subtitle and nothing
## to regenerate it. Drawing it live also puts it on theme_fig(), so its type matches F
## instead of being a shrunken raster at a different base size.
##
## Which readout, and why not the AUC one. The plate-reader table carries two:
##   growth_vs_control_pct  "growth rate vs control (%/gen)"  r = 0.82, 80% sign
##   auc_vs_control_pct     "AUC vs control (%)"                         r = 0.92, 87% sign
## This panel uses the RATE. AUC is integrated area under the growth curve, not a rate,
## so plotting it against the screen's %/generation put two different quantities on the
## two axes and made the identity line meaningless. On the rate readout both axes are
## %/generation, y = x is interpretable, and the panel is directly comparable to F, which
## is already %/generation on both axes. The cost is the weaker number: r falls
## 0.92 -> 0.82 and sign agreement 86.7% -> 80%. THE MANUSCRIPT QUOTES THE AUC FIGURES
## And needs updating to match.
##
## Two levels live in that folder and they do not give the same number. screen_vs_plate.csv
## is one row per CLONE (19 usable); the manuscript's r = 0.92 and 86.7% are per STRAIN
## (15), computed upstream in the plate-reader project from well-level data. Collapsing
## the clone table by strain here reproduces n = 15 but r = 0.87, not 0.92, because the
## upstream collapse is not a mean of these column values. So: plot the strain-level
## points, and take the headline statistic from the concordance table rather than
## recomputing a number that would silently disagree with the manuscript.
##
## Reads:  results/12_replication/04_arrayed_validation/{screen_vs_plate.csv,
##         screen_vs_plate_concordance.csv}
## Returns: a ggplot. Writes nothing.

figS_plate_reader <- function(d) {
  ## POOLED across both runs, so all 20 panel guides appear. The single-run table covers
  ## only 15 and silently omits APC11_2, IPL1_2, SCR_1, SCR_2 and YRB1_2 -- variants the
  ## volcano labels, so the reader would look for them here and not find them.
  pv <- fread(file.path(ms_results("12_replication", "05_arrayed_validation_pooled"),
                        "plate_vs_screen_pooled.csv"))

  ## Labels derived from the screen table the same way the volcano derives them, NOT from
  ## the panel file's aa_change column, which holds the raw concatenated form
  ## ("QD326;327QN" for IPL1_2).
  vp <- fread(file.path(ms_results("11_validation_panel", "01_guide_estimates"),
                        "validation_guide_estimates.csv"))
  key <- merge(vp[, .(label, guide)],
               add_variant_label(d)[, .(guide, gUID, aa)], by = "guide")
  pv  <- merge(pv, key[, .(label, gUID, aa)], by = "label", all.x = TRUE)
  pv[is.na(aa), aa := label]
  ## scR1's two variants carry the Figure 2 names, so the reader can match them across
  ## figures instead of meeting "SCR1 noncoding 1" here and "G341A/G342A" there.
  pv <- name_scr1(pv)
  ## PPM1 G77K and UNG1 M13I WERE RE-RUN on a dedicated plate after this panel's two runs
  ## (12_replication/07_ppm1_replication.R), 10 wells against 10 controls on an
  ## editor-only background, and sep30 supersedes their aug24 rows here. aug24 gave them
  ## 3 wells each -- PPM1 +17.2 on an interval from -17 to +52 -- which cannot speak to
  ## whether the independent arm confirms the variant, and the shape channel below claims
  ## exactly that. sep30 is also the run the prose quotes for both strains, so panel and
  ## text now sit on one number. Only sep30 is used: oct03 is a bad run and oct02
  ## disagrees with sep30 on magnitude (see that script's header).
  fu <- fread(file.path(ms_results("12_replication", "07_ppm1_replication"),
                        "per_run.csv"))[run == "sep30",
                        .(label = gene, rate = est, lo = lower_cl, hi = upper_cl)]
  stopifnot(nrow(fu) > 0L, fu$label %chin% pv$label)
  pv[fu, on = "label", `:=`(rate = i.rate, lo = i.lo, hi = i.hi)]

  ## Same replication criterion as the HDR panel: the independent arm's 95% interval
  ## excludes zero AND its sign matches the screen. Sign agreement alone counted BSP1,
  ## POL31, PPM1 and UNG1 as agreeing on intervals that span zero -- 14/20 becomes 10/20,
  ## against 58/109 in the HDR arm, so the two panels sit on one definition. On sep30 PPM1
  ## clears it (+9.5, 4.6 to 14.4) and UNG1 still does not (+2.7, -1.0 to +6.4).
  pv[, replicated := (lo > 0 | hi < 0) & sign(rate) == sign(screen_pct)]
  pv  <- dedupe_labels(pv)   # SCR_1 and SCR_2 both resolve to "SCR1 noncoding"

  ggplot(pv, aes(screen_pct, rate)) +
    geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
    ## identity line, same style as the cross-screen inset and the HDR panel. Both axes
    ## are %/gen, so y = x is the "the re-made strain reproduced the screen effect" line.
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey55",
                linewidth = 0.4) +
    ## 95% intervals. For an aug24 guide with several clones the bar spans the clones
    ## (min lower, max upper), so it shows spread across independent transformants; for a
    ## sep19 guide it is the emmeans contrast interval. Different in kind -- the legend
    ## should say "95% interval" and not claim one definition covers both.
    geom_linerange(aes(ymin = lo, ymax = hi), colour = "grey78", linewidth = .4) +
    ## TWO channels, as in the HDR panel. SHAPE carries replication -- filled triangle =
    ## the independent arm confirmed the call, the same mark and the same criterion as
    ## there. FILL carries DIRECTION, which shape alone loses: a circle can be a variant
    ## that went the right way but not significantly, or one that went the wrong way, and
    ## those are different failures.
    geom_point(aes(shape = replicated, fill = agree), size = 2.5, stroke = 0.35,
               colour = "grey25") +
    scale_fill_manual(values = c(`TRUE` = "#7570B3", `FALSE` = "grey75"), name = NULL,
                      labels = c(`TRUE` = "same direction", `FALSE` = "opposite"),
                      guide = guide_legend(override.aes = list(shape = 21), order = 2)) +
    ggrepel::geom_text_repel(aes(label = aa), size = 2.1, fontface = "italic",
                             colour = "black", max.overlaps = Inf,
                             box.padding = .4, min.segment.length = 0,
                             segment.size = .22, segment.colour = "grey65",
                             ## Labels may use the LOWER part of the headroom but not
                             ## reach the legend, which ggrepel cannot see. Capping at
                             ## the tallest interval instead was too tight: PPM1, IPL1
                             ## W33stop and BEM2 all sit near +10 and their labels had
                             ## nowhere to go but on top of each other.
                             ylim = c(NA, max(pv$hi, na.rm = TRUE) +
                                      0.10 * diff(range(c(pv$lo, pv$hi), na.rm = TRUE))),
                             seed = 1, show.legend = FALSE) +
    scale_shape_manual(values = c(`TRUE` = 24, `FALSE` = 21), name = NULL,
                       labels = c(`TRUE` = "replicated (P < 0.05)",
                                  `FALSE` = "not replicated"),
                       guide = guide_legend(override.aes = list(fill = "grey60"),
                                            order = 1)) +
    ## r/P MOVED TOP-RIGHT. It held the top-left corner and forced the legend down to
    ## 0.88, i.e. out of the headroom band and into the data. Top-right is empty: the
    ## points run bottom-left to top-right and the tallest of them is PPM1 at +14.
    annotate("text", x = Inf, y = Inf, hjust = 1.06, vjust = 1.6, size = 2.7,
             colour = "grey30",
             parse = TRUE,
             label = { .ct <- cor.test(pv$screen_pct, pv$rate)
                       rp_label(.ct$estimate, .ct$p.value) }) +
    ## Headroom for the in-panel legend. The y range is now set by the sep30 intervals
    ## rather than aug24's -17-to-+52 on PPM1, which is the tighter and more honest axis
    ## but leaves the top of the panel as the only empty region -- so ggrepel fills it,
    ## and it is exactly where the legend and the r annotation sit. The extra top
    ## expansion is the space those two occupy; ggrepel is kept out of it by the repel
    ## ylim above rather than by hoping the labels land elsewhere.
    scale_y_continuous(labels = fixed_ticks(0, width = 6),
                       expand = expansion(mult = c(0.05, 0.30))) +
    labs(x = "pooled screen estimate (%/gen)", y = "individual base editing (%/gen)") +
    theme_fig(10) +
    theme(axis.title = element_text(size = 8),
          axis.title.y = element_text(size = 8, vjust = -1.5, margin = margin(r = 1)),
          ## Legend TOP-LEFT, inside the panel: that quadrant is strong screen depletion
          ## against positive plate growth, which nothing occupies -- the points run
          ## bottom-left to top-right. It was bottom-right, where ggrepel wanted to put
          ## YGR079W C164Y, and then below the panel, which cost height.
          ## Was 0.88, to sit under the r/P annotation in the same corner. The
          ## annotation now sits top-right, so the legend takes the corner and fits
          ## ENTIRELY inside the headroom the y scale adds -- which is what keeps it
          ## clear of the labels, since the repel ylim bans them from that band.
          legend.position = c(0.02, 0.99), legend.justification = c(0, 1),
          legend.margin = margin(0, 0, 0, 0),
          legend.key.size = unit(9, "pt"), legend.text = element_text(size = 8))
}
