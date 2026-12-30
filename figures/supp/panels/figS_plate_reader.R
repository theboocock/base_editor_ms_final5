## Compare plate-reader growth rates for individually edited strains with pooled-screen
## estimates. The pooled validation table has 20 panel guides from two runs. Its rate,
## lo and hi columns measure percent differences in growth rate against the plate
## control. Use these values for growth-rate comparisons rather than the area under the
## growth curve.
## Input:
## results/12_replication/05_arrayed_validation_pooled/plate_vs_screen_pooled.csv
figS_plate_reader <- function(d) {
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
  ## Use the same August 24 and September 19 panel as Table S7 and the Results.
  ## Convert plate-reader percent differences to log-relative percent per generation.
  pv[, `:=`(rate = rate * log(2), lo = lo * log(2), hi = hi * log(2))]

  ## A strain replicates the screen call if its growth effect has the same sign and its
  ## interval excludes zero.
  pv[, replicated := (lo > 0 | hi < 0) & sign(rate) == sign(screen_pct)]
  pv  <- dedupe_labels(pv)   # SCR_1 and SCR_2 both resolve to "SCR1 noncoding"

  ggplot(pv, aes(screen_pct, rate)) +
    geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
    ## Reference diagonal for equal plotted values.
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey55",
                linewidth = 0.4) +
    ## Plot each plate contrast interval on the same scale as its point estimate.
    geom_linerange(aes(ymin = lo, ymax = hi), colour = "grey78", linewidth = .4) +
    ## Triangles mark replicated calls. Fill indicates whether the directions agree.
    geom_point(aes(shape = replicated, fill = agree), size = 2.5, stroke = 0.35,
               colour = "grey25") +
    scale_fill_manual(values = c(`TRUE` = "#7570B3", `FALSE` = "grey75"), name = NULL,
                      labels = c(`TRUE` = "same direction", `FALSE` = "opposite"),
                      guide = guide_legend(override.aes = list(shape = 21), order = 2)) +
    ggrepel::geom_text_repel(aes(label = aa), size = 2.1, fontface = "italic",
                             colour = "black", max.overlaps = Inf,
                             box.padding = .4, min.segment.length = 0,
                             segment.size = .22, segment.colour = "grey65",
                             nudge_x = ifelse(pv$label == "SCR_2", -7, 0),
                             nudge_y = ifelse(pv$label == "UNG1", 8, 0),
                             force = 2, max.iter = 20000,
                             ## Keep labels below the legend and correlation annotation.
                             ylim = c(NA, max(pv$hi, na.rm = TRUE) +
                                      0.10 * diff(range(c(pv$lo, pv$hi), na.rm = TRUE))),
                             seed = 1, show.legend = FALSE) +
    scale_shape_manual(values = c(`TRUE` = 24, `FALSE` = 21), name = NULL,
                       labels = c(`TRUE` = "replicated (P < 0.05)",
                                  `FALSE` = "not replicated"),
                       guide = guide_legend(override.aes = list(fill = "grey60"),
                                            order = 1)) +
    annotate("text", x = Inf, y = Inf, hjust = 1.06, vjust = 1.6, size = 2.7,
             colour = "grey30",
             parse = TRUE,
             label = { .ct <- cor.test(pv$screen_pct, pv$rate)
                       rp_label(.ct$estimate, .ct$p.value) }) +
    ## Reserve space above the data for the legend and correlation label.
    scale_y_continuous(labels = fixed_ticks(0, width = 6),
                       expand = expansion(mult = c(0.05, 0.30))) +
    labs(x = "pooled screen estimate (%/gen)", y = "individual base editing (%/gen)") +
    theme_fig(10) +
    theme(axis.title = element_text(size = 8),
          axis.title.y = element_text(size = 8, vjust = -1.5, margin = margin(r = 1)),
          legend.position = c(0.02, 0.99), legend.justification = c(0, 1),
          legend.margin = margin(0, 0, 0, 0),
          legend.key.size = unit(9, "pt"), legend.text = element_text(size = 8))
}
