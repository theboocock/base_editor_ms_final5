## Figure 5C — premature stops and missense point opposite ways in STE5, STE7 and STE11.
##
## The test the tracks only illustrated. Three protein tracks used to sit here, showing
## by eye that the stops in STE7 and STE11 sat above zero while the missense sat below.
## This panel makes that the measurement: EVERY scored variant of either class in the
## three genes, significant or not, so nothing is selected on the thing being tested.
##
## Why it matters that the stops go up. A premature stop is the cleanest null allele the
## screen makes. If a missense in the same protein depletes while the stops enrich, that
## missense cannot be acting by removing the protein, because removing the protein is
## what the stops do and it goes the other way. No gene-level classification is needed
## for this -- it is a within-protein contrast, which is why it is the claim in this
## section that cannot be argued with on grounds of how genes were grouped.
##
## The numbers are in 08_stop_vs_missense_sign.R, which tests the same rows two ways:
## the fraction with a positive point estimate (Fisher) as primary, and a Welch t on the
## effect as the companion. Pooled over the three genes it is 87% of stops positive
## against 46% of missense, OR 7.5. Genome-wide in non-essential genes the sign is the
## other way, which is what makes this a result rather than a property of the class.
## The caption carries those; the panel carries none of them, as in figure 6.
##
## Points coloured by the call, boxes drawn over EVERYTHING. The colours say which
## variants cleared FDR; the box says what the class does regardless. Both are wanted:
## the significant points are the ones a reader will look for, and the box is the thing
## the test is actually on.
##
## Reads:  cbe_df, through load_screen()
## Returns: a ggplot. Writes nothing.

.SVM_GENES <- c("STE5", "STE7", "STE11")

fig5B_stop_vs_missense <- function(d = load_screen()) {
  v <- data.table::as.data.table(d)[
    ALIAS %chin% .SVM_GENES &
    CONSEQUENCE %chin% c("stop_gained", "nonsynonymous") & !is.na(estimate)]
  if (!nrow(v)) stop("[fig5C] no scored variants for ", paste(.SVM_GENES, collapse = ", "))
  v[, pct := pct_per_gen(estimate)]
  v[, gene := factor(ALIAS, .SVM_GENES)]
  ## the call names, matching the track legend in D exactly, so one vocabulary covers
  ## both panels
  v[, cls := factor(CONSEQUENCE, c("stop_gained", "nonsynonymous"),
                    c("premature stops", "nonsynonymous"))]
  v[, dir := factor(fcase(FDR < 0.05 & estimate > 0, "enriched",
                          FDR < 0.05 & estimate < 0, "depleted",
                          default = "not significant"),
                    names(DIR_COL))]

  ## Two legends, one per channel, each keyed in a glyph the other does not use.
  ## Shape keys are grey, so they say nothing about direction; direction keys are
  ## squares, shape 15, which is in neither convention. Previously the colour keys were
  ## drawn as 16 and "not significant" came out as the same grey circle as the
  ## "nonsynonymous" key below it -- one a call, one a class, identical on the page.
  ## 17 = stop and 16 = nonsynonymous is used in five panels and stays.
  ##
  ## Not significant is drawn but not keyed: grey needs no explaining, and a combined
  ## key would also have hidden that these three genes have no depleted stop at all.
  DIR_LEG <- c("depleted", "enriched")

  ## limits from the data drawn, not from the genome-wide range: these 145 variants all
  ## sit within a few points of zero and a shared scale flattens them
  YR <- range(v$pct); YR <- YR + c(-1, 1) * diff(YR) * 0.06

  ## A beeswarm, not a boxplot. Boxes were drawn over groups of three to six premature
  ## stops, where a quartile is an interpolation between two points and the whiskers are
  ## noise given a shape that reads as structure. The swarm shows every variant, which is
  ## what the test is on, and a median crossbar carries the summary.
  ##
  ## Gene on the X axis, class dodged within it. Faceting by gene put the class name under
  ## every box, which meant six long rotated labels across three narrow facets. This keeps
  ## the two groups of a gene adjacent, which is the comparison the panel is for, and
  ## leaves three short horizontal labels.
  ##
  ## Shapes and colours match the track in D: 17 for a premature stop, 16 for a
  ## nonsynonymous, and DIR_COL for the call. Both keys are drawn HERE as well as there,
  ## which is deliberate duplication. C sits top-right and D bottom-left, so keying C's
  ## colours off D's legend meant a reader of C had to cross the figure to find out what
  ## red meant; and a panel lifted out for a talk or cropped by a reviewer has to carry
  ## its own key. The wording and order are identical in the two so the repetition reads
  ## as the same key twice, not as two keys.
  ggplot(v, aes(gene, pct, group = cls)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    ## Median under the points, and wider than the swarm. Drawn last it was legible in
    ## the dense nonsynonymous clouds but buried the stops columns, which carry only a
    ## few triangles each -- in STE5 the bar sat straight over them. Underneath but
    ## wider, its ends protrude past the points and stay readable either way.
    stat_summary(fun = median, geom = "crossbar", width = 0.66, linewidth = 0.9,
                 colour = "white", position = position_dodge(width = 0.78),
                 show.legend = FALSE) +
    stat_summary(fun = median, geom = "crossbar", width = 0.66, linewidth = 0.42,
                 colour = "grey10", position = position_dodge(width = 0.78),
                 show.legend = FALSE) +
    ggbeeswarm::geom_quasirandom(aes(colour = dir, shape = cls), dodge.width = 0.78,
                                 size = 1.5, alpha = 0.9, width = 0.16) +
    ## Median drawn last, over the points. Underneath, it disappeared entirely for the
    ## nonsynonymous groups: those carry dozens of points and the swarm painted straight
    ## over the bar, so the summary was legible only where there was nothing to summarise.
    ## The white underlay keeps it readable where it crosses the densest part of a swarm.
    scale_colour_manual(values = DIR_COL, breaks = DIR_LEG, name = NULL) +
    scale_shape_manual(values = c(`premature stops` = 17, nonsynonymous = 16),
                       name = NULL) +
    ## The direction keys are squares, shape 15, which is neither data shape. Drawn as
    ## shape 16 they were circles -- the nonsynonymous glyph -- so the legend read as
    ## though depleted and enriched applied only to nonsynonymous variants, when the
    ## direction is a property of every point in the panel, stops included. Same device
    ## figS_plate_reader.R uses for its own two-channel legend.
    ## direction first, class second, the order figure 4 and the IPL1 track use
    guides(colour = guide_legend(order = 1,
                                 override.aes = list(shape = 15, size = 1.8)),
           shape  = guide_legend(order = 2,
                                 override.aes = list(colour = "grey35", size = 1.8))) +
    coord_cartesian(ylim = YR) +
    labs(x = NULL, y = "effect (%/gen)") +
    theme_fig(8) +
    theme(axis.text = element_text(size = 8),
          axis.text.x = element_text(face = "italic"),
          ## the two keys stacked, not side by side: five entries on one line is wider
          ## than a third of a 9 in figure and the last one clips
          legend.position = "bottom", legend.box = "vertical",
          legend.margin = margin(t = -5), legend.spacing.y = unit(5, "pt"),
          ## five keys over two rows in a third of a 9 in figure: the key box has to stay
          ## at least as tall as the text or the two rows of the vertical legend box
          ## overlap each other, so the key tracks the 8 pt floor rather than sitting
          ## under it
          legend.key.size = unit(10, "pt"), legend.text = element_text(size = 8),
          legend.key.spacing.x = unit(1.5, "pt"),
          plot.margin = margin(4, 4, 2, 2))
}
