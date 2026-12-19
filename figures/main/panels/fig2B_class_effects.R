## Figure 3B — how large the effects are, noncoding against essential premature stops.
##
## A answers how OFTEN; this answers how MUCH, and the two need different axes, which is
## why they are two panels. Constants and the shared loader come from
## fig2A_depletion_rates.R, which figure2.R sources first.
##
fig2B_class_effects <- function() {
  d <- .a_data()
  e <- d$eff[grp != "non-targeting"]
  e[, g := factor(grp, c("essential premature stop", "noncoding RNA gene",
                         "other noncoding"),
                  labels = c("essential\npremature stop", "noncoding\nRNA genes",
                             "other\nnoncoding"))]

  ## The three loci the prose names, all marked. SCR1 is this figure's subject and keeps
  ## its variant colour, which is what ties this point to C-G. CDC65 and SNR128 are named
  ## in the same paragraph with their effects and are what the comparison against
  ## essential premature stops is ABOUT, so a reader sent here by that sentence has to be
  ## able to find them; unmarked they were two of several hundred jittered points.
  ## Hollow points, black labels for those two: the palette already spends its one
  ## noncoding hue on the class, and giving them a second colour would imply a
  ## distinction between them and the rest of the RNA genes that there isn't.
  ## CDC65 and SNR128: the strongest variant in each, from the rate table.
  oth <- d$rv[overlaps_cds == FALSE & rna %in% NAMED_IN_TEXT]
  setorder(oth, -pct_gen); oth <- oth[, .SD[1], by = rna]
  oth[, `:=`(eff = -pct_gen, txt = rna, col = "grey20", fill = "white", ny = 0)]

  ## BOTH REBUILT scR1 VARIANTS, not just the big one. C324T/C326T/C327T is the second
  ## allele D rebuilds and E shades, and marking it here is where the reader first meets
  ## its colour -- which is what carries it through C, D and E.
  ##
  ## Keyed, not matched on a number. rna_gene_top_variants.csv carries no variant
  ## identifier at all (rna / pct_gen / bases_edited), so pulling the second SCR1 row out
  ## of it would mean recognising it by its effect size. scr1_variants_annotated.csv is
  ## keyed on edit_idx_1based, which scr1_variant_names() resolves, and is the same table
  ## C and D read -- so all four panels name and place these two variants from one source.
  nm <- scr1_variant_names()
  sv <- merge(nm[, .(edit_idx_1based, strain, txt = paste("SCR1", name))],
              fread(file.path(ms_results("08_noncoding", "05_scr1_structure_domains"),
                              "scr1_variants_annotated.csv"))[
                , .(edit_idx_1based, pct_per_gen)],
              by = "edit_idx_1based")
  ## Its label is pushed down into the empty part of the panel. C324T/C326T/C327T is at
  ## -3.5 %/gen, which is the densest part of the cloud: the other three callouts read
  ## cleanly only because they all sit below -12 where the panel is empty, and a label left
  ## beside this point lands on jittered points with no ground under it. Nudged to join
  ## them, so all four are one column of labels on white with leaders back to their points.
  ## Keyed on the strain, not on the effect size, so it cannot silently stop applying.
  sv[, `:=`(eff = -pct_per_gen, col = unname(SCR1_VAR_COL[strain]),
            fill = unname(SCR1_VAR_COL[strain]),
            ny = fifelse(strain == "SCR_2", -9, 0))]

  scr <- rbind(oth[, .(eff, txt, col, fill, ny)], sv[, .(eff, txt, col, fill, ny)])
  scr[, g := factor("noncoding\nRNA genes", levels = levels(e$g))]

  ## one palette object, so the jitter and the box cannot drift apart
  .B_COL <- c(`essential\npremature stop` = unname(CLASS_COL[["premature stops"]]),
              `noncoding\nRNA genes`      = NCRNA_COL,
              `other\nnoncoding`          = unname(CLASS_COL[["noncoding"]]))

  ggplot(e, aes(g, eff)) +
    ## SEEDED, like every other jittered panel in this tree (fig2C, fig3A,
    ## figS_ipl1_growth all pass seed = 1). geom_jitter() draws from the session RNG and
    ## takes no seed argument, so this panel was the one figure in ms_final5 that came
    ## out different on every build -- two consecutive runs of figure2.R produced
    ## different PNGs. position_jitter(seed=) is what makes the cloud reproducible.
    geom_point(aes(colour = g), position = position_jitter(width = 0.26, height = 0,
                                                           seed = 1),
               size = 0.3, alpha = 0.18, show.legend = FALSE) +
    ## The box carries the class colour, the jitter only the spread. Unfilled, the only
    ## thing holding a class identity here was a point cloud at alpha 0.18, and ncRNA's
    ## tan is the lightest hue in the palette -- so the category read as the faintest of
    ## the three despite having 686 points. It also left the same class filled in 2A and
    ## unfilled in 2B. Light fill, grey outline kept, so the median and quartiles still
    ## read over it.
    geom_boxplot(aes(fill = g), width = 0.34, outlier.shape = NA, colour = "grey20",
                 linewidth = 0.35, alpha = 0.55, show.legend = FALSE) +
    ## One colour per class across the figure. 2A gives ncRNA its own tan because it is
    ## the class that cannot be split by host-gene essentiality; this panel matches it,
    ## so a reader moving from A to B does not meet the same class in two colours.
    ## The regulatory classes keep the shared noncoding blue in both panels.
    scale_colour_manual(values = .B_COL) +
    scale_fill_manual(values = .B_COL) +
    geom_point(data = scr, aes(fill = I(fill)),
               size = 1.9, shape = 21, stroke = 0.4, colour = "grey20",
               show.legend = FALSE) +
    ## CDC65 and SNR128 sit 0.5 %/gen apart, so the labels have to be allowed to separate
    ## vertically or repel drops one of them.
    ggrepel::geom_text_repel(data = scr, aes(label = txt, colour = I(col)), size = 2.81,
                             fontface = "italic", show.legend = FALSE,
                             direction = "y", hjust = 0, nudge_x = 0.3,
                             nudge_y = scr$ny, seed = 2,
                             min.segment.length = 0, segment.size = 0.2,
                             segment.colour = "grey60", max.overlaps = Inf) +
    ## 1.05 right, not 0.9: the longest callout is now "SCR1 C324T/C326T/C327T" at 8 pt,
    ## which ran to within 0.06 in of the panel edge.
    scale_x_discrete(expand = expansion(add = c(0.6, 1.05))) +
    labs(x = NULL, y = "effect (%/gen)") +
    theme_fig(10)
}
