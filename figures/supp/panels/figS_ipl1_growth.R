## Figure 6C: does the reconstructed W33stop strain grow faster than its control?
##
## ONE ALLELE, NOT TWO. D327N was reconstructed in the same panel and is drawn on the
## track above, but its facet is gone from here. It measured -4.2 %/gen against a screen
## call of +2.3 and resolved nothing: the arrayed assay cannot separate enriched calls of
## that size from zero (four of the five direction disagreements in the 20-strain set sit
## between +2.3 and +4.2 %/gen, at or below the ~1.8 %/gen 50%-power threshold). A facet
## comparing six wells to make a point the data does not support was spending a third of
## the panel to say nothing. THE RESULT IS STILL REPORTED -- the legend carries it, and
## the track still names the allele -- so this is a plotting decision, not a quiet drop.
##
## GG203-1 is the control: editor plus blank plasmid, from the same run, and the wells
## are already expressed against it. GG203-2 never appears -- it is the plate-2 copy of
## the unedited control and grew badly (-36 to -45 %/gen); the plate project's config
## excludes it as a reference and 05_arrayed_validation_pooled drops it from the well
## table.
##
## THE FACET SURVIVES ON ONE ALLELE because its strip is where the strain and its run are
## named. With two alleles it also carried the pairing -- each measured against its own
## control, in a different experiment -- which was the stronger reason; what is left is
## weaker but real, since a reader otherwise has to go to the legend to learn which
## control these wells were expressed against.
##
## THE SCREEN IS ITS OWN COLUMN, not a mark offset beside the wells. It is a separate
## measurement of the same allele with its own interval, so it earns a column; drawn as
## an offset it collided with the facet edge and read as an annotation on the wells.

figS_ipl1_growth <- function() {
  w <- ms_read(file.path(.MS5_ROOT, "results", "12_replication",
                         "05_arrayed_validation_pooled", "wells.csv"),
               file.path("analysis", "12_replication",
                         "05_arrayed_validation_pooled.R"))
  MAP <- data.table(label = "IPL1", allele = "W33*",
                    wells = "IPL1 W33*", ctrl = "GG203-1 (control)")
  ## TWO COLUMNS, NAMED FOR THE STRAIN (user, 2026-10-12), as fig2C_scr1_strains now is.
  ## The variant was the facet strip while the ticks read "individual base editing",
  ## which is not a variable here: every well is an individually edited strain. And the
  ## pooled-screen column is gone -- the screen's estimate for W33stop is drawn on the
  ## track in panel A, where its size can be read against every other variant in the
  ## gene, so repeating it here spent a third of the panel restating one number.
  SRC <- c("control", "W33*")

  wl <- rbindlist(lapply(seq_len(nrow(MAP)), function(i) {
    m <- MAP[i]
    rbind(w[label == m$ctrl][,  .(allele = m$allele, src = SRC[1], rate)],
          w[label == m$wells][, .(allele = m$allele, src = m$allele, rate)])
  }))
  if (!nrow(wl[allele == "W33*" & src == SRC[2]]))
    stop("[fig5C] no W33stop wells; rerun script 08")
  wl[, `:=`(allele = factor(allele, MAP$allele), src = factor(src, SRC))]

  ggplot() +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_boxplot(data = wl, aes(src, rate, colour = src), fill = NA, width = 0.45,
                 linewidth = 0.35, outlier.shape = NA, show.legend = FALSE) +
    geom_point(data = wl, aes(src, rate, colour = src),
               position = position_jitter(width = 0.10, height = 0, seed = 1),
               size = 2.1, alpha = 0.9, show.legend = FALSE) +
    ## NO BRACKET AND NO P (user, 2026-10-12), as in the two UNG1 panels of figure 3. The
    ## test is quoted once in the prose; the panel shows the wells, the control they are
    ## measured against and the screen estimate beside them, and leaves the comparison to
    ## be made by eye and by the text.
    ## NEUTRAL, not the direction blue. This panel's remaining allele does go up, so
    ## DIR_COL blue would no longer contradict the data the way it did when D327N's
    ## falling wells shared the axis -- but colour here separates SOURCE (control,
    ## edited, screen), and spending the direction encoding on a column that is defined
    ## by provenance rather than by sign would make the one encoding this paper uses
    ## everywhere mean two different things. Direction is read off the axis.
    scale_colour_manual(values = stats::setNames(c("grey55", "grey20"), SRC)) +
    scale_x_discrete(drop = FALSE) +
    ## headroom back to 0.05 at the top: the 0.20 was reserved for the bracket.
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    ## GROWTH, as in fig2C_scr1_strains: each well is a rate expressed against the plate
    ## control, which is why the control column sits at zero with its own scatter.
    labs(x = NULL, y = "growth (%/gen)") +
    theme_fig(10) +
    theme(axis.title = element_text(size = 8),
          axis.text.x = element_text(size = 8, lineheight = 0.95),
          ## room for the rotated y title beside the composed panel tag
          plot.margin = margin(t = 2, r = 4, b = 2, l = 16),
          strip.background = element_rect(fill = "grey95", colour = NA),
          strip.text = element_text(size = 8, face = "bold"),
          panel.grid.major.x = element_blank())
}
