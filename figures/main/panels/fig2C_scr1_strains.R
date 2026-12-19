## Figure 3F — the two scR1 variants rebuilt as arrayed strains, against the control's
## own spread.
##
## SCR_1 edits the invariant A340-G341-G342 of the Srp54p loop; SCR_2 edits three PAIRED
## bases in the helix that closes it. The screen's ordering holds in independent culture.
##
## The variant is the X axis (user, 2026-10-12). It used to be the facet strip, while
## the ticks read control / individual base editing / pooled screen -- so the name of the
## thing that varies was above the panel and the ticks spent their width on a phrase that
## is not a variable: every well here is an individually edited strain. Three columns now,
## one per strain, and the variant is where a reader looks for it.
##
## The control is drawn once. There is one plate control, nine wells, and the faceted
## version copied it into both facets -- eighteen points for nine wells, which the legend
## had to apologise for. One column, nine points, no caveat.
##
## No pooled-screen column. The screen estimate for each variant was drawn beside its
## wells as a diamond and interval. It is a different measurement on a different y
## quantity and it made a three-column panel out of a two-strain comparison; the screen
## effects for both variants are in the prose and on panel D, which is where the -22.2
## %/gen is already annotated. This panel answers one question: do the rebuilt strains
## grow worse than the control.
##
## Well level, not a contrast interval. Two strains and two intervals give the reader
## nothing to judge the intervals against: an interval either looks convincing or does
## not. Ten control wells show what the assay's own spread is, and against that the two
## distributions do not overlap it at all.
##
## Growth rate in %/GENERATION, the same unit as the screen, each well already expressed
## against the plate control, so the control sits at 0 with its own scatter and that
## scatter is the yardstick the two variants are read against.
##
## Caveat on the top variant, stated because the number is quotable: -58.6 %/gen exceeds
## the largest effect anywhere in the pooled screen (-42.7 %/gen). That strain enters
## exponential phase ~22 h after the control, so its rate is fitted over a different part
## of the run and is inflated by the lag. Its AUC, which is integrated growth rather than
## a fitted slope and so survives the lag, is -83.1% against the control. The ORDER of
## the two variants is the same on either metric; only the magnitude of the top one
## depends on the choice.
##
## Reads:  results/12_replication/04_scr1_validation/scr1_wells.csv
##         results/08_noncoding/05_scr1_structure_domains/scr1_variants_annotated.csv
##         results/08_noncoding/06_srpdb_global_alignment/srpdb_per_base.csv
## Returns: a ggplot. Writes nothing.

fig2C_scr1_strains <- function() {
  RES <- ms_results("12_replication", "04_scr1_validation")
  w   <- fread(file.path(RES, "scr1_wells.csv"))
  nm  <- scr1_variant_names()

  VAR <- nm[order(match(strain, c("SCR_1", "SCR_2"))), name]
  ## The longer allele name is broken over two lines: at 8 pt "C324T/C326T/C327T" is
  ## wider than the third of the panel its column gets.
  LAB <- stats::setNames(sub("^(C324T/C326T/)", "\\1\n", VAR), VAR)
  XLV <- c("control", VAR)

  wl <- rbindlist(c(
    list(data.table(x = "control",
                    ## NOT `key =`: data.table() reads that as the key argument, not as
                    ## a column, and errors with "some columns are not in the data.table"
                    pct = w[strain == "control", rate_vs_control_pct], kcol = "control")),
    lapply(VAR, function(v) {
      sn <- nm[name == v, strain]
      data.table(x = v, pct = w[strain == sn, rate_vs_control_pct], kcol = sn)
    })))
  wl[, x := factor(x, XLV)]

  ## scr1_strains.csv WAS read here and never used -- it carried the bracket's geometry
  ## (ybar, tick) and its psup()-formatted P (stat), all of which went with the bracket.
  ## 04_scr1_validation.R no longer writes it: the per-strain contrast table it came from
  ## was built on an AUC metric plate_reader_analyses has since stopped emitting, and
  ## nothing read any of it. The wells are the panel.

  KEY_COL <- c(SCR1_VAR_COL, control = "grey45")

  ggplot(wl, aes(x, pct, colour = kcol)) +
    geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3, colour = "grey60") +
    ## Wider boxes and bigger points. At 0.26 and size 1.3 the ten wells of a strain read
    ## as a smudge; the panel exists to show that the two distributions do not touch the
    ## control's, and that needs the points to be individually visible.
    geom_boxplot(aes(group = x), width = 0.55, outlier.shape = NA, linewidth = 0.3,
                 fill = NA, colour = "grey55") +
    geom_point(position = position_jitter(width = 0.16, height = 0, seed = 1),
               size = 1.9, alpha = 0.85) +
    scale_colour_manual(values = KEY_COL, guide = "none") +
    ## No significance bracket. It was a horizontal bar with two end ticks carrying a P
    ## above it, control against base editing, one per facet. The bracket existed only to
    ## anchor that P, so removing the P removes the whole annotation rather than leaving
    ## a bar pointing at nothing. The wells and their intervals are what the panel is
    ## read for, and the screen estimate is drawn beside them for the comparison; the P
    ## is still in `rate_p` in the emitting table if the text ever wants it.
    scale_x_discrete(drop = FALSE, labels = LAB) +
    ## 0.05 at the top, not 0.20: the extra headroom was reserved for the significance
    ## bracket and the P above it, and with those gone it was empty space.
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    ## GROWTH, not "effect". Each well is a growth rate expressed against the plate
    ## control, so the control sits at zero with its own scatter and the two strains are
    ## read against that scatter.
    labs(x = NULL, y = "growth (%/gen)") +
    theme_fig(10) +
    ## Bottom margin to line up with C. align = FALSE in compose() lets every panel size
    ## its own region, which is what gives C and the alignments their full width -- but it
    ## also means two panels sharing a row do not share a baseline. C spends the space
    ## under its panel on a legend and D on two-line tick labels, so D's axis sat 50 px
    ## (0.17 in) below C's. Measured from the composed figure, not guessed.
    ## Bottom margin back to 4. The 16 was measured against C's one-row legend; at the
    ## 8 pt floor that legend is two rows and C's axis moved, so the old number no longer
    ## lines the two up and the space is better spent on the tick labels.
    ## Bottom margin aligns this panel's axis with D's (user, 2026-10-12). compose() runs
    ## align = FALSE, so each panel sizes its own region and two panels sharing a row do
    ## not share a baseline: D stacks a tick row and an axis title under its panel, C only
    ## a tick row, so C's axis line sat 21 px (0.07 in at 300 dpi) lower. 5 pt is that
    ## gap, measured off the composed PNG rather than guessed. It was 15 pt while D's
    ## legend sat below the panel; the legend is inside D now. Re-measure if D gains or
    ## loses a row beneath it.
    theme(plot.margin = margin(14, 4, 9, 10),
          ## UPRIGHT NOW. The rotation existed because "individual" is one word and too
          ## wide for its column; the allele names break on a slash and fit horizontally.
          axis.text.x = element_text(size = 8, lineheight = 0.95),
          strip.background = element_rect(fill = "grey95", colour = NA),
          strip.text = element_text(size = 8, face = "bold"),
          panel.grid.major.x = element_blank(),
          legend.position = "none")
}
