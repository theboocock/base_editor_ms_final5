## Figure 3D — deleting UNG1 reduces C-to-T editing at a reporter.
##
## An ADE1 guide designed to install a premature stop turns a colony red when the edit
## succeeds, so the red fraction is an editing readout rather than a growth one. The
## contrast is ung1-delta against UNG1, and the uninduced pair is the control that makes
## it attributable to editing: with the editor off, the red fraction collapses below 1%
## in both genotypes and the difference disappears.
##
## Both conditions are drawn, and this is the point of the panel. Induced alone would be
## a 7-fold difference that could equally be a property of the strains; the uninduced pair
## sitting flat at zero is what rules that out.
##
## NO COLOUR. The accent that used to mark ung1-delta here is the same orange panel A
## uses for a depleted variant, and the same one panel D used for BE3 -- three meanings
## on one hue in one figure. The genotypes are on the axis and there are four bars.
##
## Error bars are exact binomial (Clopper-Pearson), computed in the emitting script and
## read here. Not a standard error: glucose is 5/1250 and 3/1378, and a symmetric
## interval on those runs below zero, which would draw a whisker into negative colonies.
## At these counts the galactose intervals are narrow (77.9-83.5 against 9.5-13.3), which
## is itself the result -- the two genotypes are nowhere near each other.
##
## The test is Fisher's exact on the 2x2 of red against white, one per carbon source,
## run in the emitting script. Both brackets sit at the same height although the glucose
## bars are near zero: the same comparison was made in both conditions and the panel
## should say so in the same place, which is what makes P = 0.49 underneath a floating
## bracket legible as a null rather than as a missing test.
##
## Counts are printed on every bar, glucose included. 5/1,250 is a far more convincing
## statement of "nothing happened" than 0.40%, and the induced pair at 628/777 against
## 127/1,122 is more convincing than two percentages.
##
## Reads:  results/12_replication/06_ung1_editor_cost/ade1_red_white.csv
##           (counts and red_lo_pct/red_hi_pct, the exact binomial bounds)
##         results/12_replication/06_ung1_editor_cost/numbers.csv (the two Fisher P)
##         This file runs no test.
## Returns: a ggplot. Writes nothing.

fig3B_ade1_editing <- function() {
  R <- file.path(.MS5_ROOT, "results", "12_replication", "06_ung1_editor_cost")
  made_by <- "analysis/12_replication/06_ung1_editor_cost.R"
  rw <- ms_read(file.path(R, "ade1_red_white.csv"), made_by)
  n  <- ms_read(file.path(R, "numbers.csv"), made_by)
  g  <- function(k) n$value[n$metric == k][1]

  ## TWO LINES. On one, "galactose (editor on)" is wider than its facet at this panel's
  ## share of a 9 in figure and clipped to "galactose (editor on". Wrapping keeps both the
  ## carbon source and what it does to the editor, which is the whole point of the strip.
  CARB <- c(galactose = "galactose\n(editor on)", glucose = "glucose\n(editor off)")
  GT   <- c(WT = "UNG1", ung1d = "ung1Δ")
  stopifnot(all(rw$carbon %chin% names(CARB)), all(rw$genotype %chin% names(GT)))
  d <- rw[, .(induction = factor(CARB[carbon], levels = unname(CARB)),
              genotype  = factor(GT[genotype], levels = unname(GT)),
              pct = red_pct, lo = red_lo_pct, hi = red_hi_pct, red, total)]

  ## Percent only, counts in the caption. The label used to carry "(663/748)" under each
  ## percentage, and at 8 pt "(2/1,070)" is about 40 pt wide against a 23 pt column, so
  ## the two editor-off labels overprinted each other and no amount of spacing fixed it:
  ## the string is wider than the space a bar gets. The counts are not lost information
  ## on the panel either -- every bar carries an exact binomial interval, which is what n
  ## buys you, so the denominators were stating the precision twice.
  ##
  ## Two decimals below 1%, one above: 0.22% and 0.4% are different numbers.
  ## THE LABEL IS n, NOT THE PERCENTAGE (user, 2026-10-12). The height of the bar is the
  ## percentage and the error bar is its precision, so printing the number on top said
  ## the same thing a third time. What the panel could not show is how many colonies each
  ## bar rests on, which ranges from 748 to 1,154 and is the reason the editor-off bars
  ## have intervals that tight.
  d[, lab := sprintf("n = %s", format(total, big.mark = ","))]

  ## No vertical stagger. Lifting one label to clear the other was worse than the
  ## collision it fixed: on an axis where height IS the quantity, drawing 0.26% above
  ## 0.19% reads as the larger value. The labels are separated horizontally instead, by
  ## the x expansion, which encodes nothing.
  d[, ylab := hi]

  ## One bracket per carbon source, both at the same height, spanning the two genotypes.
  rng  <- max(d$hi)
  ybar <- rng * 1.18
  tick <- rng * 0.025
  PV   <- stats::setNames(c(g("ade1_gal_fisher_p"), g("ade1_glu_fisher_p")), unname(CARB))
  br   <- data.table(induction = factor(unname(CARB), levels = unname(CARB)),
                     stat = vapply(PV[unname(CARB)], psup, character(1)))

  ## Genotype matrix, matching panel B. Same reasoning and same reading order: the rows
  ## that vary first, the constants underneath. Here BOTH factors that change are on the
  ## panel -- UNG1 across the pair and galactose across the facets -- so the matrix also
  ## replaces the facet strips, which were carrying "galactose (editor on)" and
  ## "glucose (editor off)" as a second vocabulary for the same thing.
  ##
  ## gRNA IS + HERE AND - IN PANEL B, and that contrast is the point of having the row on
  ## both. This assay programs a stop in ADE1 and scores red colonies, so it needs a
  ## guide; B measures what the deaminase costs with no target at all.
  ## Carbon source is not a matrix row. It is a condition the whole half of the panel was
  ## grown in, not a component a strain carries, and "+ + - -" says that far less plainly
  ## than the words do. It goes back to a strip over each half; the matrix keeps the three
  ## things that are genotype.
  ## Name the guide's target. "gRNA +" here against "gRNA -" in panel B is the contrast
  ## that makes the pair readable, but only if a reader can see this guide has a job:
  ## it programs a stop in ADE1 and the readout is the red colony that follows.
  ## The gene is ADE1, settled by the user (2026-10-19). Prose and plot labels were
  ## fixed then; the paths and keys were left saying ade2 on the argument that they are
  ## join keys rather than reader-facing text. THAT ARGUMENT WAS WRONG and they were
  ## renamed 2026-11-10: this file, the output ade1_red_white.csv, the metric keys
  ## (ade1_wt_gal_red_pct, ade1_gal_fisher_p) and n_ade1_excluded in the guide-array
  ## table. An identifier naming the wrong gene is read by the next person as a fact
  ## about the experiment, and a tree whose names disagree with its prose makes every
  ## such disagreement look deliberate. Only the historical filename
  ## data/wetlab/ung1_ade2_red_white.csv still says ade2, because that is what the file
  ## was called; it is superseded and not read (see 06_ung1_editor_cost.R).
  ## Note for anyone checking the biology: both ade1 and ade2 mutants accumulate the red
  ## pigment, so the phenotype alone never disambiguated the two.
  ##
  ## One line now that the colony counts have come off the bars: the left pad this needs
  ## was what squeezed them, and they are gone.
  ## Row order matches panel B: BE3, then UNG1, then the guide. Ordering each panel by
  ## "whichever rows vary go first" put BE3 on top in B and UNG1 on top here, so the two
  ## matrices sat side by side with their rows transposed and a reader had to re-read the
  ## names in each. One order across both is worth more than per-panel optimisation.
  ## NO COUNT ROW (user, 2026-10-12). It was tried as a fourth matrix row and sat wrong
  ## in the composed figure; the denominators are in the caption, where they were before.
  GROWS <- c("BE3", "UNG1", "ADE1 stop gRNA")
  GENO <- data.table::CJ(genotype = levels(d$genotype), induction = levels(d$induction),
                         row = GROWS, sorted = FALSE)
  GENO[, induction := factor(induction, levels = levels(d$induction))]
  GENO[, sign := data.table::fcase(
         row == "UNG1" & genotype %like% "ung1", "\u2212",
         default = "+")]
  GENO[, row := factor(row, levels = GROWS)]
  ## same fractions as panel B, measured off this panel's own span (0 to ybar * 1.10),
  ## so the three rows land at the same height under both axes
  GENO_F <- c(0.115, 0.195, 0.275)
  GENO[, yy := -(ybar * 1.10) * GENO_F[as.integer(row)]]
  GLAB <- GENO[genotype == levels(d$genotype)[1] &
               induction == levels(d$induction)[1], .(induction, row, yy)]

  ggplot(d, aes(genotype, pct)) +
    geom_col(width = .62, fill = "grey65", colour = "grey25", linewidth = .25) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = .16, linewidth = .3,
                  colour = "grey25") +
    ## Editor-off labels staggered. Both glucose bars sit at ~0.2%, so their labels are
    ## drawn at the same height a bar's width apart and ran together into
    ## "(2/1,070(3/1,154)". Lifting the second clears it without shrinking the text below
    ## the floor or dropping a count.
    ## No significance bracket (user, 2026-10-12). The test is in the prose, where it is
    ## quoted once with its statistic; the panel shows the two fractions and their
    ## intervals, which do not overlap, and does not also assert the comparison.
    ## strips BELOW the panel: the carbon source labels a pair of genotype columns, so it
    ## reads as a second axis tier under them rather than as a heading over them
    facet_wrap(~ induction) +
    geom_text(data = GENO, inherit.aes = FALSE,
              aes(x = genotype, y = yy, label = sign), size = 2.81, colour = "grey25") +
    geom_text(data = GLAB, inherit.aes = FALSE, aes(y = yy, label = row),
              x = 0.40, hjust = 1, vjust = 0.5,
              size = 2.47, colour = "grey35") +
    ## No scale expansion: coord_cartesian's ylim below already carries the headroom, and
    ## the two compound. With both, a 32% expansion landed on top of an already-padded
    ## limit and the axis ran past 180 for an 89% bar.
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    ## left pad for the row names, as in panel B
    ## Row names live outside the panel, so they cost no column width. Inside, a one-line
    ## "ADE1 stop gRNA" needed 2 category widths of left pad and the two editor-off
    ## percentages were squeezed until they touched -- the label is an annotation about
    ## the panel, not a position in it, so it belongs in the margin.
    scale_x_discrete(expand = expansion(add = c(0.55, 0.40))) +
    ## ylim pinned to the bars so the matrix falls OUTSIDE the panel: geom_text trains the
    ## scale, and without this the axis stretches down to include the rows and draws them
    ## inside the plot area as though they were data
    coord_cartesian(ylim = c(0, ybar * 1.10), clip = "off") +
    labs(x = NULL, y = "red colonies (%)") +
    theme_fig() +
    ## strips and tick labels both off: the matrix carries the genotype AND the carbon
    ## source, so the strips were naming the same contrast a second way
    theme(strip.background = element_blank(),
          strip.text = element_text(size = 8, colour = "grey25"),
          ## labels off, ticks on -- the ticks are what anchor the matrix columns to
          ## the bars above them
          axis.text.x = element_blank(),
          ## left margin carries the row names, bottom carries the three rows themselves
          ## bottom matched to panel B's so the two x axes land at the same height
          plot.margin = margin(4, 4, 52, 62),
          panel.spacing.x = unit(7, "pt"))
}
