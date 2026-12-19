## Figure 3A — how often each noncoding subclass depletes, against the control.
##
## SIDEWAYS, because the categories are the long thing here. Ten class names at 40 degrees
## cost a third of the panel's height and are read at an angle; horizontal they are read
## straight and the bar length is the rate, not a second encoding of it.
##
## No essential premature stops. They are not a noncoding subclass, and at 49.5% their bar
## is five times the longest real one -- it sets the axis and squashes every class the
## panel is about into the first sixth of it. Dropping them rescales the axis from 0-60%
## to 0-11% and the classes separate. The stop comparison is a statement about MAGNITUDE
## and belongs in B, where it is one.
##
## No noncoding RNA genes either (user, 2026-10-14). They are the one real class with no
## host gene to be stratified by, so on a panel whose whole structure is the essentiality
## split they could only be drawn as one rate repeated across both facets -- a row that
## looks like two measurements agreeing and is not. Their 8.7% is in the Results text,
## and B still carries them as a box, so nothing is lost but the misleading row.
##
## Non-targeting is the floor, kept in and drawn last. 2.4% is what this callset gives on
## guides with no target, so every bar above it is read against a measured null rather
## than against zero.
##
## Split from a single panel that carried rate and effect together on one axis. One axis
## could serve one of them; see _retired_fig2A_rate_and_effect.R.
##
## Reads:  results/08_noncoding/02_noncoding_rates_and_loci/{noncoding_subclass_effects.csv,
##           noncoding_subclass_rates_pooled.csv}
##         results/08_noncoding/03_subclass_rate_adjustment/rna_gene_top_variants.csv
## Returns: a ggplot. Writes nothing.

## The loci the noncoding Results actually name. VERIFIED AGAINST manuscript.Rmd, not
## assumed: RPR1 was in this list and does not belong -- its only occurrence in the
## manuscript is inside an R-chunk comment explaining why the `essential` flag is FALSE
## for RNA genes, and it is never discussed as a result. CDC65 and SNR128 are named in
## prose with their effects; SCR1 is the subject of the rest of the figure and is added
## separately where a panel wants it.
NAMED_IN_TEXT <- c("CDC65", "SNR128")

.a_data <- function() {
  RATE_RES <- ms_results("08_noncoding", "02_noncoding_rates_and_loci")
  ADJ_RES  <- ms_results("08_noncoding", "03_subclass_rate_adjustment")
  RATE_BY  <- "analysis/08_noncoding/02_noncoding_rates_and_loci.R"
  ADJ_BY   <- "analysis/08_noncoding/03_subclass_rate_adjustment.R"
  eff   <- ms_read(file.path(RATE_RES, "noncoding_subclass_effects.csv"), RATE_BY)
  rates <- ms_read(file.path(RATE_RES, "noncoding_subclass_rates_pooled.csv"), RATE_BY)
  rv    <- ms_read(file.path(ADJ_RES,  "rna_gene_top_variants.csv"),         ADJ_BY)
  eff[, eff := -pct]
  eff[, grp := fcase(label == "essential premature stop", "essential premature stop",
                     label == "non-targeting",            "non-targeting",
                     label == "noncoding RNA gene",       "noncoding RNA gene",
                     default = "other noncoding")]
  list(eff = eff, rates = rates, rv = rv)
}

## One colour for noncoding, which is the figure's rule: CLASS_COL is what Figure 1C and
## Figure 2A give these classes and a bar here must not mean something a bar there does
## not. An earlier draft invented a second green to separate RNA genes from the other
## subclasses; the row labels already do that, and the extra hue only implied a
## distinction the palette does not carry.

.fill3 <- c(`essential premature stop` = unname(CLASS_COL[["premature stops"]]),
            `noncoding RNA gene`       = unname(CLASS_COL[["noncoding"]]),
            `other noncoding`          = unname(CLASS_COL[["noncoding"]]),
            `non-targeting`            = unname(CLASS_COL[["non-targeting"]]))

fig2A_depletion_rates <- function() {
  ## Split by host-gene essentiality, side by side as figure 1C does it (user,
  ## 2026-10-13). Pooled bars understated the panel's own argument: promoters pooled sit
  ## at 5.8% against a 2.4% floor, but promoters of ESSENTIAL genes sit at 10.9%, and
  ## the essentiality contrast the Results sentence reports was visible only in a
  ## supplementary figure.
  ##
  ## One row cannot be split and is drawn grey in both facets. Non-targeting guides have
  ## no target, so they have ONE rate, repeated across the two columns. 1C already
  ## repeats its non-targeting row this way; the grey is what stops the repetition
  ## reading as two measurements that happen to agree, and it is the control colour
  ## everywhere else in the manuscript.
  A <- ms_results("08_noncoding", "03_subclass_rate_adjustment")
  ess <- ms_read(file.path(A, "subclass_adjusted_rates.csv"),
                 "analysis/08_noncoding/03_subclass_rate_adjustment.R")
  d <- .a_data()
  pool <- copy(d$rates)[label == "non-targeting"]

  ## One vocabulary: the adjusted table writes "promoter <=250 bp", the manuscript and
  ## every other panel write "promoter 0-250 bp".
  ess[, label := sub("promoter \u2264250 bp", "promoter 0-250 bp", label)]
  ess[, block := fifelse(essential, "Essential", "Non-essential")]
  setnames(pool, "rate", "pct")
  ## one row per facet for each unstratified class, same value in both
  pool <- rbind(copy(pool)[, block := "Essential"], copy(pool)[, block := "Non-essential"])

  ## No coding benchmark on this panel (user, 2026-10-13). Premature stops were added
  ## and then taken out again: at 49.5% in essential genes they forced a per-facet axis
  ## and pushed every noncoding bar the panel exists for into the left fifth. The
  ## coding comparison lives in the supplement instead, as table S11 -- twelve rows of
  ## odds ratios with their denominators, which is what the sentence it backs needs and
  ## what a bar forty points longer than its neighbours could not show. It was briefly a
  ## forest plot (figS_nc_vs_nonsyn.R, deleted 2026-12-07) before becoming a table.
  b <- rbind(ess[, .(label, block, pct, n, n_dep, split = TRUE)],
             pool[, .(label, block, pct, n, n_dep, split = FALSE)])
  add_binom_ci(b, dep = "n_dep", tot = "n")

  ## Ordered by the essential rate, which is the contrast the panel is for; ordering on
  ## the pooled rate put 5' UTR above intron on the strength of its denominator.
  ## Levels run bottom-up on a ggplot y axis, so the vector is built in display order
  ## and reversed.
  ord  <- rev(ess[essential == TRUE][order(-pct), label])
  b[, label := factor(label, levels = c("non-targeting", ord))]
  b[, block := factor(block, levels = c("Essential", "Non-essential"))]
  ## Colour encodes class, not essentiality. The facet strip carries essentiality, as it
  ## does in 1C, so colouring the bars by it would spend a hue on something already said
  ## -- and ESS_COL's two hues ARE CLASS_COL's premature-stops and nonsynonymous, so
  ## orange would mean "essential" here and "nonsynonymous" one figure earlier.
  ##
  ## TWO FILLS. Blue is the noncoding class colour, the same one 1C gives its noncoding
  ## bar and 2B its noncoding points; every real row here is a noncoding class, so they
  ## all take it. Grey is the non-targeting floor, as everywhere. The third hue this
  ## panel briefly carried was for the ncRNA row, which is gone.
  b[, fill_grp := fifelse(label == "non-targeting", "non-targeting", "regulatory")]

  FILL <- c(regulatory      = unname(CLASS_COL[["noncoding"]]),
            `non-targeting` = unname(CLASS_COL[["non-targeting"]]))

  ggplot(b, aes(pct, label, fill = fill_grp)) +
    geom_col(width = 0.72, colour = "grey20", linewidth = 0.2, show.legend = FALSE) +
    ## the baseline in BOTH facets: theme_classic gives the axis line to the axis, and
    ## with facet_grid only the leftmost panel has one, so the right column would float.
    geom_vline(xintercept = 0, colour = "black", linewidth = 0.5) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y",
                  width = 0.3, linewidth = 0.3, colour = "grey30") +
    ## the rate past the INTERVAL, not past the bar, or the two collide on any row whose
    ## CI is wider than the label's offset
    geom_text(aes(x = hi, label = sprintf("%.1f%%", pct)),
              hjust = -0.14, size = 2.47, colour = "grey20") +
    scale_fill_manual(values = FILL) +
    ## One shared X scale, unlike 1C. 1C frees its scales because essential premature
    ## stops reach 50% against 11% non-essential, and a shared axis would render the
    ## right-hand column as stubs. With no coding class here the two columns differ only
    ## twofold, so they can share, and sharing is what makes the panel comparable left
    ## to right: a bar's LENGTH means the same thing in both facets, which is the point
    ## of putting them side by side.
    ##
    ## Same scale, different widths (user, 2026-10-14). scales + space together are what
    ## give that: space = "free_x" sizes each panel in proportion to its own range, so
    ## the data-to-inch mapping comes out IDENTICAL in the two panels and only the
    ## physical width differs. A bar's length still means the same thing on both sides,
    ## which scales = "free_x" alone destroyed -- on its own 0-6 axis the non-targeting
    ## floor was drawn two thirds as long as downstream and stopped looking like a
    ## floor. The non-essential panel now stops just past its data instead of carrying
    ## ten points of empty axis to match essential intron's confidence interval.
    facet_grid(. ~ block, scales = "free_x", space = "free_x") +
    ## Additive, not multiplicative, now that space = "free_x" is on. A mult expansion
    ## gives each panel a share of its OWN range, which was 4.0 units on the left and
    ## 1.4 on the right, and the rate labels need about 2 -- so the right panel clipped
    ## "5.0%" while the left had room to spare. In data units, with one scale across
    ## both panels, an additive pad is the same physical gap on both sides.
    scale_x_continuous(expand = expansion(mult = c(0, 0), add = c(0, 2.4))) +
    labs(x = "% depleted", y = NULL) +
    theme_fig(10) +
    theme(panel.grid.major.y = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = 8, hjust = 0),
          strip.clip = "off",
          panel.spacing.x = unit(10, "pt"),
          axis.text.y = element_text(size = 8),
          plot.margin = margin(6, 4, 2, 2))
}
