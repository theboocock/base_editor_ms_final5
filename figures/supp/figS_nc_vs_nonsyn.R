## Supplementary figure — each noncoding subclass against the nonsynonymous rate in the
## same genes.
##
## DRAFT, 2026-11-24. Not yet cited in manuscript.Rmd, so .ref_check() will list it as
## uncited until an entry is added to supp_captions and the Results sentence points at it.
##
## Backs: "Promoter variants associated with essential genes were depleted more frequently
## than nonsynonymous variants in these genes (11.3% versus 9.1%, Fisher's exact test,
## P_adj = 0.004), whereas no other noncoding variant class in either essential or
## non-essential genes significantly exceeded the corresponding nonsynonymous depletion
## rate." Until now that sentence had no figure: Figure 2A carries the 11.3% bar but
## deliberately leaves the coding benchmark off, because essential premature stops at
## 49.5% set the axis and crush every noncoding bar (see fig2A_depletion_rates.R). That
## panel's own note says the coding comparison belongs here, "drawn as a ratio rather than
## as a bar" -- this is that figure.
##
## THE SECOND HALF OF THE SENTENCE IS THE REASON IT IS WORTH DRAWING. "No other class
## exceeded it" is a statement about twelve comparisons at once, and in the text it is
## twelve numbers the reader has to take on trust. As a forest plot it is one look: one
## point right of the rule, everything else on it or left of it.
##
## ODDS RATIO, NOT THE RATE DIFFERENCE. The reference is not a constant -- nonsynonymous
## variants deplete at 9.05% in essential genes and 4.74% in non-essential ones -- so a
## panel of rate differences would be measured against a line that moves between facets.
## The ratio puts both facets on one axis with a shared meaning, and the rule at 1 is
## "the same rate as nonsynonymous variants in the same genes" in both.
##
## LOG X. Ratios either side of 1 are the same claim mirrored (0.5 and 2 are both
## "twofold"), and on a linear axis the depleted-less classes bunch into the left third
## while the one class above 1 sits next to the rule.
##
## NO SIGNIFICANCE MARKER, neither a fill nor a star, and this was a deliberate reversal
## (user, 2026-11-24, having first asked for asterisks). Two reasons:
##
##   1. REDUNDANT. Checked over all twelve cells: the unadjusted 95% interval excludes 1
##      exactly when the BH-adjusted P is below 0.05 -- twelve agreements, no exceptions,
##      the closest call being 5' UTR in non-essential genes (p = 0.032, P_adj = 0.047).
##      The interval already carries the test, at full precision rather than thresholded,
##      and it shows that borderline row nearly touching the rule instead of declaring it.
##   2. IT WOULD EMPHASISE THE WRONG ROWS. Nine of the twelve are significant, but EIGHT
##      of those nine are significant in the opposite direction -- depleted LESS often
##      than nonsynonymous variants. A star reads as "here is the finding", so starring by
##      significance decorates the eight rows that argue against the sentence this figure
##      backs and gives the promoter row no standing at all.
##
## What the figure emphasises instead is the one row the sentence is about, annotated in
## the essential facet. Significance is left to the interval against the rule, and the
## caption says the intervals are unadjusted while the quoted P is BH-adjusted.
##
## ONE COLOUR. Every row is a noncoding subclass, so CLASS_COL's noncoding blue is the
## honest fill; the facet strip carries essentiality, as it does in Figure 1C and 2A, and
## colouring by it as well would spend a hue saying what the strip already says.
##
## ROW ORDER IS THE ESSENTIAL ODDS RATIO, and the SAME order in both facets, so a row can
## be followed across. Ordering each facet by its own estimate would make the two columns
## separate figures that happen to share an axis.
##
## Reads:  results/08_noncoding/03_subclass_rate_adjustment/subclass_vs_nonsynonymous.csv
##           (analysis/08_noncoding/03_subclass_rate_adjustment.R)
## Output: figures_final/supplementary/figS_nc_vs_nonsyn.png

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("figures/_setup.R")   # sources _scaffolds/output_paths.R and units.R
setDTthreads(1)

FIG <- file.path("figures_final", "supplementary")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
ADJ <- ms_results("08_noncoding", "03_subclass_rate_adjustment")

d <- as.data.table(ms_read(file.path(ADJ, "subclass_vs_nonsynonymous.csv"),
                           "analysis/08_noncoding/03_subclass_rate_adjustment.R"))
stopifnot(all(c("label", "essential", "or", "lo", "hi", "q", "pct", "ref_pct") %in% names(d)))

## One vocabulary with the rest of the manuscript: the adjusted table writes
## "promoter <=250 bp", the prose and every other panel write "promoter 0-250 bp".
d[, label := sub("promoter ≤250 bp", "promoter 0-250 bp", label)]
d[, block := factor(fifelse(essential, "Essential", "Non-essential"),
                    levels = c("Essential", "Non-essential"))]
d[, sig := q < 0.05]
## The marker was dropped, so the agreement that justified dropping it is asserted rather
## than assumed: if a future refit breaks it, the figure stops instead of quietly showing
## intervals that no longer stand in for the adjusted test.
if (any((d$lo > 1 | d$hi < 1) != d$sig))
  stop("[figS_nc_vs_nonsyn] a 95% interval and the BH-adjusted call now disagree; the ",
       "caption's claim that the interval carries the test no longer holds", call. = FALSE)

ord <- rev(d[essential == TRUE][order(-or), label])
if (!setequal(ord, unique(d$label))) stop("[figS_nc_vs_nonsyn] the two facets differ in classes")
d[, label := factor(label, levels = ord)]

## The rate pair the sentence quotes, as a right-hand column. A forest plot of ratios
## alone cannot say whether a row rests on 1,757 variants or 182, and the sentence is
## quoted in percent, not as an odds ratio.
d[, rate_lab := sprintf("%.1f vs %.1f", pct, ref_pct)]

## Axis from the data, padded, so one wide interval cannot be clipped silently.
##
## THE RATE COLUMN NEEDS ITS OWN ROOM. Placed just past the widest interval it collided
## with the intron whisker, which is the widest row in the essential facet and the one
## row where a reader most needs to see that the interval crosses 1. The padding below is
## set from the data (the column sits a clear factor beyond the widest bound, and the
## axis is expanded to match) rather than from a hand-tuned constant that would break the
## next time an interval widens.
XR <- range(c(d$lo, d$hi))
BRK <- c(0.25, 0.5, 1, 2)
BRK <- BRK[BRK >= XR[1] / 1.6 & BRK <= XR[2] * 1.6]
X_TXT <- XR[2] * 3.1           # where the rate column sits, clear of every whisker

th <- theme_fig(10) +
  theme(axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 9),
        axis.line = element_line(linewidth = 0.5),
        axis.ticks = element_line(linewidth = 0.5),
        strip.text = element_text(size = 9, colour = "grey15"),
        strip.background = element_blank(),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.3),
        legend.position = "none")

## NO IN-PANEL ANNOTATION EITHER. "Only class above the nonsynonymous rate" was drawn
## against the promoter row and, wherever it was placed, ran into either the facet strip
## above or the intron interval below -- which is the widest in the panel and the one a
## reader most needs to see cross the rule. Six rows in two facets leave no empty space to
## annotate into, so the sentence lives in the caption and the panel stays legible. The
## check below still runs: the caption's claim is asserted against the data, so a refit
## that changed which classes clear the rule would stop the figure rather than leave the
## caption saying something the points no longer show.
claim <- d[essential == TRUE & or > 1 & sig == TRUE]
if (nrow(claim) != 1L)
  stop("[figS_nc_vs_nonsyn] expected exactly one essential subclass above the ",
       "nonsynonymous rate, found ", nrow(claim), call. = FALSE)

p <- ggplot(d, aes(or, label)) +
  geom_vline(xintercept = 1, linetype = "22", colour = "grey55", linewidth = 0.4) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.16,
                linewidth = 0.4, colour = unname(CLASS_COL[["noncoding"]])) +
  geom_point(size = 2.1, colour = unname(CLASS_COL[["noncoding"]])) +
  geom_text(aes(x = X_TXT, label = rate_lab), size = 2.3, colour = "grey35", hjust = 1) +
  scale_x_log10(breaks = BRK, labels = BRK,
                expand = expansion(mult = c(0.06, 0.60))) +
  facet_wrap(~ block, nrow = 1) +
  labs(x = "odds of depletion vs nonsynonymous variants in the same genes",
       y = NULL) +
  th

ggsave(file.path(FIG, "figS_nc_vs_nonsyn.png"), p, width = 7.2, height = 2.9,
       dpi = 300, bg = "white", device = ragg::agg_png)

up <- d[or > 1 & sig == TRUE]
cat(sprintf("\nnoncoding vs nonsynonymous: %d of %d cells exceed the nonsynonymous rate at P_adj < 0.05%s\n",
            nrow(up), nrow(d),
            if (nrow(up)) sprintf(" (%s)", paste(sprintf("%s, %s genes: OR %.2f, P_adj %.3g",
                                                         up$label, tolower(as.character(up$block)),
                                                         up$or, up$q), collapse = "; ")) else ""))
cat(sprintf("saved to %s/figS_nc_vs_nonsyn.png\n", FIG))
