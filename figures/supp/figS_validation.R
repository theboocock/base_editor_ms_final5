## Supplementary figure — individually reconstructed variants, three independent readouts.
##
## Backs the arrayed-validation paragraph. Each panel is a DIFFERENT measurement of the
## same 20-guide panel, so the figure reads as one claim measured three ways, with the
## volcano placing those 20 guides inside the whole screen.
##   A: variant-level volcano -- every scored guide, effect against FDR, with the
##      arrayed panel ringed and named. Backs "17,784 variants depleted and 225
##      enriched". Reused panel: figures/panels/figS_volcano_scatter.R.
##   B: plate-reader growth RATE of the separately reconstructed strains against the
##      pooled screen estimate. r = 0.78, 14/20 agreeing in direction, n = 20 strains.
##      Reused panel: figures/panels/figS_plate_reader.R.
##   C: colony formation on inducing versus non-inducing plates against the screen
##      estimate -- a LETHALITY readout, not a growth rate (rho = 0.726, r = 0.861,
##      n = 20 guides; CYR1's two plates are pooled upstream in 04).
##   D: Sanger genotyping of 120 colonies from 16 targets, as the per-colony call
##      breakdown. This is the panel that bounds the other three: a target whose
##      colonies are mostly WILDTYPE was never edited, so its plate-reader and colony
##      readouts measure an unedited strain.
##
## A AND B ARE SOURCED, NOT REWRITTEN. They are main-figure panel files that already
## build; C and D are new and have no panel file because nothing else draws them.
##
## WHY NOT THE HOUSE base_size = 9 `th`. Two of the four panels are main-figure panels on
## theme_fig(10), and a 9 pt panel beside a 10 pt one reads as a rendering accident. `th`
## here is theme_fig(10) plus the house tweaks, so all four panels share a type size.
##
## Reads: data/cache/cbe_df.qs (via load_screen(), for A and B)
##        results/11_validation_panel/04_survival_vs_screen/{survival_vs_screen,correlations}.csv
##        results/11_validation_panel/05_sanger_genotyping/per_colony_calls.csv
##        results/11_validation_panel/10_edit_completeness_by_burden/call_distribution.csv
## Output: figures_final/supplementary/figS_validation.png
##         (+ separate panels under figures_final/<out>_panels/)

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("figures/_setup.R")   # sources _scaffolds/output_paths.R and units.R
suppressPackageStartupMessages({ library(cowplot) })
setDTthreads(1)

for (f in c("figS_volcano_scatter", "figS_plate_reader"))
  source(panel(f))

FIG <- file.path("figures_final", "supplementary")
SUR <- ms_results("11_validation_panel", "04_survival_vs_screen")
SAN <- ms_results("11_validation_panel", "05_sanger_genotyping")
CMP <- ms_results("11_validation_panel", "10_edit_completeness_by_burden")

th <- theme_fig(10) +
  theme(axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 9),
        axis.line = element_line(linewidth = 0.5),
        axis.ticks = element_line(linewidth = 0.5),
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 8))

## ── Panels A and B: reused main-figure panels ──────────────────────────────
d   <- load_screen()
p_A <- figS_volcano_scatter(d)
p_B <- figS_plate_reader(d)

## ── Panel C: colony formation on inducing vs non-inducing plates ───────────
## `survival` is galactose colonies / glucose colonies for one culture, so 1 is "the
## editor cost nothing" and 0 is "no colony formed once the editor was induced".
## x is `worst_pct`: a spacer with several editable cytosines installs several variants
## and the culture dies if ANY of them is lethal, so the guide-level predictor is the
## MOST depleting variant it can make -- which is what 04_survival_vs_screen.R correlates.
##
## COLOUR IS DIR_COL, not the orange/green the producing script used. In this manuscript
## #FC8D62 / #66C2A5 mean essential / non-essential, and this split is depleted / not,
## which is exactly what DIR_COL names.
sv  <- fread(file.path(SUR, "survival_vs_screen.csv"))
cr  <- fread(file.path(SUR, "correlations.csv"))

## One row per guide: CYR1's two plates are POOLED at the count level in 04 (1/134 and
## 0/128 become 1/262), so the table arrives with 20 rows and the headline fit is the
## one the panel draws. This script used to average the two plates itself and quote a
## separate "CYR1 runs averaged" fit; averaging two ratios is not the pooled ratio, and
## the interval it produced was the mean of two intervals rather than the pooled one.
hd  <- cr[analysis == "SCR identity corrected (headline)"]
if (nrow(hd) != 1L) stop("[13] headline row missing from survival correlations.csv")
if (nrow(sv) != hd$n)
  stop(sprintf("[13] survival table has %d rows, the fit used %d", nrow(sv), hd$n))
sv[, call := factor(fifelse(screen_call == "significantly depleted",
                            "depleted", "not significant"), levels = names(DIR_COL))]

## GENOTYPE LABELS, the same ones panel A carries. The survival table is keyed on the
## culture label ("SCR_1", "IPL1_2"), which names a tube rather than a variant; A
## resolves those to the edit through the panel file and the screen table, so B does it
## the same way or the two panels name the same strain differently.
.vp  <- fread(file.path(ms_results("11_validation_panel", "01_guide_estimates"),
                        "validation_guide_estimates.csv"))
.key <- merge(.vp[, .(label, guide)], add_variant_label(d)[, .(guide, aa)],
              by = "guide")[, .(label, aa)]
sv <- merge(sv, unique(.key, by = "label"), by = "label", all.x = TRUE)
sv[is.na(aa), aa := label]
## This panel never deduped, so BOTH scR1 rows printed "SCR1 noncoding" and the reader
## could not tell which point was which. The Figure 2 names are distinct by construction.
sv <- name_scr1(sv)

p_C <- ggplot(sv, aes(worst_pct, survival)) +
  ## 1 is the no-cost line, 0 the floor; both are reference values, not data
  geom_hline(yintercept = 1, linetype = 2, colour = "grey55", linewidth = 0.4) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_linerange(aes(ymin = ci_lo, ymax = ci_hi), colour = "grey78", linewidth = 0.4) +
  geom_point(aes(fill = call), shape = 21, size = 2.3, stroke = 0.35, colour = "grey25") +
  scale_fill_manual(values = DIR_COL, name = "screen call (FDR < 0.05)",
                    breaks = c("depleted", "not significant"),
                    labels = c(depleted = "depleted",
                               `not significant` = "not depleted")) +
  ggrepel::geom_text_repel(aes(label = aa), size = 2.1, fontface = "italic",
                           colour = "black", max.overlaps = Inf, box.padding = 0.35,
                           min.segment.length = 0, segment.size = 0.22,
                           segment.colour = "grey65", seed = 1, show.legend = FALSE) +
  ## Spearman, not Pearson: survival is a lethality ratio and the screen estimate is a
  ## growth-rate difference, so rank agreement is the question the units support.
  annotate("text", x = -Inf, y = Inf, hjust = -0.06, vjust = 1.6, size = 2.7,
           colour = "grey30", parse = TRUE,
           label = sprintf("rho == %.2f * \",\" ~ italic(P) == %s * \",\" ~ italic(n) == %d",
                           hd$spearman_rho,
                           sub("e([+-]?)0*(\\d+)", " %*% 10^\\1\\2",
                               sprintf("%.1e", hd$spearman_p)), hd$n)) +
  labs(x = "pooled screen estimate (%/gen)",
       y = "colony formation (induced / uninduced)") +
  th +
  ## No vjust pull on the y title: that trick is B's, and it only works there because
  ## B's tick labels are padded to a fixed width. Here they are three characters wide
  ## and the title lands on top of them.
  ## Legend upper-left: that quadrant is strong screen depletion with colonies still
  ## forming, which nothing occupies -- the points run bottom-left to top-right -- and it
  ## sits below the rho annotation, which holds the very top.
  theme(axis.title = element_text(size = 8),
        legend.position = c(0.02, 0.82), legend.justification = c(0, 1),
        legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(9, "pt"),
        legend.title = element_text(size = 7.5), legend.text = element_text(size = 7.5))

## ── Panel D: Sanger genotyping, per-colony calls per target ────────────────
## CATEGORICAL fill, not a ramp (user, 2026-10-19: the four greens were unreadable).
## These are KINDS of outcome, not degrees of one: a transversion is a converted base
## that went to the wrong product, which is not a weaker version of a non-clonal colony.
## The old sequential greens put the two a reader most needs to separate adjacent on one
## hue (#A1D99B mixed against #C7E9C0 transversion), which at this bar width is not a
## distinction at all. The greys still carry "no conversion", so the one ordering that
## IS real -- converted against unconverted -- survives the change.
##
## AVOIDED, and the reason each is spoken for: #CA0020 is depleted in panel B, #7570B3
## is "same direction" in panel A, #FC8D62 / #66C2A5 are essential / non-essential
## throughout the manuscript, and the green TRANCHE_COL ramp means HDR tranche strength
## in figs. S7 and S10. Green survives here on ONE swatch, the complete edit, where it
## reads as success rather than as a scale.
CALL_LV  <- c("EDITED", "PARTIAL_MULTI", "MIXED", "TRANSVERSION", "WILDTYPE", "UNRESOLVED")
## TRANSVERSION is a CONVERSION outcome and keeps a colour, not a grey: the base was
## edited, just not to T. Only the last two are grey, and both mean no conversion.
## SHORT keys, with the definitions moved to the caption. This panel is a third of the
## figure's width; two columns of parenthetical labels ("transversion (C to G or A)")
## did not fit and the right-hand column was clipped at the panel edge in the composed
## figure. A legend is a key, not a glossary -- the caption now says what each call
## means, which is where a reader looks for a definition anyway.
CALL_LB  <- c("complete edit", "partial edit", "mixed colony",
              "transversion", "wild type", "unresolved")
CALL_COL <- stats::setNames(c("#238B45", "#3288BD", "#E78AC3", "#FFD92F",
                              "grey72", "grey90"), CALL_LB)

pc <- fread(file.path(SAN, "per_colony_calls.csv"))
cd <- fread(file.path(CMP, "call_distribution.csv"))
## the pooled bar must be the SAME 120 colonies the manuscript quotes
chk <- pc[, .N, by = call][order(call)]
if (!identical(sort(chk$N), sort(cd[order(call)]$n)))
  stop("[13] per_colony_calls.csv disagrees with call_distribution.csv")

## ROW NAMES ARE THE VARIANT, NOT THE INTERNAL KEY. per_colony_calls.csv carries the
## panel's label column -- SCR_1, IPL1_2, APC11_2, YRB1_2 -- which names no genotype and
## cannot tell IPL1 W33stop from IPL1 D327N, the two IPL1 rows here. A and B both name
## their points, so a reader who finds a variant there and looks for it in this panel
## has to guess. Same derivation as A and B, deliberately: add_variant_label() then
## dedupe_labels().
##
## BUILT OVER ALL 20 PANEL GUIDES AND SUBSET AFTERWARDS. dedupe_labels() numbers
## collisions in the order it meets them, so deduping inside this panel's 16 targets
## could hand SCR1 noncoding a different 1/2 than panel B gives it. Four targets never
## reach this panel (the low-colony guides), so the two sets are not the same.
.vp  <- fread(file.path(ms_results("11_validation_panel", "01_guide_estimates"),
                        "validation_guide_estimates.csv"))
.lab <- merge(.vp[, .(label, guide)], add_variant_label(d)[, .(guide, gUID, aa)],
              by = "guide")
.lab <- name_scr1(unique(.lab, by = "label"))
.lab <- dedupe_labels(.lab)
VNAME <- stats::setNames(.lab$aa, .lab$label)
if (!all(unique(pc$label) %chin% names(VNAME)))
  stop("[13] no variant name for: ",
       paste(setdiff(unique(pc$label), names(VNAME)), collapse = ", "))

by_t <- pc[, .(n = .N), by = .(label, call)]
by_t[, label := unname(VNAME[label])]
by_t[, tot := sum(n), by = label][, frac := n / tot]
## Targets ordered by how often the full intended haplotype was recovered, with any
## evidence of conversion breaking the ties -- six targets recovered it never, and
## without the tiebreak their order is whatever the file happened to be in.
key <- by_t[, .(edited = sum(frac[call == "EDITED"]),
                any_ed = sum(frac[call %chin% c("EDITED", "PARTIAL_MULTI", "MIXED")])),
            by = label][order(edited, any_ed)]
ord <- key$label
## pooled row, drawn under a gap so it reads as a total and not as a 17th target
pool <- cd[, .(label = "all colonies", call, n, tot = sum(n), frac = n / sum(n))]
dd   <- rbind(by_t, pool[, names(by_t), with = FALSE])
dd[, label := factor(label, levels = c("all colonies", "", ord))]
dd[, call  := factor(call, levels = CALL_LV, labels = CALL_LB)]
ntot <- unique(dd[, .(label, tot)])

p_D <- ggplot(dd, aes(label, 100 * frac, fill = call)) +
  geom_col(width = 0.72) +
  geom_text(data = ntot, aes(label, 103, label = tot), inherit.aes = FALSE,
            hjust = 0, size = 2.1, colour = "grey35") +
  scale_fill_manual(values = CALL_COL, name = NULL,
                    guide = guide_legend(ncol = 2, reverse = FALSE)) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(limits = c(0, 112), breaks = c(0, 25, 50, 75, 100),
                     expand = expansion(mult = c(0, 0))) +
  coord_flip() +
  labs(x = NULL, y = "% of colonies") +
  th +
  theme(axis.title = element_text(size = 8),
        axis.text.y = element_text(size = 7),
        axis.ticks.y = element_blank(),
        legend.position = "top", legend.key.size = unit(8, "pt"),
        ## LEFT-justified: centred, the two-column box is laid out about the panel's
        ## midpoint and the right column's longest key overhangs the panel edge, where
        ## the composed figure clips it.
        legend.justification = "left",
        ## 6.5 pt, not 7: at 7 the longest key in the left column runs into the right
        ## column's swatch
        legend.text = element_text(size = 6.5),
        legend.spacing.x = unit(2, "pt"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, -6, 0))

## ── separate panels ────────────────────────────────────────────────────────
panels <- list(A = list(p_A, c(9.0, 5.0)), B = list(p_B, c(3.3, 3.4)),
               C = list(p_C, c(3.3, 3.4)), D = list(p_D, c(3.4, 3.4)))
for (nm in names(panels)) {
  p <- panels[[nm]][[1]]; dim <- panels[[nm]][[2]]
}

## ── combined: the volcano across the top, the three readouts beneath ───────
## A is 27 labelled points inside 338,670 and needs the full width; B, C and D are each
## one readout of the same 20 guides and sit in a row so they are read against each other.
## B takes the widest slot of the three: it is the only one carrying a label on every
## one of its 20 points, and at an equal third of the width ggrepel puts them on the
## legend.
## VOLCANO SPLIT OUT 2026-10-05. It was panel A here and is now its own figure
## (15_volcano.R): it is a per-GUIDE view of the whole screen, whereas B, C and D are
## the arrayed validation of 20 reconstructed variants. One figure was carrying two
## different units and two different arguments. p_A is still built above and written as
## its own panel file; only the composition changed.
fig <- cowplot::plot_grid(p_B, p_C, p_D, ncol = 3, rel_widths = c(0.37, 0.31, 0.32),
                          labels = c("A", "B", "C"),
                          label_size = 13, label_fontface = "bold")

ggsave(file.path(FIG, "figS_validation.png"), fig, width = 10.4, height = 3.6,
       dpi = 300, bg = "white", device = ragg::agg_png)

cat(sprintf("colony formation: Spearman rho = %.3f, P = %s, n = %d\n",
            hd$spearman_rho, format(hd$spearman_p), hd$n))
cat(sprintf("Sanger: %d colonies, %d targets; %s\n", sum(cd$n), uniqueN(pc$label),
            paste(sprintf("%s %d", cd$call, cd$n), collapse = ", ")))
cat(sprintf("saved arrayed-validation supp figure to %s/figS_validation.png\n", FIG))
