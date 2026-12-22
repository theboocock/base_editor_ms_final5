## Supplementary figure — guide-library design (S2). Backs the main-text
## screen-design paragraph. Data only (the design schematic lives with the
## platform-note diagrams, not here).
##   A: library composition by designed variant class.
##   B: guides per gene across verified ORFs (the tiling-density claim).
##   C: predicted edit multiplicity, pooled across the design.
##   D: predicted edit multiplicity split by variant class.
##   E: saturation of the CBE-targetable space — taken vs possible, by class.
##
## The main text cites this figure in three places for three different reasons:
## S2A for how many guides were designed and how they split by class, S2B for
## tiling density per gene, and S2C for how many cytosines a guide edits.
##
## E answers the question A cannot: a count of designed guides says nothing about
## how much of the reachable space that count represents. The denominator is every
## variant an NGG-PAM CBE guide COULD install, so the panel is drawn as the taken
## fraction sitting inside the possible total rather than as a bare percentage --
## 86.6% of stops is a different claim from 71.3% of missense partly because the
## two denominators differ by an order of magnitude, and a percentage alone hides
## that. Each category therefore carries its own n on the axis.
##
## Layout is two rows (A B C / D E) rather than one row of five: at one row the
## five panels would need a ~12 in figure, and rewrapping keeps every panel at the
## same 2.4 x 3.3 in it had when the figure was four wide.
## Output: the manuscript-numbered library_design figure in figures_final/supplementary/.

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("load_frozen.R")
source("figures/supplementary.R")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(cowplot)
})
setDTthreads(1)
RES <- ms_results("02_screen_design", "02_multi_edit_breakdown")

th <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 9),
        axis.line = element_line(linewidth = 0.5),
        axis.ticks = element_line(linewidth = 0.5),
        legend.margin = margin(1, 1, 1, 1), legend.box.margin = margin(0, 0, -5, 0),
        legend.text = element_text(size = 8),
        plot.margin = margin(4, 8, 4, 10),
        axis.text.x = element_text(angle = 30, hjust = 1))

lib <- fread(file.path(ms_results("02_screen_design", "01_library_composition"),
                       "library_composition.csv"))
mul <- fread(file.path(RES, "multi_edit_breakdown.csv"))
byc <- fread(file.path(RES, "multi_edit_by_class.csv"))
lv  <- function(k) lib[metric == k]$count

cpal <- c(nonsynonymous = "#FC8D62", synonymous = "#E78AC3",
          noncoding = "#66C2A5", `premature stop` = "#8DA0CB",
          `non-targeting` = "grey65")

## ── Panel A: composition by designed variant class (vertical) ──────────────
## The control bar is a sliver, and that is honest. 993 non-targeting guides
## against 190,630 nonsynonymous is 0.5% of the tallest bar, so on a linear axis it
## is a few pixels. A log axis would make the five look comparable and destroy what
## the panel is for, which is that the library is overwhelmingly nonsynonymous. Every
## bar already carries its count above it, so the sliver prints its own number.
##
## The 75 randomers are not here. They are the other control class (random-sequence
## guides) and 01_library_composition.R drops them before counting, so they are in
## neither `targeting_guides` nor `library_total`. Adding them would put a bar on the
## panel for guides that appear in no total the manuscript quotes.
comp <- data.table(
  class = c("nonsynonymous", "synonymous", "noncoding", "premature stop",
            "non-targeting"),
  n = c(lv("nonsynonymous"), lv("synonymous"), lv("noncoding"), lv("PTC"),
        lv("rguide_controls")))
## non-targeting pinned LAST rather than sorted in by count: it is not a designed
## variant class, and ordering it among them would read as a fifth one.
comp[, class := factor(class, levels = c(
  comp[class != "non-targeting"][order(-n), as.character(class)], "non-targeting"))]
p_A <- ggplot(comp, aes(class, n, fill = class)) +
  geom_col(width = 0.72) +
  ## 2.1 not 2.5: the fifth bar narrowed the spacing and at 2.5 the synonymous and
  ## noncoding counts (nearly equal bars, so labels at the same height) ran together.
  geom_text(aes(label = format(n, big.mark = ",")), vjust = -0.4, size = 2.1) +
  scale_fill_manual(values = cpal, guide = "none") +
  scale_y_continuous(limits = c(0, max(comp$n) * 1.12),
                     labels = function(x) format(x, big.mark = ",", scientific = FALSE),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "guides in library") + th

## ── Panel B: pooled edit multiplicity ──────────────────────────────────────
## mpal IS DEFINED HERE, not beside the panel that used to own it, because both this
## panel and the by-class one below now key on cytosine count and must do it with the
## same colours. One flat blue here (user, 2026-10-15) left the reader to work out that
## this panel's four bars and the next panel's four fills were the same four categories.
mpal <- c(`1` = "#c6dbef", `2` = "#6baed6", `3` = "#2171b5", `4` = "#08306b")

em <- mul[edit_multiplicity %in% c("single (1)", "two (2)", "three (3)", "four (4)")]
em[, lab := factor(c("1", "2", "3", "4"), levels = c("1", "2", "3", "4"))]
em[, frac := count / mul[edit_multiplicity == "design_total"]$count]
em[, pctlab := ifelse(frac < 0.01, "<1%", sprintf("%.0f%%", 100 * frac))]
## NO KEY: the x axis already names the four categories, so a legend would print them
## a second time and cost the panel width it needs for the counts above each bar.
p_B <- ggplot(em, aes(lab, count, fill = lab)) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = mpal, guide = "none") +
  geom_text(aes(label = sprintf("%s\n(%s)", format(count, big.mark = ","), pctlab)),
            vjust = -0.3, size = 2.3, lineheight = 0.9) +
  scale_y_continuous(limits = c(0, max(em$count) * 1.22),
                     labels = function(x) format(x, big.mark = ",", scientific = FALSE),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "cytosines edited\nper guide (predicted)", y = "guides") +
  th + theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

## ── Panel C: edit multiplicity split by class ──────────────────────────────
clab <- c(PTC = "premature stop", nonsynonymous = "nonsynonymous",
          synonymous = "synonymous", noncoding = "noncoding")
byc[, class := factor(clab[consequence_class],
                      levels = c("premature stop", "nonsynonymous", "synonymous", "noncoding"))]
byc[, mult := factor(bases.edited, levels = 1:4)]
## Completed to a full class x level grid before dodging. multi_edit_by_class.csv only
## carries the levels a class actually has, and synonymous has no 4-cytosine guides, so
## its row set is 1-3. position_dodge divides each category's width by the number of
## groups PRESENT there, so without this the synonymous level-3 bar was drawn as the
## third of three and sat under the other classes' level-4 slot. Zero-filling makes the
## absent level an empty slot instead of a shifted bar.
byc <- byc[CJ(class = unique(class), mult = factor(1:4, levels = 1:4)),
           on = .(class, mult)][is.na(count), count := 0L]
byc[, prop := count / sum(count), by = class]
## Dodged, not stacked (user: "D is hard to read", 2026-10-15). As a 100% stacked bar
## the 3- and 4-cytosine levels were slivers at the top of each column -- 0.1 to 10.1%
## and at most 0.8% -- and no two classes shared a baseline, so the one comparison the
## panel exists to make could not be made by eye. It was also drawing the 4 level for
## synonymous, which has no 4-cytosine guides at all, as a hairline rather than as
## absent. Dodging puts every level on the axis and makes the empty cell empty.
##
## LABELLED, because dodging alone does not rescue the small levels: at 0.1% the 3 bar
## for synonymous is still under a pixel. The number is what carries those two levels;
## the bar carries 1 and 2, which is where the difference between classes actually is.
## Keyed on the count, not the share. A threshold on prop printed synonymous level 3
## (39 guides, 0.055%) and synonymous level 4 (no guides at all) both as "0", which is
## the one distinction the zero-fill above exists to preserve. "0" now means the class
## has no guide at that multiplicity; "<0.1" means it has some.
## An absent level gets NO label: a slot with neither bar nor number reads as absent,
## and a "0" printed there sat on top of the "<0.1" belonging to the level beside it.
byc[, lab := fcase(count == 0L, NA_character_,
                   100 * prop < 0.1, "<0.1",
                   default = sprintf("%.1f", 100 * prop))]
p_C <- ggplot(byc, aes(class, prop, fill = mult)) +
  geom_col(width = 0.78, colour = "white", linewidth = 0.15,
           position = position_dodge(width = 0.82)) +
  geom_text(aes(label = lab), position = position_dodge(width = 0.82),
            vjust = -0.35, size = 1.9, colour = "grey25") +
  scale_fill_manual(values = mpal, name = "cytosines edited", drop = FALSE) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "share of designed guides") +
  th + theme(legend.position = "bottom",
             legend.key.size = unit(0.32, "cm"),
             legend.title = element_text(size = 8))

## ── Panel B: guides per gene (tiling density) ──────────────────────────────
## Verified ORFs only, matching the main-text sentence; the median is the
## reported statistic because the distribution is right-skewed by long genes.
gpg <- fread(file.path(ms_results("02_screen_design", "05_gene_coverage_by_orf_class"),
                       "guides_per_gene_classified.csv"))[orf_classification == "Verified"]
gpg_med <- median(gpg$n_guides)
p_B_cov <- ggplot(gpg, aes(n_guides)) +
  geom_histogram(binwidth = 5, fill = "#8DA0CB", colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = gpg_med, linetype = 2, colour = "grey25", linewidth = 0.4) +
  annotate("text", x = gpg_med, y = Inf, vjust = 1.6, hjust = -0.12, size = 2.5,
           label = sprintf("median %d", gpg_med)) +
  scale_x_continuous(limits = c(0, 200), oob = scales::oob_squish) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "guides per gene", y = "verified ORFs") +
  th + theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

## ── Panel E: saturation of the CBE-targetable space ────────────────────────
## `could` is every variant an NGG-PAM CBE guide could install anywhere in the
## genome; `tried` is how many of those the array actually carries a guide for.
## Drawn as the taken fraction nested inside the possible total: the grey bar IS
## the denominator, so the reader sees the size of the space and the share of it
## in the same mark. The n is repeated on the axis because a bar length read off
## a shared axis is not a number anyone can quote.
## Ordered by saturation, not by size, with the pooled row pinned to the top.
sat <- fread(file.path(ms_results("02_screen_design", "04_cbe_targetable_saturation"),
                       "cbe_guide_saturation.csv"))
slab <- c(overall = "all classes", stop_gained = "premature stop",
          synonymous = "synonymous", noncoding = "noncoding",
          nonsynonymous = "nonsynonymous")
sat[, key := slab[scope]]
## formatC, not format(): format() pads every value to the widest one, which puts
## a stray gap after "n =" on all but the largest row.
sat[, lab := sprintf("%s\n(n = %s)", key, formatC(could, big.mark = ",", format = "d"))]
sat <- sat[order(scope != "overall", -frac)]
sat[, lab := factor(lab, levels = rev(lab))]
## Panel A's fills, by class, so the same word is the same colour across the
## figure; the pooled row is grey because it is not one of those classes.
p_E <- ggplot(sat, aes(lab)) +
  geom_col(aes(y = could), width = 0.68, fill = "grey88") +
  geom_col(aes(y = tried, fill = key), width = 0.68) +
  geom_text(aes(y = tried, label = sprintf("%.1f%%", 100 * frac)),
            hjust = -0.18, size = 2.5) +
  scale_fill_manual(values = c(cpal, `all classes` = "grey45"), guide = "none") +
  scale_y_continuous(limits = c(0, max(sat$could) * 1.1),
                     labels = function(x) format(x / 1000, big.mark = ","),
                     expand = expansion(mult = c(0, 0))) +
  coord_flip() +
  labs(x = NULL, y = "CBE-targetable variants (thousands)") +
  th + theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
             axis.text.y = element_text(lineheight = 0.85))

for (nm in c("A", "B", "C", "D", "E")) {
  p <- list(A = p_A, B = p_B_cov, C = p_B, D = p_C, E = p_E)[[nm]]
  d <- if (nm == "E") c(3.4, 3.2) else c(2.6, 3.2)
}
## Two rows of (A B C) / (D E). Each panel keeps the 2.4 x 3.3 in it occupied when
## the figure was a single row of four; only the wrapping changed.
top <- cowplot::plot_grid(p_A, p_B_cov, p_B, nrow = 1,
                          labels = c("A", "B", "C"),
                          label_size = 12, label_fontface = "bold",
                          rel_widths = c(1, 1, 0.95))
bot <- cowplot::plot_grid(p_C, p_E, nrow = 1,
                          labels = c("D", "E"),
                          label_size = 12, label_fontface = "bold",
                          rel_widths = c(1, 1.5))
fig <- cowplot::plot_grid(top, bot, ncol = 1, rel_heights = c(1, 1))
ggsave(supp_figure_path("library_design"), fig, create.dir = TRUE, width = 7.4, height = 6.6,
       dpi = 300, device = ragg::agg_png)
cat(sprintf("saved library-design supp figure to %s\n", supp_figure_path("library_design")))
