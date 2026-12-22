## Supplementary figure — replicate concordance & collapse to unique edits.
## Backs Supplementary Note "reproducibility". Self-contained: reads the
## result CSVs written by analysis/02_screen_design/03_gedit_reproducibility.R.
##   A: all-pairs concordance hexbin (guide 1 vs guide 2 effect), Pearson r.
##   B: per-class Pearson r among all replicate pairs (stops highest).
##   C: sign agreement rises with signal — all pairs vs either-guide-significant.
##   D: unique-edit counts by consequence after effect-independent collapse.
## Output: the manuscript-numbered reproducibility figure in figures_final/supplementary/.
##         (+ separate panels under figures_final/<out>_panels/)

source("load_frozen.R")
source("figures/supplementary.R")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(cowplot)
})
RES  <- ms_results("02_screen_design", "03_gedit_reproducibility")

## consequence palette, consistent with Figure 2 (Set2 family)
cpal <- c(nonsynonymous = "#FC8D62", synonymous = "#E78AC3",
          noncoding = "#66C2A5", stop_gained = "#8DA0CB")
clab <- c(nonsynonymous = "nonsynonymous", synonymous = "synonymous",
          noncoding = "noncoding", stop_gained = "stop gained")

th <- theme_classic(base_size = 9) +
  theme(legend.position = "top",
        legend.margin = margin(1, 1, 1, 1),
        legend.box.margin = margin(0, 0, -5, 0),
        legend.text = element_text(size = 8),
        axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 9),
        axis.line = element_line(linewidth = 0.5),
        axis.ticks = element_line(linewidth = 0.5),
        plot.margin = margin(4, 6, 4, 10))

pairs <- fread(file.path(RES, "replicate_pairs.csv"))
repro <- fread(file.path(RES, "reproducibility_summary.csv"))
ucnt  <- fread(file.path(RES, "unique_edit_counts_by_consequence.csv"))

r_all    <- repro[scope == "all_pairs"]$pearson_raw
n_edits  <- repro[scope == "all_pairs"]$n_replicated_edits

## ── Panel A: all-pairs concordance hexbin ──────────────────────────────────
p_A <- ggplot(pairs, aes(estimate_1, estimate_2)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_hex(bins = 70) +
  scale_fill_viridis_c(trans = "log10", name = "pairs") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40", linewidth = 0.4) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.5, size = 2.7,
           label = sprintf("r = %.2f\n%s replicate edits", r_all, format(n_edits, big.mark = ","))) +
  coord_equal() +
  labs(x = "guide 1 effect", y = "guide 2 effect") +
  th + theme(legend.key.height = unit(0.35, "cm"))

## ── Panel B: per-class Pearson r (all replicate pairs) ─────────────────────
## 95% CI via Fisher z-transform on n_pairs replicate pairs per class.
class_lv <- c("stop_gained", "nonsynonymous", "noncoding", "synonymous")
pb <- repro[scope %in% class_lv]
pb[, z := atanh(pearson_raw)]
pb[, se := 1 / sqrt(n_pairs - 3)]
pb[, `:=`(lo = tanh(z - 1.96 * se), hi = tanh(z + 1.96 * se))]
pb[, scope := factor(scope, levels = rev(class_lv))]
p_B <- ggplot(pb, aes(scope, pearson_raw, fill = as.character(scope))) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, linewidth = 0.4, colour = "grey25") +
  geom_text(aes(label = sprintf("%.2f", pearson_raw), y = hi), hjust = -0.3, size = 2.7) +
  scale_fill_manual(values = cpal, guide = "none") +
  scale_x_discrete(labels = clab) +
  scale_y_continuous(limits = c(0, 0.85), expand = expansion(mult = c(0, 0.02))) +
  coord_flip() +
  labs(x = NULL, y = "replicate Pearson r (all pairs, 95% CI)") +
  th

## ── Panel C: sign agreement rises with signal ──────────────────────────────
## 95% binomial CI on the sign-agreement rate (n = n_pairs per scope).
pc <- data.table(
  grp = factor(c("all replicate\npairs", "either guide\nsignificant"),
               levels = c("all replicate\npairs", "either guide\nsignificant")),
  frac = c(repro[scope == "all_pairs"]$frac_same_sign_raw,
           repro[scope == "either_hit_fdr05"]$frac_same_sign_raw),
  n    = c(repro[scope == "all_pairs"]$n_pairs,
           repro[scope == "either_hit_fdr05"]$n_pairs))
pc[, `:=`(lo = mapply(function(f, n) binom.test(round(f * n), n)$conf.int[1], frac, n),
          hi = mapply(function(f, n) binom.test(round(f * n), n)$conf.int[2], frac, n))]
p_C <- ggplot(pc, aes(grp, 100 * frac, fill = grp)) +
  geom_col(width = 0.65) +
  geom_errorbar(aes(ymin = 100 * lo, ymax = 100 * hi), width = 0.18,
                linewidth = 0.4, colour = "grey25") +
  geom_text(aes(label = sprintf("%.1f%%", 100 * frac), y = 100 * hi), vjust = -0.7, size = 2.9) +
  geom_hline(yintercept = 50, linetype = 3, colour = "grey55", linewidth = 0.4) +
  annotate("text", x = 0.55, y = 52, label = "chance", hjust = 0, vjust = 0,
           size = 2.5, colour = "grey45") +
  scale_fill_manual(values = c("grey70", "#7BAFD4"), guide = "none") +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "% guides agreeing in sign") +
  th

## ── Panel D: unique-edit counts after collapse ─────────────────────────────
ud <- melt(ucnt, id.vars = "CONSEQUENCE",
           measure.vars = c("n_unique_edits", "n_depleting_unique_edits"),
           variable.name = "kind", value.name = "n")
ud[, CONSEQUENCE := factor(CONSEQUENCE, levels = rev(class_lv))]
ud[, kind := factor(ifelse(kind == "n_unique_edits", "all unique", "depleted (FDR < 0.05)"),
                    levels = c("all unique", "depleted (FDR < 0.05)"))]
p_D <- ggplot(ud, aes(CONSEQUENCE, n, fill = kind)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_manual(values = c("all unique" = "grey75",
                               "depleted (FDR < 0.05)" = "#D6604D"), name = NULL) +
  scale_x_discrete(labels = clab) +
  scale_y_continuous(labels = function(x) format(x, big.mark = ",", scientific = FALSE),
                     expand = expansion(mult = c(0, 0.08))) +
  coord_flip() +
  labs(x = NULL, y = "unique scored variants") +
  th

## ── separate panels ────────────────────────────────────────────────────────
panels <- list(A = list(p_A, c(3.6, 3.4)), B = list(p_B, c(3.6, 3.0)),
               C = list(p_C, c(3.2, 3.2)), D = list(p_D, c(3.8, 3.0)))
for (nm in names(panels)) {
  p <- panels[[nm]][[1]]; d <- panels[[nm]][[2]]
}

## ── combined, one row ───────────────────────────────────────────────────────
## Panels C and D dropped 2026-10-05. D counted unique variants per consequence class,
## which the main text already states as four numbers in a sentence. C showed sign
## agreement rising from 60.4% across all pairs to 88.5% once one guide is significant,
## which is a restatement of A conditioned on significance rather than new evidence.
## Both panels' code is kept above so either can be restored.
## Panel B dropped too (user, 2026-12-16). Its code is kept above on the same terms.
## The figure is now the single hexbin, so it carries no panel letter: a lone "A" on a
## one-panel figure invites a reader to look for the B that is not there.
fig <- p_A
ggsave(supp_figure_path("reproducibility"), fig, create.dir = TRUE, width = 3.9, height = 3.4,
       dpi = 300, device = ragg::agg_png)
cat(sprintf("saved reproducibility supp figure to %s\n", supp_figure_path("reproducibility")))
