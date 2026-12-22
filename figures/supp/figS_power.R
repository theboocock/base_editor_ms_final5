## Supplementary figure — what the screen could and could not detect.
##
## Backs: "At this false-discovery threshold the screen had 80% power to detect growth
## differences of 2.4% per generation, and 50% power at 1.8% per generation."
## Both the sentence and this figure's caption read those live out of
## 04_count_power_simulation/numbers.csv (delta80_03c_pct_gen, delta50_03c_pct_gen);
## the values here are a reader's convenience, not a source -- do not quote them back.
##
## Count-based simulation only (04_count_power_simulation.R). The companion on the
## estimate scale (03b) draws beta ~ Normal(delta, se) with the observed standard errors
## held fixed, which cannot be right for a dropout screen: a depleting variant is
## measured from fewer reads, so its precision falls with its effect. 03c generates
## counts and refits with the same robust Poisson model, so that is in play. The two
## agree at the thresholds and only 03c is drawn here.
##
## ONE PANEL: power against effect size, against a FIXED |z| cutoff -- the one the real
## screen's BH-at-0.05 boundary realised, computed once and held there. It is not power
## against a per-replicate FDR; this header said that until 2026-10-15, by which time the
## script had already been switched to the fixed cut and was drawing the opposite of what
## it described.
##
## The standard-error/|z| ceiling panel was cut. It showed the median standard error
## inflating 5.9-fold between -0.5 and -30 %/gen and median |z| peaking near -20 %/gen,
## which is a real and useful bound, but it answers a different question from the
## sentence this figure backs and it is stated in the Methods in one line. Its code is
## kept below the save block so it can be restored.
##
## Power varies little across consequence class, essentiality, or the number of
## programmed bases (the Methods reads the range live from the stratum file), so the
## stratified curves in power_curve_by_stratum.csv are left as a table: four curves
## within 7% of each other is a sentence drawn badly.
##
## Reads: results/05_variant_classes/04_count_power_simulation/{power_curve_fixed,
##          se_vs_delta,numbers}.csv
## Output: the manuscript-numbered power figure in figures_final/supplementary/.
##         (+ separate panels under figures_final/<out>_panels/)

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("load_frozen.R")
source("figures/supplementary.R")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(cowplot)
})
setDTthreads(1)

C_  <- ms_results("05_variant_classes", "04_count_power_simulation")

ACCENT <- "#B2182B"

th <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 9),
        axis.line = element_line(linewidth = 0.5),
        axis.ticks = element_line(linewidth = 0.5),
        legend.text = element_text(size = 7.5),
        plot.margin = margin(4, 8, 4, 10))

nc <- fread(file.path(C_, "numbers.csv")); g <- function(k) nc[metric == k]$value

## ── A: power against effect size ───────────────────────────────────────────
## `calibrated` is the scenario the text quotes: pi1 solved so the simulation reproduces
## the observed number of rejections.
##
## No rule or scenario filter any more: 03c simulates every variant non-null against one
## fixed |z| cut, so the file holds a single curve, one row per delta. The stop() keeps a
## stale multi-rule file from being drawn as if it were that curve.
pw <- fread(file.path(C_, "power_curve_fixed.csv"))
if ("rule" %in% names(pw) || "pi1_label" %in% names(pw))
  stop("[16_power] power_curve_fixed.csv still carries rule/pi1_label columns: re-run 03c")
if (anyDuplicated(pw$delta_pct_gen))
  stop("[16_power] power_curve_fixed.csv has repeated deltas; expected one row per delta")
thr <- data.table(power = c(0.5, 0.8),
                  delta = c(g("delta50_03c_pct_gen"), g("delta80_03c_pct_gen")))

p_A <- ggplot(pw, aes(delta_pct_gen, power)) +
  geom_hline(yintercept = c(0.5, 0.8), linetype = 2, linewidth = 0.3, colour = "grey65") +
  geom_line(linewidth = 0.7, colour = ACCENT) +
  geom_point(data = thr, aes(delta, power), size = 2, colour = ACCENT) +
  geom_text(data = thr, aes(delta, power, label = sprintf("%.1f %%/gen", delta)),
            hjust = -0.18, vjust = 1.7, size = 2.7, colour = "grey25") +
  annotate("text", x = 4.4, y = 0.8, label = "80%", size = 2.5, vjust = -0.5,
           hjust = 1, colour = "grey40") +
  annotate("text", x = 4.4, y = 0.5, label = "50%", size = 2.5, vjust = -0.5,
           hjust = 1, colour = "grey40") +
  scale_y_continuous(labels = function(v) sprintf("%.0f%%", 100 * v),
                     limits = c(0, 1), expand = expansion(mult = c(0.01, 0.03))) +
  ## to 4.4, not the curve's full 6: power is at 99% by 4 and the rest is blank
  coord_cartesian(xlim = c(0, 4.4)) +
  labs(x = "true effect (%/generation)",
       y = sprintf("power (|z| > %.2f)", g("fixed_z_cut"))) +
  th

## ── save ───────────────────────────────────────────────────────────────────
ggsave(supp_figure_path("power"), p_A, create.dir = TRUE, width = 4.2, height = 3.4,
       dpi = 300, bg = "white", device = ragg::agg_png)

cat(sprintf("power (count-based): 80%% at %.2f %%/gen, 50%% at %.2f %%/gen\n",
            g("delta80_03c_pct_gen"), g("delta50_03c_pct_gen")))
cat(sprintf("saved power supp figure to %s\n", supp_figure_path("power")))

## ── CUT 2026-10-08: the detection-ceiling panel ────────────────────────────
## Restore by un-commenting and putting p_B back into a plot_grid beside p_A.
if (FALSE) {
  ## ── B: precision collapses where the effects are largest ───────────────────
  sv <- fread(file.path(C_, "se_vs_delta.csv"))
  ## SE as FOLD INFLATION, not in fit units: the absolute per-hour values are meaningless
  ## beside a %/generation axis, and the claim is a ratio. se_inflation is relative to the
  ## -0.5 %/gen row, which 03c writes. Second axis scaled so both curves fill the panel.
  sc <- max(sv$se_inflation) / max(sv$abs_z_median)

  p_B <- ggplot(sv, aes(delta_pct_gen)) +
    geom_hline(yintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey65") +
    geom_line(aes(y = se_inflation, colour = "standard error (fold)"), linewidth = 0.7) +
    geom_point(aes(y = se_inflation, colour = "standard error (fold)"), size = 1.4) +
    geom_line(aes(y = abs_z_median * sc, colour = "median |z|"), linewidth = 0.7) +
    geom_point(aes(y = abs_z_median * sc, colour = "median |z|"), size = 1.4) +
    annotate("text", x = 21, y = max(sv$abs_z_median) * sc, vjust = 1.9, hjust = 0,
             size = 2.6, colour = "grey25",
             label = sprintf("|z| peaks at %.1f\nnear −20 %%/gen",
                             max(sv$abs_z_median))) +
    scale_colour_manual(values = c("standard error (fold)" = ACCENT,
                                   "median |z|" = "grey35"), name = NULL) +
    scale_y_continuous(name = "standard-error inflation (fold)",
                       expand = expansion(mult = c(0.03, 0.14)),
                       sec.axis = sec_axis(~ . / sc, name = "median |z|")) +
    labs(x = "true depletion (%/generation)") +
    th + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
               legend.key.size = unit(10, "pt"),
               legend.background = element_rect(fill = alpha("white", 0.8), colour = NA))
}
