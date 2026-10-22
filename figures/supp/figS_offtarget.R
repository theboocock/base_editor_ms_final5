## Supplementary figure — off-target editing potential.
##
## Backs the fourth guide-level feature in "Variant effects are robust to
## guide-level features": guides differ in their potential to edit near-cognate
## loci, which could produce fitness effects unrelated to the programmed site.
##
##   A: how many guides carry a near-cognate genomic site (<=3 total mismatches,
##      valid NGG/NAG PAM). Most carry none.
##   B: whether that potential translates into inflated depletion. Per class, the
##      depletion rate among guides with an off-target site versus without, with
##      the odds ratio from the activity- and burden-adjusted logistic. Every
##      class sits at or below 1: off-target load does not inflate depletion, and
##      if anything tracks slightly downward, consistent with a multi-targeting
##      guide editing each site less efficiently.
##
## Output: figures_final/supplementary/figS_offtarget.png

source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(cowplot) })
FIG <- file.path("figures_final", "supplementary")
RES <- ms_results("figures_supp", "figS_offtarget")

th <- theme_classic(base_size = 10) +
  theme(axis.text = element_text(colour = "black"),
        plot.title = element_text(face = "bold", size = 11))

## ── Panel A: near-cognate site count per guide ──────────────────────────────
ot <- as.data.table(qs2::qs_read("data/frozen/offtarget_load.qs"))
ot[, bin := factor(fifelse(n_near_le3 >= 3L, "3+", as.character(n_near_le3)),
                   levels = c("0", "1", "2", "3+"))]
cnt <- ot[, .(n = .N), by = bin][order(bin)]
cnt[, pct := 100 * n / sum(n)]
fwrite(cnt, file.path(RES, "nearcognate_site_counts.csv"))
p_A <- ggplot(cnt, aes(bin, pct)) +
  geom_col(fill = "#8DA0CB", width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), vjust = -0.4, size = 3) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.08))) +
  labs(x = "near-cognate sites per guide (≤3 mismatches)", y = "% of guides",
       title = "Off-target potential") + th

## ── Panel B: does off-target load inflate depletion? ───────────────────────
## dep_ot / dep_no_ot are the measured depletion rates in each stratum;
## OR_loose is from the logistic that already carries activity and the tiered
## burden, so it is the off-target effect net of the modelled confounds.
ac <- fread("results/04_fitness_genomewide/02_offtarget_confound/per_class_association.csv")
LAB <- c(stop_gained = "premature stop", nonsynonymous = "nonsynonymous",
         noncoding = "noncoding", synonymous = "synonymous")
ac[, label := LAB[class]]
setorder(ac, -dep_no_ot)
ac[, label := factor(label, levels = rev(label))]
al <- melt(ac, id.vars = c("label", "OR_loose"),
           measure.vars = c("dep_no_ot", "dep_ot"),
           variable.name = "stratum", value.name = "rate")
al[, `:=`(pct = 100 * rate,
          stratum = factor(fifelse(stratum == "dep_ot", "with off-target site",
                                   "no off-target site"),
                           levels = c("no off-target site", "with off-target site")))]
## ORs sit in a right-aligned column at a fixed x rather than trailing each
## point: the premature-stop row is near the axis maximum and a point-relative
## label runs off the panel.
x_or <- 100 * max(al$pct / 100) * 1.34
p_B <- ggplot(al, aes(pct, label)) +
  geom_line(aes(group = label), colour = "grey70", linewidth = 0.7) +
  geom_point(aes(colour = stratum), size = 3) +
  geom_text(data = ac, aes(x = x_or, y = label,
                           label = sprintf("OR %.2f", OR_loose)),
            hjust = 1, size = 2.9, colour = "grey30") +
  scale_colour_manual(values = c("no off-target site" = "#B3B3B3",
                                 "with off-target site" = "#3182BD"), name = NULL) +
  scale_x_continuous(limits = c(0, x_or), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "% depleted", y = NULL, title = "Depletion by off-target load") +
  th + theme(legend.position = "top", legend.key.size = unit(0.35, "cm"),
             legend.text = element_text(margin = margin(r = 8)))

fig <- plot_grid(p_A, p_B, labels = c("A", "B"), label_size = 13, nrow = 1,
                 rel_widths = c(1, 1.2))
## ms_final4 wrote this twice, to plots/ as well as figures_final/. There is no plots/
## in this tree and the second copy was read by nothing.
ggsave(file.path(FIG, "figS_offtarget.png"), fig, width = 8.4, height = 3.4,
       dpi = 300, device = ragg::agg_png)
cat("=== near-cognate site counts ===\n"); print(cnt)
cat("\n=== depletion by off-target stratum ===\n")
print(ac[, .(label, dep_no_ot, dep_ot, OR_loose, p_loose)])
