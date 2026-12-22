## Supplementary figure — base-editor platform (S1). Backs Supplementary Note
## "platform". ONE PANEL, SO NO TAG: the MoClo cloning-workflow placeholder that used
## to be panel A was dropped (user, 2026-10-14), and a lone panel tagged "A" would be
## an A with nothing to be A of.
##   ADE1 red-colony editing efficiency by plasmid origin and gRNA promoter.
## Output: the manuscript-numbered platform figure in figures_final/supplementary/.

source("load_frozen.R")
source("figures/supplementary.R")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2)
})

th <- theme_classic(base_size = 9) +
  theme(legend.position = "top", legend.title = element_blank(),
        legend.margin = margin(1, 1, 1, 1), legend.box.margin = margin(0, 0, -5, 0),
        legend.text = element_text(size = 8),
        axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 9),
        axis.line = element_line(linewidth = 0.5),
        axis.ticks = element_line(linewidth = 0.5),
        plot.margin = margin(4, 6, 4, 10))

## ── wetlab optimization (ADE1 red-colony editing) ───────────────────────────
wet <- fread(file.path(ms_results("01_modular_platform", "01_wetlab_optimization"),
                       "wetlab_tests.csv"))
## reshape to baseline (a) vs selected (b) per comparison, with readable labels.
.o <- wet[grepl("origin", comparison)]
.t <- wet[grepl("tRNA promoter", comparison)]
## Arm "a" is the first row of each Fisher table and "b" the second, so origin runs
## CEN then 2um and promoter runs SP58 then GG204. No role/fill: the deployed backbone
## is GG203, which is low copy, so colouring 2um as "selected" labelled the arm that
## was not used, and at P = 0.13 nothing selected it.
cmp <- data.table(
  group = c("Plasmid origin", "Plasmid origin", "gRNA promoter", "gRNA promoter"),
  cond  = c("centromeric (CEN)", "high-copy (2µm)",
            "Pol III", "Pol III–tRNA"),
  pct   = c(.o$red_pct_a, .o$red_pct_b, .t$red_pct_a, .t$red_pct_b),
  lo    = c(.o$lo_a, .o$lo_b, .t$lo_a, .t$lo_b),
  hi    = c(.o$hi_a, .o$hi_b, .t$hi_a, .t$hi_b))
cmp[, cond := factor(cond, levels = cond)]
## Explicit, so facet order does not depend on how the locale collates "gRNA"
## against "Plasmid"; this order matches the materials and methods.
cmp[, group := factor(group, levels = c("Plasmid origin", "gRNA promoter"))]
ann <- data.table(
  group = factor(c("Plasmid origin", "gRNA promoter"), levels = levels(cmp$group)),
  lab = c(sprintf("OR %.2f, P = %.3f", .o$or, .o$p),
          sprintf("OR %.2f, P = %.3f", .t$or, .t$p)))
p_B <- ggplot(cmp, aes(cond, pct)) +
  geom_col(width = 0.7, fill = "grey72") +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.18, linewidth = 0.4) +
  ## above the whisker, not the bar, so the label never sits inside the interval
  geom_text(aes(y = hi, label = sprintf("%.0f%%", pct)), vjust = -0.6, size = 2.6) +
  geom_text(data = ann, aes(x = 1.5, y = 104, label = lab), inherit.aes = FALSE,
            size = 2.5, colour = "grey30") +
  facet_grid(~ group, scales = "free_x", space = "free_x") +
  scale_y_continuous(limits = c(0, 110), expand = expansion(mult = c(0, 0))) +
  ## ADE1, settled by the user (2026-10-19), matching the caption, the Plasmids and
  ## Yeast strains sections, and fig3B_ade1_editing.R. The file and metric names around
  ## this assay said ade2 until 2026-11-10 and now say ade1 too.
  labs(x = NULL, y = "% red (ADE1 stop-codon edit)") +
  th + theme(axis.text.x = element_text(angle = 30, hjust = 1),
             strip.background = element_rect(fill = "grey92", colour = NA),
             strip.text = element_text(size = 8, face = "bold"))


## 4.0 x 3.3 in: two facets of two bars with angled condition labels. The composite
## gave this panel half of 7.3 in; standing alone it keeps about the same plot width.
ggsave(supp_figure_path("platform"), p_B, create.dir = TRUE, width = 4.0, height = 3.3,
       dpi = 300, device = ragg::agg_png)
cat(sprintf("saved platform supp figure to %s\n", supp_figure_path("platform")))
