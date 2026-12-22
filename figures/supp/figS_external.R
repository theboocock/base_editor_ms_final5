## Supplementary figure — this screen against an independently published one.
##
## Backs: "our estimates for premature stop codons in essential genes were strongly
## correlated with previously published fitness measurements (Pearson r = 0.74)", and
## the Methods sentence that names the comparison set: "stop-introducing guides in
## essential genes (n = 4,535), the class where the published screen has signal to
## compare against".
##
## The published screen is Schubert et al. 2022 (eLife 11:e79525). Its eStop library was
## folded into this design, so the two screens share SPACER SEQUENCES and the join is
## per-guide, not per-gene.
##   A: Schubert's `eStops` set -- stop-introducing guides in essential genes
##      (n = 4,535) -- this screen's per-guide effect against the published 24 h log2
##      fold change. Pearson r = 0.74.
##   B: the same join on Schubert's `Ctr3` set (n = 370), on the SAME axes. Those are
##      the published screen's silent control guides; every one of them is scored
##      synonymous here. The published screen has little spread to correlate against
##      there, and r falls to 0.26. B is the evidence for "the class where the published
##      screen has signal" -- without it A alone does not establish specificity.
##   Schubert's other two control sets (Ctr1, Ctr2) are non-targeting spacers absent
##   from this library, so they cannot be joined and are not shown.
##
## No identity line, even though this is a two-screen scatter. The axes carry different
## quantities -- %/generation here, log2 fold change over 24 h there -- and nothing in
## this repository fixes the published screen's generation time, so a 45-degree line
## would assert a unit equivalence that is not established. The dashed line is the
## ordinary least-squares fit; the grey crosshair is no effect on either screen.
##
## The headline r and n are READ from the table 06_gene_level/01_ptc_essential_validation.R
## writes, so the panel cannot drift from the number the text quotes. The points are
## re-joined here because that script writes no per-guide table; the recomputed r is
## checked against the stored one and the script stops if they disagree.
##
## Output: the manuscript-numbered external figure in figures_final/supplementary/.
##         (+ separate panels under figures_final/<out>_panels/)

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("load_frozen.R")
source("figures/supplementary.R")
source("_scaffolds/units.R")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(cowplot)
})
setDTthreads(1)

RES <- ms_results("06_gene_level", "01_ptc_essential_validation")

## Vendored published data (Schubert et al. 2022, eLife 79525, fig. 2 source data 2).
SCHUBERT <- "data/external/schubert_2022/elife-79525-fig2-data2-v1.xlsx"
stopifnot(file.exists(SCHUBERT))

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

## ── the per-guide join, exactly as 01_ptc_essential_validation.R makes it ───
## One row per guide (cbe_df is already unique on `guide`), merged on the spacer.
sch <- as.data.table(readxl::read_xlsx(SCHUBERT, sheet = "Sheet1"))
scr <- data.table::copy(cbe_df)
jn  <- merge(unique(scr, by = "guide")[, .(guide, estimate)],
             sch[, .(guide, set, T24h_log2fc)], by = "guide")
jn  <- jn[!is.na(estimate) & !is.na(T24h_log2fc)]
jn[, pct := pct_per_gen(estimate)]

## headline numbers come from the results table, not from this join
hd <- fread(file.path(RES, "schubert_correlation.csv"))
e  <- jn[set == "eStops"]
if (nrow(e) != hd$n)
  stop(sprintf("[12] eStops join gives n = %d, the results table says %d", nrow(e), hd$n))
if (abs(cor(e$pct, e$T24h_log2fc) - hd$pearson_raw) > 1e-6)
  stop("[12] recomputed Pearson r disagrees with schubert_correlation.csv")
c3 <- jn[set == "Ctr3"]
r3 <- cor.test(c3$pct, c3$T24h_log2fc)

## Shared limits, so B is read against A rather than against its own rescaled range --
## the collapse of the cloud IS the panel's argument and a free y axis would hide it.
xl <- range(jn$pct); yl <- range(jn$T24h_log2fc)
XLAB <- "this screen (%/generation)"
YLAB <- expression("Schubert et al. 2022 (" * log[2] * " fold change, 24 h)")

## r, P and n for a panel corner. P is bounded at 1e-10, as elsewhere in this manuscript:
## on 4,535 guides it underflows to exactly 0 and the exponent would be the floating-point
## floor, not evidence.
## `n` is QUOTED: a thousands separator is not valid plotmath, and an unquoted 4,535
## makes the whole annotation fail to parse.
corner <- function(r, p, n)
  sprintf("italic(r) == %.2f * \",\" ~ %s * \",\" ~ italic(n) == \"%s\"", r,
          if (is.na(p) || p < 1e-10) "italic(P) < 10^-10"
          else sprintf("italic(P) == %s",
                       sub("e([+-]?)0*(\\d+)", " %*% 10^\\1\\2", sprintf("%.1e", p))),
          format(n, big.mark = ","))

## ── Panel A: stop-introducing guides in essential genes ────────────────────
p_A <- ggplot(e, aes(pct, T24h_log2fc)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_hex(bins = 60) +
  ## title.vjust lifts "guides" clear of the colourbar's first tick label, which sits
  ## directly below the bar's left end and otherwise runs into it
  scale_fill_viridis_c(trans = "log10", name = "guides",
                       guide = guide_colourbar(title.vjust = 1)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = 2,
              colour = "grey30", linewidth = 0.45) +
  ## r AND n, NO P (user, 2026-12-16), matching figS_reproducibility: plain text on two
  ## lines rather than the parsed r/P/n one-liner. On 4,535 guides the P was bounded at
  ## 10^-10 anyway -- it reported that the test had not underflowed, not anything about
  ## the agreement, which is what r and n carry. corner() stays defined: panel B, kept
  ## above for restoring, still calls it.
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.8, size = 2.7,
           label = sprintf("r = %.2f\n%s guides", hd$pearson_raw,
                           format(hd$n, big.mark = ","))) +
  coord_cartesian(xlim = xl, ylim = yl) +
  ## No subtitle (user, 2026-12-16). It read "premature stops in essential genes", which
  ## the caption's first sentence already says.
  labs(x = XLAB, y = YLAB) +
  th + theme(legend.justification = "left",
             legend.key.height = unit(0.3, "cm"), legend.key.width = unit(0.8, "cm"),
             legend.title = element_text(size = 8, margin = margin(r = 4)))

## ── Panel B: the published screen's silent control guides ──────────────────
## Points, not hexes: 370 guides do not fill a 60-bin grid, and an almost-empty hexbin
## reads as missing data rather than as a tight cloud.
p_B <- ggplot(c3, aes(pct, T24h_log2fc)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_point(size = 0.8, alpha = 0.5, colour = "grey30") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linetype = 2,
              colour = "grey30", linewidth = 0.45) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.8, size = 2.7,
           parse = TRUE, label = corner(unname(r3$estimate), r3$p.value, nrow(c3))) +
  coord_cartesian(xlim = xl, ylim = yl) +
  labs(x = XLAB, y = YLAB,
       subtitle = "silent control guides (same library)") +
  th + theme(plot.subtitle = element_text(size = 8.5, colour = "grey20"))

## ── separate panels ────────────────────────────────────────────────────────
panels <- list(A = list(p_A, c(3.8, 3.4)), B = list(p_B, c(3.5, 3.4)))
for (nm in names(panels)) {
  p <- panels[[nm]][[1]]; d <- panels[[nm]][[2]]
}

## ── combined, side by side ──────────────────────────────────────────────────
## Single panel, 2026-10-05. The Ctr3 silent-control scatter was panel B; on shared axes
## its 370 points stack against zero and four-fifths of the panel is empty, which reads
## as a rendering fault rather than as evidence. Its code is kept above so it can be
## restored. The specificity point it carried is a sentence, not a panel.
fig <- p_A
ggsave(supp_figure_path("external"), fig, create.dir = TRUE, width = 4.3, height = 3.6,
       dpi = 300, bg = "white", device = ragg::agg_png)

cat(sprintf("eStops: n = %d, Pearson r = %.3f\n", hd$n, hd$pearson_raw))
cat(sprintf("Ctr3  : n = %d, Pearson r = %.3f (P = %.2g)\n",
            nrow(c3), r3$estimate, r3$p.value))
cat(sprintf("published-screen SD of T24h log2FC: eStops %.2f, Ctr3 %.2f\n",
            sd(e$T24h_log2fc), sd(c3$T24h_log2fc)))
cat(sprintf("saved external-comparison supp figure to %s\n", supp_figure_path("external")))
