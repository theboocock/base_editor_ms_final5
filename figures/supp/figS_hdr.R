## Supplementary figure — the same variants rebuilt by an orthogonal method.
##
## Backs: 109 depleted variants reconstructed one at a time by CRISPR-directed
## homologous recombination, binned into five effect-size tranches; 93.6% agreed in
## direction and the two arms correlate at r = 0.49.
##
## This is the ATTRIBUTION test, not a reproducibility test. HDR installs the intended
## substitution with no editing window and no bystanders, so agreement here says the
## phenotype belongs to the variant the screen named rather than to something the editor
## did alongside it.
## Three panels, in the order the paragraph reads them. Until 2026-10-08 this was two:
## the scatter was A and a single rate panel was B carrying three nested criteria at once
## (pale backdrop bar, coloured bar with CIs, open point) plus the tranche ramp. The text
## quotes the outer and inner criteria and never the middle one, and it discusses both
## rates BEFORE the correlation, so the one callout it carried pointed at A for a claim
## made two sentences earlier. Splitting the rates in two and moving the scatter last
## puts A, B, C in the order a reader meets them.
##   A: % agreeing in direction, by base-editing tranche. The 93.6% headline (102/109).
##      One series, read straight off the axis.
##   B: % independently significant, by tranche. `pct_q` (58/109, the conservative
##      criterion the text quotes) drawn inside `pct_nominal` (66/109, one-sided
##      P < 0.05). Nested by construction, so a bar inside a bar needs no dodge, and
##      keeping both on one panel is what shows that no claim turns on the choice.
##   C: HDR effect against the screen estimate, both in %/generation, points filled by
##      the base-editing tranche and shaped by whether the HDR arm confirmed the call.
##      Reused panel: figures/panels/figS_hdr_rates.R.
##
## Which criterion is "CONFIRMED". Nominal one-sided P < 0.05 in the direction discovery
## predicted, following figures/panels/figS_hdr_rates.R: direction and hypothesis were fixed
## at discovery and the multiplicity burden was paid there, so BH-correcting again
## double-corrects. q < 0.05 is kept on the panel as the conservative variant because no
## claim in the text depends on the choice -- the two differ by 7 percentage points
## overall and not at all in the top decile.
##
## Why not the house base_size = 9 `th`: A is a main-figure panel on theme_fig(10), and a
## 9 pt panel beside a 10 pt one reads as a rendering accident. See 13_arrayed_validation.R.
##
## Reads: results/12_replication/03_coupled_crispr/{cch_vs_be_per_variant.csv (via the
##        panel), replication_criteria_by_tranche.csv, numbers.csv}
## Output: the manuscript-numbered hdr figure in figures_final/supplementary/.
##         (+ separate panels under figures_final/<out>_panels/)

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("figures/_setup.R")   # sources _scaffolds/output_paths.R and units.R
source("figures/supplementary.R")
suppressPackageStartupMessages({ library(cowplot) })
setDTthreads(1)

source(panel("figS_hdr_rates"))

CCH <- ms_results("12_replication", "03_coupled_crispr")

th <- theme_fig(10) +
  theme(axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 9),
        axis.line = element_line(linewidth = 0.5),
        axis.ticks = element_line(linewidth = 0.5),
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 8))

## ── Panel C: the reused main-figure scatter ────────────────────────────────
p_C <- figS_hdr_rates()

## ── Panels A and B: rates by base-editing tranche ──────────────────────────
tr <- fread(file.path(CCH, "replication_criteria_by_tranche.csv"))
nm <- fread(file.path(CCH, "numbers.csv"))
gn <- function(k) nm[metric == k]$value

tr[, tranche := factor(be_tranche, levels = TRANCHE_LV, labels = TRANCHE_LB)]
if (anyNA(tr$tranche)) stop("[14] unrecognised be_tranche level")
setorder(tr, tranche)
if (sum(tr$n) != as.numeric(gn("n_joined")))
  stop("[14] tranche counts do not sum to the joined variant count")
## counts behind each percentage -- the table stores only the rate
tr[, `:=`(k_nom = round(n * pct_nominal / 100),
          k_q   = round(n * pct_q       / 100),
          k_sgn = round(n * pct_same_sign / 100))]
## 95% exact binomial interval ON THE SERIES THE BAR DRAWS. B's solid bar is now the
## q < 0.05 rate, so the interval is computed on k_q; carrying over the nominal interval
## would have put an error bar from one criterion on top of a bar from another.
tr[, `:=`(lo = 100 * binom.test(k_q, n)$conf.int[1],
          hi = 100 * binom.test(k_q, n)$conf.int[2]), by = seq_len(nrow(tr))]
## A's interval, on the direction-agreement rate
tr[, `:=`(lo_sgn = 100 * binom.test(k_sgn, n)$conf.int[1],
          hi_sgn = 100 * binom.test(k_sgn, n)$conf.int[2]), by = seq_len(nrow(tr))]
## One line and rotated. Two-line labels fitted when this panel was half a 7.6 in
## figure; at a third of 9 in the five tranche names and their n's overprinted each
## other ("top 10%strong", "(n = 120n = 20"). Each panel still carries its own n, so
## neither is readable only beside the other.
tr[, xlab := sprintf("%s (n = %d)", as.character(tranche), n)]
## REVERSED so the bars read in the same direction as the scatter. C's x axis is the
## screen estimate, so the strongest effects sit on the LEFT; listing the tranches
## marginal-first would put the strongest on the right and the panels would run
## opposite ways. All three now run strongest-to-weakest, left to right.
tr[, xlab := factor(xlab, levels = rev(xlab))]

ovr <- sprintf("overall %.1f%% confirmed (%d/%d), %.1f%% at q < 0.05, %.1f%% agreed in direction",
               100 * sum(tr$k_nom) / sum(tr$n), sum(tr$k_nom), sum(tr$n),
               100 * sum(tr$k_q) / sum(tr$n), 100 * sum(tr$k_sgn) / sum(tr$n))

## The pale bar gets its legend key through `colour` mapped to a constant: geom_col draws
## its key as a filled rectangle, so a grey-on-grey key looks exactly like the bar. A
## second fill scale is not available (the fill is spent on the tranche ramp), and a
## floating text note sat on top of the bars it was describing.
## A common Y scale across A and B, so the drop from "agreed in direction" to
## "independently significant" is read by comparing bar heights between panels rather
## than by re-reading two axes. Both are percentages of the same denominator.
.rate_scale <- list(
  scale_y_continuous(limits = c(0, 110), breaks = c(0, 25, 50, 75, 100),
                     expand = expansion(mult = c(0, 0))),
  scale_fill_manual(values = TRANCHE_COL, guide = "none"),
  th,
  theme(axis.title = element_text(size = 8),
        axis.text.x = element_text(size = 7, angle = 30, hjust = 1),
        ## horizontal rules: bar heights have to be read off the axis
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.3),
        legend.position = "bottom", legend.box = "horizontal",
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(3, "pt"),
        legend.key.size = unit(9, "pt"), legend.text = element_text(size = 7.5)))

## ── Panel A: agreed in direction ───────────────────────────────────────────
## ONE SERIES. This is the 93.6% headline and the only number in the paragraph's first
## sentence, so it gets a panel to itself rather than being the pale backdrop it was.
p_A <- ggplot(tr, aes(xlab)) +
  geom_col(aes(y = pct_same_sign, fill = tranche), width = 0.62) +
  geom_errorbar(aes(ymin = lo_sgn, ymax = hi_sgn), width = 0.14, linewidth = 0.4,
                colour = "grey25") +
  geom_text(aes(y = hi_sgn, label = sprintf("%.0f", pct_same_sign)),
            vjust = -0.6, size = 2.3, colour = "grey20") +
  labs(x = "base-editing call", y = "% agreeing in direction (95% CI)") +
  .rate_scale +
  ## nothing to key: one series, already named on the y axis
  theme(legend.position = "none")

## ── Panel B: independently significant ─────────────────────────────────────
## Two nested criteria. The text quotes q < 0.05 (58/109); the nominal one-sided rate
## (66/109) sits behind it because the two differ by 7 points overall and not at all in
## the top tranche, which is the evidence that the choice carries no claim. The binomial
## interval stays on the nominal rate, which is where it was computed.
p_B <- ggplot(tr, aes(xlab)) +
  geom_col(aes(y = pct_nominal, colour = "one-sided P < 0.05"),
           fill = "grey89", width = 0.82) +
  geom_col(aes(y = pct_q, fill = tranche), width = 0.52) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.14, linewidth = 0.4,
                colour = "grey25") +
  geom_text(aes(y = hi, label = sprintf("%.0f", pct_q)),
            vjust = -0.6, size = 2.3, colour = "grey20") +
  ## the pale bar keys through `colour` mapped to a constant: geom_col draws its key as a
  ## filled rectangle, so a grey-on-grey key would look exactly like the bar, and the
  ## fill scale is already spent on the tranche ramp
  scale_colour_manual(values = c("one-sided P < 0.05" = "grey89"), name = NULL) +
  labs(x = "base-editing call", y = "% significant (q < 0.05, 95% CI)") +
  .rate_scale

## ── separate panels ────────────────────────────────────────────────────────
panels <- list(A = list(p_A, c(2.8, 3.6)), B = list(p_B, c(2.8, 3.6)),
               C = list(p_C, c(4.0, 3.6)))
for (nm_ in names(panels)) {
  p <- panels[[nm_]][[1]]; dim <- panels[[nm_]][[2]]
}

## ── combined, side by side ──────────────────────────────────────────────────
## C takes the extra width: it carries a legend and a square-ish scatter, where A and B
## are five categories against a percentage and stay readable narrow.
fig <- cowplot::plot_grid(p_A, p_B, p_C, ncol = 3, rel_widths = c(0.28, 0.28, 0.44),
                          align = "h", axis = "tb",
                          labels = c("A", "B", "C"), label_size = 12,
                          label_fontface = "bold")
ggsave(supp_figure_path("hdr"), fig, create.dir = TRUE, width = 9.0, height = 3.7,
       dpi = 300, bg = "white", device = ragg::agg_png)

cat(sprintf("HDR: n = %s variants, r = %s, %s%% agreed in direction\n",
            gn("n_joined"), gn("r"), gn("pct_sign_concordance")))
cat(ovr, "\n")
cat(sprintf("saved HDR supp figure to %s\n", supp_figure_path("hdr")))
