## Supplementary figure — screen design and library complexity (S4). Backs the four
## claims in the first Results section's second paragraph that had no figure at all:
## how the cultures were handled and sampled, how many independent lineages carry each
## guide, how even the library was going in, and how much of it came back out.
##
##   A: the culture schedule and sampling points.
##   B: independent barcoded lineages per guide.
##   C: library evenness before induction.
##   D: guides returning a fitness estimate.
##
## A is a drawn asset, not a plot: figures/art/figure1/B_time_course.png,
## which already existed and was sourced by nothing. It shows the editor-off flask, the
## induced series at 0/24/48/72/96 h, and the DNA extraction at each point. The schematic
## deliberately shows ONE course; that the whole thing was run twice independently is a
## caption statement, not a second row of flasks.
##
## B AND C come from data/121725_BE/CBE_longdata.qs, the filtered per-guide tables the
## Poisson fits actually ran on, aggregated by freeze/12_guide_tally.R so this script
## does not re-read 240 MB on every build. That source IS the post-filter table, so the
## freeze only aggregates -- it never re-derives min30/min3, which would answer a
## different question.
##
## Until 2026-10-21 this table had no producing script. It was summarised once by hand
## and committed as a result; nothing in any tree wrote it, so these two panels rested
## on a file no committed code could rebuild. freeze/12 reproduces it byte-identically.
##
## The barcode median is 28, not the 32 that appears in an old log note. Three sources
## agree: the long data (median 28, IQR 24-33), the fit's own nbarcodes column in
## CBE_variant_statistic.csv (median 28 over 351,286 guides), and the second screen.
##
## Output: the manuscript-numbered screen_design figure in figures_final/supplementary/.

source("load_frozen.R")
source("figures/supplementary.R")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(cowplot); library(png)
})
setDTthreads(1)
Sys.setenv(OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1, OMP_NUM_THREADS = 1)


th <- theme_classic(base_size = 9) +
  theme(axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 9),
        axis.line = element_line(linewidth = 0.5),
        axis.ticks = element_line(linewidth = 0.5),
        plot.margin = margin(4, 8, 4, 10))

ACCENT <- "#7BAFD4"   # same slate blue the guide-model figure spends on "the library"

tally <- fread(ms_frozen("guide_tally_summary.csv"))
recov <- fread(file.path(ms_results("03_yeast_grna_model", "01_recovery_and_depletion"),
                         "recovery_and_depletion.csv"))
rv <- setNames(recov$value, recov$metric)

## ---- A: the culture schedule -------------------------------------------------------
## png::readPNG + rasterGrob, NOT cowplot::draw_image: draw_image() routes through
## magick, which is not installed here, and it fails SILENTLY -- the panel renders as
## blank white and the figure still saves.
art_file <- file.path("figures", "art", "figure1", "B_time_course.png")
stopifnot(file.exists(art_file))
.art <- png::readPNG(art_file)
pA <- ggdraw() + draw_grob(grid::rasterGrob(.art, interpolate = TRUE))

## ---- B: barcoded lineages per guide ------------------------------------------------
bmed <- median(tally$n_barcodes)
bq   <- quantile(tally$n_barcodes, c(0.25, 0.75))
pB <- ggplot(tally[n_barcodes <= 60], aes(n_barcodes)) +
  geom_histogram(binwidth = 1, fill = ACCENT, colour = NA) +
  geom_vline(xintercept = bmed, linetype = 2, linewidth = 0.4) +
  annotate("text", x = bmed + 1.5, y = Inf, vjust = 1.6, hjust = 0, size = 2.9,
           label = sprintf("median %d\nIQR %d–%d", bmed, bq[1], bq[2])) +
  scale_y_continuous(labels = function(x) format(x, big.mark = ",")) +
  labs(x = "barcoded lineages per guide", y = "guides") + th

## ---- C: library evenness before induction ------------------------------------------
## The distribution, not a bar per fold-window. Those windows were 94.5 / 98.7 / 99.5 /
## 99.8 % -- four bars all at the ceiling, where the numbers carry everything and the
## bars carry nothing. Evenness is a shape: a narrow unimodal peak IS the claim, and a
## long left tail would be the failure this panel exists to rule out.
tmed <- median(tally$t0_umi)
in2x <- 100 * mean(tally$t0_umi >= tmed / 2 & tally$t0_umi <= tmed * 2)
pC <- ggplot(tally[t0_umi > 0], aes(t0_umi)) +
  geom_histogram(bins = 60, fill = ACCENT, colour = NA) +
  geom_vline(xintercept = tmed, linetype = 2, linewidth = 0.4) +
  ## anchored right of the peak but right-justified, so the second line cannot run
  ## off the panel the way a left-justified label did
  annotate("text", x = Inf, y = Inf, vjust = 1.6, hjust = 1.05, size = 2.9,
           lineheight = 0.95,
           label = sprintf("median %d UMIs\n%.1f%% within 2-fold", tmed, in2x)) +
  scale_x_log10(breaks = c(10, 30, 100, 300, 1000),
                labels = function(x) format(x, big.mark = ",")) +
  scale_y_continuous(labels = function(x) format(x, big.mark = ",")) +
  labs(x = "UMIs per guide before induction", y = "guides") + th

## Panel D dropped 2026-10-05: it was two bars, 98.56% against 1.44%, for a number the
## text already states. A bar chart of one percentage is a sentence drawn badly.
fig <- plot_grid(pA, plot_grid(pB, pC, nrow = 1, labels = c("B", "C"),
                               label_size = 12, rel_widths = c(1, 1)),
                 ncol = 1, labels = c("A", ""), label_size = 12,
                 rel_heights = c(0.85, 1))

## ragg, not the default device: the IQR label carries an en dash, which drops silently
## through mbcsToSbcs on the default PNG device and renders as a hyphen.
ggsave(supp_figure_path("screen_design"), fig, create.dir = TRUE,
       width = 9, height = 5.4, dpi = 300, bg = "white", device = ragg::agg_png)

cat(sprintf("[figS] screen_design: barcodes median %d (IQR %d-%d); T0 median %d UMIs; %.1f%% within 2x\n",
            bmed, bq[1], bq[2], tmed, in2x))
cat(sprintf("saved %s\n", supp_figure_path("screen_design")))
