## Supplementary figure — where in a protein a premature stop stops mattering.
##
## Backs: "Premature stops within the final 20 residues of essential genes were depleted
## about half as often as those farther upstream (23.7% versus 50%)". Until 2026-10-08
## that sentence had no figure at all.
##
## ONE PANEL: depletion rate against ABSOLUTE distance from the C-terminus, in residues.
## The escape is a step, not a ramp: essential stops sit at 20-29% inside the last 20
## residues and 38-52% beyond it, while non-essential stops barely move (7-12%
## throughout).
##
## The relative-position panel is gone (user, 2026-10-19). It binned the same stops by
## percent of the CDS, the view that existed before this figure was built, and it made
## the same point a second time. The decile table it read is still written by
## 01_ptc_position_dependence.R and still drawn by that script's own figures sibling.
##
## Every scored stop. The contrast in the text used to be restricted to genes carrying
## stops on both sides of the 20-residue line, which the conditional logistic needed and
## the Fisher test did not; that restriction and the clogit both went on 2026-10-08. The
## first three bins now pool to exactly the 25.3% in the prose and the last four to 50.3%,
## on 4,612 upstream stops rather than 616, which is why the outer intervals are tight.
##
## Reads:  results/07_coding_biology/01_ptc_position_dependence/
##           ptc_cterminal_distance_bins.csv
## Output: the manuscript-numbered ptc_position figure in figures_final/supplementary/.
##         (+ the same panel under figures_final/<out>_panels/)

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("figures/_setup.R")   # sources _scaffolds/output_paths.R and units.R
source("figures/supplementary.R")
setDTthreads(1)

PTC <- ms_results("07_coding_biology", "01_ptc_position_dependence")

## the manuscript's essentiality colours, so this figure agrees with every other one
ESS_COL <- c(essential = "#FC8D62", `non-essential` = "#66C2A5")

th <- theme_fig(10) +
  theme(axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 9),
        axis.line = element_line(linewidth = 0.5),
        axis.ticks = element_line(linewidth = 0.5),
        legend.text = element_text(size = 8),
        legend.title = element_blank())

## ── absolute distance from the C-terminus ──────────────────────────────────
db <- fread(file.path(PTC, "ptc_cterminal_distance_bins.csv"))
BIN_LV <- c("0-5", "6-10", "11-20", "21-40", "41-80", "81-160", ">160")
db[, bin := factor(bin, levels = BIN_LV)]
if (anyNA(db$bin)) stop("[16] unrecognised distance bin")
db[, essential_lab := factor(essential_lab, names(ESS_COL))]
## REVERSED, so the axis reads N-terminus to C-terminus and the thing the figure is
## about sits at the right-hand end, as it would on an axis of position in the CDS.
##
## X as a bin index, not the factor itself. The 20-residue line has to sit BETWEEN the
## 21-40 and 11-20 bins -- it is a bin edge, not a cut through one, so a reader can add
## the bins on either side and get the two rates in the text. A numeric annotation on a
## discrete scale is an error in ggplot2 4, so the axis is continuous with bins as labels.
BIN_DISP <- rev(BIN_LV)
db[, x := match(as.character(bin), BIN_DISP)]

WG_X <- length(BIN_LV) - 3L + 0.5   # between 21-40 and 11-20

p_A <- ggplot(db, aes(x, pct_dep, colour = essential_lab, group = essential_lab)) +
  geom_vline(xintercept = WG_X, linetype = "22", colour = "grey55", linewidth = 0.4) +
  ## label sits OVER the region it names, which after the flip is to the right of the rule
  annotate("text", x = WG_X, y = 68, label = "final 20 residues", size = 2.5,
           colour = "grey35", hjust = -0.06) +
  geom_line(linewidth = 0.55) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.14, linewidth = 0.4) +
  geom_point(size = 1.9) +
  scale_colour_manual(values = ESS_COL) +
  scale_x_continuous(breaks = seq_along(BIN_DISP), labels = BIN_DISP,
                     expand = expansion(add = 0.45)) +
  scale_y_continuous(limits = c(0, 72), breaks = c(0, 20, 40, 60),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "residues from the C-terminus", y = "% of premature stops depleted") +
  th +
  theme(axis.text.x = element_text(size = 7.5, angle = 30, hjust = 1),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.3),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(3, "pt"), legend.key.size = unit(9, "pt"))

## ── output ─────────────────────────────────────────────────────────────────
ggsave(supp_figure_path("ptc_position"), p_A, create.dir = TRUE, width = 4.2, height = 3.6,
       dpi = 300, bg = "white", device = ragg::agg_png)

ess_in  <- db[essential_lab == "essential" & bin %in% BIN_LV[1:3]]
ess_out <- db[essential_lab == "essential" & bin %in% BIN_LV[4:7]]
cat(sprintf("\nPTC position: essential %.1f%% inside the last 20 aa (n = %d) vs %.1f%% beyond (n = %d)\n",
            100 * sum(ess_in$n_dep) / sum(ess_in$n), sum(ess_in$n),
            100 * sum(ess_out$n_dep) / sum(ess_out$n), sum(ess_out$n)))
cat(sprintf("saved PTC-position supp figure to %s\n", supp_figure_path("ptc_position")))
