## The two SCR1 variants rebuilt as clonal strains.
##
## Script 04 covers the aug24 panel. This is the later sep19 experiment, which is the
## only one carrying SCR1, and it is kept separate rather than merged because it is a
## different plate, a different control set and a different question: 04 asks whether
## the plate reader agrees with the screen across a panel, this asks what two variants
## in ONE RNA do when they are the pair the structure section contrasts.
##
##   SCR_1  nt 341/342, the invariant A340-G341-G342 of the Srp54p loop
##   SCR_2  nt 324/326/327, three paired bases in the helix that closes it
##
## THE CONTRAST TABLE IS GONE, 2026-10-21. ms_final4 also built a per-strain table from
## the run's stats_contrasts.csv and summary_by_strain.csv, reporting AUC rather than
## rate, and wrote scr1_strains.csv plus a numbers.csv for .repnum(). All of it has been
## removed, for three reasons that agree:
##
##   1. THE DATA NO LONGER EXISTS. plate_reader_analyses now emits only
##      growth_vs_control_pct and mu_geom in stats_contrasts.csv -- there is no
##      auc_vs_control_pct metric and no lag_h_mean / od_max_mean in summary_by_strain.
##      The package moved to growth rate; this script had not.
##   2. NOTHING READ IT. fig2C_scr1_strains.R loads scr1_strains.csv and, by its own
##      comment, "is read no further" -- the bracket it fed was removed. numbers.csv
##      goes to scr1v in manuscript.Rmd, whose sv() helper is defined and never called.
##   3. AUC IS NOT THE REPORTED METRIC. The screen reports growth rate; the ~-50 %/gen
##      readings this block existed to work around ARE the lag artefact, not a signal
##      AUC recovers.
##
## If the SCR1 AUC sentence is ever restored to the main text, note that it CANNOT be
## rebuilt from the current package output -- plate_reader_analyses would have to emit
## the AUC contrast again first.
##
## SCOPE, as in 04: these colonies are NOT genotyped. They were picked after editing and
## assayed, so each strain is only presumed to carry its intended variant.
##
## Source project: plate_reader_analyses (experiment be_validation_sep19). Imported here
## so ms_final4 does not read another repo at knit time; override with PLATE_DIR.
##
## Output: results/12_replication/04_scr1_validation/
##           scr1_wells.csv   per-well values behind figure 2 panel C
source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)
OUT <- ms_results("12_replication", "04_scr1_validation")

PD <- Sys.getenv("PLATE_DIR",
  file.path(.MS5_ROOT, "data", "external", "plate_reader"))
SRC <- file.path(PD, "results", "be_validation_sep19")
if (!dir.exists(SRC))
  stop("plate-reader results not found at ", SRC, "\nset PLATE_DIR to the project checkout")

STR <- c(SCR_1 = "SCR_1", SCR_2 = "SCR_2")

## ── per-WELL values, for the distribution panel (Figure 2E) ─────────────────
## Two strains and a contrast interval is a thin thing to put in a main figure: the
## reader cannot see how wide the assay's own spread is, so an interval either looks
## convincing or does not, with nothing to judge it against. The control's ten wells are
## that yardstick, and they are only visible at well level.
##
## Raw AUC, not the vs-control percentage: the point is the DISTRIBUTION each strain
## occupies, and expressing a well as a percentage of a control mean folds the control's
## own spread into every other strain's points.
wm <- fread(file.path(SRC, "well_metrics.csv"))
wells <- wm[usable == TRUE & strain %chin% c("3323", STR),
            .(strain = fifelse(strain == "3323", "control", strain),
              well, auc, mu_max, lag_h, od_max,
              ## the pipeline's own per-well normalisations to the plate control
              rate_vs_control_pct = growth_vs_control_pct,
              auc_vs_control_pct)]
fwrite(wells[order(strain, well)], file.path(OUT, "scr1_wells.csv"))

cat(sprintf("\n=== SCR1 wells, sep19 (%d rows over %d strains) ===\n",
            nrow(wells), uniqueN(wells$strain)))
print(wells[, .(n = .N, median_rate_pct = round(median(rate_vs_control_pct), 1)),
            by = strain], class = FALSE)
cat(sprintf("\nsaved %s\n", OUT))
