## ms_final4: the hours-per-generation conversion, in one place.
##
## The measured primitive is `estimate`, a per-HOUR natural-log rate from fitting
## guide abundance against sampling time. Reporting a selection coefficient per
## GENERATION requires multiplying by the generation time in hours:
##
##     s_per_gen = estimate * HOURS_PER_GENERATION
##
## HOURS_PER_GENERATION = 2.8, the doubling time in the screen's actual growth
## condition: BY4741 derivative in YNB + CSM lacking uracil and leucine with
## GALACTOSE as the carbon source, 30 C, held in log phase by back-dilution. The
## log-phase maintenance is what makes this conversion valid at all: had the
## cultures been allowed to saturate between transfers, hours-per-generation over
## the selection would exceed the exponential doubling time and a single factor
## would not apply.
##
## History of this constant. It was 2 throughout an earlier draft, carried over from
## the glucose figure, then 3 as a mid-range guess for galactose. Both are gone: 2.8
## h is the doubling time for this condition. It is consistent with what galactose
## costs relative to glucose (published comparisons put doubling at ~156 min on
## galactose against ~79 min on glucose), with BY4741's documented growth
## sensitivity on synthetic complete medium through poor leucine uptake (Cohen &
## Engelberg, FEMS Microbiol Lett 2007) in a medium that omits leucine with LEU2
## supplied in trans, and with the burden of BE3 expression itself.
##
## What the choice does and does not affect:
##   AFFECTED      every reported %/generation effect size, and the detection limit
##                 / power figures (all scale linearly in this constant)
##   NOT AFFECTED  the callset (FDR, significance, direction), all depletion rates
##                 and counts, and any WITHIN-screen ratio or fold change, where the
##                 factor cancels
##
## THE GLUCOSE ARM HAS ITS OWN CONSTANT. HOURS_PER_GENERATION above is galactose and
## only galactose. GLUafterGAL is a glucose arm, so converting it with 2.8 expresses a
## glucose effect per galactose generation, which is not a selection coefficient in that
## condition. HOURS_PER_GENERATION_GLU = 2.4 is used for that arm instead.
##
## WHERE 2.4 COMES FROM. plate_reader_analyses cbe_control_gal, which carries Cas9
## (no deaminase), CBE and ABE six wells each in glucose AND in galactose on one plate,
## scored with that project's notch_rate.R (the plate's transient OD notch crosses every
## fixed fit window, so mu_geom / mu_max / mu_range disagree and the per-well post-notch
## fit is the estimator its config directs you to). The CBE control, which is the editor
## the screen actually carries, doubles in 2.38 h in glucose against 2.74 h in galactose.
##
## Corroboration, same estimator, independent plate: ung1_vs_be3 (BE3 and ung1D-BE3,
## five wells per strain per medium, one plate) gives BE3 2.18 h glucose against 2.70 h
## galactose. Pooling the two editor-bearing strains and adjusting for strain, the
## glucose:galactose doubling ratio is 0.841 (95% CI 0.789-0.897, P < 1e-4), i.e. 2.36 h
## against a galactose 2.8. 2.4 is that, rounded to the precision the plates support.
##
## This also checks the galactose constant from outside its own reasoning: the
## editor-bearing strains come out at 2.73 h in galactose against the 2.8 assumed above.
##
## IT REPLACES AN ERROR, not a gap. analysis/06_fluconazole_081626/05_gluaftergal_
## characterisation.R carried a standing note that the glucose %/gen figures were
## "likely ~2x too large", reasoning from published rich-medium doubling (~79 min
## glucose against ~156 min galactose). In this medium with these strains the carbon
## source is worth ~16%, not 2x; the real inflation was 19%. Do not reinstate the 2x.
##
## Both plate exports record the strains and the carbon source but not the medium
## composition, so the match to the screen's YNB + CSM -ura -leu rests on the galactose
## agreement above rather than on the export.
##
## WHAT IT TOUCHES. Reported glucose magnitudes only. The condition-difference test in
## 12_replication/02b is computed on the per-HOUR rates, where both arms share a unit,
## so z, P, FDR, the callset and every count are identical either way.
##
## Usage:
##   source("_scaffolds/units.R")
##   pct_per_gen(estimate)        # % per generation, GALACTOSE arm
##   s_per_gen(estimate)          # selection coefficient per generation, GALACTOSE arm
##   pct_per_gen_glu(estimate)    # the same for the GLUafterGAL arm

HOURS_PER_GENERATION     <- 2.8
HOURS_PER_GENERATION_GLU <- 2.4

#' Selection coefficient per generation from the per-hour log rate.
s_per_gen <- function(x) x * HOURS_PER_GENERATION

#' Per-generation effect as a PERCENTAGE.
pct_per_gen <- function(x) 100 * x * HOURS_PER_GENERATION

#' The same two, on the glucose generation time, for the GLUafterGAL arm.
s_per_gen_glu   <- function(x) x * HOURS_PER_GENERATION_GLU
pct_per_gen_glu <- function(x) 100 * x * HOURS_PER_GENERATION_GLU
