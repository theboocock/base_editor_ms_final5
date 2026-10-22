## ms_final5: the canonical editing-nuisance covariate block, in one place.
##
## Every reported test that has a covariate-adjusted sensitivity companion uses THIS
## set, so the supplementary note describes one covariate block rather than a
## per-script list. Four nuisances, assembled from the R/ primitives:
##
##   activity_z       predicted base-editor activity (FORECasT-BE), standardised
##   bases_edited_z   in-window edit count, standardised
##   burden_*_z       position-tiered off-window editable-cytosine burden, from
##                    yeastedit::attach_tiered_burden_z (high/other/outer), standardised
##   ot_strict        perfect seed+PAM match elsewhere in the genome
##   ot_loose         any site within <=3 mismatches with a valid NGG/NAG PAM
##                    (both from yeastedit::attach_offtarget_flags; 0/1, not standardised)
##
## Burden covers unintended editing inside the targeted locus, off-target covers it
## elsewhere in the genome. Off-target was added 2026-08-03 so the adjusted set is
## uniform across the manuscript; it is expected to change nothing, since
## 04_fitness_genomewide/03b measured its association with depletion at or below
## unity in every consequence class and found it added nothing on top of the tiered
## burden. Carrying it removes a caveat at no cost.
##
## Usage (replaces the hand-rolled three-line block these scripts used to repeat):
##   source("_scaffolds/editing_covariates.R")
##   .ec <- attach_editing_covariates(d); d <- .ec$d
##   COV <- .ec$cov; COV_RHS <- .ec$rhs

## The two primitives are yeastedit's: unintended editing inside the locus and
## elsewhere in the genome are properties of base editing, not of this manuscript.
## What stays here is the CHOICE of which four nuisances every adjusted test in the
## paper controls for -- a methods decision, so it is visible in the paper's own repo
## rather than in a dependency. OFFTARGET_CACHE is passed explicitly because the
## package deliberately has no default path.
OFFTARGET_CACHE <- ms_frozen("offtarget_load.qs")

## The canonical covariate names, in order. Exported so a script that builds a
## formula without having the augmented data to hand (e.g. a COVR()-style helper
## called on subsets) can reference one list rather than repeating it and drifting.
## attach_editing_covariates() returns a subset of exactly these.
EDITING_COVARIATES <- c("activity_z", "bases_edited_z",
                        "burden_high_z", "burden_other_z", "burden_outer_z",
                        "ot_strict", "ot_loose")

#' Attach all four editing-nuisance blocks and return their names.
#'
#' @param d data.frame/data.table with forecast_be_score, bases.edited, the
#'   per-position c_at_* / *_count_outer columns, `guide`, guidePAM12PMcount.
#' @param drop_constant logical; drop zero-variance covariates from the returned
#'   name vector. Needed because a subset can contain no off-target guides at all,
#'   or a single edit count, and a constant term would enter the fit as NA.
#' @return list(d = augmented data.table, cov = character vector, rhs = collapsed)
attach_editing_covariates <- function(d, drop_constant = TRUE) {
  stopifnot(all(c("forecast_be_score", "bases.edited") %in% names(d)))
  bz <- yeastedit::attach_tiered_burden_z(as.data.frame(d))
  oz <- yeastedit::attach_offtarget_flags(bz$d, cache = OFFTARGET_CACHE)
  d  <- data.table::as.data.table(oz$d)

  ## scale() of a constant column yields NaN, which would poison the fit. Subsets
  ## legitimately hit this: bases.edited is constant on a single-edit subset. Match
  ## attach_tiered_burden_z and emit 0 instead, then drop the term below.
  .z <- function(v) {
    s <- stats::sd(v, na.rm = TRUE)
    if (is.finite(s) && s > 0) as.numeric(scale(v)) else rep(0, length(v))
  }
  d[, activity_z     := .z(forecast_be_score)]
  d[, bases_edited_z := .z(bases.edited)]

  cov <- c("activity_z", "bases_edited_z", bz$z_cols, oz$flag_cols)
  if (drop_constant) {
    keep <- vapply(cov, function(cl) {
      v <- d[[cl]]
      is.numeric(v) && isTRUE(stats::sd(v, na.rm = TRUE) > 0)
    }, logical(1))
    if (any(!keep))
      message("[editing_covariates] dropped zero-variance: ",
              paste(cov[!keep], collapse = ", "))
    cov <- cov[keep]
  }
  list(d = d, cov = cov, rhs = paste(cov, collapse = " + "))
}
