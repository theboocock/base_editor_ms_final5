## R/fit_joint_logistic.R
##
## Joint logistic regression with class × essential × covariate interactions
## for cross-class significance claims and feature enrichment, on raw
## variant-level outcomes (canonical post-Mundlak-removal).
##
## Two entry points:
##   fit_class_conditional_rates() — cross-class hit-rate hierarchy with
##     full class × essential × (activity + bystander) interaction; returns
##     class-conditional marginal rates at typical covariate values.
##   fit_feature_enrichment()      — per-feature predictor effect on raw
##     hit indicator, controlling for class, essential, activity, bystander
##     load (additive), with predictor × essential interaction.
##
## Default covariate set (matches the spec in
## project_raw_plus_joint_inference_plan.md):
##   activity        : forecast_be_score
##   bases edited    : bases.edited
##   bystander load  : sum of bystander_*_count_* columns
##
## Outcome convention: binary hit indicator. Caller is responsible for
## defining it (typically `FDR < 0.05 & estimate < 0` for depletion, or
## `bonferroni < 0.05 & estimate > 0` for GOF). The helper does not assume
## a threshold.

#' List bystander count columns + attach standardized copies to a data frame.
#'
#' Picks all columns matching `^bystander_.*_count_` unless `cols` is
#' provided (16 by default: 4 consequences × 4 positional tiers). NA →
#' 0. Returns the data frame with `_z` suffixed scaled copies appended
#' and the vector of z-column names. Used as a drop-in replacement for
#' the old single `bystander_load` covariate: each bystander class
#' enters the regression independently so a PTC bystander does not get
#' equated with a synonymous bystander.
#' @keywords internal
.attach_bystander_z <- function(d, cols = NULL) {
  if (is.null(cols)) {
    cols <- grep("^bystander_.*_count_", names(d), value = TRUE)
  }
  if (!length(cols)) return(list(d = d, z_cols = character(0)))
  z_cols <- character(length(cols))
  for (i in seq_along(cols)) {
    v <- d[[cols[i]]]
    v[is.na(v)] <- 0
    z_name <- paste0(cols[i], "_z")
    s <- stats::sd(v)
    d[[z_name]] <- if (is.finite(s) && s > 0) (v - mean(v)) / s else 0
    z_cols[i] <- z_name
  }
  list(d = d, z_cols = z_cols)
}

#' Attach the unified consequence-agnostic position-tiered edit-burden.
#'
#' Replaces the 16 consequence × tier bystander counts with a single
#' consequence-agnostic burden, tiered by editing sensitivity (from the
#' per-position empirical bystander correlations, R/annotation_bystander.R):
#'   burden_high      = C count at high-sensitivity off-window positions {10,16}
#'   burden_other     = C count at other elevated off-window positions {3,9,11,12}
#'   burden_outer     = C count at all remaining off-window positions (the rest)
#' This is meaningful for EVERY class including noncoding (where consequence-
#' typed bystanders are undefined), and the two views are near-equivalent for
#' coding. The stop-bystander term is intentionally dropped (rare, and an
#' efficiently co-edited stop reclassifies the variant as stop_gained). z_col
#' names keep the `_z` suffix and a `burden_` prefix so downstream auto-detection
#' (marginal-rate grids) finds them.
#' @keywords internal
.attach_tiered_burden_z <- function(d) {
  ## OUT-OF-WINDOW editable-cytosine burden as THREE consequence-agnostic counts,
  ## tiered by editing sensitivity: high {10,16}, other {3,9,11,12}, and the rest
  ## (outer = every remaining off-window position). Each is a plain count of
  ## editable Cs at those positions. The canonical window count (== bases.edited)
  ## is added separately by the caller via bases_edited_col, so it is excluded
  ## here (carrying it too was a perfectly-collinear duplicate).
  need <- c("c_at_10", "c_at_16", "c_at_3", "c_at_9", "c_at_11", "c_at_12")
  out_cols <- grep("_count_outer$", names(d), value = TRUE)
  if (!all(need %in% names(d)) || !length(out_cols))
    stop(".attach_tiered_burden_z: missing tiered-burden source columns (",
         paste(c(setdiff(need, names(d)), if (!length(out_cols)) "*_count_outer"), collapse = ", "),
         "). All three tiers (high/other/outer) are required.")
  z <- function(v) { v[is.na(v)] <- 0; s <- stats::sd(v); if (is.finite(s) && s > 0) (v - mean(v)) / s else 0 }
  d$burden_high_z  <- z(d$c_at_10 + d$c_at_16)                        # Cs at {10,16}
  d$burden_other_z <- z(d$c_at_3 + d$c_at_9 + d$c_at_11 + d$c_at_12)  # Cs at {3,9,11,12}
  ## "the rest": editable Cs at every remaining off-window position, summed
  ## consequence-agnostically over the per-class outer bystander counts.
  d$burden_outer_z <- z(rowSums(as.data.frame(d)[, out_cols, drop = FALSE], na.rm = TRUE))
  list(d = d, z_cols = c("burden_high_z", "burden_other_z", "burden_outer_z"))
}

#' Attach genome-wide off-target load as two flags.
#'
#' Companion to `.attach_tiered_burden_z`: that covers unintended editing
#' INSIDE the targeted locus, this covers unintended editing ELSEWHERE in
#' the genome. Two stringencies, both genome-wide:
#'   ot_strict = a perfect seed+PAM match exists at another site
#'               (`guidePAM12PMcount` > 1)
#'   ot_loose  = >= 1 site within <= 3 total mismatches carrying a valid
#'               NGG/NAG PAM (`n_near_le3` > 0, from the cached scan)
#' Left on the 0/1 scale rather than standardised, so a coefficient reads
#' directly as the effect of having an off-target site. Names therefore do
#' NOT take the `_z` suffix, and callers must add `flag_cols` to the
#' covariate list explicitly rather than relying on `_z` auto-detection.
#'
#' Off-target is not expected to act as a confounder: measured per class its
#' association with depletion is at or below unity, and it adds nothing on
#' top of the tiered burden. It is carried so the adjusted covariate set is
#' uniform and the caveat does not have to be made.
#'
#' A missing source column or cache yields a constant 0 flag with a warning
#' rather than an error, so a caller working on a subset without off-target
#' annotation still runs; drop constant flags before fitting.
#'
#' @param d data.frame with `guide` and `guidePAM12PMcount`.
#' @param cache path to the cached genome-wide loose scan (`guide`,
#'   `n_near_le3`).
#' @return list with `d` (augmented) and `flag_cols`.
#' @keywords internal
## ms_final5: the cache moved to data/frozen (freeze/04) and a MISSING one is now fatal.
## In ms_final4 the branch below warned and set ot_loose = 0, which is survivable there
## because the file is always present. Here it was not, so every covariate-adjusted fit
## quietly lost a term and still wrote a green result -- 01d's p_cov came out 1.83e-50
## against ms_final4's 1.64e-50, with every raw statistic matching exactly. A warning is
## not enough for that; it has to stop.
.attach_offtarget_flags <- function(d, cache = file.path("data", "frozen", "offtarget_load.qs")) {
  if (!file.exists(cache))
    stop(".attach_offtarget_flags: missing ", cache,
         "\n  Build it:  Rscript freeze/04_model_tables.R", call. = FALSE)
  if (!"guidePAM12PMcount" %in% names(d)) {
    warning(".attach_offtarget_flags: guidePAM12PMcount absent, ot_strict = 0")
    d$ot_strict <- 0L
  } else {
    d$ot_strict <- as.integer(!is.na(d$guidePAM12PMcount) & d$guidePAM12PMcount > 1)
  }
  ## The !file.exists(cache) half of this test is gone -- it is checked above now, and
  ## fatally. A table with no `guide` column genuinely has nothing to join on, so that
  ## case stays a warning.
  if (!"guide" %in% names(d)) {
    warning(".attach_offtarget_flags: no `guide` column to join ", cache, " on, ot_loose = 0")
    d$ot_loose <- 0L
  } else {
    ot <- data.table::as.data.table(qs2::qs_read(cache))
    d$ot_loose <- as.integer(d$guide %in% ot[!is.na(n_near_le3) & n_near_le3 > 0, guide])
  }
  list(d = d, flag_cols = c("ot_strict", "ot_loose"))
}

#' Marginal class × essential hit rate from a joint logistic fit.
#'
#' Builds a class × essential grid with covariates held at their reference
#' value (0 after standardization → covariate mean) and returns the
#' predicted rate with delta-method 95% CI.
#' @keywords internal
.class_essential_marginal_rates <- function(fit, class_col, essential_col, d_fit) {
  ## Marginal rates at the covariate mean — all standardized covariates
  ## (activity_z, bases_edited_z, and the bystander_*_count_*_z columns)
  ## are zero in the prediction grid. Auto-detect bystander z cols from
  ## the fit's model frame to be robust to the variable bystander
  ## dimensionality. essential_col may be NULL (class-only grid).
  byst_z_cols <- grep("^(burden_.*|bystander_.*_count_.*)_z$", names(d_fit), value = TRUE)
  base <- list(cls = levels(droplevels(factor(d_fit[[class_col]]))),
               activity_z = 0, bases_edited_z = 0)
  if (!is.null(essential_col)) base$ess <- unique(d_fit[[essential_col]])
  grid <- do.call(expand.grid, c(base, list(stringsAsFactors = FALSE)))
  for (c in byst_z_cols) grid[[c]] <- 0
  names(grid)[names(grid) == "cls"] <- class_col
  if (!is.null(essential_col)) names(grid)[names(grid) == "ess"] <- essential_col
  pr <- stats::predict(fit, newdata = grid, type = "link", se.fit = TRUE)
  grid$rate     <- plogis(pr$fit)
  grid$rate_lo  <- plogis(pr$fit - 1.96 * pr$se.fit)
  grid$rate_hi  <- plogis(pr$fit + 1.96 * pr$se.fit)
  grid$log_odds <- pr$fit
  grid$lo_se    <- pr$se.fit
  grid[, c(class_col, essential_col, "rate", "rate_lo", "rate_hi", "log_odds", "lo_se")]
}

#' Fit joint logistic with class × essential × covariate interactions.
#'
#' Recovers the class-conditional hit rate hierarchy after controlling for
#' editing activity and bystander load, with full class × essential ×
#' covariate interactions so the activity/bystander slope is allowed to
#' vary by class and essentiality (replaces the Mundlak within-class
#' adjustment for cross-class claims).
#'
#' @param d data.frame with hit_col, class_col, essential_col, activity_col,
#'   bases_edited_col, and bystander count columns (auto-detected unless
#'   `bystander_cols` specified).
#' @param hit_col character; binary outcome column (e.g., "depleted").
#' @param class_col character; class column (e.g., "CONSEQUENCE").
#' @param essential_col character; essential column (logical or factor).
#' @param activity_col character; activity covariate (default
#'   "forecast_be_score").
#' @param bases_edited_col character; bases edited covariate (default
#'   "bases.edited"). Set NULL to omit.
#' @param bystander_cols character vector; bystander count columns. NULL
#'   auto-detects via `^bystander_.*_count_` pattern.
#' @param drop_levels integer; drop class levels with fewer than this many
#'   observations (default 100).
#' @param essential_col character or NULL; essential column. NULL fits
#'   `class * covariates` with no essential dimension (single-stratum
#'   breakdowns, e.g. noncoding subclasses within essential genes).
#' @return list with `fit` (glm), `marginal_rates` (class [× essential]
#'   conditional rates), `coef` (tidy coefficient table), `class_lrt`
#'   (drop-one likelihood-ratio test of class: chisq/df/p), `n` (n used).
#' @export
fit_class_conditional_rates <- function(d,
                                         hit_col = "depleted",
                                         class_col = "CONSEQUENCE",
                                         essential_col = "essential",
                                         activity_col = "forecast_be_score",
                                         bases_edited_col = "bases.edited",
                                         bystander_cols = NULL,
                                         drop_levels = 100L) {
  d <- as.data.frame(d)
  stopifnot(hit_col %in% names(d), class_col %in% names(d), activity_col %in% names(d))
  ## essential_col optional: NULL fits class * covariates (no essential dimension),
  ## used for single-stratum breakdowns like noncoding subclasses within essentials.
  if (!is.null(essential_col)) stopifnot(essential_col %in% names(d))

  d$.outcome <- as.integer(as.logical(d[[hit_col]]))
  d$activity_z <- as.numeric(scale(d[[activity_col]]))
  cov_terms <- "activity_z"
  if (!is.null(bases_edited_col) && bases_edited_col %in% names(d)) {
    d$bases_edited_z <- as.numeric(scale(d[[bases_edited_col]]))
    cov_terms <- c(cov_terms, "bases_edited_z")
  }
  ## Each bystander class (PTC / missense / syn / noncoding × positional
  ## tier) enters as its own covariate — a PTC bystander is not
  ## equivalent to a syn bystander and we should not pretend it is.
  bz <- .attach_tiered_burden_z(d)
  d <- bz$d
  cov_terms <- c(cov_terms, bz$z_cols)

  ## drop small classes (otherwise interaction model is unstable)
  cls_n <- table(d[[class_col]])
  keep_cls <- names(cls_n)[cls_n >= drop_levels]
  d <- d[d[[class_col]] %in% keep_cls, , drop = FALSE]
  d[[class_col]] <- factor(d[[class_col]], levels = keep_cls)

  ## complete cases on the model variables
  ok <- stats::complete.cases(d[, c(".outcome", class_col, essential_col, cov_terms)])
  d_fit <- d[ok, , drop = FALSE]

  rhs <- paste(cov_terms, collapse = " + ")
  if (is.null(essential_col)) {
    fmla     <- stats::as.formula(sprintf(".outcome ~ %s * (%s)", class_col, rhs))
    null_rhs <- rhs
  } else {
    fmla     <- stats::as.formula(sprintf(".outcome ~ %s * %s * (%s)", class_col, essential_col, rhs))
    null_rhs <- sprintf("%s * (%s)", essential_col, rhs)
  }

  fit <- stats::glm(fmla, data = d_fit, family = stats::binomial())

  ## class effect by drop-one LRT: full model vs the model without class and its
  ## interactions (covariates, and essential if present, retained).
  fit0 <- stats::glm(stats::as.formula(paste(".outcome ~", null_rhs)),
                     data = d_fit, family = stats::binomial())
  a <- stats::anova(fit0, fit, test = "LRT")
  class_lrt <- list(chisq = a[["Deviance"]][2], df = a[["Df"]][2], p = a[["Pr(>Chi)"]][2])

  marginal <- .class_essential_marginal_rates(fit, class_col, essential_col, d_fit)

  coef_tab <- as.data.frame(summary(fit)$coef)
  coef_tab$term <- rownames(coef_tab)
  rownames(coef_tab) <- NULL
  names(coef_tab)[1:4] <- c("estimate", "se", "z", "p")
  coef_tab <- coef_tab[, c("term", "estimate", "se", "z", "p")]

  list(fit = fit, marginal_rates = marginal, coef = coef_tab,
       class_lrt = class_lrt, n = nrow(d_fit))
}

#' Per-gene fixed effect on raw estimate with activity / bystander controls.
#'
#' Frisch-Waugh-Lovell formulation of the gene-level effect: fit
#' \code{estimate ~ gene + activity + bystander + bases.edited} (gaussian)
#' on the supplied variant-level data, then extract the per-gene
#' coefficient. The gene effect is identified from cross-gene variation
#' at matched activity / bystander values, no per-variant residualization.
#'
#' Used for cross-screen comparisons (Sadhu, Costanzo) where a single
#' per-gene effect size is correlated with an external per-gene
#' score. The activity / bystander confound is handled at the gene-
#' level inference step rather than via per-variant Mundlak
#' residualization.
#'
#' @param d data.frame with estimate, gene_col, and the covariate columns.
#' @param gene_col character; gene identifier column (default "GENEID").
#' @param activity_col character; activity covariate (default
#'   "forecast_be_score").
#' @param bases_edited_col character; bases edited covariate.
#' @param bystander_cols character; auto-detect from `^bystander_.*_count_`.
#' @param class_col character or NULL; if provided AND multiple classes
#'   are present, includes \code{CONSEQUENCE * (activity + bystander)}
#'   interactions in the model so class-specific slopes are absorbed.
#' @param min_n_per_gene integer; minimum variants per gene to keep
#'   (default 2 — single-variant genes contribute the gene intercept
#'   directly but are non-informative for the activity slope).
#' @param weighted logical; if TRUE, weight by 1/std.error² (inverse-
#'   variance weighting, default TRUE).
#' @return data.frame with one row per gene: gene_col, n, effect, se,
#'   z, p.
#' @export
fit_gene_level_with_controls <- function(d,
                                          gene_col = "GENEID",
                                          response_col = "estimate",
                                          se_col = "std.error",
                                          activity_col = "forecast_be_score",
                                          bases_edited_col = "bases.edited",
                                          bystander_cols = NULL,
                                          class_col = NULL,
                                          covariates = TRUE,
                                          min_n_per_gene = 2L,
                                          weighted = TRUE) {
  d <- as.data.frame(d)
  stopifnot(response_col %in% names(d), se_col %in% names(d),
            gene_col %in% names(d))
  if (!requireNamespace("fixest", quietly = TRUE))
    stop("fixest is required for fit_gene_level_with_controls()")

  ## Covariate terms (activity + edit count + tiered burden). Skipped when
  ## covariates = FALSE, e.g. the response is ALREADY covariate-adjusted
  ## (beta_adj from fit_adjusted_z); re-adding them would double-adjust, so the
  ## gene effect is then just the gene fixed effect on the adjusted response.
  cov_terms <- character(0)
  if (covariates) {
    stopifnot(activity_col %in% names(d))
    d$activity_z <- as.numeric(scale(d[[activity_col]]))
    cov_terms <- "activity_z"
    if (!is.null(bases_edited_col) && bases_edited_col %in% names(d)) {
      d$bases_edited_z <- as.numeric(scale(d[[bases_edited_col]]))
      cov_terms <- c(cov_terms, "bases_edited_z")
    }
    bz <- .attach_tiered_burden_z(d)
    d <- bz$d
    cov_terms <- c(cov_terms, bz$z_cols)
  }

  multi_class <- !is.null(class_col) && class_col %in% names(d) &&
                   length(unique(d[[class_col]])) > 1
  ## RHS: class × covariates when both present; class main effect or covariates
  ## alone otherwise; intercept-only when neither (pure gene FE).
  if (multi_class && length(cov_terms)) {
    cov_rhs <- sprintf("%s * (%s)", class_col, paste(cov_terms, collapse = " + "))
  } else if (multi_class) {
    cov_rhs <- class_col
  } else if (length(cov_terms)) {
    cov_rhs <- paste(cov_terms, collapse = " + ")
  } else {
    cov_rhs <- "1"
  }

  cnt <- table(d[[gene_col]])
  keep <- names(cnt)[cnt >= min_n_per_gene]
  d <- d[d[[gene_col]] %in% keep, , drop = FALSE]
  d[[gene_col]] <- factor(d[[gene_col]], levels = keep)

  keep_cols <- c(response_col, se_col, gene_col, cov_terms,
                 if (multi_class) class_col)
  ok <- stats::complete.cases(d[, keep_cols, drop = FALSE])
  d_fit <- d[ok, , drop = FALSE]
  w <- if (weighted) 1 / d_fit[[se_col]]^2 else rep(1, nrow(d_fit))

  ## fixest demeans on gene FE for fast estimation of covariate slopes
  ## (orders of magnitude faster than dense lm at this scale). The gene
  ## fixed effects themselves are recovered via fixef().
  fmla <- stats::as.formula(sprintf("%s ~ %s | %s", response_col, cov_rhs, gene_col))
  fit <- if (weighted) {
    fixest::feols(fmla, data = d_fit, weights = w)
  } else {
    fixest::feols(fmla, data = d_fit)
  }
  fe <- fixest::fixef(fit, sorted = FALSE)
  gene_effects <- fe[[gene_col]]
  gene_ids <- names(gene_effects)

  ## Per-gene SE for the joint fixed-effect coefficient. Model-based:
  ##   SE_g = sigma_hat * sqrt(1 / sum(w_g))
  ## where sigma_hat² is the residual variance from the joint fit and
  ## w_g are the per-variant weights for gene g. This is the proper
  ## regression SE assuming the residual variance applies uniformly; it
  ## is wider than the pure inverse-variance SE (which assumes per-variant
  ## std.error IS the residual SD), so weakly-affected genes are not
  ## inflated to significance by tight per-variant std.errors.
  resid_v <- stats::residuals(fit)
  df_res <- fit$nobs - length(gene_ids) - length(fit$coefficients)
  df_res <- max(df_res, 1)
  sigma2 <- sum(w * resid_v^2) / df_res

  by_gene <- split(seq_along(d_fit[[gene_col]]), d_fit[[gene_col]])
  iv_se <- vapply(gene_ids, function(g) {
    sqrt(sigma2 / sum(w[by_gene[[g]]]))
  }, numeric(1))

  t_v <- gene_effects / iv_se
  p_v <- 2 * stats::pt(-abs(t_v), df = df_res)

  data.frame(
    setNames(list(gene_ids), gene_col),
    n      = as.integer(table(d_fit[[gene_col]])[gene_ids]),
    effect = unname(gene_effects),
    se     = unname(iv_se),
    t      = unname(t_v),
    p      = unname(p_v),
    row.names = NULL,
    stringsAsFactors = FALSE)
}

#' Gene-level variance-component test conditioning on covariates.
#'
#' Wraps \code{score_varcomp_by_level_big()} with an explicit covariate
#' matrix (editing activity, bases edited, bystander load, optionally
#' class). The existing VC scorer is already SKAT-style: it builds the
#' null model \eqn{y \sim X} via QR, takes Frisch-Waugh-Lovell residuals,
#' and computes the per-gene signed-z + chi-square Q on the residuals
#' with degrees-of-freedom correction for losing covariate dimensions.
#'
#' Use this when you want the VC null (concentrated within-gene
#' deviation from null, length-aware via \eqn{\lambda_g}) but ALSO want
#' to condition on activity / bystander confounders.
#'
#' @param cbe_df data.frame.
#' @param consequences character; variant classes to include.
#' @param min_n_per_gene integer; minimum variants per gene.
#' @param weighted logical; weight by 1 / std.error² (inverse-variance).
#' @param class_interactions logical; include CONSEQUENCE × covariate
#'   interactions in the null model (class-specific activity / bystander
#'   slopes). Default TRUE when multiple consequences.
#' @return data.table keyed by GENEID with n, z, p, padj, alias, essential.
#' @export
compute_gene_level_vc_joint <- function(cbe_df,
                                         consequences = c("nonsynonymous","stop_gained"),
                                         min_n_per_gene = 2L,
                                         weighted = TRUE,
                                         class_interactions = NULL) {
  d <- data.table::as.data.table(cbe_df)
  ok <- d$CONSEQUENCE %in% consequences &
        !is.na(d$estimate) & !is.na(d$std.error) & d$std.error > 0 &
        !is.na(d$GENEID) & !is.na(d$forecast_be_score) & !is.na(d$bases.edited)
  d <- d[ok, ]

  ## Restrict to genes with enough variants
  cnt <- table(d$GENEID)
  keep <- names(cnt)[cnt >= min_n_per_gene]
  d <- d[d$GENEID %in% keep, ]
  d$GENEID <- factor(d$GENEID, levels = keep)

  ## y = per-variant t-statistic (standard input to the VC scorer)
  y <- d$estimate / d$std.error
  ## w = inverse-variance weights on the t-stat scale. The VC scorer
  ## absorbs weights via WLS on the null model and weighted group sums.
  w <- if (weighted) 1 / d$std.error^2 else NULL

  ## Build covariate design matrix. Each bystander class (PTC / missense
  ## / syn / noncoding × positional tier — 16 columns by default) enters
  ## as its own covariate so the residualization can subtract
  ## class-of-bystander-specific contributions, not just an unweighted
  ## "bystander count" sum.
  d_df <- as.data.frame(d)
  d_df$activity_z      <- as.numeric(scale(d_df$forecast_be_score))
  d_df$bases_edited_z  <- as.numeric(scale(d_df$bases.edited))
  bz <- .attach_tiered_burden_z(d_df)
  d_df <- bz$d
  cov_terms <- c("activity_z", "bases_edited_z", bz$z_cols)

  multi_class <- length(consequences) > 1
  if (is.null(class_interactions)) class_interactions <- multi_class
  if (multi_class && class_interactions) {
    rhs <- sprintf("CONSEQUENCE * (%s)", paste(cov_terms, collapse = " + "))
  } else if (multi_class) {
    rhs <- paste(c("CONSEQUENCE", cov_terms), collapse = " + ")
  } else {
    rhs <- paste(cov_terms, collapse = " + ")
  }
  X <- stats::model.matrix(stats::as.formula(paste("~", rhs)), data = d_df)
  ## Some bystander columns are structurally zero (e.g., stop bystanders at
  ## canonical positions never occur given the bystander annotation rules);
  ## the resulting X has zero-variance / collinear columns that make
  ## solve(crossprod(X)) singular inside the VC scorer. Use QR pivoting to
  ## drop redundant columns before passing X downstream.
  qr_X <- qr(X)
  if (qr_X$rank < ncol(X)) {
    keep <- qr_X$pivot[seq_len(qr_X$rank)]
    dropped <- setdiff(colnames(X), colnames(X)[keep])
    if (length(dropped))
      message(sprintf("[compute_gene_level_vc_joint] dropped %d collinear cols: %s",
                      length(dropped), paste(head(dropped, 5), collapse = ", ")))
    X <- X[, keep, drop = FALSE]
  }

  res <- score_varcomp_by_level_big(y = y, g = d$GENEID, X = X, w = w)

  ## annotate alias + essential
  meta <- d[, .(alias     = first(stats::na.omit(ALIAS)),
                essential = first(essential)),
            by = GENEID]
  res <- data.table::as.data.table(res)
  data.table::setnames(res, "level", "GENEID")
  out <- merge(meta, res, by = "GENEID")
  data.table::setcolorder(out, c("GENEID","alias","essential","n","z","p","padj"))
  out[order(p)]
}

#' GMMAT-style SKAT score test with random-gene null model.
#'
#' Implements the polygenic-corrected score test for gene-level fitness
#' effects. Addresses the σ² inflation problem of the standard SKAT
#' framework where σ²_null is contaminated by other genes' true effects.
#'
#' Method:
#' 1. Fit linear mixed model null:
#'      y ~ X + (1 | GENEID),  weights = 1/std.error²
#'    where X carries CONSEQUENCE × essential × (activity + bystander_*)
#'    interactions and (1|GENEID) is the polygenic random-gene effect.
#'    REML estimates σ²_g (between-gene) and σ²_ε (within-gene residual)
#'    separately.
#' 2. Compute null-model residuals using the FIXED-effects part only
#'    (so each gene's signal remains in the residuals to be tested).
#' 3. Per-gene SKAT score statistic using σ²_ε (within-gene variance)
#'    in the denominator — properly small, not inflated by the other
#'    genes' real effects.
#'
#' Reference: Chen, H. et al. (2016). "Control for population structure
#' and relatedness for binary traits in genetic association studies via
#' logistic mixed models." Am J Hum Genet 98:653-666 (GMMAT).
#'
#' @param cbe_df data.frame.
#' @param consequences character; variant classes to include.
#' @param min_n_per_gene integer; minimum variants per gene.
#' @param weighted logical; inverse-variance weighting via lmer weights.
#' @param essential_interactions logical; include CONSEQUENCE × essential
#'   × covariate interactions in the fixed-effects portion of the null
#'   model (default TRUE).
#' @return data.table keyed by GENEID with n, z, p, padj, alias, essential.
#' @export
compute_gene_level_skat_lmm <- function(cbe_df,
                                         consequences = c("nonsynonymous","stop_gained"),
                                         min_n_per_gene = 2L,
                                         weighted = TRUE,
                                         essential_interactions = TRUE) {
  if (!requireNamespace("lme4", quietly = TRUE))
    stop("lme4 required for compute_gene_level_skat_lmm()")

  d <- data.table::as.data.table(cbe_df)
  ok <- d$CONSEQUENCE %in% consequences &
        !is.na(d$estimate) & !is.na(d$std.error) & d$std.error > 0 &
        !is.na(d$GENEID) & !is.na(d$forecast_be_score) &
        !is.na(d$bases.edited) & !is.na(d$essential)
  d <- d[ok, ]

  cnt <- table(d$GENEID)
  keep <- names(cnt)[cnt >= min_n_per_gene]
  d <- d[d$GENEID %in% keep, ]
  d$GENEID <- factor(d$GENEID, levels = keep)

  y <- d$estimate / d$std.error
  w <- if (weighted) 1 / d$std.error^2 else rep(1, nrow(d))

  ## Build fixed-effects design (covariates with class × essential × cov
  ## interactions if requested).
  d_df <- as.data.frame(d)
  d_df$activity_z      <- as.numeric(scale(d_df$forecast_be_score))
  d_df$bases_edited_z  <- as.numeric(scale(d_df$bases.edited))
  bz <- .attach_tiered_burden_z(d_df)
  d_df <- bz$d
  cov_terms <- c("activity_z", "bases_edited_z", bz$z_cols)
  multi_class <- length(consequences) > 1

  if (multi_class && essential_interactions) {
    rhs <- sprintf("CONSEQUENCE * essential * (%s)", paste(cov_terms, collapse = " + "))
  } else if (multi_class) {
    rhs <- sprintf("CONSEQUENCE * (%s)", paste(cov_terms, collapse = " + "))
  } else if (essential_interactions) {
    rhs <- sprintf("essential * (%s)", paste(cov_terms, collapse = " + "))
  } else {
    rhs <- paste(cov_terms, collapse = " + ")
  }

  ## Fit LMM null with random gene effect (lme4). The random intercept
  ## absorbs the between-gene variance into σ²_g; the residual variance
  ## sigma(fit)² is then the proper within-gene σ²_ε.
  fmla <- stats::as.formula(sprintf("y ~ %s + (1 | GENEID)", rhs))
  d_df$y <- y
  d_df$w <- w
  message("[skat_lmm] fitting LMM null...")
  fit <- lme4::lmer(fmla, data = d_df, weights = w, REML = TRUE,
                    control = lme4::lmerControl(check.conv.singular = "ignore"))
  sigma2_eps <- stats::sigma(fit)^2
  vc <- lme4::VarCorr(fit)
  sigma2_g <- if ("GENEID" %in% names(vc)) vc$GENEID[1] else 0
  message(sprintf("[skat_lmm] σ²_ε = %.4f   σ²_g = %.4f   between/within ratio = %.2f",
                  sigma2_eps, sigma2_g, sigma2_g / sigma2_eps))

  ## Fixed-effects-only residuals: predict on the fitted FE only
  ## (re.form = NA), so each gene's random-effect signal is left in the
  ## residuals to be tested.
  pred_fe <- stats::predict(fit, re.form = NA)
  r <- y - pred_fe

  ## Per-gene SKAT score statistic. Q_g = (Σ w_i r_i)² / (σ²_ε · λ_g)
  ## where λ_g = Σ w_i  (no covariate adjustment to λ — the LMM has
  ## already done that, and λ here just normalizes for per-gene n).
  g <- d_df$GENEID
  by_g <- split(seq_along(r), g)
  res <- data.table::data.table(
    GENEID = factor(names(by_g), levels = levels(g)),
    n      = lengths(by_g)
  )
  s_g  <- vapply(by_g, function(idx) sum(w[idx] * r[idx]), numeric(1))
  lam  <- vapply(by_g, function(idx) sum(w[idx]),          numeric(1))
  z_g  <- s_g / sqrt(sigma2_eps * lam)
  p_g  <- 2 * stats::pnorm(-abs(z_g))
  res$z <- as.numeric(z_g)
  res$p <- as.numeric(p_g)
  res$padj <- stats::p.adjust(res$p, "BH")

  ## annotate
  meta <- d[, .(alias = first(stats::na.omit(ALIAS)),
                essential = first(essential)), by = GENEID]
  out <- merge(meta, res, by = "GENEID")
  data.table::setcolorder(out, c("GENEID","alias","essential","n","z","p","padj"))
  out[order(p)]
}

#' Gene-level joint-FE significance + effect-size table.
#'
#' Wrapper around \code{fit_gene_level_with_controls()} that takes
#' \code{cbe_df}, filters to the gene-level consequence universe
#' (default PTC + missense, matching \code{cbe_gene_stat}), fits the
#' joint fixed-effect model, and returns a table keyed by GENEID with
#' \code{effect}, \code{se}, \code{p}, \code{padj} (BH), alias, and
#' essential. This is the joint-FE counterpart to \code{cbe_gene_stat}
#' (raw variance-component test): the per-gene effect is activity- and
#' bystander-conditional rather than activity-naive.
#'
#' @param cbe_df data.frame.
#' @param consequences character; variant classes to include.
#' @param min_n_per_gene integer; minimum variants per gene.
#' @param weighted logical; inverse-variance weighting.
#' @return data.table keyed by GENEID with effect/se/t/p/padj/alias/essential.
#' @export
compute_gene_level_joint <- function(cbe_df,
                                      consequences = c("nonsynonymous","stop_gained"),
                                      min_n_per_gene = 2L,
                                      weighted = TRUE,
                                      adjusted = FALSE) {
  d <- data.table::as.data.table(cbe_df)

  ## adjusted = TRUE: gene score is the fixed-effect gene model on the
  ## pre-adjusted per-variant effect beta_adj (fit_adjusted_z), consistent with
  ## the rest of the adjusted callset. beta_adj already residualizes editing
  ## activity + edit burden, so the gene model carries no covariate terms
  ## (covariates = FALSE): beta_adj ~ CONSEQUENCE | GENEID, weighted by 1/se_adj².
  ## If beta_adj is not baked on cbe_df, fit it here on the FULL callset (all
  ## classes) so the covariate betas match the canonical adjustment, then subset.
  if (adjusted && !("beta_adj" %in% names(d))) {
    src <- d[!is.na(estimate) & !is.na(std.error) & std.error > 0 &
             !is.na(forecast_be_score) & !is.na(bases.edited) & !is.na(essential)]
    d <- data.table::as.data.table(fit_adjusted_z(as.data.frame(src)))
  }
  resp <- if (adjusted) "beta_adj" else "estimate"
  se   <- if (adjusted) "se_adj"   else "std.error"

  ok <- d$CONSEQUENCE %in% consequences &
        !is.na(d[[resp]]) & !is.na(d[[se]]) & d[[se]] > 0 & !is.na(d$GENEID)
  if (!adjusted) ok <- ok & !is.na(d$forecast_be_score) & !is.na(d$bases.edited)
  d <- d[ok, ]

  res <- fit_gene_level_with_controls(
    d, gene_col = "GENEID", response_col = resp, se_col = se,
    class_col = if (length(consequences) > 1) "CONSEQUENCE" else NULL,
    covariates = !adjusted,
    min_n_per_gene = min_n_per_gene, weighted = weighted)
  res <- data.table::as.data.table(res)
  res[, padj := stats::p.adjust(p, "BH")]

  ## annotate alias + essential from cbe_df (one row per gene)
  ## data.table::first qualified: clusterProfiler/S4Vectors (loaded by the
  ## GO-enrichment script) export a `first` S4 generic that otherwise masks it.
  meta <- d[!is.na(GENEID),
            .(alias     = data.table::first(stats::na.omit(ALIAS)),
              essential = data.table::first(essential)),
            by = GENEID]
  data.table::setkey(meta, GENEID)
  data.table::setkey(res, GENEID)
  out <- meta[res]
  data.table::setcolorder(out, c("GENEID", "alias", "essential", "n",
                                  "effect", "se", "t", "p", "padj"))
  out[order(p)]
}

#' Per-variant activity/burden-adjusted effect, Z, and FDR.
#'
#' Residualizes the raw \code{estimate} against editing activity + the tiered
#' edit burden (the SAME covariates the joint logistic uses, via
#' \code{.attach_tiered_burden_z}) while KEEPING the class × essential baseline
#' and the per-variant residual, then re-forms a depletion Z on the adjusted
#' scale. Only the covariate contribution (main effects + class × essential
#' interactions) is subtracted; the class/essential effects are untouched.
#'
#' Model: \code{estimate ~ class*essential*(activity_z + bases_edited_z +
#' burden_high_z + burden_other_z + burden_outer_z)}, WLS with weights
#' \eqn{1/std.error^2}.
#'
#' The SE is the analytic partial-residual SE (delta method over the WLS
#' coefficients):
#'   \deqn{Var(adj_i) = \sigma^2_i - 2 (u_i \cdot M_i) + u_i (M^T W M) u_i}
#' with \eqn{u_i = M_i[cov] (M^T W M)^{-1}[cov,]}. At screen sample sizes the
#' coefficient-uncertainty terms are negligible (se_adj ≈ std.error), so this
#' is numerically a no-op relative to dividing the adjusted effect by
#' std.error, but it is computed properly for internal consistency and
#' reproducibility.
#'
#' @param d data.frame with estimate, std.error, class_col, essential_col,
#'   activity_col, bases_edited_col, and the tiered-burden source columns
#'   (c_at_3/9/10/11/12/16).
#' @param class_col,essential_col,activity_col,bases_edited_col column names.
#' @return \code{d} (as data.frame) with \code{beta_adj} (adjusted fitness
#'   rate), \code{se_adj}, \code{z_adj}, \code{p_adj} (two-sided), and
#'   \code{FDR_adj} (BH over the analysed rows) appended. Rows with incomplete
#'   model terms get NA.
#' @export
fit_adjusted_z <- function(d,
                           class_col = "CONSEQUENCE",
                           essential_col = "essential",
                           activity_col = "forecast_be_score",
                           bases_edited_col = "bases.edited") {
  d <- as.data.frame(d)
  need <- c("estimate", "std.error", class_col, essential_col,
            activity_col, bases_edited_col,
            "c_at_3", "c_at_9", "c_at_10", "c_at_11", "c_at_12", "c_at_16")
  stopifnot(all(need %in% names(d)))

  ok <- stats::complete.cases(d[, c("estimate", "std.error", class_col,
                                    essential_col, activity_col, bases_edited_col)]) &
        d$std.error > 0
  df <- d[ok, , drop = FALSE]
  df[[class_col]] <- droplevels(factor(df[[class_col]]))

  df$activity_z     <- as.numeric(scale(df[[activity_col]]))
  df$bases_edited_z  <- as.numeric(scale(df[[bases_edited_col]]))
  bz <- .attach_tiered_burden_z(df)
  df <- bz$d
  covs <- c("activity_z", "bases_edited_z", bz$z_cols)

  M <- stats::model.matrix(
    stats::as.formula(sprintf("estimate ~ %s * %s * (%s)",
                              class_col, essential_col, paste(covs, collapse = " + "))),
    data = df)
  w    <- 1 / df$std.error^2
  MtW  <- t(M * w)          # p x n
  MtWM <- MtW %*% M         # p x p
  B    <- solve(MtWM)       # (M'WM)^{-1}
  beta <- B %*% (MtW %*% df$estimate)

  ## covariate columns: any column that mentions a covariate (main or interaction)
  cov_cols <- which(Reduce(`|`, lapply(covs, function(c) grepl(c, colnames(M), fixed = TRUE))))
  Mc <- M[, cov_cols, drop = FALSE]
  beta_adj <- as.numeric(df$estimate - Mc %*% beta[cov_cols])

  ## analytic partial-residual variance (vectorised over rows)
  u       <- Mc %*% B[cov_cols, , drop = FALSE]   # n x p
  term_x  <- rowSums(u * M)                        # u_i . M_i
  term_q  <- rowSums((u %*% MtWM) * u)             # u_i (M'WM) u_i
  var_adj <- df$std.error^2 - 2 * term_x + term_q
  se_adj  <- sqrt(pmax(var_adj, 0))

  z_adj   <- beta_adj / se_adj
  p_adj   <- 2 * stats::pnorm(-abs(z_adj))
  FDR_adj <- stats::p.adjust(p_adj, "BH")

  d$beta_adj <- NA_real_; d$se_adj <- NA_real_; d$z_adj <- NA_real_
  d$p_adj <- NA_real_;    d$FDR_adj <- NA_real_
  d$beta_adj[ok] <- beta_adj
  d$se_adj[ok]   <- se_adj
  d$z_adj[ok]    <- z_adj
  d$p_adj[ok]    <- p_adj
  d$FDR_adj[ok]  <- FDR_adj
  d
}

#' Fit joint logistic for feature enrichment with essential interaction.
#'
#' Tests whether `predictor` independently predicts hit incidence beyond
#' class, essential, activity, and bystander load. Predictor × essential
#' interaction lets the slope differ between essential and non-essential
#' strata (the canonical biological interaction).
#'
#' @param d data.frame.
#' @param predictor character; feature to test.
#' @param hit_col character; binary outcome.
#' @param class_filter character; class(es) to include (e.g.,
#'   "nonsynonymous"). NULL = all classes (class enters as covariate).
#' @inheritParams fit_class_conditional_rates
#' @param standardize logical; z-score the predictor before fitting (default
#'   TRUE so beta is per-SD).
#' @return list with `fit`, `coef`, `n`.
#' @export
fit_feature_enrichment <- function(d,
                                    predictor,
                                    hit_col = "depleted",
                                    class_filter = NULL,
                                    class_col = "CONSEQUENCE",
                                    essential_col = "essential",
                                    activity_col = "forecast_be_score",
                                    bases_edited_col = "bases.edited",
                                    bystander_cols = NULL,
                                    standardize = TRUE) {
  d <- as.data.frame(d)
  stopifnot(predictor %in% names(d))

  if (!is.null(class_filter)) {
    d <- d[d[[class_col]] %in% class_filter, , drop = FALSE]
  }

  d$.outcome <- as.integer(as.logical(d[[hit_col]]))
  pred_vec <- d[[predictor]]
  if (is.logical(pred_vec)) pred_vec <- as.numeric(pred_vec)
  if (standardize) pred_vec <- as.numeric(scale(pred_vec))
  d$.predictor <- pred_vec

  d$activity_z <- as.numeric(scale(d[[activity_col]]))
  cov_terms <- "activity_z"
  if (!is.null(bases_edited_col) && bases_edited_col %in% names(d)) {
    d$bases_edited_z <- as.numeric(scale(d[[bases_edited_col]]))
    cov_terms <- c(cov_terms, "bases_edited_z")
  }
  bz <- .attach_tiered_burden_z(d)
  d <- bz$d
  cov_terms <- c(cov_terms, bz$z_cols)
  ## off-target load, so the adjusted set here matches the one used by every other
  ## sensitivity fit in ms_final3. Constant flags (a subset with no off-target
  ## guides) are dropped rather than entered as an NA coefficient.
  oz <- .attach_offtarget_flags(d)
  d  <- oz$d
  keep_ot <- vapply(oz$flag_cols,
                    function(cl) isTRUE(stats::sd(d[[cl]], na.rm = TRUE) > 0),
                    logical(1))
  cov_terms <- c(cov_terms, oz$flag_cols[keep_ot])

  ## class as additive control unless single class
  has_class <- length(unique(d[[class_col]])) > 1
  class_term <- if (has_class) sprintf(" + %s", class_col) else ""

  ## predictor × essential interaction; covariates additive
  rhs <- sprintf(".predictor * %s + %s%s",
                 essential_col, paste(cov_terms, collapse = " + "), class_term)
  fmla <- stats::as.formula(paste(".outcome ~", rhs))

  ok <- stats::complete.cases(d[, c(".outcome", ".predictor", essential_col,
                                     cov_terms, if (has_class) class_col)])
  d_fit <- d[ok, , drop = FALSE]
  fit <- stats::glm(fmla, data = d_fit, family = stats::binomial())

  coef_tab <- as.data.frame(summary(fit)$coef)
  coef_tab$term <- rownames(coef_tab)
  rownames(coef_tab) <- NULL
  names(coef_tab)[1:4] <- c("estimate", "se", "z", "p")
  coef_tab <- coef_tab[, c("term", "estimate", "se", "z", "p")]

  list(fit = fit, coef = coef_tab, n = nrow(d_fit), predictor = predictor,
       class_filter = class_filter)
}
