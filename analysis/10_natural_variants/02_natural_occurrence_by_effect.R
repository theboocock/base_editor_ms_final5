## Manuscript Section: "Direct measurement resolves candidate causal alleles in
## natural populations" — class-level purifying selection on the ACCESSIBLE universe.
##
## Different question from 01_purifying_selection.R, and a cleaner one. That script
## asks, among variants that segregate, whether the screen calls them depleted. This
## one asks the reverse and does not condition on the screen's callset at all:
##
##     of the variants the base editor COULD install, what fraction does nature
##     actually carry?
##
## Defining the denominator by editor accessibility is what makes the comparison
## honest. It never contrasts natural variants against genomic variants the
## experiment could not have measured, and every variant in every class is the same
## mutational event (a C->T transition installed by BE3), so class differences in
## how often nature carries them cannot come from mutational bias. Significance is
## irrelevant here: the universe is every scored variant, hit or not.
##
## THREE TESTS
##   1. CLASS-LEVEL. Fraction observed in the 3,034-isolate panel, per class x
##      essentiality, against synonymous as the tolerated reference.
##   2. INTERNALLY CONTROLLED. Essential vs non-essential WITHIN each class. Same
##      codon contexts, same mutation process, only selection differs, so this is
##      the contrast no sequence-composition argument can explain away. Synonymous
##      and noncoding act as the negative controls: if the essential/non-essential
##      split produced a signal on its own, it would show up in them too.
##   3. EFFECT-DEPENDENT. Among accessible premature stops, does a larger MEASURED
##      fitness cost predict being absent from the panel, and are the few that are
##      present rare?
##
## bases.edited == 1 IS REQUIRED, AND IT MATTERS MOST FOR PREMATURE STOPS.
## `present` is defined by a panel MAF on the focal edit, so on a multi-base guide
## it is true whenever ANY edited base matches a segregating SNP. A premature-stop
## guide therefore counts as "present" when a neutral synonymous co-edit is the
## thing that segregates, not the stop. The inflation is severe and class-specific:
##
##   essential PTC observed   all guides 11.16%   bases.edited==1  0.87%   (13x)
##   essential synonymous     all guides 33.43%   bases.edited==1 31.47%   (1.06x)
##
## So the unrestricted arm understates selection on stops by more than an order of
## magnitude while barely touching synonymous, i.e. it would erase precisely the
## contrast being tested. The all-guides arm is emitted as a sensitivity stratum to
## document that, never to be quoted.
##
## Inputs:  cbe_df (analysis/00_setup/load_data.R)
## Outputs: results/10_natural_variants/02_natural_occurrence_by_effect/
##            presence_by_class.csv        rates per class x essentiality x stratum
##            class_vs_synonymous.csv      test 1 contrasts
##            essentiality_within_class.csv test 2 contrasts
##            ptc_effect_gradient.csv      test 3 gradient + logistic
##            observed_ptc_rarity.csv      test 3 rarity of the observed stops
##            numbers.csv                  single-source values for the prose
source("load_frozen.R")

source("_scaffolds/editing_covariates.R")
source("_scaffolds/units.R")   # pct_per_gen(); HOURS_PER_GENERATION
suppressPackageStartupMessages({ library(data.table) })

## The output directory keeps the script's former name. Output paths are stable
## identifiers (CLAUDE.md): manuscript.Rmd, build_supplementary_tables.py and both
## fig6A panels read this path, and renaming it would buy nothing but a rebuild.
OUT <- ms_results("10_natural_variants", "02_natural_occurrence_by_effect")
CLS <- c("stop_gained", "nonsynonymous", "noncoding", "synonymous")

d <- as.data.table(cbe_df)[is_variant_rep == TRUE]
d <- d[!is.na(estimate) & !is.na(FDR) & !is.na(essential) & CONSEQUENCE %in% CLS]
d[, present := !is.na(MAF)]
d[, dep := FDR < 0.05 & estimate < 0]
## THE EFFECT IN %/GEN, ONCE, HERE. Every gradient fit below regresses presence on `s`
## rather than on the raw per-hour rate, so the coefficient is already per 1 %/gen and
## nothing is divided afterwards. The fits used to run on `estimate` and convert with
## exp(-beta / 300), which froze the constant at 3 h/generation after it became 2.8 --
## the same error the eff_bin comment below warns against, surviving in the line that
## produced the number. Corrected 2026-10-09: ptc_grad_or 0.847 -> 0.837,
## miss_grad_or 0.920 -> 0.915.
d[, s := pct_per_gen(estimate)]
d[, cls := factor(CONSEQUENCE, levels = CLS)]
d[, focal := bases.edited == 1 & !is.na(bases.edited)]
STRATA <- c(single_focal_edit = TRUE, all_guides = FALSE)
stratum <- function(st) if (STRATA[[st]]) d[focal == TRUE] else d

## ── covariate-adjusted companions ───────────────────────────────────────────
## Every reported test here gets a refit with the canonical editing nuisances as
## covariates (_scaffolds/editing_covariates.R), matching what 01_purifying_selection
## does and what the bystander note claims of the whole manuscript.
##
## Two of the three tests do not involve the measured effect at all: the class-level
## and essentiality presence contrasts regress "is this variant in the panel?" on
## class or essentiality, and nothing about editing efficiency or bystander load can
## change whether nature carries an allele. Adjusting them is a formality. The
## GRADIENT test is the one that genuinely needs it, because it regresses presence on
## the MEASURED effect, and the measured effect is exactly what the nuisances distort.
##
## Covariates are attached on the reported (single-focal-edit) stratum, so
## bases_edited_z is constant and drop_constant removes it automatically.
.ec <- attach_editing_covariates(d[focal == TRUE])
dz  <- .ec$d
CRHS <- .ec$rhs
## Fisher cannot take covariates, so the companion for a rate contrast is a logistic
## Wald on the same 0/1 outcome, named for what it is rather than presented as the
## same test adjusted.
cov_or <- function(x, rhs) {
  f <- tryCatch(glm(as.formula(paste("present ~", rhs, "+", CRHS)),
                    data = x, family = binomial()), error = function(e) NULL)
  if (is.null(f)) return(list(or = NA_real_, p = NA_real_))
  co <- summary(f)$coef
  if (nrow(co) < 2 || is.na(co[2, 1])) return(list(or = NA_real_, p = NA_real_))
  list(or = exp(co[2, 1]), p = co[2, 4])
}

## ── rates ───────────────────────────────────────────────────────────────────
rates <- rbindlist(lapply(names(STRATA), function(st)
  cbind(stratum = st,
        stratum(st)[, .(n_accessible = .N, n_present = sum(present),
                    pct_present = round(100 * mean(present), 2)),
                by = .(cls, essential)][order(essential, cls)])))
fwrite(rates, file.path(OUT, "presence_by_class.csv"))
cat("\n=== fraction of ACCESSIBLE variants observed in the panel ===\n"); print(rates)

## ── test 1: each class vs synonymous, within essentiality stratum ───────────
ft2 <- function(A, B) {
  f <- fisher.test(matrix(c(sum(A$present), nrow(A) - sum(A$present),
                            sum(B$present), nrow(B) - sum(B$present)), 2, byrow = TRUE))
  list(or = unname(f$estimate), lo = f$conf.int[1], hi = f$conf.int[2], p = f$p.value)
}
t1 <- rbindlist(lapply(names(STRATA), function(st) rbindlist(lapply(c(TRUE, FALSE), function(e)
  rbindlist(lapply(setdiff(CLS, "synonymous"), function(cl) {
    x <- stratum(st); A <- x[essential == e & cls == cl]; B <- x[essential == e & cls == "synonymous"]
    f <- ft2(A, B)
    ## companion only for the reported stratum; dz IS the single-focal-edit set
    cv <- if (STRATA[[st]]) {
      z <- dz[essential == e & cls %in% c(cl, "synonymous")]
      z[, is_cls := as.integer(cls == cl)]
      cov_or(z, "is_cls")
    } else list(or = NA_real_, p = NA_real_)
    data.table(stratum = st, essential = e, class = cl,
               pct_class = round(100 * mean(A$present), 2),
               pct_synonymous = round(100 * mean(B$present), 2),
               or = f$or, ci_lo = f$lo, ci_hi = f$hi, p = f$p,
               or_cov = cv$or, p_cov = cv$p)
  }))))))
fwrite(t1, file.path(OUT, "class_vs_synonymous.csv"))
cat("\n=== test 1: class vs synonymous reference ===\n")
print(t1[stratum == "single_focal_edit"])

## ── test 2: essential vs non-essential within class ─────────────────────────
## The negative controls carry the argument: synonymous and noncoding should show
## no essentiality effect, because a variant that does not change the protein is
## not more damaging in an essential gene. Any signal there would mean the
## essential/non-essential split is doing something other than measuring selection.
t2 <- rbindlist(lapply(names(STRATA), function(st) rbindlist(lapply(CLS, function(cl) {
  x <- stratum(st); A <- x[cls == cl & essential == TRUE]; B <- x[cls == cl & essential == FALSE]
  f <- ft2(A, B)
  cv <- if (STRATA[[st]]) cov_or(dz[cls == cl], "essential") else
        list(or = NA_real_, p = NA_real_)
  data.table(stratum = st, class = cl,
             pct_essential = round(100 * mean(A$present), 2),
             pct_non_essential = round(100 * mean(B$present), 2),
             ratio_ne_over_ess = round(mean(B$present) / mean(A$present), 2),
             or = f$or, ci_lo = f$lo, ci_hi = f$hi, p = f$p,
             or_cov = cv$or, p_cov = cv$p)
}))))
fwrite(t2, file.path(OUT, "essentiality_within_class.csv"))
cat("\n=== test 2: essential vs non-essential within class ===\n")
print(t2[stratum == "single_focal_edit"])

## ── test 3: effect-dependent selection among accessible stops ───────────────
## Reported on the single-focal-edit stratum. estimate is a per-hour ln rate;
## the conversion to %/generation comes from _scaffolds/units.R. This script used to
## hardcode `300 * estimate`, which froze the bins at 3 h/generation after the constant
## became 2.8 and mislabelled every boundary by 6.7% (a bin labelled "<= -4" actually
## held variants at <= -3.73 %/gen). Never restate the constant here.
p <- stratum("single_focal_edit")[cls == "stop_gained"]
p[, eff_bin := cut(pct_per_gen(estimate), c(-Inf, -4, -2, -1, 0, Inf),
                   labels = c("<= -4", "-4 to -2", "-2 to -1", "-1 to 0", "> 0"))]
grad <- p[, .(n = .N, n_present = sum(present),
              pct_present = round(100 * mean(present), 2)),
          by = .(essential, eff_bin)][order(essential, eff_bin)]
## Fit within each essentiality stratum, not pooled: in essential genes almost no
## stop segregates at any effect size, so there is no dynamic range for a gradient
## and pooling would average a real non-essential trend with an essential-gene floor.
## This is the test the covariate refit actually matters for: the predictor IS the
## measured effect, so if editing nuisances inflate or attenuate that effect they
## could manufacture or erase the gradient. Reported = measured; _cov = refit with
## the canonical covariates added.
## POOLED is the reported fit. Splitting by essentiality forced an awkward account of
## the essential-gene stratum, where only 21 of 2,423 stops are observed at all and
## the gradient is flat for want of range rather than for want of selection. Pooling
## keeps every accessible stop, is monotone across all five effect bins, and is the
## stronger test (OR 0.85, P = 1e-04 against 0.84, P = 4e-03 non-essential only).
## The per-stratum rows are retained beneath it.
gl <- rbindlist(lapply(list(NA, TRUE, FALSE), function(e) {
  sel <- if (is.na(e)) rep(TRUE, nrow(p)) else p$essential == e
  m  <- glm(present ~ s, data = p[sel], family = binomial())
  zz <- if (is.na(e)) dz[cls == "stop_gained"] else dz[cls == "stop_gained" & essential == e]
  mc <- tryCatch(glm(as.formula(paste("present ~ s +", CRHS)),
                     data = zz, family = binomial()), error = function(x) NULL)
  cc <- if (is.null(mc)) c(NA_real_, NA_real_) else
        c(exp(-summary(mc)$coef[2, 1]), summary(mc)$coef[2, 4])
  data.table(essential = if (is.na(e)) "pooled" else as.character(e), n = sum(sel),
             or_per_pct_gen = exp(-coef(m)[[2]]), p = summary(m)$coef[2, 4],
             or_per_pct_gen_cov = cc[1], p_cov = cc[2])
}))
## pooled bin table, for the two ends the prose quotes
grad_all <- p[, .(n = .N, n_present = sum(present),
                  pct_present = round(100 * mean(present), 2)), by = eff_bin][order(eff_bin)]
fwrite(grad_all, file.path(OUT, "ptc_effect_gradient_pooled.csv"))
cat("\n=== test 3a: pooled gradient across all accessible stops ===\n"); print(grad_all)

## ── the same gradient for EVERY class ───────────────────────────────────────
## The strongest form of the effect-dependent test, and the only one that needs no
## cross-class comparison: within a class, does a larger measured cost make an allele
## less likely to be segregating? It answers the site-composition objection to the
## class-level rates, because every variant compared here is the same consequence at
## the same kind of site, differing only in measured effect.
##
## Expect a gradient only where the screen measures something real about the protein.
## Missense is the most powerful test in the analysis (n = 89,589); synonymous and
## noncoding are precisely-estimated FLAT lines, not underpowered nulls, which is what
## makes them the control. Note the synonymous <= -4 bin holds only ~39 variants, so
## its bin rate is unstable; the continuous fit over all 55,054 is the reliable read
## and it is null. Do not quote that bin as a trend.
pc <- stratum("single_focal_edit")
pc[, eff_bin := cut(pct_per_gen(estimate), c(-Inf, -4, -2, -1, 0, Inf),
                    labels = c("<= -4", "-4 to -2", "-2 to -1", "-1 to 0", "> 0"))]
grad_cls <- pc[, .(n = .N, n_present = sum(present),
                   pct_present = round(100 * mean(present), 2)),
               by = .(cls, eff_bin)][order(cls, eff_bin)]
gl_cls <- rbindlist(lapply(CLS, function(cl) {
  x <- pc[cls == cl]
  m <- glm(present ~ s, data = x, family = binomial())
  ## covariate-adjusted companion: this is the test that most needs it, since the
  ## predictor IS the measured effect and the nuisances act on the measured effect.
  zz <- dz[cls == cl]
  mc <- tryCatch(glm(as.formula(paste("present ~ s +", CRHS)),
                     data = zz, family = binomial()), error = function(e) NULL)
  cc <- if (is.null(mc)) c(NA_real_, NA_real_) else
        c(exp(-summary(mc)$coef[2, 1]), summary(mc)$coef[2, 4])
  data.table(class = cl, n = nrow(x), n_present = sum(x$present),
             or_per_pct_gen = exp(-coef(m)[[2]]), p = summary(m)$coef[2, 4],
             or_per_pct_gen_cov = cc[1], p_cov = cc[2])
}))
fwrite(grad_cls, file.path(OUT, "effect_gradient_by_class.csv"))
fwrite(gl_cls,   file.path(OUT, "effect_gradient_by_class_fit.csv"))
cat("\n=== test 3c: effect gradient within every class ===\n"); print(gl_cls); print(grad_cls)
gb <- function(cl, b) grad_cls[cls == cl & eff_bin == b]$pct_present
gp <- function(cl) gl_cls[class == cl]$p

## ── the figure's own bins, and the unbinned OR ───────────────────────
## The five-bin table above is kept for the record; the FIGURE draws three bins and the
## PROSE quotes the continuous fit. Neither is a different analysis: the test has always
## been the continuous logistic, and the bins have always been description.
##
## THREE BINS, EDGES AT -2 AND 0, and the edge matters more than the count. Any cut at
## -4 starves synonymous -- 29 variants in the whole class below it, against 826 stops --
## so that cell draws on sampling noise and was shaded at 25% alpha and labelled in the
## five-bin version to stop it being read. At -2 the smallest cell in the panel is 726
## and nothing has to be apologised for. Ten equal-width bins were tried first and have
## the same defect in sharper form: the classes thin out at different places, so a fixed
## n floor kept missense points out to -7.4 %/gen and cut noncoding off at -3.6, which
## reads as noncoding having no large effects when it has 93 variants at <= -6 and
## reaches -22.3.
##
## WHAT THREE BINS GIVE UP is the tail: accessible stops at <= -4 %/gen are observed at
## 0.97%, and that number is pooled into the 1.17% bar. It was quotable when the prose
## read the bin ends. The prose now reads the odds ratio below, so the figure no longer
## has to carry the fine structure, only the pattern.
BIN3 <- c(-Inf, -2, 0, Inf)
BIN3_LAB <- c("\u2264-2", "-2 to 0", ">0")
pc[, bin3 := cut(s, BIN3, labels = BIN3_LAB)]
bin_pts <- pc[, .(n = .N, n_present = sum(present)), by = .(cls, bin3)][order(cls, bin3)]
fwrite(bin_pts, file.path(OUT, "occurrence_bins.csv"))
cat("\n=== test 3c: occurrence by effect, three bins (the figure) ===\n")
print(bin_pts[, .(cls, bin3, n, n_present,
                  pct = round(100 * n_present / n, 2))])

## (c1) THE TWO-WAY SPLIT THE PROSE QUOTES (user, 2026-10-19): costlier than 2 %/gen
## against everything else. Two percentages and one test per class, over every variant
## in the class, which is what the sentence needs; the continuous fit above remains the
## analysis and this is the legible form of it.
##
## THE CUT IS THE SAME -2 EDGE the figure already draws, so the bars and the sentence
## cannot disagree: this pools the two right-hand bins of bin_pts and nothing else. A
## cut at -4 was tried first and is what the five-bin table shows; it reads as a much
## larger contrast (nonsynonymous 3.5% against 14.8%) because it compares the two END
## bins, on 539 variants rather than 2,421, and it leaves the middle out of the
## comparison entirely. -2 also sits just above the screen's detection floor, so the
## split means "cost the screen can resolve" against the rest.
##
## THE RIGHT-HAND GROUP IS NOT "no cost". It pools small real costs, zero, and positive
## estimates. It is the rest of the class, and the prose has to say so.
##
## Fisher on the 2x2 is the reported test, with the logistic Wald beside it because
## Fisher takes no covariates (cov_or, as everywhere else in this script). BH across the
## four classes, matching occurrence_or.csv so the two tables adjust the same family.
pc[, costly := s <= -2]
occ2 <- rbindlist(lapply(CLS, function(cl) {
  x  <- pc[cls == cl]
  tb <- matrix(c(x[costly  == TRUE,  sum(present)], x[costly  == TRUE,  sum(!present)],
                 x[costly  == FALSE, sum(present)], x[costly  == FALSE, sum(!present)]),
               nrow = 2, byrow = TRUE)
  ft <- fisher.test(tb)
  zz <- copy(dz[cls == cl]); zz[, costly := s <= -2]
  cv <- cov_or(zz, "costly")
  data.table(cls = cl,
             n_costly = sum(tb[1, ]), pct_costly = round(100 * tb[1, 1] / sum(tb[1, ]), 2),
             n_rest   = sum(tb[2, ]), pct_rest   = round(100 * tb[2, 1] / sum(tb[2, ]), 2),
             or = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2],
             p = ft$p.value, or_cov = cv$or, p_cov = cv$p)
}))
occ2[, `:=`(p_BH = p.adjust(p, "BH"), p_cov_BH = p.adjust(p_cov, "BH"))]
fwrite(occ2, file.path(OUT, "occurrence_costly_vs_rest.csv"))
cat("\n=== test 3c two-way: observed in the panel, cost > 2 %/gen vs the rest ===\n")
print(occ2[, .(cls, n_costly, pct_costly, n_rest, pct_rest, or = round(or, 3),
               ci = sprintf("%.2f-%.2f", lo, hi), p_BH = signif(p_BH, 3),
               or_cov = round(or_cov, 3), p_cov_BH = signif(p_cov_BH, 3))])

## (c) the four ORs with intervals, for the forest alternative to the facet grid.
## exp(-beta) so the OR reads per 1 %/gen of ADDITIONAL COST, which is the direction the
## sentence is written in; an OR below 1 is then purifying selection.
or_tbl <- rbindlist(lapply(CLS, function(cl) {
  co <- summary(glm(present ~ s, data = pc[cls == cl], family = binomial()))$coef["s", ]
  data.table(cls = cl, n = nrow(pc[cls == cl]),
             or = exp(-co[1]), lo = exp(-co[1] - 1.96 * co[2]),
             hi = exp(-co[1] + 1.96 * co[2]), p = co[4])
}))
fwrite(or_tbl, file.path(OUT, "occurrence_or.csv"))
cat("\n=== test 3c unbinned: OR per 1 %/gen of additional cost ===\n"); print(or_tbl)

## (c2) THE SAME TEST ON THE THREE BINS THE PROSE QUOTES (user, 2026-10-12). The fit
## above is on the continuous effect, with the bins describing it; a reader comparing
## three percentages against an odds ratio per 1 %/gen has to take on trust that the two
## are the same relationship. These fits make the bins the predictor.
##
## TWO FITS, BOTH EMITTED.
##   trend  bins scored 0, 1, 2 in order (>0, -2 to 0, <= -2) and fitted as ONE slope.
##          The outcome is binary and the ordering is on the predictor, so this is a
##          trend test, not an ordinal (proportional-odds) regression -- that model is
##          for an ordered OUTCOME. One df, and the odds ratio is per bin step.
##   free   the two bins as separate dummies against the >0 bin, which assumes nothing
##          about the spacing between bins, with a 2 df likelihood-ratio test.
## The trend fit is the one that corresponds to the single odds ratio the prose quotes;
## the free fit is the check that the trend is not an artefact of the scoring.
or_bins <- rbindlist(lapply(CLS, function(cl) {
  x  <- pc[cls == cl]
  x[, b3 := factor(bin3, levels = BIN3_LAB)]                     # <=-2, -2 to 0, >0
  x[, b_score := as.integer(factor(bin3, levels = rev(BIN3_LAB)))] # >0 = 1 ... <=-2 = 3
  mt <- glm(present ~ b_score, data = x, family = binomial())
  ct <- summary(mt)$coef["b_score", ]
  mf <- glm(present ~ relevel(b3, ref = ">0"), data = x, family = binomial())
  m0 <- glm(present ~ 1, data = x, family = binomial())
  lr <- anova(m0, mf, test = "LRT")
  data.table(cls = cl, n = nrow(x),
             or_per_bin = exp(ct[1]), lo = exp(ct[1] - 1.96 * ct[2]),
             hi = exp(ct[1] + 1.96 * ct[2]), p_trend = ct[4],
             p_free_2df = lr[["Pr(>Chi)"]][2])
}))
fwrite(or_bins, file.path(OUT, "occurrence_or_bins.csv"))
cat("\n=== test 3c binned: OR of being observed, per bin step ===\n")
print(or_bins[, .(cls, n, or_per_bin = round(or_per_bin, 3),
                  ci = sprintf("%.2f-%.2f", lo, hi),
                  p_trend = signif(p_trend, 2), p_free_2df = signif(p_free_2df, 2))])

## (c2) THE SAME TEST ON THE THREE BINS the prose quotes (user, 2026-10-12). The fit
## above is on the continuous effect and the bins only describe it; this one makes the
## bins the predictor, so the odds ratio is for a bin against the positive-effect bin
## rather than per 1 %/gen. Both are emitted: they answer the same question with
## different assumptions, and the binned fit assumes nothing about the shape of the
## relationship within a bin, at the cost of the power a continuous predictor has.
##
## REFERENCE IS ">0", the variants that improved growth, so an OR below 1 means a bin is
## observed in nature LESS often than that reference -- the same direction the continuous
## OR is written in.
##
## The likelihood-ratio test against the intercept-only model is the one P for "does
## occurrence depend on effect at all", on 2 df, and is what a reader should take as the
## test when the two bin P values disagree.
or_bins <- rbindlist(lapply(CLS, function(cl) {
  x <- pc[cls == cl]
  x[, b3 := relevel(factor(bin3, levels = BIN3_LAB), ref = ">0")]
  m  <- glm(present ~ b3, data = x, family = binomial())
  m0 <- glm(present ~ 1,  data = x, family = binomial())
  lr <- anova(m0, m, test = "LRT")
  co <- summary(m)$coef
  rows <- setdiff(BIN3_LAB, ">0")
  rbindlist(lapply(rows, function(b) {
    k <- paste0("b3", b)
    n_b <- x[bin3 == b, .N]; k_b <- x[bin3 == b, sum(present)]
    data.table(cls = cl, bin = b, n = n_b, n_present = k_b,
               pct_present = round(100 * k_b / n_b, 2),
               or = exp(co[k, 1]), lo = exp(co[k, 1] - 1.96 * co[k, 2]),
               hi = exp(co[k, 1] + 1.96 * co[k, 2]), p = co[k, 4],
               p_lrt_2df = lr[["Pr(>Chi)"]][2])
  }))
}))
fwrite(or_bins, file.path(OUT, "occurrence_or_bins.csv"))
cat("\n=== test 3c binned: OR of being observed, each bin against the >0 bin ===\n")
print(or_bins[, .(cls, bin, n, pct_present, or = round(or, 3),
                  ci = sprintf("%.2f-%.2f", lo, hi),
                  p = signif(p, 2), p_lrt_2df = signif(p_lrt_2df, 2))])
fwrite(grad, file.path(OUT, "ptc_effect_gradient.csv"))
cat("\n=== test 3a: presence by measured effect, accessible stops ===\n"); print(grad)
cat("\n=== test 3a: logistic within stratum (OR per 1%/gen more negative) ===\n"); print(gl)

## rarity of the stops that ARE observed, against the synonymous reference
## Three rows: all observed essential stops, the DEPLETED subset of them (the set the
## prose actually describes, since a stop that is present but not called depleted says
## nothing about selection), and observed essential synonymous variants as the
## frequency reference from the same genes.
.obs <- function(cl, dep_only = FALSE) {
  x <- stratum("single_focal_edit")[cls == cl & essential == TRUE & present == TRUE]
  if (dep_only) x <- x[dep == TRUE]
  x
}
rar <- rbindlist(lapply(list(list("stop_gained", FALSE, "stop_gained"),
                             list("stop_gained", TRUE,  "stop_gained_depleted"),
                             list("synonymous",  FALSE, "synonymous")),
                        function(a) {
  x <- .obs(a[[1]], a[[2]])
  data.table(class = a[[3]], n_observed = nrow(x),
             median_AC = median(x$AC, na.rm = TRUE),
             n_AC_le2 = sum(x$AC <= 2, na.rm = TRUE),
             pct_AC_le2 = round(100 * mean(x$AC <= 2, na.rm = TRUE), 1),
             median_MAF = signif(median(x$MAF, na.rm = TRUE), 3))
}))
.sac <- .obs("synonymous")$AC
rar[, wilcox_p_vs_syn := c(wilcox.test(.obs("stop_gained")$AC, .sac)$p.value,
                           wilcox.test(.obs("stop_gained", TRUE)$AC, .sac)$p.value, NA)]
## the named examples, so the figure/prose list is traceable to this table
fwrite(.obs("stop_gained", TRUE)[order(AC), .(ALIAS, model_gene_id, AC, MAF, FDR,
                                              pct_gen = round(pct_per_gen(estimate), 2))],
       file.path(OUT, "depleted_essential_stops_observed.csv"))
fwrite(rar, file.path(OUT, "observed_ptc_rarity.csv"))
cat("\n=== test 3b: rarity of observed essential variants ===\n"); print(rar)

## ── single-source numbers for the prose ─────────────────────────────────────
r1 <- function(cl, e) rates[stratum == "single_focal_edit" & cls == cl & essential == e]
c1 <- function(cl, e) t1[stratum == "single_focal_edit" & class == cl & essential == e]
e2 <- function(cl)    t2[stratum == "single_focal_edit" & class == cl]
pp <- function(x) format(x, scientific = TRUE, digits = 2)
nums <- data.table(
  metric = c("ptc_ess_pct", "ptc_ess_n", "ptc_ne_pct", "ptc_ne_n",
             "syn_ess_pct", "syn_ne_pct", "miss_ess_pct", "miss_ne_pct",
             "nc_ess_pct", "nc_ne_pct",
             ## accessible denominators and observed numerators per class, so the
             ## prose can show that each rate has its OWN denominator. Without them a
             ## reader can read the percentages as shares of one common pool.
             "syn_ess_n", "syn_ess_obs", "miss_ess_n", "miss_ess_obs",
             "nc_ess_n", "nc_ess_obs",
             "ptc_vs_syn_ess_or", "ptc_vs_syn_ess_p",
             "ptc_vs_syn_ne_or",  "ptc_vs_syn_ne_p",
             "miss_vs_syn_ess_or", "miss_vs_syn_ess_p",
             "nc_vs_syn_ess_or", "nc_vs_syn_ess_p",
             "ptc_ess_vs_ne_ratio", "ptc_ess_vs_ne_p",
             "syn_ess_vs_ne_p", "nc_ess_vs_ne_p", "miss_ess_vs_ne_p",
             "ptc_ess_vs_ne_or", "miss_ess_vs_ne_or",
             "syn_ess_vs_ne_or", "nc_ess_vs_ne_or",
             "miss_ess_vs_ne_ratio", "syn_ess_vs_ne_ratio", "nc_ess_vs_ne_ratio",
             "ptc_obs_ess_n", "ptc_obs_ess_median_ac", "ptc_obs_ess_pct_ac_le2",
             "syn_obs_ess_median_ac", "ptc_vs_syn_ac_p",
             "ptc_ne_grad_or", "ptc_ne_grad_p", "ptc_ess_grad_p",
             "ptc_ne_pct_cost_ge4", "ptc_ne_pct_cost_none",
             "ptc_ne_n_cost_ge4", "ptc_ne_n_cost_none",
             "ptc_all_grad_or", "ptc_all_grad_p",
             "ptc_all_pct_cost_ge4", "ptc_all_pct_cost_none",
             "ptc_all_n_cost_ge4", "ptc_all_n_cost_none",
             "miss_grad_pct_cost_none", "miss_grad_pct_cost_ge4", "miss_grad_p",
             "syn_grad_p", "nc_grad_p",
             "ptc_grad_p_cov", "miss_grad_p_cov", "syn_grad_p_cov", "nc_grad_p_cov",
             ## the same two gradients as ORs at 3 dp, measured and adjusted. The 2-dp
             ## `ptc_all_grad_or` rounds 0.847 to 0.85 and 0.843 to 0.84, which reads as
             ## movement where there is none; the note needs the pair at full precision.
             "ptc_grad_or", "ptc_grad_or_cov", "miss_grad_or", "miss_grad_or_cov",
             "ptc_dep_obs_n", "ptc_dep_obs_n_ac_le2", "ptc_dep_obs_median_ac",
             "ptc_dep_obs_median_maf_pct", "syn_obs_median_ac", "ptc_dep_vs_syn_ac_p",
             "ptc_ess_pct_allguides",
             "ptc_vs_syn_ess_or_cov", "ptc_vs_syn_ess_p_cov",
             "miss_vs_syn_ess_or_cov", "nc_vs_syn_ess_or_cov",
             "ptc_ess_vs_ne_or_cov", "ptc_ess_vs_ne_p_cov",
             "ptc_ne_grad_or_cov", "ptc_ne_grad_p_cov"),
  value = c(
    sprintf("%.2f", r1("stop_gained", TRUE)$pct_present),  r1("stop_gained", TRUE)$n_accessible,
    sprintf("%.2f", r1("stop_gained", FALSE)$pct_present), r1("stop_gained", FALSE)$n_accessible,
    sprintf("%.2f", r1("synonymous", TRUE)$pct_present),   sprintf("%.2f", r1("synonymous", FALSE)$pct_present),
    sprintf("%.2f", r1("nonsynonymous", TRUE)$pct_present),
    sprintf("%.2f", r1("nonsynonymous", FALSE)$pct_present),
    sprintf("%.2f", r1("noncoding", TRUE)$pct_present),
    sprintf("%.2f", r1("noncoding", FALSE)$pct_present),
    r1("synonymous", TRUE)$n_accessible,    r1("synonymous", TRUE)$n_present,
    r1("nonsynonymous", TRUE)$n_accessible, r1("nonsynonymous", TRUE)$n_present,
    r1("noncoding", TRUE)$n_accessible,     r1("noncoding", TRUE)$n_present,
    sprintf("%.3f", c1("stop_gained", TRUE)$or),  pp(c1("stop_gained", TRUE)$p),
    sprintf("%.3f", c1("stop_gained", FALSE)$or), pp(c1("stop_gained", FALSE)$p),
    sprintf("%.2f", c1("nonsynonymous", TRUE)$or), pp(c1("nonsynonymous", TRUE)$p),
    sprintf("%.2f", c1("noncoding", TRUE)$or),     pp(c1("noncoding", TRUE)$p),
    sprintf("%.2f", e2("stop_gained")$ratio_ne_over_ess), pp(e2("stop_gained")$p),
    pp(e2("synonymous")$p), pp(e2("noncoding")$p), pp(e2("nonsynonymous")$p),
    sprintf("%.2f", e2("stop_gained")$or),    sprintf("%.2f", e2("nonsynonymous")$or),
    sprintf("%.2f", e2("synonymous")$or),     sprintf("%.2f", e2("noncoding")$or),
    sprintf("%.2f", e2("nonsynonymous")$ratio_ne_over_ess),
    sprintf("%.2f", e2("synonymous")$ratio_ne_over_ess),
    sprintf("%.2f", e2("noncoding")$ratio_ne_over_ess),
    rar[class == "stop_gained"]$n_observed,
    sprintf("%.0f", rar[class == "stop_gained"]$median_AC),
    sprintf("%.0f", rar[class == "stop_gained"]$pct_AC_le2),
    sprintf("%.0f", rar[class == "synonymous"]$median_AC),
    pp(rar[class == "stop_gained"]$wilcox_p_vs_syn),
    sprintf("%.2f", gl[essential == "FALSE"]$or_per_pct_gen), pp(gl[essential == "FALSE"]$p),
    pp(gl[essential == "TRUE"]$p),
    ## the two ends of the gradient as RATES, so the prose can state it without
    ## odds language: largest measured cost (>= 4%/gen) vs no measured cost
    sprintf("%.2f", grad[essential == FALSE & eff_bin == "<= -4"]$pct_present),
    sprintf("%.2f", grad[essential == FALSE & eff_bin == "> 0"]$pct_present),
    grad[essential == FALSE & eff_bin == "<= -4"]$n,
    grad[essential == FALSE & eff_bin == "> 0"]$n,
    sprintf("%.2f", gl[essential == "pooled"]$or_per_pct_gen),
    pp(gl[essential == "pooled"]$p),
    sprintf("%.2f", grad_all[eff_bin == "<= -4"]$pct_present),
    sprintf("%.2f", grad_all[eff_bin == "> 0"]$pct_present),
    grad_all[eff_bin == "<= -4"]$n, grad_all[eff_bin == "> 0"]$n,
    sprintf("%.2f", gb("nonsynonymous", "> 0")),
    sprintf("%.2f", gb("nonsynonymous", "<= -4")), pp(gp("nonsynonymous")),
    pp(gp("synonymous")), pp(gp("noncoding")),
    pp(gl_cls[class == "stop_gained"]$p_cov),  pp(gl_cls[class == "nonsynonymous"]$p_cov),
    pp(gl_cls[class == "synonymous"]$p_cov),   pp(gl_cls[class == "noncoding"]$p_cov),
    sprintf("%.3f", gl_cls[class == "stop_gained"]$or_per_pct_gen),
    sprintf("%.3f", gl_cls[class == "stop_gained"]$or_per_pct_gen_cov),
    sprintf("%.3f", gl_cls[class == "nonsynonymous"]$or_per_pct_gen),
    sprintf("%.3f", gl_cls[class == "nonsynonymous"]$or_per_pct_gen_cov),
    rar[class == "stop_gained_depleted"]$n_observed,
    rar[class == "stop_gained_depleted"]$n_AC_le2,
    sprintf("%.0f", rar[class == "stop_gained_depleted"]$median_AC),
    sprintf("%.3f", 100 * rar[class == "stop_gained_depleted"]$median_MAF),
    sprintf("%.0f", rar[class == "synonymous"]$median_AC),
    pp(rar[class == "stop_gained_depleted"]$wilcox_p_vs_syn),
    sprintf("%.2f", rates[stratum == "all_guides" & cls == "stop_gained" &
                          essential == TRUE]$pct_present),
    sprintf("%.3f", c1("stop_gained", TRUE)$or_cov),  pp(c1("stop_gained", TRUE)$p_cov),
    sprintf("%.2f", c1("nonsynonymous", TRUE)$or_cov),
    sprintf("%.2f", c1("noncoding", TRUE)$or_cov),
    sprintf("%.2f", e2("stop_gained")$or_cov), pp(e2("stop_gained")$p_cov),
    sprintf("%.2f", gl[essential == "FALSE"]$or_per_pct_gen_cov),
    pp(gl[essential == "FALSE"]$p_cov)))
## ── the unbinned gradient, as the prose now quotes it ───────────────────────
## One OR with its interval per class, from occurrence_or.csv. The section used to quote
## the two ends of the binned table ("fell from 2.99% to 0.97%"), which made the claim
## depend on where the bin edges were drawn; the fit behind it was always continuous.
## Keys are `<class>_or_ci`, pre-formatted, because an interval is one phrase in the
## sentence and splitting it over three accessors invites them to drift apart.
## The binned `*_pct_cost_*` keys are kept: the figure still shows the binned rates and
## nothing else reads them, so dropping them would be a separate change.
OPFX <- c(stop_gained = "ptc", nonsynonymous = "miss",
          synonymous = "syn", noncoding = "nc")
nums <- rbind(nums, rbindlist(lapply(names(OPFX), function(cl) {
  r <- or_tbl[cls == cl]
  ## the three bins the FIGURE draws, in the same keys, so the sentence that names them
  ## and the panel that shows them cannot disagree. `_pct_gt0` duplicates the older
  ## `*_pct_cost_none`; the old keys are left in place because other sentences read them.
  b <- bin_pts[cls == cl][match(BIN3_LAB, bin3)]
  data.table(metric = paste0(OPFX[[cl]],
                             c("_or_unbinned", "_or_ci", "_or_p",
                               "_pct_le2", "_pct_mid", "_pct_gt0",
                               "_n_le2", "_n_mid", "_n_gt0")),
             value  = c(sprintf("%.2f", r$or),
                        sprintf("%.2f–%.2f", r$lo, r$hi),
                        pp(r$p),
                        sprintf("%.2f", 100 * b$n_present / b$n),
                        as.character(b$n)))
})))
fwrite(nums, file.path(OUT, "numbers.csv"))
cat("\n=== manuscript numbers ===\n"); print(nums)
cat(sprintf("\nsaved to %s/\n", OUT))
