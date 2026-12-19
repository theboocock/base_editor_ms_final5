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
## THE TEST
##   Effect-dependent. Within each class, does a larger MEASURED fitness cost
##   predict being absent from the panel?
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
## contrast being tested.
##
## Inputs:  cbe_df (analysis/00_setup/load_data.R)
## Outputs: results/10_natural_variants/02_natural_occurrence_by_effect/
##            occurrence_bins.csv          three-bin rates (the figure)
##            occurrence_costly_vs_rest.csv two-way split
##            occurrence_or.csv            unbinned OR per class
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
## THE EFFECT IN %/GEN, ONCE, HERE. Every gradient fit below regresses presence on `s`
## rather than on the raw per-hour rate, so the coefficient is already per 1 %/gen and
## nothing is divided afterwards. The fits used to run on `estimate` and convert with
## exp(-beta / 300), which froze the constant at 3 h/generation after it became 2.8,
## surviving in the line that produced the number. Corrected 2026-10-09: ptc_grad_or 0.847 -> 0.837,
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
## makes them the control.
pc <- stratum("single_focal_edit")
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
cat("\n=== test 3c: effect gradient within every class ===\n"); print(gl_cls)

## ── the figure's own bins, and the unbinned OR ───────────────────────
## The FIGURE draws three bins and the
## PROSE quotes the continuous fit. Neither is a different analysis: the test has always
## been the continuous logistic, and the bins have always been description.
##
## Three bins, edges at -2 and 0, and the edge matters more than the count. Any cut at
## -4 starves synonymous -- 29 variants in the whole class below it, against 826 stops --
## so that cell draws on sampling noise and was shaded at 25% alpha and labelled in the
## five-bin version to stop it being read. At -2 the smallest cell in the panel is 726
## and nothing has to be apologised for. Ten equal-width bins were tried first and have
## the same defect in sharper form: the classes thin out at different places, so a fixed
## n floor kept missense points out to -7.4 %/gen and cut noncoding off at -3.6, which
## reads as noncoding having no large effects when it has 93 variants at <= -6 and
## reaches -22.3.
##
## What three bins give up is the tail: accessible stops at <= -4 %/gen are observed at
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
## The cut is the same -2 edge the figure already draws, so the bars and the sentence
## cannot disagree: this pools the two right-hand bins of bin_pts and nothing else. A
## cut at -4 was tried first; it reads as a much
## larger contrast (nonsynonymous 3.5% against 14.8%) because it compares the two END
## bins, on 539 variants rather than 2,421, and it leaves the middle out of the
## comparison entirely. -2 also sits just above the screen's detection floor, so the
## split means "cost the screen can resolve" against the rest.
##
## The right-hand group is not "no cost". It pools small real costs, zero, and positive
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

## ── single-source numbers for the prose ─────────────────────────────────────
pp <- function(x) format(x, scientific = TRUE, digits = 2)
nums <- data.table(
  metric = c("ptc_grad_p_cov", "miss_grad_p_cov", "syn_grad_p_cov", "nc_grad_p_cov",
             ## the stop and missense gradients as ORs at 3 dp, measured and adjusted;
             ## the note needs the pair at full precision.
             "ptc_grad_or", "ptc_grad_or_cov", "miss_grad_or", "miss_grad_or_cov"),
  value = c(
    pp(gl_cls[class == "stop_gained"]$p_cov),  pp(gl_cls[class == "nonsynonymous"]$p_cov),
    pp(gl_cls[class == "synonymous"]$p_cov),   pp(gl_cls[class == "noncoding"]$p_cov),
    sprintf("%.3f", gl_cls[class == "stop_gained"]$or_per_pct_gen),
    sprintf("%.3f", gl_cls[class == "stop_gained"]$or_per_pct_gen_cov),
    sprintf("%.3f", gl_cls[class == "nonsynonymous"]$or_per_pct_gen),
    sprintf("%.3f", gl_cls[class == "nonsynonymous"]$or_per_pct_gen_cov)))
## ── the unbinned gradient, as the prose now quotes it ───────────────────────
## One P per class, from occurrence_or.csv. The section used to quote
## the two ends of the binned table ("fell from 2.99% to 0.97%"), which made the claim
## depend on where the bin edges were drawn; the fit behind it was always continuous.
OPFX <- c(stop_gained = "ptc", nonsynonymous = "miss",
          synonymous = "syn", noncoding = "nc")
nums <- rbind(nums, rbindlist(lapply(names(OPFX), function(cl) {
  r <- or_tbl[cls == cl]
  data.table(metric = paste0(OPFX[[cl]], "_or_p"),
             value  = pp(r$p))
})))
fwrite(nums, file.path(OUT, "numbers.csv"))
cat("\n=== manuscript numbers ===\n"); print(nums)
cat(sprintf("\nsaved to %s/\n", OUT))
