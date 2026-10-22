## Arrayed editing-survival assay for the 20-guide validation panel.
##
## Readout: colonies recovered with the editor INDUCED (galactose) over colonies with the
## editor OFF (glucose), one culture per guide. It is a lethality assay, not the screen's
## competitive-fitness assay: it asks whether installing the variant kills, so it resolves
## the strongly depleted end of the panel and says little about the near-neutral middle.
##
## The counts arrive as three separate pastes in three different shapes (batch 1 as a
## percent with stock numbers in the label, batches 2 and 3 as a ratio, batch 3 with the
## spacer alongside). They are recorded verbatim in editing_survival_counts.tsv, including
## the non-integer dilution-corrected counts and the free-text notes, and reshaped here.
## Nothing in the TSV is a derived number except the survival value the experimenter
## reported, which is recomputed and checked rather than trusted.
##
## Label reconciliation: four labels do not match validation_panel.tsv (TSH1/THS1,
## RPO1/RPO21, POL13/POL31, APC11_1/APC11_2). Batch 1 carries JB_DNA stock numbers in the
## label (175-, 177-, 179-) and those are checked against the panel's JB_DNA column, so
## that mapping is verified rather than assumed. The other three are asserted by this
## script and are the likeliest reading of a typo, not a confirmed identity.
##
## Output: results/11_validation_panel/03_editing_survival/
##
## The survival dot-plot this script drew into plots/ is gone with the other unread
## diagnostics: 04_survival_vs_screen.R and 08_sanger_vs_survival.R read the CSVs,
## and no figure in the registry reads the render.
source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)

OUT  <- ms_results("11_validation_panel", "03_editing_survival")
HERE <- "analysis/11_validation_panel"

x <- fread(file.path(HERE, "editing_survival_counts.tsv"), sep = "\t", na.strings = "NA")

## ---- identity correction: cultures 4-1 and 5-1 were mixed up ----
## Reported by the experimenter. The COUNTS belong to the physical tube and stay where they
## are; the IDENTITY (label and spacer) is what was exchanged, so both move together and the
## spacer check below still has something consistent to test. The TSV keeps the paste
## verbatim and label_as_pasted preserves what was originally written on each row.
SWAP <- c("4-1", "5-1")
x[, label_as_pasted := label_as_given]
if (!all(SWAP %chin% x$culture_id)) stop("[04] cultures to exchange are not both present")
x[culture_id %chin% SWAP, `:=`(label_as_given  = rev(label_as_given),
                               guide_as_given  = rev(guide_as_given))]
PANEL <- fread(file.path(HERE, "validation_panel.tsv"), sep = "\t", colClasses = "character")
PANEL[, panel_order := as.integer(panel_order)]
PANEL[, JB_DNA := ifelse(trimws(JB_DNA) == "", NA_character_, trimws(JB_DNA))]

## ---- recompute the reported survival and check it ----
x[, survival := gal_count / glu_count]
x[, reported := fifelse(reported_unit == "percent", survival_reported / 100, survival_reported)]
bad <- x[abs(survival - reported) > 1e-4]
if (nrow(bad))
  stop("[04] recomputed survival disagrees with the reported value for: ",
       paste(bad$label_as_given, collapse = ", "))

## ---- map each culture onto the panel ----
## stock-number prefix, e.g. "175-BSP1" -> JB_DNA 175, label BSP1
x[, stock := fifelse(grepl("^[0-9]+-", label_as_given),
                     sub("^([0-9]+)-.*$", "\\1", label_as_given), NA_character_)]
x[, label := sub("^[0-9]+-", "", label_as_given)]
ALIAS <- c(TSH1 = "THS1", RPO1 = "RPO21", POL13 = "POL31", APC11_1 = "APC11_2")
x[, label_panel := fifelse(label %chin% names(ALIAS), ALIAS[label], label)]
x[, label_corrected := label %chin% names(ALIAS)]

IS_CTRL <- x$label_panel == "Control"
unmatched <- x[!IS_CTRL & !label_panel %chin% PANEL$label, unique(label_panel)]
if (length(unmatched))
  stop("[04] culture label(s) absent from validation_panel.tsv: ",
       paste(unmatched, collapse = ", "))

x <- merge(x, PANEL[, .(label_panel = label, panel_order, JB_DNA, category, panel_guide = guide)],
           by = "label_panel", all.x = TRUE, sort = FALSE)

## the stock numbers are an independent check on the batch-1 labels: if 179- did not point
## at THS1 in the panel, the TSH1 -> THS1 reading would be wrong
chk <- x[!is.na(stock)]
if (nrow(chk[stock != JB_DNA]))
  stop("[04] stock number does not match the panel's JB_DNA for: ",
       paste(chk[stock != JB_DNA, label_as_given], collapse = ", "))

## batch 3 supplies the spacer, so the label mapping can be checked against sequence too
seqchk <- x[!is.na(guide_as_given)]
if (nrow(seqchk[toupper(guide_as_given) != toupper(panel_guide)]))
  stop("[04] pasted spacer does not match the panel spacer for: ",
       paste(seqchk[toupper(guide_as_given) != toupper(panel_guide), label_as_given],
             collapse = ", "))

## ---- pool repeat cultures of the same guide ----
## CYR1 was plated twice (batch 1: 1/134, batch 2: 0/128). Those are two plates of one
## guide, not two cultures. Survival is a ratio of counts, so the pooled estimate sums the
## counts, 1/262 = 0.0038, and sits between the two plates with a correspondingly tighter
## interval. Carried as two rows it entered the dispersion estimate twice, took two slots
## in the BH correction, and contributed two points to every downstream correlation.
##
## Pooling happens HERE, after the per-culture checks (the reported survival, the stock
## numbers, the spacer) and before anything is estimated, so the checks still see the
## plates as pasted and every statistic below sees one culture per guide.
x[, batch := as.character(batch)]
x[, n_cultures := .N, by = label_panel]
if (x[, any(n_cultures > 1L)]) {
  x[n_cultures > 1L,
    `:=`(gal_count  = sum(gal_count),
         glu_count  = sum(glu_count),
         batch      = paste(sort(unique(batch)), collapse = "+"),
         culture_id = paste(culture_id, collapse = "+"),
         note       = paste(unique(note[!is.na(note) & nzchar(note)]), collapse = "; ")),
    by = label_panel]
  x <- x[!duplicated(label_panel)]
  x[, survival := gal_count / glu_count]
}

## ---- statistics against the control ----
## gal and glu are independent colony counts, so survival is a ratio of two counts and the
## natural first model is binomial on gal/(gal+glu). That model is WRONG for this plate set,
## and the correction below is the single most consequential step in this script.
##
## There is ONE culture per guide. Plating volume, dilution, and transformation efficiency
## therefore vary from guide to guide with nothing in the model to absorb them, so the counts
## are overdispersed relative to binomial. The dispersion is estimated from the cultures that
## ought to be null (the control, plus every guide whose variant the screen did NOT call
## depleted): under a binomial model their spread around the control is pure counting error,
## so whatever excess they show is the plate-to-plate term.
##
## phi is then carried into every test. It is an UPPER bound, because a genuine effect hiding
## in the null set inflates it; phi_trim, refit without the two most extreme null cultures,
## is the matching lower bound, and both are written out so the choice is visible.
##
## Test choice: the quasi-likelihood ratio test (scaled deviance against chi-square on 1 df),
## not Wald and not Fisher. Wald is useless here because a culture with zero galactose
## colonies drives the estimate and its standard error to infinity together, returning P = 1
## on the most obviously dead plate on the panel. Fisher's exact is well behaved at phi = 1
## and agrees with the binomial LRT to the third digit, but it cannot carry a dispersion term
## at all, which is why it is not the reported statistic.
##
## Intervals are corrected the same way, by profiling the SCALED deviance: the interval is
## the set of survival values whose deviance divided by phi stays under the chi-square cutoff.
## That keeps the bars and the significance calls on one footing, which a binomial-exact
## interval beside a dispersion-corrected P value does not. Profiling rather than a Wald or
## log-ratio interval because CYR1 has zero galactose colonies, where log(0) and the Wald
## standard error both blow up but the deviance stays finite and simply runs the lower bound
## to zero. The binomial-exact interval is kept alongside as ci_*_binom: it still describes
## the counting error on one plate, which is a real quantity, just not the one to compare on.
ctrl <- x[label_panel == "Control"]
if (nrow(ctrl) != 1L) stop("[04] expected exactly one Control culture, found ", nrow(ctrl))

x[, integer_counts := abs(gal_count - round(gal_count)) < 1e-9 &
                      abs(glu_count - round(glu_count)) < 1e-9]
x[, `:=`(gal_i = round(gal_count), glu_i = round(glu_count))]
x[, c("ci_lo_binom", "ci_hi_binom") := {
  ci <- mapply(function(a, b) {
    p <- binom.test(a, a + b)$conf.int
    c(p[1] / (1 - p[1]), p[2] / (1 - p[2]))
  }, gal_i, glu_i)
  list(ci[1, ], ci[2, ])
}]
x[, rel_survival := survival / ctrl$survival]
## re-take the control row now that gal_i / glu_i exist: .qlrt reads them off it, and a copy
## taken before those columns were added silently compares every culture against nothing
ctrl <- x[label_panel == "Control"]

## screen call per guide, only to define the null set: did the spacer install any variant the
## screen called significantly depleted? Keyed on the spacer, as everywhere else in this folder.
cbe <- data.table::copy(cbe_df)
sc <- cbe[guide %chin% PANEL$guide & !is.na(estimate),
          .(screen_depleted = any(FDR < 0.05 & estimate < 0)), by = guide]
x <- merge(x, merge(PANEL[, .(label_panel = label, guide)], sc, by = "guide")[, !"guide"],
           by = "label_panel", all.x = TRUE, sort = FALSE)
if (x[label_panel != "Control" & is.na(screen_depleted), .N])
  stop("[04] no screen call for: ",
       paste(x[label_panel != "Control" & is.na(screen_depleted), label_panel], collapse = ", "))

nullset <- x[label_panel == "Control" | screen_depleted == FALSE]
if (nrow(nullset) < 6L)
  stop("[04] only ", nrow(nullset), " null cultures; too few to estimate dispersion")
.disp <- function(dt)
  summary(glm(cbind(gal_i, glu_i) ~ 1, family = quasibinomial, data = dt))$dispersion
PHI <- .disp(nullset)
## lower bound: drop the two null cultures contributing most to the excess, so the bound is
## defined by the data rather than by naming the two genes we happen to suspect
pres <- abs(residuals(glm(cbind(gal_i, glu_i) ~ 1, family = binomial, data = nullset),
                      type = "pearson"))
PHI_TRIM <- .disp(nullset[order(-pres)][-(1:2)])
if (PHI < 1) PHI <- 1   # underdispersion is not a licence to shrink the intervals

## quasi-likelihood ratio test of each culture against the control
.qlrt <- function(a, b, phi) {
  d <- data.frame(g = c(a, ctrl$gal_i), u = c(b, ctrl$glu_i))
  pchisq(glm(cbind(g, u) ~ 1, family = binomial, data = d)$deviance / phi,
         df = 1, lower.tail = FALSE)
}
x[, p_binom := mapply(.qlrt, gal_i, glu_i, 1)]
x[, p_quasi := mapply(.qlrt, gal_i, glu_i, PHI)]
x[label_panel == "Control", `:=`(p_binom = NA_real_, p_quasi = NA_real_)]
x[, `:=`(fdr_binom = p.adjust(p_binom, "BH"), fdr_quasi = p.adjust(p_quasi, "BH"))]
## dispersion-corrected interval on each culture's own survival: profile the scaled deviance
## D(p)/phi against the 1-df chi-square cutoff, then map the proportion p back to the ratio
## p/(1-p). Reduces to the usual likelihood interval when phi is 1.
.xlogx <- function(n, e) if (n <= 0) 0 else n * log(n / e)
.dev <- function(a, b, pr) { n <- a + b; 2 * (.xlogx(a, n * pr) + .xlogx(b, n * (1 - pr))) }
.prof <- function(a, b, phi, lvl = 0.95) {
  n <- a + b; cut <- qchisq(lvl, 1) * phi; ph <- a / n
  f <- function(pr) .dev(a, b, pr) - cut
  lo <- if (a == 0) 0 else stats::uniroot(f, c(1e-12, ph), tol = 1e-12)$root
  hi <- if (b == 0) 1 else stats::uniroot(f, c(ph, 1 - 1e-12), tol = 1e-12)$root
  c(lo / (1 - lo), hi / (1 - hi))
}
x[, c("ci_lo", "ci_hi") := {
  ci <- mapply(function(a, b) .prof(a, b, PHI), gal_i, glu_i)
  list(ci[1, ], ci[2, ])
}]
## the bars must contain the point they are drawn around
if (x[survival < ci_lo - 1e-9 | survival > ci_hi + 1e-9, .N])
  stop("[04] a profile interval does not bracket its own survival estimate")
## and must be wider than the binomial ones they replace, since phi > 1
if (PHI > 1 && x[(ci_hi - ci_lo) < (ci_hi_binom - ci_lo_binom) - 1e-9, .N])
  stop("[04] a dispersion-corrected interval came out narrower than the binomial one")

## the headline call, and the reason a reader should not use fdr_binom
x[, call_quasi := fifelse(is.na(fdr_quasi), "control",
                   fifelse(fdr_quasi < 0.05 & survival < 1, "reduced survival",
                   fifelse(fdr_quasi < 0.05, "raised survival", "not distinguishable")))]
x[, lost_to_dispersion := !is.na(fdr_binom) & fdr_binom < 0.05 & fdr_quasi >= 0.05]

disp <- data.table(
  item = c("null cultures", "dispersion phi", "phi, two most extreme null cultures dropped",
           "standard errors understated by", "calls at FDR<0.05, binomial",
           "calls at FDR<0.05, quasi-binomial", "lost to dispersion"),
  value = c(nrow(nullset), round(PHI, 3), round(PHI_TRIM, 3), round(sqrt(PHI), 3),
            x[fdr_binom < 0.05, .N], x[fdr_quasi < 0.05, .N],
            paste(x[lost_to_dispersion == TRUE, label_panel], collapse = ", ")))
fwrite(disp, file.path(OUT, "dispersion.csv"))

## ---- flags the caller has to resolve before these numbers are used ----
x[, flag := ""]
x[integer_counts == FALSE,
  flag := paste(flag, "non-integer count (dilution-corrected); CI and P are approximate", sep = "; ")]
x[!is.na(alt_survival),
  flag := paste(flag, sprintf("second glu count %g gives survival %.4f", alt_glu_scaled, alt_survival), sep = "; ")]
x[label_corrected == TRUE,
  flag := paste(flag, sprintf("label read as %s", label_panel), sep = "; ")]
x[label_as_given != label_as_pasted,
  flag := paste(flag, sprintf("identity exchanged with the other SCR culture (pasted as %s); confirm by sequencing",
                              label_as_pasted), sep = "; ")]
x[label_panel %chin% x[duplicated(label_panel), label_panel],
  flag := paste(flag, "measured more than once", sep = "; ")]
x[lost_to_dispersion == TRUE,
  flag := paste(flag, "significant on a binomial model only; does NOT survive the plate-to-plate dispersion", sep = "; ")]
x[, flag := sub("^; ", "", flag)]

setorder(x, survival)
res <- x[, .(panel_order, label = label_panel, label_as_given, label_as_pasted,
             category, batch, culture_id,
             glu_count, gal_count, survival = round(survival, 4),
             ci_lo = round(ci_lo, 4), ci_hi = round(ci_hi, 4),
             ci_lo_binom = round(ci_lo_binom, 4), ci_hi_binom = round(ci_hi_binom, 4),
             rel_survival = round(rel_survival, 4),
             p_binom = signif(p_binom, 3), fdr_binom = signif(fdr_binom, 3),
             p_quasi = signif(p_quasi, 3), fdr_quasi = signif(fdr_quasi, 3),
             call_quasi, lost_to_dispersion, screen_depleted,
             integer_counts, n_cultures, note, flag)]
fwrite(res, file.path(OUT, "editing_survival.csv"))

## coverage against the panel: which of the 20 guides have a survival measurement
cov <- merge(PANEL[, .(panel_order, label, category)],
             x[, .(label = label_panel, n_cultures = .N), by = .(label_panel)][, .(label, n_cultures)],
             by = "label", all.x = TRUE)
cov[is.na(n_cultures), n_cultures := 0L]
setorder(cov, panel_order)
fwrite(cov, file.path(OUT, "panel_coverage.csv"))


cat("\n================ dispersion ================\n"); print(disp, class = FALSE)
cat("\n================ survival, ascending ================\n")
print(res[, .(label, category, glu_count, gal_count, survival,
              fdr_binom, fdr_quasi, call_quasi)], class = FALSE)
cat("\n================ flags ================\n")
print(res[flag != "", .(label, flag)], class = FALSE)
cat("\n================ panel coverage ================\n")
print(cov, class = FALSE)
cat(sprintf("\nsaved to %s\n", OUT))
