## 08_sanger_vs_survival.R
## Combine colony genotypes (06/07) with the plating survival assay (04).
##
## Survival says how many cells tolerate editor induction. Sanger says what
## genotype the survivors carry. Together they separate three situations that
## look identical in either assay alone:
##   guide inactive        - survival high, survivors unedited, no bystanders
##   edit tolerated        - survival high, survivors edited
##   edit counterselected  - survival low, survivors unedited but bystanders present
source("load_frozen.R")

VP       <- file.path(.MS5_ROOT, "results", "11_validation_panel")
RES_DIR  <- file.path(VP, "08_sanger_vs_survival")
dir.create(RES_DIR,  showWarnings = FALSE, recursive = TRUE)

SURV_LOW <- 0.5    # survival below this = reduced survival on induction
EDIT_HI  <- 50     # percent of colonies with a clean intended edit

gen  <- read.csv(file.path(VP, "05_sanger_genotyping/summary_by_target.csv"), stringsAsFactors = FALSE)
col  <- read.csv(file.path(VP, "05_sanger_genotyping/per_colony_calls.csv"),  stringsAsFactors = FALSE)
surv <- read.csv(file.path(VP, "03_editing_survival/editing_survival.csv"),   stringsAsFactors = FALSE)

## One survival value per target. 04 pools repeat plates at the count level (CYR1, which
## has no Sanger data anyway), so this is a straight subset rather than an average over
## rows: averaging two ratios is not the pooled ratio, and taking min(ci_lo)/max(ci_hi)
## across plates widened the bar to the union of two intervals instead of narrowing it.
if (anyDuplicated(surv$label))
  stop("[08] editing_survival.csv has repeat rows for a guide; 04 should have pooled them")
surv_1 <- surv[, c("label", "survival", "ci_lo", "ci_hi", "fdr_quasi", "call_quasi",
                   "n_cultures")]

## fraction of scored colonies that are wild type = the escaper fraction
esc <- do.call(rbind, lapply(split(col, col$label), function(d)
  data.frame(label = d$label[1], pct_wt = round(100 * mean(d$call == "WILDTYPE"), 1),
             row.names = NULL)))

m <- merge(gen, surv_1, by = "label", all.x = TRUE)
m <- merge(m, esc, by = "label", all.x = TRUE)

## Order matters. Reduced survival is itself evidence the guide acted on the
## population, so it outranks the absence of editing in the survivors: those
## survivors are escapers, not proof of an inactive guide.
m$interpretation <- with(m, ifelse(
  pct_edited >= EDIT_HI,   "edit tolerated",
  ifelse(survival < SURV_LOW, "edit counterselected",
  ifelse(guide_active,        "editing inefficient",
                              "guide inactive"))))
m <- m[order(m$survival), ]
write.csv(m, file.path(RES_DIR, "sanger_vs_survival.csv"), row.names = FALSE)

## ---- tests ------------------------------------------------------------------
ok <- !is.na(m$survival) & !is.na(m$pct_edited) & m$n_colonies >= 4
ct_edit <- cor.test(m$survival[ok], m$pct_edited[ok], method = "spearman", exact = FALSE)
ct_wt   <- cor.test(m$survival[ok], m$pct_wt[ok],     method = "spearman", exact = FALSE)
ct_scr  <- cor.test(m$pct_per_gen[ok], m$survival[ok], method = "spearman", exact = FALSE)

stats <- data.frame(
  comparison = c("survival vs % colonies edited", "survival vs % colonies wild type",
                 "screen effect (%/gen) vs survival"),
  n_targets = sum(ok),
  rho = round(c(ct_edit$estimate, ct_wt$estimate, ct_scr$estimate), 3),
  p   = signif(c(ct_edit$p.value, ct_wt$p.value, ct_scr$p.value), 3))
write.csv(stats, file.path(RES_DIR, "correlations.csv"), row.names = FALSE)

## ---- console ----------------------------------------------------------------
cat("\n========== SANGER x SURVIVAL ==========\n")
print(m[, c("label","aa_change","pct_per_gen","survival","n_colonies","n_edited",
            "pct_edited","pct_wt","n_bystander_window","guide_active","interpretation")],
      row.names = FALSE)
cat("\n--- correlations ---\n"); print(stats, row.names = FALSE)
cat("\n--- interpretation counts ---\n"); print(table(m$interpretation))
cat("\nwritten to", RES_DIR, "\n")
