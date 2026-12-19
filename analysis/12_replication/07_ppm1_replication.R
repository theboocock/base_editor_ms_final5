## PPM1 G77K and UNG1 M13I across every arrayed run that measured them.
##
## 04_arrayed_validation.R imports aug24 alone, where PPM1 is +17.2% but n.s. (FDR 0.20,
## 3 wells, CI -17 to +52) and UNG1 is +3.8%, n.s. (FDR 0.49). Two later plates repeated
## both edits with 10 wells each: be_validation_sep30 and be_validation_oct02. The prose
## quoted the aug24 point estimates as confirmed, which its own screen_vs_plate.csv
## contradicts; this script replaces them with the estimate over all three runs.
##
## Pooling is only valid because the controls match, the same condition 08_arrayed_
## validation_pooled.R documents. aug24 is against GG203-1 and sep30/oct02 against BE3;
## both are editor-only backgrounds (editor present, no installed variant), so each run's
## effect is already edit vs no-edit on the same background. Do not add a run whose
## comparator is the editor-free parent (3323) without renormalising first -- it would
## carry the editor's own growth cost.
##
## Reported run is sep30 ALONE, set 2026-10-05. Pooling was abandoned because the runs do
## not measure one quantity: PPM1 reads +6.6 %/gen on sep30 and +14.2 on oct02, a
## two-fold gap on non-overlapping intervals. A meta-analysis of a drifting quantity
## returns a number that belongs to no experiment, and the random-effects interval only
## widens it rather than resolving which value is right.
##
## The heterogeneity statistics written to pooled.csv (i2, p_heterogeneity)
## are computed over all four runs and so still include oct03, which is a bad run. Read
## them as a record of why pooling was dropped, not as evidence about the other three.
##
## sep30 is the run that is quotable on its own terms: 10 wells against 10 controls, a
## single genotyped isolate, against an editor-only background. aug24 is 3 wells, not
## significant, with a CI from -17 to +52, and its wells are transformed pools rather than
## an isolate.
##
## oct03 IS A BAD RUN (user, 2026-10-08) and is excluded on those grounds, not for the
## drift. Do not reinstate it on the argument that it is individually significant -- it
## is, at +26.0 %/gen, and that is exactly the number not to trust. It stays fitted into
## per_run.csv only so the exclusion is visible rather than silent.
##
## oct02 is left out for the drift, not for its statistics: it is individually
## significant.
##
## The other runs are still fitted and written to per_run.csv so the spread stays on the
## record. Change REPORT_RUN to pool again, and put back the DL random-effects block.
##
## The two units differ and that is part of the spread: aug24 wells are transformed pools
## averaging many edited lineages, sep30/oct02 wells are replicates of one picked isolate.
##
## Output: results/12_replication/07_ppm1_replication/
##           per_run.csv   one row per run per gene; figS_plate_reader takes sep30
##           pooled.csv    the DL meta-analysis, kept as the record of WHY one run is
##                         reported (I2 95.5%, p_het 2e-14) -- not quoted anywhere
source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)

OUT <- ms_results("12_replication", "07_ppm1_replication")
PD  <- Sys.getenv("PLATE_DIR",
  file.path(.MS5_ROOT, "data", "external", "plate_reader"))

## run -> (results folder, how the edit is labelled in that run's contrasts)
RUNS <- data.table(
  run   = c("aug24", "sep30", "oct02", "oct03"),
  dir   = c("be_validation_aug24", "be_validation_sep30_by_genotype",
            "be_validation_oct02_by_genotype", "be_validation_oct03_by_genotype"),
  PPM1  = c("PPM1", "PPM1 G77K", "PPM1 G77K", "PPM1 G77K"),
  UNG1  = c("UNG1", "UNG1 M13I", "UNG1 M13I", "UNG1 M13I"))
## the single run the manuscript quotes; the rest are fitted for per_run.csv only
REPORT_RUN <- "sep30"

per_run <- rbindlist(lapply(seq_len(nrow(RUNS)), function(i) {
  r <- RUNS[i]
  f <- file.path(PD, "results", r$dir, "stats_contrasts.csv")
  if (!file.exists(f)) stop("missing plate results: ", f)
  s <- fread(f)[metric == "growth_vs_control_pct"]
  s[, key := sub(" -.*", "", contrast)]
  rbindlist(lapply(c("PPM1", "UNG1"), function(g) {
    row <- s[key == r[[g]]]
    if (!nrow(row)) return(NULL)
    data.table(gene = g, run = r$run, est = row$estimate, se = row$se,
               lower_cl = row$lower_cl, upper_cl = row$upper_cl,
               p_adj = row$p_adj, n_wells = row$n1, n_control = row$n2)
  }))
}))

## DerSimonian-Laird, with the fixed-effect estimate alongside it.
meta <- function(est, se) {
  w <- 1 / se^2
  fe <- sum(w * est) / sum(w); fe_se <- sqrt(1 / sum(w))
  k <- length(est); Q <- sum(w * (est - fe)^2)
  tau2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (se^2 + tau2)
  re <- sum(wr * est) / sum(wr); re_se <- sqrt(1 / sum(wr))
  data.table(k = k,
             est = re, se = re_se, lower_cl = re - 1.96 * re_se, upper_cl = re + 1.96 * re_se,
             p = 2 * pnorm(-abs(re / re_se)),
             fe_est = fe, fe_lower_cl = fe - 1.96 * fe_se, fe_upper_cl = fe + 1.96 * fe_se,
             tau2 = tau2, Q = Q, i2 = 100 * max(0, (Q - (k - 1)) / Q),
             p_heterogeneity = pchisq(Q, k - 1, lower.tail = FALSE),
             model = "random (DerSimonian-Laird)")
}
## kept so per_run.csv and pooled.csv still record the spread, and so the heterogeneity
## that motivated reporting one run stays computable
pooled <- per_run[, meta(est, se), by = gene]

## the reported numbers come from REPORT_RUN alone
rep <- per_run[run == REPORT_RUN]
stopifnot(nrow(rep[gene == "PPM1"]) == 1, nrow(rep[gene == "UNG1"]) == 1)
g <- function(gn, col) rep[gene == gn][[col]][1]

fwrite(per_run, file.path(OUT, "per_run.csv"))
fwrite(pooled,  file.path(OUT, "pooled.csv"))
## numbers.csv IS GONE. It existed only in the shape .repnum() expects, to feed the
## manuscript's .ppmv block -- and that block was a dead read: the sentence quoting PPM1
## went in the ms_final4 Methods reorganisation and the helpers were left behind. Removed
## 2026-10-21 on James's call ("the sentence is gone"). Everything it flattened is still
## here: the reported run in per_run.csv, which figS_plate_reader reads, and the
## heterogeneity that justifies reporting one run in pooled.csv.

cat("\n================ per run ================\n"); print(per_run, class = FALSE)
cat("\n================ pooled ================\n"); print(pooled, class = FALSE)
cat(sprintf("\nsaved to %s\n", OUT))
