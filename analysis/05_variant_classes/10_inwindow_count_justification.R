## Why the in-window edit count is a covariate, stated on the measured callset.
##
## Sibling of 08_bystander_position_justification.R, which does the same job for the
## OFF-window burden. That one has to argue for a constructed binning; this one does not,
## because the in-window count is simply how many changes the guide installed alongside
## the intended one. What it has to show is that the count is associated with depletion,
## since a covariate that made no difference would not need controlling.
##
## The association is reported MARGINALLY, per class, and deliberately not conditioned on
## predicted activity. Conditioning answers a different question (is the count adding
## anything on top of activity, to which the answer is mostly no, and for premature stops
## the sign reverses as competing cytosines dilute the focal lethal edit). That is a fact
## about how two covariates relate to each other, not about whether the count is a
## confound of the reported rates, which is what the note needs.
##
## Output: results/05_variant_classes/10_inwindow_count_justification/
##           rate_by_count.csv  depletion rate per class x in-window edit count
##           per_class_or.csv   marginal OR per additional in-window edit
##           numbers.csv        metric/value, for the note

source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)

OUT     <- ms_results("05_variant_classes", "10_inwindow_count_justification")
CLASSES <- c("stop_gained", "nonsynonymous", "noncoding", "synonymous")

d <- copy(cbe_df)[is_variant_rep == TRUE]
d <- d[!is.na(estimate) & !is.na(FDR) & !is.na(bases.edited) &
       CONSEQUENCE %chin% CLASSES]
d[, dep := as.integer(FDR < 0.05 & estimate < 0)]
d[, be  := as.numeric(bases.edited)]

## ── depletion rate by in-window edit count ───────────────────────────────────
## Counts above 4 are pooled: they are rare enough that a per-level rate is noise, and
## the claim is the trend across the levels that carry the data.
d[, be_bin := factor(pmin(be, 4L), levels = 1:4, labels = c("1", "2", "3", "4+"))]
rate <- d[, .(n = .N, n_dep = sum(dep), pct_dep = round(100 * mean(dep), 2)),
          by = .(CONSEQUENCE, be_bin)][order(CONSEQUENCE, be_bin)]
fwrite(rate, file.path(OUT, "rate_by_count.csv"))

## ── marginal OR per additional in-window edit ────────────────────────────────
ors <- rbindlist(lapply(CLASSES, function(cl) {
  s  <- d[CONSEQUENCE == cl]
  co <- summary(glm(dep ~ be, s, family = binomial()))$coef["be", ]
  data.table(class = cl, n = nrow(s),
             OR = exp(co[1]),
             OR_lo = exp(co[1] - 1.96 * co[2]), OR_hi = exp(co[1] + 1.96 * co[2]),
             p = co[4])
}))
fwrite(ors, file.path(OUT, "per_class_or.csv"))

## ── numbers for the note ─────────────────────────────────────────────────────
## The note quotes the span of the trend for the two classes with the most data, and the
## range of odds ratios across all four, so a reader sees both the rates and the slope.
g <- function(cl, b, col) rate[CONSEQUENCE == cl & be_bin == b][[col]]
nums <- rbindlist(list(
  data.table(metric = "or_min",  value = sprintf("%.2f", min(ors$OR))),
  data.table(metric = "or_max",  value = sprintf("%.2f", max(ors$OR))),
  data.table(metric = "p_worst", value = format(max(ors$p), scientific = TRUE)),
  data.table(metric = "ptc_pct_1",   value = sprintf("%.1f", g("stop_gained", "1", "pct_dep"))),
  data.table(metric = "ptc_pct_3",   value = sprintf("%.1f", g("stop_gained", "3", "pct_dep"))),
  data.table(metric = "miss_pct_1",  value = sprintf("%.1f", g("nonsynonymous", "1", "pct_dep"))),
  data.table(metric = "miss_pct_3",  value = sprintf("%.1f", g("nonsynonymous", "3", "pct_dep"))),
  data.table(metric = "nc_pct_1",    value = sprintf("%.1f", g("noncoding", "1", "pct_dep"))),
  data.table(metric = "nc_pct_3",    value = sprintf("%.1f", g("noncoding", "3", "pct_dep")))))
fwrite(nums, file.path(OUT, "numbers.csv"))

cat("\n=== depletion rate by in-window edit count ===\n"); print(rate, class = FALSE)
cat("\n=== marginal OR per additional in-window edit ===\n")
print(ors[, .(class, n, OR = round(OR, 3),
              CI = sprintf("%.2f-%.2f", OR_lo, OR_hi), p = signif(p, 2))], class = FALSE)
cat(sprintf("\nsaved to %s/\n", OUT))
