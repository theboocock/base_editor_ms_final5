## Does a colony carry the variant the screen ASSIGNED it? Sanger, by edit burden.
##
## The screen defines a guide's programmed variant as the haplotype produced when every
## cytosine in the 4-8 window converts, and records how many that is as bases.edited.
## Script 06 genotyped 106 colonies from 14 of those guides, so for this panel we can
## ask the question the screen cannot: when a guide is edited, does it produce the FULL
## assigned haplotype, and does that depend on how many bases the haplotype needs?
##
## THE CALLS (from 06) distinguish three outcomes that the headline "% edited" merges:
##   EDITED         every intended base converted -> the colony carries the assigned variant
##   PARTIAL_MULTI  some intended bases converted, at least one not -> carries a DIFFERENT
##                  variant from the assigned one; only possible when n_intended > 1
##   MIXED          the colony is not clonal; the edit is present in a fraction of reads
##   WILDTYPE       edit fraction at background
##   UNRESOLVED     not callable
##
## THE DENOMINATOR MATTERS. "Editing was detected in 40%" counts EDITED alone; editing is
## also plainly present in PARTIAL_MULTI and MIXED, so detection is 65% and COMPLETION is
## 40%. The two are different quantities and the manuscript reports both.
##
## THE TEST conditions on a colony showing any editing and asks whether it is complete, so
## it is not confounded by guides that simply failed: a guide that never fires contributes
## no colonies to either arm. Cochran-Armitage for trend across n_intended = 1, 2, 3.
##
## CAVEAT, stated in the output because it bounds the claim: n_intended == 3 is only TWO
## guides (SCR_2 and PPM1, 15 colonies). The trend demonstrates the mechanism on this
## panel; it does not estimate a genome-wide rate, and must not be quoted as one.
##
## Input:  results/11_validation_panel/05_sanger_genotyping/per_colony_calls.csv
## Output: results/11_validation_panel/10_edit_completeness_by_burden/
##           numbers.csv            metric/value, read by the manuscript
##           completeness_by_burden.csv   one row per n_intended
##           call_distribution.csv        the five calls over all colonies
source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)
OUT <- ms_results("11_validation_panel", "10_edit_completeness_by_burden")

f <- file.path(ms_results("11_validation_panel", "05_sanger_genotyping"),
               "per_colony_calls.csv")
if (!file.exists(f)) stop("[15] run 05_sanger_genotyping.R first: ", f)
d <- fread(f)

EDITING <- c("EDITED", "PARTIAL_MULTI", "MIXED", "TRANSVERSION")  # any conversion at target
d[, any_edit  := call %chin% EDITING]
d[, complete  := call == "EDITED"]

## ---- 1. the call distribution, and the two different percentages -----------------
cd <- d[, .(n = .N), by = call][order(-n)][, pct := round(100 * n / sum(n), 1)][]
fwrite(cd, file.path(OUT, "call_distribution.csv"))

n_tot <- nrow(d); n_any <- sum(d$any_edit); n_cmp <- sum(d$complete)

## ---- 2. completeness against the number of intended edits ------------------------
## Both denominators are emitted: over all colonies (which mixes in guides that never
## fired) and over edited colonies only (which is the conditional question).
cb <- d[, .(n_colonies   = .N,
            n_any_edit   = sum(any_edit),
            n_complete   = sum(complete),
            n_partial    = sum(call == "PARTIAL_MULTI"),
            n_mixed      = sum(call == "MIXED"),
            pct_complete_of_all     = round(100 * mean(complete), 1),
            pct_complete_of_edited  = round(100 * sum(complete) / max(sum(any_edit), 1), 1),
            ## the weakest of a colony's intended positions: this is what collapses
            median_min_edit_frac    = round(median(edit_frac_min[call %chin%
                                              c("EDITED", "PARTIAL_MULTI")]), 3),
            n_guides = uniqueN(label)),
        by = n_intended][order(n_intended)]
fwrite(cb, file.path(OUT, "completeness_by_burden.csv"))

## ---- 3. trend test, conditional on the colony showing any editing ----------------
e  <- d[any_edit == TRUE]
ct <- table(factor(e$n_intended), factor(e$complete, levels = c(FALSE, TRUE)))
ca <- suppressWarnings(prop.trend.test(ct[, "TRUE"], rowSums(ct),
                                       score = as.numeric(rownames(ct))))
## Fisher on the extreme contrast (1 vs 3 intended), which is what the prose names
ft <- fisher.test(ct[c("1", "3"), ])

num <- data.table(
  metric = c("n_colonies", "n_any_edit", "pct_any_edit", "n_complete", "pct_complete",
             "n_partial", "n_mixed", "n_transversion",
             "pct_complete_of_edited_1", "pct_complete_of_edited_2", "pct_complete_of_edited_3",
             "n_edited_1", "n_edited_2", "n_edited_3",
             "n_complete_1", "n_complete_2", "n_complete_3",
             "min_frac_1", "min_frac_3",
             "trend_chisq", "trend_p", "fisher_1v3_or", "fisher_1v3_p",
             "n_guides_3base"),
  value  = c(n_tot, n_any, round(100 * n_any / n_tot, 1), n_cmp, round(100 * n_cmp / n_tot, 1),
             sum(d$call == "PARTIAL_MULTI"), sum(d$call == "MIXED"),
             sum(d$call == "TRANSVERSION"),
             cb[n_intended == 1, pct_complete_of_edited],
             cb[n_intended == 2, pct_complete_of_edited],
             cb[n_intended == 3, pct_complete_of_edited],
             cb[n_intended == 1, n_any_edit], cb[n_intended == 2, n_any_edit],
             cb[n_intended == 3, n_any_edit],
             cb[n_intended == 1, n_complete], cb[n_intended == 2, n_complete],
             cb[n_intended == 3, n_complete],
             cb[n_intended == 1, median_min_edit_frac],
             cb[n_intended == 3, median_min_edit_frac],
             unname(ca$statistic), ca$p.value,
             unname(ft$estimate), ft$p.value,
             cb[n_intended == 3, n_guides]))
fwrite(num, file.path(OUT, "numbers.csv"))

cat("\n=== call distribution over", n_tot, "genotyped colonies ===\n"); print(cd, class = FALSE)
cat(sprintf("\n  any editing detected : %d/%d (%.0f%%)\n", n_any, n_tot, 100 * n_any / n_tot))
cat(sprintf("  complete assigned haplotype: %d/%d (%.0f%%)\n", n_cmp, n_tot, 100 * n_cmp / n_tot))
cat("\n=== completeness by number of intended edits ===\n"); print(cb, class = FALSE)
cat(sprintf("\nCochran-Armitage trend (complete | any editing): chi2 = %.2f, P = %.3g\n",
            ca$statistic, ca$p.value))
cat(sprintf("1 vs 3 intended edits: OR = %.1f, Fisher P = %.3g\n", ft$estimate, ft$p.value))
cat(sprintf("\nCAVEAT: n_intended == 3 is %d guide(s), %d colonies. Mechanism, not rate.\n",
            cb[n_intended == 3, n_guides], cb[n_intended == 3, n_colonies]))
cat(sprintf("saved %s\n", OUT))
