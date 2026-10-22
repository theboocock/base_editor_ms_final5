## Does a colony carry the variant the screen ASSIGNED it? Sanger genotyping.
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
## WHAT WAS CUT, 2026-10-22. This script also broke completeness down by n_intended
## (1/2/3 programmed cytosines), with a Cochran-Armitage trend and a Fisher 1-vs-3
## contrast -- 17 of the 24 rows it used to emit. Nothing read any of them: not the
## prose, not a figure, not the supplementary workbook. The analysis carried the reason
## in its own caveat, which said n_intended == 3 is TWO guides and 15 colonies, so it
## shows a mechanism and must never be quoted as a rate. It is in git if the supplement
## ever wants it back; it is not computed here.
##
## Input:  results/11_validation_panel/05_sanger_genotyping/per_colony_calls.csv
## Output: results/11_validation_panel/10_edit_completeness/
##           numbers.csv            metric/value, read by the manuscript
##           call_distribution.csv  the five calls over all colonies, for figS_validation
source("load_frozen.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)
OUT <- ms_results("11_validation_panel", "10_edit_completeness")

f <- file.path(ms_results("11_validation_panel", "05_sanger_genotyping"),
               "per_colony_calls.csv")
if (!file.exists(f)) stop("[10] run 05_sanger_genotyping.R first: ", f)
d <- fread(f)

EDITING <- c("EDITED", "PARTIAL_MULTI", "MIXED", "TRANSVERSION")  # any conversion at target
d[, any_edit  := call %chin% EDITING]
d[, complete  := call == "EDITED"]

## ---- 1. the call distribution, and the two different percentages -----------------
cd <- d[, .(n = .N), by = call][order(-n)][, pct := round(100 * n / sum(n), 1)][]
fwrite(cd, file.path(OUT, "call_distribution.csv"))

n_tot <- nrow(d); n_any <- sum(d$any_edit); n_cmp <- sum(d$complete)

num <- data.table(
  metric = c("n_colonies", "n_any_edit", "pct_any_edit", "n_complete",
             "n_partial", "n_mixed", "n_transversion"),
  value  = c(n_tot, n_any, round(100 * n_any / n_tot, 1), n_cmp,
             sum(d$call == "PARTIAL_MULTI"), sum(d$call == "MIXED"),
             sum(d$call == "TRANSVERSION")))
fwrite(num, file.path(OUT, "numbers.csv"))

cat("\n=== call distribution over", n_tot, "genotyped colonies ===\n"); print(cd, class = FALSE)
cat(sprintf("\n  any editing detected : %d/%d (%.0f%%)\n", n_any, n_tot, 100 * n_any / n_tot))
cat(sprintf("  complete assigned haplotype: %d/%d (%.0f%%)\n", n_cmp, n_tot, 100 * n_cmp / n_tot))
cat(sprintf("saved %s\n", OUT))
