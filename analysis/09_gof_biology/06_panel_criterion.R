## Genes whose protein-altering variants disagree in direction.
##
## A gene qualifies on at least three significant protein-altering variants with at
## least one in each direction. Stops and missense count equally on both sides; the
## three-variant floor keeps out genes resting on a single call each way.
##
## This replaces the hardcoded gene list in 19_ste_validation_panel.R and the UP_loose /
## DOWN sets in 15_go_enrichment.R, so the set the manuscript reports is a stated filter
## rather than a choice.
##
## Outputs: results/09_gof_biology/06_panel_criterion/
##   panel_gene_candidates.csv     one row per gene, with the counts behind it
##   panel_variant_candidates.csv  the significant variants in those genes
source("load_frozen.R")

source("_scaffolds/units.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)
OUT <- ms_results("09_gof_biology", "06_panel_criterion")

g1 <- function(x) { x <- unlist(x); if (!length(x)) NA else x[1] }

d <- data.table::copy(cbe_df)
d <- d[is_variant_rep == TRUE & !is.na(estimate) & !is.na(FDR) & !is.na(model_gene_id) &
       CONSEQUENCE %chin% c("nonsynonymous", "stop_gained")]
d[, aa  := vapply(PROTEINLOC, function(x) suppressWarnings(as.integer(g1(x))), integer(1))]
d[, pct := pct_per_gen(estimate)]
d[, dir := fcase(FDR < 0.05 & estimate > 0, "enr",
                 FDR < 0.05 & estimate < 0, "dep", default = "ns")]
d[, stop := CONSEQUENCE == "stop_gained"]

gen <- d[, .(alias = ALIAS[1], n_tested = .N,
             n_enr = sum(dir == "enr"), n_dep = sum(dir == "dep"),
             enr_stop = sum(dir == "enr" &  stop), dep_stop = sum(dir == "dep" &  stop),
             enr_miss = sum(dir == "enr" & !stop), dep_miss = sum(dir == "dep" & !stop)),
         by = model_gene_id]
gen[, n_sig := n_enr + n_dep]
hit <- gen[n_sig >= 3L & n_enr >= 1L & n_dep >= 1L]
setorder(hit, -n_enr, -n_sig)
fwrite(hit, file.path(OUT, "panel_gene_candidates.csv"))

## the alleles themselves: a panel cannot be picked from gene counts alone. bases.edited
## and esm1b are the two columns that decide whether an allele is worth a reagent.
vars <- d[model_gene_id %chin% hit$model_gene_id & dir != "ns",
          .(alias = ALIAS, model_gene_id, aa, CONSEQUENCE, dir,
            pct_per_gen = round(pct, 2), FDR = signif(FDR, 3),
            bases.edited, esm1b = round(esm1b_mean_llr, 2))]
setorder(vars, alias, aa)
fwrite(vars, file.path(OUT, "panel_variant_candidates.csv"))

cat(sprintf("\n>=3 significant protein-altering variants, >=1 each direction: %d of %d genes\n\n",
            nrow(hit), nrow(gen)))
print(head(hit[, .(alias, n_tested, n_sig, n_enr, n_dep)], 20), class = FALSE)
STE <- c("STE5", "STE7", "STE11")
cat("\n=== pheromone-cascade members and their alleles ===\n")
print(hit[alias %chin% STE, .(alias, n_tested, n_sig, n_enr, n_dep)], class = FALSE)
print(vars[alias %chin% STE], class = FALSE)
cat("\nsaved", OUT, "\n")
