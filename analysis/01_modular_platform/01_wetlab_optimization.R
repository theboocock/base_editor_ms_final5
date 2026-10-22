## Manuscript Section: "A modular high-throughput base editing platform for yeast"
##
## Reports effect sizes + Fisher exact tests for two wetlab optimization
## experiments cited in the body Results:
##   1. Pol III vs Pol III-tRNA hybrid promoter (87.9% vs 79.2% red; OR=1.90, P=0.097)
##   2. Centromeric vs high-copy origin           (83.8% vs 79.7% red; OR=1.32, P=0.125)
##
## Inputs: data/external/wetlab/optimization_{tRNA,tests_origin}.csv (vendored counts)
## Outputs: results/01_modular_platform/01_wetlab_optimization/wetlab_tests.csv
source("load_frozen.R")

OUT <- ms_results("01_modular_platform", "01_wetlab_optimization")

tRNA   <- read.csv(ms_external("wetlab", "optimization_tRNA.csv"), check.names = FALSE)
origin <- read.csv(ms_external("wetlab", "optimization_tests_origin.csv"), check.names = FALSE)
stopifnot(nrow(tRNA) == 2, nrow(origin) == 2)

run_fisher <- function(tab, frac, group_lab) {
  ft <- fisher.test(tab)
  ## OR convention: ratio of 2nd row vs 1st (matches manuscript phrasing)
  or <- 1 / unname(ft$estimate)
  ## Counts and exact binomial intervals travel with the percentages: the figure
  ## draws the intervals and the caption states n, so neither has to hardcode them.
  ci <- function(i) 100 * binom.test(tab[i, 1], sum(tab[i, ]))$conf.int
  list(
    comparison = group_lab,
    red_pct_b  = 100 * frac[2],
    red_pct_a  = 100 * frac[1],
    red_a      = tab[1, 1], n_a = sum(tab[1, ]),
    red_b      = tab[2, 1], n_b = sum(tab[2, ]),
    lo_a       = ci(1)[1], hi_a = ci(1)[2],
    lo_b       = ci(2)[1], hi_b = ci(2)[2],
    or         = or,
    p          = ft$p.value
  )
}

tRNA_tab  <- as.matrix(tRNA[, c("red", "white")]); rownames(tRNA_tab) <- tRNA$construct
tRNA_frac <- tRNA$red / (tRNA$red + tRNA$white)
tRNA_res  <- run_fisher(tRNA_tab, tRNA_frac,
                        sprintf("%s vs %s (tRNA promoter)",
                                tRNA$construct[2], tRNA$construct[1]))

orig_tab  <- as.matrix(origin[, c("gal_red", "gal_white")]); rownames(orig_tab) <- origin$condition
orig_frac <- origin$gal_red / (origin$gal_red + origin$gal_white)
orig_res  <- run_fisher(orig_tab, orig_frac,
                        sprintf("%s vs %s (origin)",
                                origin$condition[2], origin$condition[1]))

for (res in list(tRNA_res, orig_res)) {
  cat("\n", res$comparison, "\n", sep = "")
  cat(sprintf("  red colonies: %.1f%% vs %.1f%%\n", res$red_pct_b, res$red_pct_a))
  cat(sprintf("  OR: %.3f   Fisher P: %.4g\n", res$or, res$p))
}

out_tbl <- data.table::rbindlist(list(tRNA_res, orig_res))
data.table::fwrite(out_tbl, file.path(OUT, "wetlab_tests.csv"))
cat(sprintf("\nsaved: %s/wetlab_tests.csv\n", OUT))
