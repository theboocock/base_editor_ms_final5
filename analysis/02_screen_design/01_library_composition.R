## Manuscript Section: "Genome-wide base editor screen design"
##
## Reports library composition for the targeting design:
##   total guides + per-class counts (PTC / nonsynonymous / synonymous /
##   noncoding / randomer-control) + the 993 non-targeting rguide controls.
##
## Inputs: guide_universe, manifest (load_frozen.R)
## Outputs: results/02_screen_design/01_library_composition/
##            library_composition.csv
source("load_frozen.R")


OUT <- ms_results("02_screen_design", "01_library_composition")

## guide_universe IS the unwrapped table. ms_final4 held it inside a list as
## cbe_full_export$df and reached it through get_full_export_df(); freeze/01 stores
## the data frame itself, so both the wrapper and the accessor are gone.
full_df <- data.table::copy(guide_universe)
if (!"is_targeting_guide" %in% names(full_df))
  full_df$is_targeting_guide <- full_df$guide %in% manifest$targeting_guides

design <- dplyr::filter(full_df, is_targeting_guide %in% TRUE)
design <- dplyr::distinct(design, guide, .keep_all = TRUE)
## NOTE: current cbe_full_export.qs cache has randomers tagged with
## CONSEQUENCE = NA + chr = "rndmer". R/full_cbe_export_table.R was patched
## (append_randomer_rows now sets CONSEQUENCE = "randomer") so on the
## next clear_cache(full_export = TRUE) + reload, the chr-based clause
## below becomes redundant — but it stays here as a safety net.
design <- dplyr::mutate(design,
  consequence_class = dplyr::case_when(
    chr == "rndmer"                                 ~ "randomer",
    CONSEQUENCE == "stop_gained"                    ~ "PTC",
    CONSEQUENCE == "nonsynonymous"                  ~ "nonsynonymous",
    CONSEQUENCE == "synonymous"                     ~ "synonymous",
    CONSEQUENCE %in% c("non-coding", "noncoding")   ~ "noncoding",
    CONSEQUENCE == "randomer"                       ~ "randomer",
    TRUE                                            ~ as.character(CONSEQUENCE)))

count_class <- function(cls) sum(design$consequence_class %in% cls, na.rm = TRUE)
n_randomer   <- count_class("randomer")

## Randomer (random-sequence) guides are controls, not designed variant guides;
## exclude them from the targeting-library counts entirely.
design <- dplyr::filter(design, !consequence_class %in% "randomer")

n_targeting <- nrow(design)
n_rguides   <- length(unique(manifest$rguides))
n_total     <- n_targeting + n_rguides

n_ptc        <- count_class("PTC")
n_nonsyn     <- count_class("nonsynonymous")
n_syn        <- count_class("synonymous")
n_noncoding  <- count_class("noncoding")

n_ptc_essential <- sum(design$consequence_class == "PTC" &
                       design$essential %in% TRUE, na.rm = TRUE)

cat("=== library composition ===\n")
cat(sprintf("Targeting guides in design: %s\n", format(n_targeting, big.mark = ",")))
cat(sprintf("Non-targeting rguide controls: %s\n", format(n_rguides, big.mark = ",")))
cat(sprintf("Total library size: %s\n", format(n_total, big.mark = ",")))
cat("\nGuide classes in targeting design:\n")
cat(sprintf("  PTCs: %s\n", format(n_ptc, big.mark = ",")))
cat(sprintf("  Nonsynonymous: %s\n", format(n_nonsyn, big.mark = ",")))
cat(sprintf("  Synonymous: %s\n", format(n_syn, big.mark = ",")))
cat(sprintf("  Noncoding: %s\n", format(n_noncoding, big.mark = ",")))
cat(sprintf("  Randomer-targeting controls: %s\n", format(n_randomer, big.mark = ",")))
cat(sprintf("\nPTC guides targeting essential genes: %s\n",
            format(n_ptc_essential, big.mark = ",")))

out_tbl <- tibble::tibble(
  metric = c("targeting_guides","rguide_controls","library_total",
             "PTC","nonsynonymous","synonymous","noncoding",
             "randomer_controls","PTC_essential"),
  count  = c(n_targeting, n_rguides, n_total,
             n_ptc, n_nonsyn, n_syn, n_noncoding, n_randomer, n_ptc_essential))
data.table::fwrite(out_tbl, file.path(OUT, "library_composition.csv"))
cat(sprintf("\nsaved: %s/library_composition.csv\n", OUT))

