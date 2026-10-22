## Manuscript Section: "Genome-wide base editor screen design"
##
## Multi-edit guide breakdown for the targeting design:
##   229,637 single-C / 105,556 two-edit / 21,979 three-edit / 1,764 four-edit.
##
## Inputs: guide_universe, manifest (load_frozen.R)
## Outputs: results/02_screen_design/02_multi_edit_breakdown/
##            multi_edit_breakdown.csv
source("load_frozen.R")


OUT <- ms_results("02_screen_design", "02_multi_edit_breakdown")

## guide_universe IS the unwrapped table. ms_final4 held it inside a list as
## cbe_full_export$df and reached it through get_full_export_df(); freeze/01 stores
## the frame itself, so the accessor has nothing left to do.
full_df <- data.table::copy(guide_universe)
if (!"is_targeting_guide" %in% names(full_df))
  full_df$is_targeting_guide <- full_df$guide %in% manifest$targeting_guides

design <- dplyr::distinct(
  dplyr::filter(full_df, is_targeting_guide %in% TRUE),
  guide, .keep_all = TRUE)
## Exclude randomer controls (random-sequence guides), matching the
## targeting-library definition in 01_library_composition.R.
design <- dplyr::filter(design, !(chr %in% "rndmer") & !(CONSEQUENCE %in% "randomer"))

n_total      <- nrow(design)
n_single     <- sum(design$bases.edited == 1, na.rm = TRUE)
n_two        <- sum(design$bases.edited == 2, na.rm = TRUE)
n_three      <- sum(design$bases.edited == 3, na.rm = TRUE)
n_four       <- sum(design$bases.edited == 4, na.rm = TRUE)
n_multi      <- sum(design$bases.edited >= 2, na.rm = TRUE)

cat("=== edit multiplicity ===\n")
cat(sprintf("Single-edit guides: %s  (%.1f%%)\n",
            format(n_single, big.mark = ","), 100 * n_single / n_total))
cat(sprintf("Multi-edit guides:  %s  (%.1f%%)\n",
            format(n_multi, big.mark = ","), 100 * n_multi / n_total))
cat(sprintf("  Two edits:   %s\n", format(n_two, big.mark = ",")))
cat(sprintf("  Three edits: %s\n", format(n_three, big.mark = ",")))
cat(sprintf("  Four edits:  %s\n", format(n_four, big.mark = ",")))

## Multiplicity of the ANALYSIS set, after collapsing to one representative guide
## per variant. The design counts above are over every designed targeting guide;
## the guide-level-features section quotes the collapsed set, because that is the
## row set the downstream analyses run on. The two differ: the representative rule
## breaks ties toward the guide with the fewest edited bases, so collapsing
## preferentially discards multi-edit guides.
scored       <- data.table::as.data.table(cbe_df)[is_variant_rep %in% TRUE &
                                                  !is.na(estimate) & !is.na(FDR)]
n_scored     <- nrow(scored)
n_scored_multi <- sum(scored$bases.edited >= 2, na.rm = TRUE)
cat(sprintf("\nCollapsed analysis set: %s of %s variants multi-edit (%.1f%%)\n",
            format(n_scored_multi, big.mark = ","), format(n_scored, big.mark = ","),
            100 * n_scored_multi / n_scored))

out_tbl <- tibble::tibble(
  edit_multiplicity = c("single (1)", "two (2)", "three (3)", "four (4)",
                        "multi (>=2 total)", "design_total",
                        "scored_multi (>=2)", "scored_total"),
  count             = c(n_single, n_two, n_three, n_four, n_multi, n_total,
                        n_scored_multi, n_scored))
data.table::fwrite(out_tbl, file.path(OUT, "multi_edit_breakdown.csv"))
cat(sprintf("\nsaved: %s/multi_edit_breakdown.csv\n", OUT))

## Per-class edit multiplicity, using the same consequence-class mapping as
## 01_library_composition.R (randomers already excluded above).
design <- dplyr::mutate(design,
  consequence_class = dplyr::case_when(
    chr == "rndmer"                                 ~ "randomer",
    CONSEQUENCE == "stop_gained"                    ~ "PTC",
    CONSEQUENCE == "nonsynonymous"                  ~ "nonsynonymous",
    CONSEQUENCE == "synonymous"                     ~ "synonymous",
    CONSEQUENCE %in% c("non-coding", "noncoding")   ~ "noncoding",
    CONSEQUENCE == "randomer"                       ~ "randomer",
    TRUE                                            ~ as.character(CONSEQUENCE)))
by_class <- data.table::as.data.table(design)[
  !consequence_class %in% "randomer" & bases.edited %in% 1:4,
  .(count = .N), by = .(consequence_class, bases.edited)][order(consequence_class, bases.edited)]
data.table::fwrite(by_class, file.path(OUT, "multi_edit_by_class.csv"))
cat(sprintf("saved: %s/multi_edit_by_class.csv\n", OUT))
