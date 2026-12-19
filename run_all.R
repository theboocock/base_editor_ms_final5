#!/usr/bin/env Rscript
## ms_final5/run_all.R -- build every result, every figure, then the manuscript.
##
## Run from the ms_final5 root:
##     Rscript run_all.R                 analysis + figures + knit
##     Rscript run_all.R --no-knit       stop before the render
##     Rscript run_all.R --figures-only  skip analysis, rebuild figures and knit
##     Rscript run_all.R --only PAT      only scripts whose path matches regex PAT
##     Rscript run_all.R --skip PAT      everything EXCEPT scripts matching regex PAT
##
## --skip KEEPS THE EXISTING OUTPUT of what it skips, it does not stand in for it. The
## manuscript still reads those tables, so skipping a script whose results/ directory is
## empty produces a document with holes rather than a shorter run. On a cleared tree,
## restore the skipped script's directory first. 03_shen_median_adjusted is the reason
## this exists: 1797s of the tree's runtime is four quantile regressions with a 200-
## replicate cluster bootstrap each, it is deterministic (byte-identical across runs),
## and nothing about it changes when an unrelated script is edited.
##
## What is different from ms_final4's run_all.R
##
## It builds the FIGURES. ms_final4's ran the supplementary-figure scripts but never the
## main assemblers, so figure1-5.png were only ever made by hand and a clean rebuild
## left them stale. Both stages are here.
##
## There is no load_data.R. Each script sources load_frozen.R, which binds the frozen
## tables as promises -- nothing is read until a script touches it, and sourcing it
## repeatedly in one session is free. Scripts run in SEPARATE processes anyway, so a
## failure cannot leave a half-mutated table behind for the next one.
##
## It lists only what the manuscript uses. 180 analysis scripts in ms_final4; 65 here.
## The rest produced results nothing cites -- see _manifest/sweep_verified.md.

args        <- commandArgs(trailingOnly = TRUE)
do_knit     <- !("--no-knit" %in% args)
figs_only   <- "--figures-only" %in% args
only_pat    <- { i <- which(args == "--only"); if (length(i)) args[i + 1] else NULL }
skip_pat    <- { i <- which(args == "--skip"); if (length(i)) args[i + 1] else NULL }

stopifnot("run from the ms_final5 root" = file.exists("load_frozen.R"))

## ---- dependency gate ------------------------------------------------------------
## Every package, checked before any work, because the worst failure this tree has had
## was a package that was merely absent. hexbin is not named anywhere in the source:
## geom_hex() loads it at DRAW time and ggplot2 downgrades the failure to a warning, so
## figure1 saved with panel B blank and the build reported success. Only a byte-compare
## against ms_final4 caught it. A package reached through a ggplot geom or stat cannot
## be found by reading the code, so the list is maintained by hand in requirements.txt
## and read from there -- one place, and it is the place a new user installs from.
.deps <- local({
  f <- "requirements.txt"
  if (!file.exists(f)) stop("[run_all] missing requirements.txt", call. = FALSE)
  l <- readLines(f, warn = FALSE)
  l <- l[!grepl("^\\s*(#|$)", l)]
  sub("\\s.*$", "", trimws(l))
})
.absent <- .deps[!vapply(.deps, requireNamespace, logical(1), quietly = TRUE)]
if (length(.absent))
  stop("[run_all] ", length(.absent), " required package(s) not installed:\n  ",
       paste(.absent, collapse = ", "),
       "\n\nInstall them before running. A missing package does not always fail loudly:\n",
       "hexbin in particular renders an EMPTY panel and lets the build report success.",
       call. = FALSE)
message(sprintf("[run_all] %d required packages present", length(.deps)))

## A listed script that is not there is an error, not a note. This used to print
## "SKIP (not ported)" and carry on, which made sense while the tree was being ported
## and is a trap now that it is finished. Three entries here named files that do not
## exist: two deleted scripts, and 03_gene_reproducibility_numbers.R, which was simply
## this list not being updated when 03_gene_reproducibility.R was renumbered. That
## third one is live -- the manuscript reads its table and figS_gene_level_repro draws
## it -- so every clean run skipped it in silence, and the manuscript read sits inside
## a tryCatch that swallowed the consequence. Stopping here is what turns that pair of
## silences into one loud failure.
run <- function(path, label) {
  if (!file.exists(path))
    stop(sprintf("[%s] listed but missing: %s\n  Fix the path in ANALYSIS, or remove the entry.",
                 label, path), call. = FALSE)
  if (!is.null(only_pat) && !grepl(only_pat, path)) return(invisible(NULL))
  if (!is.null(skip_pat) && grepl(skip_pat, path)) {
    message(sprintf("  skipped (--skip) %s", path)); return(invisible(NULL)) }
  t0 <- Sys.time()
  st <- system2("Rscript", c("--vanilla", shQuote(path)), stdout = "", stderr = "")
  dt <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  if (st != 0L) stop(sprintf("[%s] FAILED: %s", label, path), call. = FALSE)
  message(sprintf("  ok %4ds  %s", dt, path))
  invisible(st)
}

## The two Python steps. Neither is optional and neither is R, so they get their own
## runner rather than being bolted onto run(). PY is resolved once: the interpreter that
## can import their dependencies is a property of the machine, not of this tree.
PY <- Sys.getenv("MS5_PYTHON", unset = "")
if (!nzchar(PY)) PY <- Sys.which("python3")
run_py <- function(path, label, needs) {
  if (!file.exists(path))
    stop(sprintf("[%s] listed but missing: %s", label, path), call. = FALSE)   # see run()
  if (!is.null(only_pat) && !grepl(only_pat, path)) return(invisible(NULL))
  if (!is.null(skip_pat) && grepl(skip_pat, path)) {
    message(sprintf("  skipped (--skip) %s", path)); return(invisible(NULL)) }
  if (!nzchar(PY)) stop("[", label, "] no python3 found; set MS5_PYTHON", call. = FALSE)
  chk <- system2(PY, c("-c", shQuote(paste0("import ", needs))), stdout = NULL, stderr = NULL)
  if (chk != 0L)
    stop(sprintf("[%s] %s cannot import %s.\n  Install it there, or point MS5_PYTHON at an interpreter that has it.",
                 label, PY, needs), call. = FALSE)
  t0 <- Sys.time()
  st <- system2(PY, shQuote(path), stdout = "", stderr = "")
  dt <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  if (st != 0L) stop(sprintf("[%s] FAILED: %s", label, path), call. = FALSE)
  message(sprintf("  ok %4ds  %s", dt, path))
  invisible(st)
}

## PyMOL is its own case: the renderer runs INSIDE pymol, not inside python, so it
## cannot go through run_py(). MS5_PYMOL names the launcher; the default assumes the
## conda env the script's header documents.
run_pymol <- function(path, label) {
  if (!file.exists(path))
    stop(sprintf("[%s] listed but missing: %s", label, path), call. = FALSE)   # see run()
  if (!is.null(only_pat) && !grepl(only_pat, path)) return(invisible(NULL))
  if (!is.null(skip_pat) && grepl(skip_pat, path)) {
    message(sprintf("  skipped (--skip) %s", path)); return(invisible(NULL)) }
  launcher <- Sys.getenv("MS5_PYMOL", unset = "conda run -n pymol pymol")
  parts <- strsplit(launcher, " +")[[1]]
  t0 <- Sys.time()
  ## PyMOL returns 0 after an uncaught traceback, so the exit code cannot be trusted.
  ## On 2026-10-21 the render died at `from PIL import Image` -- 360 lines in, after two
  ## of its four outputs were already on disk -- and pymol still exited 0. run_all
  ## printed "ok 4s" and carried on; the failure surfaced three figures later, as
  ## figS_scr1_conservation stopping on a PNG that was never written. Capturing the
  ## output and failing on a Traceback moves the error back to where it happened.
  out <- system2(parts[1], c(parts[-1], "-cq", shQuote(path)), stdout = TRUE, stderr = TRUE)
  st  <- attr(out, "status"); st <- if (is.null(st)) 0L else st
  writeLines(out)
  if (any(grepl("Traceback (most recent call last)", out, fixed = TRUE))) st <- 1L
  dt <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  if (st != 0L)
    stop(sprintf("[%s] FAILED: %s\n  Needs PyMOL (conda env `pymol`, pymol-open-source 3.1.0).\n  Override the launcher with MS5_PYMOL.",
                 label, path), call. = FALSE)
  message(sprintf("  ok %4ds  %s", dt, path))
  invisible(st)
}

## -- 1. analysis ------------------------------------------------------------
ANALYSIS <- c(
  "analysis/01_modular_platform/01_wetlab_optimization.R",
  "analysis/02_screen_design/01_library_composition.R",
  ## Five scripts were on disk and not in this list until 2026-10-21, every one of them
  ## live: 08_noncoding/02_noncoding_rates_and_loci feeds fig2A (a MAIN figure panel)
  ## and three analysis scripts, 09_gof_biology/06_panel_criterion feeds manuscript.Rmd,
  ## 11_validation_panel/03_editing_survival feeds two scripts that ARE listed. The tree
  ## as listed could not build itself. They were invisible because the order check only
  ## validated the scripts IN the list and never asked what was on disk but absent --
  ## the same blind spot that let abstract_numbers.R sit at the root unlisted.
  "analysis/02_screen_design/02_multi_edit_breakdown.R",
  "analysis/02_screen_design/03_gedit_reproducibility.R",
  "analysis/02_screen_design/04_cbe_targetable_saturation.R",
  "analysis/02_screen_design/05_gene_coverage_by_orf_class.R",
  "analysis/02_screen_design/06_guide_array_table.R",
  "analysis/03_yeast_grna_model/01_recovery_and_depletion.R",
  "analysis/03_yeast_grna_model/02_efficiency_model_auprc.R",
  "analysis/03_yeast_grna_model/03_top_features.R",
  "analysis/04_fitness_genomewide/01_overall_sig_counts.R",
  "analysis/04_fitness_genomewide/02_offtarget_confound.R",
  "analysis/05_variant_classes/01_class_severity_stats.R",
  ## ROOT SCRIPT. abstract_numbers.R is not under analysis/, so every sweep that walked
  ## analysis/ missed it -- including this list, until 2026-10-21. It writes
  ## results/abstract_numbers/per_class_rates.csv, which
  ## 06_gene_level/01_ptc_essential_validation.R reads with a bare fread(), so a clean
  ## run died at script 20 of 61 on a missing file.
  ##
  ## It goes here and not earlier: it reads 02_screen_design/01_library_composition's
  ## table AND, since 2026-10-21, the non-targeting control row from
  ## 05_variant_classes/01_class_severity_stats. It is not a leaf, and placing it at
  ## the top of the list would have recreated the same bug one script earlier.
  "abstract_numbers.R",
  "analysis/05_variant_classes/02_class_effect_distribution.R",
  "analysis/05_variant_classes/03_shen_median_adjusted.R",
  "analysis/05_variant_classes/04_count_power_simulation.R",
  "analysis/05_variant_classes/05_syn_vs_missense.R",
  "analysis/05_variant_classes/06_syn_nonsyn_robustness.R",
  "analysis/05_variant_classes/07_activity_burden_decomposition.R",
  "analysis/05_variant_classes/08_bystander_position_justification.R",
  "analysis/05_variant_classes/10_inwindow_count_justification.R",
  "analysis/06_gene_level/01_ptc_essential_validation.R",
  "analysis/06_gene_level/03_gene_reproducibility.R",
  "analysis/06_gene_level/02_gene_score.R",
  "analysis/06_gene_level/05_gsea.R",
  "analysis/06_gene_level/04_gene_score_numbers.R",
  "analysis/07_coding_biology/01_ptc_position_dependence.R",
  "analysis/07_coding_biology/02_missense_logistic_enrichment.R",
  "analysis/07_coding_biology/03_independence_vs_esm1b.R",
  "analysis/07_coding_biology/04_predictor_auroc.R",
  "analysis/08_noncoding/01_noncoding_class_rates.R",
  ## MOVED UP FROM 10_natural_variants, 2026-10-21. 08_noncoding/03 below reads this
  ## script's RNA-locus table, so a clean run needs it first. It is a leaf producer --
  ## it reads no other section's results -- so running it early costs nothing.
  "analysis/10_natural_variants/03_noncoding_gene_scores.R",
  "analysis/08_noncoding/02_noncoding_rates_and_loci.R",
  "analysis/08_noncoding/07_srp54_interface.R",
  "analysis/08_noncoding/03_subclass_rate_adjustment.R",
  ## Out of numeric order on purpose. 05_variant_classes/09 reads
  ## 07_coding_biology/04_predictor_auroc, 07_coding_biology/02_missense_logistic_enrichment
  ## so it cannot run in its own section's slot (08_noncoding/04_predictor_by_class
  ## was its third input until that script was retired on 2026-10-22).
  ## It sat at its numeric position until 2026-10-21 and every run passed, because an
  ## incremental run finds last run's files already there. The first clean run on an
  ## empty results/ failed on it at script 20 of 65 -- which is the whole reason to do
  ## one. Numbering is a reading order; this list is an execution order.
  "analysis/05_variant_classes/09_auroc_vs_logistic_sensitivity.R",
  "analysis/08_noncoding/05_scr1_structure_domains.R",
  "analysis/08_noncoding/06_srpdb_global_alignment.R",
  "analysis/09_gof_biology/01_ung1_variant_numbers.R",
  "analysis/09_gof_biology/06_panel_criterion.R",
  "analysis/09_gof_biology/02_mating_pathway_comprehensive.R",
  "analysis/09_gof_biology/03_stop_enriched_missense_depleted.R",
  "analysis/09_gof_biology/04_protein_domains.R",
  "analysis/09_gof_biology/05_ipl1_stop_codons.R",
  "analysis/09_gof_biology/07_panel_criterion_go.R",
  "analysis/09_gof_biology/08_stop_vs_missense_sign.R",
  "analysis/10_natural_variants/01_purifying_selection.R",
  "analysis/10_natural_variants/02_natural_occurrence_by_effect.R",
  "analysis/11_validation_panel/01_guide_estimates.R",
  "analysis/11_validation_panel/02_primer_design.R",
  "analysis/11_validation_panel/03_editing_survival.R",
  "analysis/11_validation_panel/04_survival_vs_screen.R",
  "analysis/11_validation_panel/05_sanger_genotyping.R",
  "analysis/11_validation_panel/06_panel_identity.R",
  "analysis/11_validation_panel/07_sanger_report.R",
  "analysis/11_validation_panel/08_sanger_vs_survival.R",
  "analysis/11_validation_panel/09_sanger_chromatograms.R",
  "analysis/11_validation_panel/10_edit_completeness.R",
  ## Coupled-CRISPR IPL1 colonies. Independent of 05-10, which genotype the base-edited
  ## panel: different colonies, different question (which repair template, not how much
  ## of the edit took). Placed here because it is the same assay type, not because it
  ## reads anything the scripts above write.
  "analysis/11_validation_panel/11_ipl1_hdr_genotyping.R",
  ## Must follow 05 and 11: it selects the traces those two gave a row to.
  "analysis/11_validation_panel/12_trace_archive.R",
  "analysis/12_replication/01_carbon_source_comparison.R",
  "analysis/12_replication/02_condition_pathway_enrichment.R",
  "analysis/12_replication/03_coupled_crispr.R",
  "analysis/12_replication/04_scr1_validation.R",
  "analysis/12_replication/05_arrayed_validation_pooled.R",
  "analysis/12_replication/06_ung1_editor_cost.R",
  "analysis/12_replication/07_ppm1_replication.R"
)

## -- 2. figures -------------------------------------------------------------
## The supplementary-figure scripts live HERE, beside the main ones -- they draw, so
## they belong in figures/, not under analysis/. Each is named after the artifact it
## writes, so figS_platform.R makes figS_platform.png and there is nothing to look up.
## Dropped on the way: 09_effect_size_by_class and 10_noncoding_predictors, whose keys
## are absent from supp_figs in manuscript.Rmd, so nothing includes them.
SUPP_FIGS <- sort(list.files("figures/supp", pattern = "[.]R$", full.names = TRUE))

## Main figures. In ms_final4 three of these were named for a figure they did not write
## -- figureS_ung1.R made figure3, figure3.R made figure4, figure4.R made figure5 -- so
## the only way to know what a script produced was to read its out=. Renamed here:
##
## The rename reached the filenames and the out= calls but not the headers: until
## 2026-10-22 all three still carried `## Out:` lines, panel-directory comments and
## compose() variable names from before it, and figure5.R introduced itself as "the ONLY
## script that builds Figure 4". Those now agree with out=. A rename is finished only
## when the comments move with it; half of one is worse than none, because the file then
## documents a layout that does not exist.
MAIN_FIGS <- c(
  "figures/main/figure1.R",
  "figures/main/figure2.R",
  "figures/main/figure3.R",   # was figures/figureS_ung1.R
  "figures/main/figure4.R",   # was figures/figure3.R
  "figures/main/figure5.R"    # was figures/figure4.R
)

## -- run --------------------------------------------------------------------
if (!figs_only) {
  message("== analysis ==")
  for (s in ANALYSIS) run(s, "analysis")
}
## The structure render, before the figures: figS_srp54_structure reads its two PNGs.
## It was never in this list, so a clean run produced a figure with no input.
if (!figs_only) {
  message("== structure render ==")
  run_pymol("analysis/08_noncoding/08_render_interface.py", "pymol")
}

message("== supplementary figures ==")
for (s in SUPP_FIGS) run(s, "suppfig")
message("== main figures ==")
for (s in MAIN_FIGS) run(s, "mainfig")

## -- 4. supplementary tables ------------------------------------------------
## AFTER the analysis, because it reads fourteen results tables, and before the knit,
## because manuscript.Rmd and METHODS.Rmd both tell the reader the tables ship as tabs
## of this workbook. It was never wired in here, which is how it came to be the one
## reader-facing deliverable with no producer in the tree.
if (!figs_only) {
  message("== supplementary tables ==")
  run_py("build_supplementary_tables.py", "supptab", "openpyxl")
}

if (do_knit) {
  message("== manuscript ==")
  rmarkdown::render("manuscript.Rmd", quiet = FALSE)
}
message("done.")
