#!/usr/bin/env Rscript
## ms_final5/freeze/01_session_tables.R
##
## Freezes the session-cache tier: the tables that analysis/00_setup/load_data.R builds
## and caches, which is what all but a handful of the manuscript's scripts actually read.
##
## WHY THIS IS THE BIG ONE. Of the 143 scripts run_all.R runs, 114 read a path outside
## the manuscript tree and 71 of those read data/cache. But that tier is far narrower
## than its size suggests: 91 of the 97 cache readers across the whole tree read ONE
## file, data/cache/cbe_df.qs. Freeze that table and the split is most of the way done.
##
## WHAT CHANGES, AND WHY PRUNING IS SAFE. cbe_df is 338,670 x 296 and 148 MB; 158 of
## those columns are referenced by nothing in the manuscript -- gene_aa_id_no_allele
## (83 MB in memory), repTempRef (59 MB), eUID (34 MB), mnv_id, proveanEffects, CDSID,
## and the whole pdb/pfam/interpro/domain/tfbs annotation block. They are pipeline
## intermediates that were never cut back. The same holds, harder, for
## cbe_full_export$df: 483,785 x 259, of which its seven consumers touch 35 columns.
##
## The keep-lists below were derived by parsing every .R and .Rmd under ms_final4's
## analysis/, figures/, _scaffolds/ and the two Rmds with getParseData() and matching
## SYMBOL and STR_CONST tokens against the column names -- NOT by grep, which counts a
## sprintf template as a path and a word in a comment as a column. They are a deliberate
## over-estimate: a token matching a column name counts whether or not it is really that
## column, because a column kept needlessly costs bytes and a column dropped wrongly
## breaks a script.
##
## ONE FAMILY IS SELECTED BY REGEX AND THE PARSE SCAN CANNOT SEE IT. Six scripts do
## grep("^bystander_.*_count_", names(d), value = TRUE) and rowSums over the result, so
## the 16 typed bystander counts never appear as literals anywhere. They are listed
## explicitly below. Any future column family selected the same way must be added by
## hand or it will vanish from this handoff without an error.
##
## ALIGNMENT FEATURES ARE ATTACHED HERE, NOT ON DEMAND. ms_final4 leaves the four
## ALIGNMENT_FEATURES off cbe_df and has _scaffolds/alignment_features.R join them at
## run time from data/cache/yeast_alignment_features_simpson.qs, falling back to
## devtools::load_all() when the package is not loaded. That fallback is a second route
## into the parent repo hiding inside a scaffold, so the join is done once here and the
## scaffold can be reduced to a column list on the ms_final5 side.
##
## Touches the parent repo. That is what freeze/ is for.
##
## Outputs, all under data/frozen/:
##   cbe_df.qs               138 cols + 4 alignment features   91 readers
##   guide_universe.qs       cbe_full_export$df, 35 cols        7 readers
##   array_manifest.qs       load_array_manifest()              5 readers
##   rguide_df.qs                                               4 readers
##   guide_depletion.qs                                         1 reader
##
## THE GENE-LEVEL TABLES ARE NOT HERE. This script also wrote cbe_gene_stat_joint.qs
## ("11 readers") and cbe_gene_stat.qs ("1 reader"). Both counts came from a name scan
## and both were wrong: every one of those readers first sourced _scaffolds/gene_score.R,
## which assigned over load_frozen.R's delayedAssign promise and so replaced the binding
## BEFORE it was ever forced. Neither file was opened on any run. The gene score the
## manuscript quotes is the _ms3 table; freeze/04 is now its only source, under the name
## cbe_gene_stat_joint.qs.
##
## A reader count from grep cannot see a shadowed promise. Checked 2026-10-22 by sourcing
## both files and reading nrow(): 5,947 -- the _ms3 table -- with no [load_frozen] line
## for the freeze/01 one.
##
## randomer_guide_df.qs IS ALSO GONE, for a duller reason: it had no reader at all. The
## analyses that discuss randomers select them out of guide_universe on
## `chr == "rndmer"` / `CONSEQUENCE == "randomer"`, so the 36-row table was never asked
## for. Do not confuse it with randomer_guides.qs (freeze/06, a character vector), which
## figures/supp/figS_guide_model.R reads by path and which stays.
##
## TREAT THE READER COUNTS ABOVE AS SUSPECT. They were produced by the same name scan
## that got the two gene tables wrong. Verify before relying on one.

suppressPackageStartupMessages({ library(data.table); library(qs2) })

HERE   <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=",
            commandArgs(FALSE), value = TRUE)[1]))))
source(file.path(dirname(sub("^--file=", "", grep("^--file=",
         commandArgs(FALSE), value = TRUE)[1])), "_pipeline_root.R"))
PARENT <- PIPELINE_ROOT
CACHE  <- file.path(PARENT, "data/cache")
OUT    <- file.path(HERE, "data/frozen")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## ── the keep-lists ─────────────────────────────────────────────────────────
## In cbe_df's own column order, which groups keys, annotation, the predictor panel,
## population columns, bystander counts, the two screen refits and the outcome.

KEEP_CBE <- c(
  "gUID", "REF", "refSeq", "geditSeq", "geditSeqFwd", "bases.edited", "guide", "guidePAM",
  "guidePAM12PMcount", "gEdit", "gstrand", "g30", "chr", "pos", "is_targeting_guide",
  "GENEID", "ALIAS", "REFAA", "VARAA", "CONSEQUENCE", "nearest_GENEID",
  "nearest_tss_signed_dist", "nearest_exon_dist", "noncoding_class", "REFAA.delta",
  "VARAA.delta", "PROTEINLOC", "vcf_id", "gene_aa_id", "aa_pos", "aa_change",
  "noncoding_subset", "model_gene_id", "has_tfbs_disruption", "tfbs_score_diff",
  "sift_score", "has_strict_domain_hit", "esm_score_min", "esm1b_mean_llr",
  "esm1b_score_min", "AC", "AN", "MAF", "in_yeast_population_snp", "in_yeast_population",
  "provean_score_min", "blosum_score_min", "wt_aa_freq_narrow", "mut_aa_freq_narrow",
  "aa_entropy_narrow", "gap_aa_freq_narrow", "mut_nt_freq_narrow", "wt_aa_freq_broad",
  "mut_aa_freq_broad", "aa_entropy_broad", "gap_aa_freq_broad", "wt_aa_freq_overall",
  "mut_aa_freq_overall", "aa_entropy_overall", "gap_aa_freq_overall", "foldx_ddg",
  "evo2_delta_score", "rsa", "secondary_structure", "phylop_score", "phastcons_score",
  "costanzo_ypd_fitness", "costanzo_gal_fitness", "costanzo_is_ts_allele",
  "codonfm_delta_score", "n_syn", "n_nonsyn", "orf_classification", "essential",
  "ppi_degree_total", "ppi_in_complex", "ppi_n_complex_partners", "gene_esm1b_median",
  "gene_esm1b_sd", "bystander_missense_count_canonical", "bystander_missense_count_high",
  "bystander_missense_count_other", "bystander_missense_count_outer",
  "bystander_syn_count_canonical", "bystander_syn_count_high", "bystander_syn_count_other",
  "bystander_syn_count_outer", "bystander_stop_count_canonical", "bystander_stop_count_high",
  "bystander_stop_count_other", "bystander_stop_count_outer",
  "bystander_noncoding_count_canonical", "bystander_noncoding_count_high",
  "bystander_noncoding_count_other", "bystander_noncoding_count_outer",
  "gene_gal_2pct_log2_mean_fpkm", "protein_length_codons", "codon_position_rel",
  "log_codon_position", "guide_efficiency_score", "guide_predicted_efficient",
  "guide_is_efficient", "forecast_be_score", "OSpred", "score_rs1", "score_rs3",
  "score_rater", "is_control", "c_count_4_8", "bystander_excess", "c_at_3", "c_at_9",
  "c_at_10", "c_at_11", "c_at_12", "c_at_16", "bystander_tier1_pass", "bystander_tier2_pass",
  "estimate_screen_121725", "std.error_screen_121725", "statistic_screen_121725",
  "nbarcodes_screen_121725", "totalCounts_screen_121725", "dispersion_screen_121725",
  "estimate_screen_042326", "std.error_screen_042326", "statistic_screen_042326",
  "nbarcodes_screen_042326", "estimate", "std.error", "statistic", "p.value", "FDR",
  "bonferroni", "good_guide", "is_rguide", "gene_strand", "is_variant_rep")

KEEP_UNIVERSE <- c(
  "gUID", "bases.edited", "guide", "guidePAM", "gEdit", "gstrand", "chr", "pos",
  "is_targeting_guide", "GENEID", "ALIAS", "CONSEQUENCE", "nearest_GENEID", "PROTEINLOC",
  "vcf_id", "aa_change", "noncoding_subset", "model_gene_id", "sift_score",
  "esm1b_score_min", "MAF", "in_yeast_population", "provean_score_min", "foldx_ddg",
  "evo2_delta_score", "rsa", "phylop_score", "n_syn", "n_nonsyn", "orf_classification",
  "essential", "guide_predicted_efficient", "good_guide", "guide_is_efficient", "is_rguide")

## The four that _scaffolds/alignment_features.R calls ALIGNMENT_FEATURES. The other
## nine columns in the simpson cache are either already on cbe_df under the same name
## (wt/mut/entropy/gap _overall) or unused (codon_entropy_overall, wt/mut_nt_freq,
## gap_codon_freq), so only these four are joined.
ALIGNMENT_FEATURES <- c("aa_simpson_overall", "n_species_overall",
                        "codon_simpson_overall", "n_codon_species_overall")

## ── helpers ────────────────────────────────────────────────────────────────
src <- function(x) file.path(CACHE, x)

## Prune to `keep`, asserting every name is present and every kept column survives the
## subset unchanged. A silently-missing column would be an all-NA predictor downstream,
## which is the failure mode the alignment-feature scaffold already documents.
prune <- function(d, keep, what) {
  d <- as.data.table(d)
  miss <- setdiff(keep, names(d))
  if (length(miss))
    stop(sprintf("[freeze01] %s lacks %d kept column(s): %s", what, length(miss),
                 paste(miss, collapse = ", ")))
  p <- d[, names(d)[names(d) %chin% keep], with = FALSE]
  stopifnot(identical(nrow(p), nrow(d)))
  for (cn in names(p))
    if (!identical(p[[cn]], d[[cn]]))
      stop("[freeze01] ", what, ": column changed under subset: ", cn)
  message(sprintf("[freeze01] %-16s %s rows, %d of %d cols kept",
                  what, format(nrow(p), big.mark = ","), ncol(p), ncol(d)))
  p
}

put <- function(x, name) {
  f <- file.path(OUT, name)
  qs2::qs_save(x, f)
  message(sprintf("[freeze01]   -> %-24s %6.1f MB", name, file.size(f) / 1024^2))
  invisible(f)
}

## ── cbe_df: prune, then attach the alignment features ──────────────────────
message("[freeze01] reading cbe_df ...")
cbe <- as.data.table(qs2::qs_read(src("cbe_df.qs")))
cbe <- prune(cbe, KEEP_CBE, "cbe_df")

message("[freeze01] joining alignment features ...")
af <- qs2::qs_read(src("yeast_alignment_features_simpson.qs"))
af <- as.data.table(af$features)[, c("gUID", ALIGNMENT_FEATURES), with = FALSE]

## COVERAGE IS ASSERTED, NOT MEASURED AND SHRUGGED AT. The loader this replaces
## revalidates its cache against the alignment PROFILE mtime only, never against which
## rows built it, so a caller that passed a subset once left a cache that annotates
## nothing for everyone else -- and the merge then yields all-NA silently. That happened
## on 2026-08-17 and cost a predictor out of a published panel. The cache currently
## carries exactly cbe_df's coding rows, so anything less than complete coverage means
## the pipeline moved and this freeze must not be trusted.
elig <- cbe$CONSEQUENCE %chin% c("nonsynonymous", "synonymous", "stop_gained")
cov  <- mean(cbe$gUID[elig] %chin% af$gUID)
if (cov < 1)
  stop(sprintf(paste0("[freeze01] alignment cache covers %.2f%% of cbe_df's %s coding ",
                      "gUIDs, not 100%%. Rebuild it over the full table before freezing."),
               100 * cov, format(sum(elig), big.mark = ",")))

## An update-join rather than merge(): merge(sort = FALSE) happens to preserve cbe_df's
## row order here but does not promise to, and a silent reordering of the manuscript's
## primary table is not something to leave to luck. This assigns into the existing rows,
## so the order cannot change and the row count cannot grow.
n0 <- nrow(cbe)
cbe[af, on = "gUID", (ALIGNMENT_FEATURES) := mget(paste0("i.", ALIGNMENT_FEATURES))]
stopifnot(nrow(cbe) == n0, !anyDuplicated(af$gUID))
message(sprintf("[freeze01] %s of %s coding rows annotated (%.1f%%)",
                format(sum(!is.na(cbe[[ALIGNMENT_FEATURES[1]]])), big.mark = ","),
                format(sum(elig), big.mark = ","),
                100 * mean(!is.na(cbe[[ALIGNMENT_FEATURES[1]]][elig]))))
put(cbe, "cbe_df.qs")
rm(cbe, af); invisible(gc())

## ── the design universe ────────────────────────────────────────────────────
## cbe_full_export$df is every guide the library carries, measured or not; cbe_df is the
## measured subset. Its other list elements (variant_lookups, conflict_raw, long_tables)
## are read by nothing in the manuscript and are not carried.
message("[freeze01] reading cbe_full_export ...")
uni <- qs2::qs_read(src("cbe_full_export.qs"))$df
uni <- prune(uni, KEEP_UNIVERSE, "guide_universe")
put(uni, "guide_universe.qs")
rm(uni); invisible(gc())

## ── the small session tables, carried whole ────────────────────────────────
## Each is already small enough that a keep-list would cost more in maintenance than it
## saves in bytes.
for (nm in c("rguide_df", "guide_depletion")) {
  x <- as.data.table(qs2::qs_read(src(paste0(nm, ".qs"))))
  message(sprintf("[freeze01] %-16s %s rows x %d cols", nm,
                  format(nrow(x), big.mark = ","), ncol(x)))
  put(x, paste0(nm, ".qs"))
  rm(x)
}

## ── the array manifest ─────────────────────────────────────────────────────
## The one session object with no standalone cache file: load_data.R builds it by
## calling load_array_manifest(), which reads data/arrays/ and the Twist order. Rebuilt
## here through the package rather than copied out of the 809 MB session_data.qs, so the
## frozen copy comes from the same code path the pipeline uses.
message("[freeze01] building the array manifest ...")
owd <- setwd(PARENT); on.exit(setwd(owd), add = TRUE)
suppressPackageStartupMessages(devtools::load_all(PARENT, quiet = TRUE))
manifest <- load_array_manifest()
setwd(owd)
message(sprintf("[freeze01] manifest: %s twist oligos, %s targeting, %s rguides",
                format(nrow(manifest$twist_order), big.mark = ","),
                format(length(manifest$targeting_guides), big.mark = ","),
                format(length(manifest$rguides), big.mark = ",")))
put(manifest, "array_manifest.qs")

tot <- sum(file.size(list.files(OUT, full.names = TRUE)))
message(sprintf("\n[freeze01] data/frozen is now %.1f MB over %d files",
                tot / 1024^2, length(list.files(OUT))))
