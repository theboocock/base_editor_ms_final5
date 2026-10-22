## Validation-panel guides: measured effects for the guides picked for individual
## reconstruction / follow-up.
##
## The panel is a hand-picked list of spacers, so it is keyed on the SPACER SEQUENCE
## (`guide`), not on gUID: the same spacer appears once per library position and the
## experimenter knows the sequence they ordered, not our internal ID.
##
## One row per (guide, variant): a guide with several editable cytosines in its window
## can install more than one variant, and the panel needs to show every consequence a
## guide produces rather than a single summary row. `is_variant_rep` is NOT applied --
## that flag keeps the best guide per VARIANT, which would drop a named panel guide
## whenever another guide measured the same variant better. The named guide is the
## experimental unit here.
##
## Outcome columns are the one callset (FDR < 0.05 & sign(estimate)); `estimate` is the
## per-hour ln growth-rate difference, converted to %/generation via pct_per_gen().
##
## Output: results/11_validation_panel/validation_guide_estimates.csv
source("load_frozen.R")
source("_scaffolds/units.R")
suppressPackageStartupMessages({ library(data.table) })
OUT <- ms_results("11_validation_panel", "01_guide_estimates")

## The panel is HAND-CURATED (label, JB_DNA stock number, category, panel_order) and
## lives in validation_panel.tsv beside this script. Only the curated columns are kept
## there: gene, consequence, amino-acid change, effect, FDR and vcf_id are all
## re-derived from cbe_df below, so a pasted copy of the table can never go stale
## against the callset. Edit the TSV to add or relabel a guide.
PANEL <- data.table::fread("analysis/11_validation_panel/validation_panel.tsv",
                           sep = "\t", header = TRUE, colClasses = "character")
PANEL[, panel_order := as.integer(panel_order)]
PANEL[, JB_DNA := ifelse(trimws(JB_DNA) == "", NA_character_, trimws(JB_DNA))]
setorder(PANEL, panel_order)

d <- data.table::copy(cbe_df)

## Fail loudly on a spacer that is not in the library: a silent right-join would drop
## the row and the panel would look complete while missing a guide.
absent <- PANEL[!guide %chin% d$guide]
if (nrow(absent))
  stop("[01] spacer(s) not found in cbe_df: ",
       paste(sprintf("%s (%s)", absent$label, absent$guide), collapse = ", "))

KEEP <- c("panel_order", "label", "JB_DNA", "category", "guide", "guidePAM", "gstrand",
          "gUID", "model_gene_id", "CONSEQUENCE", "vcf_id", "REFAA", "VARAA",
          "PROTEINLOC", "essential", "estimate", "FDR", "bases.edited",
          "refSeq", "geditSeq", "good_guide", "guide_efficiency_score",
          "phylop_score", "esm1b_score_min", "is_variant_rep")

res <- merge(PANEL, d[guide %chin% PANEL$guide], by = "guide", all.x = TRUE)
res <- res[, intersect(KEEP, names(res)), with = FALSE]

## Flatten every list column (vcf_id and the AA fields can each hold several entries
## when a guide edits more than one base) so the CSV is readable and fwrite accepts it.
## NULL entries must become NA rather than "": a guide with no protein consequence has
## no amino-acid change, which is different from an empty string.
.flat <- function(v) vapply(v, function(x) {
  x <- unlist(x); if (!length(x)) NA_character_ else paste(as.character(x), collapse = ";")
}, character(1))
for (cc in names(res)[vapply(res, is.list, logical(1))])
  data.table::set(res, j = cc, value = .flat(res[[cc]]))

res[, pct_per_gen := round(pct_per_gen(estimate), 2)]
res[, depleted := !is.na(FDR) & FDR < 0.05 & estimate < 0]
res[, enriched := !is.na(FDR) & FDR < 0.05 & estimate > 0]
res[, aa_change := ifelse(!is.na(REFAA) & !is.na(PROTEINLOC),
                          sprintf("%s%s%s", REFAA, PROTEINLOC, VARAA), NA_character_)]
setorder(res, panel_order, -bases.edited, FDR)
fwrite(res, file.path(OUT, "validation_guide_estimates.csv"))

cat("\n=== validation panel: measured effects per guide x variant ===\n")
print(res[, .(panel_order, label, JB_DNA, category, CONSEQUENCE,
              gene = model_gene_id, aa_change,
              pct_per_gen, FDR = signif(FDR, 2), bases.edited,
              sig = ifelse(depleted, "depleted", ifelse(enriched, "enriched", "")))],
      class = FALSE, nrows = 200)

cat(sprintf("\nrows: %d over %d guides\nsaved:\n  %s/validation_guide_estimates.csv\n",
            nrow(res), uniqueN(res$guide), OUT))
