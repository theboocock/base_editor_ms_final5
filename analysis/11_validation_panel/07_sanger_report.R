## 07_sanger_report.R
## Colony-level genotype calls and summary from 05_sanger_genotyping.R.
## Handles colonies sequenced more than once by keeping the better trace, and
## separates true bystander editing from fixed strain differences to S288C.
source("load_frozen.R")

RES_DIR  <- ms_results("11_validation_panel", "05_sanger_genotyping")

## Minimum trace quality to call a genotype. Low-quality traces systematically
## under-call editing: the YRB1 colonies read at Phred 30 gave 2/8 edited, and
## the same colonies re-read at Phred 53 gave 5/8. Anything near Phred 30 cannot
## support a "wild type" call.
MIN_MEAN_Q    <- 40

EDITED_MIN    <- 0.75   # >= this at every intended position -> clean edit
WT_MAX        <- 0.25   # <  this at every intended position -> wild type
BYSTANDER_MIN <- 0.25   # a non-intended C counts as edited above this
## Bystanders are only counted inside the target site (protospacer + PAM).
## The +/-30 profile is still written out; beyond the site the elevated
## positions are scattered trace artefacts averaging 0.15-0.25, not editing.
BYSTANDER_RANGE <- 1:23
FIXED_MIN     <- 0.90   # near-complete at a position ...
FIXED_FRAC    <- 0.90   # ... in >= this share of a target's colonies -> strain variant

pos   <- read.csv(file.path(RES_DIR, "per_position.csv"), stringsAsFactors = FALSE)
qc    <- read.csv(file.path(RES_DIR, "qc_reads.csv"),     stringsAsFactors = FALSE)
panel <- read.csv(file.path(ms_results("11_validation_panel", "01_guide_estimates"),
                            "validation_guide_estimates.csv"),
                  stringsAsFactors = FALSE)

pos$read_id <- paste(pos$run, pos$sample, sep = ":")
qc$read_id  <- paste(qc$run,  qc$sample,  sep = ":")

## ---- corrected conversion metric --------------------------------------------
## The original edit_frac was T/(C+T), which is blind to any non-T outcome: a
## position that lost its C without gaining a T scored as fully edited. Score
## against all four channels instead, and separate the two things that can look
## like that.
##
## A C-GONE-BUT-NOT-T POSITION IS SPLIT IN TWO, 2026-10-09. It used to be one
## category, `unresolved`, on the reasoning that Sanger peak heights cannot
## separate a real transversion from a neighbouring peak bleeding into the
## sampled position on an uneven trace. That is the right caution for an uneven
## trace and the wrong call for a clean one: every colony it actually caught in
## this panel carries ONE non-C base at 0.86-0.96 of the signal as a single
## peak, which is not an ambiguity, it is an edit to the wrong base. Filing
## those as "not callable" put 13 of 120 colonies outside the editing count and
## reported detection as 65% when it is 76%.
##
##   transversion  the C is gone, T did not rise, and ONE other base holds the
##                 position -> a resolved edit, to a base other than T
##   unresolved    the C is gone, T did not rise, and nothing dominates -> the
##                 original ambiguity, still not callable
##
## The dominance cut is EDITED_MIN, deliberately: a non-T outcome has to clear
## the same bar a C>T outcome clears before it counts as a conversion.
UNRESOLVED_CONV <- 0.50   # reference base this far gone ...
UNRESOLVED_CT   <- 0.25   # ... while C>T stayed below this
.tot <- rowSums(pos[, c("frac_A","frac_C","frac_G","frac_T")], na.rm = TRUE)
pos$conv_any   <- ifelse(pos$ref_base == "C" & .tot > 0, 1 - pos$frac_C / .tot, NA_real_)
pos$conv_CT    <- ifelse(pos$ref_base == "C" & .tot > 0, pos$frac_T  / .tot, NA_real_)
## the largest non-reference, non-T channel at the position, on the same scale
.alt <- pmax(pos$frac_A, pos$frac_G) / ifelse(.tot > 0, .tot, NA_real_)
.cgone <- !is.na(pos$conv_any) & pos$conv_any >= UNRESOLVED_CONV &
          pos$conv_CT < UNRESOLVED_CT
pos$transversion <- .cgone & !is.na(.alt) & .alt >= EDITED_MIN
pos$alt_base     <- ifelse(pos$transversion,
                           ifelse(pos$frac_G >= pos$frac_A, "G", "A"), NA_character_)
pos$alt_frac     <- ifelse(pos$transversion, round(.alt, 3), NA_real_)
pos$unresolved   <- .cgone & !pos$transversion
pos$edit_frac  <- pos$conv_CT          # everything downstream uses the corrected value

## ---- fixed differences from the S288C reference ----------------------------
## A position that is near-completely "edited" in essentially every colony of a
## target is a background polymorphism, not editing by this guide.
## An intended position that is edited in every colony is a working guide, not a
## strain variant, so intended positions are excluded before the test. Targets
## with too few colonies cannot support the test at all.
FIXED_MIN_N <- 4
cand  <- pos[!pos$intended & pos$region != "protospacer", ]
fixed <- do.call(rbind, lapply(split(cand, list(cand$label, cand$proto_pos), drop = TRUE), function(d) {
  if (all(is.na(d$edit_frac))) return(NULL)
  data.frame(label = d$label[1], proto_pos = d$proto_pos[1],
             frac_colonies_high = mean(d$edit_frac >= FIXED_MIN, na.rm = TRUE),
             n = sum(!is.na(d$edit_frac)), stringsAsFactors = FALSE)
}))
fixed <- fixed[!is.na(fixed$frac_colonies_high) &
               fixed$frac_colonies_high >= FIXED_FRAC &
               fixed$n >= FIXED_MIN_N, ]
pos$is_fixed_variant <- paste(pos$label, pos$proto_pos) %in% paste(fixed$label, fixed$proto_pos)
write.csv(fixed, file.path(RES_DIR, "fixed_strain_variants.csv"), row.names = FALSE)

## ---- per-read call ---------------------------------------------------------
per_read <- do.call(rbind, lapply(split(pos, pos$read_id), function(d) {
  int <- d[d$intended, ]
  ef  <- int$edit_frac[!is.na(int$edit_frac)]
  by  <- d[!d$intended & d$ref_base == "C" & !d$is_fixed_variant &
             !d$unresolved & d$proto_pos %in% BYSTANDER_RANGE, ]

  ## TRANSVERSION sits ABOVE the C>T ladder and below genuine ambiguity. It has to
  ## be above, because a transversion position carries edit_frac ~ 0.02 (there is no
  ## T there) and would otherwise fall through to WILDTYPE and be counted as an
  ## unedited colony -- which is how these colonies were being lost twice over, once
  ## to UNRESOLVED and once to the ladder beneath it. It is an edit, so it counts as
  ## editing detected; it is not the programmed haplotype, so it is never EDITED,
  ## and `complete` downstream still means "carries the variant the screen assigned".
  call <- if (any(int$unresolved, na.rm = TRUE))   "UNRESOLVED"
          else if (!length(ef))                    "NOT_SCORED"
          else if (any(int$transversion, na.rm = TRUE)) "TRANSVERSION"
          else if (all(ef >= EDITED_MIN)) "EDITED"
          else if (all(ef <  WT_MAX))     "WILDTYPE"
          else if (any(ef >= EDITED_MIN)) "PARTIAL_MULTI"
          else                            "MIXED"

  data.frame(read_id = d$read_id[1], colony_id = d$colony_id[1], run = d$run[1],
             sample = d$sample[1], well = d$well[1], label = d$label[1],
             is_repeat = d$is_repeat[1],
             n_intended = nrow(int), n_intended_scored = length(ef),
             n_unresolved = sum(int$unresolved, na.rm = TRUE),
             n_transversion = sum(int$transversion, na.rm = TRUE),
             transversion_to = paste(sort(unique(na.omit(int$alt_base))), collapse = "/"),
             edit_frac_min  = if (length(ef)) round(min(ef), 3)  else NA,
             edit_frac_mean = if (length(ef)) round(mean(ef), 3) else NA,
             call = call,
             bystander_window = sum(by$edit_frac[by$in_window] >= BYSTANDER_MIN, na.rm = TRUE),
             bystander_proto  = sum(by$edit_frac[!by$in_window & by$region == "protospacer"] >= BYSTANDER_MIN, na.rm = TRUE),
             bystander_pam    = sum(by$edit_frac[by$region == "PAM"] >= BYSTANDER_MIN, na.rm = TRUE),
             bystander_max    = round(suppressWarnings(max(by$edit_frac, na.rm = TRUE)), 3),
             row.names = NULL)
}))
per_read$bystander_max[!is.finite(per_read$bystander_max)] <- NA
per_read <- merge(per_read, qc[, c("read_id","mean_Q","q20_bases","pct_N","read_is_revcomp","proto_covered")],
                  by = "read_id", all.x = TRUE)

## quality gate
per_read$low_quality <- !is.na(per_read$mean_Q) & per_read$mean_Q < MIN_MEAN_Q
lowq <- per_read[per_read$low_quality, c("read_id","label","run","well","mean_Q","call")]
write.csv(lowq, file.path(RES_DIR, "excluded_low_quality.csv"), row.names = FALSE)
cat("reads below Phred", MIN_MEAN_Q, ":", nrow(lowq),
    "(", paste(sort(unique(lowq$label)), collapse = ", "), ")\n")
per_read_all <- per_read
per_read     <- per_read[!per_read$low_quality, ]

## ---- one row per colony: keep the better trace ------------------------------
per_read <- per_read[order(per_read$colony_id, -per_read$proto_covered, -per_read$mean_Q), ]
per_colony <- per_read[!duplicated(per_read$colony_id), ]
per_colony <- merge(per_colony, panel[, c("label","aa_change","category","pct_per_gen","vcf_id")],
                    by = "label", all.x = TRUE)
per_colony <- per_colony[order(per_colony$label, per_colony$well), ]

## ---- concordance for colonies read twice ------------------------------------
dup <- names(which(table(per_read$colony_id) > 1))
concord <- if (length(dup)) do.call(rbind, lapply(dup, function(cid) {
  d <- per_read[per_read$colony_id == cid, ]
  d <- d[order(-d$mean_Q), ]
  data.frame(colony_id = cid, label = d$label[1],
             run_kept = d$run[1], Q_kept = d$mean_Q[1], frac_kept = d$edit_frac_mean[1], call_kept = d$call[1],
             run_other = d$run[2], Q_other = d$mean_Q[2], frac_other = d$edit_frac_mean[2], call_other = d$call[2],
             delta = round(d$edit_frac_mean[1] - d$edit_frac_mean[2], 3),
             agree = d$call[1] == d$call[2], row.names = NULL)
})) else NULL
if (!is.null(concord)) write.csv(concord, file.path(RES_DIR, "repeat_concordance.csv"), row.names = FALSE)

## ---- per-target summary -----------------------------------------------------
by_target <- do.call(rbind, lapply(split(per_colony, per_colony$label), function(d) {
  n <- nrow(d)
  data.frame(label = d$label[1], aa_change = d$aa_change[1], category = d$category[1],
             pct_per_gen = d$pct_per_gen[1], n_colonies = n,
             n_edited = sum(d$call == "EDITED"), n_partial = sum(d$call == "PARTIAL_MULTI"),
             n_mixed = sum(d$call == "MIXED"), n_wt = sum(d$call == "WILDTYPE"),
             n_unresolved = sum(d$call == "UNRESOLVED"),
             pct_edited = round(100 * sum(d$call == "EDITED") / n, 1),
             median_edit_frac = round(median(d$edit_frac_mean, na.rm = TRUE), 3),
             n_bystander_window = sum(d$bystander_window > 0),
             n_bystander_proto  = sum(d$bystander_proto  > 0),
             n_bystander_pam    = sum(d$bystander_pam    > 0),
             n_any_bystander    = sum(d$bystander_window + d$bystander_proto + d$bystander_pam > 0),
             guide_active = any(d$call %in% c("EDITED","PARTIAL_MULTI","MIXED")) |
                            any(d$bystander_window + d$bystander_proto + d$bystander_pam > 0),
             row.names = NULL)
}))
by_target <- by_target[order(-by_target$pct_edited), ]

write.csv(per_read_all, file.path(RES_DIR, "per_read_calls.csv"), row.names = FALSE)
write.csv(per_colony, file.path(RES_DIR, "per_colony_calls.csv"), row.names = FALSE)
write.csv(by_target,  file.path(RES_DIR, "summary_by_target.csv"), row.names = FALSE)

## ---- console report ---------------------------------------------------------
cat("\n================ SANGER GENOTYPING REPORT ================\n")
cat("traces read        :", nrow(qc), "\n")
cat("reads scored       :", nrow(per_read_all), "\n")
cat("reads passing Q gate:", nrow(per_read), "\n")
cat("colonies (deduped) :", nrow(per_colony), "\n")
cat("fixed strain variants flagged:", nrow(fixed), "\n\n")
cat("--- genotype calls ---\n"); print(table(per_colony$call))
if (!is.null(concord)) { cat("\n--- colonies read twice ---\n"); print(concord, row.names = FALSE) }
cat("\n--- by target ---\n"); print(by_target, row.names = FALSE)
cat("\nwritten to", RES_DIR, "\n")
