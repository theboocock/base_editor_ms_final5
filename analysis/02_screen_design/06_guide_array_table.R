## Table S5 -- the designed guide array, one row per synthesised oligo.
##
## Scope is the screen library, 357,244 guides: 356,251 targeting + 993 non-targeting
## rguide controls, which is the number the manuscript quotes. The synthesis carried 106
## more oligos that are NOT part of that library and are excluded here: 75 randomer
## controls and 31 ADE1 base-editor control guides (user, 2026-10-08). 357,350 oligos
## were ordered; 357,350 - 75 - 31 = 357,244, and the script asserts that.
##
## No full oligo column. Every one of the 357,350 oligos is the same 20 nt 5' flank, the
## 20 nt spacer, and the same 79 nt 3' scaffold -- verified, one distinct flank each. The
## flanks are stated once in the legend instead of repeated 357,244 times, which is most
## of the file size.
##
## Shipped as a flat file, not a workbook tab: at this row count an .xlsx sheet makes the
## supplementary workbook tens of MB and slow to open. The workbook's S5 tab carries the
## legend and the column dictionary and points here.
##
## Reads:  manifest (freeze/01; built by load_array_manifest() from data/arrays/
##         and the Twist order) and cbe_df
##         data/cache/cbe_full_export.qs   design annotation, the universe of guides
##         data/cache/cbe_df.qs            screen outcome, the analysed set
## Writes: results/02_screen_design/06_guide_array_table/
##           table_S5_guide_array.tsv.gz   the table
##           column_dictionary.csv         column -> description, for the workbook tab
##           numbers.csv                   row counts, for the legend and for checking
source("load_frozen.R")

source("_scaffolds/units.R")
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)

OUT <- ms_results("02_screen_design", "06_guide_array_table")

## ---- the array as ordered, and what each oligo is -------------------------
## load_array_manifest() needed the package and re-read data/arrays/ plus the Twist
## order. freeze/01 calls that same function once and stores the result, which
## load_frozen.R hands out as `manifest` -- the identical object.
m    <- manifest
tw   <- as.data.table(m$twist_order)
rand <- unique(as.character(m$randomer_rows$guide))

tw[, guide_class := fcase(
  name %chin% m$rguides,          "non-targeting control",
  name %chin% rand,               "randomer control",
  name %chin% m$targeting_guides, "targeting",
  default = "ADE1 editor control")]
cat("=== oligos synthesised, by class ===\n"); print(tw[, .N, by = guide_class])

## the constant flanks, confirmed rather than assumed
## positional, not a search: this also checks the spacer sits exactly where constant
## flanks of these lengths imply, so a shifted oligo would fail rather than pass quietly
L5 <- 20L
stopifnot(all(nchar(tw$name) == 20L),
          all(substr(tw$sequence, L5 + 1L, L5 + 20L) == tw$name))
FLANK5 <- unique(substr(tw$sequence, 1L, L5))
FLANK3 <- unique(substr(tw$sequence, L5 + 21L, nchar(tw$sequence)))
stopifnot(length(FLANK5) == 1L, length(FLANK3) == 1L)

arr <- tw[guide_class %chin% c("targeting", "non-targeting control")]
stopifnot(nrow(arr) == 357244L)

## ---- design annotation (one row per guide in the universe) ----------------
fe <- data.table::copy(guide_universe)
## gEdit IS THE VARIANT KEY, and the table is unusable without it: 308,461 distinct
## values, exactly the representative-variant count, and 27,608 of them carry two or more
## guides, which is the figure the manuscript quotes. vcf_id does NOT do this job -- it is
## a LIST column, one entry per constituent SNV, so it collapses to a compound string for
## every multi-base haplotype (36% of rows) and cannot be grouped on.
KEEP <- c("guide", "gEdit", "guidePAM", "chr", "pos", "gstrand", "GENEID", "ALIAS",
          "CONSEQUENCE", "bases.edited", "vcf_id", "aa_change", "PROTEINLOC",
          "noncoding_subset", "guide_is_efficient")
fe <- unique(fe[, intersect(KEEP, names(fe)), with = FALSE], by = "guide")

## ---- screen outcome + the annotations the manuscript reports --------------
## Only what the paper uses, not all ~280 columns of cbe_df. These are the eight
## predictors Figure S13 scores, gene essentiality, and the two natural-variation
## columns the natural-variant section reports. Anything else stays out: a supplementary
## table that carries every column computed along the way is not more useful, it is
## harder to read and invites a reader to analyse a column the paper never validated.
##
## Coverage is class-dependent by construction. The protein-level predictors (ESM1b,
## SIFT, PROVEAN, FoldX, RSA, amino-acid diversity) exist only for variants that change
## an amino acid, so roughly half the rows are NA; phyloP and Evo 2 are nucleotide-level
## and complete. That is the annotation being absent, not missing data.
source("_scaffolds/alignment_features.R")   # aa_simpson_overall
d <- data.table::copy(cbe_df)
d <- attach_alignment_features(d)

ANN <- c(esm1b = "esm1b_score_min", aa_diversity = "aa_simpson_overall",
         sift = "sift_score", evo2 = "evo2_delta_score", provean = "provean_score_min",
         foldx_ddg = "foldx_ddg", rsa = "rsa", phylop = "phylop_score",
         essential = "essential", in_natural_population = "in_yeast_population",
         natural_maf = "MAF")
ANN <- ANN[ANN %in% names(d)]
res <- unique(d[, c("guide", "estimate", "std.error", "FDR", "is_variant_rep",
                    unname(ANN)), with = FALSE], by = "guide")
setnames(res, unname(ANN), names(ANN))

a <- merge(arr[, .(guide_id = name, spacer = name, guide_class)], fe,
           by.x = "guide_id", by.y = "guide", all.x = TRUE)
a <- merge(a, res, by.x = "guide_id", by.y = "guide", all.x = TRUE)

g1 <- function(x) { x <- unlist(x); if (!length(x)) NA_integer_ else as.integer(x[1]) }
out <- a[, .(
  guide_id, spacer, pam = guidePAM, guide_class, gEdit,
  chrom = chr, edit_pos = pos, strand = gstrand,
  gene = GENEID, gene_name = ALIAS,
  n_bases_edited = bases.edited, vcf_id,
  consequence = CONSEQUENCE, aa_change,
  protein_position = vapply(PROTEINLOC, g1, integer(1)),
  noncoding_subclass = noncoding_subset,
  passed_activity_filter = guide_is_efficient %in% TRUE,
  estimate_recovered     = !is.na(estimate),
  is_representative_variant = is_variant_rep %in% TRUE,
  effect_pct_per_gen = round(pct_per_gen(estimate), 4),
  se_pct_per_gen = signif(pct_per_gen(std.error), 4),
  FDR = signif(FDR, 4),
  call = fcase(is.na(FDR), NA_character_,
               FDR < 0.05 & estimate < 0, "depleted",
               FDR < 0.05 & estimate > 0, "enriched",
               default = "not significant"),
  essential, in_natural_population, natural_maf = signif(natural_maf, 4),
  esm1b = signif(esm1b, 5), aa_diversity = signif(aa_diversity, 5),
  sift = signif(sift, 4), provean = signif(provean, 5), evo2 = signif(evo2, 5),
  foldx_ddg = signif(foldx_ddg, 5), rsa = signif(rsa, 4),
  phylop = signif(phylop, 5))]
setorder(out, chrom, edit_pos, guide_id)

## the key must do what the dictionary says it does. BOTH figures are properties of the
## MEASURED subset, not of the designed library: 308,461 representative variants and the
## 27,608 carrying two or more guides are counted over guides that returned an estimate.
## Over all 356,251 targeting guides the same expressions give 323,409 and 29,994, since
## 14,948 designed gEdits never returned one.
stopifnot(uniqueN(out[estimate_recovered == TRUE, gEdit]) == 308461L)
cat(sprintf("gEdit: %s distinct (measured subset); %s with >=2 guides\n",
            format(uniqueN(out[estimate_recovered == TRUE, gEdit]), big.mark = ","),
            format(nrow(out[estimate_recovered == TRUE, .N, by = gEdit][N >= 2]), big.mark = ",")))

f <- file.path(OUT, "table_S5_guide_array.tsv.gz")
fwrite(out, f, sep = "\t", compress = "gzip")

## ---- legend inputs --------------------------------------------------------
nums <- data.table(metric = c("n_oligos_synthesised", "n_library", "n_targeting",
                              "n_nontargeting_controls", "n_randomer_excluded",
                              "n_ade1_excluded", "n_passed_activity_filter",
                              "n_estimate_recovered", "n_representative_variants",
                              "flank5", "flank3"),
                   value  = c(nrow(tw), nrow(out),
                              sum(out$guide_class == "targeting"),
                              sum(out$guide_class == "non-targeting control"),
                              sum(tw$guide_class == "randomer control"),
                              sum(tw$guide_class == "ADE1 editor control"),
                              sum(out$passed_activity_filter),
                              sum(out$estimate_recovered),
                              sum(out$is_representative_variant),
                              FLANK5, FLANK3))
fwrite(nums, file.path(OUT, "numbers.csv"))

DICT <- c(
  guide_id = "Oligo name on the synthesis order; identical to the spacer",
  spacer = "20 nt protospacer as synthesised (see legend for the constant flanks)",
  pam = "Genomic PAM immediately 3' of the protospacer",
  guide_class = "targeting, or non-targeting control (rguide)",
  chrom = "Chromosome of the programmed edit",
  edit_pos = "Genomic position of the programmed edit",
  strand = "Strand the guide anneals to",
  gene = "Systematic gene name of the target",
  gene_name = "Standard gene name of the target",
  n_bases_edited = "Cytosines in the 4-8 window converted in the programmed haplotype",
  gEdit = "Programmed-haplotype key: guides sharing a gEdit install the same variant, and is_representative_variant marks the one scored for it",
  vcf_id = "Constituent SNV(s) of the programmed haplotype, separated where the haplotype spans several bases. NOT a key -- use gEdit",
  consequence = "stop_gained, nonsynonymous, synonymous or noncoding",
  aa_change = "Amino-acid change, for coding variants",
  protein_position = "Codon position of the change",
  noncoding_subclass = "Regulatory subclass, for noncoding variants",
  passed_activity_filter = "Retained as having evidence of activity at its intended site",
  estimate_recovered = "A fitness estimate was recovered in the BE3 screen",
  is_representative_variant = "Chosen as the one representative guide for its haplotype",
  effect_pct_per_gen = "Fitness effect, % per generation",
  se_pct_per_gen = "Standard error of the fitness effect, % per generation",
  FDR = "Benjamini-Hochberg FDR",
  call = "depleted / enriched / not significant at FDR < 0.05",
  essential = "Host gene is essential",
  in_natural_population = "The variant segregates in natural yeast isolates",
  natural_maf = "Minor allele frequency where it segregates",
  esm1b = "ESM1b log-likelihood ratio (protein language model)",
  aa_diversity = "Amino-acid diversity at the position across budding yeasts (Gini-Simpson)",
  sift = "SIFT score", provean = "PROVEAN score",
  evo2 = "Evo 2 delta score (DNA language model)",
  foldx_ddg = "FoldX predicted stability change (kcal/mol)",
  rsa = "Relative solvent accessibility (burial)",
  phylop = "phyloP nucleotide conservation")
fwrite(data.table(column = names(DICT), description = unname(DICT)),
       file.path(OUT, "column_dictionary.csv"))

cat(sprintf("\nTable S5: %s guides x %d columns -> %s (%.1f MB)\n",
            format(nrow(out), big.mark = ","), ncol(out), f,
            file.size(f) / 1024^2))
print(nums[1:9], class = FALSE)
