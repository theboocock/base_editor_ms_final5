## Manuscript Section: "Genome-wide base editor screen design" — saturation lead-in.
##
## How close is our library to the MAXIMAL possible CBE screen?
## guide_universe is the universe of ALL POSSIBLE CBE (NGG, window 4-8)
## guides/edits in scope (R/full_cbe_export_table.R::load_full_guide_table builds
## "all possible CBE guides"); `is_targeting_guide` is the "target column" that
## marks the subset we actually placed in the library. So:
##   could-make = distinct resulting variants reachable by ANY possible NGG guide
##   tried-make = distinct resulting variants our TARGETING design covers
##   saturation = tried / could  (how much of the maximal CBE screen we attempted)
## Controls (non-targeting rguides + randomer random-sequence guides) are excluded
## from both — they are not genomic CBE variants.
##
## Inputs:  guide_universe, manifest (load_frozen.R)
## Outputs: results/02_screen_design/04_cbe_targetable_saturation/
##            cbe_targetable_saturation.csv
source("load_frozen.R")

suppressPackageStartupMessages({ library(data.table) })

OUT <- ms_results("02_screen_design", "04_cbe_targetable_saturation")

## guide_universe IS the unwrapped table. ms_final4 held it inside a list as
## cbe_full_export$df and reached it through get_full_export_df(); freeze/01 stores
## the data frame itself, so both the wrapper and the accessor are gone.
df <- data.table::copy(guide_universe)
if (!"is_targeting_guide" %in% names(df))
  df[, is_targeting_guide := guide %in% manifest$targeting_guides]

## variant key = resulting VCF variant (CHROM:POS:REF:ALT); fall back to gEdit.
## Some of these are list-columns, so flatten to an atomic character key `vk`.
vkey <- if ("vcf_id" %in% names(df)) "vcf_id" else "gEdit"
.flat <- function(x) { if (is.list(x)) vapply(x, function(z) if (length(z)) as.character(z[[1]]) else NA_character_, character(1)) else as.character(x) }
df[, vk := .flat(get(vkey))]

## genomic CBE edits only: drop non-targeting rguide controls + randomer controls
genomic <- df[!(is_rguide %in% TRUE) &
              !(chr %in% "rndmer") & !(CONSEQUENCE %in% "randomer") &
              !is.na(vk)]

## could-make = every distinct variant a CBE could install (any possible guide)
## tried-make = distinct variants covered by >=1 targeting-design guide
could <- genomic[, uniqueN(vk)]
tried <- genomic[is_targeting_guide %in% TRUE, uniqueN(vk)]
frac  <- tried / could

## per-consequence-class saturation
by_cls <- genomic[, .(could = uniqueN(vk),
                      tried = uniqueN(vk[is_targeting_guide %in% TRUE])),
                  by = .(class = CONSEQUENCE)]
by_cls[, frac := round(tried / could, 3)]
setorder(by_cls, -could)

cat(sprintf("CBE-targetable variants (could make, any possible NGG guide): %s\n",
            format(could, big.mark = ",")))
cat(sprintf("Variants in our targeting design (tried to make):             %s\n",
            format(tried, big.mark = ",")))
cat(sprintf("Saturation of the maximal CBE screen: %.1f%% (%.3f)\n", 100 * frac, frac))
cat("\nby consequence class:\n"); print(by_cls)

out <- rbind(
  data.table(scope = "overall", could = could, tried = tried, frac = round(frac, 4)),
  by_cls[, .(scope = class, could, tried, frac = round(frac, 4))])
fwrite(out, file.path(OUT, "cbe_targetable_saturation.csv"))
cat(sprintf("\nsaved: %s/cbe_targetable_saturation.csv\n", OUT))

## ── GUIDE-level saturation ────────────────────────────────────────────────
## The variant-level figure above is the biological coverage, but the design
## paragraph counts GUIDES throughout, so quoting a variant fraction there
## switches unit mid-paragraph before variants have been introduced. This block
## gives the same claim in the paragraph's own unit: what fraction of all possible
## NGG CBE guides did we actually build. The two agree closely (73.8% vs 75.1%),
## because guide->variant redundancy is modest.
##
## rguides are non-targeting controls and can never be "designed as targeting",
## so they are excluded from the denominator.
gonly <- genomic[!(CONSEQUENCE %in% "rguide")]
g_could <- gonly[, uniqueN(guide)]
g_tried <- gonly[is_targeting_guide %in% TRUE, uniqueN(guide)]
g_by_cls <- gonly[, .(could = uniqueN(guide),
                      tried = uniqueN(guide[is_targeting_guide %in% TRUE])),
                  by = .(class = CONSEQUENCE)]
g_by_cls[, frac := round(tried / could, 3)]
setorder(g_by_cls, -could)

g_out <- rbind(
  data.table(scope = "overall", could = g_could, tried = g_tried,
             frac = round(g_tried / g_could, 4)),
  g_by_cls[, .(scope = class, could, tried, frac = round(frac, 4))])
fwrite(g_out, file.path(OUT, "cbe_guide_saturation.csv"))
cat(sprintf("\nGUIDE-level: %s of %s possible NGG CBE guides designed (%.1f%%)\n",
            format(g_tried, big.mark = ","), format(g_could, big.mark = ","),
            100 * g_tried / g_could))
print(g_out)
cat(sprintf("saved: %s/cbe_guide_saturation.csv\n", OUT))

## ── guides per gene in the array (main-text array description) ──────────────
## Gene assignment = model_gene_id (coding GENEID coalesced with the noncoding
## nearest-gene assignment), so noncoding guides count toward their assigned gene.
gcol <- if ("model_gene_id" %in% names(genomic)) "model_gene_id" else NULL
if (is.null(gcol)) {
  genomic[, model_gene_id := fifelse(!is.na(GENEID), as.character(GENEID),
                                     as.character(nearest_GENEID))]
  gcol <- "model_gene_id"
}
design <- genomic[is_targeting_guide %in% TRUE & !is.na(get(gcol))]
per_gene <- design[, .(n_guides = uniqueN(guide)), by = .(gene = get(gcol))]

mean_gpg   <- mean(per_gene$n_guides)
median_gpg <- median(per_gene$n_guides)
n_genes    <- nrow(per_gene)

cat(sprintf("\n=== array guides per gene (incl. noncoding nearest-gene assignment) ===\n"))
cat(sprintf("Genes covered: %s | mean %.1f guides/gene | median %d guides/gene\n",
            format(n_genes, big.mark = ","), mean_gpg, as.integer(median_gpg)))

gpg_out <- data.table(metric = c("n_genes_covered", "mean_guides_per_gene",
                                 "median_guides_per_gene"),
                      value  = c(n_genes, round(mean_gpg, 2), median_gpg))
fwrite(gpg_out, file.path(OUT, "guides_per_gene.csv"))
fwrite(per_gene[order(-n_guides)], file.path(OUT, "guides_per_gene_by_gene.csv"))
cat(sprintf("saved: %s/guides_per_gene.csv\n", OUT))
