## Assert the yeast-alignment diversity features (overall panel) are on a variant table.
##
## In this tree this is a pass-through, by design. ms_final4's version was a bridge: it
## rebuilt the features from the alignment profiles and a feature cache whenever the
## session table lacked them, and its own header said so --
##
##     "This is a BRIDGE. R/load_yeast_alignment_features.R now emits both columns, so
##      once the cbe_full_export / session cache is rebuilt they will be on cbe_df
##      directly and attach_alignment_features() becomes a pass-through."
##
## freeze/01 IS that rebuild. It joins the four columns onto cbe_df once, asserting 100%
## coverage of the coding rows rather than tolerating a partial cache, so every caller in
## ms_final5 receives them already attached. What remains here is the assertion: a table
## arriving without them should stop the script, not quietly fit a model short a
## predictor.
##
## What was dropped, and why it cannot bite. The rebuild path, the devtools::load_all()
## fallback, and the cache-coverage guard all go, along with the two escaping paths they
## needed (results/yeast_alignments/..., data/cache/...). That guard existed because the
## loader revalidated its cache on the alignment profile's mtime and never on which rows
## built it, so a caller passing a subset left behind a cache that annotated nothing for
## everyone else -- silently, as all-NA. None of that can misfire here: there is no cache
## and no rebuild, so the columns are either present or the script stops.
##
## One behavioural difference, recorded deliberately. ms_final4's rebuild ended in
## merge(d, feat, by = "gUID", all.x = TRUE), which returns rows SORTED BY gUID. This
## pass-through returns them in the table's own order. No statistic cares, but a script
## that writes its rows out without sorting them would differ from ms_final4 in row order
## alone. Check that first if a ported 07_coding_biology table fails a byte comparison.
##
## Reported metric is aa_simpson_overall, not aa_entropy_overall.
##
## aa_entropy is the plug-in ML Shannon estimator, biased low by about (K-1)/(2n).
## aa_simpson is the unbiased Gini-Simpson estimator, 1 - sum n_i(n_i-1)/[n(n-1)],
## exactly unbiased at any n >= 2 (Shannon has no unbiased estimator at finite n).
## Both are computed from the per-column amino-acid frequencies already stored in the
## alignment profiles, so neither needs realignment.
##
## Why Simpson is the one reported (02h_simpson_vs_entropy.R):
##   - identical marginally (both OR 0.625 per SD for depletion)
##   - slightly better on the test the claim rests on: conditioning on ESM1b it keeps
##     34.7% of its marginal effect vs 30.3% for entropy (p 4.7e-25 vs 6.5e-18)
##   - it is the estimator that is defensible without a depth caveat
## Note it does NOT flatten the depth gradient (marginal OR runs 0.94 -> 0.51 across
## n_species quartiles for both metrics). That gradient is real signal loss in shallow
## columns, not estimator bias, which is exactly why an unbiased estimator does not
## remove it. Depth itself carries no independent signal once ESM1b is in the model
## (n_species keeps 4.6%, p = 0.48), so the result is not a depth artefact.
##
## n_species_overall (effective non-gap depth at the summarised position) is attached
## alongside so depth can enter a model directly rather than being proxied by gap
## frequency.
##
## codon_simpson_overall is the codon-level counterpart of aa_simpson, replacing
## codon_entropy_overall for the synonymous annotations. Same argument as for amino
## acids -- the plug-in Shannon estimator is biased low by ~(K-1)/2n and K is up to 61
## for codons, so a shallow column reads as more conserved than it is.
ALIGNMENT_FEATURES <- c("aa_simpson_overall", "n_species_overall",
                        "codon_simpson_overall", "n_codon_species_overall")

## d: a variant table descended from cbe_df, which carries ALIGNMENT_FEATURES.
## Returns d unchanged. Errors if the columns are absent, since a missing predictor
## would otherwise drop silently out of whatever model was using it.
##
## force_rebuild is kept in the signature, ignored, so the six callers port unedited.
attach_alignment_features <- function(d, quiet = FALSE, force_rebuild = FALSE) {
  d <- data.table::as.data.table(d)
  miss <- setdiff(ALIGNMENT_FEATURES, names(d))
  if (length(miss))
    stop("[alignment_features] this table lacks: ", paste(miss, collapse = ", "),
         "\n  In ms_final5 these columns are attached once, by freeze/01, and every",
         "\n  table reaching this point descends from cbe_df.",
         "\n  Rebuild the frozen set:  Rscript freeze/01_session_tables.R",
         call. = FALSE)
  if (!quiet)
    message("[alignment_features] present on the table (attached by freeze/01)")
  d
}
