## ms_final4: put the joint fixed-effect gene-level score into scope.
##
## Source AFTER analysis/00_setup/load_data.R (which supplies cbe_df, rguide_df,
## cbe_full_export, guide_depletion, etc.). This adds cbe_gene_stat_joint and
## overrides nothing else.
##
## ms_final4 CONVENTION. There is ONE callset: FDR < 0.05, with sign(estimate)
## giving the depletion / gain-of-function direction. Every reported effect, rate,
## count and test uses it. Editing confounds (predicted base-editor activity, the
## in-window edit count, and the tiered off-window editable-cytosine burden) are
## controlled by entering them as COVARIATES in the model that produces each
## statistic, never by residualising the per-variant effect and recalling
## significance on the residual. The residualised effect (beta_adj / FDR_adj) and
## the machinery that produced it were removed: the covariates are predictions
## rather than measurements, so a reclassification driven by them can manufacture
## a finding as readily as remove one, and in this dataset it did.
##
## The gene score is UNADJUSTED, like every reported statistic in ms_final4: the
## measured per-variant effect as the response, a per-gene fixed effect and a
## consequence-class baseline, and NO editing covariates.
## compute_gene_level_joint() ties covariates to its `adjusted` flag
## (covariates = !adjusted), so it cannot give measured-response-without-covariates;
## this calls fit_gene_level_with_controls() directly with covariates = FALSE.
## The covariate-adjusted repeat lives in cbe_gene_stat_joint_cov, for the
## robustness analyses in the bystander supplementary note.

suppressPackageStartupMessages(library(data.table))

## ms_final5: the pair lives in data/frozen (freeze/04) and there is no rebuild path.
## ms_final4 fell back to refitting them under devtools::load_all(); this tree has no
## package to load, so a missing file has to say which freeze script makes it rather
## than fail somewhere inside a refit.
##
## These are NOT the cbe_gene_stat_joint that load_frozen.R hands out -- that one has
## 5,960 rows against these 5,947, and both are live. Sourcing this scaffold overrides
## the session object with the _ms3 table, exactly as it did in ms_final4.
.GENE <- file.path("data", "frozen", "cbe_gene_stat_joint_ms3.qs")
.GENEC <- file.path("data", "frozen", "cbe_gene_stat_joint_ms3_cov.qs")
if (file.exists(.GENE) && file.exists(.GENEC)) {
  cbe_gene_stat_joint     <- qs2::qs_read(.GENE)
  cbe_gene_stat_joint_cov <- qs2::qs_read(.GENEC)
} else {
  stop("[gene_score] missing ", .GENE, " / ", .GENEC,
       "\n  Build them:  Rscript freeze/04_model_tables.R", call. = FALSE)
}
message(sprintf("[gene_score] %d genes, %d at FDR < 0.05 (reported); %d with covariates",
                nrow(cbe_gene_stat_joint),
                sum(cbe_gene_stat_joint$padj < 0.05, na.rm = TRUE),
                sum(cbe_gene_stat_joint_cov$padj < 0.05, na.rm = TRUE)))
rm(.GENE, .GENEC)
