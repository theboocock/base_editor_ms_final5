# The 41 sweep candidates, verified

Six agents audited the stage-3 droppable list independently, each told to try to prove a
script LIVE and report DEAD only when that search failed. Verdicts below are theirs;
occurrence counts were spot-checked against the repo.

**29 confirmed DEAD. 12 were false positives — my sweep was wrong on 29% of the list.**

## Confirmed DEAD (29)

    analysis/04_fitness_genomewide/03_offtarget_edit_predictions.R
    analysis/05_variant_classes/02_effect_size_distribution_test.R
    analysis/05_variant_classes/02b_shen_distribution_test.R
    analysis/05_variant_classes/02d_shen_mean_effect_adjusted.R
    analysis/05_variant_classes/03_synonymous_baseline.R
    analysis/05_variant_classes/10_bystander_effect_validation.R
    analysis/06_gene_level/02_activity_quartile_rates.R
    analysis/06_gene_level/04_costanzo_gal_correlation.R
    analysis/06_gene_level/07_gene_level_feature_predictors.R
    analysis/06_gene_level/17_costanzo_condition_pairing.R
    analysis/06_gene_level/18_gene_score_covariate_sensitivity.R
    analysis/07_coding_biology/02_missense_conservation.R
    analysis/07_coding_biology/02c_synonymous_feature_enrichment.R
    analysis/07_coding_biology/02e_structure_beyond_conservation.R
    analysis/07_coding_biology/03_missense_feature_enrichment.R
    analysis/07_coding_biology/03e_constraint_quartile_rates.R
    analysis/08_noncoding/02_conservation_tfbs_adjusted.R
    analysis/09_gof_biology/01_gof_in_depleting_genes.R
    analysis/09_gof_biology/04_gof_sadhu_essential.R
    analysis/09_gof_biology/08_apc11_mapk_report.R
    analysis/09_gof_biology/15_go_enrichment.R
    analysis/09_gof_biology/26_functional_class_enrichment.R
    analysis/10_natural_variants/02c_essential_lof_homozygote_deficit.R
    analysis/10_natural_variants/11_stop_examples_numbers.R
    analysis/10_natural_variants/13_noncoding_class_numbers.R
    analysis/10_natural_variants/15_intron_gene_scores.R
    analysis/10_natural_variants/17_homozygous_causal_believability.R
    analysis/10_natural_variants/20_natural_followup_panel.R
    analysis/10_natural_variants/22_excess_accounting_preal.R

## FALSE POSITIVES — live, keep (12)

| script | what keeps it alive |
|---|---|
| `06_gene_level/03_gal_pathway_recovery.R` | `gal_genes.csv` -> printed P values at manuscript.Rmd:2803, 2806 |
| `06_gene_level/03b_condition_specific_pathways.R` | `condition_specific_pathways.csv` -> fig. S `genescore` via two panels |
| `09_gof_biology/04_protein_domains.R` | `protein_domains.csv` -> `_tracks.R` -> figS_ipl1 |
| `09_gof_biology/08_stop_vs_missense_sign.R` | `svm()` called 5x in the Figure 5 caption |
| `11_validation_panel/02_primer_design.R` | Table S3 (build_supplementary_tables.py:239) |
| `11_validation_panel/05_sanger_genotyping.R` | root of the Sanger chain: Table S7 + 3 numbers + 2 supp figures |
| `11_validation_panel/06_panel_identity.R` | label->variant map for Tables S1/S3/S7; builder fails at import without it |
| `11_validation_panel/07_sanger_report.R` | `per_colony_calls.csv` -> Table S7, figS_validation, figS_ipl1 |
| `11_validation_panel/08_sanger_vs_survival.R` | one number: `swt$n_targets` at manuscript.Rmd:2543 |
| `11_validation_panel/09_sanger_chromatograms.R` | `traces_IPL1.rds` -> figS_ipl1 |
| `12_replication/04_scr1_validation.R` | `scr1_wells.csv` -> fig2D panel -> figure2.png |
| `12_replication/07_ppm1_replication.R` | `per_run.csv` -> fig1E panel -> figS_validation |

## Why the sweep got those wrong

All twelve share one shape: **the results path is built from a root VARIABLE plus a
single literal**, so no literal path exists to find and the adjacent-literal-pair trick
does not fire either.

    RES_DIR <- file.path(ROOT, "ms_final4/results/12_validation_panel/06_sanger_genotyping")
    cache <<- ms_read(file.path(GOF_RES, "04_protein_domains", "protein_domains.csv"))
    ms_read(file.path(ms_results("06_gene_level","03b_condition_specific_pathways"), ...))

Plus two seeding gaps: `analysis/11_supplementary_figures/*.R` source `figures/panels/*`
(so panel reads belong to a supplementary-figure script, not only to a `figures/`
assembler), and a script may write into ANOTHER script's directory
(`07_sanger_report.R` writes into `05_sanger_genotyping/`).

## Deleting a dead script is not enough on its own

Most dead reads in manuscript.Rmd are **unguarded** `read_csv()`. The CSVs persist on
disk, so deleting the SCRIPT is safe; deleting its results directory breaks the knit
unless the read line goes too.

Unguarded (read line must be removed with the directory): manuscript.Rmd:317, 346, 402,
406, 408, 418, 425, 1199, 1260, 1266, 1282, 1394, 1465, 1502, 1518, 1520, 567, 572, 582,
634, 650, 655, 659, 663, 725, 750.
Guarded by `file.exists` (clean removal): :263, :897, :907, :978, :1005, :1181, :1440,
:1447, :1505, :2270.

`run_all.R` and `.run_order.txt` list most of the 29 and would need editing too. Note
run_all.R is NOT a liveness oracle: it omits `06_panel_identity.R`, `07_sanger_report.R`,
`09_sanger_chromatograms.R`, `07_ppm1_replication.R`, `13_arrayed_validation.R`,
`17_ipl1.R`, `figure1.R` and `figure2.R`, all of which are live.
