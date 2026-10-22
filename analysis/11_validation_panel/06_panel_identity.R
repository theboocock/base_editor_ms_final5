## One canonical identity for every strain and variant in the validation panel.
##
## WHY THIS EXISTS. The panel is keyed on an internal culture label -- SCR_1, IPL1_2,
## APC11_2 -- which names a tube, not a genotype, and cannot tell IPL1 W33stop from IPL1
## D327N. Each table and figure was resolving that label independently, so S1 scraped one
## source, S5 and S6 printed the raw label, and S7 printed a third form. This emits the
## mapping ONCE, by the same derivation the figures use (add_variant_label then
## dedupe_labels, plus the Figure 2 names for the two scR1 variants), so every
## supplementary table can key off it and they cannot disagree.
##
## gEdit IS CARRIED THROUGH, because it is the key that joins these strains back to the
## guide array in table S4. Without it a reader cannot get from a validated strain to the
## variant's row in the screen.
##
## Output: results/11_validation_panel/06_panel_identity/panel_identity.csv
source("load_frozen.R")

source("figures/_setup.R")          # add_variant_label, dedupe_labels, name_scr1
suppressPackageStartupMessages({ library(data.table) })
setDTthreads(1)

OUT <- ms_results("11_validation_panel", "06_panel_identity")

d  <- load_screen()
vp <- fread(file.path(ms_results("11_validation_panel", "01_guide_estimates"),
                      "validation_guide_estimates.csv"))

## the screen row behind each panel guide
ann <- add_variant_label(d)[, .(guide, gUID, gEdit, aa, GENEID, ALIAS, CONSEQUENCE,
                                estimate, FDR, essential)]
id  <- merge(vp[, .(label, guide)], ann, by = "guide")
id  <- unique(id, by = "label")
id  <- name_scr1(id)          # scR1 gets its Figure 2 substitution names
id  <- dedupe_labels(id)      # anything still colliding is numbered, as in the figures

id[, variant := aa]
id[, pct_per_gen := round(pct_per_gen(estimate), 2)]
setorder(id, variant)
fwrite(id[, .(label, variant, gEdit, gene = ALIAS, systematic = GENEID,
              consequence = CONSEQUENCE, essential,
              screen_pct_per_gen = pct_per_gen, screen_FDR = signif(FDR, 3))],
       file.path(OUT, "panel_identity.csv"))

cat(sprintf("%d panel strains resolved to a variant and a gEdit\n", nrow(id)))
print(id[, .(label, variant, CONSEQUENCE)], class = FALSE)
