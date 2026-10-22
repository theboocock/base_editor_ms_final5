# Edits manuscript.Rmd needs when it is ported

ms_final5 has no `manuscript.Rmd` yet. Two scripts have been dropped from the tree
because the manuscript reads their output into variables it never uses. When the Rmd
comes over, these blocks come out with them — otherwise the knit fails on a missing
file, which is the only thing still tying either script to the paper.

Line numbers are ms_final4's at the time of writing; match on the text, not the number.

---

## 1. `03b_power_simulation` — remove two reads

**manuscript.Rmd:670-675.** `pws` is assigned and never referenced again; the name
occurs exactly twice in the file, both below.

```r
## Power, by simulation (source: 05_variant_classes/03b_power_simulation.R). Replaces
## the analytic calculation in 03_detection_limit_power.R, which fixed |z| at the
## callset's own boundary and evaluated one median standard error.
pws_df <- read_csv("results/05_variant_classes/03b_power_simulation/numbers.csv",
                   show_col_types = FALSE)
pws <- setNames(as.numeric(pws_df$value), pws_df$metric)
```

**manuscript.Rmd:713-716.** `pmde` is assigned and never referenced; the name occurs
exactly once in the file.

```r
## Per-variant minimum detectable effect, by standard-error percentile. The text quotes
## the median variant; this is what says how far the screen's power varies around it.
pmde <- read_csv("results/05_variant_classes/03b_power_simulation/mde_distribution.csv",
                 show_col_types = FALSE)
```

The comment on the second one claims "the text quotes the median variant". **It is
stale.** Checked: no sentence in `manuscript.Rmd` or `METHODS.Rmd` quotes any of 03b's
MDE figures — `mde80_median_pct_gen` 2.1821, `mde50_median_pct_gen` 1.7009, or the
p10-p90 spread 1.80 to 2.79. Every power number in the Methods comes from 03c instead:

    METHODS.Rmd:704   pwc["n_variants"]                      03c numbers.csv
    METHODS.Rmd:708   pwc_s80[["lo"]] / [["hi"]] / [["n"]]   03c power_curve_by_stratum.csv
    METHODS.Rmd:714   pwc["se_inflation_max_pct_gen"]        03c
    METHODS.Rmd:716   pwc["se_inflation_max_vs_min"]         03c

The only occurrence of 2.19 in either file is a code comment at `manuscript.Rmd:679`.
The sentence the comment points at was presumably rewritten or cut, and the read was
left behind. Nothing needs relocating.

Already done on the analysis side: `03c` no longer reads 03b's power curve. Its
`delta50/80_03b_pct_gen` metrics and the `delta_03b_pct_gen` / `ratio_03c_over_03b`
columns of `power_thresholds.csv` are gone — all four were uncited, and the read went
through a `tryCatch` that would have produced a silent column of NA rather than an error.

## 2. `02h_simpson_vs_entropy` — remove one read

**manuscript.Rmd:1374-1382.** `aln_n_species` is assigned and never referenced; the name
occurs exactly once in the file. None of the three values it carries (1,106 / 1,128 /
5,742) appears in the prose — the only occurrence of any of them is inside the comment
block below.

```r
## Alignment panel composition (source: 07_coding_biology/02h_simpson_vs_entropy.R).
## Quotes the ALIGNMENTS, not panel_overall.tsv: the manifest lists 1,128 species but
## 22 never enter an orthogroup, so every aligned sequence is a budding yeast.
aln_panel <- local({
  f <- "results/07_coding_biology/02h_simpson_vs_entropy/alignment_panel_summary.csv"
  if (!file.exists(f)) return(NULL)
  t <- read_csv(f, show_col_types = FALSE); setNames(t$value, t$metric)
})
aln_n_species <- if (!is.null(aln_panel)) as.numeric(aln_panel[["n_species_in_alignments"]]) else NA_real_
```

**If the alignment-panel size is ever wanted in the text**, note it does not need 02h.
The three numbers come from counting FASTA headers in `data/yeast_alignments/aligned_overall`
and rows in `panel_overall.tsv`; the Simpson-vs-entropy comparison the script is named
for contributes nothing to them, and its two other outputs (`depth_stratified.csv`,
`metric_comparison.csv`) are read by nothing at all. A short freeze script would produce
the summary without the 420 MB of alignment profiles the rest of 02h needs.

Dropping 02h also removes the last caller of `load_yeast_alignment_features`, which was
the one package function with no clean replacement in this tree.

---

## How these were found

Not by a path scan — a path scan sees the `read_csv` and records a dependency. By
counting occurrences of the assigned VARIABLE across the whole file. A name that appears
once (its own assignment) is a read that goes nowhere.

Worth repeating over the rest of the Rmd when it is ported: 88 read-into-variable sites
exist in it, and at least these three go nowhere.
