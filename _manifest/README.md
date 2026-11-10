# What ms_final5 keeps, and why

This directory records the minimisation. It is derived, not authored: regenerate it
rather than editing it by hand.

## The rule

A script comes over only if the MANUSCRIPT needs it. Formally:

> necessary = the producers of every `results/` directory reachable from an artifact the
> manuscript actually embeds, closed transitively over scripts that read each other's
> output.

That is a stricter test than "is it in `run_all.R`". `run_all` runs 143 scripts; many of
them write results nothing ever reads.

## The numbers

| | ms_final4 | ms_final5 |
|---|---:|---:|
| `analysis/` scripts | 180 | **94** |
| `figures/` scripts | 61 | **46** |
| `results/` dirs consumed | — | 93 |

The dependency graph marks 110 of the 180 analysis scripts as necessary, so 70 are
droppable. Of those 68, **19 are `_figures.R` or `_draft.R` siblings that write only to
`plots/`**, which the manuscript never reads.

The 110 then splits: 16 are supplementary-figure scripts that move to `figures/` under
the convention below, leaving 94 in `analysis/`. `figures/` goes from 61 to 46 — its own
30 survivors plus those 16.

It started at 113/67. Porting `04_fitness_genomewide/03_offtarget_edit_predictions.R`
moved one across: that script defaulted to an `OT_MODE=panel` branch no runner ever set,
whose outputs nothing read, and dropping the dead branch removed the only consumer of
`09_gof_biology/03_validation_panel.R`. Cutting dead code inside a kept script can prune
another script entirely, so the count is re-derived as the port proceeds rather than
fixed up front.

## Three things that made this non-obvious

**25 of the 49 figure panels are orphans.** No assembler calls them. A naive consumer
scan counts their `results/` reads and drags the producers in with them. They are
excluded, and that is most of the saving.

**There were two figure systems.** `figures/` built the main figures and three
supplementary ones through `compose()`; `analysis/11_supplementary_figures/` built the
other sixteen with bare `ggsave`. The second set already sourced its panels from
`figures/panels/`, so it was a figure tree living inside the analysis tree. See the
convention below.

**Three figure scripts had offset outputs.** `figure3.R` wrote `figure4.png`,
`figure4.R` wrote `figure5.png`, and `figureS_ung1.R` wrote `figure3.png`. Resolving the
live set by filename would have been wrong for all three.

## The one that nearly got through

Worth its own section, because it is the failure mode this tree is built to prevent and
it still happened.

`check_selfcontained.R` looked for quoted strings containing a slash. It never saw this,
in `R/fit_joint_logistic.R`:

```r
.attach_offtarget_flags <- function(d, cache = file.path("data", "cache", "offtarget_load.qs"))
```

Three literals, no slash in any of them, and `R/` was not among the directories scanned.
So the tree reported itself self-contained while still reading the pipeline's cache. Then
the second half: when that file is absent the function does not stop. It warns, sets
`ot_loose = 0` for every row, and `attach_editing_covariates()` duly drops the column as
zero-variance. The fit proceeds with one covariate fewer and writes a perfectly ordinary
result file.

`01d_class_severity_stats.R` (ms_final4 numbering) ran green and gave `p_cov = 1.83e-50` where ms_final4 gives
`1.64e-50`. Every raw statistic matched to the byte; only the adjusted ones moved. That
is small enough to read as rounding and wave through.

Nothing failed. It was caught by byte-comparing against ms_final4, and only because
ms_final4 was first shown to reproduce its own shipped output under the same command —
otherwise the honest reading would have been "those files are stale".

Three things changed as a result:

- `check_selfcontained.R` scans `R/`, and resolves `file.path()` of literal arguments
  into the path it builds before testing it.
- A missing `offtarget_load.qs` now stops with the freeze script to run. Same for the
  gene table, whose ms_final4 fallback was to refit under
  `devtools::load_all()` — no such package exists here.
- `freeze/04_model_tables.R` vendors both.

### And again, in freeze/03

The same shape, found in the same batch. 03c sets `RNGkind("L'Ecuyer-CMRG")` near the
top, long before its `set.seed(11)`. freeze/03 drew its 200-guide validation sample
under the default Mersenne-Twister. Same seed, different generator, disjoint draws:

```
Mersenne-Twister first 5: 65570 281148 335756 291030 283811
L'Ecuyer-CMRG   first 5: 318877 130893 315392 262012 214296
overlap: 1 of 200        (expected by chance, 200x200/353268 = 0.11)
```

199 of 200 lookups returned NULL, so the kernel-validation gate — which the script's own
comment calls "the load-bearing assumption of the whole script", and which ends in
`stop()` — ran on ONE guide and reported success:

    [validate] n = 1 | max error: beta 3.06e-09 SE units, se 2.01e-05 relative

The number looks reassuring. It is a check of 0.5% of what it claims to check.

Fixed in two places, because fixing only the cause leaves the silence: freeze/03 now sets
the matching `RNGkind` and asserts it reproduces the consumer's draw from the stored
count, and 03c stops if any sampled index is missing from the frozen set.

**The rule this gives: when freezing anything drawn from an RNG, match the consumer's
`RNGkind` as well as its seed, and assert the frozen keys against a regenerated draw.**

### The lesson

**A green run is not evidence.** Both failures here ran clean, exited 0, and wrote
ordinary-looking output; both were caught only by byte-comparison. And the comparison
only means something against a source tree first shown to reproduce its own shipped
output under the same command — otherwise every difference reads as "those files are
stale".

Note what the two have in common: a check that still runs, and checks almost nothing. A
dropped covariate and a gate validating one guide of two hundred. Neither raises an
error; both move numbers slightly. Expect more of this shape, not less.

## Figure conventions in this tree

    figures/
      _setup.R              compose(), FIG_OUT, the shared theme
      main/                 5   figure1.R .. figure5.R
      supp/                19   figS_<name>.R
      panels/              21   one function per panel, returns a ggplot
                                plus _sets.R, _tracks.R, _fig4_sets.R,
                                figS_gene_level_sets.R

Main and supplementary scripts are kept apart. 46 files in all, and `supp/` holding
exactly 19 is a check: it is the number of supplementary figures `manuscript.Rmd`
embeds, so a script there with no embedded artifact is a script that should not exist.

Note `figureS_ung1.R` belongs in `main/`, not `supp/`: it writes `figure3.png`. Renaming
it to `figure3.R` under rule 1 removes the trap.

1. **A figure script is named after the artifact it writes.** `figS_volcano.R` writes
   `figS_volcano.png`. The three offsets above are fixed by this, and the numeric
   prefixes (`01_`..`18_`) are dropped: they encoded nothing, two pairs even collided
   (`16_power`/`16_ptc_position`, `17_ipl1`/`17_predictor_auroc`), and the supplementary
   ORDER comes from the `supp_figs` key vector in `manuscript.Rmd`, never from filenames.
2. **`compose()` is the intended single writer** — a target, not yet reached. The
   sixteen moved scripts use three idioms today: bare `ggsave` to `figures_final/`
   (most), `ggsave` twice to `figures_final/` and `plots/`, and `compose()` followed by
   `file.copy` (`17_predictor_auroc`). Unifying them is not mechanical: 10 of the 16
   build their panels INLINE rather than sourcing `figures/panels/`, so routing them
   through `compose()` means extracting those panels first, across ~2,065 lines of
   working plotting code. Do it per figure, with a visual diff, never in bulk.
3. **The duplicate `plots/` write is dropped.** The moved scripts used to save each
   figure twice, once to `figures_final/` and once to `plots/`. Nothing read the second.
4. **`analysis/` does not draw.** It computes; `figures/` draws. This is what the tree
   always claimed and now does.

## The closure counts a READ, not a USE

`03b_power_simulation.R` is in the kept set because `manuscript.Rmd` opens two of its
files. It does nothing with either:

    manuscript.Rmd:673   pws_df <- read_csv(".../03b_power_simulation/numbers.csv")
    manuscript.Rmd:675   pws    <- setNames(as.numeric(pws_df$value), pws_df$metric)
    manuscript.Rmd:715   pmde   <- read_csv(".../03b_power_simulation/mde_distribution.csv")

`pws` appears exactly twice in the whole file — those two lines. `pmde` exactly once.
Neither variable is ever referenced again. The supplementary power figure (`16_power.R`)
reads 03c only, and 03c's two 03b-derived metrics (`delta50/80_03b_pct_gen`) are
uncited. So no 03b number reaches the paper.

The closure is not wrong to keep it: the knit *would* fail if those files were missing.
But it means a script can earn its place on a read that goes nowhere.

**Both have now been dropped**, on the user's call: `03b_power_simulation.R` and
`07_coding_biology/02h_simpson_vs_entropy.R`. 02h is the same pattern — it survives only
to emit three integers about the alignment panel, which `manuscript.Rmd` reads into
`aln_n_species` and never uses. Neither script's numbers appear anywhere in the prose.

The `manuscript.Rmd` blocks that had to come out with them were written up in
`manuscript_edits_pending.md`, which existed because this tree had no Rmd yet and the
knit would otherwise have failed on the missing files. **The Rmd was ported, the three
blocks came out, and that file was deleted 2026-11-10** — `pws`, `pmde` and
`aln_n_species` now occur zero times in `manuscript.Rmd`, and neither script is in
`analysis/`. It is in the history if you want what it said.

The test is not a path scan — a path scan sees the `read_csv` and records a dependency.
It is counting occurrences of the assigned VARIABLE across the file: a name that appears
once, its own assignment, is a read that goes nowhere. 88 read-into-variable sites exist
in `manuscript.Rmd`; three of them are now known to go nowhere, and the rest are worth
the same check when the Rmd is ported.

## Judgement calls, not dependency facts

Three scripts produce output nothing cites, but underpin a sentence that stays in the
text. They are dropped under the rule above; recorded here so the choice is visible.

- `08_noncoding/12_act1_intron_conservation.R` — computes the ACT1 intron geometry and
  phyloP percentile (309 bp, lead variant at 1.467, 91.9th percentile, 25 bases above).
  The paper quotes none of it; its ACT1 effect size comes from the arrayed panel.
- `08_noncoding/11_splice_signal_examples.R` — backs the phrase "at a position outside
  known splicing elements", which is prose with no inline reader.
- `10_natural_variants/26_bsp1_cis_haplotype.R` — BSP1 appears zero times in
  `manuscript.Rmd`. Unambiguous.

## How a script is ported

`port.sh <relative path>` does the mechanical rewrites and reports anything it cannot
do, so a script needing judgement fails loudly there instead of quietly producing
different numbers. What it handles: the session (`load_data.R` / `output_paths.R` →
`load_frozen.R`, hoisted to the top of the body and deduplicated), the scaffolds, the
`ms_final4/results/` prefix on cross-script reads, and the frozen tables.

Three rules in it are not obvious and were each learned from a failure:

- **`data.table::copy(cbe_df)`, not `cbe_df`.** In ms_final4 every script ran its own
  `qs_read("data/cache/cbe_df.qs")` and so held a PRIVATE table, where `:=` was
  harmless. `load_frozen.R` hands out ONE shared table, so an unguarded `:=` would
  mutate it for every later script in the same session. A filtered read, `cbe_df[cond]`,
  already returns a new table and is left alone.
- **`copy()` is namespaced.** Several scripts touch the session table before they attach
  data.table — `02_effect_size_distribution_test.R` does it on its second executable
  line — where a bare `copy()` dies with "could not find function".
- **`source("load_frozen.R")` is hoisted, not patched in place.** A script that read
  `cbe_df.qs` on one line and sourced `output_paths.R` two lines below it would
  otherwise end up using the table above the line that defines it.

`plots/` paths are deliberately NOT rewritten. `analysis/` does not draw in this tree, so
a surviving `plots/` path has to surface as UNRESOLVED and be removed by hand.

After each batch: `Rscript check_selfcontained.R`, then byte-compare every output
against ms_final4. A divergence is then attributable to that batch rather than
discovered at the end across ninety-odd scripts.

## The freeze layer

`freeze/` is the only code allowed to reach into the pipeline repo. Everything else in
this tree reads `data/frozen/` (built, not in git) or `data/external/` (vendored
published data, in git, never regenerated — the name means externally PUBLISHED, not
stored outside the tree).

    freeze/01_session_tables.R      the nine session tables, 162 MB
    freeze/02_reference_annotation.R  the SGD GFF + TxDb, into data/external/
    freeze/03_count_design.R        the count-model design and its validation sample
    freeze/05_population_zygosity.R   per-variant zygosity in the ~3,000 isolates

freeze/03 is the pattern to copy when a script needs raw screen data. 03c opened a
240 MB per-guide count table to use two things out of it: ten design numbers, and 200
guides for a kernel-validation gate. Freezing exactly those gives a 0.2 MB file.

The subtle part is the RNG. The validation sample is drawn by `set.seed(11); sample(...)`
— the seed sits immediately above the draw, so the indices never depended on anything
earlier, and storing `length(LONG)` reproduces them exactly. The `sample()` call stays in
the ported script rather than being replaced by the frozen list, because it also has to
consume the same number of RNG draws: deleting it would shift the stream and silently
move every power curve computed below it.

## The package dependency, scoped once

In ms_final4 `load_data.R` ran `devtools::load_all()` over 85 package files, so every
script that sourced it had all 435 functions in scope without ever saying so. This tree
has no package, which makes each such call a run-time failure waiting for its batch.

Scanned across all 112 kept scripts by parser (SYMBOL and SYMBOL_FUNCTION_CALL tokens
only, with locally-defined and already-vendored names subtracted): **8 scripts, 5
functions.** Small enough to handle deliberately.

| function | scripts | disposition |
|---|---|---|
| `get_full_export_df` | 3 × `02_screen_design` | five-line accessor that unwraps `$df`; vendor it. `guide_universe` is already the unwrapped table, so it passes through unchanged |
| `build_gene2go` | 3 × `09_gof_biology` | vendor. Reads `org.Sc.sgd.db`, a Bioconductor annotation package — an R dependency, not a path, so it does not break self-containment. Its version does move GO results, so it belongs in the stated requirements |
| `load_array_manifest` | `06_guide_array_table` | superseded by freeze/01's `manifest`; confirm the two agree before swapping |
| `load_sgd_orf_status` | `05_gene_coverage_by_orf_class` | reads SGD's `SGD_features.tab` and `Essential_ORFs.txt` — published files, so extend freeze/02 to vendor them into `data/external/` and repoint the function |
| `load_yeast_alignment_features` | `02h_simpson_vs_entropy` | the open one. 02h compares Simpson against ENTROPY, and the entropy columns are not among the four freeze/01 attaches, so `cbe_df` cannot satisfy it as it stands. Decide at the 07 batch: widen freeze/01, or freeze what 02h needs |

`devtools::load_all()` itself appears in only 4 scripts, and in 2 of those it is
vestigial — the script calls nothing from the package. `port.sh` flags the call rather
than removing it, because the other 2 do need something.

## The scaffolds

Six of ms_final4's ten `_scaffolds/` files are reachable from the kept set and come
over; `gblock.R`, `panel_io.R` and `manuscript_consequence_levels.R` are referenced by
nothing that survives, and `output_paths.R` is replaced by `load_frozen.R`.

Two needed rewriting rather than copying, because each reached outside the tree:

- **`alignment_features.R` is now a pass-through assertion.** Its ms_final4 version
  rebuilt four diversity columns from the alignment profiles and a feature cache
  whenever the session table lacked them — and its own header called that a bridge,
  "once the session cache is rebuilt they will be on cbe_df directly and
  attach_alignment_features() becomes a pass-through". freeze/01 is that rebuild. All
  six callers pass `cbe_df` or a filter of it, so the rebuild path was dead here; what
  remains errors if the columns are missing instead of fitting a model short a
  predictor. Recorded in the file: ms_final4's rebuild ended in a `merge(by = "gUID")`
  that returned rows SORTED, where the pass-through keeps the table's own order. No
  statistic cares, but it is the first thing to check if a ported `07_coding_biology`
  table fails a byte comparison.
- **`class_balanced_score.R`** read `cbe_df.qs` in a default argument; it now takes the
  shared table. The filter there already returns a fresh table, so no `copy()` is needed.

## Port progress

Each section is ported, run, and byte-compared against ms_final4 before the next starts,
so a divergence is attributable to one batch rather than found at the end across ninety
scripts.

| section | scripts | status |
|---|---:|---|
| `04_fitness_genomewide` (03 only) | 1 | done — 3 files identical |
| `05_variant_classes` | 15 | done — see below |
| `07_coding_biology` | 9 | done — 51 files, all identical |
| the rest | ~70 | not started |

`05_variant_classes`: 15 scripts (16 ported, then `03b` dropped — see above), 14 run. `09_auroc_vs_logistic_sensitivity.R` still
cannot run: of its three inputs, `07_coding_biology/02_missense_logistic_enrichment` and
`07_coding_biology/04_predictor_auroc` now exist, but `08_noncoding/04_predictor_by_class`
does not. Run it after the `08_noncoding` batch.

`07_coding_biology`: all 9 scripts, 51 output files, **every one byte-identical**. Three
files exist in ms_final4 that this tree does not reproduce, and should not —
`blosum_tier_rates.csv` (2026-06-03) and `plddt_tier_rates.csv` (2026-07-29) in
`03_missense_feature_enrichment`, and `predictor_auroc.csv` (2026-08-10) in
`03e_constraint_quartile_rates`, each months older than its directory's real outputs. No
current script writes any of them and nothing reads them: they are fossils of earlier
script versions, and `predictor_auroc.csv` specifically predates that analysis being
split out into its own `03g`. A minimal tree not reproducing them is the point.

The row-order risk recorded under `alignment_features.R` did NOT materialise here. All
five callers of `attach_alignment_features` aggregate before writing, so none was exposed
to ms_final4's sorting merge. The note stays — a later script that dumps per-variant rows
could still hit it.
Before `03b` was dropped: 56 of 64 output files byte-identical, with all 8 differences
being `03b`'s stochastic outputs and the two `03c` files carrying fields derived from them — the core-count issue above, which
reaches no number in the manuscript.

## Files here

    analysis_needed.txt         112 scripts to port
    analysis_droppable.txt       68 scripts that do not come over
    figures_needed.txt           30 figure scripts (live assemblers + their panels)
    results_dirs_consumed.txt    93 results dirs reachable from the manuscript
    port.sh                     the mechanical porter
