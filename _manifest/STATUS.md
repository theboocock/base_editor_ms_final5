# ms_final5 — where this is up to

Written 2026-10-20, rewritten 2026-10-22. Read this first; `README.md` beside it
explains the rules, this file says what is done, what is left, and what will bite you.

## State

| | |
|---|---|
| analysis scripts | **65** (from 180 in ms_final4) |
| figure scripts | 57 files — 24 drivers, 15 panels, 5 libs, `_setup` — producing 55 PNGs |
| results | **89 MB, 152 files** (was 139 MB, 271) |
| run order | PASSES — all 65 listed, all of `analysis/` listed, no forward dependencies |
| self-containment | PASSES — 131 files, no path escapes; 30 packages, all installed |
| dead weight | PASSES — every result file has a reader (152); every Rmd name is used |
| dead rows | PASSES — every stratum of every result table is quoted somewhere |
| knit | **exit 0**, 0 R errors, 0 unresolved citations, 3 `hc` marks (all expected), 9,342,567 bytes |
| frozen inputs | 18 files, 189 MB — 7 registry tables, every one with a reader |
| custom packages | installed from GitHub at pinned commits: `yeastannot` 92e20b6, `yeastedit` bb2ac0d — see `README.md` |
| git | 24 commits, first check-in 2026-10-21; **private remote `theboocock/base_editor_ms_final5`** since 2026-11-10 |

Re-verified 2026-11-10, after the enrichment harmonisation, the reference repair and
the ADE2 → ADE1 rename.

The tree builds end to end: `run_all.R` → 65 analysis scripts → PyMOL render → 24
figure scripts → the fourteen-tab workbook → `manuscript.Rmd`.

**The three `hc` marks are the floor, not a backlog.** Two are the provenance legend
demonstrating the marker; the third is the BE3 guide-library size cited from
@schubert_2022, fixed by the literature and emitted by no script here. `hc()` is the
knit-time alarm — a value falls back to it only when its table is missing — so a
**fourth yellow mark means a script did not run**.

`R/` no longer exists. Half of it was a byte-identical copy of a `yeastannot` function
that had simply never been exported; the other half went to `yeastedit`. The boundary
rule is in `README.md` under "The rule is about paths, not packages".

## Next steps, in order

The dead-row sweep that used to head this list is **done**, 2026-10-22: 13 tables, 99
rows and 3 whole files, and `check_dead_rows` now reports zero. What is left is small.

1. ~~**Two citation gaps of your own making.**~~ **DONE 2026-11-10.** `@despres_2020`
   and `@bloom_ackermann_2014` were both correct as transcribed — author list,
   journal, volume, pages and year all check out against Crossref. Both now carry a
   DOI.

   Checking them pulled the whole transcribed block with it, and **that is where the
   damage was.** All 21 Methods-only entries have been verified against Crossref:
   none had a DOI, eight author lists read "and others", `loegler_2024` was
   attributed to *Genomics* when it is *G3*, and **four entries were second copies of
   papers already in `references.bib`** — `hann_1991` declared twice under one key,
   and `loegler_2024` / `van_nues_2004` / `shen_2018_genome` duplicating
   `loegler2024population` / `vannues_2004` / `shen2018tempo` under different keys.
   Two of those pairs were BOTH CITED, `manuscript.Rmd` under one key and
   `METHODS.Rmd` under the other, so a combined bibliography would have listed the
   same paper twice. The copies are gone, `METHODS.Rmd` cites the surviving (richer)
   keys, and every citation in both files still resolves: 71 keys in `manuscript.Rmd`
   and 42 in `METHODS.Rmd`, none missing.

   **Nothing checks this.** Duplicate bib keys are a pandoc warning at most, and a
   duplicate under a *different* key is silent. Grep the title before adding an entry.

2. ~~**`yeastannot` and `yeastedit` are not under version control.**~~ **DONE
   2026-11-09.** Both are now git repositories pushed to private GitHub remotes
   (`theboocock/yeastannot`, `theboocock/yeastedit`), one commit each. What is still
   loose: `requirements.txt` documents `yeastannot` as an install-by-path dependency
   with **no version pin**, and now that there is a URL it could name a commit
   instead. Nothing in `_manifest/` will ever catch a drift there — it is outside
   this tree.

3. ~~**The carbon-source comparison lost an argument in the port.**~~ **DONE
   2026-10-26.** The gap was not a calibration step: the two coverage-matched GO
   enrichments had drifted apart from each other and from the Methods text. Fixed in
   three places — `09_gof_biology/07_panel_criterion_go.R` dropped `B_REFINE` from
   100,000 to 20,000 to match `12_replication/02_condition_pathway_enrichment.R`; a
   stale comment in 02 claiming GO:0051058 "rests on 5 genes" was corrected (that is
   the leaf-level count, under GOALL it carries 13); and the Methods paragraphs were
   rewritten to describe what the code does — BP **and** MF, no 10–300 size window,
   2,000 + 20,000 adaptive permutations, Benjamini–Hochberg stated.

   The rerun moved the opposing-effect results slightly: `n_bp_sig` 154→155,
   `n_mf_sig` 24→29, and the quoted *q* values by ≤0.003. `n_candidates` (76) did not
   change.

   **The pre-port Methods is `git show 89cdcbd:METHODS.Rmd`** — 1,151 lines, against
   276 now. Commit `4bddcd4` is the port. Use the git ref, not a scratchpad copy.

4. **Citation style** is author-year, not the submitted superscript numerals. James
   called that acceptable drift, 2026-10-22.

5. ~~**`freeze/` could only run on one laptop.**~~ **DONE 2026-11-10.** All eleven
   freeze scripts carried the same hardcoded absolute path to the pipeline
   repository, which meant the frozen tier was rebuildable on exactly that machine
   and nowhere else, and that the repository named a person's home directory in
   eleven places. The location now comes from `$MS_FINAL5_PIPELINE` or from
   `freeze/.pipeline_root` (untracked), resolved once in `freeze/_pipeline_root.R`,
   which stops with instructions if neither is set. `freeze/06_small_inputs.R` was
   re-run end to end afterwards: both outputs byte-identical.

   `check_selfcontained.R` scans `analysis/`, `figures/`, `_scaffolds/` and the root
   Rmds — **deliberately not `freeze/`**, which is the one place allowed to cross the
   boundary. That is why eleven absolute paths sat there for three weeks. Nothing
   will flag the next one either.

6. ~~**The `ade2` misnomer.**~~ **DONE 2026-11-10.** The gene is *ADE1*. Prose and
   plot labels were fixed 2026-10-19; the identifiers were left saying `ade2` on the
   argument that join keys are not reader-facing. Renamed now: the panel script
   (`fig3B_ade2_editing.R` → `fig3B_ade1_editing.R`) and its function, the output
   `ade1_red_white.csv`, the four `ade1_*` metric keys, `n_ade1_excluded`, and the
   comments in the checkers that used the old keys as worked examples. Both producing
   scripts were re-run and their tables are byte-identical to the old ones apart from
   the renamed keys; figure 3, `figS_platform` and the workbook were rebuilt; all
   four checkers pass.

   One name still says ade2 on purpose: `data/wetlab/ung1_ade2_red_white.csv`, which
   is what that superseded file was actually called. It is not read.

### The Methods are NOT short — checked properly, 2026-10-22

An earlier revision of this file claimed the port had dropped seven Methods topics
(platform optimization, the arrayed panel, the colony-formation assay, UNG1 dependence,
bystander annotation, cross-screen replication, the guide-level sensitivity analyses).
**That was wrong, and it was wrong by the same bug this tree keeps producing: the
comparison was made on section HEADINGS.** Anything ported under a different heading, or
folded into a neighbouring section, read as missing.

Where they actually are:

| claimed missing | actually |
|---|---|
| guide-level sensitivity analyses | **Supplementary Note 3**, 244 lines, titled "sensitivity of our results to guide-level features" — same six subsections, same order |
| bystander annotation | same note (it is the note's own key) |
| platform optimization | **Supplementary Note 1** |
| cross-screen / within-screen replication | stated inline in Results — `manuscript.Rmd:1786, 1791, 1795, 2078, 2082`, each with *r*, the named Pearson test and *P* |
| arrayed validation panel | stated inline — `manuscript.Rmd:1829-1835` |
| UNG1 dependence | **in `METHODS.Rmd`** — lines 37, 71, 119, 125, as prose inside Strains and Plate-reader |
| CRISPR-HDR validation screen | **in `METHODS.Rmd`** — its own section, line 105 |
| off-window activity | **in `METHODS.Rmd`** — ported as "Grouping cytosines by position within the gRNA" |
| oligo array design | **in `METHODS.Rmd`** as "Library design", and the better version: adds citations, the BsmBI/BsaI exclusion, the C-and-A requirement, live guide counts |

**Compare on content, never on headings.** The check that settled it: extract every
`###`/`####` subsection of `git show 89cdcbd:METHODS.Rmd`, strip inline R, and score each
one's vocabulary against `METHODS.Rmd` + the supplementary notes + the body prose. 45
subsections; everything above 80% is rephrasing. Only three fell below, and two are
explained:

- *Sensitivity of gene-level scores to guide-level features*, 73% — low because **the
  analysis does not exist in this tree**. It describes a per-gene fixed-effect
  regression score fitted with and without covariates; `grep` for it returns nothing in
  `analysis/`, `figures/`, `_scaffolds/` or either Rmd. The class-balanced score is the
  only gene score here. Nothing to restore.
- *Gene-level fitness scores*, 70% — rationale, not method: why the centring step, what
  the joint fit it replaced absorbed, the 5,146 genes called without it. The method is
  at `METHODS.Rmd:257`. Keeping the rationale is editorial.
- *Carbon-source comparison*, 80% — item 3 above, the only real one.

**And a section does not need to exist for the method to be documented.** James,
2026-10-22, on the galactose-pathway recovery test: *"i don't need a methods section to
describe looking up 6 genes i can just say what i did in the paper."* That test is live
(`manuscript.Rmd:2095-2100`, both arms, the a-priori split and all) and has no Methods
section, correctly. Judge a topic by whether the reader can reconstruct it from
somewhere, not by whether `METHODS.Rmd` has a heading for it.

## The goal

ms_final5 is the public, reproducible tree: **only analyses that appear in the text or
the supplement**, able to run end to end for someone who has never seen the pipeline.
`ms_final4` is the source and stays untouched.

The test for inclusion is not "is it in run_all.R" and not even "does something read
it". It is: **does a number, figure or table a reader sees depend on it.**

## Record of what was broken, and how it was found

Everything below is HISTORY, kept because each entry explains why a check exists.
Nothing in it is currently broken: the five checks in "How to check the tree" all
pass and the knit is clean. Read it for the failure modes, not for the status.

### What was broken, 2026-10-20 to 2026-10-22

### The whole-tree consistency scan, 2026-10-22 — and what five false alarms taught

Run after the gene-table collapse, over everything the four checkers do not cover. Two
real findings; the rest of the tree came back clean.

**1. `randomer_guide_df.qs` had no reader.** 16 KB, registered in `load_frozen.R`,
produced by `freeze/01`, consumed by nothing. The analyses that discuss randomers select
them out of `guide_universe` on `chr == "rndmer"` / `CONSEQUENCE == "randomer"`, so the
36-row table was never asked for. Removed from the registry, the freeze loop and
`_manifest/port.sh`'s translation regex (which also still mapped the deleted
`cbe_gene_stat`). **Not to be confused with `randomer_guides.qs`**, a character vector
from `freeze/06` that `figures/supp/figS_guide_model.R` reads by path, and which stays.

**2. The figure renumbering was half-applied.** `run_all.R` renamed three scripts so each
is named for the figure it writes. The rename reached the filenames and the `out=` calls
but not the headers:

| script | `## Out:` claimed | compose() var | actually writes |
|---|---|---|---|
| `figures/main/figure3.R` | `supplementary/figS_ung1.png` | `figS_ung1` | `figure3.png` |
| `figures/main/figure4.R` | `figure3.png` | `figure3` | `figure4.png` |
| `figures/main/figure5.R` | `figure4.png` | `figure4` | `figure5.png` |

`figure5.R` also introduced itself as *"the ONLY script that builds Figure 4"* and pointed
at `figure4_panels/` while writing `figure5_panels/` (`compose()` always writes
`<out>_panels/`). Eight `## Run: source(...)` lines across main and supp still named the
old flat layout; one pointed at `figS_ung1.png`, which is not on disk. All corrected, and
each `Run:` line now names its own file. Verified by re-running the three scripts: **all
nine PNGs byte-identical**, so nothing but comments moved.

**WHAT THE SCAN ACTUALLY TAUGHT: five of the alarms it raised were false, and every one
came from matching a string instead of reading the code.**

- `array_manifest.qs` looked unread — it is served under the registry name `manifest`.
- Ten frozen files looked unread — all ten are read by full basename, not by stem.
- `figure5.png` looked to have no producer — `figure5.R` builds the path via
  `compose(out = "figure5")`.
- Nineteen supplementary drivers looked unlisted in `run_all.R` — they are globbed with
  `list.files("figures/supp")`.
- My own `for n in $NAMES` matched everything, because **zsh does not word-split an
  unquoted variable**. That one is a recurring tax in this tree; use `while read -r`.

Both genuine findings came from reading code. **Every false one came from a literal
match.** Together with the shadowed promise below, that is now the dominant failure mode
of auditing this tree — and it has produced a wrong answer at least nine times in three
days. Budget for it: a string match is a way to find candidates, never a way to conclude.

**What the scan confirmed clean:** all four checkers; no other shadowed promises (the two
`cbe_df <- data.table::copy(cbe_df)` force the promise on the right-hand side first, which
is safe); every `source()` target and literal data path resolves, the eleven apparent
misses being every one inside a comment; all 24 manuscript images base64-embedded with
none broken; `run_all.R` covering every figure script; `figure1–5.R` writing `figure1–5.png`
in step with `main_figs <- c("screen","scr1","ung1","condition","mating")`; and
`load_frozen.R`'s "162 MB across eight files" exactly right.

### The gene-table collapse, 2026-10-22 — four tables, one reader, and a shadowed promise

`data/frozen/` carried four gene-level score tables. **One was read.** The other three had
survived every checker in this directory, because the thing that killed them is invisible
to all of them.

| file | rows | what it actually was |
|---|---|---|
| `cbe_gene_stat_joint_ms3.qs` | 5,947 | **live** — the `gs` in both 09_gof_biology scripts, both quoted in `manuscript.Rmd` |
| `cbe_gene_stat_joint.qs` (freeze/01) | 5,960 | never opened on any run |
| `cbe_gene_stat_joint_ms3_cov.qs` | 5,947 | read only to print a count in a startup `message()` |
| `cbe_gene_stat.qs` | 6,179 | appeared only in `load_frozen.R`'s registry |

**THE FAILURE MODE: A PROMISE ASSIGNED OVER BEFORE IT IS FORCED.** `load_frozen.R`
registers each table with `delayedAssign`. `_scaffolds/gene_score.R` then did a plain
`cbe_gene_stat_joint <- qs2::qs_read(.GENE)` — which *replaces* the promise rather than
forcing it. Both consumers sourced the scaffold (`09/02:48`, `09/03:35`) long before
touching the object (`:207`, `:129`), so freeze/01's file was never read. Its own header
claimed "11 readers". Every one of those eleven was shadowed.

No checker in `_manifest/` could see this. `check_deadweight` asks whether a file has a
reader; this file had eleven by name. The name was simply bound to a different table by
the time anything looked. **A grep for readers cannot see a shadowed promise** — the only
thing that settles it is sourcing both files and reading `nrow()`:

```
[load_frozen] 9/9 frozen tables available, loaded on first use
[gene_score] 5947 genes, 1310 at FDR < 0.05
rows in cbe_gene_stat_joint after both sources: 5947
```

No `[load_frozen] cbe_gene_stat_joint` line. The promise was discarded unforced.

**It was also a live trap, not just dead weight.** One name served two tables thirteen
genes apart, and which one you got depended on whether you had sourced a scaffold. Any
new script using `cbe_gene_stat_joint` without it would silently get the other table,
with `load_frozen.R` advertising it as "joint gene-level scores" and nothing saying
otherwise.

**What changed.** `freeze/04` now writes the survivor as `cbe_gene_stat_joint.qs` (a new
`as =` argument lets the frozen name differ from the pipeline's `_ms3` cache name);
`freeze/01` no longer writes either gene table; `load_frozen.R` lost the `cbe_gene_stat`
entry; `_scaffolds/gene_score.R` is **deleted** and its six `source()` calls with it —
four of those six scripts referenced nothing from it at all.

`freeze/04`'s header had already asked for this audit — *"If the 09_gof_biology audit
clears those two, this pair and the gene_score.R scaffold can both go"* — and guessed it
backwards. Those two scripts are exactly the ones that need the table. The scaffold went;
the table stayed.

**Verification, in the order it was done.** Snapshot the two consumers' five output files
→ re-run all six affected scripts → all five byte-identical, and `git status results/`
empty, so the other four were unchanged too → `freeze/04` re-run from the parent cache
reproduces both its outputs byte-identically → all four `_manifest` checkers pass →
knit exit 0, 0 R errors, 3 `hc` marks.

The knit came out 9,340,593 bytes against the 9,340,576 recorded above it, so the
pre-change tree was stashed and knitted on the same inputs: **also 9,340,593, byte-identical
to the post-change knit.** The 17 bytes predate this work; the change moves nothing in the
manuscript. Two consecutive knits are byte-identical, so the render is deterministic and
that comparison means what it looks like.

Cost: ~820 KB. That is not why it was done — one name now means one table.

### The row trim, 2026-10-22 — what was retired, and the one number it corrected

13 tables, 99 rows, 3 whole files. Commits `3974ab3` and `b76d7da`; everything named
here is recoverable from git. **Four results were retired that were real analyses, not
housekeeping** — if any of them is wanted back, this is the list:

- the **edit-completeness-by-burden trend** (`11_validation_panel/10`, 24 rows → 7). The
  by-burden analysis the script was *named for* was read by nothing; the script is now
  `10_edit_completeness.R`.
- the **IPL1 alternate-guide / W33 / Q148 detail block** (`09_gof_biology/05`, 22 rows →
  2). The other 20 were written for a supplementary note, "repguide", that exists in
  `ms_final4` and was never ported here.
- the **UNG1 "missense exceeds every stop" mechanism numbers** (`12_replication/06`, 24
  rows → 8).
- the **BE3-vs-Cas editor cost**, same script — and that block **could never have run**:
  its input was never vendored, so its `file.exists()` was always FALSE and the script
  printed a message and carried on.

Two scripts were broken outright and are now fixed. `12_replication/03_coupled_crispr.R`
read a `replication_by_tranche.csv` that **no script writes**, so it could not run at
all. `09_gof_biology/05_ipl1_stop_codons.R` hardcoded the kinase bounds as
`c(104L, 355L)`; it now reads them from `04_protein_domains`.

**One number in the paper changed.** `05_variant_classes/01_class_severity_stats`
emitted `interaction_chisq` and `interaction_df` from the RAW fit and `interaction_p_cov`
from the ADJUSTED one, and the prose presented all three under "remained significant
with the covariates entered". All three now come from the adjusted fit `A`, and the
**χ² reads 1386.2 where it read 1255.3**. This is the failure mode to watch for in any
key/value table that emits both a raw and an adjusted fit: nothing in the file says
which row came from which model.

Deleted outright, for being provenance rather than results: `agreement.csv`,
`cch_internal_windows.csv`, `discrepancy_vs_covariates.csv`, and the
`n_replicated_also_be_sig` self-consistency row (now a `stopifnot`). `agreement.csv` is
worth one note — it reported **109 joined / 58 replicated against the tree's 108 / 57**,
because it was a verbatim upstream import computed before COP1's duplicate row was
dropped. A vendored number and a recomputed one disagreeing by exactly one row is what
that looks like.

### 5 escaping paths, 3 files

(The two `.ab1` files each report both the joined absolute path and its
`data/sanger/ab1` tail, which are one escape — so 9 distinct inputs remain.)

The mechanical ones are **cleared** (2026-10-21). `02_offtarget_confound` now reproduces
ms_final4 byte for byte, which closes the silent `ot_loose = 0` failure `freeze/04`
documents. What is left all needs data this tree does not carry yet:
- `data/cache/guide_efficiency_model_result.qs` (59 MB) + `crispr_tool_scores.csv` (88 MB) — `03_yeast_grna_model/02_efficiency_model_auroc.R`
- `data/foldx/uniprot_orf_map.tsv`, `data/interpro/yeast_uniprot_domains.tsv` — `09_gof_biology/04_protein_domains.R`
- `data/3000/output_multi_allelic.vcf.gz` — `10_natural_variants/08_clean_edit_validation_targets.R`

### The checker was blind to a multi-line `file.path()` — fixed

`figS_ipl1_traces.R` read its trace cache from `ms_final4/results/` through

    fig_ipl1_traces <- function(cache = file.path(
          "ms_final4", "results", "12_validation_panel", ...

and the check reported 25 escapes and not this one. The single-line joiner `freeze/04`
prompted never fired: the opening line holds no literal and no continuation line holds a
slash, so every line was skipped twice over. `check_selfcontained.R` now glues a call to
its continuation lines first. **Re-run it after any change to that file** — the count
went 25 → 26 the moment the hole closed, and that 26th was real.

Two more escapes were only ever caught by the absolute `ROOT` literal sitting beside
them, not by the path itself: `11_sanger_chromatograms.R` (ms_final4 numbering) sourced **ms_final4's**
`figures/_setup.R` and wrote its supplementary PDF into **ms_final4's** `figures_final/`,
both through `file.path(ROOT, ...)`, which the joiner leaves alone because the first
argument is a variable. Anything built on a variable root is still unchecked.

### Where the chromatograms now go

`09_sanger_chromatograms.R` writes its per-target PNGs to
`figures_final/supplementary/chromatograms/` instead of ms_final4's `plots/`, beside the
`figS_sanger_traces.pdf` they compose — together they are the `sanger_traces.zip` the
supplement offers at `manuscript.Rmd:3261`. Its trace cache moved to
`results/11_validation_panel/05_sanger_genotyping/traces/`, which is what `figS_ipl1`
panel C reads.

### Seven diagnostic plots were dropped, not repointed

`08_stop_vs_missense_sign` (2), `07_sanger_report` (3) and `08_sanger_vs_survival` (2)
each ended in a ggplot block writing PNGs into ms_final4's `plots/`. No figure in the
registry and no line of either Rmd reads any of them; the manuscript takes only the CSVs,
and `fig5B_stop_vs_missense` / `figS_validation` panel D draw their own versions. Under
the inclusion test the blocks go. Nothing downstream used the objects they built. They
are recoverable from ms_final4 if any turn out to be wanted.

### ~~6 producers are missing~~ — ported back 2026-10-21

All six are in the tree and byte-verified. Two needed data vendoring (`data/external/pdb/2v3c.pdb`,
`data/external/srpdb/srp54_ali.fasta`), one needed a package (below), and one was a
Python script, not R.

### Two files were missing that NOTHING reported

`analysis/11_validation_panel/validation_panel.tsv` was absent while **three live scripts
read it**, and `_primer3_design.py` likewise. The self-containment check could not see
either: it tests that paths do not *escape*, never that in-tree paths *exist*. It now
checks committed inputs for existence too, and that immediately found a third problem —
`figS_gene_level_repro.R` still named `03_gene_reproducibility_numbers.R` in its `ms_read`
provenance hint, a casualty of the 06_gene_level renumbering. Exactly the rename trap
below, surviving in the one place that is a label rather than a path.

### openxlsx is out of the tree

Three workbook writes across `01_guide_estimates` and `02_primer_design` were bench
hand-offs — IDT order sheets and a formatted copy of tables that ship as CSV beside
them. Read by no script and by neither Rmd. Dropping them removes an R dependency from
the public tree.

### ms_final4's `survival_vs_screen.csv` is stale — ms_final5 is right

One cell differs: `flag` for CYR1. ms_final4 says "2 plates pooled at the count level";
ms_final5 says "". That string does not occur anywhere in today's `editing_survival.csv`,
and 05 only passes `flag` through from it. The dates settle it — 04's output was
regenerated 2026-10-13, 05's output is from 2026-10-08 and was never re-run. **Do not
"fix" this to match ms_final4.**

### `primer3_panel` is now a separate package

`analysis/11_validation_panel/_primer3_design.py` was a private sidecar inside one
analysis folder, invoked through one hardcoded absolute miniforge interpreter — the
single line in that script that could not run on another machine. It is now
**`baseeditor/primer3_panel`**, pip-installable, with a `primer3-panel` console script
and five tests. ms_final5 treats it as a hard dependency with **no vendored fallback**
(James's call): one source of truth, nothing that can drift.

    pip install -e <path to baseeditor>/primer3_panel
    # if it lands somewhere off PATH:
    MS5_PRIMER3=/path/to/bin/primer3-panel Rscript analysis/11_validation_panel/02_primer_design.R

Output is byte-identical through the packaged worker. It belongs in `requirements.txt`
when that gets written (step 6), alongside primer3-py.

`08_render_interface.py` stays in `analysis/`: it is a driver that renders a figure, not
a reusable worker.

### `guide_tally_summary.csv`: RESOLVED 2026-10-21 — it came from nobody

11 MB, read by `figS_screen_design` panels B and C, and **written by no script in any
tree**. Searched ms_final, ms_final2, ms_final3, ms_final4 and the pipeline: the name
occurs only in the two scripts that READ it. Summarised once by hand and committed as a
result — the second instance of the `09_class_balanced_gene_score` pattern.

`freeze/12_guide_tally.R` now rebuilds it **byte-identically**.

What it actually is: `data/121725_BE/CBE_longdata.qs` is a NAMED LIST of 353,268
data.tables, one per guide, keyed `<gRNA, barcode>` with `value` (UMIs), `t`
(0/24/48/72/96) and `tot`. One row of the CSV per list element:

    n_barcodes = uniqueN(barcode)      t0_umi = sum(value[t == 0])      total_umi = sum(value)

**The source IS the post-filter table** — the per-guide data the Poisson fits consumed —
so the freeze only aggregates and never re-derives min30/min3. That is exactly the trap
ms_final4's comment warned about ("would answer a different question"), and it does not
arise.

**Legacy `qs`, not `qs2`.** `qs2::qs_read` refuses the file outright and the read takes
~4 minutes. That is the one reason `qs` is in `requirements.txt`.

The freeze hard-asserts the published check — barcode median **28**, IQR **24-33** — and
refuses to write if it moves, because those numbers are printed straight into panel B.

### PPM1 is NOT pooled, and should not be (confirmed 2026-10-21)

Four runs, and they do not measure one quantity:

| run | est | 95% CI | n | |
|---|---|---|---|---|
| aug24 | 13.15 | -22.63 to 48.93 | 3 | n.s.; transformed pools, not an isolate |
| **sep30** | **9.48** | **4.56 to 14.39** | **10** | **the reported run** |
| oct02 | 20.43 | 14.95 to 25.91 | 10 | |
| oct03 | 37.53 | 32.03 to 43.02 | 10 | **bad run** |

sep30 and oct02 have **non-overlapping** intervals. Pooled: 20.6 (6.72-34.47),
**I2 = 95.5%**, p_het 2e-14 — essentially all variance is between runs. Two further
reasons never to print the pooled figure: it **includes oct03**, the rejected run, which
is its largest upward contributor; and it moves the claim from +6.6 to +14.3 %/gen on the
screen's scale. Dropping the two weak runs does not rescue it — sep30 and oct02 still
disagree.

`figS_plate_reader` **overrides** PPM1's and UNG1's aug24 rows with sep30. BEM2 was never
re-run, so it stays on aug24 (3 clones, +10.60, 7.44-13.76, P_adj 0.0028) and clears the
replication criterion there. PPM1 clears it only on sep30; on aug24 its interval spans
zero.

### UNG1: two different experiments, both used correctly

- **`UNG1 M13I`, the edited variant** -> `figS_plate_reader`, sep30 +2.68 (-1.03 to 6.40).
  **Fails** the replication criterion on every run, which the panel states outright. Its
  four runs are mutually consistent, so the no-pooling argument is specific to PPM1.
- **`ung1`-delta deletion vs BE3 with no guide** -> `06_ung1_editor_cost`, printed at
  `manuscript.Rmd:2504-2506`: galactose (editor ON) **+9.81 %/gen** (3.91-15.71,
  P 0.0060), glucose (editor OFF) +0.39 (-3.04 to 3.83, P 0.79), n 5.

The section's claim rests on the DELETION, not on M13I, and only the deletion reaches the
prose. Nothing UNG1 was lost in the rewrite.

### Plate-reader: DONE 2026-10-21 — vendored, 6 runs, 254 KB

`data/external/plate_reader/results/<run>/`, mirroring the package layout so `PLATE_DIR`
points straight at it (and still overrides). 254 KB against 52 MB of whole run
directories or 150 MB for the project's `results/`.

| run | files | why |
|---|---|---|
| `be_validation_sep19` | `well_metrics` | 06 -> `scr1_wells.csv` -> **fig2 panel C** |
| `be_validation_sep19` | `stats_contrasts` | 08 -> the pooled table |
| `be_validation_aug24` | `stats_contrasts`, `well_metrics` | 08 -> pooled table + `wells.csv` |
| `be_validation_sep30_by_genotype` | `stats_contrasts` | 11 -> `per_run.csv` -> `figS_plate_reader` |
| `be_validation_oct02_by_genotype` | `stats_contrasts` | 11 -> the heterogeneity record, below |
| `be_validation_oct03_by_genotype` | `stats_contrasts` | 11 -> same |
| ~~`cbe_control_gal`~~ | — | **DROPPED**: `be3_cost_*` printed nowhere, `be3_cost_wells.csv` read by nothing |

**I changed my mind about oct02/oct03, and the data proved it right.** I had them as
DROP because no printed number depends on them. But script 11's pooled block exists so
"the heterogeneity that motivated reporting one run stays computable" — the I² across
four runs IS the documented basis for quoting sep30 alone. A methodological
justification is a use. For 19 KB it stays auditable, and carrying them is what let me
show the decision still holds after the upstream refit below.

**THE UPSTREAM PACKAGE HAS MOVED SINCE ms_final4.** Two schema changes and one refit:

- `stats_contrasts.csv` now carries only `growth_vs_control_pct` and `mu_geom`. There is
  **no `auc_vs_control_pct`**, and `summary_by_strain.csv` has lost `lag_h_mean` and
  `od_max_mean`. 06 and 08 both broke on it.
- **aug24 was refit.** PPM1 reads 13.15 %/gen where ms_final4 has 17.20; UNG1's SE moves
  4.03 -> 1.54. sep30, oct02 and oct03 are byte-identical.

Every **reported** number survived: `ppm1_pct` 9.478, every CI, P, n, and all `ung1_*`
unchanged. Only the three pooled summaries moved (I² 95.47 -> 95.52, pooled 21.39 ->
20.60, p_het 2.75e-14 -> 1.97e-14) and they say the same thing.

**06 lost its contrast table.** It reported AUC, not rate, to work around a lag artefact
on SCR_1. That block is gone: the metric no longer exists upstream, `scr1_strains.csv`
was loaded by `fig2C` and never used (its own comment says so), `numbers.csv` fed `scr1v`
whose helper is never called, and AUC is not the reported metric anyway. `scr1_wells.csv`
— the live output — is byte-identical. **If the SCR1 AUC sentence is ever restored it
cannot be rebuilt from the current package**; plate_reader_analyses would have to emit
that contrast again.

**08 lost its `auc` column** for the same reason; `correlations.csv`, `numbers.csv` and
`wells.csv` are all byte-identical, and `plate_vs_screen_pooled.csv` differs by exactly
that one dropped column.

**10 lost `be3_cost_*`** with `cbe_control_gal`: 11 keys gone, **no shared key changed
value**, `ade1_red_white.csv` (then `ade2_`, renamed 2026-11-10) and `ung1_vs_be3_wells.csv`
byte-identical. Its colony
input is now `freeze/08_plate_imaging.R` — 3 of 28 columns, 1.6 MB -> 74 KB, one colony
per row so the Clopper-Pearson intervals are still computed inside the tree.

### Glucose arm: DONE 2026-10-21 — and NO, it is not in `cbe_df`

James asked. It is not: `cbe_df` carries the galactose (discovery) estimates, and its
only glucose-ish columns — `costanzo_gal_fitness`, `gene_gal_2pct_log2_mean_fpkm` — are
external annotations, not screen measurements. The glucose arm is a **separate per-guide robust
Poisson refit** (the `fRP` in the filename), and `12_replication/01_carbon_source_comparison.R`
is the only reader.

`freeze/09_glucose_arm.R`: **19.6 MB and 14 columns down to 8.7 MB and 5**, 339,405 of
351,932 rows. All 20 output files **byte-identical**, and it unblocked `figure4` and
`figS_gal_condition`, both byte-identical too.

**2026-11-11: the source is now the UNFILTERED glucose refit.** The shipped fit was
made from a count table put through a barcode-promiscuity filter (min.share 0.51) that
neither CBE screen had. `freeze/09` now reads `CBE_GLUafterGAL_unfiltered_RP.csv`,
rebuilt from the raw `CBE.umiCountTable.qs` (screenfit `make glu_unfiltered`): 339,506
rows, 5 columns, 8.6 MB. Condition-dependent 418 -> 468, galactose-specific 192 -> 239,
glucose-specific 165 -> 161, Ras term 9 -> 11, r_arms 0.42 -> 0.44. The byte-identity
above is to the old, filtered fit. Review: `baseeditor/reports/glucose_promiscuity_2026-11-10/`.

**Same day: gene-level condition tests restricted to PROTEIN-ALTERING variants** (missense +
nonsense), hits and background alike: the pathway enrichment (02), the per-gene burden
test (01, `gene_burden.csv`) and panel 4B. The unfiltered fit had made IRA2 V1849V
(synonymous, likely a bystander) a highlighted Ras variant. Ras term 11 -> 10 variants,
P_adj 0.002 -> 0.001; GAL burden bound 4.5e-6 -> 1.6e-6; glucose-specific significant terms
67 -> 103. The class-balanced gene scores were already coding-only. Methods now describes
the burden test, which the Results quoted without one.

**2026-11-11: noncoding variants assigned to the nearest CDS, and the main table comes
from the manifest build.** freeze/01 now reads cbe_df and cbe_full_export from
base_editor_manifest/build/out/ (`make main`, pinned yeastannot/yeastedit/screenfit,
fresh caches; identical() to the Oct 22 split rebuild) instead of 2025_jan's July 29
cache. The only change to the tables is yeastannot's noncoding assignment rule (nearest
CDS, not nearest gene body): 13,625 noncoding rows change gene, 20,180 change subclass, no
coding row changes. No significance call in the text flips, raw or with covariates.
**To revert:** the last commit before the switch is tagged `pre-noncoding-cds-rule`
(b89f17c). `git revert` the switch commit, then `Rscript freeze/01_session_tables.R`
(rebuilds data/frozen from the July cache, which is untouched) and `Rscript run_all.R`.

Two things the reduction had to get right, both asserted in the freeze script:

- **The 980 non-targeting controls must survive.** 02b's galactose side is cbe_df's
  variant-representative guides PLUS `rguide_df` — the rguides are the null the
  calibration reads. Keying the row filter on cbe_df alone would have dropped them and
  the calibration would have quietly lost its null. The script stops if fewer than 900
  come through.
- **The shipped FDR is deliberately NOT carried.** 02b recomputes it with
  `p.adjust(p_glu, "BH")` over the common-support set it is about to classify, which is
  a different family from the whole-arm FDR the file ships. Freezing the shipped column
  would invite someone to use the wrong one.

The row restriction is lossless because 02b's merge is an INNER join on `guide`: a
glucose row whose guide is absent from the galactose side never survived anyway.

### Coupled CRISPR: DONE 2026-10-21 — 4 files of 7, 52 KB

`data/external/coupled_crispr/results/be_replication/`, `COUPLED_DIR` pointing at it.
All 7 produced files **byte-identical**; `figS_hdr` and `figS_volcano` both built
byte-identical too.

ms_final4 imported three more tables and two PNGs, none of them read:
`agreement_by_window.csv` and `arbiter_predictor_correlations.csv` reach nothing at all,
and `replication_by_tranche.csv` is **overwritten by the script itself** (the tranche
bookkeeping fix) before it is read back, so the imported copy never survived. The two
PNGs are the upstream project's own renders; this tree draws its panels from
`cch_vs_be_per_variant.csv`, which is the only way figure and table cannot disagree.

### Sanger traces: DONE 2026-10-21 — 152 of 192, 32 MB

`data/external/sanger/ab1/<run>/`. The 40 left behind are exactly the ones
`05_sanger_genotyping.R`'s `EXCLUDE` rules drop anyway: all 16 of `sep1526` (IPL1 only,
entirely superseded) and 24 of `sep1426` (SSD1, IPL1, POL31). **Verified both ways** —
06 run against the full 192 and against these 152 gives byte-identical `sample_sheet.csv`,
`qc_reads.csv` and `per_position.csv`. The EXCLUDE rules stay in the script although they
now match nothing: they are the record of why those traces are absent.

These are reader-facing. The supplement offers `table_S8_sanger_traces.zip` with "a
manifest linking every trace to its row"; the rows are in `per_colony_calls.csv`, so the
traces that have rows are exactly this set, and `12_trace_archive.R` selects them by
resolving each row back to its file.

Downstream: `06` (8 files), `10_edit_completeness_by_burden` (3) and `08`'s
`correlations.csv` all **byte-identical**. (That script is now `10_edit_completeness.R`
— renamed 2026-10-22 when the by-burden analysis it was named for turned out to be
read by nothing.)

**`08`'s `sanger_vs_survival.csv` differs, and ms_final4 is the stale one again.** The
column is `n_unresolved`: 0 here, 2/1/7 there. `07_sanger_report.R`'s own header records
that the unresolved category was **split in two on 2026-10-09**; ms_final4's file is
dated 2026-10-08. It predates the change by one day. The manuscript reads only
`correlations.csv` from this script, which matches.

**A name collision from the figures restructure.** `09_sanger_chromatograms.R` reads a
`panel` table, then sources `figures/_setup.R` for `add_variant_label()` and
`name_scr1()` — and that file defines `panel()`, the helper that resolves a panel script
by name. Sourcing it into the global environment shadowed the table with a function and
the merge died with "cannot coerce class function to a data.frame". The local is `pnl`
now. Worth remembering: any analysis script that sources `figures/_setup.R` inherits
`panel`, `lib`, `compose` and the rest into its namespace.

### Guide model: DONE 2026-10-21 — 148 MB to 2.9 MB, and AUROC dropped (James called it)

`freeze/11_guide_efficiency_holdout.qs`. ms_final4 read two pipeline caches —
`guide_efficiency_model_result.qs` (59 MB, the whole fitted result) and
`crispr_tool_scores.csv` (88 MB) — to use four columns of one and three of the other,
for the 10% holdout only.

**AUROC is gone.** Nothing read `auroc.csv` — not the figure, not either Rmd; the only
occurrence of the name is a *comment* in `manuscript.Rmd` pointing at the script. The
paper quotes AUPRC, which is the right call anyway at a 3.45% positive rate: AUROC's
no-skill baseline is 0.5 whatever the prevalence, while AUPRC's baseline IS the
prevalence. Dropping it also removed the only thing that needed `res$xgb_all$roc`.

**The script was renamed to match its output.** It was `02_efficiency_model_auroc.R`
writing its live table to `02_efficiency_model_auprc/` — and that output path is a
stable identifier both `manuscript.Rmd` and `figS_guide_model.R` hardcode, so the file
moved to the path, not the other way round. `run_all.R` and the manifest updated in the
same step.

**`03_top_features.R` was never ported at all**, and `figS_guide_model` reads its
`xgb_top_features.csv`. Now in, narrowed to that one output — its other four
(`lr_top_features`, `overlap_top15`, `xgb_shap_direction`, `manuscript_features_audit`)
are read by nothing.

**The SHAP sample had to move into the freeze.** ms_final4 drew
`sort(sample(nrow(features_all), 20000))` under `set.seed(1)` over all 351,185 rows.
The same call against a subset draws a DIFFERENT set, so reproducing it downstream is
impossible once the frame is reduced: the sampling happens in `freeze/11` against the
full frame and the 20,000 sampled rows travel with the booster. 1.3 MB + 0.2 MB.

`auprc.csv`, `xgb_top_features.csv`, `recovery_and_depletion.csv` and
**`figS_guide_model.png` all byte-identical.**

`01_recovery_and_depletion.R` needed the usual two repairs on the way:
`cbe_full_export$df` -> `guide_universe`, and an explicit `library(dplyr)` — ms_final4
got `%>%` from `devtools::load_all()` via `load_data.R`, which this tree does not have.

### 3000-genomes VCF: DROPPED ENTIRELY 2026-10-21 (James called it)

`freeze/05_population_zygosity.R` already existed to sever this, and says so in its own
header: *"After this runs, nothing here needs it."* The repoint was never finished.

- `08_clean_edit_validation_targets.R` shelled out to bcftools to dump
  `zygosity_all_population.tsv`. Its one live consumer was `01_purifying_selection`'s
  homozygote-count block; everything else it wrote (`clean_validation_targets_*.csv`) is
  read by nobody. **Dropped.**
- `09_candidate_summary.R` — four outputs, read by **nothing** but `run_all.R`. **Dropped.**
- `01_purifying_selection.R` now reads the frozen `population_zygosity`. All **8 outputs
  byte-identical**, and its own unread `purifying_selection.{png,pdf}` render went too.

**The trap: use `AC_Hom`, not `n_hom`.** The frozen table carries both — `AC_Hom` counts
ALLELES in homozygotes, `n_hom` halves it to an ISOLATE count. `01` has always used the
allele count. Reaching for the convenient-looking `n_hom` would have silently halved a
published number.

### STE7/STE11 domain track: never drawn (James called it)

`04_protein_domains` was pulling three genes for a MAPK-module domain track the
manuscript does not carry. `figure5` is the cascade schematic plus stop-vs-missense and
calls **nothing** from `figures/_lib/tracks.R`, though it sourced it; the only caller of
`fig5_protein_track()` is `figS_ipl1.R`, for IPL1 alone. Narrowed to IPL1 (1 row of 5,852
and 1 of 6,068 in `freeze/10`), dead `source(lib("tracks"))` removed from figure5, which
still builds byte-identical.

**`fwrite` quietly destroyed the domain names.** The UniProt export stores
`/note="Protein kinase"` UNQUOTED; fwrite's default quoted the field and doubled the
inner quotes, fread did not undo it, and 32's `/note="([^"]*)"` matched the empty string
between a doubled pair. Coordinates right, every NAME blank. `quote = FALSE` plus a
round-trip assertion now.

### figS_ipl1 differs from ms_final4, and ms_final5 is right

Panel A labels: `W33*`/`Q146*` here, `W33stop`/`Q146stop` there. The shorter strings
shift the layout, which is why the whole figure reads as doubled in a diff. The
manuscript prose and this figure's own caption both use `W33\*` — ms_final4's panel
disagreed with its own caption.

### figure2 panel B was NOT REPRODUCIBLE

`fig2B_class_effects.R` used `geom_jitter()`, which draws from the session RNG and takes
no seed argument. **Two consecutive runs of `figure2.R` produced different PNGs.** Every
other jittered panel in the tree already passes `seed = 1` (`fig2C`, `fig3A`,
`figS_ipl1_growth`) and `fig5B` uses deterministic `geom_quasirandom`; this was the only
one. Now `position_jitter(..., seed = 1)`, and two runs agree.

It will never match ms_final4's figure2 byte-for-byte — that cloud came from whatever RNG
state that session happened to hold, which is the defect, not the baseline.

### Figures: 20 of 24 build; 18 byte-identical, 2 explained

    identical (18): figure1 figure3 figure4 figure5 figS_bystander
                    figS_effect_distribution figS_external figS_gal_condition
                    figS_hdr figS_library_design figS_offtarget figS_platform
                    figS_power figS_predictor_auroc figS_ptc_position
                    figS_reproducibility figS_scr1_conservation figS_volcano
    figure2         differs by design -- the jitter is seeded now, ms_final4's was not
    figS_gene_level differs by ONE pixel; it was identical on an earlier build, so this
                    is antialiasing at a single edge, not content
    blocked (4):    figS_validation   -> Sanger .ab1 traces
                    figS_ipl1         -> 09_gof_biology/04_protein_domains (FoldX/InterPro)
                    figS_guide_model  -> 03_yeast_grna_model/02_efficiency_model_auprc
                    figS_screen_design-> guide_tally_summary.csv

Every one of the eight is blocked on **data, not code**. PNG rendering through ragg is
otherwise deterministic, which is what made the hexbin and jitter findings possible.

**A MISSING PACKAGE EMPTIED A PANEL AND THE BUILD SAID OK.** `hexbin` was not installed.
`geom_hex()` loads it at draw time, and ggplot2 downgrades the failure to a *warning* —
so figure1 saved with panel B completely blank and the sweep reported success.
figS_reproducibility panel A went the same way. **Nothing short of comparing the PNG
would have caught it**: no error, no missing file, correct dimensions, correct axes,
correct `r = 0.68` annotation, no data. Installing hexbin made three figures go from
differing to byte-identical. `hexbin` is named nowhere in the tree, so the requirements
scan could not find it either — see the note in `requirements.txt`.

Seven code faults were fixed to get here, all port or rename damage: `.MS_ROOT` for
`.MS5_ROOT` in six files; a `TMPA_scr1_strains` placeholder from the panel renumbering;
two figures still expecting the scR1 constants at the top of `fig2D_scr1_map.R` rather
than in `_lib/scr1.R`; `figS_gene_level.R` sourcing a panel that no longer exists; two
double-writes into a `plots/` dir this tree lacks; a dead `scr1_strains.csv` read in
`fig2C`; and `figures/art/` missing two of its three BioRender panels.

### A failed figure used to leave a PNG behind

`ggsave()` creates the file and only then evaluates its `plot` argument, so
`ggsave(path, figS_gal_condition())` left a blank 2580x750 PNG whenever the panel
errored — a failed figure that looks built, and that a comparison loop would happily
compare. Fixed by forcing the plot first. It was the only site in the tree.

## How to check the tree, cheaply

Five checks in `_manifest/`, none needing a run except the last two:

    Rscript _manifest/check_selfcontained.R     # no path escapes; inputs exist; deps resolve
    Rscript _manifest/check_run_order.R         # listed == on disk; no forward deps
    Rscript _manifest/check_cut.R A.R B.R       # did a deletion leave a dangling ref
    Rscript _manifest/check_deadweight.R [dir]  # files and Rmd names with no reader
    Rscript _manifest/check_dead_rows.R [dir]   # rows inside a live file, unquoted

and two tools that do the cutting:

    Rscript _manifest/trace_rows.R <table.csv>  # each key beside the line that quotes it
    Rscript _manifest/trim_script.R <s.R> <f>   # drop a write AND the work behind it

They live in `_manifest/` rather than the tree root deliberately: they are cleanup
helpers, not part of what ships.

**Each exists because something got through.** `check_run_order` found nine problems
in two passes, including five live scripts in `analysis/` that `run_all.R` never ran --
one of them feeding fig2A, a main figure. `check_cut` was written after the same
deletion mistake three times in one day and immediately found a fourth. `check_dead_rows`
found the largest seam: 142 metrics computed for nobody, including a whole 290-line
script kept alive by a row no one quoted.

**Two of them were systematically wrong until 2026-10-22, in the same way.**
`check_dead_rows` and `trace_rows` matched keys with `fixed = TRUE`, so a key counted as
read whenever a LONGER key containing it was quoted: `ade1_wt_gal_red` looked live
because the prose names `ade1_wt_gal_red_pct` (both keys said `ade2_` until
2026-11-10). **Every count/percentage pair in the tree
hid behind that.** Both now match whole tokens,
`(?<![A-Za-z0-9._])<key>(?![A-Za-z0-9._])`, which is why the unread count went UP from
130 to 99 after 61 rows had already been cut. This is the fourth boundary-matching
failure in this tree, after `\b` vs `.shen_all`, `class='hc'` under single vs double
quotes, and `..keep` — and a fifth, done by hand, produced the bogus Methods audit
recorded under "Next steps". **Assume substring matching is wrong here until proven
otherwise.**

**`check_deadweight` has a blind spot that cost a number in the main text.** It asks
whether every file ON DISK has a reader. A file that has been *deleted* is not on disk,
so nothing asks about it, and `check_selfcontained` skipped `results/` because results
are generated. On 2026-10-22 commit `50f118d` removed both `fwrite`s from
`09_gof_biology/03_stop_enriched_missense_depleted.R` as unread; `manuscript.Rmd:714`
reads `enriching_in_essential_alleles.csv`, and **the IPL1 W33\* effect rendered as
"NA% per generation" in the main text** until the knit was counted. `check_selfcontained`
now has section **B2, READ BUT NEVER WRITTEN**, which asks the other direction, scanning
`"results/..."` literals and bare `.csv` basenames with the `have` set built from both
`results/` and `data/`. It was canary-tested in both directions before being trusted.

**A reader count from grep cannot see a shadowed promise.** `load_frozen.R` hands out
tables as `delayedAssign` promises. A plain `<-` over one of those names *replaces* it
without forcing it, so the file is never opened — and every static check still counts the
name as a reader. This is how `cbe_gene_stat_joint.qs` carried a header claiming eleven
readers while being read by none (see the gene-table collapse above). The only thing that
settles it is sourcing the files in the real order and looking at what you actually got:
`nrow()`, or a `[load_frozen]` line that does or does not appear. **When a table has two
plausible sources, check which one the session is holding, not which one is named.**

**A check that has never failed has not been verified.** Every check added in this tree
was tested by breaking something on purpose and confirming it fires. Do that.

**What none of them can do is render the document.** The knit found three things every
static check passed: four names wrongly pruned because `METHODS.Rmd` is a CHILD document
and shares the parent's scope, `references.bib` missing entirely because it is declared
in YAML, and `gd()` using `==` on a column with NAs. It also caught the NA above, as a
count of `class="hc"` going 3 → 5. Run it, and count the yellow marks.

## One source per number

The tree kept the same statistic in two places, agreeing exactly, computed twice:

| number | was computed in | now lives in |
|---|---|---|
| non-targeting control rate (24/980) | `abstract_numbers.R` **and** `08_noncoding/02` | `05_variant_classes/01`, as a row of the rate table |
| per-class x essential rates | `abstract_numbers.R` **and** `05_variant_classes/01` | `05_variant_classes/01` |
| genome-wide FDR<0.05 totals | `abstract_numbers.R` **and** `04_fitness_genomewide/01` | `04_fitness_genomewide/01` |

Nothing was ever wrong -- they agreed to the digit -- but two code paths to one number
is the drift this tree keeps getting bitten by, and it is why `06_gene_level/01` carries
a comment about staying consistent with the DFE paragraph. `abstract_numbers.R` now
reads all three and computes only what is genuinely its own: the guide-level counts,
taken over every scored guide with NO `is_variant_rep` dedup, because the abstract
reports guide counts and that dedup is a variant-level convention introduced in Results.

**SINGLE-SOURCE THE COUNTS, DERIVE THE RATES.** Three near-misses on the way, each
caught only by byte-comparison, all the same mistake:

- `n_dep` rebuilt from a 2-dp percentage gave 2104 for 2103 and 3014 for 3015
- the control rate formatted from that percentage turned 2.44897959 into `"2.5%"`
- `frac_sig` read back from `fwrite`'s 15 digits lost the last bit of the double

Counts are exact integers and survive a round trip; a rounded rate does not. Store the
counts once, divide at the point of use.


Three scripts in `_manifest/`, none of which needs a run except the third:

    Rscript _manifest/check_selfcontained.R   # no path escapes ms_final5/
    Rscript _manifest/check_run_order.R       # every listed script exists; no forward deps
    Rscript _manifest/check_deadweight.R      # result files and Rmd names with no reader

They live in `_manifest/` rather than the tree root deliberately: they are cleanup
helpers and are not part of what ships.

`check_run_order.R` is the one that earns its keep. The execution order in `run_all.R`
is a dependency graph maintained by hand, and an incremental run can never test it --
a script that reads a LATER script's output succeeds every time, because the previous
run left the file on disk. Only a run against an empty `results/` exposes it, that run
costs an hour, and it stops at the first failure and tells you nothing about the
scripts behind it. The static check takes under a second and found four bugs at once.

## Things that will bite you

**A dot defeats a word boundary, three times over.** `\b` cannot see `.shen_all`, so
every dot-prefixed helper read as dead. `class='hc'` with single quotes matched nothing
because pandoc emits double, and a count of 0 was reported as proof the document was
clean. And `(?<![A-Za-z0-9._])` rejects the dot in data.table's `s[, ..keep]`, so two
live column selectors were deleted and one cost a rebuild at script 45 of 66. Every
boundary check in `_manifest/` now admits `..`; the lesson is that the tool answered
correctly and "a mention" was defined wrongly.

**Read the checker's exit code, not its last line.** `check_cut` reported DANGLING and
the verification loop piped it through `tail -1`, which returned the detail line
instead, so 0 was announced. The checker was right; the harness threw the answer away.

**A removed `fwrite` does not remove the file.** After trimming 113 writes the rebuild
still measured 139 MB, because the files were already on disk. Nothing recreated them,
which is the proof -- but the space is only reclaimed by deleting them.

**check_deadweight excludes a file's own writer**, so a script that writes AND READS a
file looks like an orphan. `12_replication/03_coupled_crispr` copies four frozen tables
into `results/` deliberately, "so the frozen inputs are auditable", then reads them
back; `08_render_interface` writes `_markers.png` and reads it again to place labels by
colour. Both are now counted as read.

**A comment can keep a dead file alive.** `numbers.csv` is written by thirty scripts, so
a hit only counts with the directory name too -- and a stale comment naming the
directory satisfied that. Comments are stripped now.

**The same basename in two directories.** `quartile_rates.csv` exists in
`07_activity_burden_decomposition` (live) and `08_noncoding/04_predictor_by_class`
(orphan). A basename grep flagged the wrong one.

**pymol exits 0 after an uncaught traceback.** The render died at `from PIL import
Image`, 360 lines in, after two of its four outputs were written, and `run_all` printed
"ok 4s". `run_pymol` now fails on a Traceback in the captured output.

**A dependency list is only verified by running the code.** `environment.yml` was built
and all four imports checked by hand; pillow was still missing, because it is imported
deep inside one script.

**A listed script that does not exist used to be a SKIP, not an error.** `run_all.R`
printed "SKIP (not ported)" and carried on. Three entries named files that were not
there, and one of them -- `03_gene_reproducibility_numbers.R` -- was simply this list
not being updated when `03_gene_reproducibility.R` was renumbered. That script is LIVE:
the manuscript reads its table and `figS_gene_level_repro` draws it. So every clean run
skipped it in silence, and the manuscript read sits inside a `tryCatch` that swallowed
the consequence. Two silences stacked: green run, rendered document, missing table.
It is a hard error now, in all three runners.

**Numbering is a reading order; `run_all.R` is an execution order.** They disagree, and
three scripts read output produced later in the list. `05_variant_classes/09_auroc_vs_
logistic_sensitivity` is the clearest case -- it is filed under "variant classes"
because that is its subject, but it computes nothing of its own and exists to join
tables from sections 07 and 08. Run `_manifest/check_run_order.R` after any reordering,
rename or renumber.

**14 of 61 scripts read another script's results, and 12 of those cannot be written any
other way.** The `11_validation_panel` chain is a wet-lab workflow -- traces to colony
calls to report -- and no amount of frozen screen data reconstructs which colony carried
which edit. The two that genuinely could read the freeze instead (`05_gsea` and, before
it was removed, `06_gal_pathway_recovery`) read `02_gene_score`'s class-balanced score,
which is derived in exactly one place; making each consumer recompute it would put the
same statistic in three scripts that can drift. One producer, many readers, with the
order checked, is the safer shape.

**A dead READ is not the same as a dead FILE, and the cascade matters.** `manuscript.Rmd`
read six tables from `02_shen_mean_effect_test` into names it never printed. Each read
kept its file looking alive. Removing the names made the files dead, which made their
producers dead, over four rounds: 149 names and 362 lines. Run
`_manifest/check_deadweight.R` after pruning anything, and run it again after the first
pass -- the second round is where the interesting removals are.

**Cutting a dead output is cheap; cutting the computation behind it is what saves time.**
105 result files have no reader, but deleting their `fwrite` calls buys nothing: the
work was already done. The wins were the two places where the COMPUTATION was dead --
`02_shen`'s 2,000-replicate mean bootstrap and quantile regression (950s -> 9s) and
`03_shen`'s covariate-beta fits. Check what feeds an orphan before removing it.

**`bsmethod` is silently ignored when `cluster` is supplied.** `quantreg::boot.rq` opens
with `if (length(cluster)) bsmethod <- "cluster"`. `03_shen_median_adjusted` passed
`bsmethod = "wxy"` for months and never ran a wxy bootstrap. It failed safe -- the
cluster bootstrap is the one we want -- but the call named a method it never used.


**A green run proves nothing.** Both real bugs found here ran clean and wrote
ordinary-looking output. Byte-compare everything, and before trusting a difference,
check ms_final4 reproduces its own shipped file — twice the "difference" was a stale
ms_final4 output, and once it was ms_final4 being unable to run at all.

**The manifest sweep walked `analysis/` only.** `abstract_numbers.R` sits at the tree
ROOT and writes `results/abstract_numbers/per_class_rates.csv`, which
`06_gene_level/01_ptc_essential_validation.R` reads with a bare `fread`. It was missing
from the tree entirely and from both manifest lists. Check the root, not just `analysis/`.

**Renaming must update `_manifest/analysis_needed.txt` in the same step.** It did not
once, and the next bulk port re-created five files I had just renamed, as duplicates.

**An empty results directory is a script that DIED, and a byte-compare will not see
it.** `ms_results()` calls `dir.create` before the script does any work, so a failure
leaves a directory that looks like a section that ran — and a comparison loop over
`results/<dir>/*` finds no files, compares nothing, and reports nothing wrong. That is
how `06_gene_level/01_ptc_essential_validation` was counted as part of a verified
section while producing zero files. Run this after any batch:

    find results -mindepth 2 -maxdepth 2 -type d -empty

**Start from what is printed, not from inputs.** Tracing inputs forward found dead code
one argument at a time. Extracting the eight metric keys the document actually prints
collapsed 60 metrics to 9, and took the Costanzo block, the permutation null and three
scripts with it, in one pass.

**The sweep has errors in both directions.** Of 41 candidates it called droppable, 12
were live. It also kept `08_gene_level_go_enrichment`, which is dead. Six-agent section
audits have been reliable; the automated graph was not (validated 12/29 and 6/12 against
known answers, and was discarded).

## Notable findings so far

- `09_class_balanced_gene_score.R` **had not run since ms_final3** — a `dcast` naming
  `est_raw` 23 lines before it is created. Its output was a month older than the script.
  The *reported* gene score, Table S10, two figure panels and eight printed numbers all
  rested on a CSV no committed code could rebuild. `est_raw` was dead weight; dropping it
  from the `dcast` reproduces the CSV byte-identically.
- `ms_plots()` does not exist in this tree, and all 17 supplementary figure scripts called
  it on roughly their twentieth line. They had never been run since the move.
- **GO is fully pinned as of 2026-10-21, and the code moved to `yeastannot`.** It took
  three passes to find all three consumers, and each earlier version of this bullet
  claimed completion too early — the last one said only `07_panel_criterion_go` was
  converted, which was right at the time. All three now take the snapshot:
  `09_gof_biology/07_panel_criterion_go.R` (identical: 311 terms, max |ΔNES| 0),
  `06_gene_level/05_gsea.R` (converted from `gseGO(OrgDb=)` to `GSEA(TERM2GENE=)`, both
  outputs identical; its `tryCatch` is gone — it swallowed every error and wrote an empty
  CSV, the exact failure the pinning exists to prevent) and
  `12_replication/02_condition_pathway_enrichment.R`, which had been reading
  `org.Sc.sgd.db` live the whole time and was never on anyone's list.
  `freeze/07_go_annotation.R` is now a wrapper over `yeastannot::snapshot_go_annotation()`
  and `R/go_annotation.R` is deleted — the problem belongs to the annotation database,
  not to one paper's tree.
- **`freeze/07` does not byte-reproduce the shipped `go_annotation.qs`, and that is
  fine — checked, 2026-10-21.** Same content exactly (94,359 direct / 752,584 propagated
  / 8,162 term rows) but different row order in two tables, and the shipped file stores
  them as `data.table` where the package writes `data.frame`. Neither reaches a result:
  `build_gene2go()` is identical from either across all eight ontology × propagate
  combinations. `go_terms()` was NOT — it handed back whatever class the snapshot held,
  so `tm[i, "term"]` was a character vector from one snapshot and a one-column data.table
  from the other, while the live-GO.db branch had always returned a plain data.frame.
  Fixed in `yeastannot::go_terms()` (class, row names and data.table's `.internal.selfref`
  all normalised); both vintages now return `identical()` objects. Both consumers used `$`
  and were never affected — `05_gsea` and `02_condition` re-ran byte-identical after it.
  Still true that `go_terms()` returns SNAPSHOT order, not `ids` order, where the live
  branch returns `ids` order; both consumers `match()` on `GO` so neither cares, and
  changing it would be a behaviour change, not a contract fix.
- `03b_condition_specific_pathways` hardcoded 22 gene names, wrote them to a CSV, and a
  panel read them back to filter on six set names it also hardcoded. Lists now live once.
- `12_class_balanced_permutation`'s `padj_analytic` is identical to `02_gene_score`'s own
  `padj` (max diff 1e-15 over 5,919 genes). The 20-round permutation fed nothing printed.

## Open questions for James

- ~~`02h_simpson_vs_entropy` survives only to emit three integers about the alignment
  panel~~ — **gone, 2026-10-22.** The script is out of the tree; the choice it justified
  (`aa_simpson_overall`, unbiased Gini-Simpson, over `aa_entropy_overall`, plug-in
  Shannon and biased low) survives as a comment at
  `analysis/07_coding_biology/04_predictor_auroc.R:47`. If anyone asks why Simpson, that
  comment is now the only answer in the tree.
- **PPM1 prose — traced 2026-10-21, NOT a port regression.** ms_final4 never called
  `ppm()`/`ppmi()`/`ppmp()` either; the sentence went in ms_final4 commit `e722b9f`
  ("Methods reorganisation"). It read: *"Individual base-editing assays reproduced growth
  benefits associated with guides targeting two of these genes: BEM2 Q1790stop (...) and
  PPM1 G77K (...)"*, and sat in the UNG1 section, which now runs straight from the gene
  count to UNG1. **Both halves went** — BEM2 and PPM1 are each absent from the prose now.
  The data is intact: sep30, +6.6 %/gen on the screen's scale, P 0.0038, n 10.
  James reviewed the surrounding handling 2026-10-21 and called it OK. ~~Still open: the
  `.ppmv` block is a dead read~~ — **stripped, 2026-10-22**; the read and its
  `ppm()`/`ppmi()`/`ppmp()` helpers are gone, and a comment at `manuscript.Rmd:735`
  records it. **Still open is the choice itself:** BEM2 and PPM1 are absent from the
  prose, and the data to restore the sentence is sitting there.
- The SCR1 AUC number is the same shape, and worse: it **cannot** be restored, because
  plate_reader_analyses no longer emits the AUC contrast at all (see the plate-reader
  section).
- `03b_power_simulation` was dropped: nothing in the paper reads it (`pws` and `pmde` are
  assigned and never used). Its numbers also depend on `POWER_CORES`, which is recorded
  nowhere.
