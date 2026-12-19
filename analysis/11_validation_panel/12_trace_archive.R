## Assemble the Sanger traces that go into the deposit, and the manifests that index
## them.
##
## What this fixes. deposit/files.tsv staged data/external/sanger wholesale, so
## sanger_traces.zip shipped all 152 base-editing traces when only 120 of them produce a
## row in table S8. The other 32 are superseded re-reads and reads that gave no call --
## real lab history, but not what the supplement offers. The table S8 legend also
## promises "a manifest linking every trace to its row here" and nothing was writing one.
##
## The 32 that do not ship, and why (all are consequences of rules stated in
## 05_sanger_genotyping.R, not of anything decided here):
##     8  sep0426 YRB1                  re-sequenced later; the later run is the one kept
##    16  sep2426 APC11, YRB1_2         the two targets the Phred-40 gate dropped whole,
##                                      re-read in sep2826
##     8  scattered singles             reads that produced no call
##
## One archive per table, which is why there are two output directories rather than one
## with a `table` column doing the separating. The deposit already names an oversized
## table's file after the table it belongs to -- table_S5_guide_array.tsv.gz,
## table_S13_variant_condition.tsv.gz -- so a legend names one file and a reader knows
## what to fetch. A single sanger_traces.zip serving two tables was the one place that
## rule was broken, and both legends showed the strain: S8's had to promise a manifest
## covering only part of the archive, and S16's had to add "alongside those for table
## S8". Two files, two legends, no cross-references. It costs one extra entry in the
## record and saves a reader downloading 12 MB of base-editing traces to see 10 IPL1
## ones.
##
## Each directory's name IS its .zip name: deposit/stage.sh names an archive after the
## staged directory, so table_S8_sanger_traces/ becomes table_S8_sanger_traces.zip and
## expands back to a directory of the same name. Renaming a directory here renames the
## deposited file and breaks the legends; both are checked against this by name.
##
## Reads:  results/11_validation_panel/05_sanger_genotyping/per_colony_calls.csv
##         results/11_validation_panel/11_ipl1_hdr_genotyping/per_colony_calls.csv
##         data/external/sanger/{ab1,nov0326_ipl1_hdr}
## Output: results/11_validation_panel/12_trace_archive/
##           table_S8_sanger_traces/<run>/*.ab1          + manifest.csv
##           table_S16_sanger_traces/*.ab1               + manifest.csv
##         deposit/files.tsv points at each of those two directories.
source("load_frozen.R")

BE   <- read.csv(file.path(ms_results("11_validation_panel", "05_sanger_genotyping"),
                           "per_colony_calls.csv"), stringsAsFactors = FALSE)
HDR  <- read.csv(file.path(ms_results("11_validation_panel", "11_ipl1_hdr_genotyping"),
                           "per_colony_calls.csv"), stringsAsFactors = FALSE)
SRC_BE  <- ms_external("sanger", "ab1")
SRC_HDR <- ms_external("sanger", "nov0326_ipl1_hdr")
ROOT    <- ms_results("11_validation_panel", "12_trace_archive")
OUT_BE  <- file.path(ROOT, "table_S8_sanger_traces")
OUT_HDR <- file.path(ROOT, "table_S16_sanger_traces")

## The whole directory goes, not just the two archives: an earlier version of this script
## wrote a single sanger/ here, and leaving it behind would stage a third archive nobody
## asked for.
unlink(ROOT, recursive = TRUE)
dir.create(OUT_HDR, recursive = TRUE, showWarnings = FALSE)

## ---- base-edited colonies (table S8) ---------------------------------------
## per_colony_calls.csv identifies a read as run + sample, not by filename, so each row
## is resolved back to its file by looking in that run's directory for the one trace
## whose name begins with the sample. Exactly one must match: a silent 0 here would drop
## a colony from the deposit and a silent 2 would ship an unrelated read under its name.
be_files <- vapply(seq_len(nrow(BE)), function(i) {
  hit <- list.files(file.path(SRC_BE, BE$run[i]),
                    pattern = paste0("^", BE$sample[i], "\\+.*\\.ab1$"), full.names = TRUE)
  if (length(hit) != 1L)
    stop(sprintf("%d traces for %s:%s (expected 1)", length(hit), BE$run[i], BE$sample[i]))
  hit
}, character(1))

for (i in seq_along(be_files)) {
  dest <- file.path(OUT_BE, BE$run[i])
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(be_files[i], dest, overwrite = TRUE))
}

write.csv(
  data.frame(archive_path = file.path(BE$run, basename(be_files)),
             target = BE$label, colony = BE$colony_id, run = BE$run, call = BE$call,
             variant = ifelse(nzchar(BE$aa_change), BE$aa_change, NA_character_),
             stringsAsFactors = FALSE)[order(BE$label, BE$colony_id), ],
  file.path(OUT_BE, "manifest.csv"), row.names = FALSE)

## ---- coupled-CRISPR colonies (table S16) -----------------------------------
## Flat, no run subdirectory: these are one run, and a directory holding a single
## directory is a step the reader walks through for nothing.
hdr_files <- file.path(SRC_HDR, HDR$file)
stopifnot(all(file.exists(hdr_files)))
stopifnot(all(file.copy(hdr_files, OUT_HDR, overwrite = TRUE)))

write.csv(
  data.frame(archive_path = HDR$file, target = "IPL1", colony = HDR$sample,
             run = "nov0326", call = HDR$call,
             ## The two untransformed controls were given no template, so naming one
             ## here would say they carried something they never saw.
             template = ifelse(HDR$is_control, NA_character_,
                               ifelse(HDR$arm == "nonsense", "W33*",
                                      "synonymous control")),
             stringsAsFactors = FALSE)[order(HDR$sample), ],
  file.path(OUT_HDR, "manifest.csv"), row.names = FALSE)

## ---- check -----------------------------------------------------------------
n_be  <- length(list.files(OUT_BE,  pattern = "\\.ab1$", recursive = TRUE))
n_hdr <- length(list.files(OUT_HDR, pattern = "\\.ab1$", recursive = TRUE))
stopifnot(n_be == nrow(BE), n_hdr == nrow(HDR))
cat(sprintf("[trace-archive] table_S8_sanger_traces:  %d traces + manifest\n", n_be))
cat(sprintf("[trace-archive] table_S16_sanger_traces: %d traces + manifest\n", n_hdr))
cat(sprintf("[trace-archive] -> %s\n", ROOT))
