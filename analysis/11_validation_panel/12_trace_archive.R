## Assemble the Sanger traces that go into the deposit, and the manifest that indexes
## them.
##
## WHAT THIS FIXES. deposit/files.tsv stages data/external/sanger wholesale, so
## sanger_traces.zip has been shipping all 152 base-editing traces when only 120 of them
## produce a row in table S8. The other 32 are superseded re-reads and reads that gave no
## call -- real lab history, but not what the supplement offers. The table S8 legend also
## promises "a manifest linking every trace to its row here" and nothing was writing one.
##
## The 32 that do not ship, and why (all are consequences of rules stated in
## 05_sanger_genotyping.R, not of anything decided here):
##     8  sep0426 YRB1                  re-sequenced later; the later run is the one kept
##    16  sep2426 APC11, YRB1_2         the two targets the Phred-40 gate dropped whole,
##                                      re-read in sep2826
##     8  scattered singles             reads that produced no call
##
## The ten coupled-CRISPR IPL1 traces ship too: they are table S16 and they were already
## in the archive, having come along when the whole directory was zipped.
##
## Reads:  results/11_validation_panel/05_sanger_genotyping/per_colony_calls.csv
##         results/11_validation_panel/11_ipl1_hdr_genotyping/per_colony_calls.csv
##         data/external/sanger/{ab1,nov0326_ipl1_hdr}
## Output: results/11_validation_panel/12_trace_archive/sanger/
##           ab1/<run>/*.ab1, nov0326_ipl1_hdr/*.ab1, manifest.csv
##         This directory IS sanger_traces.zip; deposit/files.tsv points at it.
source("load_frozen.R")

BE   <- read.csv(file.path(ms_results("11_validation_panel", "05_sanger_genotyping"),
                           "per_colony_calls.csv"), stringsAsFactors = FALSE)
HDR  <- read.csv(file.path(ms_results("11_validation_panel", "11_ipl1_hdr_genotyping"),
                           "per_colony_calls.csv"), stringsAsFactors = FALSE)
SRC_BE  <- ms_external("sanger", "ab1")
SRC_HDR <- ms_external("sanger", "nov0326_ipl1_hdr")
OUT     <- file.path(ms_results("11_validation_panel", "12_trace_archive"), "sanger")

unlink(OUT, recursive = TRUE)
dir.create(file.path(OUT, "nov0326_ipl1_hdr"), recursive = TRUE, showWarnings = FALSE)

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
  dest <- file.path(OUT, "ab1", BE$run[i])
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(be_files[i], dest, overwrite = TRUE))
}

## ---- coupled-CRISPR colonies (table S16) -----------------------------------
hdr_files <- file.path(SRC_HDR, HDR$file)
stopifnot(all(file.exists(hdr_files)))
stopifnot(all(file.copy(hdr_files, file.path(OUT, "nov0326_ipl1_hdr"), overwrite = TRUE)))

## ---- manifest --------------------------------------------------------------
man <- rbind(
  data.frame(archive_path = file.path("ab1", BE$run, basename(be_files)),
             table = "S8", target = BE$label, colony = BE$colony_id,
             run = BE$run, call = BE$call,
             variant = ifelse(nzchar(BE$aa_change), BE$aa_change, NA_character_),
             stringsAsFactors = FALSE),
  data.frame(archive_path = file.path("nov0326_ipl1_hdr", HDR$file),
             table = "S16", target = "IPL1", colony = HDR$sample,
             run = "nov0326", call = HDR$call,
             variant = ifelse(HDR$arm == "nonsense", "W33*", "synonymous control"),
             stringsAsFactors = FALSE))
man <- man[order(man$table, man$target, man$colony), ]
write.csv(man, file.path(OUT, "manifest.csv"), row.names = FALSE)

n_ab1 <- length(list.files(OUT, pattern = "\\.ab1$", recursive = TRUE))
stopifnot(n_ab1 == nrow(BE) + nrow(HDR), nrow(man) == n_ab1)
cat(sprintf("[trace-archive] %d traces (%d table S8, %d table S16) + manifest -> %s\n",
            n_ab1, nrow(BE), nrow(HDR), OUT))
cat(sprintf("[trace-archive] %s\n",
            paste(capture.output(print(table(man$table))), collapse = " | ")))
