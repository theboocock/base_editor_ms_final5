#!/usr/bin/env Rscript
## freeze/03_count_design.R -- the count-model design, and the guides that validate it.
##
## WHAT THIS REPLACES. 04_count_power_simulation.R opened data/121725_BE/CBE_longdata.qs
## -- 240 MB, one count table per guide -- and used two small things out of it:
##
##   1. the DESIGN: five timepoints and the five per-timepoint log size factors, shared
##      by every guide. Ten numbers. The script reads them rather than hard-coding them
##      so that a renormalised library carries through to the simulation.
##   2. a VALIDATION SAMPLE: 200 real guides, refit with fixest::fepois and compared to
##      the script's closed-form HC3 kernel. Its own comment calls this "the load-bearing
##      assumption of the whole script", and it ends in stop() -- so it is a correctness
##      gate, not a spare diagnostic, and it comes over even though the
##      kernel_validation.csv it writes is read by nothing.
##
## WHY THE SAMPLE CAN BE FROZEN AT ALL. In 03c the draw is
##
##     set.seed(11)
##     vidx <- sample(seq_along(LONG), if (QUICK) 25L else 200L)
##
## The set.seed is immediately before the sample, so vidx depends on exactly two things:
## the seed and length(LONG). Neither is a function of anything earlier in the run. Store
## the length and the ported script reproduces the identical indices -- and, just as
## importantly, consumes the identical number of RNG draws, so the simulation downstream
## of it draws the same counts it always did. Removing the sample() call instead would
## have shifted the whole stream and quietly changed every power curve.
##
## QUICK MODE COMES FOR FREE. R's sample(n, k) draws sequentially, so sample(n, 25) is
## the first 25 elements of sample(n, 200) under the same seed (asserted below). The 200
## frozen tables therefore serve POWER_QUICK=1 as well, with no second subset.
##
## Output: data/frozen/count_design.qs   (list: t, off, n_guides, validation)

suppressPackageStartupMessages({ library(data.table); library(qs2) })
setDTthreads(1)

source(file.path(dirname(sub("^--file=", "", grep("^--file=",
         commandArgs(FALSE), value = TRUE)[1])), "_pipeline_root.R"))
PIPE <- PIPELINE_ROOT
HERE <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=",
          commandArgs(FALSE), value = TRUE)[1])), ".."))
OUT  <- file.path(HERE, "data", "frozen")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## screenfit's build of the 121725 longdata (make -C screenfit longdata_121725),
## identical() to 2025_jan's data/121725_BE/CBE_longdata.qs, which this read until
## 2026-11-17. $MS_FINAL5_LONGDATA overrides.
SRC <- Sys.getenv("MS_FINAL5_LONGDATA", file.path(dirname(HERE), "screenfit", "results",
                  "screen_121725", "CBE_longdata.qs"))
if (!file.exists(SRC)) stop("[freeze/03] missing ", SRC,
                          "\n  build it: make -C screenfit longdata_121725", call. = FALSE)

cat("[freeze/03] reading CBE_longdata.qs (240 MB) ...\n")
LONG <- qs::qread(SRC)
n_guides <- length(LONG)
cat(sprintf("[freeze/03] %s per-guide count tables\n", format(n_guides, big.mark = ",")))

## -- the design -------------------------------------------------------------
## Taken from the first guide and asserted to be shared with the second, exactly as 03c
## did. The assertion is the point: a per-guide offset would break the closed-form
## kernel, which assumes one offset vector for the whole library.
d1  <- as.data.table(LONG[[1]])
des <- unique(d1[, .(t, off)])[order(t)]
TT  <- des$t
OFF <- des$off
stopifnot(length(TT) == 5L, !anyDuplicated(TT), all(is.finite(OFF)))
d2  <- unique(as.data.table(LONG[[2]])[, .(t, off)])[order(t)]
stopifnot(identical(d2$t, TT), isTRUE(all.equal(d2$off, OFF)))
cat(sprintf("[freeze/03] t = %s h | log size factors = %s\n",
            paste(TT, collapse = ", "), paste(round(OFF, 4), collapse = ", ")))

## -- the validation sample --------------------------------------------------
## RNGkind MUST MATCH THE CONSUMER. 03c sets RNGkind("L'Ecuyer-CMRG") near the top, well
## before its set.seed(11), so its draw comes off a different generator than the default
## Mersenne-Twister. Freezing under the default produced 200 guides of which the script
## then looked up ONE -- the expected overlap of two independent 200-draws from 353,268
## is 0.11 -- and the kernel-validation gate passed on that single guide instead of
## failing. Same silent-degradation shape as the ot_loose cache: the check still ran, it
## just checked almost nothing. The assertion below is what makes a repeat impossible.
RNGkind("L'Ecuyer-CMRG")
set.seed(11)
vidx <- sample(seq_along(LONG), 200L)
set.seed(11)
stopifnot(identical(head(vidx, 25L), sample(seq_along(LONG), 25L)))  # QUICK is a prefix

## Reproduce the draw exactly as 03c will: from the stored COUNT, not from the list.
RNGkind("L'Ecuyer-CMRG")
set.seed(11)
stopifnot(identical(sample(n_guides, 200L), vidx))

validation <- setNames(lapply(vidx, function(i) as.data.table(LONG[[i]])),
                       as.character(vidx))
cat(sprintf("[freeze/03] validation sample: %d guides, %s rows\n",
            length(validation), format(sum(vapply(validation, nrow, 1L)), big.mark = ",")))

## Each table must carry what the kernel needs, or the gate in 03c would fail for a
## reason that has nothing to do with the kernel.
for (nm in names(validation)) {
  d <- validation[[nm]]
  if (!all(c("value", "t", "off", "barcode") %in% names(d)))
    stop("[freeze/03] guide ", nm, " lacks value/t/off/barcode")
}

obj <- list(t = TT, off = OFF, n_guides = n_guides, validation = validation)
f <- file.path(OUT, "count_design.qs")
qs2::qs_save(obj, f)
cat(sprintf("[freeze/03] wrote %s (%.1f MB)\n", f, file.size(f) / 1024^2))
