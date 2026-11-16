#!/usr/bin/env Rscript
## ms_final5/freeze/00_freeze_all.R -- rebuild data/frozen/ by running every freeze
## script, in order, each in its own R process (they set options and load packages
## independently). Stops at the first failure. Order matters once: 09 reads the
## cbe_df.qs and rguide_df.qs that 01 writes.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=",
                commandArgs(FALSE), value = TRUE)[1])))
scripts <- sort(list.files(here, pattern = "^(0[1-9]|1[0-9])_.*\\.R$", full.names = TRUE))
for (s in scripts) {
  t0 <- Sys.time()
  cat(sprintf("== %s\n", basename(s)))
  rc <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(s)))
  if (rc != 0) stop("freeze failed at ", basename(s), " (exit ", rc, ")", call. = FALSE)
  cat(sprintf("   %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
cat("data/frozen rebuilt:", length(scripts), "scripts\n")
