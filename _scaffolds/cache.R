## ms_final5/_scaffolds/cache.R -- content-hashed cache for expensive fits.
##
##     ms_cache(key, { <expensive thing> })
##
## WHY NOT data/frozen/. The obvious move for a 30-minute script is to freeze its
## output. It is the wrong move here, and the difference matters for what this tree
## claims to be. data/frozen/ means ONE thing: inputs that cannot be derived from
## anything in the tree, rebuilt by freeze/*.R from a pipeline repo a public user will
## not have. Putting a bootstrap result there would move an inference from "computed"
## to "shipped" -- a reader running run_all.R would get our number instead of their own
## -- and, worse, it would go stale in silence the moment cbe_df moved. That is not a
## hypothetical: 09_class_balanced_gene_score had not run since ms_final3, and
## survival_vs_screen.csv predates its own input. Both rendered stably wrong.
##
## WHAT THIS DOES INSTEAD. The key is the actual content the fit depends on -- the data
## rows, the parameters, the seed. Change any of them and the hash changes and the fit
## is recomputed. Nothing goes stale, because staleness is what the hash detects.
##
## WHERE IT LIVES AND WHY NOT results/. The cache sits in .cache/ at the tree root, not
## under results/, so that clearing results/ for a clean run does not throw it away --
## clearing results/ is exactly when you most want it. It is gitignored, so a fresh
## clone has no cache and computes everything, which is the behaviour a public tree
## needs. Delete .cache/ to force recomputation; nothing else depends on it existing.
##
## NO NEW DEPENDENCY. digest and rlang would each do the hashing and neither is in
## requirements.txt. serialize-to-file plus tools::md5sum is base R and good enough:
## compress = FALSE because gzip headers can carry an mtime, which would make the same
## object hash differently on two runs and defeat the whole thing.

ms_cache <- function(key, expr, dir = file.path(.ms_cache_root(), ".cache"),
                     label = NULL) {
  tf <- tempfile(fileext = ".rds"); on.exit(unlink(tf), add = TRUE)
  saveRDS(key, tf, compress = FALSE)
  h <- substr(unname(tools::md5sum(tf)), 1L, 16L)
  f <- file.path(dir, paste0(if (!is.null(label)) paste0(label, "_") else "", h, ".qs"))
  if (file.exists(f)) {
    message(sprintf("[cache] hit  %s  (delete %s to recompute)", basename(f), dir))
    return(qs2::qs_read(f))
  }
  message(sprintf("[cache] miss %s -- computing", basename(f)))
  v <- expr                                   # promise: not forced until here
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  qs2::qs_save(v, f)
  message(sprintf("[cache] stored %s", basename(f)))
  v
}

## The tree root, however the script was invoked. Scripts run with getwd() at the root,
## so this is the root; it is a function rather than a constant so sourcing this file
## has no side effect beyond defining two names.
.ms_cache_root <- function() getwd()
