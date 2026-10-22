## Count-based power simulation for the CBE screen.
##
## 03b simulates on the ESTIMATE scale: beta_i ~ Normal(delta_i, se_i), with the observed
## std.error vector held fixed. That is a good approximation in the bulk (Spearman
## rho(estimate, se) = -0.016; median se is flat at 0.00202-0.00211 across all ten
## effect-size deciles, and the 80%-power threshold sits inside that flat region), but it
## cannot represent three things, because it never simulates a read:
##
##   1. DEPLETION EATS ITS OWN READS. A variant that drops out is measured from fewer
##      counts, so its se grows with |delta|. In the real screen median se runs 0.00203
##      (|effect| < 2 %/gen) -> 0.00251 (-10 to -5) -> 0.00386 (-20 to -10) -> 0.00862
##      (-30 to -20), a 4.2-fold inflation, as median totalCounts falls 728 -> 112.
##      03b hands a -25 %/gen variant the bulk se of 0.002.
##   2. THE COUNT FLOOR. 03b lets delta run arbitrarily negative at constant precision,
##      so it "detects" effects the assay saturates at.
##   3. THE SANDWICH. The shipped se is NOT model-based. The fit is
##      fixest::fepois(value ~ t, offset) over (barcode x timepoint) rows with an HC3
##      sandwich, so se is driven by the empirical spread of the residuals, not by a
##      variance assumption. A Gaussian draw on the estimate scale cannot show how that
##      sandwich behaves when the counts change.
##
## This script simulates counts and refits, so all three are in play.
##
## ---------------------------------------------------------------------------
## THE GENERATIVE MODEL, matched to the real fit
##
## Design is read off data/121725_BE/CBE_longdata.qs: t = 0, 24, 48, 72, 96 h, one
## log size factor per timepoint shared by every guide, rows are (barcode, timepoint).
##
##     mu_ij  = exp(a_i + delta_i * t_j + off_j)         same for every barcode of i
##     a_i    chosen so sum_j n_b,i * mu_ij = totalCounts_i  (match the real depth)
##     u_bi   ~ Gamma(mean 1, var s2_i)                  LINEAGE effect, one draw per
##                                                       barcode, SHARED across time
##     y_bij  ~ NB(mean = mu_ij * u_bi, var = phi_r,i * mu_ij * u_bi)
##
## phi_i here is NOT the reported Pearson dispersion. It is calibrated per variant as
## (se_observed_i / se_poisson_i)^2 so that the simulated null se reproduces the screen's
## real se vector; see the calibration block for why the Pearson phi is the wrong draw.
##
## THE LINEAGE TERM IS OFF, AND THAT IS NOT THE SAME CLAIM THIS HEADER USED TO MAKE.
## The first version of this script drew iid NB(mu, phi*mu) at every (barcode, timepoint)
## using the variant's own PEARSON phi (median 6.7). That reproduced the se inflation
## with depletion but put the whole curve 43% too high: median null se 0.00292 against
## 0.00204 observed. The header concluded from that that a shared per-barcode lineage
## term was mandatory, since a lineage effect cancels out of a slope while independent
## noise does not.
##
## The real fix turned out to be upstream of the lineage split. phi is no longer the
## Pearson value: PHI_EFF is calibrated per variant as (se_observed/se_poisson)^2, so the
## simulated null se matches the observed one BY CONSTRUCTION. Once that is done the
## lineage split has almost nothing left to do -- the sweep below gives median null se
## within 0.7% of observed at LAM = 0 and within 4.2% at LAM = 1 -- and the production
## run therefore uses LAM = 0, i.e. no lineage term at all. HC3 is unclustered, so it
## never pools within a barcode, and a lineage sitting uniformly high inflates the meat
## much as iid noise would.
##
## The split is kept, as one global parameter LAM, because it is a structural assumption
## worth being able to vary. Writing mu_bar for the mean count per barcode-timepoint,
##     s2_i    = LAM * (phi_i - 1) / mu_bar_i       lineage variance
##     phi_r,i = 1 + (1 - LAM) * (phi_i - 1)        residual quasi-Poisson factor
## which preserves the variant's marginal phi for any LAM. It is swept and reported in
## lambda_calibration.csv, not fitted.
##
## ---------------------------------------------------------------------------
## WHY THIS IS FAST ENOUGH TO DO AT ALL
##
## 308k variants x ~28 barcodes x 5 timepoints x B replicates x 22 grid points is far
## too many fepois() calls. It is avoidable: THERE IS NO BARCODE TERM IN THE MODEL, so
## mu depends only on (guide, timepoint) and every barcode at a timepoint shares mu_j,
## x_j and leverage h_j. Writing S_j = sum_b y_bj and Q_j = sum_b y_bj^2,
##
##     score   = sum_j x_j (S_j - n_b mu_j)
##     bread   = ( n_b sum_j mu_j x_j x_j' )^-1
##     h_j     = mu_j x_j' bread x_j
##     meat    = sum_j x_j x_j' ( Q_j - 2 mu_j S_j + n_b mu_j^2 ) / (1 - h_j)^2
##     vcov    = bread %*% meat %*% bread
##
## so the whole HC3 fit needs only (n_b, S_j, Q_j): five numbers per variant per
## timepoint, and 2x2 linear algebra that vectorises across all variants at once.
## VALIDATED against fixest::fepois + vcov(., "HC3") on real guides before any
## simulation runs (see the validation block); the run aborts if it does not match.
##
## ---------------------------------------------------------------------------
## WHAT THIS STILL DOES NOT COVER
##
##   THE VARIANCE FUNCTION IS LINEAR AND THE DATA SAYS QUADRATIC. Drawing with
##     var = phi*mu assumes dispersion is flat in the mean, which is the quasi-Poisson
##     shape the pipeline's `dispersion` column reports. It is not what the screen shows:
##     binning variants by mean count per (barcode, timepoint) gives
##         phi = 0.086 + 1.257 * mu      R2 = 0.998 over 20 bins, mu 3.2 to 8.0
##     i.e. phi rises LINEARLY with mu, so the variance is QUADRATIC, and the intercept
##     of ~0 (NB2 would give exactly 1) means the Poisson term is negligible: the noise
##     is almost purely multiplicative, constant CV ~112%. That is unmodelled
##     between-barcode abundance spread. The fit has no barcode term, so clone-to-clone
##     variation lands wholly in the residual and HC3 reads it back as dispersion; the
##     SANDWICH handles this correctly, and nothing here is a criticism of the estimator.
##     It is a defect of this SIMULATOR, which has to generate those residuals.
##
##     WHY IT IS NOT FIXED. The two variance functions agree at the null by construction
##     (phi_eff is calibrated per variant) and only diverge as mu falls. In the region
##     that sets the thresholds the simulated se barely moves off the null -- 0.00202
##     null, 0.00210 at -1.5 %/gen, 0.00213 at -2.0 -- so the threshold result cannot be
##     driven by the variance function, and the 03c-vs-03b gap must instead come from the
##     sandwich z being non-normal at a median of ~5 counts per observation, which is the
##     thing a count model buys over a Gaussian draw and is unaffected by this.
##     So: power_curve_fixed.csv and power_thresholds.csv stand. se_vs_delta.csv beyond
##     about -5 %/gen is INDICATIVE, not measured; under a quadratic variance the se
##     inflation with depletion would be weaker than the column reports. Settling it
##     needs the per-barcode counts, not these two derived summaries, because mu_bar and
##     phi share inputs and part of that R2 could be mechanical.
##
##   ONE LINEAGE PARAMETER, NOT A FITTED PER-VARIANT SPLIT. LAM is global, calibrated to
##     the median null se. A variant whose overdispersion is unusually lineage-heavy or
##     unusually Poisson-like is therefore mis-split, and the se spread across variants
##     at the null is narrower than the real one for that reason. Identifying the split
##     per variant needs both phi_i and se_i as constraints, which is possible and is
##     the obvious next refinement.
##   NO LINEAGE SLOPE. u_bi is an intercept: a barcode is uniformly high or low, it does
##     not drift. Real lineages that pick up a secondary mutation drift, which is extra
##     slope variance HC3 would see and this does not generate.
##   HC3 IS NOT CLUSTERED. The shipped estimator treats (barcode, timepoint) rows as
##     independent. This script reproduces that estimator rather than correcting it, so
##     it measures the estimator's power, not whether the estimator is conservative.
##   EDITING EFFICIENCY. As in 03b, delta is the effect reaching the barcode pool, not
##     the effect of the clean genotype, so every threshold is a lower bound on the
##     biological effect size.
##
## WHAT POWER MEANS HERE. Every variant is simulated non-null at the same delta and
## called against ONE fixed |z| cut, taken from the screen's own BH-at-0.05 boundary.
## Power is the fraction detected with the correct sign. There is no non-null fraction,
## no effect-size prior and no within-replicate multiple-testing correction, because a
## per-variant cut makes each variant's call independent of every other variant's; see
## the rejection-rule block for what that deleted and why.
##
## Inputs:  cbe_df                        (load_frozen.R)
##          data/frozen/count_design.qs   design, offsets, and the 200-guide validation
##                                        sample -- freeze/03, which took these out of
##                                        the 240 MB CBE_longdata.qs this used to open
## Outputs: results/05_variant_classes/04_count_power_simulation/
##            numbers.csv              headline scalars
##            kernel_validation.csv    closed-form HC3 vs fixest, real guides
##            lambda_calibration.csv   null se vs the lineage fraction LAM
##            power_curve_fixed.csv    the curve, one row per delta
##            power_curve_by_stratum.csv
##            se_vs_delta.csv          realised se and |estimate| vs true delta: the
##                                     count floor and the se inflation, measured
##            power_thresholds.csv     delta at 50/80/90% power
##
## Env: POWER_B      replicates per grid point (default 5; the 308k variants are the
##                   Monte Carlo sample, so B only steadies the per-stratum curves)
##      POWER_CORES  forked workers (default 16; each holds one chunk of draws)
##      POWER_CHUNK  variants per draw chunk (default 25000)
##      POWER_QUICK  non-empty = smoke test (few replicates, coarse grid)
##
## Run it under a memory cap, not bare: run_03c.sh wraps this in systemd-run.

Sys.setenv(OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
source("load_frozen.R")
source("_scaffolds/units.R")   # HOURS_PER_GENERATION, pct_per_gen()
suppressPackageStartupMessages({ library(data.table); library(parallel) })
setDTthreads(1)

OUT     <- ms_results("05_variant_classes", "04_count_power_simulation")
QUICK   <- nzchar(Sys.getenv("POWER_QUICK"))
B       <- max(2L, as.integer(Sys.getenv("POWER_B", if (QUICK) "2" else "5")))
NCORE   <- max(1L, as.integer(Sys.getenv("POWER_CORES", "16")))
CHUNK   <- max(1000L, as.integer(Sys.getenv("POWER_CHUNK", "25000")))
ALPHA   <- 0.05

RNGkind("L'Ecuyer-CMRG")
set.seed(20260106)

to_pg <- function(x_hr) pct_per_gen(x_hr)
to_hr <- function(x_pg) x_pg / (100 * HOURS_PER_GENERATION)

## ── design: timepoints and size factors ─────────────────────────────────────
## Read rather than hard-coded: if the library is renormalised the simulation must
## follow it. ms_final4 opened the 240 MB CBE_longdata.qs here and took ten numbers out
## of it; freeze/03 took those ten numbers, asserting there exactly as this did that the
## offsets are shared across guides, and stored them with the validation sample below.
cat("[design] reading the frozen count design ...\n")
CD   <- qs2::qs_read(ms_frozen("count_design.qs"))
TT   <- CD$t
OFF  <- CD$off
stopifnot(length(TT) == 5L, !anyDuplicated(TT), all(is.finite(OFF)))
cat(sprintf("[design] t = %s h | log size factors = %s\n",
            paste(TT, collapse = ", "), paste(round(OFF, 4), collapse = ", ")))

## ── the fast HC3 kernel ─────────────────────────────────────────────────────
## nb: integer vector, length n. S, Q: n x 5 matrices of sum(y) and sum(y^2).
## Returns beta (per-hour slope) and its HC3 standard error, vectorised over rows.
## Newton on the aggregated Poisson score; see the header for the algebra.
X  <- cbind(1, TT)
x1 <- X[, 1]; x2 <- X[, 2]

hc3_fit <- function(nb, S, Q, maxit = 60L, tol = 1e-11) {
  n     <- length(nb)
  tot   <- rowSums(S)
  eoff  <- matrix(exp(OFF), n, 5L, byrow = TRUE)
  a     <- log(pmax(tot, 0.5)) - log(nb * rowSums(eoff))
  b     <- numeric(n)
  TTm   <- matrix(TT, n, 5L, byrow = TRUE)
  OFFm  <- matrix(OFF, n, 5L, byrow = TRUE)
  for (it in seq_len(maxit)) {
    mu <- exp(a + b * TTm + OFFm)
    r  <- S - nb * mu
    g1 <- rowSums(r); g2 <- rowSums(TTm * r)
    w  <- nb * mu
    h11 <- rowSums(w); h12 <- rowSums(TTm * w); h22 <- rowSums(TTm^2 * w)
    det <- h11 * h22 - h12^2
    det[det <= 0] <- NA_real_
    da <- ( h22 * g1 - h12 * g2) / det
    db <- (-h12 * g1 + h11 * g2) / det
    a <- a + da; b <- b + db
    if (max(abs(c(da, db)), na.rm = TRUE) < tol) break
  }
  mu <- exp(a + b * TTm + OFFm)
  w  <- nb * mu
  h11 <- rowSums(w); h12 <- rowSums(TTm * w); h22 <- rowSums(TTm^2 * w)
  det <- h11 * h22 - h12^2
  ## bread = inv([[h11,h12],[h12,h22]])
  B11 <-  h22 / det; B12 <- -h12 / det; B22 <- h11 / det
  ## leverage of every observation at timepoint j (shared by its barcodes)
  hj  <- mu * (B11 + 2 * B12 * TTm + B22 * TTm^2)
  hj[hj > 0.9999] <- 0.9999
  ## meat: sum_b (y - mu)^2 at each timepoint, HC3-weighted
  ss  <- (Q - 2 * mu * S + nb * mu^2) / (1 - hj)^2
  ss[ss < 0] <- 0
  M11 <- rowSums(ss); M12 <- rowSums(TTm * ss); M22 <- rowSums(TTm^2 * ss)
  ## vcov = bread %*% meat %*% bread, second diagonal element only
  v22 <- (B12 * M11 + B22 * M12) * B12 + (B12 * M12 + B22 * M22) * B22
  list(beta = b, se = sqrt(pmax(v22, 0)))
}

## ── validate the kernel against fixest on real guides ───────────────────────
## This is the load-bearing assumption of the whole script. If the closed form is not
## the estimator the screen actually used, nothing below means anything.
cat("[validate] closed-form HC3 vs fixest::fepois on real guides ...\n")
suppressPackageStartupMessages(library(fixest))
fixest::setFixest_nthreads(1)
## THE sample() CALL STAYS, over the frozen guide COUNT rather than the list itself.
## Two reasons it is not simply deleted now that the 200 tables are already chosen.
##
## It draws the identical indices: set.seed(11) sits immediately above it, so vidx was
## never a function of anything earlier, and storing length(LONG) reproduces it exactly.
##
## And it consumes 200 RNG draws that the SIMULATION depends on. The next reseed is
## set.seed(707), far below at the calibration step; the main draw -- the rgamma /
## rpois / rnbinom block in the sweep -- runs before it, on whatever stream state this
## line leaves behind. So removing these two lines (or this whole validation block,
## which has been considered) does not merely drop an unread check: it shifts every
## simulated count and moves delta50_03c_pct_gen and delta80_03c_pct_gen, the two
## metrics manuscript.Rmd quotes out of numbers.csv. Verified, not assumed.
set.seed(11)
vidx <- sample(CD$n_guides, if (QUICK) 25L else 200L)
## EVERY index must resolve. A frozen set drawn off a different RNG kind still returns
## 200 tables, just not these 200, and the lookups below would quietly yield NULL: the
## gate would then "pass" on whatever handful happened to overlap. It did exactly that
## once, validating 1 guide of 200 and reporting success.
.miss <- setdiff(as.character(vidx), names(CD$validation))
if (length(.miss))
  stop(sprintf("[validate] %d of %d sampled guides are not in the frozen set.\n%s",
               length(.miss), length(vidx),
               "  freeze/03 must draw under the same RNGkind this script uses. Rebuild it."),
       call. = FALSE)
vres <- rbindlist(lapply(vidx, function(i) {
  d  <- as.data.table(CD$validation[[as.character(i)]])
  fm <- tryCatch(fepois(value ~ t, data = d, offset = d$off), error = function(e) NULL)
  if (is.null(fm) || !"t" %in% names(coef(fm))) return(NULL)
  ag <- d[, .(S = sum(value), Q = sum(value^2)), by = t][order(t)]
  if (!identical(ag$t, TT)) return(NULL)
  k  <- hc3_fit(uniqueN(d$barcode), matrix(ag$S, 1), matrix(ag$Q, 1))
  data.table(guide = as.character(d[[1]][1]),
             beta_fixest = unname(coef(fm)["t"]), beta_fast = k$beta,
             se_fixest = sqrt(vcov(fm, vcov = "HC3")["t", "t"]), se_fast = k$se)
}))
## beta is checked IN SE UNITS, not as a relative error. Most of these guides are null,
## so beta sits near zero and a relative error divides a rounding-level difference by an
## almost-zero coefficient: the worst such row was -1.7386e-05 vs -1.7386e-05, a 3e-11
## absolute difference reported as 1.8e-06 relative, which tripped a 1e-06 guard for no
## reason. What matters for a power simulation is whether the z-score moves.
vres[, `:=`(err_beta_in_se = abs(beta_fast - beta_fixest) / se_fixest,
            rel_se         = abs(se_fast - se_fixest) / se_fixest)]
fwrite(vres, file.path(OUT, "kernel_validation.csv"))
cat(sprintf("[validate] n = %d | max error: beta %.2e SE units, se %.2e relative\n",
            nrow(vres), max(vres$err_beta_in_se), max(vres$rel_se)))
if (max(vres$err_beta_in_se) > 1e-3 || max(vres$rel_se) > 1e-3)
  stop("closed-form HC3 does not reproduce fixest; refusing to simulate")
rm(CD); invisible(gc())

## ── variants: the real depth and dispersion structure ───────────────────────
d <- copy(cbe_df)[is_variant_rep == TRUE]
d <- d[!is.na(estimate) & !is.na(std.error) & std.error > 0 & !is.na(FDR) &
       !is.na(p.value) & !is.na(nbarcodes_screen_121725) &
       !is.na(totalCounts_screen_121725) & !is.na(dispersion_screen_121725) &
       nbarcodes_screen_121725 > 0 & totalCounts_screen_121725 > 0]
NB_  <- as.integer(d$nbarcodes_screen_121725)
TOT  <- as.numeric(d$totalCounts_screen_121725)
PHI  <- pmax(as.numeric(d$dispersion_screen_121725), 1.0001)
SE_O <- d$std.error
N    <- nrow(d)
if (QUICK) {
  set.seed(5); keep <- sort(sample(N, 40000L))
  NB_ <- NB_[keep]; TOT <- TOT[keep]; PHI <- PHI[keep]; SE_O <- SE_O[keep]
  d <- d[keep]; N <- nrow(d)
}
cat(sprintf("[data] n = %d variants | median barcodes %d, totalCounts %.0f, phi %.2f\n",
            N, median(NB_), median(TOT), median(PHI)))

## chunk boundaries, so a worker never materialises all 43M draws at once
BRK <- unique(c(seq(1L, N, by = CHUNK), N + 1L))
CHK <- Map(function(a, b) a:(b - 1L), head(BRK, -1), tail(BRK, -1))
cat(sprintf("[data] %d draw chunks of <= %d variants\n", length(CHK), CHUNK))

## ── strata, as in 03b ───────────────────────────────────────────────────────
mk <- function(name, f) { f <- factor(f)
  list(name = name, code = as.integer(f), levels = levels(f), nlev = nlevels(f)) }
STRATA <- list(
  mk("consequence", d$CONSEQUENCE),
  mk("essential",   ifelse(d$essential, "essential", "non_essential")),
  mk("bases_edited", sprintf("be%d", d$bases.edited)))
STRAT_KEY <- rbindlist(lapply(STRATA, function(s)
  data.table(stratum = s$name, level = s$levels)))
tab_by <- function(sel) unlist(lapply(STRATA, function(s) tabulate(s$code[sel], s$nlev)))

## ── the rejection rule: one fixed cut on |z| ────────────────────────────────
## PRESPECIFIED, NOT RECOMPUTED PER REPLICATE (user, 2026-10-15). The sim used to call
## a variant by p.adjust(p, "BH") < 0.05 inside each replicate. A BH cut is a function
## of how much signal the replicate happens to contain, so the threshold moved with the
## simulated effect itself, and "power" was being measured against a moving yardstick.
##
## THE CUT IS THE SCREEN'S OWN REALISED ONE. An arbitrary alpha would make the quoted
## sensitivity incomparable to the published callset: the screen calls hits at BH
## FDR < 0.05, which on THIS variant set lands at a specific per-test alpha. Computed
## once, from the real data, before any simulation; held fixed everywhere.
Z_FIXED <- { .sig <- d$FDR < ALPHA
             if (any(.sig)) qnorm(1 - max(d$p.value[.sig]) / 2) else Inf }
ALPHA_FIXED <- 2 * pnorm(-Z_FIXED)
cat(sprintf("[rule] screen BH FDR < %.2f on these %d variants calls %d (%.2f%%);\n",
            ALPHA, N, sum(d$FDR < ALPHA), 100 * mean(d$FDR < ALPHA)))
cat(sprintf("       largest P called = %.4g -> FIXED cut |z| > %.4f (alpha = %.4g)\n",
            max(d$p.value[d$FDR < ALPHA]), Z_FIXED, ALPHA_FIXED))

## WHAT A FIXED CUT DELETES (user, 2026-10-15: "let's just do z"). Under a per-variant
## threshold, variant i's rejection depends on its own z and on nothing else. The whole
## screen-level scenario layer this script used to carry -- a non-null fraction pi1, a
## spike-and-slab effect distribution, a moment-matched tau imported from 03b, and 100
## replicates of a 308k-variant screen at each of three pi1 settings -- existed only
## because BH couples the variants. Removing the coupling makes all of it inert, which
## the last BH-era run demonstrated: a six-fold change in pi1 moved the 80%-power
## threshold by 0.0011 %/gen.
##
## So every variant is now simulated non-null at the same delta and power is read off
## directly as the fraction detected. The variant population IS the Monte Carlo sample:
## with N variants the standard error on a power near 0.8 is sqrt(.8*.2/N), which at
## N = 308k is 7e-4. B is small and exists only to average the per-stratum curves,
## where the smallest stratum is far below N.
##
## Nothing downstream reports a false-discovery rate, and with every variant non-null
## none could be computed. That is deliberate: the cut IS the screen's BH-at-0.05
## boundary by construction, so the error-rate claim is carried by the callset.
detect <- function(z, dhr) z < -Z_FIXED & dhr < 0 | z > Z_FIXED & dhr > 0

## ── one simulated screen ────────────────────────────────────────────────────
## delta: per-hour true slope per variant (0 for nulls). LAM splits the excess variance
## into a shared lineage part and an independent part; see the header. Returns the
## refitted z. `sel` restricts to a subset of variants (used by the LAM calibration).
MU_BAR <- TOT / (NB_ * length(TT))          # mean count per barcode-timepoint

simulate_z <- function(delta, lam, sel = NULL) {
  chks <- if (is.null(sel)) CHK else list(sel)
  beta <- rep(NA_real_, N); se <- rep(NA_real_, N)
  for (ix in chks) {
    nc   <- length(ix)
    lin  <- outer(delta[ix], TT) + matrix(OFF, nc, 5L, byrow = TRUE)
    elin <- exp(lin)
    ## a_i matches the simulated depth to the variant's observed totalCounts
    mu   <- elin * (TOT[ix] / (NB_[ix] * rowSums(elin)))
    nb   <- NB_[ix]
    g    <- rep.int(seq_len(nc), nb)          # barcode -> variant
    exc  <- pmax(PHI_EFF[ix] - 1, 0)
    ## lineage: one Gamma draw per barcode, SHARED across that barcode's timepoints
    s2   <- lam * exc / pmax(MU_BAR[ix], 1e-8)
    s2g  <- s2[g]
    u    <- ifelse(s2g > 1e-10, rgamma(length(g), shape = 1 / s2g, rate = 1 / s2g), 1)
    muL  <- mu[g, , drop = FALSE] * u
    ## residual overdispersion on top, independent across (barcode, timepoint)
    phr  <- 1 + (1 - lam) * exc
    phrg <- phr[g]
    y    <- if (all(phrg <= 1 + 1e-9)) {
              matrix(rpois(length(muL), muL), nrow = nrow(muL))
            } else {
              sz <- muL / pmax(phrg - 1, 1e-8)
              m  <- matrix(rnbinom(length(muL), size = sz, mu = muL), nrow = nrow(muL))
              pz <- phrg <= 1 + 1e-9
              if (any(pz)) m[pz, ] <- rpois(sum(pz) * 5L, muL[pz, , drop = FALSE])
              m
            }
    S    <- rowsum(y, g, reorder = FALSE)
    Q    <- rowsum(y * y, g, reorder = FALSE)
    f    <- hc3_fit(nb, S, Q)
    beta[ix] <- f$beta; se[ix] <- f$se
    rm(lin, elin, mu, muL, u, y, S, Q)
  }
  ok <- is.finite(beta) & is.finite(se) & se > 0
  list(z = ifelse(ok, beta / se, 0), beta = beta, se = se, ok = ok)
}

## ── per-variant dispersion, calibrated to the observed standard errors ──────
## THE REPORTED PEARSON phi IS NOT THE RIGHT DRAW. Feeding dispersion_screen_121725
## straight into the NB gives a median null se of 0.00286 against 0.00204 observed, 1.41x
## too large, i.e. the Pearson phi of ~6.5 implies more slope variance than the screen's
## own HC3 se shows (which corresponds to an effective phi nearer 3.5). Pearson phi is
## computed from raw (y - mu)/sqrt(mu) over counts with a median of ~5 per observation,
## where zeros are common and the chi-square approximation behind it is poor; the
## sandwich does not inherit that inflation.
##
## So the dispersion is calibrated to the quantity that actually drives power. Under the
## null the Poisson slope variance is available in closed form from the same bread as
## the fit, so for each variant
##     phi_eff,i = ( se_observed,i / se_poisson,i )^2
## and the counts are drawn with var = phi_eff,i * mu. At delta = 0 the simulation then
## reproduces the REAL per-variant se vector by construction, which is 03b's one genuine
## strength, and everything 03b cannot do (counts falling with depletion, and the
## sandwich responding to it) is what the simulation adds on top.
se_poisson_null <- function() {
  lin <- matrix(OFF, N, 5L, byrow = TRUE)
  mu  <- exp(lin) * (TOT / (NB_ * rowSums(exp(lin))))
  w   <- NB_ * mu
  h11 <- rowSums(w); h12 <- rowSums(matrix(TT, N, 5L, byrow = TRUE) * w)
  h22 <- rowSums(matrix(TT^2, N, 5L, byrow = TRUE) * w)
  sqrt(h11 / (h11 * h22 - h12^2))
}
SE_POIS <- se_poisson_null()
PHI_EFF <- pmax((SE_O / SE_POIS)^2, 1.0001)
cat(sprintf("\n[calib] phi: reported Pearson median %.2f -> se-calibrated median %.2f\n",
            median(PHI), median(PHI_EFF)))
cat(sprintf("[calib] Poisson-only null se median %.5g vs observed %.5g (ratio %.2f)\n",
            median(SE_POIS), median(SE_O), median(SE_O) / median(SE_POIS)))

## DOES THE STRUCTURE OF THE OVERDISPERSION MATTER TO THE SANDWICH? LAM splits the
## excess between a shared per-barcode lineage effect and independent noise. It is swept
## here rather than assumed, because HC3 is UNCLUSTERED: it never pools within a barcode,
## so a lineage sitting uniformly high contributes a large squared residual at every one
## of its timepoints and inflates the meat much as iid noise would. The sweep is kept as
## a reported diagnostic; LAM itself is a structural choice, not a fitted knob.
set.seed(707)
CAL_SEL   <- sort(sample(N, min(N, 40000L)))
SE_TARGET <- median(SE_O[CAL_SEL])
cal_curve <- rbindlist(lapply(c(0, 0.5, 1), function(lm_) {
  s  <- simulate_z(numeric(N), lm_, sel = CAL_SEL)
  md <- median(s$se[CAL_SEL][s$ok[CAL_SEL]])
  cat(sprintf("  lam = %.2f -> median null se %.5g  (%.3fx observed)\n",
              lm_, md, md / SE_TARGET))
  data.table(lam = lm_, se_median_null = md, ratio = md / SE_TARGET)
}))
LAM <- as.numeric(Sys.getenv("POWER_LAM", "0"))
cal_curve[, chosen := lam == LAM]
fwrite(cal_curve, file.path(OUT, "lambda_calibration.csv"))
SE_SIM_NULL <- cal_curve[lam == LAM, se_median_null]
if (!length(SE_SIM_NULL)) SE_SIM_NULL <- NA_real_
cat(sprintf("[calib] LAM = %.2f -> median null se %.5g (%.3fx observed)\n",
            LAM, SE_SIM_NULL, SE_SIM_NULL / SE_TARGET))
invisible(gc())

## one replicate: EVERY variant non-null at delta_hr, refit, count detections
one_rep <- function(delta_hr) {
  s   <- simulate_z(rep(delta_hr, N), LAM)
  det <- detect(s$z, delta_hr) & s$ok
  c(n_fail = sum(!s$ok),
    power  = sum(det) / N,
    se_median = median(s$se[s$ok], na.rm = TRUE),
    se_p90 = quantile(s$se[s$ok], .9, names = FALSE, na.rm = TRUE),
    beta_median = median(s$beta[s$ok], na.rm = TRUE),
    abs_z_median = median(abs(s$z[s$ok]), na.rm = TRUE),
    det_by = tab_by(det))
}

## ── one grid, one sweep ─────────────────────────────────────────────────────
## The power grid and the old se_vs_delta sweep were two passes over the same
## computation: both simulate counts at a fixed delta and refit. With every variant
## non-null they are the SAME pass, so they are merged. 0.25 to 4 %/gen is where the
## thresholds live; the tail out to 40 is there for the precision collapse, which is
## read off the same rows.
DELTA_PG <- if (QUICK) c(0.5, 1.5, 3, 10) else
            c(seq(0.25, 4, by = 0.25), 5, 10, 15, 20, 30, 40)
STRAT_N  <- tab_by(rep(TRUE, N))            # every variant is non-null, so this is the
                                            # per-stratum denominator at every delta
cat(sprintf("\n[B] sweep: %d deltas x %d reps on %d cores (all %d variants non-null)\n",
            length(DELTA_PG), B, NCORE, N))

run_point <- function(k) {
  dpg <- DELTA_PG[k]
  dhr <- -to_hr(dpg)                       # depleting, as in 03b
  R <- simplify2array(mclapply(seq_len(B), function(b) one_rep(dhr),
                               mc.cores = NCORE, mc.preschedule = FALSE))
  cat(sprintf("  [%2d/%2d] delta = %5.2f %%/gen -> power %.3f  se %.5g  recovered %6.2f  |z| %6.1f\n",
              k, length(DELTA_PG), dpg, mean(R["power", ]), mean(R["se_median", ]),
              to_pg(mean(R["beta_median", ])), mean(R["abs_z_median", ])))
  dn <- grep("^det_by", rownames(R))
  list(point = data.table(
         delta_pct_gen = dpg, delta_per_hr = dhr, B = B, z_cut = Z_FIXED,
         power = mean(R["power", ]), power_sd = sd(R["power", ]),
         n_fail = mean(R["n_fail", ]),
         se_median = mean(R["se_median", ]), se_p90 = mean(R["se_p90", ]),
         beta_median_pct_gen = to_pg(mean(R["beta_median", ])),
         abs_z_median = mean(R["abs_z_median", ])),
       strat = data.table(STRAT_KEY, delta_pct_gen = dpg,
                          power = rowMeans(R[dn, , drop = FALSE]) / pmax(1, STRAT_N),
                          n_variants = STRAT_N))
}
res   <- lapply(seq_along(DELTA_PG), run_point)
fixed <- rbindlist(lapply(res, `[[`, "point"))
strat <- rbindlist(lapply(res, `[[`, "strat"))
fwrite(fixed, file.path(OUT, "power_curve_fixed.csv"))
fwrite(strat, file.path(OUT, "power_curve_by_stratum.csv"))

## ── the se inflation and the count floor, measured ──────────────────────────
## One sweep with EVERY variant non-null at delta, so the realised se and the realised
## |beta| can be read against the truth without the null variants diluting them. This
## is the direct evidence for what 03b's fixed-se assumption costs.
## se_vs_delta is now a VIEW of the sweep above rather than a second pass over the same
## counts: every variant was already non-null at each delta, which is exactly the design
## this table needs. Kept as its own file because readers (16_power.R) reference it.
sed <- fixed[, .(delta_pct_gen, se_median, se_p90,
                 se_inflation = se_median / se_median[which.min(delta_pct_gen)],
                 beta_median_pct_gen, abs_z_median,
                 frac_fit_failed = n_fail / N, se_gaussian_03b = median(SE_O))]
fwrite(sed, file.path(OUT, "se_vs_delta.csv"))

## ── thresholds, 03c against 03b ─────────────────────────────────────────────
interp <- function(dt, target) {
  dt <- dt[order(delta_pct_gen)]
  if (all(dt$power < target) || all(dt$power > target)) return(NA_real_)
  approx(dt$power, dt$delta_pct_gen, xout = target, ties = "ordered")$y
}
## The 03b comparison columns were dropped with 03b itself. They read its power curve
## through a tryCatch that returned NULL when the file was absent, which would have left
## delta_03b_pct_gen as a silent column of NA rather than an error -- the same
## degrade-quietly shape as the ot_loose cache. Nothing read them: neither
## delta50/80_03b_pct_gen nor ratio_03c_over_03b is cited anywhere, and 03b itself was in
## the tree only because manuscript.Rmd opened its files into variables it never used.
thr <- data.table(
  target_power = c(0.5, 0.8, 0.9),
  delta_03c_pct_gen = vapply(c(.5, .8, .9), function(p) interp(fixed, p), 0))
fwrite(thr, file.path(OUT, "power_thresholds.csv"))

## per-stratum 80% thresholds: the Methods quotes the range, so print it here too
s80 <- strat[, .(d80 = interp(.SD, 0.8)), by = .(stratum, level)]
cat(sprintf("[strata] 80%% thresholds over %d strata: %.2f to %.2f %%/gen\n",
            sum(is.finite(s80$d80)), min(s80$d80, na.rm = TRUE),
            max(s80$d80, na.rm = TRUE)))

## ── numbers ─────────────────────────────────────────────────────────────────
pthr <- function(tp, col = "delta_03c_pct_gen") round(thr[target_power == tp][[col]], 4)
numbers <- data.table(metric = c(
  "n_variants", "replicates_B", "timepoints", "median_barcodes",
  "median_total_counts", "median_dispersion_phi",
  "kernel_max_err_beta_se_units", "kernel_max_rel_err_se",
  "lineage_fraction_lambda", "sim_null_se_median", "obs_null_se_median",
  "phi_pearson_median", "phi_se_calibrated_median", "se_poisson_only_median",
  "se_at_minus0.5_pct_gen", "se_at_minus10_pct_gen", "se_at_minus30_pct_gen",
  ## RENAMED from se_inflation_30_vs_0.5, which was a lie: the value has always been
  ## which.max over the sweep, so it reported the largest delta on the grid and not 30.
  ## The endpoints are written beside it so no reader has to type them.
  "se_inflation_max_vs_min", "se_inflation_min_pct_gen", "se_inflation_max_pct_gen",
  "gaussian_se_used_by_03b",
  "delta50_03c_pct_gen", "delta80_03c_pct_gen",
  "fixed_z_cut", "fixed_alpha",
  "screen_n_sig_at_bh", "screen_max_p_called"),
  value = c(
  N, B, length(TT), median(NB_), median(TOT), round(median(PHI), 3),
  signif(max(vres$err_beta_in_se), 3), signif(max(vres$rel_se), 3),
  round(LAM, 4), signif(SE_SIM_NULL, 4), signif(SE_TARGET, 4),
  round(median(PHI), 3), round(median(PHI_EFF), 3), signif(median(SE_POIS), 4),
  ## each looked up at its NAMED delta, not at an endpoint of the grid: the grid's
  ## lower end moved from 0.5 to 0.25 when the power and precision sweeps were merged,
  ## and a which.min() here would have quietly relabelled the 0.25 row as the 0.5 one
  signif(sed[which.min(abs(delta_pct_gen - 0.5)), se_median], 4),
  signif(sed[which.min(abs(delta_pct_gen - 10)), se_median], 4),
  signif(sed[which.min(abs(delta_pct_gen - 30)), se_median], 4),
  round(sed[which.max(delta_pct_gen), se_inflation], 3),
  sed[which.min(delta_pct_gen), delta_pct_gen],
  sed[which.max(delta_pct_gen), delta_pct_gen],
  signif(median(SE_O), 4),
  pthr(0.5), pthr(0.8),
  round(Z_FIXED, 4), signif(ALPHA_FIXED, 4),
  sum(d$FDR < ALPHA), signif(max(d$p.value[d$FDR < ALPHA]), 4)))
fwrite(numbers, file.path(OUT, "numbers.csv"))

cat("\n=== thresholds, count-based vs Gaussian ===\n"); print(thr, class = FALSE)
cat("\n=== realised precision vs true effect ===\n")
print(sed[, .(delta_pct_gen, se_median, se_inflation,
              beta_median_pct_gen, abs_z_median)], class = FALSE)
cat("\nsaved", OUT, "\n")
