# ivDiag 1.1.0
* `AR_test()` (and so `ivDiag()`) now counts the controls and fixed effects in the AR test
  (#30, by Charles Coverdale). Earlier versions partialled them out first, so the robust or
  clustered variance did not count them and was usually too small, the second degrees of
  freedom was too large, and the test rejected too often. The difference is largest with
  many fixed effects relative to the sample size. Example: a simulated panel with 300
  units, 4 periods and two-way fixed effects, robust SEs: F 4.2954 (p = 0.038) before,
  3.2090 (p = 0.074) now.
* With clustered SEs and fixed effects nested in the clusters, the second degrees of
  freedom of the AR test is now at most the number of clusters minus one, as `felm()`
  reports for the full regression. With few clusters this can raise the p-value noticeably
  even when F does not change.
* Results without controls and fixed effects are unchanged, as are all other statistics.

# ivDiag 1.0.9
* Cluster bootstrap with a factor clustering variable that has unused levels (#24,
  reported by Leo Y. Yang). `ivDiag()` drew clusters from those present in the data but
  looked up their rows by position in a list that kept an empty slot for every unused
  level, so a draw could fetch no rows or another cluster's rows, and some clusters
  could never be drawn. Unused levels arise after subsetting a data frame, or when the
  complete-case filter removes every row of a cluster. Each sampled cluster now maps to
  its own rows. Affected: the bootstrap SEs, intervals and p-values (bootstrap-c and
  bootstrap-t) and `F.bootstrap`. Analytic results, the other F statistics, the AR test,
  `eff_F()`, `tF()` and `ltz()` never used this lookup and are unchanged, as are results
  with a numeric or character clustering variable or a factor without unused levels.
  Example: design Henderson2016_a of the Lal et al. (2024) replication data, clustered on
  a factor with 999 unused levels among 1,610 clusters: `F.bootstrap` 12.6 before, 23.2
  now; 2SLS bootstrap-c SE 1.62 before, 0.46 now (1,000 draws, seed 94305).

# ivDiag 1.0.8
* No more "NaNs produced" warning from designs with one-sided noncompliance (CRAN's
  BLIS check of 1.0.7). There the first-stage intercept fits one group exactly, so its
  variance is zero in theory; with some BLAS/LAPACK libraries it rounds to slightly below
  zero, and `felm()` warned when it took the square root to get an SE that ivDiag never
  uses. Every `felm()` fit now muffles that one warning and passes all others on.
  Reported estimates and standard errors are unchanged.
* Factor and character instruments: `ivDiag()`, `AR_test()`, `eff_F()` and `ltz()` now
  expand each one into dummy variables for all its levels but the first (base) level,
  named `<instrument>_<level>`, and a message lists them. Every statistic then uses the
  same instruments. Earlier versions were inconsistent: the 2SLS fit and the effective F
  used the dummies (lfe expands a factor itself), but the standard, robust and cluster F,
  the first stage, the AR test and tF used the factor as one numeric column (or failed
  when its labels were not numbers). Example: design Alt2015 of the Lal et al. (2024)
  replication data, an instrument with 8 levels (N = 5,705): F.standard 60.19 and
  F.robust 68.91 before, 32.09 and 27.98 now, with F.effective 32.22 as before; the AR
  test p-value 0.967 before, 0.1746 now, with the AR set [-0.0817, 0.0095] instead of
  [-0.0665, 0.0726]. `p_iv` is now 7, so tF, which needs one
  instrument, is no longer reported. The 2SLS estimate is unchanged. Numeric and logical
  instruments are not affected.
* `eff_F()` with two or more clustering variables: the instruments are not centred and
  scaled before the fit (the step described below). With multiway clusters, lfe repairs a
  cluster variance that is not positive definite by setting its negative eigenvalues to
  zero, and the result depends on the scale of the regressors. With the scaling, the
  effective F with one instrument would differ from the cluster-robust F, which it must equal. Examples
  from the Lal et al. (2024) replication data, each with two clustering variables:
  Arias2019 14.4763 (13.4685 with the scaling); Carnegie2017 7.5007 (7.3359); Cirone2018
  168.0023 (169.5054). These are the values of 1.0.7 and equal F.cluster. The tF
  interval moves with the effective F. Designs with no or one clustering variable keep
  the scaling and are unchanged.
* `eff_F()` (and so the effective F in `ivDiag()`) now builds the instrument cross-product
  matrix from the instruments with the intercept, controls and fixed effects partialled
  out, weighted by `weights`. Earlier versions used the raw instruments (demeaned only
  within fixed effects), so with two or more instruments, controls, no fixed effects or
  weights gave a wrong value, e.g. 24.5452 instead of 85.7537 for two instruments with
  nonzero means and no controls. Results with one instrument are unchanged.
* `eff_F()` (and so `ivDiag()`) now stops with a clear error when the instruments are
  collinear with each other or with the controls or fixed effects, instead of returning
  `NaN`, `NA` or a wrong number. Collinear controls are still handled. `ivDiag()` checks
  this first, so it no longer fails with a matrix-inversion error.
* `eff_F()` (and so `ivDiag()`) no longer fails or returns a wrong value when instruments
  are on very different scales (e.g. 1e6 and 1e-6) or have a very large mean (1e5 or
  more). The effective F does not depend on the scale or mean of the instruments, and
  they are now standardized internally.

# ivDiag 1.0.7
* `AR_test()` (and `ivDiag()`) now find the Anderson-Rubin confidence set on the
  whole real line. The reduced-form coefficients are linear and their robust or
  clustered variance quadratic in the hypothesised effect, so with one instrument
  the set solves a quadratic inequality (an interval, two rays, the whole line or
  empty); with several instruments the whole line is scanned and each boundary is
  refined by root finding. Earlier versions inverted the test only on the 2SLS
  estimate +/- 10 SEs and could miss pieces of the set outside that range, e.g.
  reporting `[0.0642, Inf)` instead of `(-Inf, -1.1605] Union [0.0640, Inf)`.
  The AR test of zero effect (`Fstat`) is unchanged. `parallel` and `cores` in
  `AR_test()` are no longer used.
* `ivDiag()` gains `running`, `cutoff`, `rd.poly`, `bandwidth` and `kernel` for
  fuzzy regression discontinuity designs: the instrument is the indicator for
  crossing the cutoff, and a polynomial in the running variable, separate on each
  side, is partialled out, so only the jump at the cutoff identifies the effect.
* `ltz()` with `weights`: the adjustment term A now uses weighted cross-products,
  consistent with the weighted 2SLS fit (with one instrument, A = 1 / the weighted
  first-stage coefficient). Earlier versions used unweighted cross-products of the
  weighted residuals, e.g. LTZ estimate 3.6088 (SE 0.8112) instead of 3.7441 (SE
  0.7568) in the GSZ example. Results without weights are unchanged (#18).
* The parallel bootstrap starts its workers with `parallelly::makeClusterPSOCK()`;
  `future::makeClusterPSOCK()` is a re-export that will be removed (#15). **future**
  is no longer imported; **parallelly** is.
* New dataset `mcclendon` (McClendon 2014, a randomized encouragement design; CC0),
  now the main example in the tutorial and the help pages. The tutorial adds a weak-
  instrument AR example and a section on fuzzy RD designs. `rueda` is still shipped.
* The bootstrap is now reproducible: each draw gets its own random-number stream
  derived from `seed` (**doRNG**, a new import), so results are identical with or
  without parallel computing and for any number of cores, and the caller's
  random-number state is left as it was. Up to 1.0.6, `seed` did not reach the
  parallel workers, so the default (parallel) bootstrap changed from run to run.
  For a given `seed`, bootstrap results differ from those of 1.0.6.
* `tF()` below F = 4, where the Lee et al. (2022) table starts: the critical value is
  now `Inf` and the interval the whole real line (p-value 1). Earlier versions used
  18.66, the value at F = 4, for any smaller F, so the interval was too narrow; the
  valid critical value is infinite for F up to 3.84. `plot_coef()` labels such an
  interval "Unbounded CI".
* Silenced harmless "NaNs produced" warnings from felm's summary statistics in
  bootstrap resamples (e.g. the first stage under one-sided noncompliance).
* Fixed the parallel bootstrap in `ivDiag()`: since the GitHub change of July 2024
  (#12) the worker cluster was stopped twice and the call failed with "invalid
  connection". The cluster is now stopped once on exit, and the sequential
  `foreach` backend is restored. (CRAN 1.0.6 was not affected.)
* Added unit tests (`tests/testthat`).
* DESCRIPTION gives the GitHub address for bug reports (#8, #16).
* The tutorial is now a Quarto book in `tutorial/` (not part of the package build).
* CRAN housekeeping: `ivDiag()` no longer calls `set.seed()`, so the caller's
  random-number state is unchanged; unused imports ('fixest', 'glue') removed;
  'testthat' moved to Suggests and dropped from the examples; base packages declared;
  DESCRIPTION cites Lal et al. (2024, Political Analysis) by DOI; data help pages give
  their Dataverse sources and licenses.

# ivDiag 1.0.6
Fix clustering issues with both the main function and AR test (thanks to Michael
Allen @mmooddaa for reporting this bug).

# ivDiag 1.0.5
Fix bugs with `plot_coef()`.

# ivDiag 1.0.4
Allow users not to run bootstraps in `ivDiag`. First CRAN version.

# ivDiag 1.0.2
First complete version ready for CRAN submission.

