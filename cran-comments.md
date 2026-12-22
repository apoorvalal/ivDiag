## Submission

ivDiag 1.1.0 (update of 1.0.9, published 2026-11-12).

* Fixes a bug that changes results: the Anderson-Rubin test (`AR_test()`, and so
  `ivDiag()`) partialled out the controls and fixed effects before the AR regression, so
  the robust or clustered variance and the second degrees of freedom did not count them.
  The variance was usually too small and the second degrees of freedom too large, so
  the test rejected too often, most when the design has many fixed effects relative to
  the sample size. Reported and fixed by a user (GitHub pull request #30). Designs without
  controls and fixed effects, and all other statistics, are unchanged. New tests compare
  the test with the full regression.

## Test environments

* local: macOS (aarch64), R 4.6.1
* win-builder: Windows Server 2022 (x86_64), R-devel --- TODO before submitting
* macbuilder: macOS, R-release --- TODO before submitting

## R CMD check results

Local `R CMD check --as-cran` (R 4.6.1): 0 errors | 0 warnings | 0 notes.
win-builder: TODO.

## Notes for the reviewer

* Examples and tests run serially or on at most 2 cores; the parallel bootstrap test is
  skipped on CRAN.
* Bundled data: `mcclendon` and `rueda` come from Harvard Dataverse deposits released
  under CC0 1.0 (doi:10.7910/DVN/LVOSAF, doi:10.7910/DVN/K6ZOOW); sources are in the
  help pages. `gsz` and `gsz_south` (Guiso, Sapienza and Zingales 2016) were shipped
  in earlier versions.

## Reverse dependencies

None on CRAN.
