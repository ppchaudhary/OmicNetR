## Submission summary

Patch release 0.1.2 (documentation corrections and one bug fix; no new modelling features).

* Corrected the description of the fitted model: `omic_scca()` wraps
  `mixOmics::spls(mode = "canonical")`; the previous reference to penalised matrix
  decomposition was inaccurate and has been removed.
* Fixed `omic_scca()` returning `NULL` for `canonical_correlations`.
* Added unit tests.

## Test environments

* local: R 4.5.x (macOS aarch64)
* win-builder: R-devel
* GitHub Actions: ubuntu-latest (release), windows-latest (release), macOS-latest (release)

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are no reverse dependencies.
