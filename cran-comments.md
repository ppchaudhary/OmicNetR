## Submission summary

Patch release 0.1.2 (documentation corrections and one bug fix; no new modelling features).

* Corrected the description of the fitted model: `omic_scca()` wraps
  `mixOmics::spls(mode = "canonical")`; the previous reference to penalised matrix
  decomposition was inaccurate and has been removed.
* Fixed `omic_scca()` returning `NULL` for `canonical_correlations`.
* Added unit tests.

## Test environments

* local: macOS, R 4.5.x
* win-builder: R-devel (2026-11-17 r90926 ucrt)
* GitHub Actions: ubuntu-latest, windows-latest, macOS-latest (R release)

## R CMD check results

0 errors | 0 warnings | 1 note

* "Possibly misspelled words in DESCRIPTION: Cao" - this is the surname of
  Kim-Anh Le Cao, author of the cited mixOmics papers, and is spelled correctly.

## Reverse dependencies

There are no reverse dependencies.
