## Update

This update (0.1.1) fixes the check failures that CRAN reported for 0.1.0
(deadline 2027-01-11):

* All flavors: a test required every EQ-5D-5L value set in 'eq5d' to be in the
  package's country table, and 'eq5d' 0.17.1 added Uzbekistan. Uzbekistan is
  now in the table, and that test no longer runs on CRAN, so a future 'eq5d'
  value set cannot fail the checks (an unknown country already works by its
  'eq5d' name; this is tested).
* macOS (r-release, r-oldrel, M1mac): tests that compare refits with fixed
  reference values from the fitting pipeline. The censored least absolute
  deviations fit is non-convex and reaches a different local optimum on
  macOS; that comparison is now skipped on CRAN (the shipped fits are not
  affected). A comparison of random-search settings now uses a numerical
  tolerance instead of `identical()`.

## Test environments

* Local: Windows 11 x64, R 4.5.2 (2025-10-31 ucrt), with 'eq5d' 0.17.1.
* win-builder: R-devel (2026-12-09 r91045 ucrt), Windows Server 2022 x64,
  x86_64-w64-mingw32.
* macOS builder: R 4.6.1 Patched (2026-07-27 r90311), macOS 26.6,
  aarch64-apple-darwin23.

## R CMD check results

0 errors | 0 warnings | 1 note

* Days since last update: 1. This update fixes the check problems that CRAN
  asked to be corrected for 0.1.0 (see above).

The macOS builder check was OK, without notes.

## Downloads

The fits of the R09_chain method are large and are not part of the package.
They are archived on Zenodo (doi:10.5281/zenodo.24199380) and are downloaded
by `p2e_download()` only with the user's consent, interactively or by setting
`options(promis2eq5d.allow_download = TRUE)`. Nothing is downloaded during
examples, tests, vignettes or `R CMD check`.
