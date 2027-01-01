## This is an update

An update from v1.0.6 (currently on CRAN, published 2026-11-29) to v1.0.8.
All changes are listed in NEWS.md.

It corrects the standard errors and tests of `nmfkc.inference()` for fits that
hold entries at zero, and the anchor test of `nmfkc.ident()`, which was new in
v1.0.6. It adds `nmf.sir()` (sliced inverse regression by NMF) and node
covariates to `nmfkc.net()`.

### Exports

`nmf.sir()` and `nmf.sir.contrast()` are new, with a `print()` method; no
function was removed. `boot` and `splines` are new in Imports. `nmfkc.net()` has a new argument `A`
(default `NULL`: the model as before), with a `predict()` method for such
fits; no other formal argument changed. The new options (`C.anchor` of `nmfkc()`, `screen` of
`nmfkc.ident()`) are passed through `...`.

### Calls whose result changes

Each is stated in NEWS.md:

* `nmfkc.inference()`, only for fits that hold entries at zero (`X.anchor`,
  or zeros in `X.init` or `C.init`): these zeros were treated as estimated,
  and are now held;
* fits and sample-wise cross-validations of a `Y` with `NA`, only when weights
  are given that are positive at an `NA`: the entry was fitted as an observed
  0, and is now left out;
* `nmfkc.cv()` with weights other than 0 and 1, which entered twice, and
  `nmfkc.signed.cv()` with `Y.weights`, which were ignored;
* `nmfkc.ident()`: the anchor test leaves out columns whose sum is not
  significantly positive (`screen = FALSE` gives the earlier decision),
  reports another candidate when several survive, and returns the largest
  value not rejected as `rho.max` and `pi.max`; a fit with `method = "KL"`
  gets the algebraic check only, since the rest assumes least squares.

Everything else was compared with v1.0.6 from CRAN and is identical: 23
`nmfkc()` fits over its options (two of them carry a new component recording
their zeros), the inference of the fits without held zeros, and
`nmfkc.cv()`, `nmfkc.ecv()` and `nmfkc.net()` without `A`.

## R CMD check results

0 errors | 0 warnings | 0 notes

## Test environments

* win-builder, R-devel: PENDING (run before the submission)
* win-builder, R-release: PENDING (run before the submission)
* Ubuntu 26.04.1 LTS, R 4.6.1, `--as-cran` with
  `_R_CHECK_CRAN_INCOMING_USE_ASPELL_=true`: Status OK, 339 s
* the same with `_R_CHECK_DEPENDS_ONLY_=true` (no Suggests, as CRAN's
  noSuggests flavour): Status OK, 305 s

## On the check time

Unchanged since v0.9.6: only `tests/testthat/test-cran-smoke.R` and a few
toy-sized tests run by default; the remaining blocks begin with
`skip_unless_full()` and run when `NMFKC_FULL_TESTS` is set, which is what we
run before every release (5676 assertions, no failures).

## Additional checks

* All tests pass (testthat), with and without `NMFKC_FULL_TESTS`.
* All examples run without errors, including `--run-donttest`.
* All vignettes build without errors.
* No reverse dependencies on CRAN (`tools::package_dependencies(reverse = TRUE)`,
  all dependency types, 2026-12-26).
