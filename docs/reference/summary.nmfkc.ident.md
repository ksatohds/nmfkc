# Summary of an nmfkc.ident object

The anchor test, the identification region, the repaired fit and, when
computed, the profile-likelihood intervals, with a coefficient table for
\\C\\.

## Usage

``` r
# S3 method for class 'nmfkc.ident'
summary(object, ...)
```

## Arguments

- object:

  An object of class `"nmfkc.ident"`.

- ...:

  Not used.

## Value

An object of class `"summary.nmfkc.ident"`: `test`, `dims`, `rank`,
`identified`, `repair`, `algebraic` (as in
[`nmfkc.ident`](https://ksatohds.github.io/nmfkc/reference/nmfkc.ident.md)),
`X.dim`, `C.dim`, `region.share` (largest share of an interval taken by
the identification region), `ci.level`, and `coefficients`, a data frame
with columns `Basis`, `Covariate`, `Estimate` (repaired fit),
`region_low`, `region_high`, and with intervals `CI_low`, `CI_high` and
`nonzero` (the interval excludes 0: positive even allowing for the
non-uniqueness).

## See also

[`nmfkc.ident`](https://ksatohds.github.io/nmfkc/reference/nmfkc.ident.md),
[`plot.nmfkc.ident`](https://ksatohds.github.io/nmfkc/reference/plot.nmfkc.ident.md)
