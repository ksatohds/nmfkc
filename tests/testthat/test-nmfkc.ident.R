## nmfkc.ident(): anchor test, identification region, repair and profile intervals

make_ident_data <- function(anchored = TRUE, seed = 1, sd = 0.1, n = 30) {
  set.seed(seed)
  X <- if (anchored) cbind(c(0.40, 0.30, 0.20, 0.10, 0.00, 0.00),
                           c(0.00, 0.00, 0.10, 0.20, 0.30, 0.40))
       else cbind(c(0.30, 0.25, 0.20, 0.10, 0.10, 0.05),
                  c(0.05, 0.10, 0.10, 0.20, 0.25, 0.30))
  Th <- if (anchored) diag(c(10, 8)) else matrix(c(7, 3, 2, 6), 2, 2)
  A <- rbind(g1 = rep(c(1, 0), each = n), g2 = rep(c(0, 1), each = n))
  ## multiplicative noise keeps the zeros of X Theta A at exactly zero (additive noise clipped at 0 would make
  ## them significantly positive, and the anchor test would rightly reject)
  Y <- (X %*% Th %*% A) * exp(matrix(stats::rnorm(6 * 2 * n, sd = sd), 6, 2 * n))
  rownames(Y) <- paste0("v", 1:6)
  list(Y = Y, A = A)
}

test_that("anchored data: the test does not reject and the region is narrow", {
  skip_unless_full()
  d <- make_ident_data(TRUE)
  f <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  id <- nmfkc.ident(f, d$Y, d$A, region.n = 5000)
  expect_s3_class(id, "nmfkc.ident")
  expect_false(id$test$reject)
  expect_gt(id$test$pi.max, 0.9)
  expect_true(id$identified)                         # exact zeros in Xi.hat: the region is a point
  expect_lt(max(id$C.region.upper - id$C.region.lower), 1e-6 * max(colSums(id$Xi.hat)))
  expect_true(all(id$C >= id$C.region.lower - 1e-6 & id$C <= id$C.region.upper + 1e-6))
})

test_that("mixed data: the region has width and the repaired fit is exact", {
  skip_unless_full()
  d <- make_ident_data(FALSE)
  f <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  id <- nmfkc.ident(f, d$Y, d$A, region.n = 5000)
  expect_false(id$identified)
  expect_gt(max(id$C.region.upper - id$C.region.lower), 0.1)
  ## the repaired fit reproduces the maximum exactly and keeps object's basis names
  expect_lt(id$repair$gap, 1e-6)
  expect_s3_class(id$fit, "nmfkc")
  expect_identical(dimnames(id$C), dimnames(f$C))
  expect_true(all(id$C >= id$C.region.lower - 1e-6 & id$C <= id$C.region.upper + 1e-6))
  ## X stays in its region, columns sum to 1
  expect_equal(unname(colSums(id$X)), c(1, 1), tolerance = 1e-8)
  expect_true(all(id$X >= id$X.region.lower - 1e-6 & id$X <= id$X.region.upper + 1e-6))
  ## start = "center" also lands in the region
  idc <- nmfkc.ident(f, d$Y, d$A, region.n = 5000, start = "center")
  expect_true(all(idc$C >= idc$C.region.lower - 1e-6 & idc$C <= idc$C.region.upper + 1e-6))
})

test_that("profile intervals contain the identification region", {
  skip_unless_full()
  d <- make_ident_data(FALSE)
  f <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  id <- nmfkc.ident(f, d$Y, d$A, region.n = 5000, ci = TRUE)
  expect_true(all(id$C.ci.lower <= id$C.region.lower + 1e-6))
  expect_true(all(id$C.ci.upper >= id$C.region.upper - 1e-6))
  expect_true(all(is.finite(id$C.ci.upper)))
  expect_lt(id$ci.dip, 1e-6)
  s <- summary(id)
  expect_true(all(c("CI_low", "CI_high", "region_low", "region_high") %in% names(s$coefficients)))
})

test_that("more covariates than bases: only the test is returned", {
  skip_unless_full()
  set.seed(2)
  A <- rbind(g1 = rep(c(1, 0, 0), each = 15), g2 = rep(c(0, 1, 0), each = 15), g3 = rep(c(0, 0, 1), each = 15))
  X <- cbind(c(0.4, 0.3, 0.2, 0.1, 0), c(0, 0.1, 0.2, 0.3, 0.4))
  Y <- pmax(X %*% matrix(c(8, 0, 4, 4, 0, 8), 2, 3) %*% A + matrix(rnorm(225, sd = 0.2), 5, 45), 0)
  f <- nmfkc(Y, A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  id <- nmfkc.ident(f, Y, A)
  expect_null(id$Xi.hat)
  expect_true(is.logical(id$test$reject))
  expect_identical(id$fit, f)
})

test_that("the caller's random stream is restored", {
  skip_unless_full()
  d <- make_ident_data(FALSE)
  f <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  set.seed(99); a <- stats::runif(3)
  set.seed(99); invisible(nmfkc.ident(f, d$Y, d$A, region.n = 500, region.nstart = 1)); b <- stats::runif(3)
  expect_identical(a, b)
})

test_that("input checks", {
  skip_unless_full()
  d <- make_ident_data(TRUE)
  f <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  expect_error(nmfkc.ident(list(), d$Y, d$A), "class 'nmfkc'")
  expect_error(nmfkc.ident(f, d$Y, d$A[, -1]), "ncol")
  f3 <- nmfkc(d$Y, rbind(d$A, d$A[1, ] + d$A[2, ]), rank = 2, epsilon = 1e-4, verbose = FALSE)
  expect_error(nmfkc.ident(f3, d$Y, rbind(d$A, d$A[1, ] + d$A[2, ])), "full row rank")
})

test_that("region = FALSE returns the test only", {
  skip_unless_full()
  d <- make_ident_data(TRUE)
  f <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  a <- nmfkc.ident(f, d$Y, d$A, region = FALSE)
  b <- nmfkc.ident(f, d$Y, d$A, region.n = 500, region.nstart = 1)
  expect_null(a$Xi.hat)
  expect_identical(a$test, b$test)                    # the test does not depend on the region
})

test_that("summary(), print() and plot() of nmfkc.ident", {
  skip_unless_full()
  d <- make_ident_data(FALSE)
  f <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  id <- nmfkc.ident(f, d$Y, d$A, region.n = 2000, ci = TRUE)
  s <- summary(id)
  expect_s3_class(s, "summary.nmfkc.ident")
  expect_true(all(c("Basis", "Covariate", "Estimate", "region_low", "region_high", "CI_low", "CI_high", "nonzero")
                  %in% names(s$coefficients)))
  expect_identical(s$coefficients$nonzero, s$coefficients$CI_low > 0)
  expect_true(s$region.share >= 0 && s$region.share <= 1)
  expect_output(print(id), "Anchor test")
  expect_output(print(id), "Identification region of C")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(plot(id))
  expect_silent(plot(id, type = "X"))
  ## test only: summary says so, and plot() draws the ranges of the algebraic check
  a <- nmfkc.ident(f, d$Y, d$A, region = FALSE)
  expect_output(print(a), "not computed")
  expect_silent(plot(a))
  expect_silent(plot(a, type = "X"))
})

test_that("the repaired fit carries the basis names of the object (prefix, set by hand, bases swapped)", {
  skip_unless_full()
  d <- make_ident_data(FALSE)
  f <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  fF <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE, prefix = "F")
  fh <- f; colnames(fh$X) <- rownames(fh$C) <- rownames(fh$B) <- c("up", "down")
  fs <- fh; fs$X <- fh$X[, 2:1]; fs$C <- fh$C[2:1, ]; fs$B <- fh$B[2:1, ]   # the refit reorders these
  id0 <- nmfkc.ident(f, d$Y, d$A, region.n = 2000)
  ## every name or dimname of the result, the repaired fit included
  allnames <- function(z) {
    out <- c(names(z), unlist(dimnames(z)))
    if (is.list(z)) out <- c(out, unlist(lapply(z, allnames)))
    out
  }
  for (g in list(fF, fh, fs)) {
    nm <- colnames(g$X)
    id <- nmfkc.ident(g, d$Y, d$A, region.n = 2000)
    expect_identical(colnames(id$X), nm)
    expect_identical(rownames(id$C), nm)
    expect_identical(rownames(id$fit$B), nm)
    expect_identical(rownames(id$fit$B.prob), nm)
    expect_identical(colnames(id$fit$X.prob), nm)
    expect_identical(names(id$fit$criterion$anchors$X.anchor.purity), nm)
    expect_identical(rownames(id$C.region.lower), nm)
    expect_identical(unique(summary(id)$coefficients$Basis), nm)
    expect_false(any(grepl("^Basis", allnames(id[setdiff(names(id), "call")]))))
    ## the anchor summary of the repaired fit follows its order
    expect_identical(id$fit$criterion$anchors, nmfkc:::.nmfkc.anchor(id$fit$X, id$fit$C, d$A))
  }
  ## the values do not depend on the names (the same fit, renamed)
  idh <- nmfkc.ident(fh, d$Y, d$A, region.n = 2000)
  strip <- function(z) {
    if (is.list(z)) { z <- lapply(z, strip); names(z) <- NULL; return(z) }
    attributes(z) <- attributes(z)[intersect(names(attributes(z)), "dim")]; z
  }
  expect_identical(strip(idh$C), strip(id0$C))
  expect_identical(strip(idh$X), strip(id0$X))
  expect_identical(strip(idh$C.region.upper), strip(id0$C.region.upper))
})

test_that("H(rho) tests the entries of Xi.hat one by one; pi.max = 1 exactly when H(rho) is not rejected", {
  skip_unless_full()
  for (anch in c(TRUE, FALSE)) {
    d <- make_ident_data(anch, seed = 3)
    f <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
    id <- nmfkc.ident(f, d$Y, d$A, region = FALSE)
    ## direct implementation for Q = R = 2: rows j1 != j2, columns in both orders
    A <- d$A; Y <- d$Y; N <- ncol(Y); R <- nrow(A); Q <- 2; rho <- 0.5 / nrow(Y)
    W <- solve(A %*% t(A), A); Xi <- Y %*% t(W); E <- Y - Xi %*% A; hc <- N / (N - R); s <- colSums(Xi)
    se <- sapply(1:R, function(l) sqrt(rowSums(sweep(E, 2, W[l, ], "*")^2) * hc))
    tE <- ifelse(se > 0, Xi / se, ifelse(Xi > 0, Inf, ifelse(Xi < 0, -Inf, 0)))   # exact zeros: t = 0
    tS <- function(j, l) { psi <- E[j, ] * W[l, ] - rho * colSums(E) * W[l, ]
                           g <- Xi[j, l] - rho * s[l]; v <- sum(psi^2) * hc
                           if (v > 0) g / sqrt(v) else if (g >= 0) Inf else -Inf }
    cv <- qt(1 - 0.05 / Q^2, N - R); survive <- FALSE
    for (L in list(c(1, 2), c(2, 1))) for (j1 in 1:nrow(Y)) for (j2 in 1:nrow(Y)) if (j1 != j2)
      if (tE[j1, L[2]] <= cv && tE[j2, L[1]] <= cv && tS(j1, L[1]) >= -cv && tS(j2, L[2]) >= -cv) survive <- TRUE
    expect_identical(id$test$reject, !survive)
    expect_equal(id$test$crit, cv)
    expect_identical(id$test$pi.max == 1, !id$test$reject)
  }
})

test_that("screening drops columns whose sum is not significantly positive (no vacuous non-rejection)", {
  skip_unless_full()
  set.seed(11); n <- 40
  X <- cbind(c(0.40, 0.30, 0.20, 0.10, 0.00, 0.00),
             c(0.00, 0.00, 0.10, 0.20, 0.30, 0.40))
  ## g1 acts on basis 1 only, g2 on both bases (no anchor column for basis 2), z has no effect at all
  Th <- cbind(g1 = c(10, 0), g2 = c(2, 8), z = c(0, 0))
  A <- rbind(g1 = rep(c(1, 0), each = n), g2 = rep(c(0, 1), each = n), z = stats::runif(2 * n))
  Y <- (X %*% Th %*% A) * exp(matrix(stats::rnorm(6 * 2 * n, sd = 0.1), 6, 2 * n))
  Y <- pmax(Y, 0); rownames(Y) <- paste0("v", 1:6)
  f <- nmfkc(Y, A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  id0 <- nmfkc.ident(f, Y, A, screen = FALSE)
  id1 <- nmfkc.ident(f, Y, A)
  ## without screening, a candidate built on the empty column z survives
  expect_false(id0$test$reject)
  expect_true("z" %in% id0$test$candidate$column.names)
  expect_length(id0$test$screened, 0)
  ## with screening, z is dropped and H(rho) is rejected (basis 2 has no anchor column)
  expect_identical(names(id1$test$screened), "z")
  expect_true(id1$test$reject)
  expect_true(all(id1$test$colsum.t[c("g1", "g2")] > id1$test$crit.screen))
  expect_output(print(id1), "screened out")
  ## the rejection rests only on the screened-out column z: inconclusive (1.0.7)
  expect_true(id1$test$inconclusive)
  expect_false(id0$test$inconclusive)
  expect_output(print(id1), "inconclusive: rejected only because z was screened out")
  expect_false(any(grepl("inconclusive", capture.output(print(id0)))))
  ## the same at pi < 1 (membership contrasts)
  ip <- nmfkc.ident(f, Y, A, pi = 0.9, region = FALSE)
  ip0 <- nmfkc.ident(f, Y, A, pi = 0.9, region = FALSE, screen = FALSE)
  expect_identical(ip$test$inconclusive, ip$test$reject && !ip0$test$reject)
  ## a rejection that stays without screening is not inconclusive: g1 and g2 both act on both bases
  Th2 <- cbind(g1 = c(10, 5), g2 = c(2, 8), z = c(0, 0))
  Y2 <- (X %*% Th2 %*% A) * exp(matrix(stats::rnorm(6 * 2 * n, sd = 0.1), 6, 2 * n))
  Y2 <- pmax(Y2, 0); rownames(Y2) <- paste0("v", 1:6)
  f2 <- nmfkc(Y2, A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  id2 <- nmfkc.ident(f2, Y2, A, region = FALSE)
  id20 <- nmfkc.ident(f2, Y2, A, region = FALSE, screen = FALSE)
  expect_identical(names(id2$test$screened), "z")
  expect_true(id2$test$reject); expect_true(id20$test$reject)
  expect_false(id2$test$inconclusive)
  expect_false(any(grepl("inconclusive", capture.output(print(id2)))))
  ## when no column is screened out, the test is exactly the one without screening
  d <- make_ident_data(TRUE)
  fa <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  a0 <- nmfkc.ident(fa, d$Y, d$A, region = FALSE, screen = FALSE)
  a1 <- nmfkc.ident(fa, d$Y, d$A, region = FALSE)
  keep <- c("pi", "rho", "alpha", "reject", "pi.max", "rho.max", "pi.point", "crit", "candidate")
  expect_length(a1$test$screened, 0)
  expect_identical(a1$test[keep], a0$test[keep])
  expect_false(a1$test$inconclusive)
})

## Data with given OLS coefficients (P x 2, two groups of n) and HC1 covariance F_l F_l' of column l.
make_ident_gap <- function(Xi, Fl, n = 50) {
  P <- nrow(Xi); N <- 2 * n
  A <- rbind(g1 = rep(c(1, 0), each = n), g2 = rep(c(0, 1), each = n))
  H <- qr.Q(qr(cbind(1, stats::contr.poly(n)[, 1:P])))[, -1, drop = FALSE]
  E <- cbind(Fl[[1]] %*% t(H), Fl[[2]] %*% t(H)) * n / sqrt(N / (N - 2))
  list(Y = Xi %*% A + E, A = A)
}

test_that("rho.max and pi.max are the largest values not rejected when these do not form an interval", {
  skip_unless_full()
  ## rho: not rejected on [0, 0.4296] and [0.6149, 0.9180] (column 1 has a column-sum t of 1.75, below the
  ## critical value of the test); the bisection of 1.0.6 returned 0.4296
  d <- make_ident_gap(cbind(c(.70, .02, 1.03), c(.04, 2, .30)),
                      list(rbind(c(.45, .01, 0), c(0, 0, .04), c(.55, -.01, -.04)), diag(.05, 3)))
  f <- nmfkc:::.nid.ols(d$Y, d$A); cv <- stats::qt(1 - 0.05 / 4, 98)
  nr <- function(r) !nmfkc:::.nid.decide.rho(f, 2, r, cv, select = FALSE)$reject
  expect_identical(c(nr(0.2), nr(0.5), nr(0.8), nr(0.95)), c(TRUE, FALSE, TRUE, FALSE))
  rm <- nmfkc:::.nid.max.rho(f, 2, cv)
  expect_equal(rm, 0.9179719, tolerance = 1e-6)
  expect_true(nr(rm - 1e-8)); expect_false(nr(rm + 1e-8))
  ## pi at rho = 0: not rejected on [0.5, 0.7009] and [0.8966, 0.9817]; the bisection returned 0.7009
  d <- make_ident_gap(cbind(c(-.11, .02, 1.09), c(.17, .34, .49)),
                      list(diag(c(.055, .006, .01)), diag(c(.08, .01, .01))))
  f <- nmfkc:::.nid.ols(d$Y, d$A)
  np <- function(p) !nmfkc:::.nid.decide(f, 2, p, 0, cv, select = FALSE)$reject
  expect_identical(c(np(0.6), np(0.8), np(0.95), np(0.99)), c(TRUE, FALSE, TRUE, FALSE))
  pm <- nmfkc:::.nid.max.pi(f, 2, 0, cv, cv)
  expect_equal(pm, 0.9817078, tolerance = 1e-6)
  expect_true(np(pm - 1e-8)); expect_false(np(pm + 1e-8))
  ## every value rejected: -Inf
  f$Xi[] <- 1; f$s <- colSums(f$Xi)
  expect_identical(nmfkc:::.nid.max.rho(f, 2, cv), -Inf)
})
