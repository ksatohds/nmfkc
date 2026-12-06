## nmfkc(C.anchor = ...): anchor columns of C held as zeros, basis q anchored at the q-th column given.

make_ca_data <- function(seed = 20261206, n = 30) {
  set.seed(seed)
  X <- rbind(c(.30, 0), c(0, .25), c(.20, .15), c(.15, .25), c(.20, .15), c(.15, .20))
  X <- sweep(X, 2, colSums(X), "/")
  Th <- rbind(c(10, 0, 6), c(0, 8, 5))
  g <- rep(1:3, each = n); A <- t(sapply(1:3, function(k) as.numeric(g == k)))
  rownames(A) <- paste0("g", 1:3)
  Y <- pmax(X %*% Th %*% A + matrix(stats::rnorm(6 * 3 * n, sd = 0.3), 6, 3 * n), 0)
  rownames(Y) <- paste0("v", 1:6)
  list(Y = Y, A = A)
}

test_that("C.anchor holds the zeros, keeps the basis order and is recorded", {
  skip_unless_full()
  d <- make_ca_data()
  f <- nmfkc(d$Y, d$A, rank = 2, C.anchor = c(2, 1), epsilon = 1e-10, verbose = FALSE)
  expect_identical(unname(f$C.anchor), c(2L, 1L))
  expect_true(f$C[2, 2] == 0 && f$C[1, 1] == 0 && f$C[1, 2] > 0 && f$C[2, 1] > 0)
  expect_identical(unname(f$C.zero), matrix(c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE), 2))
  g <- nmfkc(d$Y, d$A, rank = 2, C.anchor = c("g2", "g1"), epsilon = 1e-10, verbose = FALSE)
  expect_identical(g$C, f$C); expect_identical(g$X, f$X)
  ## the fit without the constraint is not changed by the new code path
  h <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-10, verbose = FALSE)
  expect_null(h$C.anchor); expect_null(h$C.zero)
})

test_that("X.anchor + C.anchor equals X.anchor + C.init with the same zeros", {
  skip_unless_full()
  d <- make_ca_data()
  a <- nmfkc(d$Y, d$A, rank = 2, X.anchor = c(1, 2), C.anchor = c(1, 2), epsilon = 1e-10, verbose = FALSE)
  C0 <- matrix(1, 2, 3); C0[2, 1] <- 0; C0[1, 2] <- 0
  b <- nmfkc(d$Y, d$A, rank = 2, X.anchor = c(1, 2), C.init = C0, epsilon = 1e-10, verbose = FALSE)
  expect_identical(a$X, b$X); expect_identical(a$C, b$C)
  expect_identical(a$C.zero, b$C.zero)
  ## zeros of C.init are kept together with the anchor zeros
  C1 <- matrix(1, 2, 3); C1[1, 3] <- 0
  e <- nmfkc(d$Y, d$A, rank = 2, X.anchor = c(1, 2), C.anchor = c(1, 2), C.init = C1, epsilon = 1e-10,
             verbose = FALSE)
  expect_true(all(e$C[c(2, 3, 5)] == 0) && all(e$C[c(1, 4, 6)] > 0))
})

test_that("C.anchor: refit.basis holds the anchors and passes C.anchor to the re-fits", {
  skip_unless_full()
  d <- make_ca_data()
  f <- nmfkc(d$Y, d$A, rank = 2, X.anchor = c(1, 2), C.anchor = c(1, 2), epsilon = 1e-12, maxit = 2e5,
             verbose = FALSE)
  r <- expect_no_warning(nmfkc.inference(f, d$Y, d$A, method = "refit.basis", wild.B = 10))
  expect_identical(r$refit.info$refit.args$C.anchor, c(1L, 2L))
  expect_true(all(r$C.boot.draws[c(2, 3), ] == 0))
  expect_false(is.null(r$C.se.joint))
  ## C anchors alone identify the fit too (the mirror image of X.anchor)
  g <- nmfkc(d$Y, d$A, rank = 2, C.anchor = c(1, 2), epsilon = 1e-12, maxit = 2e5, verbose = FALSE)
  s <- suppressWarnings(nmfkc.inference(g, d$Y, d$A, method = "refit.basis", wild.bootstrap = FALSE))
  expect_true(all(is.finite(s$C.se.joint)))
})

test_that("C.anchor: argument checks", {
  skip_unless_full()
  d <- make_ca_data()
  expect_error(nmfkc(d$Y, rank = 2, C.anchor = c(1, 2), verbose = FALSE), "needs covariates")
  expect_error(nmfkc(d$Y, d$A, rank = 2, C.anchor = 1, verbose = FALSE), "one anchor column per basis")
  expect_error(nmfkc(d$Y, d$A, rank = 2, C.anchor = c(1, 1), verbose = FALSE), "repeats")
  expect_error(nmfkc(d$Y, d$A, rank = 2, C.anchor = c(1, 4), verbose = FALSE), "between 1 and")
  expect_error(nmfkc(d$Y, d$A, rank = 2, C.anchor = c("g1", "zz"), verbose = FALSE), "not in A")
  expect_error(nmfkc(d$Y, d$A, rank = 2, C.anchor = "spa", verbose = FALSE), "does not choose")
  expect_error(nmfkc(d$Y, d$A, rank = 2, X.anchor = "spa", C.anchor = c(1, 2), verbose = FALSE), "spa")
  C0 <- matrix(1, 2, 3); C0[1, 1] <- 0
  expect_error(nmfkc(d$Y, d$A, rank = 2, C.anchor = c(1, 2), C.init = C0, verbose = FALSE), "own basis")
})
