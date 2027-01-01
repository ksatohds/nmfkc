## nmf.sir(): inverse regression by NMF, and its contrasts

## two components on a background of 5
.sir_data <- function(N = 300, seed = 1,
                      amount = function(y) rbind(50 * pmax(y - 0.6, 0),
                                                 20 * exp(-((y - 0.5) / 0.08)^2))) {
  set.seed(seed); y <- runif(N)
  X <- cbind(c(4, 3, 2, 1, 0, 0, 0, 0), c(0, 0, 0, 1, 1, 2, 3, 3)) / 10
  Y <- 5 + X %*% amount(y) + matrix(rnorm(8 * N), 8)
  rownames(Y) <- paste0("v", 1:8)
  list(Y = Y, y = y, X = X)
}

test_that("nmf.sir() recovers components, background and rank", {
  skip_unless_full()
  d <- .sir_data()
  expect_silent(f <- nmf.sir(d$Y, d$y, nstart = 10))
  expect_s3_class(f, "nmf.sir")
  expect_equal(f$rank, 2)
  expect_equal(f$rank.selected, 2)
  o <- if (f$X[1, 1] > f$X[1, 2]) 1:2 else 2:1
  expect_lt(max(abs(f$X[, o] - d$X)), 0.03)
  expect_equal(unname(colSums(f$X)), c(1, 1), tolerance = 1e-8)
  expect_true(all(f$X >= 0) && all(f$C >= 0))
  expect_lt(max(abs(f$background - 5)), 0.2)
  expect_equal(dim(f$C), c(2L, 10L))
  expect_equal(f$dims, c(P = 8L, N = 300L, Q = 2, H = 10L))
  expect_true(all(f$Y.selected) && !any(f$Y.retained))
  expect_equal(rownames(f$direction), rownames(d$Y))
  ## definitions
  expect_equal(unname(f$direction), unname(f$L %*% f$X))
  expect_equal(unname(f$score), unname(crossprod(d$Y - rowMeans(d$Y), f$direction)))
  expect_equal(unname(f$Y.mean), unname(rowMeans(d$Y)))
  expect_equal(f$y.slice, as.vector(tapply(d$y, f$slice, mean)))
  expect_equal(f$slice.prob, tabulate(f$slice) / 300)
  k <- f$exchange.pairs[, 1]
  expect_equal(f$exchange[, 1], f$direction[, k[1]] / f$tau[k[1]] -
                                f$direction[, k[2]] / f$tau[k[2]])
  ## r.squared.uncentered is that of the factorization
  expect_equal(f$r.squared.uncentered, f$nmfkc$r.squared.uncentered, tolerance = 1e-8)
  expect_output(print(f), "rank = 2")
})

test_that("nmf.sir() keeps the values of the research code", {
  skip_unless_full()
  d <- .sir_data()
  f <- nmf.sir(d$Y, d$y, rank = 2, nstart = 10, seed = 1)
  ct <- nmf.sir.contrast(f, 0.5, 0.9)
  expect_equal(f$rho, 0.6868759, tolerance = 1e-6)
  expect_equal(f$tau, c(0.8964243, 1.103576), tolerance = 1e-6)
  expect_equal(unname(ct$change[, 1]),
               c(5.703519, 4.378295, 2.906488, -0.1715069,
                 -1.522186, -2.988346, -4.874425, -4.695614), tolerance = 1e-6)
  expect_equal(unname(ct$direction[, 1]),
               c(4.829916, 4.626644, 2.66283, -0.1609559,
                 -1.514052, -2.941389, -4.273049, -4.142095), tolerance = 1e-6)
  ## both estimates of the covariance are the diagonal one: not decided by rounding
  expect_equal(f$cov.rank, 0)
  expect_equal(f$cov.lambda, 1)
  expect_equal(f$cov.type, "eigen")
  ## a background that does not fit is determined again by linear programming
  d <- .sir_data(amount = function(y) rbind(20 * y, 20 * exp(-((y - 0.5) / 0.15)^2)))
  w <- testthat::capture_warnings(f <- nmf.sir(d$Y, d$y, rank = 2, nstart = 10, seed = 1))
  expect_true(f$diagnostics$background.lp)
  expect_equal(f$rho, 0.7432557, tolerance = 1e-6)
  expect_equal(unname(f$background),
               c(6.251079, 6.184012, 5.570154, 5.4183,
                 4.959563, 4.961495, 5.18496, 5.219908), tolerance = 1e-6)
  expect_true(any(grepl("background check", w)))
  expect_false(anyDuplicated(w) > 0)
})

test_that("the linear programs for the background are solved", {
  skip_unless_full()
  ## optimum over the vertices: every choice of ncol(A) rows of A z <= b
  vertices <- function(a, A, b) {
    best <- -Inf
    for (k in utils::combn(nrow(A), ncol(A), simplify = FALSE)) {
      if (rcond(A[k, ]) < 1e-10) next         # parallel: a "vertex" at 1e14
      z <- solve(A[k, ], b[k])
      if (all(A %*% z <= b + 1e-8)) best <- max(best, sum(a * z))
    }
    best
  }
  prob <- function(s, P, Q, sd) {
    set.seed(s)
    M <- matrix(rexp(P * Q) * rbinom(P * Q, 1, 0.6), P) %*% matrix(runif(Q * 10), Q)
    se <- runif(P, 0.02, 0.1); g <- apply(M, 1, min) + rnorm(P, 0, sd)
    list(U = svd(M - rowMeans(M))$u[, 1:Q] / se, d = (rowMeans(M) - g) / se)
  }
  n <- c(one = 0, both = 0)
  for (s in 1:25) {
    p <- prob(s, 8, 2, 0.05); r <- .nmf.sir.lp(p$U, p$d)
    expect_equal(r$rho, -vertices(c(0, 0, -1), rbind(cbind(-p$U, -1), c(0, 0, -1)), c(-p$d, 0)),
                 tolerance = 1e-6)
    if (r$rho > 1) { n["one"] <- n["one"] + 1; expect_null(r$w) } else {
      n["both"] <- n["both"] + 1
      expect_true(all(-p$U %*% r$w <= 1 - p$d + 1e-6))
      expect_equal(-sum(p$U %*% r$w), vertices(-colSums(p$U), -p$U, 1 - p$d), tolerance = 1e-6)
    }
  }
  expect_true(all(n > 0))                     # both outcomes occur
  ## larger ones: optima found by lpSolve 5.6.23
  ref <- rbind(c(40, 4, 0, -701.011725), c(150, 3, 0.358973568, -2700.68074),
               c(300, 5, 0.0837712128, -7301.6794))
  for (s in 1:3) {
    p <- prob(s, ref[s, 1], ref[s, 2], 0.02); r <- .nmf.sir.lp(p$U, p$d)
    expect_lt(abs(r$rho - ref[s, 3]), 1e-6)
    expect_equal(-sum(p$U %*% r$w), ref[s, 4], tolerance = 1e-7)
    expect_true(all(-p$U %*% r$w <= 1 - p$d + 1e-6))
  }
  expect_equal(.nmf.sir.lp(p$U, -abs(p$d))$rho, 0)
  expect_null(.nmf.sir.lp(p$U, p$d / 0))
  ## not solved: said, and the background is left as it is
  f <- nmf.sir
  environment(f) <- list2env(list(.nmf.sir.lp = function(U, d) NULL), parent = environment(nmf.sir))
  d <- .sir_data(amount = function(y) rbind(20 * y, 20 * exp(-((y - 0.5) / 0.15)^2)))
  w <- testthat::capture_warnings(r <- f(d$Y, d$y, rank = 2, nstart = 3))
  expect_true(any(grepl("not solved", w)))
  expect_true(is.na(r$diagnostics$background.lp))
})

test_that("nmf.sir.contrast() gives the change X h and the direction L X h", {
  skip_unless_full()
  d <- .sir_data()
  f <- nmf.sir(d$Y, d$y, rank = 2, nstart = 5)
  ct <- nmf.sir.contrast(f, c(0.5, 0.2), c(0.9, 0.5), Y = d$Y)
  a <- function(t) sapply(1:2, function(k) approx(f$y.slice, f$C[k, ], t)$y)
  expect_equal(unname(ct$amount[, 1]), a(0.9) - a(0.5))
  expect_equal(unname(ct$change), unname(f$X %*% ct$amount))
  expect_equal(unname(ct$direction), unname(f$L %*% f$X %*% ct$amount))
  expect_equal(unname(ct$score), unname(f$score %*% ct$amount))
  ## the score separates the two responses
  s <- ct$score[, 1]
  expect_gt(t.test(s[abs(d$y - 0.9) < 0.05], s[abs(d$y - 0.5) < 0.05])$statistic, 10)
  ## outside the range of the slices there is no amount
  expect_true(all(is.na(nmf.sir.contrast(f, 0.5, 2)$change)))
  expect_null(nmf.sir.contrast(f, 0.2, 0.5)$score)
  expect_error(nmf.sir.contrast(f, 1:2, 1), "same length")
  expect_error(nmf.sir.contrast(f, 0.2, 0.5, Y = d$Y[1:4, ]), "rows")
  expect_error(nmf.sir.contrast(list(), 0, 1), "nmf.sir")
})

test_that("nmf.sir(): random stream, cores, constant variables, compositions", {
  skip_unless_full()
  d <- .sir_data()
  strip <- function(f) { f$call <- NULL; f$nmfkc$runtime <- NULL; f }
  set.seed(5); before <- .Random.seed
  f <- nmf.sir(d$Y, d$y, rank = 2, nstart = 4)
  expect_identical(.Random.seed, before)
  expect_identical(strip(nmf.sir(d$Y, d$y, rank = 2, nstart = 4)), strip(f))
  if (.Platform$OS.type != "windows")
    expect_equal(nmf.sir(d$Y, d$y, rank = 2, nstart = 4, cores = 2)[c("X", "C", "L")],
                 f[c("X", "C", "L")], tolerance = 0)
  ## a constant variable is left out and comes back as zero
  Y1 <- rbind(d$Y[1:3, ], const = 7, d$Y[4:8, ])
  f1 <- nmf.sir(Y1, d$y, rank = 2, nstart = 4)
  expect_equal(f1$X[-4, ], f$X)
  expect_true(all(f1$X[4, ] == 0) && is.na(f1$background[4]) && !f1$Y.selected[4])
  expect_equal(nmf.sir.contrast(f1, 0.5, 0.9, Y = Y1)$score,
               nmf.sir.contrast(f, 0.5, 0.9, Y = d$Y)$score)
  ## a variable unrelated to y is not selected
  set.seed(6); f2 <- nmf.sir(rbind(d$Y, noise = rnorm(300)), d$y, rank = 2, nstart = 4)
  expect_false(f2$Y.selected[["noise"]])
  expect_true(all(f2$X["noise", ] == 0))
  ## constant total
  Yc <- 100 * sweep(d$Y, 2, colSums(d$Y), "/")
  w <- testthat::capture_warnings(fc <- nmf.sir(Yc, d$y, rank = 2, nstart = 4))
  expect_true(any(grepl("linear constraint", w)))
  expect_equal(fc$diagnostics$n.constraint, 1)
})

test_that("nmf.sir(type = \"kernel\") gives amounts close to those of the slices", {
  skip_unless_full()
  d <- .sir_data()
  f <- nmf.sir(d$Y, d$y, rank = 2, nstart = 4)
  k <- nmf.sir(d$Y, d$y, rank = 2, type = "kernel", nstart = 4)
  expect_equal(k$type, "kernel")
  expect_equal(dim(k$C), dim(f$C))
  o <- max.col(t(cor(f$X, k$X)))
  expect_gt(min(diag(cor(t(f$C), t(k$C[order(o), ])))), 0.95)
  expect_true(is.na(k$diagnostics$rank.judge))
})

test_that("nmf.sir() checks its input", {
  skip_unless_full()
  d <- .sir_data(60)
  expect_error(nmf.sir(d$Y, d$y, rank = 1), "at least 2")
  expect_error(nmf.sir(d$Y, d$y, rank = 2.5), "integer")
  expect_error(nmf.sir(d$Y, d$y[-1], rank = 2), "length")
  expect_error(nmf.sir(d$Y, factor(round(d$y)), rank = 2), "numeric")
  Y <- d$Y; Y[1, 1] <- NA
  expect_error(nmf.sir(Y, d$y, rank = 2), "missing")
  Y[1, 1] <- Inf
  expect_error(nmf.sir(Y, d$y, rank = 2), "infinite")
  expect_error(nmf.sir(d$Y, rep(1, 60), rank = 2), "does not vary")
  expect_error(nmf.sir(d$Y, d$y, rank = 9), "fewer selected variables")
  set.seed(2)
  expect_error(nmf.sir(matrix(rnorm(480), 8), d$y, rank = 2), "no variable")
  expect_warning(nmf.sir(.sir_data()$Y, .sir_data()$y, rank = 2, nstart = 2, nslices = 5),
                 "unknown option")
})
