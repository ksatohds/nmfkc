## nmfkc.net(type = "tri", A = ): Y ~ A' X C X' A

## N nodes in K categories; the categories 1..K/2 and the rest form two bundles
make_cov_net <- function(K = 6, n = 5, seed = 1, sd = 0.3) {
  set.seed(seed)
  cat_of <- rep(seq_len(K), each = n)
  A <- 1 * outer(seq_len(K), cat_of, "==")
  dimnames(A) <- list(paste0("cat", seq_len(K)), paste0("node", seq_along(cat_of)))
  b <- cat_of > K / 2
  Y <- ifelse(outer(b, b, "=="), 3, 1) + matrix(abs(rnorm(length(b)^2, sd = sd)), length(b))
  Y <- (Y + t(Y)) / 2
  dimnames(Y) <- list(colnames(A), colnames(A))
  list(Y = Y, A = A, bundle = b + 1L)
}
upd <- function(f) sum(diff(f$objfunc.iter) > 1e-9 * abs(f$objfunc.iter[-1]))


test_that("a covariate fit has the documented shape and the identities hold", {
  d <- make_cov_net()
  f <- nmfkc.net(d$Y, rank = 2, A = d$A, diag.exclude = TRUE, epsilon = 1e-8)
  expect_s3_class(f, c("nmfkc.net.cov", "nmfkc.net.tri", "nmfkc.net", "nmfkc", "nmf"),
                  exact = TRUE)
  expect_equal(dim(f$X), c(6, 2)); expect_equal(dim(f$Z), c(30, 2))
  expect_equal(unname(colSums(f$X)), c(1, 1))
  expect_identical(f$C, t(f$C)); expect_true(all(f$C >= 0))
  expect_equal(f$Z, t(d$A) %*% f$X)
  expect_equal(fitted(f), t(d$A) %*% f$X %*% f$C %*% t(f$X) %*% d$A)
  expect_equal(residuals(f, d$Y), d$Y - f$XB)
  ## the two bundles of categories, and through them the nodes, are recovered
  expect_equal(length(unique(paste(f$Z.cluster, d$bundle))), 2)
  expect_identical(rownames(f$X), rownames(d$A))
  expect_identical(rownames(f$Z), colnames(d$A))
  ## fit statistics leave the diagonal out
  off <- row(d$Y) != col(d$Y); e <- (d$Y - f$XB)[off]; y <- d$Y[off]
  expect_equal(f$objfunc, sum(e^2))
  expect_equal(f$r.squared.overall, 1 - sum(e^2) / sum((y - mean(y))^2))
  expect_equal(f$r.squared, cor(y, f$XB[off])^2)
  expect_equal(f$sigma, sqrt(mean(e^2))); expect_equal(f$mae, mean(abs(e)))
  expect_true(f$converged)
  out <- capture.output(print(summary(f)))
  expect_true(any(grepl("Y(30,30)~A'(30,6)X(6,2)C(2,2)X'A", out, fixed = TRUE)))
  expect_true(any(grepl("1 - SSE/SST", out, fixed = TRUE)))
  expect_false(any(grepl("1 - SSE/SST", fixed = TRUE,
                         capture.output(print(summary(nmfkc.net(d$Y, 2)))))))
})


test_that("A = I reproduces the fit without covariates", {
  d <- make_cov_net(K = 4, n = 4, seed = 2)
  N <- nrow(d$Y)
  set.seed(5)
  X0 <- matrix(runif(N * 2), N); C0 <- matrix(1, 2, 2)
  ## the same path, iteration by iteration, as long as no step is damped
  net <- function(...) suppressWarnings(
    nmfkc.net(d$Y, 2, X.init = X0, C.init = C0, epsilon = 1e-10, maxit = 300, ...))
  f0 <- net(); f1 <- net(A = diag(N), C.polish = FALSE)
  expect_identical(f1$n.damped, 0L)
  expect_equal(f1$objfunc.iter, f0$objfunc.iter, tolerance = 1e-10)
  expect_equal(unname(f1$XB), unname(f0$XB), tolerance = 1e-10)
  expect_equal(f1$Z, f1$X, ignore_attr = TRUE)
})


test_that("the objective never increases, observed entries only", {
  d <- make_cov_net(seed = 3, sd = 2)
  A <- rbind(d$A, dense = seq(0.1, 1, length.out = ncol(d$A)))
  W <- matrix(1, 30, 30); set.seed(4); W[sample(900, 150)] <- 0; W <- W * t(W)
  Yna <- d$Y; Yna[W == 0] <- NA
  net <- function(...) suppressWarnings(nmfkc.net(...))    # stops at maxit
  for (s in 1:3) {
    a <- list(rank = 3, A = A, X.init = "runif", seed = s, epsilon = 1e-9, maxit = 1000)
    expect_equal(upd(do.call(net, c(list(d$Y), a))), 0)
    expect_equal(upd(do.call(net, c(list(d$Y, diag.exclude = TRUE), a))), 0)
    fw <- do.call(net, c(list(d$Y, Y.weights = W), a))
    expect_equal(upd(fw), 0)
  }
  expect_equal(fw$objfunc, sum((W * (d$Y - fw$XB))^2))
  ## NA and weight 0 are the same, whatever stood at the masked entries
  fn <- do.call(net, c(list(Yna), a))
  expect_identical(fn$XB, fw$XB)
  Y2 <- d$Y; Y2[W == 0] <- 99
  expect_identical(do.call(net, c(list(Y2, Y.weights = W), a))$XB, fw$XB)
  ## NA stays unobserved when weights are given too
  expect_identical(do.call(net, c(list(Yna, Y.weights = matrix(1, 30, 30)), a))$XB,
                   fw$XB)
  ## the diagonal through diag.exclude or through weights
  Wd <- matrix(1, 30, 30); diag(Wd) <- 0
  expect_equal(do.call(net, c(list(d$Y, Y.weights = Wd), a))$XB,
               do.call(net, c(list(d$Y, diag.exclude = TRUE), a))$XB)
})


test_that("the final C is the non-negative least squares solution given X", {
  d <- make_cov_net(seed = 6, sd = 2)
  W <- matrix(1, 30, 30); set.seed(7); W[sample(900, 100)] <- 0; W <- W * t(W)
  for (w in list(NULL, W)) {
    a <- list(d$Y, rank = 3, A = d$A, diag.exclude = TRUE, Y.weights = w, epsilon = 1e-6)
    f  <- do.call(nmfkc.net, a)
    f0 <- do.call(nmfkc.net, c(a, C.polish = FALSE))
    expect_identical(f$C.polish.status, "ok"); expect_identical(f0$C.polish.status, "off")
    expect_identical(f$X, f0$X); expect_lte(f$objfunc, f0$objfunc)
    ## Karush-Kuhn-Tucker conditions on the observed entries
    obs <- if (is.null(w)) matrix(1, 30, 30) else w
    diag(obs) <- 0
    G <- t(f$Z) %*% (obs * (d$Y - f$XB)) %*% f$Z
    sc <- max(abs(t(f$Z) %*% (obs * d$Y) %*% f$Z))
    expect_true(all(G <= 1e-8 * sc)); expect_true(all(abs(G[f$C > 0]) <= 1e-8 * sc))
  }
  ## a constrained case: the unconstrained solution has a negative entry
  H <- matrix(c(2, 1.9, 1.9, 2), 2); b <- c(1, 0.2)
  x <- nmfkc:::.nmfkc.nnls.quad(H, b)
  expect_equal(x, c(0.5, 0)); expect_true((b - H %*% x)[2] <= 0)
})


test_that("zeros of X.init are kept: hard partitions and empty bundles", {
  d <- make_cov_net()
  X0 <- matrix(0, 6, 2); X0[1:3, 1] <- 1; X0[4:6, 2] <- 1
  f <- nmfkc.net(d$Y, 2, A = d$A, X.init = X0, diag.exclude = TRUE)
  expect_identical(unname(f$X > 0), X0 > 0)
  X3 <- cbind(X0, 0)
  g <- nmfkc.net(d$Y, 3, A = d$A, X.init = X3, diag.exclude = TRUE)
  expect_equal(sum(colSums(g$X) == 0), 1); expect_true(all(is.finite(g$XB)))
  expect_equal(g$C.polish.unident, 3)
  expect_equal(g$objfunc, f$objfunc, tolerance = 1e-6)
  ## X = I: one bundle per covariate, C the links between the covariates
  u <- nmfkc.net(d$Y, 6, A = d$A, X.init = diag(6), C.init = matrix(1, 6, 6))
  expect_equal(unname(u$X), diag(6))
  m <- d$A %*% d$Y %*% t(d$A) / 25
  expect_equal(unname(u$C), unname(m), tolerance = 1e-6)
})


test_that("X.anchor holds the anchors and accepts indices and names", {
  d <- make_cov_net(seed = 8)
  f <- nmfkc.net(d$Y, 2, A = d$A, X.anchor = c(5, 2), diag.exclude = TRUE)
  expect_equal(f$X.anchor, c(Basis1 = 5L, Basis2 = 2L))
  expect_true(f$X[5, 1] > 0 && f$X[5, 2] == 0 && f$X[2, 2] > 0 && f$X[2, 1] == 0)
  g <- nmfkc.net(d$Y, 2, A = d$A, X.anchor = c("cat5", "cat2"), diag.exclude = TRUE)
  expect_identical(g$X, f$X); expect_identical(g$C, f$C)
  s <- nmfkc.net(d$Y, 2, A = d$A, X.anchor = "spa", diag.exclude = TRUE)
  expect_equal(length(unique(s$X.anchor > 3)), 2)       # one in each bundle
  expect_equal(upd(s), 0)
  expect_error(nmfkc.net(d$Y, 2, A = d$A, X.anchor = c(1, 1)), "distinct")
  expect_error(nmfkc.net(d$Y, 2, A = d$A, X.anchor = c("cat1", "no")), "by name")
  expect_error(nmfkc.net(d$Y, 2, A = d$A, X.anchor = 1:2, X.init = matrix(1, 6, 2)),
               "cannot be combined")
  expect_error(nmfkc.net(d$Y, 2, X.anchor = 1:2), "not available")
})


test_that("the anchor start is stable for an ill-conditioned kernel", {
  set.seed(13)
  u <- matrix(runif(60), 30)
  A <- exp(-as.matrix(dist(u))^2 / 0.12)
  Y <- A %*% diag(runif(30)) %*% A
  Y2 <- Y * (1 + 1e-14 * outer(rep(c(-1, 1), 15), rep(1, 30), "*"))
  Y2 <- (Y2 + t(Y2)) / 2
  expect_gt(kappa(A, exact = TRUE), 1e4)
  M <- nmfkc:::.nmfkc.net.cov.M0(Y, t(A)); M2 <- nmfkc:::.nmfkc.net.cov.M0(Y2, t(A))
  expect_lt(max(abs(M - M2)) / max(M), 1e-7)
})


test_that("every start works and the fit leaves the random stream alone", {
  d <- make_cov_net(seed = 9)
  for (m in c("kmeans", "kmeansar", "kmeans++", "nndsvd", "runif", "random",
              "spa", "kmeans_ind")) {
    f <- nmfkc.net(d$Y, 2, A = d$A, X.init = m, diag.exclude = TRUE, epsilon = 1e-8)
    expect_true(all(is.finite(f$X)) && f$r.squared.overall > 0.8, label = m)
  }
  set.seed(42); u <- runif(3)
  set.seed(42); invisible(nmfkc.net(d$Y, 2, A = d$A, nstart = 2)); expect_identical(runif(3), u)
  f1 <- nmfkc.net(d$Y, 3, A = d$A, X.init = "runif")
  f5 <- nmfkc.net(d$Y, 3, A = d$A, X.init = "runif", nstart = 5)
  expect_lte(f5$objfunc, f1$objfunc)
})


test_that("predict() gives the links and memberships of new nodes", {
  d <- make_cov_net(seed = 10)
  f <- nmfkc.net(d$Y, 2, A = d$A, diag.exclude = TRUE)
  expect_equal(predict(f), f$XB)
  expect_equal(unname(predict(f, newA = d$A[, 3:7])), unname(f$XB[3:7, ]))
  new <- cbind(u = c(1, 0, 0, 0, 0, 0), v = c(0, 0, 0, 0, 1, 1), z = 0)
  M <- f$X %*% f$C %*% t(f$X)
  expect_equal(predict(f, newA = new), t(new) %*% M %*% d$A)
  expect_equal(predict(f, newA = new, newA2 = new), t(new) %*% M %*% new)
  p <- predict(f, newA = new, type = "membership")
  expect_equal(unname(rowSums(p)), c(1, 1, 0)); expect_identical(rownames(p), colnames(new))
  expect_error(predict(f, newA = matrix(1, 5, 2)), "one row per covariate")
})


test_that("a covariate that is zero at every node gets a zero row in X", {
  d <- make_cov_net(seed = 11)
  A <- rbind(d$A, unused = 0)
  f <- nmfkc.net(d$Y, 2, A = A, X.init = "runif")
  expect_equal(unname(f$X["unused", ]), c(0, 0)); expect_true(is.na(f$X.cluster[["unused"]]))
  A2 <- d$A; A2[, 1] <- 0
  g <- nmfkc.net(d$Y, 2, A = A2)
  expect_true(is.na(g$Z.cluster[[1]])); expect_equal(unname(g$XB[1, ]), rep(0, 30))
  expect_error(nmfkc.net(d$Y, 2, A = A, X.anchor = c(1, 7)), "zero at every node")
})


test_that("ECV, rank and consensus accept A", {
  d <- make_cov_net(seed = 12, sd = 1)
  cv <- suppressMessages(nmfkc.net.ecv(d$Y, rank = 1:3, A = d$A, diag.exclude = TRUE,
                                       pred = TRUE, nfolds = 4))
  expect_true(all(is.finite(cv$r.squared.cv)))
  expect_gt(cv$r.squared.cv[[2]], cv$r.squared.cv[[1]])
  ## one cell by hand
  W <- matrix(1, 30, 30); W[cv$folds[[2]]] <- 0; W <- W * t(W); diag(W) <- 0
  f <- nmfkc.net(d$Y, 2, A = d$A, Y.weights = W)
  expect_equal(cv$pred[, , 2][cv$folds[[2]]], f$XB[cv$folds[[2]]])
  r <- suppressMessages(nmfkc.net.rank(d$Y, 1:3, A = d$A, diag.exclude = TRUE, plot = FALSE))
  expect_true(all(is.finite(r$criteria$sigma.ecv)))
  g <- nmfkc.net(d$Y, 2, A = d$A, diag.exclude = TRUE)
  expect_equal(r$criteria$r.squared[2], g$r.squared)
  cs <- suppressMessages(nmfkc.net.consensus(d$Y, 2, A = d$A, nrun = 4, diag.exclude = TRUE,
                                             keep.consensus = TRUE))
  expect_equal(dim(cs$consensus[[1]]), c(30, 30)); expect_equal(cs$dispersion[[1]], 1)
  expect_equal(length(nmfkc:::.nmf.hard.labels(g)), 30)
})


test_that("what the covariate model does not cover is refused", {
  d <- make_cov_net()
  Y <- d$Y; A <- d$A
  expect_error(nmfkc.net(Y, 2, type = "bi", A = A), "type = \"tri\" only")
  expect_error(nmfkc.net(Y, 2, type = "signed", A = A), "type = \"tri\" only")
  expect_error(nmfkc.net(Y, 2, A = t(A)), "use t\\(A\\)")
  expect_error(nmfkc.net(Y, 2, A = -A), "non-negative")
  expect_error(nmfkc.net(Y, 2, A = 0 * A), "zero throughout")
  expect_error(nmfkc.net(Y, 2, A = A, C.L1 = 1), "C.L1")
  expect_error(nmfkc.net(Y, 2, A = A, X.L2.ortho = 1), "X.L2.ortho")
  expect_error(nmfkc.net(Y, 2, A = A, X.restriction = "none"), "colSums")
  expect_error(nmfkc.net(Y, 2, A = A, Y.weights = matrix(0.5, 30, 30)), "must be 0")
  expect_error(nmfkc.net(Y, 2, A = A, X.init = matrix(1, 30, 2)), "nrow\\(A\\), rank")
  f <- nmfkc.net(Y, 2, A = A)
  expect_error(nmfkc.net.inference(f, Y), "not available")
  expect_error(nmfkc.inference(f, Y), "not available")
  expect_error(nmfkc.net.DOT(f), "not available")
})
