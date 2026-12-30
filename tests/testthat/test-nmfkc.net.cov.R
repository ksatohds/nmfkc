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
  expect_error(nmfkc.inference(f, Y), "use nmfkc.net.inference")
})

## ---- importance, inference and diagram ----
## 5 categories in 3 bases; bases 1 and 3 are not linked
.cov_cat <- function(seed = 2) {
  set.seed(seed)
  g <- rep(1:5, each = 8); b <- c(1, 1, 2, 2, 3)[g]
  M <- matrix(c(4, 1, 0, 1, 5, 2, 0, 2, 6), 3)
  Y <- matrix(rpois(1600, M[b, b]), 40); Y[lower.tri(Y)] <- t(Y)[lower.tri(Y)]
  A <- 1 * outer(1:5, g, "=="); rownames(A) <- paste0("g", 1:5)
  list(Y = Y, A = A, X0 = 1 * outer(c(1, 1, 2, 2, 3), 1:3, "=="))
}
.cov_soft <- function() {
  d <- .cov_cat(); set.seed(4)
  d$A <- rbind(d$A, z = runif(40)); d
}
## design matrix of the distinct pairs, written out
.cov_brute <- function(f, Y, O, self) {
  Z <- f$Z; Q <- ncol(Z); N <- nrow(Z)
  ij <- which(upper.tri(Y, diag = self) & O, arr.ind = TRUE)
  pr <- which(upper.tri(diag(Q), diag = TRUE), arr.ind = TRUE)
  X <- apply(pr, 1, function(p) (Z[ij[, 1], p[1]] * Z[ij[, 2], p[2]] +
         Z[ij[, 1], p[2]] * Z[ij[, 2], p[1]]) * if (p[1] == p[2]) 0.5 else 1)
  w <- ifelse(ij[, 1] == ij[, 2], 0.5, 1)
  B <- solve(crossprod(X * sqrt(w)))
  th <- as.vector(B %*% crossprod(X, w * Y[ij]))
  u <- X * (w * (Y[ij] - as.vector(X %*% th)))
  inc <- matrix(0, N, nrow(ij))
  inc[cbind(ij[, 1], seq_len(nrow(ij)))] <- 1
  inc[cbind(ij[, 2], seq_len(nrow(ij)))] <- 1
  psd <- function(M) {
    e <- eigen((M + t(M)) / 2); e$vectors %*% (pmax(e$values, 0) * t(e$vectors))
  }
  k <- N / (N - 1); se <- function(M) sqrt(diag(B %*% M %*% B))
  list(th = th, hc = se(crossprod(u)), dyadic2 = se(k * crossprod(inc %*% u)),
       dyadic = se(k * psd(t(u) %*% ((crossprod(inc) > 0) * 1) %*% u)))
}

test_that("A: C.importance is the loss of R^2 when a link is deleted", {
  d <- .cov_soft(); Y <- d$Y; Y[3, 9] <- Y[9, 3] <- NA
  f <- suppressWarnings(nmfkc.net(Y, 3, A = d$A, diag.exclude = TRUE))
  p <- which(upper.tri(Y) & !is.na(Y))
  r2 <- function(C) 1 - sum((Y - f$Z %*% C %*% t(f$Z))[p]^2) /
                        sum((Y[p] - mean(Y[p]))^2)
  I <- f$C
  for (q in 1:3) for (r in 1:3) {
    C1 <- f$C; C1[q, r] <- C1[r, q] <- 0; I[q, r] <- r2(f$C) - r2(C1)
  }
  expect_equal(f$C.importance, I, tolerance = 1e-10)
  expect_equal(f$C.importance, t(f$C.importance))
  expect_named(f$X.contrib, rownames(d$A))
  ## one-hot A: each node belongs to its category only
  h <- nmfkc.net(d$Y, 3, A = d$A[1:5, ], X.init = d$X0)
  expect_equal(unname(h$X.contrib), rep(1, 5), tolerance = 1e-8)
})

test_that("A: inference equals the explicit least squares over the pairs", {
  d <- .cov_soft(); Y <- d$Y; O <- matrix(TRUE, 40, 40)
  O[2, 7] <- O[7, 2] <- O[11, 30] <- O[30, 11] <- FALSE
  Yna <- Y; Yna[!O] <- NA; Y0 <- Y; Y0[!O] <- 0
  ut <- upper.tri(diag(3), diag = TRUE)
  for (self in c(TRUE, FALSE)) {
    f <- suppressWarnings(nmfkc.net(Yna, 3, A = d$A, diag.exclude = !self,
                                    epsilon = 1e-9))
    b <- .cov_brute(f, Y0, O, self)
    for (s in c("dyadic", "dyadic2", "hc")) {
      i <- suppressWarnings(nmfkc.net.inference(f, Yna, se = s))
      expect_equal(i$C.ls[ut], b$th, tolerance = 1e-8)
      expect_equal(i$C.se[ut], b[[s]], tolerance = 1e-8)
    }
    expect_equal(i$n.pairs, sum(O[upper.tri(O, diag = self)]))
    ## an entry of C is at zero here, so the estimate is not the fitted C
    expect_true(any(f$C == 0) && min(i$C.ls) < 0)
  }
  ## all links present: the estimate is the fitted C
  Y3 <- Y + 3
  f <- suppressWarnings(nmfkc.net(Y3, 3, A = d$A, epsilon = 1e-9))
  expect_true(all(f$C > 0))
  expect_equal(unname(suppressWarnings(nmfkc.net.inference(f, Y3))$C.ls),
               unname(f$C), tolerance = 1e-6)
  ## weights 0 are the missing pairs
  W <- O * 1
  f <- suppressWarnings(nmfkc.net(Y, 3, A = d$A, diag.exclude = TRUE, Y.weights = W))
  g <- suppressWarnings(nmfkc.net(Yna, 3, A = d$A, diag.exclude = TRUE))
  expect_equal(suppressWarnings(nmfkc.net.inference(f, Y, Y.weights = W))$coefficients,
               suppressWarnings(nmfkc.net.inference(g, Yna))$coefficients)
  expect_warning(expect_warning(nmfkc.net.inference(f, Y), "not the matrix"), "overlap")
})

test_that("A: inference with categories, multiplicity and messages", {
  d <- .cov_cat()
  f <- nmfkc.net(d$Y, 3, A = d$A, diag.exclude = TRUE, X.init = d$X0)
  set.seed(9); before <- .Random.seed
  expect_silent(i <- nmfkc.net.inference(f, d$Y))
  expect_identical(.Random.seed, before)
  expect_identical(i$coefficients, nmfkc.net.inference(f, d$Y)$coefficients)
  expect_s3_class(i, "nmfkc.net.inference")
  expect_equal(i$overlap, 0)
  cf <- i$coefficients
  expect_equal(paste(cf$Basis.row, cf$Basis.col),
               c("Basis1 Basis2", "Basis1 Basis3", "Basis2 Basis3"))
  ## the absent link is exactly 0: nothing to test
  expect_equal(cf$Estimate[2], 0)
  expect_true(all(is.na(cf[2, c("SE", "z_value", "p_value", "p_adj")])))
  expect_true(all(cf$p_adj[-2] < 0.01))
  expect_true(all(cf$p_adj[-2] >= cf$p_value[-2]))
  h <- nmfkc.net.inference(f, d$Y, adjust = "holm")$coefficients
  expect_equal(h$p_adj[-2], stats::p.adjust(h$p_value[-2], "holm"))
  n <- nmfkc.net.inference(f, d$Y, adjust = "none")$coefficients
  expect_equal(n$p_adj, n$p_value)
  expect_warning(nmfkc.net.inference(f, d$Y, wild.B = 10), "ignored")
  expect_error(nmfkc.net.inference(f, d$Y[1:5, 1:5]), "40 x 40")
  expect_error(nmfkc.net.inference(f, d$Y, se = "none"))
  out <- capture.output(print(summary(i)))
  expect_true(any(grepl("X taken as known", out)))
  expect_equal(summary(i)$sigma, f$sigma)          # not sigma2.used
  expect_equal(summary(f)$sigma, f$sigma)
  expect_true(any(grepl("Basis1:Basis3 .* NA", out)))
  expect_false(any(grepl("descriptive", out)))
  expect_true(any(grepl("Adjustment for 2 links", out)))
  for (s in c("dyadic", "dyadic2", "hc"))
    expect_equal(is.na(nmfkc.net.inference(f, d$Y, se = s)$coefficients$SE),
                 c(FALSE, TRUE, FALSE))
  ## a link whose pairs are all equal has no standard error either, but is drawn
  Y1 <- d$Y; Y1[1:8, 33:40] <- 2; Y1[33:40, 1:8] <- 2
  f1 <- nmfkc.net(Y1, 5, A = d$A, diag.exclude = TRUE, X.init = diag(5))
  i1 <- nmfkc.net.inference(f1, Y1)
  k <- which(i1$coefficients$Basis.row == "Basis1" & i1$coefficients$Basis.col == "Basis5")
  expect_equal(i1$coefficients$Estimate[k], 2)
  expect_true(is.na(i1$coefficients$SE[k]))
  expect_true(grepl(sprintf('X_1 -> X_5 [label="%.2f%%",', 100 * f1$C.importance[1, 5]),
                    nmfkc.net.DOT(i1, link.min = 0), fixed = TRUE))
  ## the predictions of the fit are still available
  expect_equal(predict(i, newA = d$A), predict(f, newA = d$A))
  ## memberships that are collinear
  Z1 <- f; Z1$Z[, 3] <- Z1$Z[, 1] + Z1$Z[, 2]
  expect_error(suppressWarnings(nmfkc.net.inference(Z1, d$Y)), "not determined")
  ## an empty basis
  Z2 <- f; Z2$Z[, 3] <- 0
  e <- suppressWarnings(nmfkc.net.inference(Z2, d$Y))$coefficients
  expect_equal(is.na(e$Estimate), c(FALSE, TRUE, TRUE))
})

test_that("A: nmfkc.net.DOT() draws the layers and the links by importance", {
  d <- .cov_cat()
  f <- nmfkc.net(d$Y, 3, A = d$A, diag.exclude = TRUE, X.init = d$X0)
  n <- function(p, x) lengths(regmatches(x, gregexpr(p, x)))
  has <- function(x) c(node = n("\n +Y_[0-9]+ \\[", x), cov = n("\n +A_[0-9]+ \\[", x),
                       link = n("X_[0-9] -> X_[0-9]", x))
  expect_equal(has(nmfkc.net.DOT(f)), c(node = 40, cov = 0, link = 2))
  expect_equal(has(nmfkc.net.DOT(f, view = "covariate")), c(node = 0, cov = 5, link = 2))
  expect_equal(has(nmfkc.net.DOT(f, view = "full")), c(node = 40, cov = 5, link = 2))
  b <- nmfkc.net.DOT(f, view = "bundle")
  expect_equal(has(b), c(node = 0, cov = 0, link = 2))
  imp <- 100 * f$C.importance
  expect_match(b, sprintf('X_2 -> X_3 [label="%.2f%%", penwidth=5.00', imp[2, 3]), fixed = TRUE)
  expect_match(b, sprintf("Basis1\\nwithin %.2f%%", imp[1, 1]), fixed = TRUE)
  expect_equal(unname(has(nmfkc.net.DOT(f, link.max = 1))["link"]), 1)
  expect_equal(unname(has(nmfkc.net.DOT(f, link.min = 1))["link"]), 1)
  expect_equal(unname(has(nmfkc.net.DOT(f, show.theta = FALSE))["link"]), 0)
  expect_match(nmfkc.net.DOT(nmfkc.net.inference(f, d$Y)), "%***", fixed = TRUE)
  ## a covariate that is hardly used has no edge
  f1 <- f; f1$X.contrib[5] <- 0.001
  v <- nmfkc.net.DOT(f1, view = "covariate", A.label = letters[1:5])
  expect_match(v, 'A_5 [label="e", shape=box, style="filled,rounded,dashed"', fixed = TRUE)
  expect_false(grepl("A_5 ->", v)); expect_true(grepl("A_4 ->", v))
  ## fixed positions
  p <- nmfkc.net.DOT(f, node.pos = cbind(1:40, 0), pos.scale = 2)
  expect_match(p, 'xlabel="1", pos="2.00,0.00!"', fixed = TRUE)
  expect_match(p, 'pos="17.00,0.00!"', fixed = TRUE)       # mean of nodes 1 to 16
  expect_match(p, "layout=neato")
  expect_error(nmfkc.net.DOT(f, node.pos = matrix(0, 3, 2)), "40 x 2")
  expect_error(nmfkc.net.DOT(f, link.min = 2), "link.min")
  expect_error(nmfkc.net.DOT(f, A.label = "a"), "A.label")
  ## these options do not exist without A
  expect_warning(nmfkc.net.DOT(nmfkc.net(d$Y, 2), view = "full"))
  skip_if_not_installed("DiagrammeR")
  expect_s3_class(DiagrammeR::grViz(b), "htmlwidget")
})
