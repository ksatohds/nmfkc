## nmfkc.inference(method = "refit.basis"): the residual wild bootstrap of
## method = "refit" with the basis re-estimated in every replicate and its bases
## matched to the original ones by permutation.

make_rb_data <- function(anchored = TRUE, seed = 1, n = 30) {
  set.seed(seed)
  X <- if (anchored) cbind(c(0.40, 0.30, 0.20, 0.10, 0.00, 0.00),
                           c(0.00, 0.00, 0.10, 0.20, 0.30, 0.40))
       else cbind(c(0.30, 0.25, 0.20, 0.10, 0.10, 0.05),
                  c(0.05, 0.10, 0.10, 0.20, 0.25, 0.30))
  Th <- if (anchored) diag(c(10, 8)) else matrix(c(7, 3, 2, 6), 2, 2)
  A <- rbind(g1 = rep(c(1, 0), each = n), g2 = rep(c(0, 1), each = n))
  Y <- (X %*% Th %*% A) * exp(matrix(stats::rnorm(6 * 2 * n, sd = 0.1), 6, 2 * n))
  rownames(Y) <- paste0("v", 1:6)
  list(Y = Y, A = A)
}

test_that("refit.basis equals a direct loop: same multipliers, re-fit, permutation, basic p", {
  skip_unless_full()
  d <- make_rb_data()
  f <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  B <- 15
  r <- nmfkc.inference(f, d$Y, d$A, method = "refit.basis", wild.B = B, wild.seed = 7)
  Yhat <- f$X %*% f$C %*% d$A; E <- d$Y - Yhat
  P <- nrow(d$Y); N <- ncol(d$Y)
  perms <- rbind(c(1, 2), c(2, 1))
  set.seed(7)
  D <- sapply(seq_len(B), function(b) {
    W <- matrix(sample(c(-1, 1), N, replace = TRUE), P, N, byrow = TRUE)
    Ys <- pmax(Yhat + W * E, 0)
    g <- nmfkc(Ys, d$A, rank = 2, epsilon = 1e-8, maxit = 1e5, detail = "fast", verbose = FALSE,
               method = f$method, X.restriction = f$X.restriction)
    pm <- perms[which.min(apply(perms, 1, function(p) sum((g$X[, p] - f$X)^2))), ]
    as.vector(g$C[pm, ])
  })
  expect_identical(r$C.boot.draws, D)
  est <- as.vector(f$C)
  p1 <- sapply(seq_along(est), function(i) mean(D[i, ] >= 2 * est[i]))
  expect_identical(r$coefficients$p_value, pmin(1, p1))
  expect_identical(r$coefficients$BSE, apply(D, 1, sd))
  expect_identical(r$boot.method, "refit.basis")
  expect_identical(r$wild.unit, "column")
  expect_identical(r$refit.info$n.fail, 0L)
  expect_equal(sum(r$refit.info$perm), B)
  expect_true(r$refit.info$truncate.rate >= 0 && r$refit.info$truncate.rate <= 1)
  expect_output(print(summary(r)), "basis re-estimated")
  ## the sandwich SE does not depend on the method
  r0 <- nmfkc.inference(f, d$Y, d$A, wild.bootstrap = FALSE)
  expect_identical(r$coefficients$SE, r0$coefficients$SE)
})

test_that("refit.basis: bases given in the other order are matched back to that order", {
  skip_unless_full()
  d <- make_rb_data()
  f <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  fs <- f; fs$X <- f$X[, 2:1]; fs$C <- f$C[2:1, ]; fs$B <- f$B[2:1, ]
  colnames(fs$X) <- rownames(fs$C) <- rownames(fs$B) <- colnames(f$X)
  a <- nmfkc.inference(f, d$Y, d$A, method = "refit.basis", wild.B = 10)
  b <- nmfkc.inference(fs, d$Y, d$A, method = "refit.basis", wild.B = 10)
  ## the same replicates, rows of vec(C) swapped (equal to rounding: X C A is summed in
  ## another order, so Y* differs in the last bit)
  sw <- as.vector(matrix(seq_len(4), 2)[2:1, ])
  expect_equal(b$C.boot.draws, a$C.boot.draws[sw, ], tolerance = 1e-8)
  expect_equal(unname(b$refit.info$perm["2-1"]), unname(a$refit.info$perm["1-2"]))
})

test_that("refit.basis: warnings for arguments of the call and for a non-unique factorization", {
  skip_unless_full()
  d <- make_rb_data()
  f <- nmfkc(d$Y, d$A, rank = 2, X.init = "nndsvd", epsilon = 1e-8, verbose = FALSE)
  expect_warning(nmfkc.inference(f, d$Y, d$A, method = "refit.basis", wild.B = 3), "X.init")
  r <- expect_no_warning(nmfkc.inference(f, d$Y, d$A, method = "refit.basis", wild.B = 3,
                                         refit.args = list(X.init = "nndsvd")))
  expect_identical(r$refit.info$refit.args$X.init, "nndsvd")
  dm <- make_rb_data(anchored = FALSE)
  fm <- nmfkc(dm$Y, dm$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  rm <- nmfkc.inference(fm, dm$Y, dm$A, wild.bootstrap = FALSE)
  if (!isTRUE(rm$identified.approx))
    expect_warning(nmfkc.inference(fm, dm$Y, dm$A, method = "refit.basis", wild.B = 3), "descriptive")
})

test_that("refit.basis without covariates: C = B, one column per sample", {
  skip_unless_full()
  d <- make_rb_data()
  f <- nmfkc(d$Y, rank = 2, epsilon = 1e-8, verbose = FALSE)
  r <- suppressWarnings(nmfkc.inference(f, d$Y, method = "refit.basis", wild.B = 5))
  expect_identical(dim(r$C.boot.draws), c(2L * ncol(d$Y), 5L))
  expect_identical(nrow(r$coefficients), 2L * ncol(d$Y))
})

test_that("cores = 2 gives the same draws as cores = 1 (refit and refit.basis)", {
  skip_unless_full()
  skip_on_os("windows")     # PSOCK workers would load the installed nmfkc
  d <- make_rb_data()
  f <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  for (m in c("refit", "refit.basis")) for (u in c("column", "element", "block")) {
    a <- nmfkc.inference(f, d$Y, d$A, method = m, wild.unit = u, wild.B = 8, cores = 1)
    b <- nmfkc.inference(f, d$Y, d$A, method = m, wild.unit = u, wild.B = 8, cores = 2)
    expect_identical(a$C.boot.draws, b$C.boot.draws)
    expect_identical(a$coefficients, b$coefficients)
  }
})

## ---- zeros held in the fit (anchors, zeros of X.init / C.init) ----

make_a2_data <- function(seed = 20261206, n = 30) {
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

## The analytic SE with X estimated, written out independently: the anchor
## diagonal follows from the column sum (another choice of the dependent entry
## than nmfkc's, which must not change the SE of C).
direct_joint_se <- function(f, Y, A, J, Lz) {
  X <- f$X; C <- f$C; P <- nrow(X); Q <- ncol(X); K <- ncol(C); N <- ncol(Y)
  e <- function(i, n) { v <- numeric(n); v[i] <- 1; v }
  D <- NULL; nmC <- NULL
  for (q in 1:Q) for (j in setdiff(1:P, J))
    D <- cbind(D, as.vector(outer(e(j, P), C[q, ])) - as.vector(outer(e(J[q], P), C[q, ])))
  for (l in 1:K) for (q in 1:Q) if (!Lz[q, l]) {
    D <- cbind(D, as.vector(outer(X[, q], e(l, K)))); nmC <- rbind(nmC, c(q, l)) }
  W <- kronecker(A %*% t(A), diag(P)); R <- Y - X %*% C %*% A
  G <- t(D) %*% W %*% D
  U <- t(sapply(1:N, function(n) t(D) %*% kronecker(A[, n], R[, n])))
  V <- solve(G) %*% ((N / (N - 1)) * crossprod(U)) %*% solve(G)
  se <- sqrt(diag(V)); out <- matrix(0, Q, K)
  out[nmC] <- se[ncol(D) - nrow(nmC) + seq_len(nrow(nmC))]
  out
}

test_that("zeros of X.init and C.init are recorded as X.zero / C.zero, in the final basis order", {
  skip_unless_full()
  d <- make_a2_data()
  C0 <- matrix(1, 2, 3); C0[2, 1] <- 0; C0[1, 2] <- 0
  f <- nmfkc(d$Y, d$A, rank = 2, X.anchor = c(1, 2), C.init = C0, epsilon = 1e-10, verbose = FALSE)
  expect_identical(unname(f$C.zero), C0 == 0)
  expect_true(all(f$C[f$C.zero] == 0))
  expect_null(f$X.zero)                               # anchors are recorded as X.anchor
  X0 <- matrix(1, 6, 2); X0[1, 2] <- 0                 # a baseline-type zero; bases may be reordered
  g <- nmfkc(d$Y, d$A, rank = 2, X.init = X0, C.init = C0, epsilon = 1e-10, verbose = FALSE)
  expect_true(all(g$X[g$X.zero] == 0) && sum(g$X.zero) == 1 && all(g$C[g$C.zero] == 0))
  expect_identical(which(g$X.zero[1, ]), which(g$X[1, ] == 0))
  h <- nmfkc(d$Y, d$A, rank = 2, epsilon = 1e-10, verbose = FALSE)
  expect_null(h$X.zero); expect_null(h$C.zero)
})

test_that("refit.basis with anchors on both sides: re-fits hold the zeros, SE is the analytic one", {
  skip_unless_full()
  d <- make_a2_data()
  C0 <- matrix(1, 2, 3); C0[2, 1] <- 0; C0[1, 2] <- 0
  f <- nmfkc(d$Y, d$A, rank = 2, X.anchor = c(1, 2), C.init = C0, epsilon = 1e-12, maxit = 2e5,
             verbose = FALSE)
  r <- expect_no_warning(nmfkc.inference(f, d$Y, d$A, method = "refit.basis", wild.B = 20, wild.seed = 3))
  expect_identical(r$refit.info$refit.args$X.anchor, c(1L, 2L))
  expect_true(all(r$refit.info$refit.args$C.init[C0 == 0] == 0))
  expect_true(all(r$C.boot.draws[c(2, 3), ] == 0))    # vec positions of C[2,1] and C[1,2]
  expect_equal(r$coefficients$SE, as.vector(direct_joint_se(f, d$Y, d$A, 1:2, C0 == 0)),
               tolerance = 1e-8)
  expect_identical(r$coefficients$SE, as.vector(unname(r$C.se.joint)))
  expect_true(all(is.na(r$coefficients$p_value[c(2, 3)])))
  expect_true(all(r$X.se[cbind(1:2, 2:1)] == 0) && all(r$X.se[cbind(1:2, 1:2)] > 0))
  expect_identical(dim(r$vcov.joint), c(12L, 12L))   # 2 x 4 free entries of X, 6 - 2 of C
  expect_null(r$joint.note)
  expect_output(print(summary(r)), "analytic with X estimated")
  ## without the bootstrap the analytic SE drives z and p
  r0 <- nmfkc.inference(f, d$Y, d$A, method = "refit.basis", wild.bootstrap = FALSE)
  expect_identical(r0$coefficients$SE, r$coefficients$SE)
  expect_identical(unname(r0$C.se), unname(r0$C.se.joint))
  ## the other methods are conditional on X and unchanged by the recorded zeros
  ro <- nmfkc.inference(f, d$Y, d$A, wild.bootstrap = FALSE)
  expect_null(ro$C.se.joint); expect_null(ro$joint.note)
  expect_identical(ro$coefficients$SE, as.vector(ro$C.se.sandwich))
})

test_that("refit.basis with a baseline anchor: SE for the identified entries only, invariant", {
  skip_unless_full()
  d <- make_a2_data()
  X0 <- matrix(1, 6, 2); X0[1, 2] <- 0
  C0 <- matrix(1, 2, 3); C0[1, 2:3] <- 0
  f <- nmfkc(d$Y, d$A, rank = 2, X.init = X0, C.init = C0, epsilon = 1e-12, maxit = 2e5,
             verbose = FALSE)
  inc <- unname(which(f$X[1, ] == 0)); lev <- 3L - inc
  r <- suppressWarnings(nmfkc.inference(f, d$Y, d$A, method = "refit.basis", wild.B = 10))
  S <- r$C.se.joint
  expect_true(all(is.finite(S[inc, 2:3]) & S[inc, 2:3] > 0))   # the treatment effects
  expect_true(all(is.na(S[, 1])))                              # level / increment at group 1 move
  expect_true(all(S[lev, 2:3] == 0))                           # held at zero
  expect_true(all(is.finite(r$X.se[, inc])) && all(is.na(r$X.se[, lev])))
  expect_true(all(r$C.boot.draws[as.vector(unname(f$C.zero)), ] == 0))
  expect_output(print(summary(r)), "do not identify")
  ## another representative (X T, T^-1 C) of the same fit gives the same SE for the identified entries
  Tm <- diag(2); Tm[inc, lev] <- 0; Tm[lev, lev] <- 0.9; Tm[inc, lev] <- 0.1
  X2 <- f$X %*% Tm; C2 <- solve(Tm, f$C)
  J1 <- nmfkc:::.nmfkc.joint.vcov(f$X, f$C, d$A, d$Y - f$X %*% f$C %*% d$A, unname(f$X.zero), unname(f$C.zero))
  J2 <- nmfkc:::.nmfkc.joint.vcov(X2, C2, d$A, d$Y - X2 %*% C2 %*% d$A, unname(f$X.zero), unname(f$C.zero))
  expect_equal(J1$C.se[inc, 2:3], J2$C.se[inc, 2:3], tolerance = 1e-6)
  expect_equal(J1$X.se[, inc], J2$X.se[, inc], tolerance = 1e-6)
  expect_identical(J1$rank.deficiency, 1L)
})

test_that("refit.basis: zeros that identify no entry of C leave SE conditional, with the reason", {
  skip_unless_full()
  d <- make_a2_data()
  X0 <- matrix(1, 6, 2); X0[1, 2] <- 0                 # one zero of X, none of C
  f <- nmfkc(d$Y, d$A, rank = 2, X.init = X0, epsilon = 1e-10, verbose = FALSE)
  r <- suppressWarnings(nmfkc.inference(f, d$Y, d$A, method = "refit.basis", wild.B = 3))
  expect_null(r$C.se.joint)
  expect_match(r$joint.note, "do not identify")
  r0 <- nmfkc.inference(f, d$Y, d$A, wild.bootstrap = FALSE)
  expect_identical(r$coefficients$SE, r0$coefficients$SE)
  expect_output(print(summary(r)), "not computed")
})

test_that("onestep and refit hold the zeros of C.zero: SE and draws 0, no test, sandwich on the free entries", {
  skip_unless_full()
  d <- make_a2_data()
  C0 <- matrix(1, 2, 3); C0[2, 1] <- 0; C0[1, 2] <- 0
  f <- nmfkc(d$Y, d$A, rank = 2, X.anchor = c(1, 2), C.init = C0, epsilon = 1e-12, maxit = 2e5,
             verbose = FALSE)
  held <- as.vector(C0 == 0)
  r1 <- nmfkc.inference(f, d$Y, d$A, wild.B = 30)
  expect_true(all(r1$C.boot.draws[held, ] == 0))
  expect_true(all(r1$coefficients$SE[held] == 0) && all(is.na(r1$coefficients$p_value[held])))
  ## the sandwich SE of the free entries inverts the information of the free entries only
  X <- f$X; C <- f$C; A <- d$A; Y <- d$Y; P <- nrow(Y); N <- ncol(Y)
  R <- Y - X %*% C %*% A; s2 <- sum(R^2) / (P * N - sum(!held))
  I <- kronecker(A %*% t(A), crossprod(X)) / s2 + diag(1e-8, 6)
  S <- Reduce(`+`, lapply(1:N, function(n) tcrossprod(as.vector(-(t(X) %*% R[, n]) %*% t(A[, n])) / s2))) *
       N / (N - 1)
  Hf <- solve(I[!held, !held])
  expect_equal(r1$coefficients$SE[!held], sqrt(diag(Hf %*% S[!held, !held] %*% Hf)), tolerance = 1e-8)
  expect_equal(r1$sigma2.used, s2)
  r2 <- nmfkc.inference(f, d$Y, d$A, method = "refit", wild.B = 10)
  expect_true(all(r2$C.boot.draws[held, ] == 0))
  expect_true(all(is.na(r2$coefficients$p_value[held])))
  expect_true(all(r2$coefficients$CI_low[!held] <= r2$coefficients$Estimate[!held] &
                  r2$coefficients$Estimate[!held] <= r2$coefficients$CI_high[!held]))
})

test_that("the analytic SE does not depend on the scale of the data (ChickWeight, baseline anchor)", {
  skip_unless_full()
  ## X has entries near 1/12 and C entries in the hundreds: G spans ~1e9, and a threshold on its
  ## raw eigenvalues took genuine directions for null ones (no SE at all before the scaling).
  cw <- datasets::ChickWeight; full <- names(which(table(cw$Chick) == 12)); cw2 <- cw[cw$Chick %in% full, ]
  ch <- unique(as.character(cw2$Chick))
  Y <- sapply(ch, function(x) cw2$weight[as.character(cw2$Chick) == x])
  diet <- factor(sapply(ch, function(x) as.character(cw2$Diet[as.character(cw2$Chick) == x][1])))
  A <- rbind(1, t(model.matrix(~diet)[, -1]))
  set.seed(1); X0 <- matrix(runif(24), 12, 2); X0[1, 2] <- 0; C0 <- matrix(runif(8), 2, 4); C0[1, -1] <- 0
  f <- nmfkc(Y, A = A, rank = 2, X.init = X0, C.init = C0, epsilon = 1e-12, maxit = 1e6, verbose = FALSE)
  inc <- which(f$X[1, ] < 1e-12)
  R <- Y - f$X %*% f$C %*% A
  J <- nmfkc:::.nmfkc.joint.vcov(f$X, f$C, A, R, unname(f$X.zero), unname(f$C.zero))
  expect_false(is.null(J))
  expect_identical(J$rank.deficiency, 1L)
  ## the same SE from the first-order map of the rank-1 regression at the fit (proofs, Theorem 52):
  ## tau.hat - tau = x'E / x'x + kappa tau, kappa = 1'(I - P_x) E S tau / tau'S tau, with E the
  ## treatment block of Xi.hat after day 0, and the same per-column score covariance of vec(Xi.hat)
  N <- ncol(Y); M <- A %*% t(A) / N; S <- M[-1, -1] - M[-1, 1, drop = FALSE] %*% M[1, -1, drop = FALSE] / M[1, 1]
  Wn <- solve(A %*% t(A), A)
  Vxi <- Reduce(`+`, lapply(1:N, function(n) tcrossprod(kronecker(Wn[, n], R[, n])))) * N / (N - 1)
  x <- f$X[-1, inc]; tau <- f$C[inc, -1]; Tn <- length(x); Kc <- length(tau)
  z <- drop((diag(Tn) - x %*% t(x) / sum(x^2)) %*% rep(1, Tn))
  Lmap <- matrix(0, Kc, Tn * Kc)                      # acts on vec(E), E = Tn x Kc (column-major)
  for (c in 1:Kc) for (cc in 1:Kc) for (t in 1:Tn) {
    k <- (cc - 1) * Tn + t
    Lmap[c, k] <- (c == cc) * x[t] / sum(x^2) + tau[c] * z[t] * drop(S %*% tau)[cc] / drop(t(tau) %*% S %*% tau)
  }
  idx <- as.vector(outer(2:12, (2:4 - 1) * 12, `+`))  # vec positions of Xi[2:12, 2:4]
  expect_equal(J$C.se[inc, -1], sqrt(diag(Lmap %*% Vxi[idx, idx] %*% t(Lmap))), tolerance = 1e-6)
  ## and rescaling Y by 1000 rescales the SE of C by 1000 (and leaves that of X)
  f2 <- f; f2$C <- f$C * 1000
  J2 <- nmfkc:::.nmfkc.joint.vcov(f2$X, f2$C, A, R * 1000, unname(f$X.zero), unname(f$C.zero))
  expect_equal(J2$C.se, J$C.se * 1000, tolerance = 1e-8)
  expect_equal(J2$X.se, J$X.se, tolerance = 1e-8)
})

test_that("refit.basis with a baseline anchor: the held zeros stay in place in every replicate", {
  skip_unless_full()
  ## The level basis is not identified by the baseline anchor and moves between
  ## replicates; up to 1.0.6 replicate 316 was matched with the bases swapped,
  ## which put the held zeros C[level, diets] into the draws of the increment basis.
  cw <- datasets::ChickWeight
  full <- names(which(table(cw$Chick) == 12)); cw <- cw[cw$Chick %in% full, ]
  ch <- unique(as.character(cw$Chick))
  Y <- sapply(ch, function(x) cw$weight[as.character(cw$Chick) == x])
  diet <- factor(sapply(ch, function(x) as.character(cw$Diet[as.character(cw$Chick) == x][1])))
  A <- rbind(intercept = 1, t(stats::model.matrix(~diet)[, -1]))
  set.seed(1)
  X0 <- matrix(stats::runif(24), 12, 2); X0[1, 2] <- 0
  C0 <- matrix(stats::runif(8), 2, 4); C0[1, -1] <- 0
  f <- nmfkc(Y, A = A, rank = 2, X.init = X0, C.init = C0, epsilon = 1e-12, maxit = 1e6, verbose = FALSE)
  r <- suppressWarnings(nmfkc.inference(f, Y, A, method = "refit.basis", wild.B = 320, wild.seed = 1))
  z <- which(as.vector(unname(f$C.zero)))
  expect_length(z, 3L)
  expect_true(all(r$C.boot.draws[z, ] == 0))
  expect_true(all(unname(r$C.se.boot)[unname(f$C.zero)] == 0))
})
