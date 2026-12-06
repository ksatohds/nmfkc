## nmfkc.ident(): choice of the reported candidate among the surviving ones (1.0.7)

test_that(".nid.select.rows minimizes the largest cost and breaks ties by the next largest", {
  skip_unless_full()
  ## basis 1: rows 1 (cost 2.0) or 2 (2.5); basis 2: rows 3 (1.2) or 4 (0.5).
  ## (1, 3) and (1, 4) share the largest cost 2.0; the second largest decides for (1, 4).
  cost <- matrix(c(2.0, 2.5, 9, 9,  9, 9, 1.2, 0.5), 4, 2)
  s <- nmfkc:::.nid.select.rows(list(1:2, 3:4), cost)
  expect_identical(as.integer(s$J), c(1L, 4L))
  expect_equal(s$v, c(2.0, 0.5))
  ## the bisection used for many row tuples gives the same largest cost
  b <- nmfkc:::.nid.select.rows(list(1:2, 3:4), cost, enum.max = 0)
  expect_equal(max(b$v), 2.0)
  ## distinct rows: both bases prefer row 1; the best matching uses it once
  cost2 <- matrix(c(0.1, 1.0, 0.2, 3.0), 2, 2)
  s2 <- nmfkc:::.nid.select.rows(list(1:2, 1:2), cost2)
  expect_identical(as.integer(s2$J), c(2L, 1L))   # costs (1.0, 0.2) beat (0.1, 3.0)
  expect_null(nmfkc:::.nid.select.rows(list(1L, 1L), cost2))
})

test_that("the reported candidate prefers the anchor row to a nearly anchor neighbour", {
  skip_unless_full()
  ## row 5 carries basis 1 with a small weight (0.03), row 6 is the anchor row of basis 2; both survive for
  ## basis 2 at this sample size. The first rule (rows of smallest index) reported row 5.
  set.seed(1)
  X <- cbind(c(0.40, 0.30, 0.20, 0.07, 0.03, 0.00), c(0.00, 0.05, 0.10, 0.20, 0.25, 0.40))
  X <- sweep(X, 2, colSums(X), "/")
  n <- 25
  A <- rbind(int = 1, g2 = rep(c(0, 1, 0), each = n), g3 = rep(c(0, 0, 1), each = n))
  Th <- matrix(c(50, 50, 30, 0, 0, 30), 2)
  Y <- X %*% Th %*% A + matrix(stats::rnorm(6 * 3 * n, sd = 3), 6, 3 * n)
  Y <- pmax(Y, 0); rownames(Y) <- paste0("t", 1:6)
  f <- nmfkc(Y, A, rank = 2, epsilon = 1e-8, verbose = FALSE)
  id <- nmfkc.ident(f, Y, A)
  expect_false(id$test$reject)
  ff <- nmfkc:::.nid.ols(Y, A); tE <- nmfkc:::.nid.entry.t(ff)
  crit <- stats::qt(1 - 0.05 / 4, ncol(Y) - nrow(A))
  cols <- which(nmfkc:::.nid.colsum.t(ff) > stats::qt(0.95, ncol(Y) - nrow(A)))
  old <- nmfkc:::.nid.decide.rho(ff, 2, 0.5 / 6, crit, tE, cols, select = FALSE)
  new <- nmfkc:::.nid.decide.rho(ff, 2, 0.5 / 6, crit, tE, cols)
  expect_identical(id$test$candidate$rows, new$J)
  expect_identical(as.integer(new$L), 2:3)
  expect_identical(as.integer(old$J), c(1L, 5L))   # the first rule takes the neighbour
  expect_identical(as.integer(new$J), c(1L, 6L))   # the new rule takes the anchor row
  ## the decision does not depend on the choice
  expect_identical(old$reject, new$reject)
})

test_that("decision, rho.max and pi.max do not depend on the choice of the candidate", {
  skip_unless_full()
  for (r in 1:6) {
    set.seed(700 + r)
    Q <- 2; R <- 3; P <- sample(6:10, 1); n <- sample(15:25, 1)
    Xt <- matrix(stats::rgamma(P * Q, 0.5), P, Q); Th <- matrix(stats::rgamma(Q * R, 1), Q, R)
    g <- rep(seq_len(R), each = n); Ar <- t(sapply(seq_len(R), function(k) as.numeric(g == k)))
    Yr <- matrix(stats::rpois(P * R * n, 20 * (Xt %*% Th %*% Ar) / mean(Xt %*% Th %*% Ar)), P, R * n)
    ff <- nmfkc:::.nid.ols(Yr, Ar); tE <- nmfkc:::.nid.entry.t(ff); crit <- stats::qt(1 - 0.05 / 4, R * n - R)
    for (rho in c(0, 0.05, 0.2)) {
      a <- nmfkc:::.nid.decide.rho(ff, Q, rho, crit, tE, select = FALSE)
      b <- nmfkc:::.nid.decide.rho(ff, Q, rho, crit, tE)
      expect_identical(a$reject, b$reject)
      a <- nmfkc:::.nid.decide(ff, Q, 0.8, rho, stats::qt(1 - 0.05 / 4, R * n - R), select = FALSE)
      b <- nmfkc:::.nid.decide(ff, Q, 0.8, rho, stats::qt(1 - 0.05 / 4, R * n - R))
      expect_identical(a$reject, b$reject)
    }
  }
})
