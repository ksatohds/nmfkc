## An NA in Y is unobserved whatever weight it is given.  Before 1.0.7 an NA with
## a positive weight was fitted as an observed 0.  Also here: the weights in
## nmfkc.cv() and nmfkc.signed.cv().

strip <- function(f) { f$call <- NULL; f$runtime <- NULL; f }
q <- function(e) suppressWarnings(suppressMessages(e))

set.seed(1)
P <- 6; N <- 12
A  <- rbind(1, runif(N), runif(N))
Y  <- matrix(rexp(P * N), P, N)
na <- cbind(c(1, 4, 6), c(2, 7, 12))
Yna <- Y; Yna[na] <- NA
Y0  <- Y; Y0[na]  <- 0
Wr  <- matrix(runif(P * N, 0.2, 1), P, N)      # positive at the NAs
Wr0 <- Wr; Wr0[na] <- 0
one <- matrix(1, P, N)

S   <- Y %*% t(Y)                              # symmetric, for nmfkc.net()
Sna <- S; Sna[1, 2] <- Sna[2, 1] <- Sna[3, 3] <- NA
WS  <- matrix(runif(P * P, 0.2, 1), P); WS <- (WS + t(WS)) / 2
WS0 <- WS; WS0[is.na(Sna)] <- 0

fits <- list(
  nmfkc        = function(Y, W) nmfkc(Y, A, rank = 2, Y.weights = W, maxit = 200),
  nmfkc.KL     = function(Y, W) nmfkc(Y, A, rank = 2, Y.weights = W, method = "KL", maxit = 200),
  nmfkc.signed = function(Y, W) nmfkc.signed(Y, A = A, rank = 2, Y.weights = W, maxit = 200),
  nmf.rrr      = function(Y, W) nmf.rrr(Y, A, rank1 = 2, rank2 = 2, Y1.weights = W, maxit = 200),
  nmf.rrr.signed = function(Y, W) nmf.rrr.signed(Y, A, rank1 = 2, rank2 = 2, Y1.weights = W, maxit = 200),
  nmfkc.cv     = function(Y, W) nmfkc.cv(Y, A, rank = 2, Y.weights = W, maxit = 200),
  nmfkc.signed.cv = function(Y, W) nmfkc.signed.cv(Y, A, rank = 2, Y.weights = W, maxit = 200),
  nmf.rrr.cv   = function(Y, W) nmf.rrr.cv(Y, A, rank1 = 2, rank2 = 2, Y1.weights = W, maxit = 200)
)

test_that("an NA with a positive weight is left out, in every function with weights", {
  for (nm in names(fits)) {
    f <- function(Y, W) strip(q(fits[[nm]](Y, W)))
    masked <- f(Yna, Wr0)
    expect_identical(f(Yna, Wr), masked, label = nm)
    ## the same as weights of 0 on a Y without NA, and not an observed 0
    expect_identical(f(Y, Wr0), masked, label = paste(nm, "(no NA)"))
    expect_false(isTRUE(all.equal(f(Y0, Wr), masked)), label = paste(nm, "(observed 0)"))
    ## weights of 1 everywhere are the same as no weights
    expect_equal(f(Yna, one), f(Yna, NULL), label = paste(nm, "(weights of 1)"))
  }
})

test_that("nmfkc.net() leaves an NA with a positive weight out, for every type", {
  for (type in c("tri", "bi", "signed")) {
    f <- function(Y, W, ...) strip(q(nmfkc.net(Y, 2, type = type, Y.weights = W, maxit = 200, ...)))
    expect_identical(f(Sna, WS), f(Sna, WS0), label = type)
    expect_identical(f(Sna, WS), f(S, WS0), label = type)
    expect_equal(f(Sna, matrix(1, P, P)), f(Sna, NULL), label = type)
    expect_identical(f(Sna, WS, diag.exclude = TRUE), f(S, WS0, diag.exclude = TRUE), label = type)
  }
})

test_that("a weight per column and a scalar weight keep the NAs out too", {
  w <- runif(N, 0.2, 1)
  Wc <- matrix(w, P, N, byrow = TRUE); Wc[na] <- 0
  expect_identical(strip(q(nmfkc(Yna, A, rank = 2, Y.weights = w))),
                   strip(q(nmfkc(Yna, A, rank = 2, Y.weights = Wc))))
  expect_equal(strip(q(nmfkc(Yna, A, rank = 2, Y.weights = 1))),
               strip(q(nmfkc(Yna, A, rank = 2))))
  expect_equal(q(nmfkc(Yna, A, rank = 2, Y.weights = Wr))$n.missing, nrow(na))
})

## ---- sample-wise cross-validation: the weights enter once, linearly ----

test_that("nmfkc.cv() uses the weights as nmfkc() does", {
  for (method in c("EU", "KL")) for (Yk in list(Y, Yna)) {
    cv <- q(nmfkc.cv(Yk, A, rank = 2, Y.weights = Wr, method = method, maxit = 200))
    loss <- vapply(1:5, function(j) {
      te <- cv$block == j
      f  <- q(nmfkc(Yk[, !te], A[, !te], rank = 2, Y.weights = Wr[, !te], method = method, maxit = 200))
      E  <- f$X %*% f$C %*% A[, te]
      l  <- if (method == "EU") (Yk[, te] - E)^2 else -Yk[, te] * log(E + 1e-10) + E
      sum(Wr[, te] * l, na.rm = TRUE)
    }, 0)
    expect_equal(cv$objfunc.block, loss, label = method)
    expect_equal(cv$objfunc, sum(loss) / sum(!is.na(Yk)), label = method)
  }
})

test_that("nmfkc.cv() with weights has no error on data the model fits exactly", {
  E <- matrix(1:3) %*% c(2, 1) %*% A[1:2, ]
  W <- Wr[1:3, ]
  sig <- function(...) q(nmfkc.cv(E, ..., rank = 1, epsilon = 1e-10, maxit = 20000))$sigma
  expect_lt(sig(A[1:2, ], Y.weights = W), 1e-4)
  expect_lt(sig(Y.weights = W), 1e-4)                    # without covariates
})

test_that("nmfkc.signed.cv() leaves NA and weight 0 out and uses the weights", {
  Ys <- Yna - 1
  for (W in list(NULL, Wr)) {
    cv <- q(nmfkc.signed.cv(Ys, A, rank = 2, Y.weights = W, maxit = 200))
    w  <- if (is.null(W)) one else W
    loss <- vapply(1:5, function(k) {
      te <- cv$block == k
      wk <- w; wk[, te] <- 0
      f  <- q(nmfkc.signed(Ys, A = A, rank = 2, Y.weights = wk, maxit = 200))
      mean(w[, te] * (Ys[, te] - f$X %*% f$C %*% A[, te])^2, na.rm = TRUE)
    }, 0)
    expect_equal(cv$objfunc.block, loss)
    expect_equal(cv$objfunc, mean(loss))
    expect_equal(cv$sigma, sqrt(mean(loss)))
  }
  ## a fold with nothing observed is left out of the mean
  Ye <- Ys; Ye[, q(nmfkc.signed.cv(Ys, A, rank = 2, maxit = 5))$block == 2] <- NA
  cv <- q(nmfkc.signed.cv(Ye, A, rank = 2, maxit = 200))
  expect_true(is.na(cv$objfunc.block[2]))
  expect_equal(cv$objfunc, mean(cv$objfunc.block[-2]))
})
