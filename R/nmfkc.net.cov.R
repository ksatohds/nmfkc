## ==============================================================
## Symmetric tri-NMF with node covariates: Y ~ A' X C X' A
## (nmfkc.net(type = "tri", A = ...))
##
##   Y : N x N  symmetric, non-negative
##   A : K x N  non-negative covariates (columns = nodes, as in nmfkc())
##   X : K x Q  non-negative, column sums 1 (bundles of covariates)
##   C : Q x Q  symmetric, non-negative (links between the bundles)
##   Z = A'X : N x Q, the node membership.  With A = I, Z = X and the model is
##   Y ~ X C X' of nmfkc.net() without A.
##
## With S = AA' and G = AYA' computed once, the updates do not involve Y:
##   D(X, C) = ||Y||^2 - 2 tr(H C) + tr((P C)^2),  H = X'GX,  P = X'SX.
##   C <- C * H / (P C P)
##   X <- X * [G X C / (S X C P C)]^w,  w = 1; if that raises D, w = 1/4 for
##        this iteration, which never does.  The objective is non-increasing.
## A ratio with a zero denominator is taken as 1 (its numerator is 0 too).
##
## Entries that are not observed (the diagonal under diag.exclude, NA, weight
## 0) are replaced by their current fitted values at the start of every
## iteration.  The completed objective bounds the observed one from above and
## touches it at the current fit, so the observed one does not increase either.
## This differs from nmfkc.net() without A, which puts the weights into the
## multiplicative updates.
## ==============================================================


## Checks that belong to the covariate model only; returns A as a K x N matrix.
.nmfkc.net.cov.check <- function(A, N, type, ex) {
  bad <- function(...) stop("nmfkc.net(): ", ..., call. = FALSE)
  if (type != "tri")
    bad("covariates (A) are available for type = \"tri\" only.")
  A <- as.matrix(A)
  if (!is.numeric(A) && !is.logical(A)) bad("A must be numeric.")
  storage.mode(A) <- "double"
  if (ncol(A) != N)
    bad("A must be K x N, one column per node (N = ", N, "); it is ",
        nrow(A), " x ", ncol(A), ".",
        if (nrow(A) == N) "  Its rows seem to be the nodes: use t(A)." else "")
  if (anyNA(A) || any(!is.finite(A)) || min(A) < 0)
    bad("A must be finite and non-negative.")
  if (!any(A > 0)) bad("A is zero throughout.")
  if (!is.null(ex$X.restriction) && !identical(ex$X.restriction, "colSums"))
    bad("with covariates only X.restriction = \"colSums\" is available.")
  for (nm in c("C.L1", "X.L2.ortho"))
    if (!is.null(ex[[nm]]) && ex[[nm]] != 0)
      bad(nm, " is not available with covariates.")
  A
}


## Observed least squares estimate of M in Y ~ A'MA (minimum norm, negative
## entries set to 0), from which the anchors and their start are taken: with
## anchors, the rows of M = XCX' are non-negative combinations of the anchor
## rows.  `At` is A'; `miss` marks the entries that are not observed (NULL if
## none), which are filled in turn with their fitted values.  Solved through
## the singular value decomposition A' = U D V', not through AA', whose
## condition number is the square: for a narrow kernel (AA' at 1e9) the rounding
## error of the latter could change the anchors.
.nmfkc.net.cov.M0 <- function(Y, At, miss = NULL, maxit = 1000L, tol = 1e-10) {
  sv <- svd(At)
  keep <- sv$d > max(sv$d) * 1e-5                  # 1e-10 on the eigenvalues of AA'
  U <- sv$u[, keep, drop = FALSE]
  VD <- sweep(sv$v[, keep, drop = FALSE], 2, sv$d[keep], "/")
  if (is.null(miss) || !any(miss)) {
    R <- crossprod(U, Y %*% U)
  } else {
    Y[miss] <- 0
    for (it in seq_len(maxit)) {
      R <- crossprod(U, Y %*% U)
      f <- (U %*% R %*% t(U))[miss]
      if (max(abs(f - Y[miss])) < tol * (1 + max(abs(f)))) break
      Y[miss] <- f
    }
  }
  M <- VD %*% R %*% t(VD)
  M <- pmax((M + t(M)) / 2, 0)
  dimnames(M) <- list(colnames(At), colnames(At))
  M
}


## min x'Hx - 2b'x over x >= 0 for positive definite H (active set method for
## non-negative least squares, on the normal equations).
.nmfkc.nnls.quad <- function(H, b, tol = 1e-12, maxit = 10L * length(b) + 100L) {
  p <- length(b); x <- numeric(p); pos <- rep(FALSE, p)
  sc <- max(abs(b), 1e-300)
  for (outer in seq_len(maxit)) {
    w <- as.vector(b - H %*% x)
    cand <- which(!pos & w > tol * sc)
    if (!length(cand)) break
    pos[cand[which.max(w[cand])]] <- TRUE
    for (inner in seq_len(maxit)) {
      idx <- which(pos); z <- numeric(p)
      z[idx] <- solve(H[idx, idx, drop = FALSE], b[idx])
      if (all(z[idx] > 0)) { x <- z; break }
      neg <- idx[z[idx] <= 0]
      x <- x + min(x[neg] / (x[neg] - z[neg])) * (z - x)
      pos <- pos & x > tol * max(abs(x), 1e-300)
      x[!pos] <- 0
      if (!any(pos)) break
    }
  }
  pmax(x, 0)
}


## C >= 0 (symmetric) minimizing the observed residual sum of squares with X
## held: the limit of the C updates.  P = Z'Z and H = Z'Y0Z with the entries
## not observed set to 0; `Mmis` marks those entries (NULL if none, "diag" if
## they are the diagonal).  Entries of C that no observed entry depends on (the
## rows of an empty bundle, for instance) are set to 0 and counted.  Left
## undone when the rest is not determined either, or when Q > maxQ (the system
## has Q(Q+1)/2 unknowns).
.nmfkc.net.cov.C <- function(P, H, Z, Mmis = NULL, maxQ = 20L, tol = 1e-10) {
  Q <- ncol(P)
  if (Q > maxQ) return(list(C = NULL, status = "skipped", n.unident = NA_integer_))
  G4 <- kronecker(P, P)
  if (!is.null(Mmis)) {
    ## sum over (i, j) not observed of (z_j x z_i)(z_j x z_i)'
    ZZ <- Z[, rep(seq_len(Q), times = Q), drop = FALSE] *
          Z[, rep(seq_len(Q), each  = Q), drop = FALSE]        # z_iq z_iq'
    U <- crossprod(ZZ, if (identical(Mmis, "diag")) ZZ else Mmis %*% ZZ)
    U <- aperm(array(U, c(Q, Q, Q, Q)), c(1L, 3L, 2L, 4L))     # (q, r, q', r')
    G4 <- G4 - matrix(U, Q * Q, Q * Q)
  }
  qr <- which(upper.tri(diag(Q), diag = TRUE), arr.ind = TRUE); p <- nrow(qr)
  D <- matrix(0, Q * Q, p)                                     # vec(C) = D c
  D[cbind((qr[, 2] - 1L) * Q + qr[, 1], seq_len(p))] <- 1
  D[cbind((qr[, 1] - 1L) * Q + qr[, 2], seq_len(p))] <- 1
  HH <- crossprod(D, G4 %*% D); HH <- (HH + t(HH)) / 2
  b <- as.vector(crossprod(D, as.vector(H)))
  keep <- diag(HH) > tol * max(diag(kronecker(P, P)))
  n.unident <- sum(!keep)
  cc <- numeric(p)
  if (any(keep)) {
    Hk <- HH[keep, keep, drop = FALSE]
    ev <- eigen(Hk, symmetric = TRUE, only.values = TRUE)$values
    if (min(ev) <= tol * max(ev))
      return(list(C = NULL, status = "rank-deficient", n.unident = n.unident))
    cc[keep] <- .nmfkc.nnls.quad(Hk, b[keep])
  }
  C <- matrix(0, Q, Q); C[qr] <- cc; C[qr[, 2:1]] <- cc
  list(C = C, status = "ok", n.unident = n.unident)
}


## One run of the updates.  `pre` holds At, S, G0 = A Y0 A', c0 = ||Y0||^2 (Y0:
## entries not observed set to 0) and Mmis (NULL, "diag", or a 0/1 matrix).
.nmfkc.net.cov.run_once <- function(pre, X, C, maxit, epsilon, C.polish) {
  small <- 1e-16
  At <- pre$At; S <- pre$S; G0 <- pre$G0; c0 <- pre$c0; Mmis <- pre$Mmis
  has.miss <- !is.null(Mmis); on.diag <- identical(Mmis, "diag")
  sym   <- function(M) (M + t(M)) / 2
  ratio <- function(num, den) { r <- num / den; r[den == 0] <- 1; r }

  ## Everything that depends on X alone.
  at_X <- function(X) {
    SX <- S %*% X; GX <- G0 %*% X
    list(X = X, SX = SX, GX = GX, P = sym(crossprod(X, SX)),
         H = sym(crossprod(X, GX)), Z = if (has.miss) At %*% X)
  }
  scale_X <- function(s, C) {                      # column sums of X to 1
    d <- colSums(s$X); d[d == 0] <- 1              # an empty bundle stays empty
    dd <- outer(d, d)
    for (nm in c("X", "SX", "GX", if (has.miss) "Z"))
      s[[nm]] <- sweep(s[[nm]], 2, d, "/")
    s$P <- s$P / dd; s$H <- s$H / dd
    list(s = s, C = C * dd)
  }
  ## Fitted values at the entries that are not observed, and their sum of squares.
  fill <- function(s, C) {
    if (!has.miss) return(list(ss = 0))
    v <- if (on.diag) rowSums((s$Z %*% C) * s$Z)
         else (s$Z %*% C %*% t(s$Z)) * Mmis
    list(v = v, ss = sum(v^2))
  }
  ## GX and H of the completed Y.
  complete <- function(s, e) {
    if (has.miss) {
      EZ <- if (on.diag) e$v * s$Z else e$v %*% s$Z
      s$GX <- s$GX + crossprod(At, EZ)
      s$H  <- s$H + sym(crossprod(s$Z, EZ))
    }
    s
  }
  D <- function(s, C, cc) { PC <- s$P %*% C; cc - 2 * sum(s$H * C) + sum(PC * t(PC)) }

  st <- scale_X(at_X(X), C); s <- st$s; C <- st$C
  e <- fill(s, C)
  f_prev <- f_init <- D(s, C, c0) - e$ss
  f <- numeric(maxit); n.damped <- 0L; rel <- Inf
  for (it in seq_len(maxit)) {
    cc <- c0 + e$ss
    sc <- complete(s, e)
    C <- sym(C * ratio(sc$H, sc$P %*% C %*% sc$P))
    R <- ratio(sc$GX %*% C, sc$SX %*% C %*% sc$P %*% C)
    s <- at_X(sc$X * R)
    if (D(complete(s, e), C, cc) > D(sc, C, cc)) {
      s <- at_X(sc$X * R^(1/4)); n.damped <- n.damped + 1L
    }
    st <- scale_X(s, C); s <- st$s; C <- st$C
    e <- fill(s, C)
    f[it] <- D(s, C, c0) - e$ss
    if (it > 1L) {
      rel <- abs(f_prev - f[it]) / (abs(f_prev) + small)
      if (rel < epsilon) break
    }
    f_prev <- f[it]
  }
  if (it == maxit && rel >= epsilon)
    warning(paste0("maximum iterations (", maxit, ") reached..."), call. = FALSE)

  out <- list(X = s$X, C = C, iter = it, objfunc.iter = f[seq_len(it)],
              objfunc.init = f_init, objfunc = f[it], n.damped = n.damped,
              C.status = "off", C.unident = NA_integer_)
  if (C.polish) {
    pol <- .nmfkc.net.cov.C(s$P, s$H, s$Z, Mmis)
    out$C.status <- pol$status; out$C.unident <- pol$n.unident
    if (pol$status == "ok") {
      fp <- D(s, pol$C, c0) - fill(s, pol$C)$ss
      if (fp <= out$objfunc + 1e-12 * c0) { out$C <- pol$C; out$objfunc <- fp }
      else out$C.status <- "kept"
    }
  }
  out
}


## The fit.  Y has 0 at the entries that are not observed; `obs` is their
## logical complement (symmetric), NULL when every entry is observed.
.nmfkc.net.cov.fit <- function(Y, A, Q, obs, diag.exclude, epsilon, maxit,
                               nstart, seed, X.init, ex, prefix, cl, t0) {
  bad <- function(...) stop("nmfkc.net(): ", ..., call. = FALSE)
  small <- 1e-16
  N <- nrow(Y); K <- nrow(A); At <- t(A)
  miss <- if (is.null(obs) || all(obs)) NULL else !obs
  if (!is.null(miss) && all(miss)) bad("no entry of Y is observed.")
  Mmis <- if (is.null(miss)) NULL
          else if (all(diag(miss)) && sum(miss) == N) "diag" else miss + 0
  pre <- list(At = At, S = A %*% At, G0 = A %*% (Y %*% At), c0 = sum(Y^2),
              Mmis = Mmis)
  G0 <- pre$G0 <- (pre$G0 + t(pre$G0)) / 2
  ## A covariate that is zero at every node says nothing about its row of X:
  ## keep that row at 0 rather than at its start, on which the prediction for
  ## a new node having the covariate would then depend.
  zero.cov <- rowSums(A) == 0
  C.polish <- if (is.null(ex$C.polish)) TRUE else isTRUE(ex$C.polish)
  fill_zeros <- function(X) { X[X <= 0] <- mean(X[X > 0]) / 100; X }

  C.init <- ex$C.init
  if (!is.null(C.init)) {
    C.init <- as.matrix(C.init)
    if (!identical(dim(C.init), c(Q, Q))) stop("C.init must have dimensions (rank, rank).")
    if (anyNA(C.init) || any(C.init < 0)) stop("C.init must be non-negative for type='tri'.")
    if (!isSymmetric(unname(C.init), tol = 1e-10)) {
      warning("nmfkc.net: C.init symmetrized via (C + C^T)/2.")
      C.init <- (C.init + t(C.init)) / 2
    }
  }
  run <- function(X, C) .nmfkc.net.cov.run_once(pre, X, C, maxit, epsilon, C.polish)

  J <- NULL
  if (!is.null(ex$X.anchor)) {
    ## ---- anchors: X[J[q], -q] = 0 in the start, which the updates keep ----
    if (is.matrix(X.init))
      bad("X.anchor and a matrix X.init cannot be combined; put the zeros in X.init.")
    M0 <- .nmfkc.net.cov.M0(Y, At, miss)
    J <- .nmfkc.net.cov.anchor(ex$X.anchor, M0, A, Q)
    X0 <- .nmfkc_anchor_start(M0, J, 1e-10)
    free <- X0 <= 0; free[J, ] <- FALSE
    X0[free] <- mean(X0[X0 > 0]) / 100
    X0[zero.cov, ] <- 0
    C0 <- if (!is.null(C.init)) C.init else {
      ## X0[J, ] = I, so M[J, J] = C; keep it off zero, where it would stay
      M <- M0[J, J, drop = FALSE]
      pmax((M + t(M)) / 2, 1e-3 * mean(diag(M)))
    }
    best <- run(unname(X0), unname(C0))
  } else {
    if (is.matrix(X.init) || (is.numeric(X.init) && length(X.init) > 1L)) {
      X.init <- as.matrix(X.init)
      if (!identical(dim(X.init), c(K, Q)))
        bad("with covariates X.init must have dimensions (nrow(A), rank) = (",
            K, ", ", Q, ").")
      if (anyNA(X.init) || any(X.init < 0)) bad("X.init must be non-negative.")
    } else if (!is.character(X.init) || length(X.init) != 1L) {
      bad("X.init must be a method name or a (nrow(A) x rank) matrix.")
    }
    start_X <- function(s_seed) {
      if (is.matrix(X.init)) return(unname(X.init))
      if (X.init == "spa") {
        rows <- tryCatch(.nmfkc_spa_rows(G0, Q), error = function(e)
          bad("X.init = \"spa\" found fewer than rank = ", Q,
              " linearly independent rows of A Y A'.  Use a smaller rank or ",
              "another X.init."))
        return(fill_zeros(.nmfkc_anchor_start(G0, rows, 1e-10)))
      }
      if (X.init == "random") {
        set.seed(s_seed)
        return(matrix(abs(stats::rnorm(K * Q)) * 0.1, K, Q))
      }
      if (X.init == "kmeans_ind") {
        set.seed(s_seed)
        km <- tryCatch(stats::kmeans(G0, centers = Q, iter.max = 100, nstart = 10),
                       error = function(e) NULL)
        if (!is.null(km)) {
          X <- matrix(0.01, K, Q)
          X[cbind(seq_len(K), km$cluster)] <- 1
          return(X)
        }
      }
      unname(.init_X_method(if (X.init == "kmeans_ind") "kmeans" else X.init,
                            G0, Q, seed = s_seed))
    }
    best <- NULL
    for (s in seq_len(nstart)) {
      s_seed <- seed + 7919L * (s - 1L)
      X0 <- start_X(s_seed)
      X0[zero.cov, ] <- 0
      C0 <- if (!is.null(C.init)) unname(C.init) else {
        set.seed(s_seed + 1L)
        M <- matrix(abs(stats::rnorm(Q * Q)) * 0.1, Q, Q)
        (M + t(M)) / 2
      }
      out <- run(X0, C0)
      if (is.null(best) || out$objfunc < best$objfunc) best <- out
    }
  }
  X <- best$X; C <- best$C

  ## ---- order of the bases as in nmfkc.net(); anchors keep theirs ----
  if (Q > 1L && is.null(J)) {
    idx <- order(as.vector(matrix(seq_len(K) / K, nrow = 1) %*% X))
    X <- X[, idx, drop = FALSE]; C <- C[idx, idx, drop = FALSE]
  }
  lab <- paste0(prefix, seq_len(Q))
  nodes <- if (!is.null(rownames(Y))) rownames(Y)
           else if (!is.null(colnames(Y))) colnames(Y) else colnames(A)
  dimnames(X) <- list(rownames(A), lab); dimnames(C) <- list(lab, lab)
  Z <- At %*% X; dimnames(Z) <- list(nodes, lab)
  B <- C %*% t(Z)
  Yhat <- Z %*% B

  Wmat <- if (is.null(miss)) NULL else obs + 0
  resid <- Y - Yhat
  if (!is.null(miss)) resid[miss] <- 0
  n.obs <- if (is.null(miss)) length(Y) else sum(obs)
  objfunc <- sum(resid^2)
  y.obs <- if (is.null(miss)) as.vector(Y) else Y[obs]
  sst <- sum((y.obs - mean(y.obs))^2)
  r2 <- .r.squared.all(Y, Yhat, Y.weights = Wmat)

  share <- function(M) M / (rowSums(M) + small)
  major <- function(M) {                          # NA for a row of zeros
    k <- apply(M, 1, which.max); k[rowSums(M) == 0] <- NA_integer_; k
  }
  ## A row of X.prob adds up to 1 however small the row of X is, so keep how much
  ## of the membership of the nodes having a covariate comes from it.
  X.contrib <- rowSums(A) * rowSums(X) / (as.vector((A > 0) %*% rowSums(Z)) + small)
  names(X.contrib) <- rownames(A)
  result <- list(
    call = cl,
    X = X, C = C, Cp = NULL, Cn = NULL,
    XB = Yhat, Y1hat = Yhat,
    ## Y ~ Z C Z' with Z = A'X, so the scores are C Z' and a new node with
    ## covariates a is predicted by a'X B.
    B = B,
    X.prob = share(X), X.cluster = major(X),       # covariates
    X.contrib = X.contrib,
    Z = Z, Z.prob = share(Z), Z.cluster = major(Z),  # nodes
    rank = Q, dims = c(N = N, K = K),
    type = "tri",
    C.importance = .nmfkc.net.cov.importance(Y, Z, C, obs),
    objfunc = objfunc, objfunc.iter = best$objfunc.iter,
    r.squared = r2$r.squared,
    r.squared.uncentered = r2$r.squared.uncentered,
    r.squared.centered = r2$r.squared.centered,
    r.squared.overall = if (sst > 0) 1 - objfunc / sst else NA_real_,
    mae = sum(abs(resid)) / n.obs,
    sigma = sqrt(objfunc / n.obs),
    iter = best$iter, maxit = maxit, epsilon = epsilon,
    converged = (best$iter < maxit),
    n.damped = best$n.damped,
    C.polish.status = best$C.status, C.polish.unident = best$C.unident,
    runtime = as.numeric((proc.time() - t0)[3]),
    X.restriction = "colSums"
  )
  if (!is.null(J)) {
    names(J) <- lab
    result$X.anchor <- J
  }
  if (diag.exclude) result$diag.exclude <- TRUE
  class(result) <- c("nmfkc.net.cov", "nmfkc.net.tri", "nmfkc.net", "nmfkc", "nmf")
  result
}


## Importance of each link: the loss of R^2 over the distinct pairs i < j when
## the term of C[q, r] is deleted from the fitted values and nothing is refitted.
## With e the residuals and T = C[q, r] (z_q z_r' + z_r z_q') (C[q, q] z_q z_q'
## for q = r), it is (2 sum e T + sum T^2) / SST.  The sums over i < j are half
## of those over i != j, so only N x Q products are needed, not the pairs.
## Y has 0 where obs is FALSE; obs = NULL when every entry is observed.
.nmfkc.net.cov.importance <- function(Y, Z, C, obs = NULL) {
  N <- nrow(Z); Q <- ncol(Z)
  off <- if (is.null(obs)) matrix(TRUE, N, N) else obs
  diag(off) <- FALSE
  y <- Y[off]
  sst <- sum((y - mean(y))^2) / 2
  E <- (Y - Z %*% tcrossprod(C, Z)) * off
  ## sum over j != i of o_ij M[j, ]
  Osum <- if (sum(off) == N * (N - 1)) function(M) rep(colSums(M), each = N) - M
          else function(M) off %*% M
  eT <- crossprod(Z, E %*% Z)
  Z2 <- Z^2
  TT <- crossprod(Z2, Osum(Z2))
  diag(eT) <- diag(eT) / 2; diag(TT) <- diag(TT) / 2
  if (Q > 1L) {
    pr <- which(upper.tri(C), arr.ind = TRUE)
    W <- Z[, pr[, 1], drop = FALSE] * Z[, pr[, 2], drop = FALSE]
    w <- colSums(W * Osum(W))
    TT[pr] <- TT[pr] + w
    TT[pr[, 2:1, drop = FALSE]] <- TT[pr]
  }
  out <- (2 * C * eT + C^2 * TT) / if (sst > 0) sst else NA_real_
  out <- (out + t(out)) / 2
  dimnames(out) <- dimnames(C)
  out
}


## X.anchor -> one covariate (row of A) per basis.
.nmfkc.net.cov.anchor <- function(X.anchor, M0, A, Q) {
  bad <- function(...) stop("nmfkc.net(): ", ..., call. = FALSE)
  K <- nrow(A)
  if (Q > K) bad("X.anchor needs rank <= nrow(A) = ", K, ".")
  if (identical(X.anchor, "spa"))
    return(tryCatch(.nmfkc_spa_rows(M0, Q), error = function(e)
      bad("X.anchor = \"spa\" found fewer than rank = ", Q,
          " linearly independent covariates.  Use a smaller rank.")))
  J <- if (is.character(X.anchor)) match(X.anchor, rownames(A)) else X.anchor
  if (!is.numeric(J) || anyNA(J) || any(J != round(J)) || any(J < 1) || any(J > K))
    bad("X.anchor must be \"spa\", or one covariate (row of A) per basis, ",
        "given by index or by name.")
  J <- as.integer(J)
  if (length(J) != Q || anyDuplicated(J))
    bad("X.anchor must give ", Q, " distinct covariates, one per basis.")
  if (any(rowSums(A[J, , drop = FALSE]) == 0))
    bad("an anchor covariate is zero at every node.")
  J
}


#' @title Predict links and memberships from a network fit with covariates
#' @description
#' For a fit of \code{\link{nmfkc.net}} with covariates \code{A}, whose model
#' is \eqn{Y \approx A^\top X C X^\top A}, the links of nodes that were not in
#' the network follow from their covariates alone.
#'
#' @param object A fit of \code{\link{nmfkc.net}} with \code{A}.
#' @param newA Covariates of \eqn{M} new nodes, a \eqn{K \times M} matrix with
#'   the rows of \code{A}.  \code{NULL} (default) stands for the fitted nodes.
#' @param newA2 Covariates of a second set of nodes (\eqn{K \times M_2}), to
#'   predict the links between the two sets.  \code{NULL} (default) stands for
#'   the fitted nodes.
#' @param type \code{"response"} (default) for the links, or
#'   \code{"membership"} for the share of each basis in the nodes of
#'   \code{newA} (the rows of \eqn{newA^\top X}, scaled to sum to 1).
#' @param ... Not used.
#' @return For \code{"response"}, the \eqn{M \times N} matrix
#'   \eqn{newA^\top X C X^\top A} (\eqn{M \times M_2} with \code{newA2}); for
#'   \code{"membership"}, an \eqn{M \times Q} matrix (a row of zeros for a node
#'   whose covariates are all zero).
#' @seealso \code{\link{nmfkc.net}}
#' @section Lifecycle:
#' This function is \strong{experimental}. The interface may change in
#' future versions; details are to be described in an upcoming paper.
#' @examples
#' group <- rep(1:4, each = 5)
#' A <- 1 * outer(1:4, group, "==")
#' rownames(A) <- paste0("class", 1:4)
#' set.seed(1)
#' Y <- outer(group, group, function(a, b) ifelse((a > 2) == (b > 2), 3, 1))
#' Y <- Y + matrix(runif(400), 20, 20); Y <- (Y + t(Y)) / 2
#' fit <- nmfkc.net(Y, rank = 2, A = A)
#' new <- cbind(new1 = c(1, 0, 0, 0), new2 = c(0, 0, 0, 1))
#' round(predict(fit, newA = new)[, 1:6], 2)
#' predict(fit, newA = new, type = "membership")
#' @export
predict.nmfkc.net.cov <- function(object, newA = NULL, newA2 = NULL,
                                  type = c("response", "membership"), ...) {
  type <- match.arg(type)
  X <- object$X
  score <- function(A, name) {
    if (is.null(A)) return(object$Z)
    A <- as.matrix(A)
    if (nrow(A) != nrow(X))
      stop("predict(): ", name, " must have one row per covariate (", nrow(X),
           ") and one column per node.", call. = FALSE)
    Z <- crossprod(A, X)
    rownames(Z) <- colnames(A)
    Z
  }
  Z1 <- score(newA, "newA")
  if (type == "membership") return(Z1 / (rowSums(Z1) + 1e-16))
  if (is.null(newA2)) return(Z1 %*% object$B)
  Z1 %*% object$C %*% t(score(newA2, "newA2"))
}


## Inference on C for a fit with covariates (dispatched by nmfkc.net.inference()).
##
## X is taken as given.  y_ij = sum_{q <= r} C[q, r] d_qr(i, j) + e_ij with
## d_qr(i, j) = h (z_iq z_jr + z_ir z_jq), h = 1 for q < r and 1/2 for q = r, is
## then a linear model over the distinct observed pairs i <= j.  Its least
## squares without the sign constraint has the criterion of the fit (a pair
## i < j counts twice as much as a self-link), so the estimate is the fitted C
## when no entry of C is at zero.  A test built on the non-negative estimate
## would not be centred when another entry sits at zero.
##
## With M(O) = W' O W, W the N x Q(Q+1)/2 matrix of the products z_a z_b, the
## crossproduct of the design weighted by a symmetric O is
##   h_qr h_st (M[qs, rt] + M[qt, rs]),
## so the N(N-1)/2 x Q(Q+1)/2 design is never formed.
##
## Variances (e = residuals, u_p = e_p d_p, S_i = sum of u_p over the pairs that
## contain node i): "hc" sum_p u_p u_p'; "dyadic" S'S - sum_{i<j} u_p u_p', which
## allows for correlation between pairs that share a node, its negative
## eigenvalues set to 0; "dyadic2" S'S.  The last two are times N / (N - 1).
.nmfkc.net.cov.inference <- function(object, Y, ex) {
  bad <- function(...) stop("nmfkc.net.inference(): ", ..., call. = FALSE)
  known <- c("se", "adjust", "nsim", "seed", "Y.weights")
  skip <- setdiff(names(ex), known)
  if (length(ex) && (is.null(names(ex)) || any(!nzchar(names(ex)))))
    bad("options passed through ... must be named.")
  if (length(skip))
    warning("nmfkc.net.inference(): ignored for a fit with covariates (A): ",
            paste(skip, collapse = ", "), ".", call. = FALSE)
  pick <- function(x, choices) if (is.null(x)) choices[1L] else match.arg(x, choices)
  se     <- pick(ex$se, c("dyadic", "dyadic2", "hc"))
  adjust <- pick(ex$adjust, c("maxT", "holm", "bonferroni", "none"))
  nsim   <- if (is.null(ex$nsim)) 1e5 else ex$nsim
  seed   <- if (is.null(ex$seed)) 123 else ex$seed

  Z <- unname(object$Z); N <- nrow(Z); Q <- ncol(Z)
  lab <- rownames(object$C)

  ## ---- observed pairs, as in nmfkc.net() ----
  Y <- unname(as.matrix(Y)); storage.mode(Y) <- "double"
  if (!identical(dim(Y), c(N, N))) bad("Y must be the ", N, " x ", N, " matrix of the fit.")
  Y <- (Y + t(Y)) / 2
  O <- !is.na(Y)
  if (!is.null(ex$Y.weights)) {
    W <- unname(as.matrix(ex$Y.weights)); storage.mode(W) <- "double"
    if (!identical(dim(W), c(N, N))) bad("Y.weights must be N x N.")
    W <- (W + t(W)) / 2
    O <- O & !is.na(W) & W > 0
  }
  if (isTRUE(object$diag.exclude)) diag(O) <- FALSE
  Y[!O] <- 0
  O <- O + 0
  obj <- sum(O * (Y - Z %*% tcrossprod(unname(object$C), Z))^2)
  if (abs(obj - object$objfunc) > 1e-6 * max(sum(Y^2), 1e-300))
    warning("nmfkc.net.inference(): Y is not the matrix that was fitted (its missing ",
            "entries included; give Y.weights if the fit had them). X is taken as given.",
            call. = FALSE)

  ## ---- least squares for C given X ----
  pr <- which(upper.tri(diag(Q), diag = TRUE), arr.ind = TRUE)
  q <- pr[, 1]; r <- pr[, 2]; L <- length(q)
  h <- ifelse(q == r, 0.5, 1)
  id <- matrix(0L, Q, Q); id[pr] <- seq_len(L); id[pr[, 2:1, drop = FALSE]] <- seq_len(L)
  Wz <- Z[, q, drop = FALSE] * Z[, r, drop = FALSE]
  gram <- function(O) {
    M <- crossprod(Wz, O %*% Wz)
    outer(seq_len(L), seq_len(L), function(a, b)
      h[a] * h[b] * (M[cbind(id[cbind(q[a], q[b])], id[cbind(r[a], r[b])])] +
                     M[cbind(id[cbind(q[a], r[b])], id[cbind(r[a], q[b])])]))
  }
  G <- gram(O)
  keep <- diag(G) > 0                       # FALSE for an empty basis
  if (!any(keep)) bad("no observed pair depends on C.")
  d <- 1 / sqrt(diag(G)[keep])
  Gs <- G[keep, keep, drop = FALSE] * outer(d, d)
  ev <- eigen(Gs, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < 1e-10 * max(ev))
    bad("C is not determined given X (the memberships of the nodes are collinear, ",
        "or too few pairs are observed). Use a smaller rank.")
  B <- solve(Gs) * outer(d, d)
  g <- (h * crossprod(Z, Y %*% Z)[pr])[keep]
  th <- numeric(L); th[keep] <- as.vector(B %*% g)
  Cls <- matrix(0, Q, Q); Cls[pr] <- th; Cls[pr[, 2:1, drop = FALSE]] <- th
  E <- O * (Y - Z %*% tcrossprod(Cls, Z))

  ## ---- variance ----
  e0 <- diag(E); E0 <- E; diag(E0) <- 0
  U <- gram(E0^2)[keep, keep, drop = FALSE]                    # pairs i < j
  if (se == "hc") {
    D0 <- e0 * Wz
    meat <- U + (crossprod(D0) * outer(h, h))[keep, keep, drop = FALSE]
    size <- norm(meat, "F")
  } else {
    EZ <- E %*% Z
    Si <- (Z[, q, drop = FALSE] * EZ[, r, drop = FALSE] +
           Z[, r, drop = FALSE] * EZ[, q, drop = FALSE] - e0 * Wz) *
          rep(h, each = N)
    meat <- crossprod(Si[, keep, drop = FALSE])
    size <- norm(meat, "F")
    if (se == "dyadic") {
      ei <- eigen(meat - U, symmetric = TRUE)
      meat <- ei$vectors %*% (pmax(ei$values, 0) * t(ei$vectors))
    }
    meat <- meat * N / (N - 1)
  }
  V <- matrix(NA_real_, L, L)
  V[keep, keep] <- B %*% meat %*% B
  s <- sqrt(pmax(diag(V), 0))
  ## No standard error where the variance is 0 up to the rounding of the matrix
  ## products: z would be 0/0 for an absent link between bases that do not
  ## overlap (estimate 0, no residual), and x/0 for a link whose pairs are all
  ## equal.  The rounding of the eigenvalue step differs between BLAS versions
  ## (Windows gives 0, OpenBLAS a variance of 3e-18 in the same example).
  s[keep][diag(V)[keep] <= 10 * L * .Machine$double.eps * size * rowSums(B^2)] <- NA_real_
  s[!is.na(s) & s <= 1e-12 * max(abs(th))] <- NA_real_
  th[!keep] <- NA_real_
  z <- th / s
  p <- stats::pnorm(z, lower.tail = FALSE)

  ## ---- links between bases: multiple comparisons ----
  bt <- which(q < r); ok <- bt[!is.na(z[bt])]
  p.adj <- rep(NA_real_, L)
  if (length(ok) && adjust == "maxT") {
    ## single step: largest z under the normal limit with the correlation of the
    ## estimates.  Sorted by z, so the draws do not depend on the basis numbers.
    ok <- ok[order(-z[ok], q[ok], r[ok])]
    R <- stats::cov2cor(V[ok, ok, drop = FALSE])
    .rng <- .nmfkc.rng.save(seed)
    on.exit(.nmfkc.rng.restore(.rng), add = TRUE)
    if (!is.null(seed)) set.seed(seed)
    ## R is singular when eigenvalues were set to 0; the ridge keeps the root, and
    ## with it the draws, from depending on rounding.
    root <- t(chol(R + diag(1e-8, length(ok))))
    big <- tcrossprod(matrix(stats::rnorm(nsim * length(ok)), nsim), root)
    big <- sort(do.call(pmax, as.data.frame(big)))
    p.adj[ok] <- (1 + nsim - findInterval(z[ok], big, left.open = TRUE)) / (1 + nsim)
  } else if (length(ok)) {
    p.adj[ok] <- stats::p.adjust(p[ok], adjust)
  }

  sym <- function(v) {
    M <- matrix(NA_real_, Q, Q, dimnames = list(lab, lab))
    M[pr] <- v; M[pr[, 2:1, drop = FALSE]] <- v; M
  }
  P <- object$Z.prob[rowSums(Z) > 0, , drop = FALSE]
  overlap <- mean(1 - apply(P, 1, max))
  ## In simulations a blurred A with an overlap of 0.016 already raised the size
  ## of the 5 percent test to up to 0.1.
  if (overlap > 0.01)
    warning(sprintf(paste0("nmfkc.net.inference(): the memberships of the nodes overlap ",
                           "(mean of 1 - largest share: %.3f), so the p-values are only ",
                           "descriptive; see ?nmfkc.net.inference."), overlap), call. = FALSE)

  n.pairs <- sum(O[upper.tri(O, diag = TRUE)])
  object$C.ls <- sym(th)
  object$C.se <- sym(s)
  object$coefficients <- data.frame(
    Basis.row = lab[q[bt]], Basis.col = lab[r[bt]], Estimate = th[bt], SE = s[bt],
    z_value = z[bt], p_value = p[bt], p_adj = p.adj[bt], stringsAsFactors = FALSE)
  object$sigma2.used <- sum(E[upper.tri(E, diag = TRUE)]^2) / (n.pairs - sum(keep))
  object$C.p.side <- "one.sided"
  object$se.type <- se
  object$p.adjust <- adjust
  object$overlap <- overlap
  object$n.pairs <- n.pairs
  class(object) <- c("nmfkc.net.inference", "nmfkc.net.cov", "nmfkc.net.tri", "nmfkc.net",
                     "nmfkc.inference", "nmf.inference", "nmfkc", "nmf")
  object
}


## Coefficient table of summary.nmfkc.net.inference() for a fit with covariates.
.print.nmfkc.net.cov.inference <- function(x, digits, max.coef, by) {
  cat("Inference on the links between bases (X taken as known):\n")
  cat("  Observed pairs:  ", x$n.pairs, "\n")
  cat("  sigma^2:         ", format(x$sigma2.used, digits = digits), "\n")
  cat("  Standard errors: ",
      switch(x$se.type,
             dyadic  = "dyadic (pairs sharing a node may be correlated)",
             dyadic2 = "dyadic, conservative version",
             hc      = "pairs independent"), "\n")
  cat(sprintf("  Node overlap:     %.3f%s\n", x$overlap,
              if (x$overlap > 0.01) "  (p-values are descriptive only)" else ""))
  cf <- x$coefficients
  if (is.null(cf) || !nrow(cf)) { cat("\n"); return(invisible(NULL)) }
  n.all <- nrow(cf)
  cf <- cf[.coef.order.by(cf, by), , drop = FALSE]
  cf <- cf[.coef.show.idx(cf, max.coef)$idx, , drop = FALSE]
  if (nrow(cf) < n.all)
    cat(sprintf("\n(showing %d of %d links; use x$coefficients for all)\n",
                nrow(cf), n.all))
  pval <- function(p) ifelse(p < 2.2e-16, "<2e-16", formatC(p, format = "g", digits = 3))
  tab <- data.frame(
    Estimate = formatC(cf$Estimate, format = "f", digits = 3),
    SE = formatC(cf$SE, format = "f", digits = 3),
    z = formatC(cf$z_value, format = "f", digits = 2),
    p = pval(cf$p_value), a = pval(cf$p_adj),
    s = as.character(stats::symnum(cf$p_adj, corr = FALSE, na = "",
          cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1),
          symbols = c("***", "**", "*", ".", " "))),
    row.names = paste0(cf$Basis.row, ":", cf$Basis.col), stringsAsFactors = FALSE)
  names(tab) <- c("Estimate", "Std. Error", "z value", "Pr(>z)", "adjusted", "")
  cat("\nLinks (C, off-diagonal):\n")
  print(tab)
  cat("---\n")
  cat("Signif. codes (adjusted p):  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1\n")
  cat("Adjustment for", sum(!is.na(x$coefficients$p_adj)), "links:", x$p.adjust, "\n\n")
  invisible(NULL)
}


## Options of nmfkc.net.DOT() that exist only for a fit with covariates.
.nmfkc.net.cov.dot_options <- function(dots, object) {
  bad <- function(...) stop("nmfkc.net.DOT(): ", ..., call. = FALSE)
  get <- function(name, default) {
    v <- dots[[name, exact = TRUE]]
    if (is.null(v)) default else v
  }
  K <- nrow(object$X); N <- nrow(object$Z)
  one <- function(v, name, hi = Inf) {
    if (!is.numeric(v) || length(v) != 1L || is.na(v) || v < 0 || v > hi)
      bad(name, " must be a single number", if (is.finite(hi)) paste0(" from 0 to ", hi), ".")
    v
  }
  out <- list(
    view = match.arg(get("view", "node"), c("node", "covariate", "full", "bundle")),
    link.max = one(get("link.max", 10), "link.max"),
    link.min = one(get("link.min", 0.2), "link.min", 1),
    A.label = get("A.label", if (is.null(rownames(object$X))) paste0("A", seq_len(K))
                             else rownames(object$X)),
    A.title = get("A.title", "Covariates (A)"),
    A.id = paste0("A_", seq_len(K)))
  if (length(out$A.label) != K) bad("A.label must have one label per covariate (", K, ").")
  pos <- get("node.pos", NULL)
  if (!is.null(pos)) {
    pos <- unname(as.matrix(pos))
    if (!is.numeric(pos) || !identical(dim(pos), c(N, 2L)) || !all(is.finite(pos)))
      bad("node.pos must be a numeric ", N, " x 2 matrix without missing values.")
    ext <- max(apply(pos, 2, function(v) diff(range(v))))
    out$node.pos <- pos * get("pos.scale", if (ext > 0) 8 / ext else 1)
  }
  out
}

## Colours of nodes or covariates from their shares H (rows): mixed or largest.
.nmfkc.net.cov.dot_colors <- function(H, X.color, basis_rgb, cluster) {
  col <- if (cluster == "soft") {
    m <- pmin(pmax(H %*% basis_rgb, 0), 1)
    grDevices::rgb(m[, 1], m[, 2], m[, 3])
  } else X.color[apply(H, 1, which.max)]
  col[rowSums(H) == 0] <- "gray90"
  col
}

## The covariate layer of nmfkc.net.DOT().
.nmfkc.net.cov.dot_covariates <- function(object, opt, X.color, basis_rgb, cluster,
                                          box_style, box_color) {
  col  <- .nmfkc.net.cov.dot_colors(object$X.prob, X.color, basis_rgb, cluster)
  used <- object$X.contrib >= 0.01
  boxed <- !identical(box_style, "none")
  paste0("\n  // Covariates (rows of A)\n",
         if (boxed) sprintf('  subgraph cluster_Covariate{label="%s" style="%s" color="%s" penwidth=1.0;\n',
                            opt$A.title, box_style, box_color),
         paste0(sprintf('  %s [label="%s", shape=box, style="%s", fillcolor="%s", penwidth=0.5];\n',
                        opt$A.id, opt$A.label,
                        ifelse(used, "filled,rounded", "filled,rounded,dashed"),
                        ifelse(used, col, "gray90")), collapse = ""),
         if (boxed) "  }\n")
}
