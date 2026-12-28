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
  result <- list(
    call = cl,
    X = X, C = C, Cp = NULL, Cn = NULL,
    XB = Yhat, Y1hat = Yhat,
    ## Y ~ Z C Z' with Z = A'X, so the scores are C Z' and a new node with
    ## covariates a is predicted by a'X B.
    B = B,
    X.prob = share(X), X.cluster = major(X),       # covariates
    Z = Z, Z.prob = share(Z), Z.cluster = major(Z),  # nodes
    rank = Q, dims = c(N = N, K = K),
    type = "tri",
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
