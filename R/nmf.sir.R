# =====================================================================
#  NMF-SIR: readable directions in sliced inverse regression
#
#  Function form of the procedure document r38 (2026-12-31) of the project
#  NMF-SIR2026; with seed = 1 it returns the values of the paper.
#
#  Y (P x N, columns are individuals), rank (Q), X (P x Q), C (Q x H) and A
#  (kernel covariates) are as in nmfkc().  The matrix of directions is called
#  `direction`: it is not the B = C A of nmfkc().
# =====================================================================

#' Readable directions in sliced inverse regression by NMF
#'
#' @description
#' Inverse regression for predictors \eqn{Y} (\eqn{P \times N}) whose
#' conditional mean given a \code{response} \eqn{y} is a non-negative background plus
#' non-negative components with response-dependent amounts,
#' \deqn{E(Y_n \mid y_n) = g + X c(y_n).}
#' The function estimates the components \eqn{X}, their amounts \eqn{C} in
#' slices of \eqn{y}, an inverse error covariance \eqn{L}, and the directions
#' \eqn{L X}.  A change \eqn{h} of the amounts changes the mean by \eqn{X h},
#' and \eqn{L X h} is the linear combination of the predictors that detects this
#' change best.  \code{\link{nmf.sir.contrast}} gives both for two values of the
#' response.
#'
#' @details
#' \enumerate{
#'   \item \emph{Slices and variables.}  \eqn{y} is sliced at its quantiles.
#'     Variables whose slice means differ are selected (chi-squared tests,
#'     Benjamini-Hochberg, 5%).  Variables that are not selected but whose
#'     residuals are related to those of the selected ones are retained for the
#'     error covariance only.
#'   \item \emph{Background.}  \eqn{g_p} is a weighted mean of the smallest
#'     slice means of variable \eqn{p}: three of them, and more as long as they
#'     do not differ significantly.  It can also be given (\code{background}).
#'   \item \emph{Factorization.}  With the slice means \eqn{M} and the slice
#'     proportions \eqn{\pi}, \code{\link{nmfkc}} fits
#'     \eqn{(M - g 1^\top)_+ D_\pi^{1/2} \approx X C D_\pi^{1/2}} from
#'     \code{nstart} random starts.  If the fitted components do not vanish in
#'     the slices that define the background for 20% of the variables or more,
#'     and the data permit it, the background is determined again by linear
#'     programming (\code{simplex()} of the package \pkg{boot}) and the
#'     factorization is repeated.
#'   \item \emph{Error covariance.}  From the residuals about the slice means and
#'     the linear trends within slices: a few leading eigenvectors are kept and
#'     the other eigenvalues are replaced by their mean, or a shrinkage estimate
#'     is used if it fits held-out residuals better.
#'   \item \emph{Directions and scores.}
#' }
#'
#' \strong{What can be read.}  If the total of the amounts is nearly constant
#' (\code{rho} below about 0.2), or if the predictors are compositions, a single
#' column of \code{direction} has no meaning of its own; read the contrasts of
#' \code{\link{nmf.sir.contrast}} or the exchanges in \code{exchange}.  If the
#' predictors satisfy a linear constraint such as a constant total, the
#' coefficients of a direction are determined only up to a constant: read their
#' differences and the scores.  Warnings say when the diagnostics advise against
#' reading the components.
#'
#' \strong{Number of components.}  With \code{rank = NULL} it is the smallest
#' number, at least two, for which the residual sum of squares of the best
#' approximation of that rank does not exceed the 95% point of simulated noise.
#' The function stops if there is none; then give \code{rank}.
#'
#' \strong{Random numbers} are used for the noise level, the stability of the
#' eigenvectors, the folds of the cross-validation and a bootstrap test.  They
#' are drawn after \code{set.seed(seed)} at each of these places, and the random
#' stream of the caller is restored.  The starts of the factorization use the
#' seeds \code{1, ..., nstart}, whatever \code{seed} is.
#'
#' @param Y The predictors: numeric matrix (\eqn{P \times N}) without missing
#'   values; rows are variables, columns are individuals.  Constant variables are
#'   left out.
#' @param response The response \eqn{y}: numeric vector of length \eqn{N}.
#' @param rank Number of components \eqn{Q} (at least 2), or \code{NULL} to
#'   choose it from the data.
#' @param type \code{"slice"} (default): the amounts are estimated in the slices.
#'   \code{"kernel"}: after the background has been fixed by the slice fit, the
#'   factorization is repeated with Gaussian-kernel covariates of \eqn{y}.
#' @param background \code{NULL} (default): estimated, see Details.  Otherwise the
#'   background itself, for instance a blank measurement: one non-negative number
#'   for all variables (\code{0} for none) or a vector with one value for each row
#'   of \code{Y}.  It is then kept as it is, also for the choice of the rank.
#'   \code{NA} is allowed for variables that are not used, so that the
#'   \code{background} of another fit can be given.  A background that is too low
#'   shows up in the components or as a further one; the contrasts of
#'   \code{\link{nmf.sir.contrast}} depend on it much less than the components do.
#' @param nslice Number of slices \eqn{H}.
#' @param nstart Number of random starts of the factorization.
#' @param seed Seed for the random numbers (see Details).
#' @param verbose If \code{TRUE}, the warnings of the diagnostics are also
#'   printed as messages.
#' @param ... \code{cores}: number of parallel processes for the starts (default
#'   \code{getOption("mc.cores", 1)}; the result does not depend on it).  Other
#'   names are ignored with a warning.
#'
#' @return A list of class \code{"nmf.sir"} with
#'   \describe{
#'     \item{\code{X}}{Components (\eqn{P \times Q}), columns sum to one;
#'       rows of variables that were not selected are zero.}
#'     \item{\code{C}}{Amounts in the slices (\eqn{Q \times H}).}
#'     \item{\code{background}, \code{background.type}}{Background \eqn{g}
#'       (length \eqn{P}; \code{NA} for variables that are not used), and
#'       whether it is the mean of the smallest slice means (\code{"slices"}),
#'       from linear programming (\code{"lp"}) or \code{"given"}.}
#'     \item{\code{L}}{Inverse error covariance (\eqn{P \times P}; zero for
#'       variables that are not used).}
#'     \item{\code{direction}, \code{score}}{\eqn{L X} (\eqn{P \times Q}) and
#'       the scores of the individuals (\eqn{N \times Q}), centred at
#'       \code{Y.mean}.}
#'     \item{\code{score.cov}, \code{error.sd}}{Error covariance of the scores
#'       (\eqn{Q \times Q}) and error standard deviations of the variables
#'       (length \eqn{P}; \code{NA} for variables that are not used), from the
#'       residuals of step 4.}
#'     \item{\code{rho}, \code{tau}}{Ratio of the smallest to the largest
#'       singular value of the centred amounts, and the weights of the
#'       combination of the amounts that varies least (mean 1).}
#'     \item{\code{exchange}, \code{exchange.pairs}}{Directions of the
#'       exchanges \eqn{L(x_k/\tau_k - x_l/\tau_l)} for the pairs in the
#'       columns of \code{exchange.pairs} (\code{NULL} if a weight is not
#'       positive).}
#'     \item{\code{response}}{The response of the individuals.}
#'     \item{\code{slice}, \code{slice.prob}, \code{response.slice}}{Slice of each
#'       individual, slice proportions and mean responses of the slices.}
#'     \item{\code{Y.selected}, \code{Y.retained}}{Logical vectors of length
#'       \eqn{P}.}
#'     \item{\code{space}, \code{space.score}, \code{space.rank}}{Basis of the
#'       estimated space of directions, its scores and its dimension, which can
#'       be smaller than \code{rank}.}
#'     \item{\code{cov.type}, \code{cov.rank}, \code{cov.lambda}}{Which
#'       inverse covariance is used (\code{"eigen"} or \code{"shrinkage"}),
#'       the number of leading eigenvectors kept, and the shrinkage
#'       intensity chosen by cross-validation.}
#'     \item{\code{rank}, \code{rank.selected}}{The number of components used,
#'       and the one chosen by the rule (\code{NA} if none).}
#'     \item{\code{r.squared.uncentered}}{Share of the sum of squares of the
#'       background-corrected slice means that the factorization reproduces.}
#'     \item{\code{dims}, \code{type}, \code{Y.mean}, \code{call}}{The sizes
#'       \eqn{P, N, Q, H}, the \code{type}, the means of the variables and the
#'       call.}
#'     \item{\code{nmfkc}}{The fit of \code{\link{nmfkc}} with the smallest
#'       residual sum of squares.}
#'     \item{\code{diagnostics}}{A list, see Diagnostics.}
#'   }
#'
#' @section Notation:
#' The names are those of the package, in which \code{Y} is the matrix that is
#' factorized and \code{X} the basis.  In inverse regression the predictors are
#' usually \eqn{x} and the response \eqn{y}, with
#' \eqn{x = \mu + W c(y) + \varepsilon}, \eqn{Var(\varepsilon) = \Delta}:
#' \tabular{ll}{
#'   predictors \eqn{x} \tab columns of \code{Y} \cr
#'   response \eqn{y} \tab \code{response} \cr
#'   components \eqn{W} \tab \code{X} \cr
#'   amounts \eqn{c(y)} in the slices \tab \code{C} \cr
#'   background \eqn{\mu} \tab \code{background} \cr
#'   inverse error covariance \eqn{\Delta^{-1}} \tab \code{L} \cr
#'   direction \eqn{\Delta^{-1} W h} \tab \code{direction}
#' }
#'
#' @section Diagnostics:
#' The entries of \code{diagnostics}:
#' \describe{
#'   \item{\code{rank.tail}, \code{rank.threshold}}{For 1, 2, ... components, the
#'     residual sum of squares of the best approximation of that rank, and the
#'     95% point of noise.}
#'   \item{\code{rank.judge}}{Whether the residual of the fit is explained by
#'     noise: \code{"enough"}, \code{"more components"} (not even the best
#'     approximation of this rank is) or \code{"undecided"}.  \code{NA} for
#'     \code{type = "kernel"}.}
#'   \item{\code{objfunc}, \code{objfunc.gap}}{Residual sum of squares of the
#'     factorization, and its excess over the best approximation without signs.}
#'   \item{\code{nstart}}{Starts tried (\code{try}), failed (\code{fail}), within
#'     \code{1e-6} of the total sum of squares of the best one (\code{near}), and
#'     converged (\code{conv}).}
#'   \item{\code{X.distance}}{Largest half-\eqn{L_1} distance between the
#'     components of these near-best starts and of the best one.}
#'   \item{\code{ident.verdict}, \code{ident.pairs}, \code{ident.width}}{Mixing
#'     diagnostic: verdict and pairs of the algebraic check of
#'     \code{\link{nmfkc.ident}}, and half the total width of the ranges of each
#'     component.  A width above 0.1 gives a warning.}
#'   \item{\code{background.check}}{Share of the selected variables for which the
#'     fitted components do not vanish in the background slices (mean
#'     contribution above two standard errors).  0.15 or more gives a warning,
#'     except for a given background, for which it says that the background is
#'     lower than the smallest slice means.}
#'   \item{\code{background.above}}{Share of the selected variables whose
#'     background is more than two standard errors above the mean of the smallest
#'     slice means.  0.15 or more gives a warning.}
#'   \item{\code{background.lp}}{Whether the background was determined by linear
#'     programming; \code{NA} if it should have been but the program was not
#'     solved.}
#'   \item{\code{background.rho}}{Smallest number of standard errors by which the
#'     background must be raised to be compatible with the space of the slice
#'     means (\code{NA} if the program was not solved or the background is given).}
#'   \item{\code{background.nslice}, \code{n.retained}}{Number of slices averaged
#'     in the background of each variable that is used, and number of variables
#'     retained in each round.}
#'   \item{\code{dH}, \code{dH.threshold}, \code{dH.check}}{Number of singular
#'     values of the centred slice means above the noise, the threshold, and
#'     whether the number agrees with \code{rank}.}
#'   \item{\code{p.score}, \code{p.cov}}{If \code{dH < rank}: p-values of the
#'     tests that the mean has fewer than \code{rank} dimensions, and that the
#'     error covariance is constant outside the space of the mean (\code{NA} if
#'     not computed).}
#'   \item{\code{space.X}}{Whether \code{space} is spanned by the directions of
#'     the components rather than by those of the slice means.}
#'   \item{\code{n.constraint}, \code{constraint}}{Number of linear constraints
#'     that the variables satisfy (\code{NA} if there are too few distinct
#'     individuals), and an orthonormal basis of their coefficients (\code{NULL}
#'     if there are none).}
#'   \item{\code{cov.stability}, \code{cov.gap}, \code{cov.rank0}}{Bootstrap
#'     stability of the leading eigenspaces, the gaps of the eigenvalues, and the
#'     number of eigenvectors before the first unstable one.}
#'   \item{\code{dLL}, \code{dJ}, \code{dJ.exchange}}{Shrinkage against eigenvector
#'     estimate on held-out residuals, positive in favour of shrinkage:
#'     likelihood, efficiency for each component and for each exchange.}
#'   \item{\code{warnings}}{The warnings of the diagnostics.}
#' }
#'
#' @section Lifecycle:
#' This function is \strong{experimental}.  The interface may change in
#' future versions; details are to be described in an upcoming paper.
#'
#' @references
#' Li, K.-C. (1991).  Sliced inverse regression for dimension reduction.
#' \emph{Journal of the American Statistical Association}, 86(414), 316--327.
#' \doi{10.1080/01621459.1991.10475035}
#'
#' Cook, R. D. (2007).  Fisher lecture: Dimension reduction in regression.
#' \emph{Statistical Science}, 22(1), 1--26.
#' \doi{10.1214/088342306000000682}
#'
#' @seealso \code{\link{summary.nmf.sir}}, \code{\link{plot.nmf.sir}},
#'   \code{\link{nmf.sir.contrast}}, \code{\link{nmfkc}},
#'   \code{\link{nmfkc.ident}}
#'
#' @examples
#' ## two components on a background of 5: the amount of the first increases from
#' ## y = 0.6, that of the second is largest at y = 0.5
#' set.seed(1)
#' N <- 300; y <- runif(N)
#' X0 <- cbind(c(4, 3, 2, 1, 0, 0, 0, 0), c(0, 0, 0, 1, 1, 2, 3, 3)) / 10
#' amount <- rbind(50 * pmax(y - 0.6, 0), 20 * exp(-((y - 0.5) / 0.08)^2))
#' Y <- 5 + X0 %*% amount + matrix(rnorm(8 * N), 8)
#' rownames(Y) <- paste0("v", 1:8)
#' fit <- nmf.sir(Y, response = y, rank = 2, nstart = 10)
#' summary(fit)
#' plot(fit)                                    # amounts
#' round(cbind(X0, fit$X), 2)
#'
#' ## from y = 0.5 to y = 0.9: change of the mean, and the direction that reads it
#' ct <- nmf.sir.contrast(fit, 0.5, 0.9)
#' summary(ct)
#' plot(ct)
#' plot(ct, type = "score")
#'
#' @export
nmf.sir <- function(Y, response, rank = NULL, type = c("slice", "kernel"),
                    background = NULL, nslice = 10, nstart = 40, seed = 123,
                    verbose = FALSE, ...) {
  cl <- match.call()
  type <- match.arg(type)
  dots <- .nmfkc_dot_dots(list(...), "cores", "nmf.sir")
  cores <- if (is.null(dots$cores)) getOption("mc.cores", 1L) else dots$cores
  Y <- as.matrix(Y)
  if (!is.numeric(Y) || !all(is.finite(Y)))
    stop("Y must be a numeric matrix without missing or infinite values")
  if (!is.numeric(response) || length(response) != ncol(Y) || !all(is.finite(response)))
    stop("response must be a numeric vector of length ncol(Y) without missing values")
  y <- as.numeric(response)
  if (!is.null(rank) && (length(rank) != 1L || !isTRUE(rank >= 2) || rank != round(rank)))
    stop("rank must be an integer, at least 2, or NULL")
  given <- !is.null(background)
  if (given) {
    if (!is.numeric(background) || !length(background) %in% c(1L, nrow(Y)) ||
        any(background < 0, na.rm = TRUE))
      stop("background must be NULL, a non-negative number, or a non-negative vector of length nrow(Y)")
    background <- rep_len(as.numeric(background), nrow(Y))
  }
  .rng <- .nmfkc.rng.save(seed)
  on.exit(.nmfkc.rng.restore(.rng), add = TRUE)
  reseed <- function() if (!is.null(seed)) set.seed(seed)
  warned <- character(0)
  warn <- function(msg) {
    warned <<- c(warned, msg)
    msg <- paste0("nmf.sir(): ", msg)
    if (verbose) message(msg)
    warning(msg, call. = FALSE)
  }

  P0 <- nrow(Y); N <- ncol(Y); Q <- rank; H <- nslice
  Y.names <- rownames(Y)
  ok0 <- apply(Y, 1, stats::sd) > 0            # constant variables are left out
  Y <- Y[ok0, , drop = FALSE]; P <- nrow(Y)
  if (P < 2L) stop("fewer than two variables vary")

  ## ---- Step 1: slices, slice means, selection of variables ----------------
  br <- unique(stats::quantile(y, seq(0, 1, length.out = H + 1)))
  if (length(br) < 2) stop("the response does not vary")
  slice <- cut(y, br, include.lowest = TRUE, labels = FALSE)
  slice <- match(slice, sort(unique(slice))); H <- max(slice)
  if (H < 3 || N <= H) stop("too few slices or individuals")
  prob <- tabulate(slice, H) / N               # slice proportions
  M  <- sapply(1:H, function(h) rowMeans(Y[, slice == h, drop = FALSE]))
  y.slice <- tapply(y, slice, mean)
  Y.bar <- as.vector(M %*% prob)
  s2   <- rowSums((Y - M[, slice])^2) / (N - H)   # within-slice variances
  tau0 <- rowSums(sweep((M - Y.bar)^2, 2, prob * N, "*")) / s2
  keep <- stats::p.adjust(stats::pchisq(tau0, H - 1, lower.tail = FALSE), "BH") < 0.05
  if (!any(keep)) stop("no variable has slice means that vary with y")
  ## residuals about the slice means and the linear trends within slices
  E <- Y - M[, slice]
  for (h in 1:H) {
    i  <- which(slice == h); yc <- y[i] - mean(y[i])
    if (sum(yc^2) > 0)
      E[, i] <- E[, i] - (E[, i] %*% yc / sum(yc^2)) %*% t(yc)
  }
  ## retain unselected variables whose residuals are related to those kept
  aux  <- rep(FALSE, P)
  n.retained <- integer(0)
  repeat {
    u  <- which(!(keep | aux)); if (!length(u)) break
    qe <- qr(t(E[keep | aux, , drop = FALSE])); k <- qe$rank
    nu <- N - 2 * H - k; if (nu < 10) break
    Qs <- qr.Q(qe)[, seq_len(k), drop = FALSE]
    R2 <- sapply(u, function(j) sum(crossprod(Qs, E[j, ])^2) / sum(E[j, ]^2))
    R2[!is.finite(R2)] <- 0
    R2 <- pmin(R2, 1)                          # rounding: above 1 the p-value would be 1
    pv <- stats::pf((R2 / k) / ((1 - R2) / nu), k, nu, lower.tail = FALSE)
    ad <- u[stats::p.adjust(pv, "BH") < 0.05]; if (!length(ad)) break
    aux[ad] <- TRUE; n.retained <- c(n.retained, length(ad))
  }
  use <- keep | aux
  Y <- Y[use, , drop = FALSE]; M <- M[use, , drop = FALSE]
  E <- E[use, , drop = FALSE]; P <- nrow(Y)
  sel <- keep[use]                             # selected (TRUE) or retained (FALSE)
  if (sum(sel) < max(Q, 2)) stop("fewer selected variables than components")

  ## ---- Step 2: background --------------------------------------------------
  bg <- sapply(seq_len(P), function(j) {       # row 1: background, row 2: number of slices
    i <- order(M[j, ]); v <- M[j, i]; w <- prob[i] * N; l <- 3
    while (l < H) {
      k <- seq_len(l + 1); m <- sum(w[k] * v[k]) / sum(w[k])
      if (sum(w[k] * (v[k] - m)^2) > s2[use][j] * stats::qchisq(0.95, l)) break
      l <- l + 1
    }
    k <- seq_len(l); c(sum(w[k] * v[k]) / sum(w[k]), l)
  })
  g   <- bg[1, ]; n.bg <- bg[2, ]
  if (given) {
    g <- background[which(ok0)[use]]
    if (!all(is.finite(g))) stop("background is missing for variables that are used")
  }
  bgV <- function(g) (pmax(M - g, 0) %*% diag(sqrt(prob)))[sel, , drop = FALSE]
  A   <- NULL; df.E <- H                       # df.E: degrees of freedom used by the residuals
  if (type == "kernel") {
    Sp <- qr(cbind(1, splines::ns(y, df = 6))); df.E <- Sp$rank
    Fy <- t(qr.fitted(Sp, t(Y))); E <- Y - Fy
  }
  V   <- bgV(g)
  nz  <- colSums(V) > 0                        # slices with a signal
  V   <- V[, nz, drop = FALSE]
  if (ncol(V) < max(Q, 2)) stop("fewer slices with a signal than components")

  ## ---- Step 3a: number of components ---------------------------------------
  sW <- svd(Y[sel, , drop = FALSE] - M[sel, slice, drop = FALSE], nv = 0)
  Aw <- sW$u %*% diag(sW$d / sqrt(N - H), nrow = length(sW$d))
  reseed()
  Zn <- replicate(999, Aw %*% matrix(stats::rnorm(ncol(Aw) * H), ncol(Aw)) / sqrt(N),
                  simplify = FALSE)
  tcQ <- function(V, qs = Inf) {               # row 1: tail sum of squares, row 2: 95% point of noise
    z <- colSums(V) > 0; s <- svd(V[, z, drop = FALSE])
    q1 <- seq_len(length(s$d) - 1); if (is.finite(qs)) q1 <- q1[q1 == qs]
    vapply(q1, function(q) {
      U <- s$u[, 1:q, drop = FALSE]; R <- s$v[, 1:q, drop = FALSE]
      c(sum(s$d[-(1:q)]^2), sort(sapply(Zn, function(Z) {
        Z <- Z[, z, drop = FALSE]
        Z <- Z - U %*% crossprod(U, Z); sum((Z - (Z %*% R) %*% t(R))^2)
      }))[950])
    }, numeric(2))
  }
  tc3   <- tcQ(bgV(if (given) g else apply(M, 1, function(v) mean(sort(v)[1:3]))))
  rank.tail <- tc3[1, ]; rank.threshold <- tc3[2, ]
  rank.selected <- which(rank.tail <= rank.threshold)[1]
  if (is.null(Q)) {
    if (is.na(rank.selected)) stop("the rule does not select a rank; give rank")
    Q <- max(2, rank.selected)
  }
  if (Q > min(dim(V))) stop("rank exceeds the number of rows or columns of the slice means")
  ## dimension of the mean: singular values of the centred slice means above the noise
  KH <- sweep(M, 1, as.vector(M %*% prob), "-") %*% diag(sqrt(prob))
  KH[!sel, ] <- 0
  svH <- svd(KH)
  Ew <- Y[sel, , drop = FALSE] - M[sel, slice, drop = FALSE]
  aw <- svd(Ew, nu = 0, nv = 0)$d / sqrt(N - H)
  reseed()
  zH <- replicate(999, svd(matrix(stats::rnorm(length(aw) * (H - 1)), length(aw)) * aw,
                           nu = 0, nv = 0)$d[1])
  dH.threshold <- sort(zH)[950] / sqrt(N)
  dH <- sum(svH$d > dH.threshold)
  ## structural null directions (constraints such as a constant total)
  sx <- apply(Y, 1, stats::sd); N0 <- matrix(0, P, 0); q0 <- NA
  if (ncol(unique(Y, MARGIN = 2)) > P) {
    ux <- svd((Y - rowMeans(Y)) / sx, nv = 0)
    N0 <- ux$u[, ux$d < 1e-12 * ux$d[1], drop = FALSE] / sx; q0 <- ncol(N0)
    if (q0 > 0) warn("the variables satisfy a linear constraint: do not read single coefficients of the directions")
  } else warn("too few distinct individuals to examine linear constraints of the variables")
  ## background by linear programming (used only if the check below asks for it)
  Y.bar.s  <- drop(M %*% prob)[sel]; gl <- bg[1, sel]
  sel1 <- which(sel); rho.lp <- NA_real_; g.lp <- NULL
  seg  <- sqrt(sapply(sel1, function(j)
    s2[use][j] / sum((prob * N)[order(M[j, ])[seq_len(n.bg[j])]])))
  above <- mean((g[sel] - gl) / seg > 2)
  Ul <- svH$u[sel, seq_len(Q), drop = FALSE] / seg
  lp <- if (!given) .nmf.sir.lp(Ul, (Y.bar.s - gl) / seg)
  if (!is.null(lp)) rho.lp <- lp$rho
  if (!is.null(lp$w)) g.lp <- Y.bar.s - drop(Ul %*% lp$w) * seg
  bg.able <- !given && dH >= Q && isTRUE(q0 == 0)
  bg.type <- !is.null(g.lp) && bg.able
  bg.lp   <- FALSE

  ## ---- Step 3b: factorization ----------------------------------------------
  repeat {
    notes <- character(0)                      # warnings about the fit that is returned
    ssQ  <- function(f) sum((V - f$X %*% f$B)^2)
    fits <- .nmfkc.parlapply(seq_len(nstart), function(s) tryCatch(
      nmfkc(Y = V, A = A, rank = Q, X.init = "runif", seed = s,
            epsilon = if (is.null(A)) 1e-10 else 1e-8, maxit = 1e5,
            verbose = FALSE), error = function(err) NULL), cores = cores)
    fits <- fits[vapply(fits, inherits, NA, "nmfkc")]
    if (!length(fits)) stop("all starts of the factorization failed")
    Fs   <- vapply(fits, ssQ, 0)
    near <- Fs - min(Fs) <= 1e-6 * sum(V^2)
    fit  <- fits[[which.min(Fs)]]
    dfW  <- function(A1, B1) {                 # largest half-L1 distance of matched columns
      d <- sapply(1:Q, function(l) colSums(abs(A1 - B1[, l])) / 2)
      m <- apply(d, 1, which.min); if (anyDuplicated(m)) 1 else max(d[cbind(1:Q, m)])
    }
    tvs  <- max(vapply(fits[near], function(f) dfW(fit$X, f$X), 0))
    nini <- c(try = nstart, fail = nstart - length(fits), near = sum(near),
              conv = sum(vapply(fits, function(f) isTRUE(f$converged), NA)))
    if (sum(near) < 2) notes <- c(notes, "only one start reached the smallest residual sum of squares; increase nstart")
    tcV  <- if (is.null(A)) tcQ(bgV(g), Q) else c(NA, NA)
    TQ   <- c(tcV, NA)[1]; cQ <- c(tcV, NA, NA)[2]
    X  <- matrix(0, P, Q)
    X[sel, ] <- fit$X
    C0 <- fit$B
    Ct <- if (is.null(A)) sweep(C0, 2, sqrt(prob[nz]), "/") else C0 * sqrt(N)
    resQ <- ssQ(fit); gapQ <- resQ - TQ
    rank.judge <- if (is.na(cQ)) NA else if (resQ <= cQ) "enough" else
      if (TQ > cQ) "more components" else "undecided"
    ## mixing diagnostic
    idr <- idv <- idp <- NA; wdW <- rep(NA_real_, Q)
    if (any(colSums(fit$X) <= 0 | rowSums(C0) <= 0)) {
      notes <- c(notes, "a component is not used: the mixing diagnostic is not computed; reconsider the rank")
    } else {
      idr <- nmfkc.ident(fit)
      idv <- idr$algebraic$verdict
      idp <- idr$algebraic$pairs
      wdW <- colSums(idr$algebraic$X.upper - idr$algebraic$X.lower) / 2
      if (max(wdW) > 0.1) notes <- c(notes, "the components are not determined: read the contrasts of response values and the space, not single components")
    }
    C  <- matrix(0, Q, H)                      # amounts in all slices (zero where omitted)
    if (is.null(A)) C[, nz] <- Ct else
      C[] <- sapply(1:H, function(h) rowMeans(Ct[, slice == h, drop = FALSE]))
    if (!is.null(A)) break
    ## background check
    zbg <- sapply(which(sel), function(j) {
      S <- order(M[j, ])[seq_len(n.bg[j])]; w <- prob[S] * N
      sum(w * (X[j, ] %*% C[, S])) / sqrt(sum(w) * s2[use][j])
    })
    sbg <- mean(zbg > 2)
    if (isFALSE(bg.lp) && sbg >= 0.2 && bg.type) {
      g[sel] <- g.lp; bg.lp <- TRUE
      V <- bgV(g); nz <- colSums(V) > 0; V <- V[, nz, drop = FALSE]
      if (ncol(V) < max(Q, 2)) stop("fewer slices with a signal than components")
      next
    }
    if (is.null(lp) && isFALSE(bg.lp) && sbg >= 0.2 && bg.able) {
      bg.lp <- NA
      warn("the background should be determined by linear programming, but the program was not solved")
    }
    if (type == "slice") break
    ## kernel: with the background fixed, repeat the factorization on the individuals
    yk <- matrix(seq(min(y), max(y), length.out = 30), 1); y1 <- matrix(y, 1)
    bk <- suppressMessages(nmfkc.kernel.beta.cv(pmax(Y[sel, , drop = FALSE], 0),
            rank = Q + 1, U = yk, V = y1, plot = FALSE,
            beta = nmfkc.kernel.beta.nearest.med(yk)$beta_candidates))$beta
    V  <- (pmax(Fy - g, 0) / sqrt(N))[sel, , drop = FALSE]; nz <- rep(TRUE, N)
    A  <- nmfkc.kernel.gram(V, y1, yk, beta = bk)
  }
  for (m in notes) warn(m)
  if (above >= 0.15) warn("the background is above the smallest slice means for many variables: what lies below it is cut off")
  if (sbg >= 0.15 && !given) warn("background check: the components do not vanish in the background slices for many variables")

  ## ---- Step 4: inverse error covariance -------------------------------------
  sdt <- sqrt(rowSums(E^2) / (N - df.E))
  if (any(!is.finite(sdt) | sdt <= 0)) stop("a residual standard deviation is zero or not finite")
  Es  <- E / sdt
  ev  <- svd(Es / sqrt(N - df.E))
  lam <- ev$d^2; kr <- sum(lam > 1e-10 * lam[1])
  mmax <- min(8, kr - 1); reseed()
  stab <- if (mmax == 0) numeric(0) else rowMeans(matrix(replicate(100, {
    Eb <- Es[, sample(N, replace = TRUE)]
    ub <- if (P > N) svd(Eb)$u else eigen(tcrossprod(Eb), symmetric = TRUE)$vectors
    sapply(1:mmax, function(m) min(svd(crossprod(ev$u[, 1:m, drop = FALSE],
                                                  ub[, 1:m, drop = FALSE]))$d)^2)
  }), nrow = mmax))
  gapr <- log(lam[seq_len(mmax)] / lam[seq_len(mmax) + 1]) * sqrt(N) / 2
  r <- 0
  for (m in seq_len(mmax)) if (stab[m] >= 0.9) r <- m else if (gapr[m] > 2) break
  r0 <- which(c(stab, 0) < 0.9)[1] - 1
  sig2 <- mean(lam[(r + 1):kr])
  Gam  <- ev$u[, seq_len(r), drop = FALSE]
  L <- (diag(P) - Gam %*% diag(1 - sig2 / lam[seq_len(r)], nrow = r) %*% t(Gam)) / sig2
  L <- L / outer(sdt, sdt)
  ## comparison with a shrinkage estimate (three folds)
  lamS <- c(.001, .003, .01, .03, .1, .2, .4, .7, 1)
  reseed(); fold <- sample(rep_len(1:3, N))
  qp <- utils::combn(Q, 2)
  XH <- cbind(X, X[, qp[1, ]] - X[, qp[2, ]])
  okH <- colSums(abs(crossprod(N0, XH))) <= 1e-8 * colSums(crossprod(abs(N0), abs(XH)))
  cvd <- rowMeans(sapply(1:3, function(k) {
    tr <- fold != k; d0 <- sqrt(rowMeans(Es[, tr]^2)); s0 <- sdt * d0
    U0 <- if (ncol(N0) == 0) diag(P) else
      qr.Q(qr(N0 * s0), complete = TRUE)[, -seq_len(ncol(N0)), drop = FALSE]
    Ec <- crossprod(U0, Es / d0)
    er <- eigen(tcrossprod(Ec[, tr]) / sum(tr), symmetric = TRUE)
    l  <- pmax(er$values, 0); kk <- max(r + 1, sum(l > 1e-10 * l[1]))
    Yo <- crossprod(er$vectors, Ec[, !tr])
    wk <- crossprod(er$vectors, crossprod(U0, XH / s0))
    wk[, colSums(wk^2) < 1e-12 * colSums((XH / s0)^2)] <- NA
    D  <- cbind(c(l[seq_len(r)], rep(mean(l[(r + 1):kk]), length(l) - r)),
                sapply(lamS, function(a) (1 - a) * l + a))
    c(colSums(rowMeans(Yo^2) / D + log(D)) + 2 * sum(log(d0)),
      apply(D, 2, function(d) colSums(wk^2 / d) /
              sqrt(rowMeans(crossprod(wk / d, Yo)^2))))
  }))
  nll <- cvd[seq_len(length(lamS) + 1)]; js <- which.min(nll[-1])
  uJ  <- matrix(cvd[-seq_along(nll)], ncol(XH))
  cov.lambda <- lamS[js]
  dLL   <- nll[1] - nll[js + 1]                # positive: the shrinkage estimate fits held-out residuals better
  dJa   <- 2 * log(uJ[, js + 1] / uJ[, 1])     # positive: it measures the components more efficiently
  dJ    <- dJa[seq_len(Q)]
  dJc   <- data.frame(k = qp[1, ], l = qp[2, ], dJ = ifelse(okH, dJa, NA)[-seq_len(Q)])
  L.shr <- solve((1 - cov.lambda) * tcrossprod(Es) / (N - df.E) + cov.lambda * diag(P)) / outer(sdt, sdt)
  ## the two estimates coincide for cov.rank = 0 and cov.lambda = 1: no choice by rounding
  shr  <- dLL > 1e-10 * abs(nll[1]) && (!isTRUE(q0 == 0) || isTRUE(mean(dJ) > 1e-10))
  if (shr) L <- L.shr

  ## ---- Step 5: directions and scores ----------------------------------------
  Y.mean <- rowMeans(Y)
  D  <- L %*% X
  Ts <- crossprod(Y - Y.mean, D)
  score.cov <- crossprod(crossprod(E, D)) / (N - df.E)   # error covariance of the scores

  ## ---- space of the directions ----------------------------------------------
  ed <- eigen((L + t(L)) / 2, symmetric = TRUE)
  Lh <- ed$vectors %*% (sqrt(pmax(ed$values, 0)) * t(ed$vectors))
  sG <- svd(Lh %*% X)
  G  <- sG$u[, sG$d > 1e-8 * sG$d[1], drop = FALSE]
  Qg <- ncol(G)
  Ga <- crossprod(G, Lh)
  Gs <- Ga; Gs[, !sel] <- 0
  Za <- Ga %*% Y; Zm <- Gs %*% Y
  nh <- tabulate(slice, H)
  covmat <- function(ix) {
    Mi <- matrix(sapply(ix, function(i) rowMeans(Zm[, i, drop = FALSE])), Qg)
    Ki <- (Mi - as.vector(Mi %*% prob)) %*% diag(sqrt(prob))
    Um <- svd(Ki)$u[, seq_len(dH), drop = FALSE]
    Sh <- lapply(ix, function(i) {
      yc <- y[i] - mean(y[i]); e <- Za[, i, drop = FALSE]; e <- e - rowMeans(e)
      if (sum(yc^2) > 0) e <- e - (e %*% yc / sum(yc^2)) %*% t(yc)
      tcrossprod(e) / (length(i) - 2) })
    Sb <- Reduce(`+`, Map(`*`, Sh, prob))
    Z  <- do.call(cbind, Map(function(S, w) sqrt(w) * (S - Sb), Sh, prob))
    Z - Um %*% crossprod(Um, Z)
  }
  smax2 <- function(A1) svd(A1, nu = 0, nv = 0)$d[1]^2
  pH <- NA_real_
  if (dH < Qg && min(nh) >= Qg + 3) {
    i0 <- split(seq_len(N), factor(slice, 1:H)); Z0 <- covmat(i0); s0 <- smax2(Z0)
    reseed()
    T1 <- replicate(999, smax2(covmat(lapply(i0, sample, replace = TRUE)) - Z0))
    pH <- (1 + sum(T1 >= s0)) / 1000
  }
  pS <- NA_real_
  if (dH < Q && H > Q) {
    Tw <- crossprod(Y - M[, slice], D)
    Km <- crossprod(D, (M - drop(M %*% prob)) %*% diag(sqrt(prob)))
    Rw <- tryCatch(chol(crossprod(Tw) / (N - H)), error = function(err) NULL)
    if (!is.null(Rw)) {
      lQ <- svd(backsolve(Rw, Km, transpose = TRUE))$d[Q]^2
      pS <- stats::pchisq(N * lQ, H - Q, lower.tail = FALSE)
    }
  }
  fullQ <- dH >= Q || isTRUE(pS < 0.001)
  useX <- (fullQ && sbg < 0.15) || isTRUE(pH < 0.05)
  AE   <- if (useX) X else svH$u[, seq_len(if (fullQ) Q else dH), drop = FALSE]
  SE   <- L %*% AE
  TE   <- crossprod(Y - Y.mean, SE)
  chkH <- if (dH > Q) "dH > rank: possibly too few components" else
    if (dH < Q - 1) "dH < rank - 1: too many components, weak signal or no identification" else
    if (dH < Q && is.na(pH) && !fullQ) "dH = rank - 1 and no test: the space is undecided" else "consistent"
  if (chkH != "consistent") warn(chkH)

  ## ---- variation span of the amounts: rho, tau, exchanges --------------------
  sD   <- sqrt(colSums(X^2))
  svC  <- svd(((C - drop(C %*% prob)) %*% diag(sqrt(prob))) * sD)
  rho  <- svC$d[Q] / svC$d[1]
  tau  <- svC$u[, Q] * sD; tau <- tau * sign(sum(tau)); tau <- tau / mean(tau)
  exch <- if (all(tau > 0)) sapply(seq_len(ncol(qp)), function(i)
    D[, qp[1, i]] / tau[qp[1, i]] - D[, qp[2, i]] / tau[qp[2, i]]) else NULL

  ## ---- put the variables back in their original places -----------------------
  idx <- which(ok0)[use]
  full  <- function(A1) { B1 <- matrix(0, P0, ncol(A1)); B1[idx, ] <- A1
                          rownames(B1) <- Y.names; B1 }
  L.full <- matrix(0, P0, P0); L.full[idx, idx] <- L
  dimnames(L.full) <- list(Y.names, Y.names)
  g.full <- rep(NA_real_, P0); g.full[idx] <- g; names(g.full) <- Y.names
  m.full <- rep(NA_real_, P0); m.full[idx] <- Y.mean; names(m.full) <- Y.names
  s.full <- rep(NA_real_, P0); s.full[idx] <- sdt; names(s.full) <- Y.names
  flag <- function(v) { z <- rep(FALSE, P0); z[which(ok0)] <- v; names(z) <- Y.names; z }
  cn <- paste0("Basis", seq_len(Q))
  Xf <- full(X); colnames(Xf) <- cn
  Df <- full(D); colnames(Df) <- cn
  colnames(Ts) <- cn; rownames(C) <- cn; dimnames(score.cov) <- list(cn, cn)
  colnames(C) <- round(as.vector(y.slice), 3)
  res <- list(
    call = cl, type = type, dims = c(P = P0, N = N, Q = Q, H = H),
    rank = Q, rank.selected = rank.selected,
    X = Xf, C = C, background = g.full,
    background.type = if (given) "given" else if (isTRUE(bg.lp)) "lp" else "slices",
    L = L.full,
    direction = Df, score = Ts, score.cov = score.cov,
    Y.mean = m.full, error.sd = s.full, response = y,
    rho = rho, tau = tau,
    exchange = if (is.null(exch)) NULL else full(exch), exchange.pairs = qp,
    slice = slice, slice.prob = prob, response.slice = as.vector(y.slice),
    Y.selected = flag(keep), Y.retained = flag(aux),
    space = full(SE), space.score = TE, space.rank = ncol(SE),
    cov.type = if (shr) "shrinkage" else "eigen", cov.rank = r, cov.lambda = cov.lambda,
    r.squared.uncentered = 1 - resQ / sum(V^2),
    nmfkc = fit,
    diagnostics = list(
      rank.tail = rank.tail, rank.threshold = rank.threshold, rank.judge = rank.judge,
      objfunc = resQ, objfunc.gap = gapQ, nstart = nini, X.distance = tvs,
      ident.verdict = idv, ident.pairs = idp, ident.width = wdW,
      background.check = sbg, background.above = above,
      background.lp = bg.lp, background.rho = rho.lp,
      background.nslice = n.bg, n.retained = n.retained,
      dH = dH, dH.threshold = dH.threshold, dH.check = chkH,
      p.score = pS, p.cov = pH, space.X = useX,
      n.constraint = q0,
      constraint = if (ncol(N0) > 0) full(qr.Q(qr(N0))) else NULL,
      cov.stability = stab, cov.gap = gapr, cov.rank0 = r0,
      dLL = dLL, dJ = dJ, dJ.exchange = dJc, warnings = warned))
  class(res) <- "nmf.sir"
  res
}


#' Change of the mean between two response values and its direction
#'
#' @description
#' For a fit of \code{\link{nmf.sir}}, the amounts of the components are
#' interpolated linearly between the mean responses of the slices.  For two
#' response values \eqn{y_1} and \eqn{y_2} the function returns the change of
#' the amounts \eqn{h = c(y_2) - c(y_1)}, the change of the mean \eqn{X h},
#' and the direction \eqn{L X h} that detects it.
#'
#' @param object A fit of \code{\link{nmf.sir}}.
#' @param response1,response2 Response values \eqn{y_1}, \eqn{y_2}; vectors of the same length give several
#'   contrasts.  Values outside the range of the mean responses of the slices
#'   give \code{NA}.
#' @param Y Optional matrix of predictors (\eqn{P \times N}) for which scores
#'   are computed.
#' @return A list of class \code{"nmf.sir.contrast"}; the columns of the matrices
#'   are the contrasts.
#'   \describe{
#'     \item{\code{amount}, \code{change}, \code{direction}}{\eqn{h} (\eqn{Q}
#'       rows), \eqn{X h} and \eqn{L X h} (\eqn{P} rows).}
#'     \item{\code{score}}{Scores of the individuals in \code{Y}, centred at the
#'       means of the fit (only if \code{Y} is given).}
#'     \item{\code{response1}, \code{response2}}{The response values.}
#'     \item{\code{fit.score}, \code{response}}{Scores and responses of the
#'       individuals of the fit.}
#'     \item{\code{fit.score.sd}}{Error standard deviation of the score, estimated
#'       from the residuals of the fit.}
#'     \item{\code{coefficient}}{The direction in a form that can be compared
#'       between variables: scaled to unit error variance of the score and
#'       multiplied by the error standard deviations of the variables.  If the
#'       variables satisfy linear constraints, the part that does not change the
#'       scores is removed before; for a constant total this centres the direction
#'       to mean zero.}
#'     \item{\code{magnitude}}{Half the sum of the absolute changes; for
#'       compositions, the part of the total that is exchanged.}
#'     \item{\code{separation}}{Fitted difference of the mean scores at
#'       \eqn{y_2} and \eqn{y_1} in units of \code{fit.score.sd}.  It rests on the
#'       data of the fit and on one error covariance for all responses; new
#'       individuals can be separated less well.}
#'   }
#' @section Lifecycle:
#' This function is \strong{experimental}.  The interface may change in
#' future versions; details are to be described in an upcoming paper.
#' @seealso \code{\link{nmf.sir}}, where an example is given;
#'   \code{\link{summary.nmf.sir.contrast}}, \code{\link{plot.nmf.sir.contrast}}
#' @export
nmf.sir.contrast <- function(object, response1, response2, Y = NULL) {
  if (!inherits(object, "nmf.sir")) stop("object must be of class 'nmf.sir'")
  if (length(response1) != length(response2))
    stop("response1 and response2 must have the same length")
  Q <- object$rank
  amt <- function(t) matrix(sapply(seq_len(Q), function(k)
    stats::approx(object$response.slice, object$C[k, ], t)$y), ncol = Q)
  h <- t(amt(response2) - amt(response1))                    # Q x number of contrasts
  rownames(h) <- rownames(object$C)
  change <- object$X %*% h
  direction <- object$L %*% change
  out <- list(amount = h, change = change, direction = direction)
  if (!is.null(Y)) {
    Y <- as.matrix(Y)
    if (nrow(Y) != nrow(object$X)) stop("Y must have the variables of the fit in its rows")
    m <- object$Y.mean; m[is.na(m)] <- 0
    out$score <- crossprod(Y - m, direction)
  }
  out$response1 <- response1; out$response2 <- response2
  out$magnitude <- colSums(abs(change)) / 2
  if (!is.null(object$score.cov)) {            # absent in fits saved before these fields existed
    out$fit.score <- object$score %*% h
    out$response  <- object$response
    out$fit.score.sd  <- sqrt(colSums(h * (object$score.cov %*% h)))
    out$separation <- colSums(change * direction) / out$fit.score.sd
    b <- direction; K <- object$diagnostics$constraint
    if (!is.null(K)) b <- b - K %*% crossprod(K, b)
    sdv <- object$error.sd; sdv[is.na(sdv)] <- 0
    out$coefficient <- sweep(b * sdv, 2, out$fit.score.sd, "/")
  }
  class(out) <- "nmf.sir.contrast"
  out
}

## Background by linear programming.  U: basis of the space of the slice means,
## d: mean minus lower background, both in standard errors of the background;
## a background is  mean - U w  (in these units) for some w.
##   (1) rho = min t over w, t >= 0 with  U w + t >= d
##   (2) if rho <= 1: the largest background, max -sum(U w) with  -U w <= 1 - d
## Returns list(rho, w), w = NULL if rho > 1, or NULL if a problem is not solved.
##
## boot::simplex() stops with an error on most of these problems as they stand,
## in its search for a first feasible point (boot 1.3-30), so they are written
## such that the origin is feasible and that search is not needed:
##   (1) t = t0 - s with t0 = max(d, 0):  max s with  -U w + s <= t0 - d, s <= t0
##   (2) w = w0 + v with w0 from (1)
.nmf.sir.lp <- function(U, d) {
  if (!all(is.finite(U)) || !all(is.finite(d))) return(NULL)
  Q <- ncol(U); i <- seq_len(Q)
  solve1 <- function(a, A, b) {
    r <- tryCatch(suppressWarnings(
      boot::simplex(a = a, A1 = A, b1 = pmax(b, 0), maxi = TRUE,
                    n.iter = 50 * (length(a) + length(b)))), error = function(err) NULL)
    if (is.null(r) || r$solved != 1) NULL else unname(r$soln)
  }
  t0 <- max(d, 0); w <- rep(0, Q); rho <- 0
  if (t0 > 0) {
    z <- solve1(c(rep(0, 2 * Q), 1), rbind(cbind(-U, U, 1), c(rep(0, 2 * Q), 1)),
                c(t0 - d, t0))
    if (is.null(z)) return(NULL)
    rho <- t0 - z[2 * Q + 1]; w <- z[i] - z[Q + i]
  }
  if (rho > 1) return(list(rho = rho, w = NULL))
  z <- solve1(c(-colSums(U), colSums(U)), cbind(-U, U), 1 - d + drop(U %*% w))
  if (is.null(z)) NULL else list(rho = rho, w = w + z[i] - z[Q + i])
}


#' @title Print method for nmf.sir objects
#' @param x A fit of \code{\link{nmf.sir}}.
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @export
print.nmf.sir <- function(x, ...) {
  d <- x$dims
  cat("nmf.sir: P =", d[["P"]], " N =", d[["N"]], " rank =", d[["Q"]],
      " slices =", d[["H"]], " type =", x$type, "\n")
  cat("  variables selected:", sum(x$Y.selected), " retained for the covariance:",
      sum(x$Y.retained), "  background:", x$background.type, "\n")
  cat("  r.squared of the corrected slice means:", format(x$r.squared.uncentered, digits = 3),
      "  rank selected by the rule:", x$rank.selected, "\n")
  cat("  inverse covariance:", x$cov.type, " (leading eigenvectors", x$cov.rank,
      ", lambda", x$cov.lambda, ")\n")
  cat("  rho =", format(x$rho, digits = 3), "  tau =", format(round(x$tau, 2)), "\n")
  cat("  mixing diagnostic:", format(x$diagnostics$ident.verdict), "\n")
  invisible(x)
}


## ---- summary and plot -------------------------------------------------------

## names of the variables, or their numbers
.nmf.sir.names <- function(x) {
  M <- if (inherits(x, "nmf.sir")) x$X else x$change
  if (is.null(rownames(M))) paste0("Y", seq_len(nrow(M))) else rownames(M)
}

## defaults of a graphics call, replaced by what the caller gives
.nmf.sir.args <- function(default, extra) c(default[setdiff(names(default), names(extra))], extra)

## the same number of decimals for all values, `digits` significant ones for the largest
.nmf.sir.round <- function(v, digits) {
  m <- max(abs(v)); if (m == 0) v else round(v, max(0, digits - 1 - floor(log10(m))))
}

.nmf.sir.col <- function(Q) rep_len(c("#D55E00", "#0072B2", "#009E73", "#E69F00",
                                      "#CC79A7", "#56B4E9", "gray30"), Q)

#' @title Summary of a fit of nmf.sir
#' @description
#' Collects what is needed to read a fit of \code{\link{nmf.sir}}: the variables
#' that make up each component, the amounts in the slices, whether single
#' components can be read, and the diagnostics with the values from which they
#' give a warning.
#' @param object A fit of \code{\link{nmf.sir}}.
#' @param top Number of variables listed for each component.
#' @param x An object of class \code{"summary.nmf.sir"}.
#' @param digits Number of significant digits.
#' @param ... Not used.
#' @return An object of class \code{"summary.nmf.sir"}, a list with the entries of
#'   the fit that are printed and
#'   \describe{
#'     \item{\code{components}}{Data frame with one row for each component:
#'       \code{Basis}, \code{peak.response} (mean response of the slice in which
#'       its amount is largest), \code{peak.amount}, and \code{variables} (the
#'       variables with the largest shares, in per cent).}
#'     \item{\code{amounts}}{\eqn{C}, with the mean responses of the slices as
#'       column names.}
#'     \item{\code{constant.total}}{\code{TRUE} if \code{rho < 0.2}.}
#'   }
#'   The names of the components are the row names of \code{object$C}; change
#'   them there to use other names here and in \code{\link{plot.nmf.sir}}.
#' @seealso \code{\link{nmf.sir}}, \code{\link{plot.nmf.sir}}
#' @export
summary.nmf.sir <- function(object, top = 5, ...) {
  X <- object$X; C <- object$C; nm <- rownames(C); v <- .nmf.sir.names(object)
  k <- apply(C, 1, which.max)
  shares <- apply(X, 2, function(w) {
    i <- utils::head(order(-w), top); i <- i[w[i] >= 0.005]
    paste0(v[i], " ", sprintf("%.0f", 100 * w[i]), collapse = ", ")
  })
  colnames(C) <- format(object$response.slice, digits = 3, trim = TRUE)
  out <- object[c("call", "dims", "type", "rank", "rank.selected", "background.type",
                  "cov.type", "cov.rank", "cov.lambda", "rho", "tau",
                  "r.squared.uncentered", "diagnostics")]
  out$n.variables <- c(selected = sum(object$Y.selected), retained = sum(object$Y.retained),
                       unused = sum(!object$Y.selected & !object$Y.retained))
  out$objfunc <- object$diagnostics$objfunc
  out$components <- data.frame(Basis = nm, peak.response = object$response.slice[k],
                               peak.amount = C[cbind(seq_along(k), k)],
                               variables = unname(shares), stringsAsFactors = FALSE)
  out$amounts <- C
  out$constant.total <- object$rho < 0.2
  class(out) <- "summary.nmf.sir"
  out
}

#' @rdname summary.nmf.sir
#' @export
print.summary.nmf.sir <- function(x, digits = 3, ...) {
  d <- x$dims; g <- x$diagnostics; f <- function(v) format(v, digits = digits)
  line <- function(label, ...) cat(sprintf("  %-24s ", label), ..., "\n", sep = "")
  cat("\nCall:\n", paste(deparse(x$call), collapse = "\n"), "\n\n", sep = "")
  cat(sprintf("Dimensions: %d variables, %d individuals, %d slices of the response\n",
              as.integer(d[["P"]]), as.integer(d[["N"]]), as.integer(d[["H"]])))
  cat("Rank (Q):   ", x$rank, " (the rule selects ",
      if (is.na(x$rank.selected)) "none" else x$rank.selected, ")\n", sep = "")
  cat(sprintf("Variables:  %d selected, %d retained for the error covariance, %d not used\n",
              x$n.variables[[1]], x$n.variables[[2]], x$n.variables[[3]]))
  cat("Background: ", switch(x$background.type, slices = "mean of the smallest slice means",
                             lp = "linear programming", given = "given"), "\n", sep = "")
  cat("Covariance: ", if (x$cov.type == "shrinkage") paste("shrinkage, lambda =", x$cov.lambda) else
      if (x$cov.rank == 0) "diagonal" else paste(x$cov.rank, "leading eigenvectors kept"), "\n", sep = "")
  cat(sprintf("Starts:     %d of %d reached the smallest objective, %d converged\n",
              as.integer(g$nstart[["near"]]), as.integer(g$nstart[["try"]]),
              as.integer(g$nstart[["conv"]])))
  if (x$type == "kernel") cat("Type:       kernel covariates of the response\n")
  .print.fit.statistics(list(objfunc = x$objfunc, r.squared = NA,   # NA: no partial matching
                             r.squared.uncentered = x$r.squared.uncentered), digits = digits)

  cat("\nComponents (shares of the variables, %):\n")
  co <- x$components
  for (k in seq_len(nrow(co)))
    cat(strwrap(paste0(co$Basis[k], ", largest at response ", f(co$peak.response[k]), ": ",
                       co$variables[k]), indent = 2, exdent = 6), sep = "\n")
  cat("\nAmounts in the slices (columns: mean response):\n")
  print(.nmf.sir.round(x$amounts, digits))

  cat("\nWhat can be read:\n")
  line("rho:", f(x$rho), if (x$constant.total)
    "  (< 0.2: the total of the amounts is nearly constant)" else "  (>= 0.2)")
  line("tau:", paste(format(round(x$tau, 2)), collapse = " "))
  closed <- isTRUE(g$n.constraint > 0)
  if (closed) line("linear constraints:", g$n.constraint, "  (read only differences of coefficients)")
  cat(if (x$constant.total || closed)
    "  Read contrasts of two responses (nmf.sir.contrast) or exchanges,\n  not single columns of direction.\n" else
    "  Single columns of direction can be read, if the diagnostics permit it.\n")

  cat("\nDiagnostics:\n")
  w <- suppressWarnings(max(g$ident.width))
  line("mixing of components:", if (is.finite(w)) f(w) else "not computed", "  (warning above 0.1)")
  line("background check:", f(g$background.check),
       if (x$background.type == "given") "  (background given)" else "  (warning from 0.15)")
  line("background too high:", f(g$background.above), "  (warning from 0.15)")
  line("dimension of the mean:", g$dH, "  (", g$dH.check, ")")
  if (!is.na(g$rank.judge)) line("residual and noise:", g$rank.judge)
  if (length(g$warnings)) {
    cat("\nWarnings of the fit:\n")
    for (m in unique(g$warnings)) cat(strwrap(m, initial = "  - ", prefix = "    "), sep = "\n")
  }
  cat("\n")
  invisible(x)
}

#' @title Plot a fit of nmf.sir
#' @description
#' \describe{
#'   \item{\code{type = "C"}}{The amounts of the components in the slices against
#'     the response.}
#'   \item{\code{type = "X"}}{The components: shares of the variables, one panel
#'     for each component.}
#'   \item{\code{type = "exchange"}}{Scores of the individuals on the directions
#'     of the exchanges against the response, one panel for each pair; the title
#'     names the component that decreases and the one that increases.}
#'   \item{\code{type = "score"}}{The same for the single components.  If
#'     \code{rho} is below 0.2 or the variables satisfy a linear constraint, these
#'     scores have no meaning of their own and a warning is given; see
#'     \code{\link{nmf.sir}}.}
#' }
#' Scores are centred and in units of their error standard deviation; the curve
#' is a \code{\link[stats]{lowess}} fit.
#' @param x A fit of \code{\link{nmf.sir}}.
#' @param type What is drawn, named after the entry of the fit.
#' @param top For \code{type = "X"}: number of variables that are drawn, those
#'   with the largest shares in any component.
#' @param ... Graphical parameters such as \code{xlab}, \code{ylab}, \code{col},
#'   \code{pch}, \code{main}.  For \code{"C"} and \code{"X"}, \code{col} has one
#'   colour for each component.
#' @return \code{x}, invisibly.
#' @details
#' The names of the components are the row names of \code{x$C}; change them there
#' to use other names.
#' @seealso \code{\link{nmf.sir}}, \code{\link{summary.nmf.sir}},
#'   \code{\link{plot.nmf.sir.contrast}}
#' @export
plot.nmf.sir <- function(x, type = c("C", "X", "exchange", "score"), top = 20, ...) {
  type <- match.arg(type); extra <- list(...); Q <- x$rank; nm <- rownames(x$C)
  col <- if (is.null(extra[["col"]])) .nmf.sir.col(Q) else rep_len(extra[["col"]], Q)
  if (type == "C") {
    pch <- rep_len(if (is.null(extra[["pch"]])) c(15, 16, 17, 18, 3, 4, 8) else extra[["pch"]], Q)
    lty <- rep_len(if (is.null(extra[["lty"]])) 1:6 else extra[["lty"]], Q)
    lwd <- if (is.null(extra[["lwd"]])) 1.5 else extra[["lwd"]]
    extra[c("col", "pch", "lty", "lwd")] <- NULL
    w <- nchar(nm) + 6                         # legend in one row, two columns or one
    nc <- if (sum(w) <= 55) Q else if (2 * max(w) <= 55) 2 else 1
    do.call(graphics::matplot, c(list(x = x$response.slice, y = t(x$C)), .nmf.sir.args(
      list(type = "b", pch = pch, lty = lty, lwd = lwd, col = col, xlab = "response",
           ylab = "amount", ylim = c(0, max(x$C) * (1.05 + 0.08 * ceiling(Q / nc)))), extra)))
    graphics::legend("top", nm, col = col, pch = pch, lty = lty, lwd = lwd, ncol = nc, bty = "n")
    return(invisible(x))
  }
  if (type == "X") {
    W <- x$X; rownames(W) <- .nmf.sir.names(x); m <- apply(W, 1, max)
    i <- utils::head(order(-m), top); i <- i[m[i] > 0]
    W <- W[i, , drop = FALSE]
    W <- W[order(max.col(W, "first"), -apply(W, 1, max)), , drop = FALSE]
    extra[["col"]] <- NULL
    .nmf.sir.bars(W, as.list(col), .nmf.sir.args(list(main = nm, xlab = "share"), extra))
    return(invisible(x))
  }
  if (is.null(x$score.cov)) stop("the fit was saved by an older version; refit it with nmf.sir()")
  if (type == "exchange") {
    if (is.null(x$exchange)) stop("the fit has no exchanges: a weight in tau is not positive")
    pr <- x$exchange.pairs
    h <- apply(pr, 2, function(k) replace(numeric(Q), k, c(1, -1) / x$tau[k]))
    main <- paste(nm[pr[2, ]], "->", nm[pr[1, ]])
  } else {
    if (x$rho < 0.2 || isTRUE(x$diagnostics$n.constraint > 0))
      warning("scores of single components have no meaning of their own here (see ?nmf.sir): use type = \"exchange\" or nmf.sir.contrast()")
    h <- diag(Q); main <- nm
  }
  z <- sweep(x$score %*% h, 2, sqrt(colSums(h * (x$score.cov %*% h))), "/")
  .nmf.sir.scatter(x$response, z, .nmf.sir.args(list(main = main), extra))
  invisible(x)
}

## panels: sets the layout and returns the former values.  They are read before the
## change, and cex is restored last, because setting mfrow changes cex.
.nmf.sir.panels <- function(mfrow, mar, ...) {
  op <- graphics::par(c("mfrow", "mar", "oma", "cex"))
  graphics::par(mfrow = mfrow, mar = mar); graphics::par(...)
  op
}

## scores (columns of z) against the response with a lowess curve; `lines` is called after each panel
.nmf.sir.scatter <- function(y, z, extra, lines = NULL) {
  n <- ncol(z)
  if (n > 1) {
    op <- .nmf.sir.panels(rev(grDevices::n2mfrow(n)), c(4, 4, 2, 1))
    on.exit(graphics::par(op))
  }
  main <- rep_len(extra[["main"]], n); extra[["main"]] <- NULL
  a <- .nmf.sir.args(list(pch = 16, cex = 0.5, col = "gray50", xlab = "response",
                          ylab = "score (error s.d.)"), extra)
  for (j in seq_len(n)) {
    do.call(graphics::plot.default, c(list(x = y, y = z[, j], main = main[j]), a))
    graphics::lines(stats::lowess(y, z[, j], f = min(2 / 3, max(0.2, 20 / length(y))), iter = 0),
                    col = "red", lwd = 2)
    if (!is.null(lines)) lines(j)
  }
}

## horizontal bars, one panel for each column of W, rows from the top; the names are written once
.nmf.sir.bars <- function(W, col, extra) {
  n <- ncol(W); W <- W[rev(seq_len(nrow(W))), , drop = FALSE]
  main <- rep_len(extra[["main"]], n); xlab <- rep_len(extra[["xlab"]], n)
  cn <- c(extra[["cex.names"]], extra[["cex"]], 0.8)[1]
  extra[c("main", "xlab", "cex.names", "cex")] <- NULL
  op <- .nmf.sir.panels(c(1, n), c(4, 1, 2, 1), cex = 0.85,
                        oma = c(0, min(20, 1.5 + 0.4 * cn * max(nchar(rownames(W), "width"))), 0, 0))
  on.exit(graphics::par(op))
  for (j in seq_len(n)) {
    at <- do.call(graphics::barplot, c(list(height = W[, j], horiz = TRUE, names.arg = rep("", nrow(W)),
      main = main[j], xlab = xlab[j], col = rev(rep_len(col[[j]], nrow(W)))),
      .nmf.sir.args(list(border = NA, xlim = range(pretty(c(0, W[, j])))), extra)))
    graphics::abline(v = 0)
    if (j == 1) graphics::axis(2, at, rownames(W), las = 1, tick = FALSE, line = -0.8,
                               cex.axis = cn, xpd = NA)
  }
}

## variables to show for a contrast: the largest changes or coefficients, in the order of the change
.nmf.sir.show <- function(change, coefficient, top) {
  r <- function(v) if (max(abs(v)) > 0) abs(v) / max(abs(v)) else abs(v)
  m <- pmax(r(change), r(coefficient))
  i <- utils::head(order(-m), top); i <- i[m[i] > 0]
  i[order(-change[i], -coefficient[i])]
}

#' @title Print and summary methods for contrasts of nmf.sir
#' @description
#' \code{print} gives the change of the amounts and the size of the change;
#' \code{summary} adds the variables with the largest changes or coefficients.
#' @param x,object An object returned by \code{\link{nmf.sir.contrast}}, or for
#'   \code{print} its summary.
#' @param top Number of variables that are listed for each contrast.
#' @param digits Number of significant digits.
#' @param ... Not used.
#' @return \code{summary} returns an object of class
#'   \code{"summary.nmf.sir.contrast"}: \code{contrasts}, a data frame with one
#'   row for each contrast (\code{response1}, \code{response2},
#'   \code{magnitude}, \code{separation}), \code{amount}, and \code{variables},
#'   a list with one data frame for each contrast (\code{Variable},
#'   \code{change}, \code{coefficient}; see \code{\link{nmf.sir.contrast}}).
#'   \code{print} returns \code{x}, invisibly.
#' @seealso \code{\link{nmf.sir.contrast}}, \code{\link{plot.nmf.sir.contrast}}
#' @export
summary.nmf.sir.contrast <- function(object, top = 20, ...) {
  if (is.null(object$coefficient)) stop("the fit was saved by an older version; refit it with nmf.sir()")
  v <- .nmf.sir.names(object); n <- ncol(object$change)
  tab <- lapply(seq_len(n), function(j) {
    a <- object$change[, j]; b <- object$coefficient[, j]
    if (anyNA(a) || anyNA(b)) return(NULL)
    i <- .nmf.sir.show(a, b, top)
    data.frame(Variable = v[i], change = unname(a[i]), coefficient = unname(b[i]),
               stringsAsFactors = FALSE)
  })
  structure(list(contrasts = data.frame(response1 = object$response1, response2 = object$response2,
                                        magnitude = object$magnitude, separation = object$separation),
                 amount = object$amount, variables = tab, n.variables = length(v)),
            class = "summary.nmf.sir.contrast")
}

#' @rdname summary.nmf.sir.contrast
#' @export
print.nmf.sir.contrast <- function(x, digits = 3, ...) {
  f <- function(v) format(v, digits = digits)
  cat("Change of the mean between two values of the response\n")
  for (j in seq_along(x$response1)) {
    cat("\n  response ", f(x$response1[j]), " -> ", f(x$response2[j]), sep = "")
    if (anyNA(x$amount[, j])) { cat(": outside the range of the slices\n"); next }
    cat("\n    magnitude: ", f(x$magnitude[j]), "  (half the sum of the absolute changes)\n", sep = "")
    if (!is.null(x$separation))
      cat("    separation of the scores: ", f(x$separation[j]), " error s.d.  (fitted)\n", sep = "")
    cat(strwrap(paste0("amounts: ", paste(rownames(x$amount), sprintf("%+g", .nmf.sir.round(x$amount[, j], digits) + 0),
                                          collapse = ", ")), indent = 4, exdent = 6), sep = "\n")
  }
  invisible(x)
}

#' @rdname summary.nmf.sir.contrast
#' @export
print.summary.nmf.sir.contrast <- function(x, digits = 3, ...) {
  y <- c(as.list(x$contrasts), list(amount = x$amount))
  print.nmf.sir.contrast(y, digits = digits)
  for (j in seq_along(x$variables)) {
    t <- x$variables[[j]]; if (is.null(t)) next
    cat("\n  Variables, response ", format(x$contrasts$response1[j], digits = digits), " -> ",
        format(x$contrasts$response2[j], digits = digits), " (", nrow(t), " of ", x$n.variables,
        " with the largest changes or coefficients):\n", sep = "")
    t$change <- .nmf.sir.round(t$change, digits); t$coefficient <- round(t$coefficient, 2)
    print(t, row.names = FALSE)
  }
  cat("\n  coefficient: weight in the score (unit error variance) x error s.d. of the variable\n")
  invisible(x)
}

#' @title Plot a contrast of nmf.sir
#' @description
#' \describe{
#'   \item{\code{type = "change"}}{Left: the change of the mean of the variables.
#'     Right: the coefficients of the direction that detects it, in the scale
#'     described under \code{coefficient} in \code{\link{nmf.sir.contrast}}.  The
#'     two differ: a variable with a large change but large errors has a small
#'     coefficient.}
#'   \item{\code{type = "score"}}{Scores of the individuals of the fit on this
#'     direction against the response, centred and in units of the error standard
#'     deviation, with a \code{\link[stats]{lowess}} curve; the vertical lines are
#'     the two values of the response.}
#' }
#' @param x An object returned by \code{\link{nmf.sir.contrast}}.
#' @param type What is drawn.
#' @param which Number of the contrast, if \code{x} has several.
#' @param top For \code{type = "change"}: number of variables that are drawn,
#'   those with the largest changes or coefficients.
#' @param ... Graphical parameters such as \code{xlab} (two values for
#'   \code{type = "change"}), \code{main}, \code{col} (for \code{"change"}: the
#'   colours of increases and decreases).
#' @return \code{x}, invisibly.
#' @seealso \code{\link{nmf.sir.contrast}}, \code{\link{summary.nmf.sir.contrast}}
#' @export
plot.nmf.sir.contrast <- function(x, type = c("change", "score"), which = 1, top = 20, ...) {
  type <- match.arg(type); extra <- list(...)
  if (is.null(x$coefficient)) stop("the fit was saved by an older version; refit it with nmf.sir()")
  if (length(which) != 1L || !which %in% seq_along(x$response1)) stop("which must be the number of a contrast")
  if (anyNA(x$amount[, which])) stop("a response value of this contrast is outside the range of the slices")
  y <- c(x$response1[which], x$response2[which])
  title <- paste(format(y[1], digits = 4), "->", format(y[2], digits = 4))
  if (type == "change") {
    a <- x$change[, which]; b <- x$coefficient[, which]
    i <- .nmf.sir.show(a, b, top); W <- cbind(a, b)[i, , drop = FALSE]
    rownames(W) <- .nmf.sir.names(x)[i]
    col <- rep_len(if (is.null(extra[["col"]])) c("#E69F00", "#56B4E9") else extra[["col"]], 2); extra[["col"]] <- NULL
    .nmf.sir.bars(W, lapply(1:2, function(j) ifelse(W[, j] > 0, col[1], col[2])),
      .nmf.sir.args(list(main = paste0(c("change, ", "direction, "), title),
                         xlab = c("change of the mean", "coefficient x error s.d.")), extra))
  } else {
    .nmf.sir.scatter(x$response, x$fit.score[, which, drop = FALSE] / x$fit.score.sd[which],
                     .nmf.sir.args(list(main = paste("response", title)), extra),
                     lines = function(j) graphics::abline(v = y, lty = 2, col = c("#56B4E9", "#E69F00")))
  }
  invisible(x)
}
