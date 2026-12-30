# =====================================================
# nmfkc.net.R — Network analysis for symmetric NMF
# =====================================================


############################################################
## nmfkc.net.inference
############################################################

#' Statistical Inference for Symmetric NMF Parameters
#'
#' @description
#' Performs statistical inference on the parameter matrix \eqn{C} of a
#' symmetric NMF model (\eqn{Y \approx XCX^\top}).
#'
#' This is a wrapper around \code{\link{nmfkc.inference}} that automatically
#' sets the covariate matrix to \eqn{A = X^\top}, which is the defining
#' property of symmetric NMF.  A fit with node covariates (\code{A} of
#' \code{\link{nmfkc.net}}) has its own inference, described below.
#'
#' @param object A fitted model returned by \code{nmfkc()} with
#'   \code{Y.symmetric = "bi"} or \code{"tri"}, or the newer
#'   \code{\link{nmfkc.net}} with \code{type = "bi"} or \code{"tri"}.
#' @param Y The original symmetric matrix (P x P).
#' @param wild.bootstrap Logical; if TRUE (default), perform wild bootstrap
#'   inference for the C matrix.
#' @param ... Additional arguments passed to \code{nmfkc.inference()}
#'   (e.g., \code{wild.B}, \code{wild.seed}, \code{C.p.side}).  For a fit with
#'   node covariates: \code{se}, \code{adjust}, \code{nsim}, \code{seed} and
#'   \code{Y.weights} (see Fits with node covariates).
#'
#' @section Fits with node covariates:
#' For \eqn{Y \approx A^\top X C X^\top A} the links \eqn{C_{qr}}
#' (\eqn{q < r}) are tested against 0 (one-sided) with \eqn{X} \strong{taken as
#' known}.  Given \eqn{X} the model is linear in \eqn{C}, and the test uses its
#' least-squares estimate without the sign constraint, over the distinct
#' observed pairs; it equals the fitted \eqn{C} when no entry of \eqn{C} is at
#' zero.  There is no bootstrap; \code{wild.bootstrap} is not used.
#'
#' \strong{When the p-values can be used.}  \eqn{X} is usually estimated from
#' the same \code{Y}, which the test ignores.
#' \itemize{
#'   \item \emph{Categories}: with a one-hot \code{A} and a hard \eqn{X} (one
#'     basis per category; a matrix \code{X.init} with one positive entry per
#'     row), a link that is absent (no ties at all) is estimated as exactly
#'     0 when the partition is the true one, and is never declared present: its
#'     row has \code{NA}, as for any link whose pairs are fitted without error.  If a category truly belongs to several bases, a hard
#'     \eqn{X} gives false links, and \code{overlap} does not show it.
#'   \item \emph{Overlapping memberships} (kernels, several attributes per
#'     node, an \eqn{X} that is not hard): the p-values are descriptive only,
#'     and a warning says so.  In simulations with a Gaussian kernel an absent
#'     link was declared present at the 5 percent level in 25 to 38 percent of
#'     the replicates, against 4 to 6 percent with the true \eqn{X}.
#' }
#' The standard errors do not include the estimation of \eqn{X} and are not meant
#' for confidence intervals.  The size of a link is better read from
#' \code{C.importance} (see \code{\link{nmfkc.net}}).
#'
#' \strong{Options} (through \code{...}):
#' \itemize{
#'   \item \code{se}: \code{"dyadic"} (default) allows for correlation between
#'     pairs that share a node; \code{"dyadic2"} counts the own term of each pair
#'     twice and is conservative; \code{"hc"} takes the pairs as independent and
#'     rejects too often when they are not.
#'   \item \code{adjust}: \code{"maxT"} (default; single step, from the joint
#'     normal limit, with \code{nsim} = 1e5 draws and \code{seed} = 123),
#'     \code{"holm"}, \code{"bonferroni"} or \code{"none"}, for the
#'     links that have a p-value.
#'   \item \code{Y.weights}: as in the fit.  Give it when the fit had pairs of
#'     weight 0; pairs that are \code{NA} in \code{Y}, and the diagonal under
#'     \code{diag.exclude}, are left out by themselves.
#' }
#'
#' @return The object augmented with inference fields
#'   (same as \code{nmfkc.inference}), with class
#'   \code{c("nmfkc.net.inference", "nmfkc.inference", "nmf.inference", "nmfkc", "nmf")}.
#'
#'   For a fit with node covariates, \code{coefficients} has one row per link
#'   (\code{Basis.row}, \code{Basis.col}, \code{Estimate}, \code{SE},
#'   \code{z_value}, \code{p_value} and \code{p_adj}, adjusted for the number
#'   of links tested), and the further fields are \code{C.ls} and \code{C.se}
#'   (\eqn{Q \times Q}, diagonal included), \code{sigma2.used},
#'   \code{se.type}, \code{p.adjust}, \code{n.pairs}, and \code{overlap}, the
#'   mean over the nodes of one minus the largest share in \code{Z.prob}.
#'
#' @seealso \code{\link{nmfkc.inference}}, \code{\link{nmfkc.net.DOT}},
#'   \code{\link{summary.nmfkc.net.inference}}
#'
#' @examples
#' \donttest{
#' library(nmfkc)
#' Y <- matrix(c(0,1,1,0,0,0,
#'               1,0,1,0,0,0,
#'               1,1,0,1,0,0,
#'               0,0,1,0,1,1,
#'               0,0,0,1,0,1,
#'               0,0,0,1,1,0), 6, 6)
#' res <- nmfkc.net(Y, rank = 2, type = "tri", nstart = 20)
#' res_inf <- nmfkc.net.inference(res, Y)
#' summary(res_inf)
#'
#' ## node covariates: 4 classes of 10 nodes; classes 1-2 and 3-4 form a basis
#' class <- rep(1:4, each = 10)
#' A <- 1 * outer(1:4, class, "==")
#' rownames(A) <- paste0("class", 1:4)
#' set.seed(1)
#' m <- outer(class, class, function(a, b) ifelse((a > 2) == (b > 2), 3, 1))
#' Y <- matrix(rpois(1600, m), 40); Y[lower.tri(Y)] <- t(Y)[lower.tri(Y)]
#' fit <- nmfkc.net(Y, rank = 2, A = A, diag.exclude = TRUE, nstart = 5)
#' hard <- 1 * outer(fit$X.cluster, 1:2, "==")     # one basis per class
#' fit <- nmfkc.net(Y, rank = 2, A = A, diag.exclude = TRUE, X.init = hard,
#'                  epsilon = 1e-8)
#' summary(nmfkc.net.inference(fit, Y))
#' }
#'
#' @section Lifecycle:
#' This function is \strong{experimental}. The interface may change in
#' future versions; details are to be described in an upcoming paper.
#'
#' @export
nmfkc.net.inference <- function(object, Y, wild.bootstrap = TRUE, ...) {
  if (!inherits(object, "nmfkc"))
    stop("object must be of class 'nmfkc'.")
  if (is.null(object$X))
    stop("object must contain X matrix.")
  if (inherits(object, "nmfkc.net.cov"))
    return(.nmfkc.net.cov.inference(object, Y, list(...)))

  ## Key: A = t(X) for symmetric NMF (Y = X C X')
  A <- t(object$X)
  result <- nmfkc.inference(object, Y, A = A, wild.bootstrap = wild.bootstrap, ...)

  ## Relabel coefficients for symmetric context: Covariate -> Basis.col
  if (!is.null(result$coefficients)) {
    cf <- result$coefficients
    names(cf)[names(cf) == "Basis"]     <- "Basis.row"
    names(cf)[names(cf) == "Covariate"] <- "Basis.col"

    ## Keep only strict upper triangle (off-diagonal) since C is symmetric
    ## Diagonal (within-group) is always large and trivially significant;
    ## only between-group interactions are meaningful to test.
    Q <- ncol(object$X)
    rlabs <- if (!is.null(rownames(object$C))) rownames(object$C)
             else paste0("Basis", 1:Q)
    clabs <- if (!is.null(colnames(object$C))) colnames(object$C)
             else paste0("Basis", 1:Q)
    row_idx <- match(cf$Basis.row, rlabs)
    col_idx <- match(cf$Basis.col, clabs)
    keep <- !is.na(row_idx) & !is.na(col_idx) & (row_idx < col_idx)
    cf <- cf[keep, , drop = FALSE]
    ## Unify Basis.col labels to match Basis.row naming
    cf$Basis.col <- rlabs[col_idx[keep]]
    rownames(cf) <- NULL
    result$coefficients <- cf
  }

  ## nmfkc.inference() judges identification for Y ~ X C A with A fixed, i.e.
  ## (X T, T^-1 C).  Here A = X', so the family is (X T, T^-1 C T^-T), which that
  ## diagnostic does not cover: drop it rather than report a verdict on the
  ## wrong family.
  result$identified.approx <- NULL
  result$identification    <- NULL

  class(result) <- c("nmfkc.net.inference", "nmfkc.net",
                      "nmfkc.inference", "nmf.inference", "nmfkc", "nmf")
  result
}


############################################################
## summary / print for nmfkc.net.inference
############################################################

#' @title Summary method for nmfkc.net.inference objects
#' @description
#' Produces a summary of a symmetric NMF model with inference results,
#' including the coefficients table for \eqn{C}.
#'
#' @param object An object of class \code{"nmfkc.net.inference"}.
#' @param ... Additional arguments passed to \code{summary.nmfkc}.
#' @return An object of class \code{"summary.nmfkc.net.inference"}.
#' @seealso \code{\link{nmfkc.net.inference}}
#' @export
summary.nmfkc.net.inference <- function(object, ...) {
  if (inherits(object, "nmfkc.net.cov")) {
    ans <- summary.nmfkc.net(object)
    ans[c("sigma2.used", "coefficients", "C.p.side", "se.type", "p.adjust",
          "overlap", "n.pairs")] <-
      object[c("sigma2.used", "coefficients", "C.p.side", "se.type", "p.adjust",
               "overlap", "n.pairs")]
    class(ans) <- c("summary.nmfkc.net.inference", "summary.nmfkc.net")
    return(ans)
  }
  ans <- summary.nmfkc(object, ...)
  ans$sigma2.used  <- object$sigma2.used
  ans$coefficients <- object$coefficients
  ans$C.p.side     <- object$C.p.side
  ans$C            <- object$C
  ## nmfkc.net() records the variant in $type.  Legacy objects came from
  ## nmfkc(Y.symmetric = "bi"/"tri"), where it survives only in the call --
  ## and `Y.symmetric` was removed from nmfkc() in 0.9.x, so nothing produces
  ## it any more.  Carry $type first and keep the call lookup as the fallback,
  ## or the printer has nothing to report and says "unknown".
  ans$type         <- object$type
  ans$Y.symmetric  <- tryCatch(eval(object$call$Y.symmetric),
                               error = function(e) NULL)
  class(ans) <- "summary.nmfkc.net.inference"
  ans
}


#' @title Print method for summary.nmfkc.net.inference objects
#' @description
#' Prints a formatted summary of a symmetric NMF model with inference results.
#' The coefficients table uses \code{Basis.row} and \code{Basis.col} labels
#' reflecting the symmetric structure \eqn{C_{qr}}.
#'
#' @param x An object of class \code{"summary.nmfkc.net.inference"}.
#' @param digits Minimum number of significant digits.
#' @param max.coef Largest number of coefficient rows to print (default 20).
#'   The table has one row per basis pair, so it grows as \eqn{Q^2}; beyond the
#'   cap the significant rows are preferred and the omission is reported.
#' @param by Character; grouping order of the coefficients table. Because the
#'   symmetric model sets \eqn{A = X^\top}, the column factor \code{Basis.col}
#'   plays the covariate role: \code{"covariate"} (default) lists all
#'   \code{Basis.row} within each \code{Basis.col} (1-1, 2-1, ...), while
#'   \code{"basis"} lists all \code{Basis.col} within each \code{Basis.row}
#'   (1-1, 1-2, ...).
#' @param ... Additional arguments (currently unused).
#' @return Called for its side effect (printing). Returns \code{x} invisibly.
#' @seealso \code{\link{summary.nmfkc.net.inference}}
#' @export
print.summary.nmfkc.net.inference <- function(x,
    digits = max(3L, getOption("digits") - 3L),
    max.coef = 20, by = c("covariate", "basis"), ...) {
  by <- match.arg(by)

  if (isTRUE(x$covariates)) {
    print.summary.nmfkc.net(x, digits = digits)
    .print.nmfkc.net.cov.inference(x, digits, max.coef, by)
    return(invisible(x))
  }

  # Print base summary
  print.summary.nmfkc(x, digits = digits, ...)

  # Model type: $type for nmfkc.net objects, the old call argument for legacy ones
  sym_type <- if (!is.null(x$type)) x$type
              else if (!is.null(x$Y.symmetric)) x$Y.symmetric
              else "unknown"
  cat(sprintf("Symmetric NMF type: %s\n", sym_type))

  # Inference section
  cat("Inference (conditional on X):\n")
  cat("  sigma^2:  ", format(x$sigma2.used, digits = digits), "\n")

  # C matrix
  if (!is.null(x$C)) {
    Q <- nrow(x$C)
    cat(sprintf("  C matrix:  %d x %d", Q, Q))
    if (sym_type == "tri") {
      sym_check <- max(abs(x$C - t(x$C)))
      cat(sprintf(" (max asymmetry: %.1e)", sym_check))
    }
    cat("\n")
  }

  # Coefficients table
  if (!is.null(x$coefficients) && is.data.frame(x$coefficients)) {
    cf <- x$coefficients
    cf <- cf[.coef.order.by(cf, by), , drop = FALSE]   # grouping order (by)
    ## Q x Q rows here, so the same cap the nmfkc printer applies.
    .n.all <- nrow(cf)
    .sh <- .coef.show.idx(cf, max.coef)
    cf <- cf[.sh$idx, , drop = FALSE]
    if (.sh$truncated || nrow(cf) < .n.all)
      cat(sprintf("\n(showing %d of %d coefficients; use x$coefficients for all)\n",
                  nrow(cf), .n.all))

    p_side <- if (!is.null(x$C.p.side)) x$C.p.side else "one.sided"
    p_header <- if (p_side == "one.sided") "Pr(>z)" else "Pr(>|z|)"

    sig_stars <- function(p) {
      ifelse(!is.finite(p), " ",
        ifelse(p < 0.001, "***",
          ifelse(p < 0.01, "**",
            ifelse(p < 0.05, "*",
              ifelse(p < 0.1, ".", " ")))))
    }
    format_pval <- function(p) {
      ifelse(!is.finite(p), "      NA",
        ifelse(p < 2.2e-16, "  <2e-16",
          formatC(p, format = "g", digits = 4, width = 8)))
    }

    n_total <- nrow(cf)
    n_sig <- sum(cf$p_value < 0.05, na.rm = TRUE)
    cat(sprintf("\nC coefficients: %d total, %d significant\n",
                n_total, n_sig))

    rnames <- paste0(cf$Basis.row, ":", cf$Basis.col)

    est <- formatC(cf$Estimate, format = "f", digits = 3, width = 9)
    se  <- formatC(cf$SE, format = "f", digits = 3, width = 10)
    bse <- formatC(cf$BSE, format = "f", digits = 3, width = 6)
    zv  <- formatC(cf$z_value, format = "f", digits = 2, width = 7)
    pv_str <- format_pval(cf$p_value)
    stars <- sig_stars(cf$p_value)

    max_lw <- max(nchar(rnames))
    hdr <- sprintf("%s %s %s %s %s %s",
                   formatC("Estimate", width = 9),
                   formatC("Std. Error", width = 10),
                   formatC("(Boot)", width = 6),
                   formatC("z value", width = 7),
                   formatC(p_header, width = 8), "")
    cat(sprintf("%s %s\n", formatC("Row:Col", width = max_lw), hdr))
    for (i in seq_len(n_total)) {
      cat(sprintf("%s %s %s %s %s %s %s\n",
                  formatC(rnames[i], width = max_lw),
                  est[i], se[i], bse[i], zv[i], pv_str[i], stars[i]))
    }
    cat("---\n")
    cat("Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1\n")
  }

  cat("\n")
  invisible(x)
}


############################################################
## nmfkc.net.DOT
############################################################

#' Generate a Graphviz DOT Diagram for a Symmetric NMF Network
#'
#' @description
#' Creates a Graphviz DOT script that visualizes the two-layer structure
#' of a symmetric NMF model (\eqn{Y \approx X C X^\top}).
#'
#' The resulting diagram displays:
#' \itemize{
#'   \item outer nodes: the original network nodes (rows/columns of Y),
#'   \item inner nodes: the latent basis/group nodes (columns of X),
#'   \item directed edges from basis to node: membership weights from X,
#'   \item undirected edges between basis nodes: inter-group interactions
#'         from C matrix (for tri-symmetric models only).
#' }
#'
#' @param result A list returned by \code{nmfkc()} with
#'   \code{Y.symmetric = "bi"} or \code{"tri"}, or the newer
#'   \code{\link{nmfkc.net}} with \code{type = "bi"} or \code{"tri"}.
#'   If inference results are present (from \code{\link{nmfkc.net.inference}}),
#'   C edges are decorated with significance stars.  For a fit with node
#'   covariates see Fits with node covariates.
#' @param threshold Minimum coefficient value to display an edge.  It is read
#'   on the membership scale for X edges (\code{X.prob}, rows summing to one)
#'   and on \eqn{C} for the basis-to-basis edges, and it does two jobs at once,
#'   switching over at \eqn{1/Q}:
#'   \itemize{
#'     \item \strong{At or below \eqn{1/Q}} it only thins edges.  No node can
#'       be hidden, because a row of \code{X.prob} sums to one and so has a
#'       maximum of at least \eqn{1/Q}; every node genuinely keeps an edge.
#'     \item \strong{Above \eqn{1/Q}} it may also start hiding nodes (when
#'       \code{hide.isolated = TRUE}).  Not immediately: nodes go only once the
#'       threshold passes the smallest row maximum of \code{X.prob}, which is
#'       data-dependent and can be well above \eqn{1/Q}.  Inspect
#'       \code{apply(fit$X.prob, 1, max)} to see where that is.
#'   }
#'   The default \code{0.01} therefore draws every node --- guaranteed for any
#'   \eqn{Q \le 100}, since only then is \eqn{0.01 \le 1/Q} --- and most edges.
#'   For a readable community graph, 0.2--0.4 usually thins the edges enough
#'   while keeping all nodes.
#' @param sig.level Significance level for filtering C edges (if inference
#'   results are present). Set to \code{NULL} to show all edges above threshold.
#' @param weight_scale Base scaling factor for edge widths.
#' @param weight_scale_xy Scaling factor for X edges (basis -> node).
#' @param weight_scale_xx Scaling factor for C edges (basis <-> basis).
#' @param rankdir Graphviz rank direction (\code{"TB"} or \code{"LR"}).
#' @param fill Logical; whether nodes are filled with color.
#' @param hide.isolated Logical; if TRUE, omit outer nodes with no X edge
#'   above \code{threshold}.  The test is on the membership scale
#'   (\code{X.prob}), the same quantity the X edges are drawn from, so it does
#'   not shift with \code{type} or \code{X.restriction}.  See \code{threshold}
#'   for when this actually removes anything --- at the default it never does
#'   for any \eqn{Q \le 100}, which is correct rather than a limitation.
#' @param Y.label Character vector of labels for outer nodes.
#' @param X.label Character vector of labels for basis nodes.
#' @param Y.title Cluster title for outer nodes.
#' @param X.title Cluster title for basis nodes.
#' @param show.theta Logical or NULL. Whether to draw C edges
#'   between basis nodes. NULL = auto-detect (TRUE for tri, FALSE for bi).
#' @param signed Logical. If \code{TRUE}, \eqn{C} is treated as a signed
#'   matrix: positive entries rendered as solid edges and negative as
#'   dashed, with edge visibility threshold on \eqn{|C|}.  Default is
#'   \code{inherits(result, "nmfkc.net.signed")} so that results from
#'   \code{\link{nmfkc.net}} are auto-detected.
#' @param cluster.box Style of cluster box: \code{"none"}, \code{"normal"},
#'   \code{"faint"}, \code{"invisible"}.
#' @param layout Graphviz layout engine, in recommended order:
#'   \code{"neato"} (default; spring model, clearest for small/medium community
#'   graphs), \code{"fdp"} (force-directed, scales to larger graphs),
#'   \code{"twopi"} (radial), \code{"circo"} (circular), \code{"dot"}
#'   (hierarchical).  For community networks, \code{"neato"} or \code{"fdp"} with
#'   a raised \code{threshold} (e.g.\ 0.2--0.3) separate the groups best.
#' @param X.color Color palette for basis nodes (length Q).
#' @param Y.cluster Coloring mode for outer nodes: \code{"soft"} (weighted mix)
#'   or \code{"hard"} (most probable basis color).
#' @param ... Display option \code{edge.fontsize}: font size of the edge
#'   labels (default 8).  For a fit with node covariates also \code{view},
#'   \code{link.max}, \code{link.min}, \code{A.label}, \code{A.title},
#'   \code{node.pos} and \code{pos.scale} (see Fits with node covariates).
#'   Other names are ignored with a warning.
#'
#' @section Fits with node covariates:
#' For \eqn{Y \approx A^\top X C X^\top A} the links between the bases are drawn
#' by their importance (\code{C.importance} of \code{\link{nmfkc.net}}): the
#' width and the label give the loss of \eqn{R^2}, in percentage points, when the
#' link is deleted, and the label of a basis gives that of the link within it.
#' At most \code{link.max} (10) links are drawn, none below \code{link.min}
#' (0.2) times the largest or below 0.005 percentage points; \code{threshold}
#' applies to the memberships only.  With inference results, links whose adjusted
#' p-value is \code{sig.level} or more are left out and the stars are those of
#' the adjusted p-values.
#' \itemize{
#'   \item \code{view}: \code{"node"} (default; bases and nodes, by
#'     \code{Z.prob}), \code{"covariate"} (covariates and bases, by
#'     \code{X.prob}), \code{"full"} (all three) or \code{"bundle"} (the bases
#'     and their links only).
#'   \item \code{A.label}, \code{A.title}: labels of the covariates, title of
#'     their cluster box.  A covariate from which less than 1 percent of the
#'     membership of its nodes comes (\code{X.contrib}) is drawn dashed and
#'     without edges.
#'   \item \code{node.pos}: an \eqn{N \times 2} matrix of positions (e.g. on a
#'     map) at which the nodes are fixed, drawn as dots with the labels outside;
#'     a basis is put at the mean position of its nodes.  \code{pos.scale} is the
#'     number of inches per unit; by default the longer side is 8 inches.
#' }
#'
#' @return A character string of class \code{c("nmfkc.net.DOT", "nmfkc.DOT")}
#'   representing a valid Graphviz DOT script.
#'   Use \code{plot()} to render (requires DiagrammeR).
#'
#' @seealso \code{\link{nmfkc.net.inference}}, \code{\link{nmfkc.DOT}},
#'   \code{\link{plot.nmfkc.DOT}}
#'
#' @examples
#' \donttest{
#' library(nmfkc)
#' Y <- matrix(c(0,1,1,0,0,0,
#'               1,0,1,0,0,0,
#'               1,1,0,1,0,0,
#'               0,0,1,0,1,1,
#'               0,0,0,1,0,1,
#'               0,0,0,1,1,0), 6, 6)
#' res <- nmfkc.net(Y, rank = 2, type = "tri", nstart = 20)
#' dot <- nmfkc.net.DOT(res)
#' plot(dot)
#'
#' ## node covariates: which classes form a basis, and how the bases are linked
#' class <- rep(1:4, each = 5)
#' A <- 1 * outer(1:4, class, "==")
#' rownames(A) <- paste0("class", 1:4)
#' set.seed(1)
#' Y <- outer(class, class, function(a, b) ifelse((a > 2) == (b > 2), 3, 1))
#' Y <- Y + matrix(runif(400), 20, 20); Y <- (Y + t(Y)) / 2
#' fit <- nmfkc.net(Y, rank = 2, A = A, diag.exclude = TRUE)
#' plot(nmfkc.net.DOT(fit, view = "covariate", threshold = 0.1))
#' }
#'
#' @section Lifecycle:
#' This function is \strong{experimental}. The interface may change in
#' future versions; details are to be described in an upcoming paper.
#'
#' @export
nmfkc.net.DOT <- function(
    result,
    threshold       = 0.01,
    sig.level       = 0.1,
    weight_scale    = 5,
    weight_scale_xy = 1,
    weight_scale_xx = weight_scale,
    rankdir         = "TB",
    fill            = TRUE,
    hide.isolated   = TRUE,
    Y.label         = NULL,
    X.label         = NULL,
    Y.title         = "Nodes (Y)",
    X.title         = "Basis (X)",
    show.theta      = NULL,
    signed          = inherits(result, "nmfkc.net.signed"),
    cluster.box     = c("none", "normal", "faint", "invisible"),
    layout          = c("neato", "fdp", "twopi", "circo", "dot"),
    X.color         = NULL,
    Y.cluster       = c("soft", "hard"),
    ...
) {
  cov  <- inherits(result, "nmfkc.net.cov")
  dots <- .nmfkc_dot_dots(
    list(...),
    c("edge.fontsize",
      if (cov) c("view", "link.max", "link.min", "A.label", "A.title",
                 "node.pos", "pos.scale")),
    "nmfkc.net.DOT")
  edge_fs <- .nmfkc_dot_edge_fontsize(dots[["edge.fontsize", exact = TRUE]],
                                      "nmfkc.net.DOT")
  ## With node covariates the outer nodes are the rows of Z = A'X, and the
  ## covariates (rows of X) are a layer of their own.
  opt  <- if (cov) .nmfkc.net.cov.dot_options(dots, result)
  view <- if (cov) opt$view else "node"

  ## ---------------------------------------------------------
  ## Extract matrices
  ## ---------------------------------------------------------
  X <- if (cov) result$Z else result$X   # P x Q
  C_mat <- result$C      # Q x Q

  if (is.null(X)) stop("result must contain X (basis matrix).")
  if (is.null(C_mat)) stop("result must contain C (parameter matrix).")

  P <- nrow(X)
  Q <- ncol(X)

  ## ---------------------------------------------------------
  ## Auto-detect bi vs tri model
  ## ---------------------------------------------------------
  if (is.null(show.theta)) {
    if (!is.null(result$type)) {
      ## New nmfkc.net API: $type is "bi" / "tri" / "signed".  Only "bi"
      ## has C = I (no inter-class interaction), so it draws no C edges.
      show.theta <- (result$type != "bi")
    } else {
      sym_arg <- tryCatch(eval(result$call$Y.symmetric), error = function(e) NULL)
      if (!is.null(sym_arg)) {
        show.theta <- (sym_arg == "tri")
      } else {
        ## Legacy fallback: detect C = I.  Drop dimnames first, otherwise
        ## all.equal() reports a names mismatch and mis-detects bi as tri.
        is_identity <- (all(dim(C_mat) == c(Q, Q)) &&
                        isTRUE(all.equal(unname(C_mat), diag(Q),
                                         tolerance = 1e-6)))
        show.theta <- !is_identity
      }
    }
  }

  ## Symmetrize C (numerical optimization may leave tiny asymmetry)
  if (show.theta) {
    C_mat <- (C_mat + t(C_mat)) / 2
  }

  ## ---------------------------------------------------------
  ## Argument matching
  ## ---------------------------------------------------------
  layout      <- match.arg(layout)
  Y.cluster   <- match.arg(Y.cluster)
  cluster.box <- match.arg(cluster.box)
  ## fixed positions are honoured by neato (and fdp) only, and not inside a box
  if (!is.null(opt$node.pos)) { layout <- "neato"; cluster.box <- "none" }

  cluster_style <- switch(cluster.box,
                          normal    = "rounded",
                          faint     = "rounded,dashed",
                          invisible = "rounded",
                          none      = "none")
  cluster_color <- switch(cluster.box,
                          normal    = "black",
                          faint     = "gray80",
                          invisible = "none",
                          none      = "none")

  ## ---------------------------------------------------------
  ## Labels
  ## ---------------------------------------------------------
  Y_labels <- if (!is.null(Y.label)) Y.label else rownames(X)
  X_labels <- if (!is.null(X.label)) X.label else colnames(X)
  if (is.null(Y_labels)) Y_labels <- as.character(seq_len(P))
  if (is.null(X_labels)) X_labels <- paste0("Basis", seq_len(Q))
  posX <- rep("", Q); posY <- rep("", P)
  if (cov) {
    ## importance in percentage points; the link within a basis goes in its label
    imp <- 100 * result$C.importance
    if (isTRUE(show.theta))
      X_labels <- paste0(X_labels, sprintf("\\nwithin %.2f%%", diag(imp)))
    if (!is.null(opt$node.pos)) {
      at <- function(xy) sprintf(', pos="%.2f,%.2f!"', xy[, 1], xy[, 2])
      posY <- at(opt$node.pos)
      own <- 1 * outer(result$Z.cluster, seq_len(Q), "==")
      own[is.na(own)] <- 0
      empty <- colSums(own) == 0
      own[, empty] <- result$Z.prob[, empty]
      posX <- at(crossprod(own, opt$node.pos) / pmax(colSums(own), 1e-16))
      ## circles that hold their labels would cover a map: dots, labels outside
      posY <- paste0(sprintf(', width=0.12, fixedsize=true, xlabel="%s"', Y_labels), posY)
      Y_labels <- rep("", P)
    }
  }

  Y_ids <- .nmfkc_dot_sanitize_id(paste0("Y_", seq_len(P)))
  X_ids <- .nmfkc_dot_sanitize_id(paste0("X_", seq_len(Q)))

  ## ---------------------------------------------------------
  ## Membership probability: H (P x Q, each row sums to 1)
  ## New nmfkc.net objects carry $X.prob; legacy nmfkc(Y.symmetric=...)
  ## objects carry $B.prob (Q x P) which we transpose.
  ## ---------------------------------------------------------
  if (cov) {
    H <- result$Z.prob
  } else if (!is.null(result$X.prob)) {
    H <- result$X.prob
  } else if (!is.null(result$B.prob)) {
    H <- t(result$B.prob)
  } else if (!is.null(result$B)) {
    B_raw <- result$B
    cs <- colSums(B_raw); cs[cs == 0] <- 1
    H <- t(sweep(B_raw, 2, cs, "/"))
  } else {
    stop("result must contain X.prob, B.prob, or B.")
  }

  ## ---------------------------------------------------------
  ## Filter isolated outer nodes.
  ##
  ## Judged on H, the same matrix the X edges below are drawn from, so that a
  ## displayed node always has at least one edge and vice versa.  Judging on
  ## the raw X instead -- as this did until 2026-08-02 -- made `threshold` mean
  ## different things for different `type`s, because X's scale follows
  ## X.restriction: "none" for type="bi" leaves row maxima near 1, while
  ## "colSums" for type="tri" puts them near 1/P.  At P = 60 every node then
  ## fell below a threshold of 0.25 and the whole outer layer vanished, leaving
  ## only the basis-to-basis C edges.  H is row-normalised, hence comparable
  ## across types, and matches what @param hide.isolated has always promised.
  ## ---------------------------------------------------------
  idx_N <- seq_len(P)
  if (isTRUE(hide.isolated)) {
    used <- apply(H, 1L, function(row) any(row >= threshold, na.rm = TRUE))
    idx_N <- which(used)
  }
  if (!view %in% c("node", "full")) idx_N <- integer(0)

  ## ---------------------------------------------------------
  ## Colors: basis nodes and outer nodes
  ## ---------------------------------------------------------
  if (is.null(X.color)) X.color <- grDevices::hcl.colors(Q, "Set 2")
  if (length(X.color) < Q) X.color <- rep_len(X.color, Q)

  basis_rgb <- t(grDevices::col2rgb(X.color)) / 255  # Q x 3

  node_hex <- character(P)
  if (cov) {
    node_hex <- .nmfkc.net.cov.dot_colors(H, X.color, basis_rgb, Y.cluster)
  } else if (Y.cluster == "soft") {
    for (i in seq_len(P)) {
      w <- H[i, ]
      mixed <- as.vector(w %*% basis_rgb)
      mixed <- pmin(pmax(mixed, 0), 1)
      node_hex[i] <- grDevices::rgb(mixed[1], mixed[2], mixed[3])
    }
  } else {
    for (i in seq_len(P)) {
      node_hex[i] <- X.color[which.max(H[i, ])]
    }
  }

  ## ---------------------------------------------------------
  ## DOT header
  ## ---------------------------------------------------------
  scr <- .nmfkc_dot_header(graph_name = "NMF_NET", rankdir = rankdir)
  scr <- paste0(scr, '  layout=', layout, ';\n',
                '  start=123;\n',
                ## fixed nodes must stay where they are, others may be moved apart
                if (cov) if (is.null(opt$node.pos)) '  overlap=false;\n' else '  splines=line;\n',
                '  node [fontsize=8];\n')

  ## ---------------------------------------------------------
  ## Basis node cluster
  ## ---------------------------------------------------------
  scr <- paste0(scr, '\n  // Basis nodes (latent groups)\n')
  if (!identical(cluster_style, "none")) {
    scr <- paste0(scr,
      sprintf('  subgraph cluster_Basis{label="%s" style="%s" color="%s" penwidth=1.0;\n',
              X.title, cluster_style, cluster_color))
  }
  for (q in seq_len(Q)) {
    scr <- paste0(scr,
      sprintf('  %s [label="%s", shape=ellipse, style="filled,rounded", fillcolor="%s"%s];\n',
              X_ids[q], X_labels[q], X.color[q], posX[q]))
  }
  if (!identical(cluster_style, "none")) {
    scr <- paste0(scr, '  }\n')
  }

  ## ---------------------------------------------------------
  ## Outer node cluster
  ## ---------------------------------------------------------
  if (view %in% c("covariate", "full"))
    scr <- paste0(scr, .nmfkc.net.cov.dot_covariates(
      result, opt, X.color, basis_rgb, Y.cluster, cluster_style, cluster_color))
  node_box <- !identical(cluster_style, "none") && view %in% c("node", "full")
  scr <- paste0(scr, '\n  // Original network nodes\n')
  if (node_box) {
    scr <- paste0(scr,
      sprintf('  subgraph cluster_Node{label="%s" style="%s" color="%s" penwidth=1.0;\n',
              Y.title, cluster_style, cluster_color))
  }
  for (i in idx_N) {
    if (fill) {
      scr <- paste0(scr,
        sprintf('  %s [label="%s", shape=circle, style="filled,rounded", fillcolor="%s", color=black, penwidth=0.5%s];\n',
                Y_ids[i], Y_labels[i], node_hex[i], posY[i]))
    } else {
      scr <- paste0(scr,
        sprintf('  %s [label="%s", shape=circle, style="rounded", color=black, penwidth=0.5%s];\n',
                Y_ids[i], Y_labels[i], posY[i]))
    }
  }
  if (node_box) {
    scr <- paste0(scr, '  }\n')
  }

  ## ---------------------------------------------------------
  ## Edge defaults
  ## ---------------------------------------------------------
  scr <- paste0(scr,
    paste0('\n', .nmfkc_dot_edge_line(edge_fs)))

  pw     <- .nmfkc_dot_penwidth
  digits <- .nmfkc_dot_digits_from_threshold(threshold)
  fmtc   <- function(x) .nmfkc_dot_format_coef(x, digits)

  ## ---------------------------------------------------------
  ## X edges: Basis -> Node (membership probability)
  ## ---------------------------------------------------------
  scr <- paste0(scr,
    '\n  // Membership edges: Basis -> Node (B.prob)\n',
    '  edge [color="gray0", fontcolor="gray0", style=solid];\n')

  if (view %in% c("covariate", "full")) {
    XP <- result$X.prob
    for (k in which(result$X.contrib >= 0.01)) for (q in seq_len(Q))
      if (XP[k, q] >= threshold)
        scr <- paste0(scr, sprintf('  %s -> %s [label="%.2f", penwidth=%.2f];\n',
                                   opt$A.id[k], X_ids[q], XP[k, q],
                                   pw(XP[k, q], 1, weight_scale_xy)))
  }
  if (max(H, na.rm = TRUE) > 0) {
    for (i in idx_N) {
      for (q in seq_len(Q)) {
        val <- H[i, q]
        if (is.finite(val) && val >= threshold) {
          pen <- pw(val, 1, weight_scale_xy)
          lab <- sprintf("%.2f", val)
          scr <- paste0(scr, if (is.null(opt$node.pos))
            sprintf('  %s -> %s [label="%s", penwidth=%.2f];\n',
                    X_ids[q], Y_ids[i], lab, pen)
          else sprintf('  %s -> %s [penwidth=%.2f, color=gray70, dir=none];\n',
                       X_ids[q], Y_ids[i], pen))
        }
      }
    }
  }

  ## ---------------------------------------------------------
  ## Significance stars for C edges (from nmfkc.net.inference)
  ## ---------------------------------------------------------
  C_stars <- NULL
  C_show  <- NULL
  if (!is.null(result$coefficients) && show.theta) {
    C_stars <- matrix("", nrow = Q, ncol = Q)
    C_pval  <- matrix(NA_real_, nrow = Q, ncol = Q)
    cf <- result$coefficients

    ## Column names depend on whether inference was via nmfkc.net.inference
    row_col <- if ("Basis.row" %in% names(cf)) "Basis.row" else "Basis"
    col_col <- if ("Basis.col" %in% names(cf)) "Basis.col" else "Covariate"

    rlabs <- if (!is.null(rownames(result$C))) rownames(result$C)
             else paste0("Basis", 1:Q)
    clabs <- if (!is.null(colnames(result$C))) colnames(result$C)
             else paste0("Basis", 1:Q)

    for (k in seq_len(nrow(cf))) {
      q <- match(cf[[row_col]][k], rlabs)
      r <- match(cf[[col_col]][k], clabs)
      if (!is.na(q) && !is.na(r) && !is.na(cf$p_value[k])) {
        p <- if (cov) cf$p_adj[k] else cf$p_value[k]
        C_pval[q, r] <- p
        if      (p < 0.001) C_stars[q, r] <- "***"
        else if (p < 0.01)  C_stars[q, r] <- "**"
        else if (p < 0.05)  C_stars[q, r] <- "*"
      }
    }
    if (!is.null(sig.level)) {
      C_show <- C_pval < sig.level
      ## with covariates a link without a p-value is one without residual
      ## variation, which its importance decides on
      C_show[is.na(C_show)] <- cov
    }
  }

  ## ---------------------------------------------------------
  ## C edges: Basis <-> Basis (inter-group interaction, tri only)
  ## When `signed = TRUE`: positive C rendered solid, negative C dashed.
  ## When `signed = FALSE` (default for non-signed): all edges dashed.
  ## ---------------------------------------------------------
  if (cov) {
    if (isTRUE(show.theta) && Q >= 2) {
      off <- which(upper.tri(imp), arr.ind = TRUE)
      v <- imp[off]; top <- max(v, na.rm = TRUE)
      draw <- which(is.finite(v) & v >= opt$link.min * top & v >= 0.005)
      draw <- draw[order(-v[draw])][seq_len(min(length(draw), opt$link.max))]
      if (!is.null(C_show)) draw <- draw[C_show[off[draw, , drop = FALSE]]]
      scr <- paste0(scr,
        '\n  // Links between bases: loss of R^2 (percentage points) without the link\n',
        '  edge [color=black, fontcolor=black, style=dashed, dir=none];\n')
      for (l in draw) {
        q <- off[l, 1]; r <- off[l, 2]
        scr <- paste0(scr, sprintf('  %s -> %s [label="%.2f%%%s", penwidth=%.2f, dir=none];\n',
                                   X_ids[q], X_ids[r], v[l],
                                   if (is.null(C_stars)) "" else C_stars[q, r],
                                   pw(v[l], top, weight_scale_xx)))
      }
    }
  } else if (isTRUE(show.theta) && Q >= 2) {
    default_style <- if (isTRUE(signed)) "solid" else "dashed"
    scr <- paste0(scr,
      '\n  // Inter-basis interaction edges (C, off-diagonal)\n',
      sprintf('  edge [color=black, fontcolor=black, style=%s, dir=none];\n',
              default_style))

    ## Visibility threshold: abs(val) >= threshold for signed; val >= threshold otherwise
    visible_val <- function(v) {
      if (isTRUE(signed)) abs(v) else v
    }
    max_C_off <- suppressWarnings(
      max(visible_val(C_mat[upper.tri(C_mat)]), na.rm = TRUE))
    if (is.finite(max_C_off) && max_C_off > 0) {
      for (q in seq_len(Q - 1)) {
        for (r in (q + 1):Q) {
          val <- C_mat[q, r]
          v_show <- visible_val(val)
          show_edge <- if (!is.null(C_show)) C_show[q, r]
                       else is.finite(v_show) && v_show >= threshold
          if (show_edge) {
            pen <- pw(v_show, max_C_off, weight_scale_xx)
            lab <- fmtc(val)
            if (!is.null(C_stars)) lab <- paste0(lab, C_stars[q, r])
            if (isTRUE(signed) && val < 0) {
              ## Negative C: dashed style, overriding the solid default
              scr <- paste0(scr,
                sprintf('  %s -> %s [label="%s", penwidth=%.2f, style=dashed, dir=none];\n',
                        X_ids[q], X_ids[r], lab, pen))
            } else {
              scr <- paste0(scr,
                sprintf('  %s -> %s [label="%s", penwidth=%.2f, dir=none];\n',
                        X_ids[q], X_ids[r], lab, pen))
            }
          }
        }
      }
    }
  }

  ## ---------------------------------------------------------
  ## Close and return
  ## ---------------------------------------------------------
  result <- paste0(scr, "}\n")
  class(result) <- c("nmfkc.net.DOT", "nmfkc.DOT")
  result
}


.nmfkc.net.run_once <- function(Y, X, C, maxit, epsilon,
                                X.restriction, C.L1, X.L2.ortho,
                                Wmat, has.weights) {
  N <- nrow(Y); Q <- ncol(X)
  small <- 1e-16
  norm_XC <- function(X, C) {
    if (X.restriction %in% c("fixed", "none")) return(list(X = X, C = C))
    cs <- colSums(X) + small
    if (X.restriction == "colSums") {
      d <- cs
    } else if (X.restriction == "colSqSums") {
      d <- sqrt(colSums(X * X)) + small
    } else d <- cs
    X <- sweep(X, 2, d, "/")
    C <- sweep(C, 1, d, "*"); C <- sweep(C, 2, d, "*")
    list(X = X, C = C)
  }
  cc <- norm_XC(X, C); X <- cc$X; C <- cc$C
  compute_obj <- function(X, C) {
    Yhat <- X %*% C %*% t(X)
    ## lm()-style weighted least squares: L = sum(W * (Y - Yhat)^2).
    ## W = W^2 for binary {0,1} masks, so this is unchanged for ECV.
    if (has.weights) sum(Wmat * (Y - Yhat)^2) else sum((Y - Yhat)^2)
  }
  obj_prev <- compute_obj(X, C)
  objfunc.iter <- numeric(maxit)
  iter <- 0L
  if (has.weights) WmatY <- Wmat * Y
  for (iter in seq_len(maxit)) {
    tX <- t(X)

    ## ---- C update (symmetric tri) ----
    if (has.weights) {
      Yhat <- X %*% C %*% tX
      num_C <- tX %*% WmatY %*% X
      den_C <- tX %*% (Wmat * Yhat) %*% X
    } else {
      num_C <- tX %*% Y %*% X
      P <- tX %*% X
      den_C <- P %*% C %*% P
    }
    if (C.L1 > 0) den_C <- den_C + (C.L1 / 2)
    C <- C * (num_C / (den_C + small))

    ## ---- X update (bilateral gradient for Y = X C X^T, symmetric C) ----
    ##   num = (W*Y) X (C + C^T)
    ##   den = (W*Yhat) X (C + C^T)
    Yhat <- X %*% C %*% tX
    Ssym <- C + t(C)
    if (has.weights) {
      WY <- WmatY; WYhat <- Wmat * Yhat
    } else {
      WY <- Y; WYhat <- Yhat
    }
    num_X <- WY    %*% X %*% Ssym
    den_X <- WYhat %*% X %*% Ssym
    if (X.L2.ortho > 0) {
      XtX <- crossprod(X); diag(XtX) <- 0
      den_X <- den_X + X.L2.ortho * (X %*% XtX)
    }
    ## Honour X.restriction = "fixed" as every other optimizer does.
    if (X.restriction != "fixed") X <- X * (num_X / (den_X + small))

    cc <- norm_XC(X, C); X <- cc$X; C <- cc$C

    obj_cur <- compute_obj(X, C)
    objfunc.iter[iter] <- obj_cur
    if (iter > 1) {
      rel <- abs(obj_prev - obj_cur) / (abs(obj_prev) + small)
      if (rel < epsilon) break
    }
    obj_prev <- obj_cur
  }
  if (iter == maxit && exists("rel") && rel >= epsilon)
    warning(paste0("maximum iterations (", maxit, ") reached..."))
  list(X = X, C = C, iter = iter,
       objfunc.iter = objfunc.iter[seq_len(iter)],
       objfunc = obj_prev)
}


## ==============================================================
## Internal runner for bi-symmetric: Y ~ X X^T (C = I_Q fixed)
## Cube-root damping (He et al. 2011) for monotone descent.
## ==============================================================

.nmfkc.net.run_once_bi <- function(Y, X, maxit, epsilon,
                                    X.restriction, X.L2.ortho,
                                    Wmat, has.weights) {
  N <- nrow(Y); Q <- ncol(X)
  small <- 1e-16
  compute_obj <- function(X) {
    Yhat <- tcrossprod(X)
    ## lm()-style weighted least squares (linear W).
    if (has.weights) sum(Wmat * (Y - Yhat)^2) else sum((Y - Yhat)^2)
  }
  obj_prev <- compute_obj(X)
  objfunc.iter <- numeric(maxit)
  iter <- 0L
  if (has.weights) WmatY <- Wmat * Y
  for (iter in seq_len(maxit)) {
    Yhat <- tcrossprod(X)
    if (has.weights) {
      num_X <- WmatY    %*% X
      den_X <- (Wmat * Yhat) %*% X
    } else {
      num_X <- Y %*% X
      den_X <- X %*% crossprod(X)
    }
    if (X.L2.ortho > 0) {
      XtX <- crossprod(X); diag(XtX) <- 0
      den_X <- den_X + X.L2.ortho * (X %*% XtX)
    }
    ## Honour X.restriction = "fixed" as every other optimizer does.
    if (X.restriction != "fixed") {
      update_ratio <- num_X / (den_X + small)
      X <- X * update_ratio^(1/3)
    }

    if (X.restriction == "colSums") {
      cs <- colSums(X) + small
      X <- sweep(X, 2, cs, "/")
    } else if (X.restriction == "colSqSums") {
      d <- sqrt(colSums(X * X)) + small
      X <- sweep(X, 2, d, "/")
    }
    obj_cur <- compute_obj(X)
    objfunc.iter[iter] <- obj_cur
    if (iter > 1) {
      rel <- abs(obj_prev - obj_cur) / (abs(obj_prev) + small)
      if (rel < epsilon) break
    }
    obj_prev <- obj_cur
  }
  if (iter == maxit && exists("rel") && rel >= epsilon)
    warning(paste0("maximum iterations (", maxit, ") reached..."))
  list(X = X, C = diag(Q), iter = iter,
       objfunc.iter = objfunc.iter[seq_len(iter)],
       objfunc = obj_prev)
}


## ==============================================================
#' @title Symmetric NMF for networks (tri / bi / signed)
#' @description
#' Single entry point for symmetric NMF of network data with correct
#' multiplicative updates.  Three model types are supported via \code{type}:
#' \itemize{
#'   \item \strong{tri} (\code{type="tri"}, default):
#'     \eqn{Y \approx X C X^\top} with \eqn{X, C \ge 0} (both non-negative;
#'     \eqn{C} symmetric by design).  Uses Frobenius-full bilateral gradient.
#'   \item \strong{bi} (\code{type="bi"}):
#'     \eqn{Y \approx X X^\top} (\eqn{C} fixed to \eqn{I_Q}),
#'     cube-root damping (He et al. 2011).
#'   \item \strong{signed} (\code{type="signed"}):
#'     \eqn{Y \approx X (C_{+} - C_{-}) X^\top} with \eqn{X \ge 0} and signed
#'     \eqn{C = C_{+} - C_{-}}.  Preserves the soft-clustering interpretation
#'     of \eqn{X} while allowing negative off-diagonals of \eqn{C}
#'     (inter-cluster \emph{repulsion}).
#' }
#'
#' With node covariates \code{A} the tri model becomes
#' \eqn{Y \approx A^\top X C X^\top A}: the bases bundle the covariates, and the
#' membership of a node follows from its covariates (see the section
#' \dQuote{Node covariates}).
#'
#' \strong{Non-negative adjacency matrix assumption.} All three types
#' assume \eqn{Y \ge 0} (a non-negative adjacency/affinity matrix).
#' The qualifier \dQuote{signed} in \code{type = "signed"} refers to the
#' middle coefficient \eqn{C}, not to \eqn{Y} itself.  The underlying
#' Ding, Li & Jordan (2010) sign-splitting updates require \eqn{Y \ge 0}
#' to guarantee monotone descent; supplying a signed \eqn{Y} triggers an
#' error.  For a signed data matrix, see \code{\link{nmfkc.signed}}.
#'
#' @param Y Symmetric (N x N) \strong{non-negative} adjacency matrix.
#'   \code{NA} entries are automatically treated as masked edges
#'   (equivalent to supplying \code{Y.weights} with 0 at those positions);
#'   see the note on \code{Y.weights} below.
#' @param rank Integer Q.
#' @param type \code{"tri"} (default), \code{"bi"}, or \code{"signed"}.
#' @param epsilon,maxit,verbose Standard.  \strong{Note}: the convergence test
#'   uses the \emph{unpenalized} squared error, not the penalized objective the
#'   updates minimize, so with a large \code{C.L1} or \code{X.L2.ortho} the
#'   iteration can stop while the optimized quantity is still moving.  The
#'   other fitters test the penalized value; this is kept as-is so existing
#'   fits reproduce.
#' @param A Optional \eqn{K \times N} non-negative matrix of node covariates
#'   (columns = nodes, as in \code{\link{nmfkc}}), for \code{type = "tri"} only.
#'   \code{NULL} (default) fits the model without covariates.
#' @param ... Hidden options: \code{nstart} (default 1; see note below),
#'   \code{seed} (default 123), \code{X.restriction}, \code{X.init},
#'   \code{C.init} (tri only) or \code{Cp.init}/\code{Cn.init} (signed only),
#'   \code{Y.weights}, \code{diag.exclude}, \code{C.L1} (tri only),
#'   \code{X.L2.ortho}, \code{prefix}.
#'
#' \strong{\code{diag.exclude}} (default \code{FALSE}): when \code{TRUE} the
#' diagonal of \eqn{Y} (self-loops) is neither fitted nor counted in the fit
#' statistics -- for a network without self-loops, whose zero diagonal is not
#' an observation.  It is the same as a \code{Y.weights} with a zero diagonal
#' (and is combined with a \code{Y.weights} or an \code{NA} mask when one is
#' given); the fit then carries \code{diag.exclude = TRUE}.
#'
#' \strong{\code{Y.weights}} is an optional non-negative N x N weight
#' matrix (symmetric, same shape as \code{Y}).  When supplied, the loss
#' becomes \eqn{\sum W_{ij} \, (Y_{ij} - \hat Y_{ij})^2}
#' (\code{\link[stats]{lm}}()-style, \strong{linear} in \eqn{W}).
#' Logical matrices (\code{TRUE} / \code{FALSE}) are also accepted.
#' Typical usage by \code{\link{nmfkc.net.ecv}} is a binary mask
#' (\eqn{W \in \{0,1\}}) holding out test edges on the upper triangle;
#' real-valued weights for edge-level importance weighting are also
#' supported.  If \code{Y.weights} is \code{NULL} (default) and \code{Y}
#' contains \code{NA}, a binary mask is auto-generated (0 at \code{NA}
#' positions, 1 elsewhere), and the \code{NA} entries in \code{Y} are
#' replaced by 0 so the multiplicative updates can proceed.  When weights are
#' given, an \code{NA} in \code{Y} has weight 0 as well.
#'
#' \strong{\code{X.init}} controls the initialization of the N x Q basis
#' matrix \eqn{X}.  Accepted values:
#' \itemize{
#'   \item \code{"kmeans"} (default): k-means on the rows of \eqn{Y}
#'     (equivalently columns, since \eqn{Y} is symmetric); the Q
#'     cluster centers become the columns of \eqn{X}.  Each node is
#'     treated as an N-dimensional connectivity profile, so clusters
#'     correspond to nodes with similar neighborhood structure --
#'     essentially a fast proxy for spectral clustering (Kuang, Yun &
#'     Park 2015, \emph{SymNMF}).  Scales well and is the recommended
#'     default for network data.
#'   \item \code{"kmeansar"}: \code{"kmeans"} followed by filling zero
#'     entries of \eqn{X} with \eqn{\mathrm{Uniform}(0, \bar Y / 100)}
#'     to escape trivial stationary points.
#'   \item \code{"kmeans++"}: k-means with \eqn{D^2}-weighted seeding
#'     (Arthur & Vassilvitskii 2007) and no restarts, so the start differs
#'     with the seed; the start of \code{\link{nmfkc.net.consensus}}.
#'   \item \code{"nndsvd"}: Non-negative Double SVD with additive
#'     randomness (NNDSVDar).  Requires a full SVD of \eqn{Y}, so for
#'     very large networks (N > a few thousand) \code{"kmeans"} is
#'     preferable.
#'   \item \code{"runif"}: Uniform random entries in \eqn{[0, 1]}.
#'   \item \code{"random"}: Legacy default (pre-v0.6.8), equivalent to
#'     \code{abs(rnorm(N * Q)) * 0.1}.  Kept for backward compatibility.
#'   \item A numeric N x Q matrix supplied by the user (used as-is).
#' }
#' Without \code{A}, the anchor options of \code{\link{nmfkc}}
#' (\code{X.init = "spa"}, \code{X.anchor}) are not available; passing them is
#' an error rather than being ignored.
#' When \code{nstart > 1}, each restart uses a distinct seed so that
#' k-means / runif / NNDSVDar produce different candidate initial
#' values across the multi-start loop.
#'
#' \strong{Multi-start recommendation.} For \code{type = "signed"} the
#' \eqn{C = C_{+} - C_{-}} bottleneck can take both positive and negative
#' values, so the objective has more local minima than for \code{"tri"}
#' or \code{"bi"}.  A larger \code{nstart} (e.g., 10-50) is recommended
#' during exploration to reduce the chance of being trapped at a
#' suboptimal stationary point.  The default 1 is intended for fast
#' development; raise for publication-grade runs.
#' @section Node covariates:
#' With \code{A} the model is \eqn{Y \approx A^\top X C X^\top A}, where
#' \eqn{X} (\eqn{K \times Q}, column sums 1) bundles the \eqn{K} covariates into
#' \eqn{Q} bases and \eqn{C} (\eqn{Q \times Q}, symmetric, non-negative) links
#' the bases.  The membership of the nodes is \eqn{Z = A^\top X}
#' (\eqn{N \times Q}), so the links of a node outside the network are predicted
#' from its covariates (\code{\link{predict.nmfkc.net.cov}}).  With
#' \code{A = diag(N)} the model is the one without covariates.
#'
#' \strong{Updates.}  Each iteration updates \eqn{C}, then \eqn{X}.  When the
#' full step of \eqn{X} would raise the objective, the ratio is raised to the
#' power 1/4 for that iteration, which never does; the objective is therefore
#' non-increasing.  Entries of \eqn{Y} that are not observed (\code{NA}, weight
#' 0, or the diagonal under \code{diag.exclude}) are replaced by their current
#' fitted values at the start of each iteration.  After the last iteration
#' \eqn{C} is solved exactly for the final \eqn{X} by non-negative least
#' squares, unless \code{C.polish = FALSE}.  The default \code{epsilon} suits a
#' first look; use \code{1e-8} for results to be reported.
#'
#' \strong{Options} (through \code{...}).  \code{nstart}, \code{seed},
#' \code{C.init}, \code{diag.exclude} and \code{prefix} are as above;
#' \code{Y.weights} must be 0 (not observed) or 1.  \code{X.restriction} is
#' always \code{"colSums"}, and \code{C.L1} and \code{X.L2.ortho} are not
#' available.
#' \itemize{
#'   \item \code{X.init}: a method listed above, applied to the
#'     \eqn{K \times K} matrix \eqn{A Y A^\top}; \code{"spa"} (covariates
#'     chosen by the successive projection algorithm, see \code{\link{nmfkc}});
#'     \code{"kmeans_ind"} (the clusters of \code{"kmeans"}, started from the
#'     memberships instead of the centers); or a \eqn{K \times Q} matrix.
#'     Zeros of a matrix are kept by the updates, so a matrix with one positive
#'     entry per row fits a hard partition of the covariates.
#'   \item \code{X.anchor}: \code{"spa"}, or one covariate (index or name) per
#'     basis.  An anchor covariate belongs to its basis alone; basis \eqn{q} is
#'     the one of the \eqn{q}-th anchor, and the bases are not reordered.  The
#'     start is then fixed and \code{nstart} is not used.
#'   \item \code{C.polish} (default \code{TRUE}): the final exact solution for
#'     \eqn{C}.
#' }
#' \code{\link{nmfkc.net.ecv}}, \code{\link{nmfkc.net.rank}} and
#' \code{\link{nmfkc.net.consensus}} accept \code{A} as well.
#' \code{\link{nmfkc.net.DOT}} draws such a fit with its covariates, and
#' \code{\link{nmfkc.net.inference}} tests the links; read there when its
#' p-values can be used.
#' @section Missing values:
#' Code a missing entry of \code{Y} as \code{NA} (not as 0, which is an
#' observed zero), or give it weight 0 in \code{Y.weights}; see
#' \code{\link{nmfkc}}.  \code{NA} in one of \code{Y[i, j]} and
#' \code{Y[j, i]} makes the pair missing.  When self-links are not observed,
#' use \code{diag.exclude = TRUE}.  \code{A} must not contain \code{NA}.
#' @return Object of class \code{c("nmfkc.net.<type>", "nmfkc.net", "nmfkc")}.
#'   For \code{type = "signed"} the return also carries \code{$Cp, $Cn}.
#'
#'   With \code{A} the class starts with \code{"nmfkc.net.cov"}, \code{X},
#'   \code{X.prob} and \code{X.cluster} refer to the covariates, and the fit
#'   also carries
#'   \describe{
#'     \item{\code{Z}, \code{Z.prob}, \code{Z.cluster}}{Membership of the nodes,
#'       \eqn{Z = A^\top X} (\eqn{N \times Q}), its row shares, and the basis
#'       with the largest share (\code{NA} for a node whose covariates are all
#'       zero).}
#'     \item{\code{C.importance}}{Importance of the links (\eqn{Q \times Q}):
#'       the loss of \eqn{R^2 = 1 - SSE/SST} over the distinct pairs
#'       \eqn{i < j} when the term of \eqn{C_{qr}} is deleted from the fitted
#'       values and nothing is refitted.  It describes this fit and is not a
#'       test.}
#'     \item{\code{X.contrib}}{For each covariate, the share of the membership
#'       of the nodes having it that comes from it.  The rows of \code{X.prob}
#'       add up to 1 even for a covariate that hardly contributes.}
#'     \item{\code{r.squared.overall}}{\eqn{1 - SSE/SST} over the observed
#'       entries, with \eqn{SST} about their mean -- the definition of
#'       \code{r.squared.cv} in \code{\link{nmfkc.net.ecv}}.  (\code{r.squared}
#'       is the squared correlation, as in every fit of the package.)}
#'     \item{\code{n.damped}}{Number of iterations that used the power 1/4.}
#'     \item{\code{C.polish.status}, \code{C.polish.unident}}{Outcome of the
#'       final solution for \eqn{C}: \code{"ok"}; \code{"off"} (not asked for);
#'       \code{"skipped"} (rank above 20); \code{"rank-deficient"} (\eqn{C} is
#'       not determined given \eqn{X}) or \code{"kept"} (no improvement), the
#'       \eqn{C} of the updates being kept in these cases.  The second counts
#'       the entries of \eqn{C} on which no observed entry depends; with
#'       \code{"ok"} they are 0.}
#'     \item{\code{X.anchor}}{The anchor covariates, only when used.}
#'   }
#' @seealso \code{\link{nmfkc.net.ecv}}, \code{\link{nmfkc.net.DOT}},
#'   \code{\link{predict.nmfkc.net.cov}}
#' @examples
#' ## 20 nodes in 4 classes; classes 1-2 and 3-4 are linked more closely
#' class <- rep(1:4, each = 5)
#' A <- 1 * outer(1:4, class, "==")
#' rownames(A) <- paste0("class", 1:4)
#' set.seed(1)
#' Y <- outer(class, class, function(a, b) ifelse((a > 2) == (b > 2), 3, 1))
#' Y <- Y + matrix(runif(400), 20, 20); Y <- (Y + t(Y)) / 2
#' nmfkc.net(Y, rank = 2)$X.cluster             # nodes, without covariates
#' fit <- nmfkc.net(Y, rank = 2, A = A, diag.exclude = TRUE, epsilon = 1e-8)
#' round(fit$X, 3)                              # which classes form a basis
#' fit$C
#' fit$Z.cluster                                # nodes
#' @section Lifecycle:
#' This function is \strong{experimental}. The interface may change in
#' future versions; details are to be described in an upcoming paper.
#'
#' @export
nmfkc.net <- function(Y, rank = 2, type = c("tri", "bi", "signed"),
                      epsilon = 1e-4, maxit = 5000,
                      verbose = FALSE, A = NULL, ...) {
  cl <- match.call()
  type <- match.arg(type)
  ex <- list(...)
  if (!is.null(A)) A <- .nmfkc.net.cov.check(A, NROW(Y), type, ex)

  nstart        <- if (!is.null(ex$nstart))        ex$nstart        else 1L
  seed          <- if (!is.null(ex$seed))          ex$seed          else 123L
  ## Keep the self-seeding of this fit out of the caller's random stream.
  .rng <- .nmfkc.rng.save(seed)
  on.exit(.nmfkc.rng.restore(.rng), add = TRUE)
  X.restriction <- if (!is.null(ex$X.restriction)) ex$X.restriction
                   else if (type == "bi")          "none"
                   else                            "colSums"
  X.restriction <- match.arg(X.restriction,
                             c("colSums", "colSqSums", "none", "fixed"))
  X.init        <- if (!is.null(ex$X.init))        ex$X.init        else "kmeans"
  ## The anchor options of nmfkc() are not available for the symmetric
  ## model Y ~ X X^T (or X C X^T).  Refuse rather than let X.anchor be dropped.
  ## With covariates they are.
  if (is.null(A) && (!is.null(ex$X.anchor) || identical(X.init, "spa")))
    stop("nmfkc.net(): X.anchor and X.init = \"spa\" are not available ",
         "for the symmetric model.", call. = FALSE)
  C.init        <- ex$C.init       # tri only
  Cp.init       <- ex$Cp.init      # signed only
  Cn.init       <- ex$Cn.init      # signed only
  Y.weights     <- ex$Y.weights
  C.L1          <- if (!is.null(ex$C.L1))          ex$C.L1          else 0
  X.L2.ortho    <- if (!is.null(ex$X.L2.ortho))    ex$X.L2.ortho    else 0
  prefix        <- if (!is.null(ex$prefix))        ex$prefix        else "Basis"
  diag.exclude  <- isTRUE(ex$diag.exclude)

  Y <- as.matrix(Y); storage.mode(Y) <- "double"
  if (nrow(Y) != ncol(Y)) stop("Y must be square for nmfkc.net.")
  if (!isSymmetric(Y, tol = 1e-10)) {
    Y <- (Y + t(Y)) / 2
    if (verbose) message("nmfkc.net: symmetrized Y <- (Y + Y^T) / 2")
  }
  N <- nrow(Y); Q <- as.integer(rank)
  small <- 1e-16; t0 <- proc.time()

  ## ---- Y.weights handling (supports auto-NA mask, user mask, logical) ----
  ## Matches the convention of nmfkc() / nmfkc.signed(): if Y has NA and
  ## Y.weights is NULL, a binary mask is auto-generated with 0 at the
  ## NA positions and 1 elsewhere.  NA is then replaced by 0 in Y so the
  ## multiplicative updates can proceed (masked entries contribute
  ## nothing to the objective since W == 0 there).
  has.weights <- !is.null(Y.weights)
  if (is.null(Y.weights) && anyNA(Y)) {
    Y.weights <- matrix(1, nrow = N, ncol = N)
    Y.weights[is.na(Y)] <- 0
    ## Also zero the symmetric mirror so W stays symmetric
    Y.weights[is.na(t(Y))] <- 0
    Y[is.na(Y)] <- 0
    has.weights <- TRUE
    if (verbose) message("nmfkc.net: auto-generated Y.weights mask from ",
                         sum(Y.weights == 0), " NA entries in Y.")
  } else if (has.weights) {
    Y.weights <- as.matrix(Y.weights)
    if (!all(dim(Y.weights) == c(N, N))) stop("Y.weights must be N x N.")
    storage.mode(Y.weights) <- "double"  # coerce logical T/F to 1/0
    if (!isSymmetric(Y.weights, tol = 1e-10))
      Y.weights <- (Y.weights + t(Y.weights)) / 2
    Y.weights[is.na(Y.weights)] <- 0
    ## an NA is not an observation, whatever weight it was given
    Y.weights[is.na(Y)] <- 0
    Y[is.na(Y) | Y.weights == 0] <- 0
  } else if (anyNA(Y)) {
    stop("Y contains NA; please impute, remove, or supply Y.weights.")
  }
  ## diag.exclude: the diagonal is not an observation -- exactly a Y.weights
  ## with a zero diagonal, combined with any mask already set up above.
  if (diag.exclude) {
    if (!has.weights) {
      Y.weights <- matrix(1, nrow = N, ncol = N)
      has.weights <- TRUE
    }
    diag(Y.weights) <- 0
    diag(Y) <- 0
  }
  Wmat <- if (has.weights) Y.weights else NULL

  if (min(Y) < 0) {
    ## nmfkc.net is designed for non-negative adjacency matrices in network
    ## analysis.  `type = "signed"` means the middle coefficient matrix C is
    ## allowed to be signed (enabling inhibitory/excitatory latent factor
    ## interactions), NOT that Y itself can be signed.  The Ding-style
    ## multiplicative updates require Y >= 0 in all three types; allowing a
    ## signed Y here would silently violate the monotone descent guarantee
    ## (the C+/C- numerators could go negative).
    stop("nmfkc.net(type='", type, "') requires Y >= 0 ",
         "(Y is expected to be a non-negative adjacency matrix; ",
         "`type = \"signed\"` refers to the middle coefficient C, not Y).")
  }

  ## ---- node covariates: Y ~ A'X C X'A (R/nmfkc.net.cov.R) ----
  if (!is.null(A)) {
    if (has.weights && any(Wmat != 0 & Wmat != 1))
      stop("nmfkc.net(): with covariates Y.weights must be 0 (not observed) or ",
           "1, and symmetric.", call. = FALSE)
    return(.nmfkc.net.cov.fit(Y, A, Q, obs = if (has.weights) Wmat > 0,
                              diag.exclude = diag.exclude, epsilon = epsilon,
                              maxit = maxit, nstart = nstart, seed = seed,
                              X.init = X.init, ex = ex, prefix = prefix,
                              cl = cl, t0 = t0))
  }

  ## ---- run_once dispatches to the appropriate MU kernel ----
  run_once <- function(X, C_or_Cp, Cn = NULL) {
    if (type == "bi") {
      .nmfkc.net.run_once_bi(Y, X, maxit, epsilon,
                              X.restriction, X.L2.ortho, Wmat, has.weights)
    } else if (type == "signed") {
      ## X.L2.ortho was simply not forwarded here, so nmfkc.net(type="signed",
      ## X.L2.ortho = ...) was silently a no-op while the tri and bi paths
      ## applied it; the documentation presents the option as general.
      .nmfkc.net.signed.run_once(Y, X, C_or_Cp, Cn, maxit, epsilon,
                                  X.restriction, X.L2.ortho, Wmat, has.weights)
    } else {
      .nmfkc.net.run_once(Y, X, C_or_Cp, maxit, epsilon,
                          X.restriction, C.L1, X.L2.ortho, Wmat, has.weights)
    }
  }

  ## ---- multi-start ----
  best <- NULL
  explicit_X <- is.matrix(X.init) || (is.numeric(X.init) && length(X.init) > 1)
  ## "random" is the legacy default -- kept as a backward-compat alias for
  ## abs(rnorm(N*Q)) * 0.1, since pre-v0.6.8 nmfkc.net() used this form.
  ## Other strings ("kmeans", "kmeansar", "nndsvd", "runif") delegate to
  ## the shared .init_X_method() helper for consistency with nmfkc() /
  ## nmf.ffb().
  for (s in seq_len(nstart)) {
    s_seed <- seed + 7919L * (s - 1L)
    if (explicit_X) {
      X0 <- as.matrix(X.init)
      if (!identical(dim(X0), c(N, Q)))
        stop("X.init must have dimensions (nrow(Y), rank).")
    } else if (identical(X.init, "random")) {
      set.seed(s_seed)
      X0 <- matrix(abs(stats::rnorm(N * Q)) * 0.1, N, Q)
    } else if (is.character(X.init)) {
      ## "kmeans" / "kmeansar" / "nndsvd" / "runif" via the shared helper.
      ## Each restart uses a distinct seed so k-means and runif produce
      ## different candidates across nstart; nndsvdar's additive randomness
      ## also varies.
      X0 <- .init_X_method(X.init, Y, Q, seed = s_seed)
    } else {
      stop("X.init must be one of \"kmeans\", \"kmeansar\", \"kmeans++\", \"nndsvd\", ",
           "\"runif\", \"random\", or a numeric (N x Q) matrix; got ",
           class(X.init)[1], ".")
    }

    if (type == "bi") {
      out <- run_once(X0, diag(Q))
    } else if (type == "signed") {
      if (!is.null(Cp.init) && !is.null(Cn.init)) {
        Cp0 <- as.matrix(Cp.init); Cn0 <- as.matrix(Cn.init)
        if (!isSymmetric(Cp0, tol = 1e-10) || !isSymmetric(Cn0, tol = 1e-10)) {
          warning("nmfkc.net(type='signed'): Cp.init/Cn.init symmetrized via (M + M^T)/2.")
          Cp0 <- (Cp0 + t(Cp0)) / 2
          Cn0 <- (Cn0 + t(Cn0)) / 2
        }
      } else {
        set.seed(s_seed + 1L)
        C0 <- matrix(stats::runif(Q * Q, min = -1, max = 1), Q, Q)
        C0 <- (C0 + t(C0)) / 2       # symmetrize before sign split
        ## The diagonal is within-cluster affinity and is non-negative for any
        ## sensible similarity matrix, so force it positive.  Drawing it from
        ## U(-1, 1) let every entry of the symmetrized C0 come out negative --
        ## probability (1/2)^3 = 1/8 at Q = 2 -- which makes Cp0 identically 0.
        ## C = Cp - Cn is then wholly negative while Y >= 0, the numerator of
        ## the X-step vanishes, and X collapses to all zeros in one iteration
        ## (observed: X == 0, r.squared = NA, iter = 2).  Only the OFF-diagonal
        ## keeps its free sign, which is what "signed" is for: inter-cluster
        ## repulsion.
        diag(C0) <- abs(diag(C0)) + 1e-3
        Cp0 <- pmax(C0, 0); Cn0 <- pmax(-C0, 0)
      }
      out <- run_once(X0, Cp0, Cn0)
    } else {  # tri
      if (!is.null(C.init)) {
        C0 <- as.matrix(C.init)
        if (!identical(dim(C0), c(Q, Q)))
          stop("C.init must have dimensions (rank, rank).")
        if (any(C0 < 0)) stop("C.init must be non-negative for type='tri'.")
        if (!isSymmetric(C0, tol = 1e-10)) {
          warning("nmfkc.net: C.init symmetrized via (C + C^T)/2.")
          C0 <- (C0 + t(C0)) / 2
        }
      } else {
        set.seed(s_seed + 1L)
        C0 <- matrix(abs(stats::rnorm(Q * Q)) * 0.1, Q, Q)
        C0 <- (C0 + t(C0)) / 2       # symmetrize for exact bilateral gradient
      }
      out <- run_once(X0, C0)
    }
    if (is.null(best) || out$objfunc < best$objfunc) best <- out
  }

  ## ---- extract best result ----
  X <- best$X
  objfunc.iter <- best$objfunc.iter
  iter <- best$iter
  if (type == "signed") {
    Cp <- best$Cp; Cn <- best$Cn; C <- Cp - Cn
  } else {
    C <- best$C; Cp <- NULL; Cn <- NULL
  }

  ## ---- centroid reorder ----
  if (Q > 1 && X.restriction != "fixed") {
    idx <- order(as.vector(matrix(seq_len(N) / N, nrow = 1) %*% X))
    X <- X[, idx, drop = FALSE]
    C <- C[idx, idx, drop = FALSE]
    if (!is.null(Cp)) Cp <- Cp[idx, idx, drop = FALSE]
    if (!is.null(Cn)) Cn <- Cn[idx, idx, drop = FALSE]
  }

  ## ---- names ----
  rownames(X) <- rownames(Y)
  colnames(X) <- paste0(prefix, seq_len(Q))
  rownames(C) <- colnames(C) <- paste0(prefix, seq_len(Q))
  if (!is.null(Cp)) { rownames(Cp) <- colnames(Cp) <- paste0(prefix, seq_len(Q)) }
  if (!is.null(Cn)) { rownames(Cn) <- colnames(Cn) <- paste0(prefix, seq_len(Q)) }

  ## ---- reconstruction and fit statistics ----
  Y1hat <- X %*% C %*% t(X)
  resid <- Y - Y1hat
  ## lm()-style weighted least squares (matches compute_obj inside the loop).
  objfunc <- if (has.weights) sum(Wmat * resid^2) else sum(resid^2)
  ## Unified three-variant R^2 (cor^2, uncentered,
  ## row-mean centered), all respecting Y.weights == 0 masking.
  r2_all <- .r.squared.all(Y, Y1hat,
                           Y.weights = if (has.weights) Wmat else NULL)
  r.squared          <- r2_all$r.squared
  r.squared.uncentered     <- r2_all$r.squared.uncentered
  r.squared.centered <- r2_all$r.squared.centered
  mae <- if (has.weights) sum(Wmat * abs(resid)) / max(sum(Wmat), small)
         else mean(abs(resid))
  ## sigma (RMSE) for parity with nmfkc / nmfkc.signed fit objects
  sigma <- if (has.weights) sqrt(sum(Wmat * resid^2) / max(sum(Wmat), small))
           else sqrt(mean(resid^2))

  X.prob <- X / (rowSums(X) + small)
  X.cluster <- apply(X.prob, 1, which.max)

  result <- list(
    call = cl,
    X = X, C = C, Cp = Cp, Cn = Cn,
    XB = Y1hat, Y1hat = Y1hat,          # XB alias for fitted.nmf compatibility
    ## Y ~ X C X', so the "scores" are C X' -- the analogue of B in the other
    ## models.  Without it the inherited predict.nmfkc did x$X %*% x$B on a
    ## NULL and errored with "requires numeric/complex matrix/vector arguments".
    B = C %*% t(X),
    X.prob = X.prob, X.cluster = X.cluster,
    rank = Q, dims = c(N = N),
    type = type,
    objfunc = objfunc, objfunc.iter = objfunc.iter,
    r.squared          = r.squared,
    r.squared.uncentered     = r.squared.uncentered,
    r.squared.centered = r.squared.centered,
    mae = mae,
    sigma = sigma,
    iter = iter,
    ## Convergence bookkeeping, matching the other fitters; the MU loop breaks
    ## on convergence, so reaching maxit means it did not.
    maxit = maxit,
    epsilon = epsilon,
    converged = (iter < maxit),
    runtime = as.numeric((proc.time() - t0)[3]),
    X.restriction = X.restriction
  )
  ## Added only when used, so every other fit keeps its fields.
  if (diag.exclude) result$diag.exclude <- TRUE
  class(result) <- c(paste0("nmfkc.net.", type), "nmfkc.net", "nmfkc", "nmf")
  result
}


## ==============================================================
## Signed: symmetric tri-NMF with signed C = Cp - Cn
## (X >= 0 for soft clustering; C signed for inter-cluster repulsion)
## ==============================================================

.nmfkc.net.signed.run_once <- function(Y, X, Cp, Cn, maxit, epsilon,
                                       X.restriction, X.L2.ortho,
                                       Wmat, has.weights) {
  N <- nrow(Y); Q <- ncol(X)
  small <- 1e-16
  norm_XC <- function(X, Cp, Cn) {
    if (X.restriction %in% c("fixed", "none"))
      return(list(X = X, Cp = Cp, Cn = Cn))
    cs <- colSums(X) + small
    d <- switch(X.restriction,
                colSums   = cs,
                colSqSums = sqrt(colSums(X * X)) + small,
                cs)
    X <- sweep(X, 2, d, "/")
    Cp <- sweep(Cp, 1, d, "*"); Cp <- sweep(Cp, 2, d, "*")
    Cn <- sweep(Cn, 1, d, "*"); Cn <- sweep(Cn, 2, d, "*")
    list(X = X, Cp = Cp, Cn = Cn)
  }
  cc <- norm_XC(X, Cp, Cn); X <- cc$X; Cp <- cc$Cp; Cn <- cc$Cn
  compute_obj <- function(X, Cp, Cn) {
    Yhat <- X %*% (Cp - Cn) %*% t(X)
    ## lm()-style weighted least squares (linear W).
    if (has.weights) sum(Wmat * (Y - Yhat)^2) else sum((Y - Yhat)^2)
  }
  obj_prev <- compute_obj(X, Cp, Cn)
  objfunc.iter <- numeric(maxit)
  iter <- 0L
  if (has.weights) WmatY <- Wmat * Y

  for (iter in seq_len(maxit)) {
    tX <- t(X)
    P <- tX %*% X

    ## ---- Cp, Cn update (Ding sign split) ----
    if (has.weights) {
      Yh_p <- X %*% Cp %*% tX
      Yh_n <- X %*% Cn %*% tX
      G    <- tX %*% WmatY %*% X
      Hp   <- tX %*% (Wmat * Yh_p) %*% X
      Hn   <- tX %*% (Wmat * Yh_n) %*% X
    } else {
      G  <- tX %*% Y %*% X
      Hp <- P %*% Cp %*% P
      Hn <- P %*% Cn %*% P
    }
    Cp <- Cp * (G + Hn) / (Hp + small)
    if (has.weights) {
      Yh_p <- X %*% Cp %*% tX
      Hp   <- tX %*% (Wmat * Yh_p) %*% X
    } else Hp <- P %*% Cp %*% P
    Cn <- Cn * (Hp) / (G + Hn + small)

    ## ---- X update (bilateral + Ding split, exact for symmetric Cp, Cn) ----
    Sp <- Cp + t(Cp); Sn <- Cn + t(Cn)
    Yh_p <- X %*% Cp %*% tX
    Yh_n <- X %*% Cn %*% tX
    if (has.weights) {
      WY   <- WmatY;    WYhp <- Wmat * Yh_p;    WYhn <- Wmat * Yh_n
    } else {
      WY <- Y; WYhp <- Yh_p; WYhn <- Yh_n
    }
    ## X.restriction = "fixed" means the basis is supplied and held; every other
    ## optimizer in the package skips its X-step then.  This one updated X
    ## unconditionally, so "fixed" did not fix anything (measured drift 1.3e-4).
    if (X.restriction != "fixed") {
      num_X <- WY %*% X %*% Sp + WYhp %*% X %*% Sn + WYhn %*% X %*% Sp
      den_X <- WY %*% X %*% Sn + WYhp %*% X %*% Sp + WYhn %*% X %*% Sn
      if (X.L2.ortho > 0) {
        XtX <- crossprod(X); diag(XtX) <- 0
        den_X <- den_X + X.L2.ortho * (X %*% XtX)
      }
      X <- X * (num_X / (den_X + small))
    }

    cc <- norm_XC(X, Cp, Cn); X <- cc$X; Cp <- cc$Cp; Cn <- cc$Cn

    obj_cur <- compute_obj(X, Cp, Cn)
    objfunc.iter[iter] <- obj_cur
    if (iter > 1) {
      rel <- abs(obj_prev - obj_cur) / (abs(obj_prev) + small)
      if (rel < epsilon) break
    }
    obj_prev <- obj_cur
  }
  if (iter == maxit && exists("rel") && rel >= epsilon)
    warning(paste0("maximum iterations (", maxit, ") reached..."))
  list(X = X, Cp = Cp, Cn = Cn, iter = iter,
       objfunc.iter = objfunc.iter[seq_len(iter)],
       objfunc = obj_prev)
}


## Node membership of a network fit (N x Q): A'X with covariates, else X.
.nmfkc.net.nodes <- function(object)
  if (inherits(object, "nmfkc.net.cov")) object$Z else object$X


## ECV: upper-triangle element-wise cross-validation
## ==============================================================

## `idx`: the entries that may be held out (default: the whole upper
## triangle, diagonal included -- the original fold set).
.nmfkc.net.make_uppertri_folds <- function(N, div = 5, seed = 123, idx = NULL) {
  if (!is.null(seed)) set.seed(seed)
  ut_idx <- if (is.null(idx)) which(upper.tri(matrix(0, N, N), diag = TRUE)) else idx
  perm <- sample(ut_idx)
  n <- length(perm)
  chunk <- n %/% div; rem <- n %% div
  folds <- vector("list", div)
  s <- 1L
  for (k in 1:div) {
    sz <- chunk + ifelse(k <= rem, 1L, 0L)
    folds[[k]] <- perm[s:(s + sz - 1L)]
    s <- s + sz
  }
  folds
}

## Mirror a 0/1 mask to be symmetric via AND (upper & lower both retained).
## For general (non-binary) weights use (W + t(W))/2 instead.
.nmfkc.net.mirror_mask <- function(W) W * t(W)

## Folds supplied by the caller (e.g. an earlier $folds, or another
## implementation's split): linear indices into the N x N matrix.  A
## lower-triangle index is read as its upper-triangle mirror.  Every entry
## must be one that can be held out (`cand`), and in one fold only --
## anything else is refused rather than silently dropped.
.nmfkc.net.check_folds <- function(folds, N, cand, diag.exclude) {
  if (!is.list(folds) || length(folds) < 2L)
    stop("nmfkc.net.ecv(): folds must be a list of two or more index vectors ",
         "(as returned in $folds).", call. = FALSE)
  folds <- lapply(folds, function(f) {
    if (!is.numeric(f) || !length(f) || anyNA(f) || any(f != round(f)) ||
        any(f < 1) || any(f > N * N))
      stop("nmfkc.net.ecv(): each fold must hold linear indices between 1 and ",
           "N^2 = ", N * N, ".", call. = FALSE)
    f <- as.integer(f)
    r <- (f - 1L) %% N + 1L; cc <- (f - 1L) %/% N + 1L
    low <- r > cc
    f[low] <- (r[low] - 1L) * N + cc[low]
    unique(f)
  })
  all_idx <- unlist(folds)
  if (anyDuplicated(all_idx))
    stop("nmfkc.net.ecv(): an entry (or its mirror) appears in more than one fold.",
         call. = FALSE)
  bad <- setdiff(all_idx, cand)
  if (length(bad)) {
    on_diag <- if (diag.exclude) sum((bad - 1L) %% N == (bad - 1L) %/% N) else 0L
    stop(sprintf(paste0("nmfkc.net.ecv(): %d fold entr%s cannot be held out",
                        " (%d on the diagonal, which diag.exclude = TRUE leaves out;",
                        " %d unobserved: NA or zero weight)."),
                 length(bad), if (length(bad) == 1L) "y" else "ies", on_diag,
                 length(bad) - on_diag), call. = FALSE)
  }
  folds
}

#' Element-wise cross-validation for nmfkc.net (upper-triangle folds)
#'
#' @description k-fold CV with folds taken over the upper triangle of the
#' symmetric \eqn{Y} (mirrored to the lower triangle) to prevent information
#' leakage through symmetry.  A single entry point covers all three symmetric
#' NMF variants; \code{type} selects the fitting function:
#' \itemize{
#'   \item \code{"tri"} (default): \code{\link{nmfkc.net}} with \eqn{C \ge 0}
#'   \item \code{"bi"}: \code{\link{nmfkc.net}} with \eqn{C = I_Q}
#'   \item \code{"signed"}: \code{\link{nmfkc.net}} with signed \eqn{C = C_{+} - C_{-}}
#' }
#'
#' @param Y Symmetric N x N non-negative matrix.
#' @param rank Integer vector of ranks to evaluate. Default \code{1:3}.
#' @param type Model type: \code{"tri"} (default), \code{"bi"}, or \code{"signed"}.
#' @param ... Passed to the underlying fitter (including the node covariates
#'   \code{A} of \code{\link{nmfkc.net}}); also accepts:
#'   \itemize{
#'     \item \code{nfolds} (default 5; \code{div} alias) and \code{seed}
#'       (default 123).
#'     \item \code{diag.exclude} (default \code{FALSE}): leave the diagonal
#'       out of the folds and out of every fit (see \code{\link{nmfkc.net}}),
#'       for a network without self-loops.  Otherwise its zeros would be
#'       scored as edges to predict.
#'     \item \code{folds}: the folds to use, as a list of linear indices into
#'       \eqn{Y} -- e.g.\ the \code{$folds} of an earlier run, so that two
#'       models are compared on the same split.  A lower-triangle index is
#'       read as its upper-triangle mirror.  An entry in two folds, or one that
#'       cannot be held out (\code{NA}, zero weight, or the diagonal under
#'       \code{diag.exclude}), is an error.  \code{nfolds} is then
#'       \code{length(folds)}.  (Within this function the folds depend only on
#'       \eqn{N}, \code{nfolds}, \code{seed} and the entries that can be held
#'       out, so runs that share these already share their folds.)
#'     \item \code{seeds}: a vector of seeds (overriding \code{seed}), to
#'       repeat the CV over different splits.  Each split refits with its
#'       seed, so the results for seed
#'       \eqn{s} are those of \code{seed = s}.  \code{objfunc}, \code{sigma}
#'       and \code{r.squared.cv} are then averaged over the seeds, with their
#'       spread in \code{objfunc.sd} and \code{r.squared.cv.sd}.  Not with
#'       \code{folds}.
#'     \item \code{pred} (default \code{FALSE}): also return the held-out
#'       predictions (an \eqn{N \times N} array per rank; kept optional
#'       because it is \eqn{N^2} per rank).
#'     \item \code{Y.weights}: as in \code{\link{nmfkc.net}}.  Entries of
#'       weight 0 are never held out, every fit keeps the weights, and the
#'       held-out loss is the weighted mean.  (Before 1.0.0 a
#'       \code{Y.weights} given here was silently replaced by the fold mask.)
#'     \item \code{cores} (\code{getOption("mc.cores", 1L)}) to evaluate the
#'       rank x fold grid in parallel; results are identical to the sequential
#'       run for any \code{cores} (PSOCK cluster on Windows, forking
#'       elsewhere).
#'   }
#'   \code{NA} entries of \eqn{Y} are never held out and stay masked in every
#'   fit (before 1.0.0 they were fitted as zeros and made \code{objfunc}
#'   \code{NA}).
#'
#' @return A list with \code{objfunc}, \code{sigma}, \code{objfunc.fold},
#'   \code{folds}, \code{Q.grid}, \code{type}, and
#'   \describe{
#'     \item{\code{r.squared.cv}}{Held-out \eqn{R^2} per rank, pooled over
#'       the folds: \eqn{1 - \sum (y - \hat y)^2 / \sum (y - \bar y)^2} over
#'       all held-out upper-triangle entries (weighted when \code{Y.weights}
#'       is given).  Unlike the \code{r.squared} of a fit (a squared
#'       correlation), it can be negative.}
#'     \item{\code{pred}}{With \code{pred = TRUE}: \eqn{N \times N \times}
#'       (ranks) array of held-out predictions, mirrored to the lower triangle;
#'       \code{NA} where an entry was never held out.}
#'     \item{\code{diag.exclude}}{\code{TRUE}, present only when used.}
#'     \item{\code{seeds}, \code{objfunc.rep}, \code{objfunc.sd},
#'       \code{r.squared.cv.rep}, \code{r.squared.cv.sd}, \code{folds.rep}}{
#'       Present only with two or more \code{seeds}: the per-seed values
#'       (ranks x seeds), their standard deviations, and each seed's folds.
#'       \code{objfunc.fold}, \code{folds} and \code{pred} are those of the
#'       first seed.}
#'   }
#' @seealso \code{\link{nmfkc.net}}
#' @section Lifecycle:
#' This function is \strong{experimental}. The interface may change in
#' future versions; details are to be described in an upcoming paper.
#'
#' @export
nmfkc.net.ecv <- function(Y, rank = 1:3,
                          type = c("tri", "bi", "signed"), ...) {
  type <- match.arg(type)
  ex <- list(...)
  seed <- if (!is.null(ex$seed)) ex$seed else 123
  seeds <- if (!is.null(ex$seeds)) ex$seeds else seed
  folds.given  <- ex$folds
  diag.exclude <- isTRUE(ex$diag.exclude)
  want.pred    <- isTRUE(ex$pred)
  if (!is.numeric(seeds) || !length(seeds) || anyNA(seeds))
    stop("nmfkc.net.ecv(): seeds must be a numeric vector of seeds.", call. = FALSE)
  if (!is.null(folds.given) && length(seeds) > 1L)
    stop("nmfkc.net.ecv(): seeds draws a new split per seed, so it cannot be ",
         "combined with folds.", call. = FALSE)
  ## Keep our own seeding out of the caller's random stream.
  .rng <- .nmfkc.rng.save(seeds[1])
  on.exit(.nmfkc.rng.restore(.rng), add = TRUE)
  cores <- if (!is.null(ex$cores)) ex$cores else getOption("mc.cores", 1L)
  Y <- as.matrix(Y); N <- nrow(Y)

  ## Entries that can be held out: on the upper triangle (the diagonal too,
  ## unless diag.exclude), observed (not NA) and of positive weight.
  W.user <- ex$Y.weights
  if (!is.null(W.user)) {
    W.user <- as.matrix(W.user)
    if (!all(dim(W.user) == c(N, N))) stop("Y.weights must be N x N.")
    storage.mode(W.user) <- "double"
    if (!isSymmetric(W.user, tol = 1e-10)) W.user <- (W.user + t(W.user)) / 2
    W.user[is.na(W.user)] <- 0
  }
  obs <- !is.na(Y) & !is.na(t(Y))
  if (!is.null(W.user)) obs <- obs & W.user > 0
  if (diag.exclude) diag(obs) <- FALSE
  cand <- which(upper.tri(matrix(0, N, N), diag = TRUE) & obs)
  ## What every fit keeps masked besides its fold: the weights, NA, and the
  ## diagonal under diag.exclude.  NULL when nothing is -- the original path.
  W.base <- if (!is.null(W.user)) W.user * obs
            else if (all(obs)) NULL else obs * 1

  if (!is.null(folds.given)) {
    folds.given <- .nmfkc.net.check_folds(folds.given, N, cand, diag.exclude)
    nf <- if (!is.null(ex$nfolds)) ex$nfolds else ex$div
    if (!is.null(nf) && nf != length(folds.given))
      stop("nmfkc.net.ecv(): nfolds (", nf, ") differs from length(folds) (",
           length(folds.given), ").", call. = FALSE)
    nfolds <- length(folds.given)
  } else {
    nfolds <- if (!is.null(ex$nfolds)) ex$nfolds
              else if (!is.null(ex$div)) ex$div else 5
  }

  fit_args <- ex
  for (nm in c("nfolds", "div", "rank", "type", "cores", "seeds", "folds",
               "pred", "diag.exclude", "Y.weights"))
    fit_args[[nm]] <- NULL

  ## One (rank, fold) cell: refit without the fold, score the held-out entries.
  run_one <- function(q, k, folds, fa) {
    test_ut <- folds[[k]]
    W <- matrix(1, N, N); W[test_ut] <- 0
    W <- .nmfkc.net.mirror_mask(W)
    if (!is.null(W.base)) W <- W.base * W
    fit <- suppressMessages(do.call(nmfkc.net,
             c(list(Y = Y, rank = q, type = type,
                    Y.weights = W, verbose = FALSE), fa)))
    Yhat <- if (is.null(ex$A)) fit$X %*% fit$C %*% t(fit$X) else fit$XB
    e <- Y[test_ut] - Yhat[test_ut]
    if (is.null(W.user)) {
      mse <- mean(e^2); sse <- sum(e^2)
    } else {
      w <- W.user[test_ut]; sse <- sum(w * e^2); mse <- sse / sum(w)
    }
    list(mse = mse, sse = sse, yhat = if (want.pred) Yhat[test_ut])
  }

  ## Pooled held-out R^2 over every entry the folds hold out.
  r2_pooled <- function(folds, sse_total) {
    idx <- unlist(folds); y <- Y[idx]
    if (is.null(W.user)) {
      sst <- sum((y - mean(y))^2)
    } else {
      w <- W.user[idx]; sst <- sum(w * (y - sum(w * y) / sum(w))^2)
    }
    if (is.finite(sst) && sst > 0) 1 - sse_total / sst else NA_real_
  }

  ns <- length(seeds)
  message(sprintf("nmfkc.net ECV (type=%s): %d ranks, %d-fold, upper-triangle%s.",
                  type, length(rank), nfolds,
                  if (ns > 1L) sprintf(", %d seeds", ns) else ""))
  labels <- sprintf("Q=%d", rank)
  ng <- length(rank)
  reps <- lapply(seq_len(ns), function(r) {
    s <- seeds[r]
    folds <- if (!is.null(folds.given)) folds.given
             else .nmfkc.net.make_uppertri_folds(N, div = nfolds, seed = s,
                                                 idx = cand)
    ## Under `seeds` each split also refits with its own seed, so the results
    ## for seed s are those of seed = s.
    fa <- fit_args
    if (!is.null(ex$seeds)) fa$seed <- s
    ## Each (rank, fold) cell is an independent, self-seeded fit. Precompute
    ## the rank x nfolds grid in input order (i outer, k inner -- matching
    ## .ecv.run's consumption order) so the per-rank aggregation and progress
    ## messages below are bit-identical to the sequential run for any `cores`.
    grid <- .nmfkc.parlapply(seq_len(ng * nfolds), function(t) {
      i <- (t - 1L) %/% nfolds + 1L
      k <- (t - 1L) %%  nfolds + 1L
      run_one(rank[i], k, folds, fa)
    }, cores = if (ng * nfolds > 1L) cores else 1L)
    cv <- .ecv.run(labels, nfolds,
                   run_one = function(i, k) grid[[(i - 1L) * nfolds + k]]$mse,
                   progress = function(i, o, sg)
                     message(sprintf("  %sQ=%d: MSE=%.6f, sigma=%.4f",
                                     if (ns > 1L) sprintf("seed=%s ", s) else "",
                                     rank[i], o, sg)))
    r2 <- vapply(seq_len(ng), function(i)
      r2_pooled(folds, sum(vapply(seq_len(nfolds), function(k)
        grid[[(i - 1L) * nfolds + k]]$sse, numeric(1)))), numeric(1))
    pred <- NULL
    if (want.pred) {
      pred <- array(NA_real_, c(N, N, ng),
                    dimnames = list(rownames(Y), colnames(Y), labels))
      for (i in seq_len(ng)) {
        P <- matrix(NA_real_, N, N)
        for (k in seq_len(nfolds)) P[folds[[k]]] <- grid[[(i - 1L) * nfolds + k]]$yhat
        lt <- lower.tri(P); P[lt] <- t(P)[lt]
        pred[, , i] <- P
      }
    }
    list(cv = cv, folds = folds, r2 = stats::setNames(r2, labels), pred = pred)
  })

  first <- reps[[1]]
  cls <- if (type == "signed")
           c("nmfkc.net.signed.ecv", "nmfkc.net.ecv", "nmfkc.ecv")
         else
           c("nmfkc.net.ecv", "nmfkc.ecv")
  if (ns == 1L) {
    out <- list(objfunc = first$cv$objfunc, sigma = first$cv$sigma,
                rank = rank, nfolds = nfolds,
                objfunc.fold = first$cv$objfunc.fold, folds = first$folds,
                Q.grid = rank, type = type,
                r.squared.cv = first$r2)
  } else {
    seed_lab <- paste0("seed=", seeds)
    obj.rep <- matrix(vapply(reps, function(z) z$cv$objfunc, numeric(ng)), ng, ns,
                      dimnames = list(labels, seed_lab))
    r2.rep  <- matrix(vapply(reps, function(z) z$r2, numeric(ng)), ng, ns,
                      dimnames = list(labels, seed_lab))
    obj <- rowMeans(obj.rep)
    out <- list(objfunc = obj,
                sigma = ifelse(is.finite(obj) & obj >= 0, sqrt(obj), NA_real_),
                rank = rank, nfolds = nfolds,
                objfunc.fold = first$cv$objfunc.fold, folds = first$folds,
                Q.grid = rank, type = type,
                r.squared.cv = rowMeans(r2.rep),
                seeds = seeds,
                objfunc.rep = obj.rep,
                objfunc.sd = apply(obj.rep, 1, stats::sd),
                r.squared.cv.rep = r2.rep,
                r.squared.cv.sd = apply(r2.rep, 1, stats::sd),
                folds.rep = lapply(reps, function(z) z$folds))
  }
  if (want.pred) out$pred <- first$pred
  if (diag.exclude) out$diag.exclude <- TRUE
  structure(out, class = cls)
}


#' @title Rank selection for nmfkc.net (concise diagnostics)
#' @description
#' Fits \code{\link{nmfkc.net}} across a range of ranks and reports the
#' three rank-selection criteria -- \code{r.squared}, the effective rank
#' (utilization), and the element-wise CV error \code{sigma.ecv} -- with
#' the same concise diagnostics plot as \code{\link{nmfkc.rank}}.
#' @param Y Symmetric (network) observation matrix.
#' @param rank Integer vector of ranks to evaluate.
#' @param type One of \code{"tri"}, \code{"bi"}, \code{"signed"}.
#' @param detail \code{"full"} (default) also runs element-wise CV
#'   (\code{sigma.ecv}); \code{"fast"} skips it (plots r.squared and
#'   eff.rank only, and recommends the R-squared elbow).
#' @param plot Logical; draw the diagnostics plot (default \code{TRUE}).
#' @param ... Passed on to \code{\link{nmfkc.net}} and
#'   \code{\link{nmfkc.net.ecv}} (e.g.\ \code{A}, \code{nstart}, \code{maxit},
#'   \code{nfolds}, \code{seed}).  Also accepts \code{cores}
#'   (\code{getOption("mc.cores", 1L)}) to fit the per-rank models (and the
#'   ECV grid) in parallel; results are identical for any \code{cores}
#'   (PSOCK cluster on Windows, forking elsewhere).
#' @return A list with \code{rank.best} (ECV minimum, or the R-squared
#'   elbow under \code{detail = "fast"}) and \code{criteria} (data
#'   frame: \code{rank}, \code{effective.rank}, \code{effective.rank.ratio},
#'   \code{r.squared}, \code{sigma.ecv}).
#' @seealso \code{\link{nmfkc.net}}, \code{\link{nmfkc.net.ecv}},
#'   \code{\link{nmfkc.net.consensus}}, \code{\link{nmfkc.rank}}
#' @references
#' Roy, O., & Vetterli, M. (2007).  The effective rank: A measure of
#' effective dimensionality.  \emph{Proc. EUSIPCO}, 606--610.
#' (\code{effective.rank})
#' Wold, S. (1978).  Cross-validatory estimation of the number of
#' components in factor and principal components models.
#' \emph{Technometrics}, 20(4), 397--405. (\code{sigma.ecv})
#' @export
#' @examples
#' \donttest{
#' Y <- matrix(c(0,1,1,0,0,0, 1,0,1,0,0,0, 1,1,0,1,0,0,
#'               0,0,1,0,1,1, 0,0,0,1,0,1, 0,0,0,1,1,0), 6, 6)
#' nmfkc.net.rank(Y, rank = 1:3, type = "tri", nstart = 5, nfolds = 3)
#' }
nmfkc.net.rank <- function(Y, rank = 1:5, type = c("tri", "bi", "signed"),
                           detail = c("full", "fast"), plot = TRUE, ...) {
  type <- match.arg(type); detail <- match.arg(detail)
  Y <- as.matrix(Y)
  dots <- list(...)
  cores <- if (!is.null(dots$cores)) dots$cores else getOption("mc.cores", 1L)
  net_args <- dots; net_args$cores <- NULL
  ## Each rank's nmfkc.net fit is independent and self-seeds (default 123);
  ## .nmfkc.parlapply preserves input order so (rs, er) are identical to the
  ## sequential loop for any `cores`.
  per_rank <- .nmfkc.parlapply(seq_along(rank), function(i) {
    f <- suppressMessages(do.call(nmfkc.net,
           c(list(Y = Y, rank = rank[i], type = type, verbose = FALSE),
             net_args)))
    list(rs = f$r.squared, er = .effective.rank(t(.nmfkc.net.nodes(f))))
  }, cores = if (length(rank) > 1L) cores else 1L)
  rs <- vapply(per_rank, function(z) z$rs, numeric(1))
  er <- vapply(per_rank, function(z) z$er, numeric(1))
  ecv <- if (detail == "full")
    suppressMessages(do.call(nmfkc.net.ecv,
      c(list(Y = Y, rank = rank, type = type, cores = cores), net_args)))$sigma
    else rep(NA_real_, length(rank))
  criteria <- data.frame(rank = rank, effective.rank = er,
                         effective.rank.ratio = er / rank,
                         r.squared = rs, sigma.ecv = as.numeric(ecv))
  .rank.finish(criteria, plot = plot,
               main = sprintf("nmfkc.net rank selection (type=%s)", type))
}


## ==============================================================
## Summary methods for nmfkc.net and nmfkc.net.signed
## (Format unified with print.summary.nmfkc)
## ==============================================================

#' Summary method for nmfkc.net objects
#' @param object An \code{nmfkc.net} object.
#' @param ... Unused.
#' @return An object of class \code{"summary.nmfkc.net"}.
#' @seealso \code{\link{nmfkc.net}}
#' @export
summary.nmfkc.net <- function(object, ...) {
  N <- object$dims["N"]; Q <- object$rank
  small <- 1e-16
  cov <- inherits(object, "nmfkc.net.cov")
  K <- if (cov) object$dims["K"] else N
  dims_str <- if (cov)
    sprintf("Y(%d,%d)~A'(%d,%d)X(%d,%d)C(%d,%d)X'A", N, N, N, K, K, Q, Q, Q)
  else sprintf("Y(%d,%d)~X(%d,%d)C(%d,%d)X'", N, N, N, Q, Q, Q)
  ZX <- .nmfkc.net.nodes(object)

  ans <- list(
    call = object$call,
    dims = dims_str,
    rank = Q,
    type = if (!is.null(object$type)) object$type else "tri",
    iter = object$iter,
    runtime = sprintf("%.2fsec", object$runtime),

    objfunc   = object$objfunc,
    r.squared          = object$r.squared,
    r.squared.uncentered     = object$r.squared.uncentered,
    r.squared.centered = object$r.squared.centered,
    mae       = object$mae,
    ## Effective rank over the Q factors' membership across the N nodes
    ## (X -- with covariates A'X -- is N x Q, so transpose to factors x nodes).
    effective.rank = .effective.rank(t(ZX)),

    X.sparsity      = mean(object$X  < 1e-4),
    C.sparsity      = mean(abs(object$C) < 1e-4),

    X.range = range(object$X),
    C.range = range(object$C),
    X.cluster.counts = table(if (cov) object$Z.cluster else object$X.cluster)
  )
  if (cov) {
    ans$covariates <- TRUE
    ans$sigma <- object$sigma
    ans$r.squared.overall <- object$r.squared.overall
  }
  class(ans) <- "summary.nmfkc.net"
  ans
}

#' Print method for summary.nmfkc.net objects
#' @param x An object of class \code{"summary.nmfkc.net"}.
#' @param digits Minimum number of significant digits.
#' @param ... Unused.
#' @return Invisible \code{x}.
#' @seealso \code{\link{summary.nmfkc.net}}
#' @export
print.summary.nmfkc.net <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nCall:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")

  cat("Dimensions:", x$dims, "\n")
  cat("Rank (Q):   ", x$rank, "\n")
  cat("Type:       ", x$type, "\n")
  cat("Runtime:    ", x$runtime, "\n")
  .print.convergence(x)

  .print.fit.statistics(x, digits = digits)
  if (!is.null(x$r.squared.overall))
    cat(sprintf("  %-24s %s\n", "R-squared (1 - SSE/SST):",
                format(x$r.squared.overall, digits = digits)))

  .print.structure.diagnostics(
    sparsity = c("Basis (X)" = x$X.sparsity, "C" = x$C.sparsity))
  cat(sprintf("  %-24s [%.3g, %.3g]\n", "X range:", x$X.range[1], x$X.range[2]))
  cat(sprintf("  %-24s [%.3g, %.3g]\n", "C range:", x$C.range[1], x$C.range[2]))

  cat("\nCluster sizes (hard assignment by argmax of ",
      if (isTRUE(x$covariates)) "A'X" else "X", "):\n  ", sep = "")
  print(x$X.cluster.counts)
  cat("\n")
  invisible(x)
}

#' Summary method for nmfkc.net.signed objects
#' @param object An \code{nmfkc.net.signed} object.
#' @param ... Unused.
#' @return An object of class \code{"summary.nmfkc.net.signed"}.
#' @seealso \code{\link{nmfkc.net}}
#' @export
summary.nmfkc.net.signed <- function(object, ...) {
  ans <- summary.nmfkc.net(object, ...)
  ans$Cp.range <- range(object$Cp)
  ans$Cn.range <- range(object$Cn)
  ans$neg.frac <- sum(pmax(-object$C, 0)) / (sum(abs(object$C)) + 1e-16)
  class(ans) <- c("summary.nmfkc.net.signed", "summary.nmfkc.net")
  ans
}

#' Print method for summary.nmfkc.net.signed objects
#' @param x An object of class \code{"summary.nmfkc.net.signed"}.
#' @param digits Minimum number of significant digits.
#' @param ... Unused.
#' @return Invisible \code{x}.
#' @seealso \code{\link{summary.nmfkc.net.signed}}
#' @export
print.summary.nmfkc.net.signed <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nCall:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")

  cat("Dimensions:", x$dims, "\n")
  cat("Rank (Q):   ", x$rank, "\n")
  cat("Type:       ", "signed (C = Cp - Cn)\n")
  cat("Runtime:    ", x$runtime, "\n")
  .print.convergence(x)

  .print.fit.statistics(x, digits = digits)

  .print.structure.diagnostics(
    sparsity = c("Basis (X)" = x$X.sparsity, "C" = x$C.sparsity))
  cat(sprintf("  %-24s [%.3g, %.3g]\n", "X range:",  x$X.range[1],  x$X.range[2]))
  cat(sprintf("  %-24s [%.3g, %.3g]\n", "Cp range:", x$Cp.range[1], x$Cp.range[2]))
  cat(sprintf("  %-24s [%.3g, %.3g]\n", "Cn range:", x$Cn.range[1], x$Cn.range[2]))
  cat(sprintf("  %-24s [%.3g, %.3g]\n", "C range:",  x$C.range[1],  x$C.range[2]))
  cat(sprintf("  %-24s %.1f%% (of sum |C|)\n", "Negative mass:", 100 * x$neg.frac))

  cat("\nCluster sizes (hard assignment by argmax of X):\n  ")
  print(x$X.cluster.counts)
  cat("\n")
  invisible(x)
}
