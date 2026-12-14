# rosenblatt.R -- Rosenblatt transform of a Gaussian mixture and its inverse.
#
# For a mixture g on R^d and a coordinate order, coordinate j maps to its
# conditional CDF given the coordinates before it. With the lower Cholesky
# factor L_k of each component covariance taken in that order and
# z_k = L_k^{-1} (x - mu_k), the conditional of coordinate j under component k
# is normal with standardised residual z_kj, so
#   U_j = sum_k w_kj Phi(z_kj),
#   log w_kj = log pi_k + sum_{i < j} (log phi(z_ki) - log L_k,ii) + const.
# The inverse solves one monotone one-dimensional mixture CDF per coordinate.
#
# Rosenblatt (1952) <doi:10.1214/aoms/1177729394>.

#' Rosenblatt transform of a Gaussian mixture
#'
#' Maps points to the unit cube by the Rosenblatt transform of a Gaussian
#' mixture, and maps points of the unit cube back. Each coordinate is replaced
#' by its conditional distribution function given the coordinates before it in
#' `order`. When `x` is drawn from `g`, the transformed coordinates are
#' independent and uniform on `(0, 1)`, so the transform of held-out data is a
#' multivariate probability integral transform for checking a fitted mixture.
#'
#' The conditional distribution of each coordinate is again a Gaussian mixture,
#' with weights updated by the coordinates already seen, and is computed in
#' closed form from the Cholesky factor of each component covariance. The cost
#' is \eqn{O(n K d^2)} for `n` points, `K` components and `d` dimensions. The
#' inverse solves one one-dimensional root per point and coordinate, in
#' whichever tail holds the smaller probability.
#'
#' The transform depends on `order`: a different order gives different
#' uniforms, each set independent and uniform when `x` is drawn from `g`. In
#' one dimension `gmm_rosenblatt()` equals [pgmm()] and
#' `gmm_rosenblatt_inverse()` equals [qgmm()].
#'
#' Probabilities are held in double precision, so a conditional probability
#' within about \eqn{10^{-16}} of 1 is stored as exactly 1. For a normal
#' component this happens about 8 standard deviations into the upper tail;
#' `gmm_rosenblatt_inverse()` refuses such a value, and points a few standard
#' deviations short of it come back with less accuracy. With
#' `lower.tail = FALSE` both functions work with the conditional survival
#' functions \eqn{1 - U_j} instead, which keep full precision in the upper
#' tail and lose it in the lower tail. For a normal-scores check of points in
#' the upper tail, compute `qnorm(v, lower.tail = FALSE)` from
#' `v <- gmm_rosenblatt(x, g, lower.tail = FALSE)`.
#'
#' @param x A numeric matrix with one observation per row and `d` columns, or a
#'   length-`d` numeric vector treated as one observation. Values must be
#'   finite.
#' @param u A numeric matrix or length-`d` vector in the same layout as `x`,
#'   with every value strictly inside `(0, 1)`.
#' @param g A [gmm] (or [gmm_fit]) object in dimension `d`.
#' @param order A permutation of `1:d` giving the order in which coordinates
#'   are conditioned on, or `NULL` (the default) for `1:d`.
#' @param lower.tail If `TRUE` (the default), the conditional distribution
#'   functions \eqn{U_j}; if `FALSE`, the conditional survival functions
#'   \eqn{1 - U_j}, for `gmm_rosenblatt()` to return and for
#'   `gmm_rosenblatt_inverse()` to accept in `u`.
#'
#' @returns A numeric matrix with the same dimensions as the input. Column `i`
#'   refers to coordinate `i` whatever `order` is: for `gmm_rosenblatt()` it
#'   holds the conditional distribution function (or, with
#'   `lower.tail = FALSE`, the survival function) of coordinate `i` given the
#'   coordinates that precede it in `order`.
#'
#' @references Rosenblatt, M. (1952) Remarks on a multivariate transformation.
#'   *The Annals of Mathematical Statistics* 23(3), 470--472.
#'   \doi{10.1214/aoms/1177729394}
#'
#'   Diebold, F. X., Hahn, J. and Tay, A. S. (1999) Multivariate density
#'   forecast evaluation and calibration in financial risk management:
#'   high-frequency returns on foreign exchange. *Review of Economics and
#'   Statistics* 81(4), 661--673. \doi{10.1162/003465399558526}
#' @family ops
#' @export
#' @examples
#' g <- gmm(weights = c(0.5, 0.5),
#'          means = list(c(-1, 0), c(1, 1)),
#'          covariances = list(diag(2), matrix(c(1, 0.6, 0.6, 1), 2)))
#' x <- rgmm(500L, g)
#' u <- gmm_rosenblatt(x, g)
#' ## Independent uniforms when x comes from g.
#' round(colMeans(u), 2)
#' round(cor(u)[1, 2], 2)
#'
#' ## Back to the original scale.
#' max(abs(gmm_rosenblatt_inverse(u, g) - x))
gmm_rosenblatt <- function(x, g, order = NULL, lower.tail = TRUE) {
  .check_gmm_rosenblatt(g)
  d <- gmm_dim(g)
  x <- as_input_matrix(x, d)
  if (!is.numeric(x) || any(!is.finite(x))) {
    cli::cli_abort("`x` must contain only finite numbers.")
  }
  o <- .check_rosenblatt_order(order, d)
  lower <- isTRUE(lower.tail)
  n <- nrow(x)
  K <- gmm_n_components(g)

  # Standardised residuals per component, in the chosen order ---------------
  parts <- lapply(seq_len(K), function(k) {
    L <- t(chol(g@covariances[[k]][o, o, drop = FALSE]))
    z <- t(forwardsolve(L, t(x[, o, drop = FALSE]) - g@means[[k]][o]))
    list(z = matrix(z, nrow = n), log_diag = log(diag(L)))
  })

  # Accumulate conditional weights coordinate by coordinate -----------------
  log_w <- matrix(log(g@weights), nrow = n, ncol = K, byrow = TRUE)
  u <- matrix(0, nrow = n, ncol = d, dimnames = dimnames(x))
  for (j in seq_len(d)) {
    w <- exp(log_w - logsumexp_rows(log_w))
    cdf <- matrix(vapply(parts, function(p) {
      stats::pnorm(p$z[, j], lower.tail = lower)
    }, numeric(n)), nrow = n)
    u[, o[j]] <- rowSums(w * cdf)
    log_w <- log_w + matrix(vapply(parts, function(p) {
      stats::dnorm(p$z[, j], log = TRUE) - p$log_diag[j]
    }, numeric(n)), nrow = n)
  }
  u
}

#' @rdname gmm_rosenblatt
#' @export
gmm_rosenblatt_inverse <- function(u, g, order = NULL, lower.tail = TRUE) {
  .check_gmm_rosenblatt(g)
  d <- gmm_dim(g)
  u <- as_input_matrix(u, d)
  if (!is.numeric(u) || anyNA(u) || any(u <= 0) || any(u >= 1)) {
    cli::cli_abort("`u` must contain probabilities strictly inside (0, 1).")
  }
  o <- .check_rosenblatt_order(order, d)
  lower <- isTRUE(lower.tail)
  n <- nrow(u)
  K <- gmm_n_components(g)
  chols <- lapply(seq_len(K), function(k) {
    t(chol(g@covariances[[k]][o, o, drop = FALSE]))
  })
  mus <- lapply(seq_len(K), function(k) g@means[[k]][o])

  # Solve coordinate by coordinate, carrying residuals and weights ----------
  z <- lapply(seq_len(K), function(k) matrix(0, nrow = n, ncol = d))
  log_w <- matrix(log(g@weights), nrow = n, ncol = K, byrow = TRUE)
  x <- matrix(0, nrow = n, ncol = d, dimnames = dimnames(u))
  for (j in seq_len(d)) {
    w <- exp(log_w - logsumexp_rows(log_w))
    prev <- seq_len(j - 1L)
    m <- matrix(vapply(seq_len(K), function(k) {
      mus[[k]][j] + drop(z[[k]][, prev, drop = FALSE] %*% chols[[k]][j, prev])
    }, numeric(n)), nrow = n)
    s <- vapply(chols, function(L) L[j, j], numeric(1L))
    xj <- vapply(seq_len(n), function(i) {
      .qmix_1d(u[i, o[j]], w[i, ], m[i, ], s, lower.tail = lower)
    }, numeric(1L))
    x[, o[j]] <- xj
    for (k in seq_len(K)) {
      z[[k]][, j] <- (xj - m[, k]) / s[k]
      log_w[, k] <- log_w[, k] + stats::dnorm(z[[k]][, j], log = TRUE) -
        log(s[k])
    }
  }
  x
}

#' Quantile of a one-dimensional mixture given its weights, means and sds
#'
#' @noRd
#' @keywords internal
.qmix_1d <- function(p, w, m, s, lower.tail = TRUE) {
  ## Solve in the tail that holds the smaller probability, where pnorm() keeps
  ## full relative precision. 1 - p is exact for p > 0.5.
  if (p > 0.5) {
    p <- 1 - p
    lower.tail <- !lower.tail
  }
  ## Each component probability is on one side of p at the smallest component
  ## quantile and on the other at the largest, so the root lies between them.
  q <- stats::qnorm(p, mean = m, sd = s, lower.tail = lower.tail)
  lo <- min(q)
  hi <- max(q)
  if (hi <= lo) return(lo)
  sgn <- if (lower.tail) 1 else -1
  f <- function(t) {
    sgn * (sum(w * stats::pnorm(t, mean = m, sd = s, lower.tail = lower.tail)) - p)
  }
  f_lo <- f(lo)
  f_hi <- f(hi)
  ## In exact arithmetic f(lo) <= 0 <= f(hi). Rounding can reverse a sign when
  ## one conditional weight is 1 to machine precision; the root is then the
  ## endpoint itself.
  if (f_lo >= 0) return(lo)
  if (f_hi <= 0) return(hi)
  stats::uniroot(f, lower = lo, upper = hi, f.lower = f_lo, f.upper = f_hi,
                 tol = 1e-12)$root
}

#' Check that `g` is a gmm for the Rosenblatt transform
#'
#' @noRd
#' @keywords internal
.check_gmm_rosenblatt <- function(g) {
  if (!S7::S7_inherits(g, gmm)) {
    cli::cli_abort("`g` must be a {.cls gmm} object.")
  }
  invisible(g)
}

#' Check `order` and return it as an integer permutation of 1:d
#'
#' @noRd
#' @keywords internal
.check_rosenblatt_order <- function(order, d) {
  if (is.null(order)) return(seq_len(d))
  if (!is.numeric(order) || length(order) != d || anyNA(order) ||
      any(order != round(order)) || !setequal(order, seq_len(d))) {
    cli::cli_abort("`order` must be a permutation of {.val 1}:{.val {d}}.")
  }
  as.integer(order)
}

