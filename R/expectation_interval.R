# expectation_interval.R -- Interval for an expectation under the target, centred
# at the expectation under a fitted Gaussian-mixture proxy.
#
# The half-width is the sum of four terms: an approximation term (a divergence
# bound times the residual of h after least squares on the span of the fit's
# responsibility-weighted moment functions), a sampling term, the distance of
# the fit from an EM fixed point, and the Monte Carlo error of the integral
# under the fit. Nearest-neighbour entropy after Kozachenko and Leonenko (1987).

#' Interval for an expectation under the target from a fitted proxy
#'
#' Returns the expectation of a function `h` under a fitted mixture
#' \eqn{\hat g}, with an interval for its expectation under the target
#' \eqn{f} that the mixture was fitted to. The half-width is the sum of four
#' terms, each reported.
#'
#' Let \eqn{r_1, \dots, r_K} be the responsibilities of the fitted mixture
#' and \eqn{S} the linear span of the functions \eqn{r_k(x)},
#' \eqn{r_k(x) x_i} and \eqn{r_k(x) x_i x_j}. Let \eqn{P} be the empirical
#' measure of the sample (regime `"sample"`) or the self-normalised
#' importance batch of the fit (regime `"kld"`), let \eqn{s} be the
#' least-squares fit of `h` in \eqn{S} under \eqn{(P + \hat g)/2}, and let
#' \eqn{u = h - s}. The error of the estimate splits as
#' \deqn{E_{\hat g} h - E_f h = (E_{\hat g} u - E_f u) + (P s - E_f s) +
#'   (E_{\hat g} s - P s),}
#' and the four terms of the half-width bound these pieces:
#'
#' * `approximation`: \eqn{D (P u^2 + E_{\hat g} u^2)^{1/2}} with
#'   \eqn{D = 2^{1/2} \min\{\mathrm{KL}^{1/2}, 1\}}. This is the inequality
#'   \eqn{|E_f u - E_{\hat g} u| \le D (E_f u^2 + E_{\hat g} u^2)^{1/2}} of
#'   Reeves and Pfister (2019, Lemma 31), with \eqn{E_f u^2} replaced by
#'   \eqn{P u^2}. Dashti and Stuart (2017, Lemma 21) state it with the
#'   Hellinger distance, defined with the factor 1/2 as in [hellinger_mc()]:
#'   \eqn{D} bounds twice that distance. For a sample fit the
#'   Kullback-Leibler divergence is estimated from the sample by the
#'   Kozachenko-Leonenko nearest-neighbour entropy (k = 5) with a correction
#'   for the number of fitted parameters, and set to zero when the estimate is
#'   negative. For a `"kld"` fit it is the held-out estimate stored in the fit
#'   plus `z` standard errors; the sample-fit estimate carries no such
#'   allowance.
#' * `sampling`: `z` standard errors of \eqn{P s}.
#' * `em_defect`: \eqn{|E_{\hat g} s - P s|}. EM matches these moments at a
#'   fixed point, so the term is near zero for a converged fit and positive
#'   when EM stopped at its iteration limit.
#' * `integration`: `z` Monte Carlo standard errors of \eqn{E_{\hat g} u},
#'   from `n_draws` draws of the fit.
#'
#' Here `z` is the normal quantile for `level`. The estimate is
#' \eqn{E_{\hat g} s}, which has a closed form because \eqn{\hat g r_k} is a
#' weighted Gaussian density, plus the Monte Carlo average of \eqn{u} over the
#' draws, so it is itself a Monte Carlo estimate of \eqn{E_{\hat g} h}. The
#' term `approximation` is zero when `h` lies in \eqn{S}, as the mean and the
#' second moments do.
#'
#' @section When the interval can fail:
#' The interval is not a guaranteed bound. The sampling term is a normal
#' approximation, and \eqn{P u^2} and the divergence are estimates. The
#' inequality needs \eqn{E_f h^2 < \infty}, and the normal approximation
#' needs the tails of `h` under \eqn{f} to be light enough for the sample
#' size. For a bounded `h` this holds. For an unbounded `h` on a target
#' with heavy tails, the coverage can fall well
#' below `level`, and the sample cannot reveal it: a mixture fitted to the
#' sample reproduces its tails over the range observed. In a simulation with a
#' Student t target on 5 degrees of freedom, 2000 points and
#' \eqn{h(x) = x^4}, whose second moment under the target is infinite, 58% of
#' the nominal 95% intervals covered \eqn{E_f h}.
#'
#' In regime `"kld"` the measure \eqn{P} is the importance batch, so the
#' interval is only as good as that batch. A batch that missed part of the
#' target's mass, for example a distant mode, gives an interval that can be
#' narrow and wrong. The held-out divergence of such a fit is then usually
#' large, and the function warns (class `proxymix_interval_unreliable`) when it
#' exceeds 0.3 nats, the level at which [gmm_fit_quality()] flags a fit. A fit
#' that [fit_kld_em()] marked as degenerate, for example because its held-out
#' divergence is clearly negative, is refused with an error. Neither check can
#' be relied on: the held-out draws come from the same
#' proposal, so a mode the proposal never reaches is missed by both. In a
#' simulation with 3% of the mass ten standard deviations from the rest, the
#' warning fired in about half of the runs whose intervals missed. A proposal
#' that covers the whole support of the target is the only safeguard. Fits
#' made with `adapt = "pmc"` use their final batch, and covered as often as
#' fits without it in the same simulations. A direct importance-sampling
#' estimate of \eqn{E_f h} from the same
#' batch is typically several times narrower; the interval here describes the
#' proxy itself.
#'
#' When `h` takes a single value on the sample (or batch) and on all the
#' draws, as the indicator of a rare event can, the four terms are zero and
#' the data carry no information on where else `h` varies. `conf.low`,
#' `conf.high` and `half_width` are then `NA`, with a warning of the same
#' class.
#'
#' @section Computation:
#' The nearest-neighbour step costs order \eqn{n^2} operations when the
#' dimension exceeds one, and the entropy estimate degrades as the dimension
#' grows. Repeated sample points, as in rounded data, leave the
#' nearest-neighbour entropy undefined. The divergence is then estimated from
#' a copy of the sample in which each coordinate moves by a uniform amount
#' within half its recording step, taken as the smallest gap between its
#' distinct values; a message says so. The copy is drawn with the same `seed` as
#' the draws from the fit.
#'
#' A discrete column has no density, so the divergence from the fit is not
#' defined. `divergence` is then `NA`, \eqn{D} takes its largest value
#' \eqn{2^{1/2}}, and a warning of class `proxymix_discrete_columns` says so.
#' The intervals can be wide. A column with repeated values counts as discrete
#' when it has at most ten distinct ones, or when a component of the fit is
#' narrower on it than a value spread evenly over one recording step.
#'
#' @param fit A [gmm_fit] from regime `"sample"` ([fit_em_samples()]) or
#'   regime `"kld"` ([fit_kld_em()]). A `"kld"` fit must carry a held-out
#'   divergence, so it must have been fitted with `validation_size > 0`.
#' @param h A function, or a named list of functions. Each takes a numeric
#'   matrix with one point per row and returns a finite numeric vector with
#'   one value per row.
#' @param level Coverage level of the interval, a single number in (0, 1).
#'   Default `0.95`.
#' @param n_draws Number of draws from the fit used for the integrals under
#'   \eqn{\hat g}. Default `50000L`.
#' @param seed Optional integer seed for the draws from the fit.
#'
#' @returns A data frame with one row per function in `h`: `term`,
#'   `estimate` (a Monte Carlo estimate of \eqn{E_{\hat g} h}), `conf.low`,
#'   `conf.high`, `half_width`, the four terms `approximation`, `sampling`,
#'   `em_defect` and `integration`, `divergence` (the Kullback-Leibler value
#'   used in `approximation`, `NA` for a sample with a discrete column) and
#'   `divergence_source`.
#' @references
#' Dashti, M. and Stuart, A. M. (2017). The Bayesian approach to inverse
#' problems. In R. Ghanem, D. Higdon and H. Owhadi (Eds.), *Handbook of
#' Uncertainty Quantification*, 311--428. Springer.
#' \doi{10.1007/978-3-319-12385-1_7}
#'
#' Hoek, J. van der and Elliott, R. J. (2024). Mixtures of multivariate
#' Gaussians. *Stochastic Analysis and Applications*, 42(4), 737--752.
#' \doi{10.1080/07362994.2024.2372605}
#'
#' Kozachenko, L. F. and Leonenko, N. N. (1987). Sample estimate of the
#' entropy of a random vector. *Problems of Information Transmission*,
#' 23(2), 95--101.
#'
#' Reeves, G. and Pfister, H. D. (2019). The replica-symmetric prediction for
#' random linear estimation with Gaussian matrices is exact. *IEEE
#' Transactions on Information Theory*, 65(4), 2252--2283.
#' \doi{10.1109/TIT.2019.2891664}
#' @family diagnostics
#' @export
#' @examples
#' set.seed(1)
#' x <- matrix(stats::rexp(2000L) - stats::rexp(2000L), ncol = 1L)
#' fit <- fit_em_samples(gmm_target_from_samples(x), N = 3L, seed = 1L)
#' proxy_expectation_interval(
#'   fit,
#'   list(sin = function(x) sin(x[, 1L]), logistic = function(x) plogis(2 * x[, 1L])),
#'   n_draws = 20000L,
#'   seed = 2L
#' )
proxy_expectation_interval <- function(
  fit,
  h,
  level = 0.95,
  n_draws = 50000L,
  seed = NULL
) {
  .check_bound_fit(fit)
  h_list <- .check_bound_h(h)
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
        level <= 0 || level >= 1) {
    cli::cli_abort("`level` must be a single number strictly inside (0, 1).")
  }
  if (!is.numeric(n_draws) || length(n_draws) != 1L || is.na(n_draws) ||
        n_draws < 100L) {
    cli::cli_abort("`n_draws` must be a single integer of at least 100.")
  }
  n_draws <- as.integer(n_draws)
  z <- stats::qnorm(1 - (1 - level) / 2)

  # Measure P: the sample or the importance batch ----------------------------

  if (fit@regime == "sample") {
    x <- as.matrix(fit@target@samples)
    a <- rep(1 / nrow(x), nrow(x))
  } else {
    x <- fit@diagnostics$is_sample
    lw <- fit@diagnostics$is_log_weights
    a <- exp(lw - max(lw))
    a <- a / sum(a)
  }
  n <- nrow(x)
  p <- ncol(x)
  K <- gmm_n_components(fit)

  # Responsibilities and moment basis at the sample and at draws from the fit -

  ## Draws from the fit, then (sample regime, repeated points only) a copy of
  ## the sample spread over its rounding cells for the entropy estimate.
  rand <- function() {
    y <- rgmm(n_draws, fit)
    if (fit@regime != "sample") return(list(y = y))
    step <- .recording_step(x)
    discrete <- .is_discrete_column(x, step, fit)
    spread <- if (!any(discrete) && anyDuplicated(x) > 0L) {
      .dequantise(x, step)
    }
    list(y = y, discrete = discrete, spread = spread)
  }
  rd <- if (is.null(seed)) rand() else withr::with_seed(seed, rand())
  y <- rd$y
  parts_x <- gmm_log_unnorm(x, fit@weights, fit@means, fit@covariances)
  lg_x <- logsumexp_rows(parts_x)
  parts_y <- gmm_log_unnorm(y, fit@weights, fit@means, fit@covariances)
  lg_y <- logsumexp_rows(parts_y)
  b_x <- .moment_basis(x, exp(parts_x - lg_x))
  b_y <- .moment_basis(y, exp(parts_y - lg_y))
  e_basis <- .moment_basis_mean(fit)
  sv <- sqrt(c(a, rep(1 / n_draws, n_draws)) / 2)
  q <- qr(rbind(b_x, b_y) * sv, tol = 1e-11)

  # Divergence between target and fit ----------------------------------------

  if (fit@regime == "sample" && any(rd$discrete)) {
    divergence <- NA_real_
    source <- "not available: a discrete column has no density"
    cli::cli_warn(c(
      "Column{?s} {which(rd$discrete)} of the sample {?is/are} discrete, so the divergence from the fit is not defined.",
      "i" = "The approximation term uses its largest value, so the intervals can be wide."
    ), class = "proxymix_discrete_columns")
  } else if (fit@regime == "sample") {
    n_par <- K * (1L + p + p * (p + 1L) / 2L) - 1L
    if (is.null(rd$spread)) {
      entropy <- .entropy_knn(x, k = 5L)
      lg_kl <- lg_x
      source <- "nearest-neighbour entropy of the sample"
    } else {
      x_kl <- rd$spread$x
      cli::cli_inform(c(
        "The sample has repeated points; the divergence is estimated after spreading each coordinate uniformly over its rounding cell.",
        "i" = "Recording step of each coordinate: {signif(rd$spread$step, 3)}."
      ))
      entropy <- .entropy_knn(x_kl, k = 5L)
      lg_kl <- logsumexp_rows(
        gmm_log_unnorm(x_kl, fit@weights, fit@means, fit@covariances)
      )
      source <- "nearest-neighbour entropy of the sample, spread over its rounding cells"
    }
    divergence <- max(0, -entropy - mean(lg_kl) + n_par / n)
  } else {
    qual <- fit@metadata$quality
    divergence <- max(0, qual$heldout_kld + z * qual$heldout_kld_se)
    source <- "held-out importance-sampling estimate plus z standard errors"
    limit <- .kld_limit
    if (qual$heldout_kld > limit) {
      cli::cli_warn(c(
        "The held-out divergence of `fit` is {signif(qual$heldout_kld, 2)} nats, above {limit}.",
        "i" = "The importance batch may have missed part of the target's mass, and the intervals can then be too narrow."
      ), class = "proxymix_interval_unreliable")
    }
  }
  ## Reeves and Pfister (2019, Lemma 31): |E_f u - E_g u| <=
  ## (2 (E_f u^2 + E_g u^2))^(1/2) min(KL^(1/2), 1).
  d_bound <- sqrt(2) * min(sqrt(divergence), 1, na.rm = TRUE)

  # One row per function -----------------------------------------------------

  rows <- lapply(names(h_list), function(nm) {
    h_x <- .eval_bound_h(h_list[[nm]], x, nm)
    h_y <- .eval_bound_h(h_list[[nm]], y, nm)
    cf <- qr.coef(q, c(h_x, h_y) * sv)
    cf[is.na(cf)] <- 0
    s_x <- drop(b_x %*% cf)
    s_y <- drop(b_y %*% cf)
    u_x <- h_x - s_x
    u_y <- h_y - s_y
    p_s <- sum(a * s_x)
    sampling <- if (fit@regime == "sample") {
      z * stats::sd(s_x) / sqrt(n)
    } else {
      z * sqrt(sum(a^2 * (s_x - p_s)^2))
    }
    g_s <- sum(e_basis * cf)
    approximation <- d_bound * sqrt(sum(a * u_x^2) + mean(u_y^2))
    em_defect <- abs(g_s - p_s)
    integration <- z * stats::sd(u_y) / sqrt(n_draws)
    estimate <- g_s + mean(u_y)
    half_width <- approximation + sampling + em_defect + integration
    ## A function with one value on both point sets gives four zero terms; the
    ## data say nothing about where else it varies.
    if (length(unique(c(h_x, h_y))) == 1L) half_width <- NA_real_
    data.frame(
      term = nm,
      estimate = estimate,
      conf.low = estimate - half_width,
      conf.high = estimate + half_width,
      half_width = half_width,
      approximation = approximation,
      sampling = sampling,
      em_defect = em_defect,
      integration = integration,
      divergence = divergence,
      divergence_source = source
    )
  })
  out <- do.call(rbind, rows)
  single <- out$term[is.na(out$half_width)]
  if (length(single) > 0L) {
    where <- if (fit@regime == "sample") "sample" else "importance batch"
    cli::cli_warn(c(
      "{.val {single}} take{?s/} a single value on the {where} and on the draws from the fit, so no interval is reported.",
      "i" = "For a rare event, use more draws or a larger sample."
    ), class = "proxymix_interval_unreliable")
  }
  out
}

#' Check the fit passed to proxy_expectation_interval()
#' @noRd
#' @keywords internal
.check_bound_fit <- function(fit) {
  if (!S7::S7_inherits(fit, gmm_fit)) {
    cli::cli_abort("`fit` must be a {.cls gmm_fit} object.")
  }
  if (!fit@regime %in% c("sample", "kld")) {
    cli::cli_abort(c(
      "`fit` must come from regime {.val sample} or {.val kld}, not {.val {fit@regime}}.",
      "i" = "Use {.fn fit_em_samples} or {.fn fit_kld_em}."
    ))
  }
  if (fit@regime == "sample" && is.null(fit@target@samples)) {
    cli::cli_abort("`fit@target` carries no samples.")
  }
  if (fit@regime == "kld") {
    qual <- fit@metadata$quality
    if (is.null(fit@diagnostics$is_sample) ||
          is.null(fit@diagnostics$is_log_weights)) {
      cli::cli_abort("`fit` carries no importance batch.")
    }
    if (!is.finite(qual$heldout_kld) || !is.finite(qual$heldout_kld_se)) {
      cli::cli_abort(c(
        "`fit` carries no held-out divergence.",
        "i" = "Refit with {.code validation_size > 0}."
      ))
    }
    if (isTRUE(qual$degenerate)) {
      cli::cli_abort("`fit` is flagged as degenerate.")
    }
  }
  invisible(fit)
}

#' Normalise `h` to a named list of functions
#' @noRd
#' @keywords internal
.check_bound_h <- function(h) {
  if (is.function(h)) return(list(h = h))
  if (!is.list(h) || length(h) == 0L ||
        !all(vapply(h, is.function, logical(1L)))) {
    cli::cli_abort("`h` must be a function or a non-empty list of functions.")
  }
  nms <- names(h)
  if (is.null(nms)) nms <- rep("", length(h))
  nms[nms == ""] <- paste0("h", which(nms == ""))
  if (anyDuplicated(nms) > 0L) {
    cli::cli_abort("The names of `h` must be unique.")
  }
  names(h) <- nms
  h
}

#' Evaluate one function of `h` at the rows of a matrix
#' @noRd
#' @keywords internal
.eval_bound_h <- function(f, x, nm) {
  v <- f(x)
  if (!is.numeric(v) || length(v) != nrow(x) || !all(is.finite(v))) {
    cli::cli_abort(
      "`h` element {.val {nm}} must return {nrow(x)} finite number{?s}, one per row."
    )
  }
  as.numeric(v)
}

#' Responsibility-weighted constant, linear and quadratic functions
#' @noRd
#' @keywords internal
.moment_basis <- function(x, r) {
  p <- ncol(x)
  pairs <- which(upper.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  monomials <- cbind(
    1,
    x,
    x[, pairs[, 1L], drop = FALSE] * x[, pairs[, 2L], drop = FALSE]
  )
  blocks <- lapply(seq_len(ncol(r)), function(k) monomials * r[, k])
  do.call(cbind, blocks)
}

#' Exact expectation of each moment-basis column under the fit
#'
#' Uses g(x) r_k(x) = w_k phi_k(x), so each column's mean is w_k times a
#' Gaussian moment of component k.
#' @noRd
#' @keywords internal
.moment_basis_mean <- function(fit) {
  p <- gmm_dim(fit)
  pairs <- which(upper.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  blocks <- lapply(seq_along(fit@weights), function(k) {
    mu <- fit@means[[k]]
    second <- fit@covariances[[k]] + tcrossprod(mu)
    fit@weights[k] * c(1, mu, second[pairs])
  })
  unlist(blocks)
}

#' Recording step of each coordinate: the smallest gap between distinct values
#' @noRd
#' @keywords internal
.recording_step <- function(x) {
  step <- apply(x, 2L, function(v) {
    v <- sort(unique(v))
    if (length(v) < 2L) {
      cli::cli_abort(
        "A coordinate of the sample takes a single value, so the nearest-neighbour entropy is undefined."
      )
    }
    min(diff(v))
  })
  unname(step)
}

#' Columns whose sample has no usable density at the scale of the fit
#'
#' TRUE for a column of repeated values with at most ten distinct ones, or with
#' a component narrower than one value spread evenly over its recording step.
#' @noRd
#' @keywords internal
.is_discrete_column <- function(x, step, fit) {
  n_values <- apply(x, 2L, function(v) length(unique(v)))
  narrowest <- Reduce(pmin, lapply(fit@covariances, diag))
  n_values < nrow(x) & (n_values <= 10L | narrowest < step^2 / 12)
}

#' Spread each coordinate of a sample uniformly over its rounding cell
#' @noRd
#' @keywords internal
.dequantise <- function(x, step) {
  move <- matrix(stats::runif(length(x), -0.5, 0.5), nrow = nrow(x))
  list(x = x + sweep(move, 2L, step, `*`), step = step)
}

#' Kozachenko-Leonenko entropy estimate (nats)
#' @noRd
#' @keywords internal
.entropy_knn <- function(x, k = 5L) {
  n <- nrow(x)
  p <- ncol(x)
  if (n <= k) {
    cli::cli_abort("The sample needs more than {k} points for the entropy estimate.")
  }
  eps <- .knn_kth_distance(x, k)
  if (any(eps <= 0)) {
    cli::cli_abort(c(
      "The sample has repeated points, so the nearest-neighbour entropy is undefined.",
      "i" = "Remove or jitter the repeated points before fitting."
    ))
  }
  -digamma(k) + digamma(n) + (p / 2) * log(pi) - lgamma(p / 2 + 1) +
    p * mean(log(eps))
}

#' Distance from each row to its k-th nearest other row
#' @noRd
#' @keywords internal
.knn_kth_distance <- function(x, k) {
  if (ncol(x) == 1L) .knn_kth_sorted(x[, 1L], k) else .knn_kth_brute(x, k)
}

#' k-th neighbour distance in one dimension, from the k rows on each side
#' @noRd
#' @keywords internal
.knn_kth_sorted <- function(x, k) {
  n <- length(x)
  o <- order(x)
  xs <- x[o]
  offsets <- c(-rev(seq_len(k)), seq_len(k))
  d <- vapply(offsets, function(j) {
    idx <- seq_len(n) + j
    ok <- idx >= 1L & idx <= n
    out <- rep(Inf, n)
    out[ok] <- abs(xs[idx[ok]] - xs[ok])
    out
  }, numeric(n))
  kth <- apply(d, 1L, function(r) sort(r, partial = k)[k])
  out <- numeric(n)
  out[o] <- kth
  out
}

#' k-th neighbour distance by exhaustive search in blocks of rows
#' @noRd
#' @keywords internal
.knn_kth_brute <- function(x, k, block = 512L) {
  n <- nrow(x)
  out <- numeric(n)
  for (start in seq.int(1L, n, by = block)) {
    rows <- start:min(n, start + block - 1L)
    d2 <- matrix(0, nrow = length(rows), ncol = n)
    for (j in seq_len(ncol(x))) {
      d2 <- d2 + outer(x[rows, j], x[, j], "-")^2
    }
    d2[cbind(seq_along(rows), rows)] <- Inf
    out[rows] <- sqrt(apply(d2, 1L, function(r) sort(r, partial = k)[k]))
  }
  out
}
