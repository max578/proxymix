## Regime (iii) of Hoek and Elliott (2024).
##
## Importance-sampled KLD-EM minimises KL(f || g_theta) when the target f
## can be evaluated point-wise but not (cheaply) sampled.

#' Importance-sampled KLD-EM fit (regime iii)
#'
#' Implements regime (iii) of Hoek and Elliott (2024). Minimises
#' `KL(f || g_theta)` where `f` is supplied as an evaluable log-density on
#' the target, via expectation-maximisation against importance-sampled
#' draws from a user-chosen proposal `q`.
#'
#' With `adapt = "none"` (the default) the Monte Carlo draws from `q` are
#' computed once at the start and the resulting self-normalised
#' importance-sampling weights are reused at every EM iteration. With
#' `adapt = "pmc"` the proposal is refreshed every `refresh_every`
#' iterations with a defensive mixture built from the current iterate --
#' the population-Monte-Carlo scheme: the fitted mixture (covariances
#' inflated by `inflate`) carries `1 - defensive_gamma` of the proposal
#' mass and the original proposal `q` keeps `defensive_gamma` as a
#' heavy-tailed anchor, a fresh IS batch is drawn, and EM continues on the
#' refreshed weights. Because the refreshed proposal tracks the target,
#' the effective sample size recovers from a poor initial proposal and the
#' usable dimension range extends well beyond what a fixed proposal
#' reaches; the per-batch ESS trace is reported as
#' `diagnostics$ess_history`. While a batch is degenerate (its effective
#' sample size is below `min_ess`), the refresh fires every iteration
#' with an escalating covariance inflation floored at a growing fraction
#' of the batch's sample covariance, so a collapsed iterate walks back
#' out toward the target instead of freezing; and convergence is only
#' accepted on an adapted batch, so a run that stabilises on the original
#' proposal's draw is refreshed at least once before it is allowed to
#' stop. The scheme is the mixture population-Monte-Carlo idea of Cappé
#' et al. (2008) with the defensive-mixture safeguard of Hesterberg (1995)
#' and Owen and Zhou (2000). Each refresh draws a new batch and discards the
#' old one; the adaptive multiple importance sampling of Cornuet et al. (2012)
#' keeps and reweights earlier batches instead.
#'
#' The importance weights enter the M-step only. Responsibilities come from
#' the current mixture alone, and the mixing proportions, means and
#' covariances are averages weighted by importance weight times
#' responsibility. This is the weighted-sample EM of Frisch and Hanebeck
#' (2021, eqs. 1--4). The update is unchanged when every weight is
#' multiplied by the same constant, as importance weights require, and a
#' draw of weight \eqn{2w} gives the same update as two coincident draws of
#' weight \eqn{w}.
#'
#' `kld_final` is estimated on the same importance draws the fit was tuned
#' to, so it reads low and can come out negative, more so for large `N` and
#' small `is_size`. When `validation_size > 0` the function also draws an
#' *independent* validation IS sample and reports its KLD estimate
#' (`validation_kld`), effective sample size, and largest weight share;
#' `validation_kld` is the estimate to quote as the fit's accuracy.
#'
#' When the target's `normalised` property is `FALSE` or `NA`, the
#' importance-sampled `kld_final`, `kld_trace` and `validation_kld` estimate
#' \eqn{KL(f \Vert g) + \log Z(f)}, where \eqn{Z(f)} is the integral of
#' `exp(log_density)`. The fit's diagnostics list records this via
#' `kld_is_shifted = TRUE` and a `kld_shift_explanation` string. When the
#' target also supplies a finite `log_normalizer`, the fit subtracts it and
#' reports the KL divergence as `kld_final_absolute` and
#' `validation_kld_absolute`.
#'
#' @section When the proposal misses part of the target:
#' A proposal that never reaches a distant mode gives a fit to the rest of the
#' target, and the effective sample size stays high. When the normalising
#' constant is known (`normalised = TRUE` or a finite `log_normalizer`), the
#' held-out KL divergence can show it, because the estimate then falls below
#' zero. A value below -0.05 and more than five standard errors below zero
#' raises a warning of class `proxymix_missed_mass`, sets `converged` to
#' `FALSE` and marks the fit as degenerate. In simulations with a close fit to
#' the part that was sampled, the warning fired once about 6% of the mass was
#' missed. A poorer fit hides more, because its own divergence offsets the
#' missing share.
#'
#' With an unknown constant, or with `validation_size = 0`, nothing in the
#' output can reveal the missing part. Refitting with a wider proposal, or with
#' one centred elsewhere, is then the only check.
#'
#' @section Improving a one-dimensional fit:
#' Two settings gave closer fits in a comparison on ten one-dimensional and
#' two two-dimensional targets, with five seeds each and the KL divergence
#' computed by numerical integration.
#'
#' * `anneal = TRUE` with the default `tol`. The gain in KL divergence over the
#'   default start varied by target, from none on a gamma target to a clear
#'   one, and was seen in one dimension only. The fit took about five times as
#'   long.
#' * Evenly spaced points in place of random draws, with `tol = 1e-7`. The
#'   proposal returns quantiles at evenly spaced probabilities, as in the last
#'   example. The KL divergence was several times smaller than with random
#'   draws at the same `tol`, by a factor that varied widely by target.
#'
#' A smaller `tol` with random draws gained little and more often gave a wrong
#' number of peaks, because the longer fit follows the random draws more
#' closely.
#'
#' Evenly spaced points are the same on every call, so a validation sample
#' taken from them is not independent of the fit. Give a random proposal in
#' `validation_proposal` to keep `validation_kld` a held-out estimate.
#'
#' @param target A [gmm_target] with a non-NULL `log_density`.
#' @param N Number of mixture components.
#' @param proposal An [is_proposal]. When `NULL` (the default) the proposal is
#'   chosen automatically: a support-matched [is_uniform()] when the target
#'   declares a bounded or one-sided `support`, otherwise a multivariate-t with
#'   `df = 5` in `target@n_dim` dimensions. The automatic choice is announced
#'   with a one-line message so it is never silent.
#' @param is_size Number of importance-sampling draws used for fitting. A fit
#'   depends on these draws and on its local optimum. To compare two routes or
#'   proposals, use several seeds. With `adapt = "pmc"` the last batch has
#'   four times this size.
#' @param init A [gmm] initialisation, or `NULL` to use a kmeans pass on
#'   the importance-resampled draws.
#' @param max_iter Maximum number of EM iterations. The fit stops earlier when
#'   it meets `tol`, and `converged` is `FALSE` if it does not. With
#'   `adapt = "pmc"` the fit stops when the relative change in the objective
#'   within one batch falls below `tol`, or when the gain over the fit 20
#'   batches earlier, measured on fresh draws and averaged over 20 batches, is
#'   under half its standard error. Either stop is followed by one last batch
#'   of `4 * is_size` draws, fitted without further refreshes of the proposal;
#'   the diagnostics come from that batch.
#' @param tol Convergence tolerance on the relative change in the
#'   importance-weighted EM objective `Q(theta) = sum_n W_n log g(x_n)`.
#'   `Q` is invariant to the target's normalising constant, so the
#'   stopping rule behaves identically for normalised and unnormalised
#'   targets (the importance-sampled KLD estimate carries an additive
#'   `log Z(f)` offset and is therefore never used for stopping). With evenly
#'   spaced points in one dimension, `1e-7` gives a closer fit: see the
#'   section on one-dimensional fits.
#' @param ridge_eps Relative ridge. At every M-step, `ridge_eps` times
#'   each coordinate's variance under the target is added to that
#'   coordinate's diagonal entry of each component covariance.
#'   A positive `ridge_eps` keeps the fitted likelihood bounded. Without a
#'   floor on the covariances the likelihood of a Gaussian mixture on a
#'   finite sample is unbounded, since one component can shrink onto a
#'   single point (Kiefer and Wolfowitz, 1956; Day, 1969; Vapnik, 2000,
#'   pp. 26--27).
#' @param min_ess Minimum effective sample size below which the fit is
#'   flagged as degenerate: a classed warning (`proxymix_low_ess`) is
#'   issued (or, with `on_low_ess = "abort"`, a classed error
#'   `proxymix_degenerate_fit`), the fit's `converged` flag is forced to
#'   `FALSE`, and `degenerate = TRUE` is recorded in the diagnostics and
#'   the quality certificate.
#' @param on_low_ess What to do when the effective sample size falls below
#'   `min_ess`: `"warn"` (the default) flags and continues, `"abort"`
#'   refuses to return a degenerate fit.
#' @param seed Optional integer seed. When supplied, the fit is
#'   reproducible end-to-end: the fitting IS draw, the initialisation
#'   resample and kmeans pass, and any empty-component reseed draws are
#'   all derived from it. When `NULL`, those draws consume the ambient
#'   random-number stream.
#' @param validation_size Number of independent importance-sampling draws
#'   for the held-out estimate `validation_kld` and its standard error
#'   `validation_mc_se`. The standard error is roughly
#'   `sqrt(2 * KL / ESS)`, where ESS is the effective sample size of the
#'   validation draws, so a close fit needs many draws before the estimate
#'   is precise. The default `NULL` draws batches of `is_size` until the
#'   standard error is at most a tenth of the estimate (at most 0.001 when
#'   the estimate is below 0.01), stopping at `10 * is_size` draws. When the
#'   target's normalising constant is unknown, the goal is a standard error
#'   of 0.001 for `validation_kld`. That goal does not bound `heldout_kld`,
#'   whose error is also that of the estimated constant: see `heldout_kld_se`.
#'   A number draws exactly that many; `0L` skips validation.
#' @param validation_proposal Optional [is_proposal] for the validation
#'   sample. Defaults to the same proposal used for fitting.
#' @param validation_seed Optional integer seed used when drawing the
#'   validation sample. Defaults to `seed + 1L` when `seed` is supplied,
#'   `NULL` otherwise.
#' @param support_warn Logical. If `TRUE` (the default), issue a warning
#'   when more than 5% of IS draws receive non-finite weights (typically
#'   because the proposal does not dominate the target's support).
#' @param adapt Proposal adaptation: `"none"` (the default; one fixed IS
#'   draw, the historical behaviour) or `"pmc"` (population-Monte-Carlo
#'   refresh of the proposal from the current iterate; see Details).
#' @param refresh_every With `adapt = "pmc"`, refresh the proposal after
#'   this many EM iterations on the current batch. Default `5L`.
#' @param defensive_gamma With `adapt = "pmc"`, the mass kept on the
#'   original proposal as a heavy-tailed defensive anchor at every
#'   refresh (bounds the importance-weight variance). Default `0.15`.
#' @param inflate With `adapt = "pmc"`, the factor inflating the current
#'   iterate's covariances inside the refreshed proposal. Default `1.5`.
#' @param anneal Logical. If `TRUE`, a deterministic-annealing warm-start
#'   (see [gmm_anneal_path()]) replaces the kmeans initialisation: components
#'   are annealed from a high temperature down to one on the importance-weighted
#'   draws, and the resulting parameters seed the (unchanged) cold KLD-EM loop.
#'   This attacks the local-optima sensitivity of cold EM. Defaults to `FALSE`.
#'   It is worth trying in one dimension, with the default `tol`: see the
#'   section on one-dimensional fits.
#' @param temp_schedule Optional numeric vector of descending temperatures for
#'   the annealing warm-start. `NULL` (the default) uses a geometric schedule
#'   from `10` down to `1` in covariance-whitened units. Ignored when
#'   `anneal = FALSE`.
#' @param canonicalise Logical. If `TRUE` (the default), the fitted
#'   mixture is post-processed by [gmm_canonicalise()].
#'
#' @returns A [gmm_fit] with `regime = "kld"`. The diagnostics list
#'   contains, among others, `kld_trace`, `kld_final` (in-sample),
#'   `kld_is_shifted`, `kld_final_absolute` (when computable), `ess`,
#'   `ess_relative` (`ess` divided by the number of draws in the final
#'   batch), `max_weight`, `support_fraction`,
#'   `mc_se_kld`, `validation_kld` (held-out), `validation_ess`,
#'   `validation_max_weight`, `heldout_kld`, the held-out estimate of the KL
#'   divergence that [gmm_fit_quality()] describes, and `heldout_kld_se`, its
#'   standard error.
#' @family fitting
#' @references Cappé, O., Douc, R., Guillin, A., Marin, J.-M. and
#'   Robert, C. P. (2008) Adaptive importance sampling in general mixture
#'   classes. *Statistics and Computing* 18, 447--459.
#'   \doi{10.1007/s11222-008-9059-x}
#'
#'   Cornuet, J.-M., Marin, J.-M., Mira, A. and Robert, C. P. (2012)
#'   Adaptive multiple importance sampling. *Scandinavian Journal of
#'   Statistics* 39, 798--812. \doi{10.1111/j.1467-9469.2011.00756.x}
#'
#'   Day, N. E. (1969) Estimating the components of a mixture of normal
#'   distributions. *Biometrika* 56(3), 463--474.
#'   \doi{10.1093/biomet/56.3.463}
#'
#'   Frisch, D. and Hanebeck, U. D. (2021) Gaussian mixture estimation from
#'   weighted samples. arXiv:2106.05109. \doi{10.48550/arXiv.2106.05109}
#'
#'   Hesterberg, T. (1995) Weighted average importance sampling and
#'   defensive mixture distributions. *Technometrics* 37(2), 185--194.
#'   \doi{10.1080/00401706.1995.10484303}
#'
#'   Kiefer, J. and Wolfowitz, J. (1956) Consistency of the maximum
#'   likelihood estimator in the presence of infinitely many incidental
#'   parameters. *Annals of Mathematical Statistics* 27(4), 887--906.
#'   \doi{10.1214/aoms/1177728066}
#'
#'   Owen, A. and Zhou, Y. (2000) Safe and effective importance sampling.
#'   *Journal of the American Statistical Association* 95(449), 135--143.
#'   \doi{10.1080/01621459.2000.10473909}
#'
#'   Vapnik, V. N. (2000) *The Nature of Statistical Learning Theory*,
#'   2nd edn. Springer, New York. \doi{10.1007/978-1-4757-3264-1}
#' @export
#' @examples
#' tgt <- banana_target()
#' q <- is_mvt(n_dim = 2L, mean = c(0, 0),
#'             sigma = 4 * diag(2), df = 5)
#' fit <- fit_kld_em(tgt, N = 3L, proposal = q,
#'                   is_size = 1500L, max_iter = 25L, seed = 1L,
#'                   validation_size = 1500L)
#' fit@diagnostics$kld_final
#' fit@diagnostics$validation_kld
#'
#' ## One dimension: evenly spaced t quantiles in place of random draws
#' logistic <- gmm_target(
#'   n_dim = 1L, normalised = TRUE,
#'   log_density = function(x) dlogis(x[, 1], log = TRUE)
#' )
#' even_points <- is_proposal(
#'   n_dim = 1L,
#'   sample = function(n) matrix(2 * qt((seq_len(n) - 0.5) / n, df = 5)),
#'   log_density = function(x) dt(x[, 1] / 2, df = 5, log = TRUE) - log(2)
#' )
#' fit_even <- fit_kld_em(
#'   logistic, N = 3L, proposal = even_points, is_size = 1500L,
#'   tol = 1e-7, seed = 1L, validation_size = 100000L,
#'   validation_proposal = is_mvt(n_dim = 1L, mean = 0,
#'                                sigma = matrix(4), df = 5)
#' )
#' fit_even@diagnostics$validation_kld
fit_kld_em <- function(target,
                       N = 3L,
                       proposal = NULL,
                       is_size = 5000L,
                       init = NULL,
                       max_iter = 1000L,
                       tol = 1e-5,
                       ridge_eps = 1e-6,
                       min_ess = 50,
                       on_low_ess = c("warn", "abort"),
                       seed = NULL,
                       validation_size = NULL,
                       validation_proposal = NULL,
                       validation_seed = NULL,
                       support_warn = TRUE,
                       adapt = c("none", "pmc"),
                       refresh_every = 5L,
                       defensive_gamma = 0.15,
                       inflate = 1.5,
                       anneal = FALSE,
                       temp_schedule = NULL,
                       canonicalise = TRUE) {
  if (!S7::S7_inherits(target, gmm_target)) {
    cli::cli_abort("`target` must be a {.cls gmm_target} object.")
  }
  if (is.null(target@log_density)) {
    cli::cli_abort("regime {.val kld} requires `target@log_density` to be supplied.")
  }
  on_low_ess <- rlang::arg_match(on_low_ess)
  adapt <- rlang::arg_match(adapt)
  refresh_every <- as.integer(refresh_every)
  if (length(refresh_every) != 1L || is.na(refresh_every) || refresh_every < 1L) {
    cli::cli_abort("`refresh_every` must be a single positive integer.")
  }
  if (!is.numeric(defensive_gamma) || length(defensive_gamma) != 1L ||
        defensive_gamma <= 0 || defensive_gamma >= 1) {
    cli::cli_abort("`defensive_gamma` must be a single number strictly inside (0, 1).")
  }
  if (!is.numeric(inflate) || length(inflate) != 1L || inflate < 1) {
    cli::cli_abort("`inflate` must be a single number of at least 1.")
  }
  N <- as.integer(N)
  is_size <- as.integer(is_size)
  adaptive_validation <- is.null(validation_size)
  validation_size <- if (adaptive_validation) {
    is_size
  } else {
    as.integer(validation_size)
  }
  p <- target@n_dim

  ## The dimension guard lives at the core fitter, not only in the wrapper
  ## entry points: importance sampling loses effective sample size sharply
  ## with dimension, and a direct call deserves the same disclosure.
  if (p > 10L) {
    cli::cli_warn(c(
      "Importance-sampled KLD-EM in {p} dimensions: expect severe effective-sample-size loss.",
      "i" = "Inspect {.code ess_summary(fit)}; consider fitting a lower-dimensional sub-vector and composing with the operator calculus."
    ), class = "proxymix_high_dimension")
  } else if (p > 5L) {
    cli::cli_inform(c(
      "Importance-sampled KLD-EM is well-characterised for {.code p <= 5} (got p = {p}).",
      "i" = "Inspect {.code ess_summary(fit)} for effective-sample-size loss."
    ))
  }

  support_truncated <- FALSE
  working_bounds <- NULL
  if (is.null(proposal)) {
    proposal <- .support_matched_proposal(target)
    if (is.null(proposal)) {
      proposal <- is_mvt(n_dim = p,
                         mean = if (!is.null(target@samples)) colMeans(target@samples) else rep(0, p),
                         sigma = if (!is.null(target@samples)) ridge(stats::cov(target@samples), 1e-3) else diag(p),
                         df = 5)
    } else {
      cli::cli_inform(c(
        "Auto-selected a support-matched proposal ({.val {proposal@name}}) for the declared target support.",
        "i" = "Pass an explicit {.arg proposal} to override."
      ))
      ## An unbounded support end resolved to a finite, data-derived box means
      ## the target tail beyond that box is never sampled: the fit is then a
      ## truncated-target approximation, not exact importance sampling. Flag it
      ## loudly -- `support_fraction` alone cannot detect this (every draw
      ## inside the finite box has finite weight, so it reads ~1).
      if (isTRUE(proposal@metadata$data_derived)) {
        support_truncated <- TRUE
        working_bounds <- list(lower = proposal@metadata$lower,
                               upper = proposal@metadata$upper)
        cli::cli_warn(c(
          paste("An unbounded target-support end was replaced by a finite,",
                "data-derived working box; target mass beyond it is not",
                "sampled, so the fit is a truncated-target approximation."),
          "i" = "Working box: lower = {.val {working_bounds$lower}}, upper = {.val {working_bounds$upper}}; {.code support_fraction} then reflects only this finite region.",
          "i" = "Pass an explicit dominating {.arg proposal} (or a transformed proposal) for exact importance sampling over the full support."
        ), class = "proxymix_truncated_support_proposal")
      }
    }
  }
  if (!S7::S7_inherits(proposal, is_proposal)) {
    cli::cli_abort("`proposal` must be a {.cls is_proposal} object.")
  }
  if (proposal@n_dim != p) {
    cli::cli_abort("`proposal@n_dim` ({proposal@n_dim}) must equal `target@n_dim` ({p}).")
  }

  ## ---- Draw fitting IS sample and compute self-normalised weights ----
  draws <- draw_is_weights(target, proposal, is_size, seed)
  x <- draws$x
  log_f <- draws$log_f
  log_W <- draws$log_W
  W <- draws$W
  ess <- draws$ess
  max_weight <- draws$max_weight
  support_fraction <- draws$support_fraction

  flag_low_ess <- function(ess_now) {
    low_ess_msg <- c(
      "Effective sample size is low: ESS = {round(ess_now, 1)} out of {is_size}; the fit is flagged as degenerate.",
      "i" = "Consider a heavier-tailed proposal, more IS draws, or {.code adapt = \"pmc\"}."
    )
    if (on_low_ess == "abort") {
      cli::cli_abort(low_ess_msg, class = "proxymix_degenerate_fit")
    }
    cli::cli_warn(low_ess_msg, class = "proxymix_low_ess")
  }
  degenerate <- ess < min_ess
  ## Under PMC adaptation a poor initial draw is expected to recover, so
  ## degeneracy is judged on the FINAL batch after the loop instead.
  if (degenerate && adapt == "none") {
    flag_low_ess(ess)
  }
  if (isTRUE(support_warn) && support_fraction < 0.95) {
    cli::cli_warn(c(
      "Importance proposal does not dominate target support: only {round(100 * support_fraction, 1)}% of IS draws received finite weight.",
      "i" = "Verify {.code log_density(x) - log q(x)} is finite on the target's support; consider a wider or heavier-tailed proposal."
    ), class = "proxymix_support")
  }

  ## IS-weighted data moments, used to reseed an empty component at data
  ## scale rather than at the arbitrary unit scale.
  mu_w <- colSums(W * x)
  S_w <- crossprod((x - matrix(mu_w, nrow = is_size, ncol = p, byrow = TRUE)) *
                     sqrt(W))
  ## Per-coordinate data-scaled ridge: invariant to each coordinate's units,
  ## constant within the fit (see `.data_scaled_eps()`).
  ridge_eps <- .data_scaled_eps(ridge_eps, diag(S_w))

  ## ---- Deterministic-annealing warm-start (optional) ----
  anneal_schedule_used <- NULL
  if (isTRUE(anneal)) {
    init <- .anneal_em_warmstart(
      x, rw = W, N = N, temp_schedule = temp_schedule,
      ridge_eps = ridge_eps,
      seed = if (!is.null(seed)) as.integer(seed) + 2L else NULL
    )
    anneal_schedule_used <- init@metadata$temp_schedule
  }

  ## ---- Initialisation ----
  if (is.null(init)) {
    ## Bootstrap-resample x by IS weights to obtain a pseudo-sample with
    ## approximately target distribution, then kmeans on it. Derived from
    ## `seed` when one is supplied, so the whole fit is reproducible.
    build_init <- function() {
      idx <- sample.int(is_size, size = min(is_size, 5L * N * 50L),
                        replace = TRUE, prob = W)
      pseudo <- x[idx, , drop = FALSE]
      tryCatch(init_kmeans(pseudo, N = N, ridge_eps = ridge_eps),
               error = function(e) NULL)
    }
    init <- if (is.null(seed)) {
      build_init()
    } else {
      withr::with_seed(as.integer(seed) + 3L, build_init())
    }
    if (is.null(init)) {
      init <- init_random(N = N, p = p,
                          centre = if (!is.null(target@samples)) colMeans(target@samples) else rep(0, p),
                          scale = 1, sigma_diag = 1,
                          seed = if (is.null(seed)) 42L else as.integer(seed) + 4L)
    }
  }
  if (!S7::S7_inherits(init, gmm)) {
    cli::cli_abort("`init` must be a {.cls gmm} initialisation.")
  }

  weights <- init@weights
  means <- init@means
  covs <- lapply(init@covariances, function(S) ridge(S, ridge_eps))

  ## ---- EM iterations ----
  kld_trace <- numeric(0L)
  weighted_obj_trace <- numeric(0L)
  converged <- FALSE
  it <- 0L
  n_reseeds <- 0L
  n_refresh <- 0L
  ess_history <- ess
  batch_start <- 0L
  batch_id <- integer(0L)
  pmc_lag <- 20L
  ## a PMC stop is followed by one fit to `final_k * is_size` fresh draws
  final_k <- 4L
  final_phase <- FALSE
  force_final <- FALSE
  n_x <- is_size
  pmc_ring <- vector("list", pmc_lag)
  pmc_gain <- numeric(0L)
  pmc_var <- numeric(0L)
  esc <- 1
  force_refresh <- FALSE
  for (it in seq_len(max_iter)) {
    log_resp_unnorm <- gmm_log_unnorm(x, weights, means, covs)
    log_g <- logsumexp_rows(log_resp_unnorm)
    log_resp <- log_resp_unnorm - log_g
    resp <- exp(log_resp)

    ## Two paired bookkeeping quantities, both evaluated under fixed W:
    ##   * the IS-estimated KLD,
    ##     KL(f || g) ~ sum_n W_n (log f(x_n) - log g(x_n));
    ##   * the IS-weighted Q-objective minimised by EM,
    ##     Q(theta) = sum_n W_n log g(x_n).
    ## A draw outside the target support has W = 0 and log f = -Inf.
    d_it <- log_f - log_g
    fin_it <- is.finite(d_it) & is.finite(W) & W > 0
    kld <- sum(W[fin_it] * d_it[fin_it])
    weighted_obj <- sum(W * log_g)
    kld_trace <- c(kld_trace, kld)
    weighted_obj_trace <- c(weighted_obj_trace, weighted_obj)
    batch_id <- c(batch_id, n_refresh)

    ## Under PMC the objective moves with each batch by more than the gain left,
    ## so gains are paired on draws neither state was fitted to.
    if (adapt == "pmc" && !final_phase && it - 1L == batch_start && batch_start > 0L) {
      slot <- (n_refresh - 1L) %% pmc_lag + 1L
      before <- pmc_ring[[slot]]
      if (!is.null(before) && ess >= min_ess) {
        pair <- log_g - dgmm_log_via_components(x, before$weights, before$means,
                                                before$covs)
        gain <- sum(W * pair)
        pmc_gain <- c(pmc_gain, gain)
        pmc_var <- c(pmc_var, sum(W^2 * (pair - gain)^2))
        n_gain <- length(pmc_gain)
        if (n_gain >= pmc_lag && n_gain %% pmc_lag == 0L) {
          recent <- (n_gain - pmc_lag + 1L):n_gain
          gain_se <- sqrt(mean(pmc_var[recent]) / pmc_lag)
          if (mean(pmc_gain[recent]) <= max(0.5 * gain_se, tol * abs(weighted_obj))) {
            final_phase <- TRUE
            force_final <- TRUE
          }
        }
      }
      pmc_ring[[slot]] <- list(weights = weights, means = means, covs = covs)
    }

    ## Convergence is judged on the importance-weighted EM objective
    ## Q(theta) = sum_n W_n log g(x_n), never on the KLD trace: for an
    ## unnormalised target the KLD trace carries the additive log Z(f)
    ## offset, so a relative-change rule on it would depend on the
    ## target's arbitrary normalisation. Q is offset-free by construction
    ## (the self-normalised W and log g never touch the constant). Both
    ## compared iterations must belong to the same IS batch: across a PMC
    ## refresh, Q jumps because the sample changed, not the parameters.
    ## Under PMC, convergence cannot fire while the current batch is
    ## degenerate -- stabilising on a handful of effective draws is not
    ## convergence, and the refreshes need iterations to walk the proposal
    ## toward the target.
    if (it > 1L && (it - 1L) > batch_start &&
          !(adapt == "pmc" && ess < min_ess)) {
      delta <- abs(weighted_obj_trace[it] - weighted_obj_trace[it - 1L]) /
        (abs(weighted_obj_trace[it - 1L]) + 1e-12)
      if (delta < tol) {
        if (adapt == "pmc" && batch_start == 0L) {
          ## The parameters stabilised on the ORIGINAL proposal's batch.
          ## Adapt before accepting: the refreshed proposal (built from
          ## the stabilised iterate) is usually far more efficient, and
          ## the final diagnostics should come from an adapted batch.
          force_refresh <- TRUE
        } else if (adapt == "pmc" && !final_phase) {
          final_phase <- TRUE
          force_final <- TRUE
        } else {
          converged <- TRUE
          break
        }
      }
    }

    ## M-step.
    W_resp <- resp * W
    Nk_W <- colSums(W_resp)
    empty <- Nk_W < 1e-12
    ## A dead component must get its WEIGHT reset too, not just its mean:
    ## a zero (or 1e-300-floored) weight zeroes its responsibilities on the
    ## next E-step, so a reseeded mean is dead on arrival and the reseed
    ## re-fires every iteration. Grant it one draw's worth of mass.
    Nk_adj <- Nk_W
    Nk_adj[empty] <- 1 / n_x
    n_reseeds <- n_reseeds + sum(empty)
    weights <- as.numeric(Nk_adj / sum(Nk_adj))
    for (k in seq_len(N)) {
      if (empty[k]) {
        ## Re-seed at an IS-weighted random draw, at data scale.
        idx <- if (is.null(seed)) {
          sample.int(n_x, size = 1L, prob = W)
        } else {
          withr::with_seed(as.integer(seed) + 100L + it,
                           sample.int(n_x, size = 1L, prob = W))
        }
        means[[k]] <- as.numeric(x[idx, ])
        covs[[k]] <- ridge(S_w, pmax(ridge_eps, 1e-6))
        next
      }
      mu_new <- as.numeric(colSums(W_resp[, k] * x) / Nk_W[k])
      diff <- x - matrix(mu_new, nrow = n_x, ncol = p, byrow = TRUE)
      S_new <- crossprod(diff * sqrt(W_resp[, k])) / Nk_W[k]
      means[[k]] <- mu_new
      covs[[k]] <- symmetrise(ridge(S_new, ridge_eps))
    }

    ## PMC refresh: rebuild the proposal from the current iterate (a
    ## defensive mixture keeping `defensive_gamma` mass on the original
    ## proposal as a heavy-tailed anchor), draw a fresh IS batch, and
    ## continue EM on the refreshed weights. While the current batch is
    ## degenerate the refresh fires EVERY iteration with an escalating
    ## covariance inflation, so a proposal far from the target walks
    ## toward it (each refresh re-centres on the current iterate) instead
    ## of freezing after a single hop; the escalation resets as soon as a
    ## healthy batch is drawn.
    if (adapt == "pmc" && it < max_iter && (force_final || (!final_phase &&
          (force_refresh || it %% refresh_every == 0L || ess < min_ess)))) {
      force_refresh <- FALSE
      ## On a degenerate batch the iterate has typically collapsed onto a
      ## handful of draws, so multiplying its (near-zero) covariance can
      ## never re-acquire the target. The escalation therefore also floors
      ## the proposal covariance at a growing fraction of the current
      ## batch's sample covariance -- the batch is dominated by the wide
      ## anchor, so the floor interpolates from "trust the iterate" up to
      ## "cover what the anchor covers", while the component MEANS stay at
      ## the iterate (the effective draws' best guess of the target).
      prop_covs <- if (ess < min_ess) {
        S_floor <- diag(diag(stats::cov(x)), nrow = p) * (esc / 64)
        lapply(covs, function(S) (inflate * esc) * S + S_floor)
      } else {
        lapply(covs, function(S) inflate * S)
      }
      g_infl <- gmm(
        weights = weights, means = means,
        covariances = prop_covs
      )
      draws <- .draw_pmc_refresh(
        target, g_infl, proposal, defensive_gamma,
        if (force_final) final_k * is_size else is_size,
        seed = if (is.null(seed)) NULL else as.integer(seed) + 500L + it
      )
      force_final <- FALSE
      n_x <- nrow(draws$x)
      x <- draws$x
      log_f <- draws$log_f
      log_W <- draws$log_W
      W <- draws$W
      ess <- draws$ess
      max_weight <- draws$max_weight
      support_fraction <- draws$support_fraction
      ess_history <- c(ess_history, ess)
      n_refresh <- n_refresh + 1L
      batch_start <- it
      esc <- if (ess < min_ess) min(esc * 2, 64) else 1
    }
  }

  ## Under PMC, degeneracy is judged on the final batch (a poor initial
  ## proposal is expected to recover through the refreshes).
  if (adapt == "pmc") {
    degenerate <- ess < min_ess
    if (degenerate) {
      flag_low_ess(ess)
    }
  }

  ## The objective is monotone within one set of draws and no reseed, so only
  ## those stretches are compared.
  same_batch <- diff(batch_id) == 0L
  if (n_reseeds == 0L && any(same_batch) && length(weighted_obj_trace) > 2L) {
    worst_drop <- min(diff(weighted_obj_trace)[same_batch])
    if (worst_drop < -1e-6 * max(1, abs(weighted_obj_trace[1L]))) {
      cli::cli_warn(
        c("The importance-weighted EM objective decreased by {signif(-worst_drop, 3)} during fitting.",
          "i" = "This usually signals ridge regularisation interacting with a near-singular component."),
        class = "proxymix_nonmonotone"
      )
    }
  }

  ## ---- Final fitting-sample diagnostics ----
  log_resp_unnorm <- gmm_log_unnorm(x, weights, means, covs)
  log_g <- logsumexp_rows(log_resp_unnorm)
  d_n <- log_f - log_g
  finite_d <- is.finite(d_n) & is.finite(W) & W > 0
  kld_final <- sum(W[finite_d] * d_n[finite_d])
  mc_se_kld <- sqrt(sum(W[finite_d]^2 * (d_n[finite_d] - kld_final)^2))
  ## Half the weighted variance of log f - log g equals KL(f || g) to second
  ## order and does not depend on the target's normalising constant.
  W_d <- W[finite_d] / sum(W[finite_d])
  kld_approx <- 0.5 * sum(W_d * (d_n[finite_d] - sum(W_d * d_n[finite_d]))^2)

  ## Per-component Kish ESS at the final responsibilities: a tail component
  ## can sit on a handful of effective draws while the global ESS looks
  ## healthy.
  W_resp_final <- exp(log_resp_unnorm - log_g) * W
  per_component_ess <- colSums(W_resp_final)^2 /
    pmax(colSums(W_resp_final^2), 1e-300)

  norm_status <- target@normalised
  kld_is_shifted <- !isTRUE(norm_status)
  kld_shift_explanation <- if (kld_is_shifted) {
    "target@normalised is not TRUE; reported KLD is f-evaluated up to an additive log Z(f) offset."
  } else {
    NA_character_
  }
  kld_final_absolute <- if (!kld_is_shifted) {
    kld_final
  } else if (is.finite(target@log_normalizer)) {
    kld_final - target@log_normalizer
  } else {
    NA_real_
  }

  ## ---- Validation-sample diagnostics ----
  validation_diag <- if (validation_size > 0L) {
    vp <- validation_proposal %||% proposal
    if (!S7::S7_inherits(vp, is_proposal)) {
      cli::cli_abort("`validation_proposal` must be a {.cls is_proposal} object.")
    }
    if (vp@n_dim != p) {
      cli::cli_abort("`validation_proposal@n_dim` must equal {p}.")
    }
    v_seed <- validation_seed %||% (if (!is.null(seed)) as.integer(seed) + 1L else NULL)
    ## Default size: add batches of `is_size` until the standard error
    ## meets its goal or the pool reaches 10 * is_size. An explicit size is
    ## one batch.
    max_validation <- if (adaptive_validation) 10L * is_size else validation_size
    log_z_shift <- if (!kld_is_shifted) 0 else target@log_normalizer
    draw_validation <- function() {
      log_f_v <- log_q_v <- log_g_v <- numeric(0)
      repeat {
        x_v <- vp@sample(validation_size)
        log_f_v <- c(log_f_v, target@log_density(x_v))
        log_q_v <- c(log_q_v, vp@log_density(x_v))
        log_g_v <- c(log_g_v, dgmm_log_via_components(x_v, weights, means, covs))
        wts <- .finalise_is_weights(log_f_v, log_q_v)
        d_v <- log_f_v - log_g_v
        finite_v <- is.finite(d_v) & is.finite(wts$W) & wts$W > 0
        est <- sum(wts$W[finite_v] * d_v[finite_v])
        se <- sqrt(sum(wts$W[finite_v]^2 * (d_v[finite_v] - est)^2))
        kl_abs <- est - log_z_shift
        se_goal <- if (is.finite(kl_abs)) 0.1 * max(kl_abs, 0.01) else 0.001
        if (se <= se_goal ||
              length(log_f_v) + validation_size > max_validation) {
          break
        }
      }
      ## log of the mean of f / q over every validation draw, zeros kept.
      lw_v <- log_f_v - log_q_v
      lw_v <- lw_v[is.finite(lw_v)]
      log_z_v <- max(lw_v) + log(sum(exp(lw_v - max(lw_v)))) -
        log(length(log_f_v))
      ## Delta-method standard error of `est - log_z_v`: the self-normalised
      ## estimate and the estimated constant share the same draws.
      n_v <- length(log_f_v)
      term <- 1 / n_v - wts$W
      term[finite_v] <- term[finite_v] +
        wts$W[finite_v] * (d_v[finite_v] - est)
      c(wts, list(kld = est, mc_se = se, n = n_v,
                  log_z = log_z_v, heldout_se = sqrt(sum(term^2))))
    }
    vdraws <- if (is.null(v_seed)) {
      draw_validation()
    } else {
      withr::with_seed(v_seed, draw_validation())
    }
    val_kld <- vdraws$kld
    val_mc_se <- vdraws$mc_se
    validation_size <- vdraws$n
    val_kld_absolute <- if (!kld_is_shifted) val_kld
      else if (is.finite(target@log_normalizer)) val_kld - target@log_normalizer
      else NA_real_
    list(
      validation_kld = val_kld,
      validation_mc_se = val_mc_se,
      validation_kld_absolute = val_kld_absolute,
      validation_log_z = vdraws$log_z,
      heldout_kld = if (is.finite(val_kld_absolute)) val_kld_absolute
        else val_kld - vdraws$log_z,
      heldout_kld_se = if (is.finite(val_kld_absolute)) val_mc_se
        else vdraws$heldout_se,
      validation_ess = vdraws$ess,
      validation_ess_relative = vdraws$ess / validation_size,
      validation_max_weight = vdraws$max_weight,
      validation_support_fraction = vdraws$support_fraction,
      validation_size = validation_size,
      validation_proposal_name = vp@name
    )
  } else {
    list(
      validation_kld = NA_real_,
      validation_mc_se = NA_real_,
      validation_kld_absolute = NA_real_,
      validation_log_z = NA_real_,
      heldout_kld = NA_real_,
      heldout_kld_se = NA_real_,
      validation_ess = NA_real_,
      validation_ess_relative = NA_real_,
      validation_max_weight = NA_real_,
      validation_support_fraction = NA_real_,
      validation_size = 0L,
      validation_proposal_name = NA_character_
    )
  }

  ## A KL divergence is never negative. With a known normalising constant, a
  ## held-out value clearly below zero is log(share of the mass sampled) plus
  ## the divergence on that part, so the proposal missed some of the target.
  heldout <- validation_diag$heldout_kld
  if (is.finite(validation_diag$validation_kld_absolute) &&
        heldout < -0.05 && heldout < -5 * validation_diag$heldout_kld_se) {
    degenerate <- TRUE
    cli::cli_warn(c(
      "The held-out KL divergence is {signif(heldout, 3)}, and a KL divergence cannot be negative; the fit is flagged as degenerate.",
      "i" = "The proposal has probably missed part of the target. Use one that covers all of it.",
      "i" = "The other cause is a {.code log_density} that does not integrate to one with the constant declared in {.arg target}."
    ), class = "proxymix_missed_mass")
  }

  ## A degenerate fit is never reported as converged: the EM may have
  ## stabilised, but on a handful of effective draws or on part of the target.
  converged <- converged && !degenerate

  diagnostics <- c(
    list(
      kld_trace = kld_trace,
      kld_final = kld_final,
      kld_final_absolute = kld_final_absolute,
      kld_is_shifted = kld_is_shifted,
      kld_shift_explanation = kld_shift_explanation,
      weighted_obj_trace = weighted_obj_trace,
      mc_se_kld = mc_se_kld,
      ess = ess,
      ess_relative = ess / n_x,
      per_component_ess = per_component_ess,
      max_weight = max_weight,
      support_fraction = support_fraction,
      support_truncated = support_truncated,
      working_bounds = working_bounds,
      degenerate = degenerate,
      n_reseeds = n_reseeds,
      adapt = adapt,
      n_refresh = n_refresh,
      ess_history = ess_history,
      n_target_evals = is_size * n_refresh + n_x + validation_size,
      is_size = is_size,
      is_sample = x,
      is_log_weights = log_W,
      proposal_name = proposal@name,
      annealed = isTRUE(anneal),
      temp_schedule = anneal_schedule_used
    ),
    validation_diag
  )

  quality <- list(
    regime = "kld",
    converged = converged,
    degenerate = degenerate,
    ess = ess,
    ess_relative = ess / n_x,
    min_component_ess = min(per_component_ess),
    max_weight = max_weight,
    support_fraction = support_fraction,
    kld_final = kld_final,
    kld_approx = kld_approx,
    validation_gap = if (validation_size > 0L) {
      validation_diag$validation_kld - kld_final
    } else {
      NA_real_
    },
    heldout_kld = validation_diag$heldout_kld,
    heldout_kld_se = validation_diag$heldout_kld_se
  )

  fit <- gmm_fit(
    weights = weights,
    means = means,
    covariances = covs,
    target = target,
    regime = "kld",
    diagnostics = diagnostics,
    converged = converged,
    iterations = as.integer(it),
    call = match.call(),
    name = sprintf("kld_em[N=%d] on %s", N, target@name),
    metadata = list(quality = quality)
  )
  if (isTRUE(canonicalise)) gmm_canonicalise(fit) else fit
}

## Internal: draw an IS sample, evaluate target/proposal log-densities,
## form self-normalised weights, and report the headline diagnostics.
draw_is_weights <- function(target, proposal, n, seed = NULL) {
  draw <- function() proposal@sample(n)
  x <- if (is.null(seed)) draw() else withr::with_seed(seed, draw())
  log_f <- target@log_density(x)
  log_q <- proposal@log_density(x)
  c(list(x = x, log_f = log_f, log_q = log_q),
    .finalise_is_weights(log_f, log_q))
}

## Internal: self-normalise log importance weights and report the headline
## diagnostics. Shared by the initial draw and the PMC refreshes.
.finalise_is_weights <- function(log_f, log_q) {
  log_w <- log_f - log_q
  finite <- is.finite(log_w)
  support_fraction <- mean(finite)
  if (!any(finite)) {
    cli::cli_abort(c(
      "No importance-sampling draws received finite weight.",
      "i" = "`log_density(x) - log q(x)` is non-finite for every draw; check proposal support and target log-density."
    ))
  }
  log_w_max <- max(log_w[finite])
  log_W <- log_w - log_w_max
  log_W[!is.finite(log_W)] <- -Inf
  log_W <- log_W - log(sum(exp(log_W)))
  W <- exp(log_W)
  W[!is.finite(W)] <- 0
  W <- W / sum(W)
  list(
    log_W = log_W,
    W = W,
    ess = 1 / sum(W^2),
    max_weight = max(W),
    support_fraction = support_fraction
  )
}

## Internal: a PMC refresh draw from the defensive proposal
##   q_t = (1 - gamma) * g_infl + gamma * q0,
## where g_infl is the current EM iterate with inflated covariances and q0
## is the original (heavy-tailed anchor) proposal. The mixture density of
## the two parts is evaluated exactly, so the weights are unbiased for the
## defensive proposal actually sampled from.
.draw_pmc_refresh <- function(target, g_infl, q0, gamma, n, seed = NULL) {
  draw <- function() {
    from_anchor <- stats::runif(n) < gamma
    n_anchor <- sum(from_anchor)
    x <- matrix(0, nrow = n, ncol = gmm_dim(g_infl))
    if (n_anchor > 0L) {
      x[from_anchor, ] <- q0@sample(n_anchor)
    }
    if (n_anchor < n) {
      x[!from_anchor, ] <- rgmm(n - n_anchor, g_infl)
    }
    x
  }
  x <- if (is.null(seed)) draw() else withr::with_seed(seed, draw())
  log_f <- target@log_density(x)
  log_q <- logsumexp_rows(cbind(
    log1p(-gamma) + dgmm(x, g_infl, log = TRUE),
    log(gamma) + q0@log_density(x)
  ))
  c(list(x = x, log_f = log_f, log_q = log_q),
    .finalise_is_weights(log_f, log_q))
}

## Internal: log g(x) for a mixture given as weights/means/covs, where
## g is the current EM iterate (kept out of the S7 layer to avoid
## constructing a temporary gmm_fit each iteration).
dgmm_log_via_components <- function(x, weights, means, covariances) {
  parts <- gmm_log_unnorm(x, weights, means, covariances)
  logsumexp_rows(parts)
}
