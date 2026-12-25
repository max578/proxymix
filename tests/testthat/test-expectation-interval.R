## proxy_expectation_interval(): interval for E_f h around E_ghat h.

laplace_fit <- function(n = 2000L, N = 3L) {
  x <- withr::with_seed(11, matrix(stats::rexp(n) - stats::rexp(n), ncol = 1L))
  fit_em_samples(gmm_target_from_samples(x), N = N, seed = 1L)
}

test_that("the intervals of a sample fit cover expectations found by quadrature", {
  fit <- laplace_fit()
  hl <- list(
    sin = function(x) sin(x[, 1L]),
    logistic = function(x) stats::plogis(2 * x[, 1L]),
    bump = function(x) exp(-(x[, 1L] - 0.5)^2)
  )
  res <- proxy_expectation_interval(fit, hl, n_draws = 20000L, seed = 2L)
  truth <- vapply(hl, function(f) {
    stats::integrate(function(t) f(matrix(t, ncol = 1L)) * 0.5 * exp(-abs(t)),
                     -Inf, Inf)$value
  }, numeric(1L))
  expect_identical(res$term, names(hl))
  expect_true(all(res$conf.low <= truth & truth <= res$conf.high))
  expect_equal(res$half_width,
               res$approximation + res$sampling + res$em_defect + res$integration)
  expect_true(all(res$approximation > 0 & res$sampling > 0))
  expect_match(res$divergence_source[1L], "nearest-neighbour")
})

test_that("functions in the moment span carry no approximation or integration term", {
  fit <- laplace_fit()
  res <- proxy_expectation_interval(
    fit,
    list(x = function(x) x[, 1L], x2 = function(x) x[, 1L]^2),
    n_draws = 5000L,
    seed = 3L
  )
  expect_lt(max(res$approximation), 1e-8)
  expect_lt(max(res$integration), 1e-8)
  ## The estimate is then the closed-form moment of the mixture.
  m1 <- sum(fit@weights * unlist(fit@means))
  m2 <- sum(fit@weights * (unlist(fit@covariances) + unlist(fit@means)^2))
  expect_equal(res$estimate, c(m1, m2), tolerance = 1e-10)
})

test_that("a regime-iii fit uses its held-out divergence", {
  fit <- fit_proxymix(banana_target(), N = 2L, regime = "kld",
                      is_size = 1500L, max_iter = 20L, seed = 1L)
  q <- fit@metadata$quality
  res <- proxy_expectation_interval(fit, function(x) sin(x[, 1L]),
                                 n_draws = 5000L, seed = 4L)
  expect_equal(res$divergence,
               max(0, q$heldout_kld + stats::qnorm(0.975) * q$heldout_kld_se))
  expect_match(res$divergence_source, "held-out")
  ## The first coordinate of the banana is standard normal, so E sin = 0.
  expect_true(res$conf.low <= 0 && 0 <= res$conf.high)
})

## Every term of a one-dimensional sample fit, computed from scratch: a
## brute-force entropy, weighted least squares by lm.wfit() and closed-form
## Gaussian moments.
reference_bound <- function(fit, h, level, n_draws, seed) {
  xs <- as.numeric(fit@target@samples)
  n <- length(xs)
  K <- length(fit@weights)
  w <- fit@weights
  mu <- unlist(fit@means)
  sg <- sqrt(unlist(fit@covariances))
  y <- withr::with_seed(seed, rgmm(n_draws, fit))[, 1L]
  dens <- function(t) vapply(seq_len(K), function(k) w[k] * stats::dnorm(t, mu[k], sg[k]), numeric(length(t)))
  basis <- function(t) {
    r <- dens(t) / rowSums(dens(t))
    do.call(cbind, lapply(seq_len(K), function(k) cbind(r[, k], r[, k] * t, r[, k] * t^2)))
  }
  hx <- h(matrix(xs))
  hy <- h(matrix(y))
  ls <- stats::lm.wfit(rbind(basis(xs), basis(y)), c(hx, hy),
                       c(rep(1 / n, n), rep(1 / n_draws, n_draws)) / 2)
  cf <- ls$coefficients
  sx <- drop(basis(xs) %*% cf)
  sy <- drop(basis(y) %*% cf)
  ux <- hx - sx
  uy <- hy - sy
  g_s <- sum(vapply(seq_len(K), function(k) {
    w[k] * sum(cf[3L * (k - 1L) + 1:3] * c(1, mu[k], sg[k]^2 + mu[k]^2))
  }, numeric(1L)))
  eps <- vapply(xs, function(t) sort(abs(xs - t))[6L], numeric(1L))
  entropy <- -digamma(5) + digamma(n) + log(2) + mean(log(eps))
  kl <- max(0, -entropy - mean(log(rowSums(dens(xs)))) + (3 * K - 1) / n)
  z <- stats::qnorm(1 - (1 - level) / 2)
  c(estimate = g_s + mean(uy),
    approximation = sqrt(2) * min(sqrt(kl), 1) * sqrt(mean(ux^2) + mean(uy^2)),
    sampling = z * stats::sd(sx) / sqrt(n),
    em_defect = abs(g_s - mean(sx)),
    integration = z * stats::sd(uy) / sqrt(n_draws),
    divergence = kl)
}

test_that("each term matches a computation from scratch", {
  x <- withr::with_seed(21, matrix(stats::rexp(600L) - stats::rexp(600L), ncol = 1L))
  ## Stopped early, so the fit is not at an EM fixed point.
  fit <- suppressWarnings(
    fit_em_samples(gmm_target_from_samples(x), N = 2L, seed = 1L, max_iter = 3L)
  )
  h <- function(x) stats::plogis(3 * x[, 1L])
  res <- proxy_expectation_interval(fit, h, level = 0.8, n_draws = 4000L, seed = 7L)
  ref <- reference_bound(fit, h, level = 0.8, n_draws = 4000L, seed = 7L)
  cols <- names(ref)
  expect_equal(unlist(res[1L, cols]), ref, tolerance = 1e-8)
  ## Every term is active, so none can be dropped unnoticed.
  expect_true(all(ref[c("approximation", "sampling", "em_defect", "integration",
                        "divergence")] > 1e-4))
  ## The estimate agrees with E_ghat h by quadrature, within its Monte Carlo error.
  eg <- stats::integrate(function(t) h(matrix(t)) * dgmm(matrix(t), fit),
                         -Inf, Inf)$value
  expect_lt(abs(res$estimate - eg), 3 * res$integration / stats::qnorm(0.9))
})

test_that("the divergence factor is capped at its value for KL = 1", {
  x <- withr::with_seed(22, matrix(stats::rexp(500L) - stats::rexp(500L), ncol = 1L))
  far <- gmm_fit(weights = c(0.5, 0.5), means = list(4, 6),
                 covariances = list(matrix(0.5), matrix(0.5)),
                 target = gmm_target_from_samples(x), regime = "sample")
  h <- function(x) sin(x[, 1L])
  res <- proxy_expectation_interval(far, h, n_draws = 3000L, seed = 8L)
  ref <- reference_bound(far, h, level = 0.95, n_draws = 3000L, seed = 8L)
  expect_gt(res$divergence, 1)
  expect_equal(unlist(res[1L, names(ref)]), ref, tolerance = 1e-8)
})

test_that("a constant function on both point sets gets no interval", {
  fit <- laplace_fit(n = 500L, N = 2L)
  expect_warning(
    res <- proxy_expectation_interval(
      fit,
      list(rare = function(x) as.numeric(x[, 1L] > 50), sin = function(x) sin(x[, 1L])),
      n_draws = 2000L, seed = 9L
    ),
    class = "proxymix_interval_unreliable"
  )
  expect_true(is.na(res$conf.low[1L]) && is.na(res$conf.high[1L]) &&
                is.na(res$half_width[1L]))
  expect_true(all(is.finite(unlist(res[2L, c("conf.low", "conf.high")]))))
})

test_that("a regime-iii fit above the misfit threshold warns", {
  fit <- fit_proxymix(banana_target(), N = 2L, regime = "kld",
                      is_size = 1500L, max_iter = 20L, seed = 1L)
  meta <- fit@metadata
  meta$quality$heldout_kld <- 0.5
  fit@metadata <- meta
  expect_warning(
    proxy_expectation_interval(fit, function(x) sin(x[, 1L]), n_draws = 2000L, seed = 4L),
    class = "proxymix_interval_unreliable"
  )
})

test_that("repeated points are spread over their rounding cells", {
  x <- withr::with_seed(12, matrix(round(stats::rexp(1500L) - stats::rexp(1500L), 1L),
                                   ncol = 1L))
  fit <- fit_em_samples(gmm_target_from_samples(x), N = 3L, seed = 1L)
  expect_message(
    res <- proxy_expectation_interval(fit, function(x) sin(x[, 1L]),
                                   n_draws = 5000L, seed = 2L),
    "repeated points"
  )
  expect_match(res$divergence_source, "rounding cells")
  expect_true(is.finite(res$half_width))
  xy <- cbind(x, withr::with_seed(13, round(stats::rnorm(1500L), 2L)))
  sp <- withr::with_seed(14, .dequantise(xy, .recording_step(xy)))
  expect_equal(sp$step, c(0.1, 0.01), tolerance = 1e-12)
  expect_true(all(abs(sp$x - xy) <= rep(sp$step, each = nrow(xy)) / 2))
  expect_identical(anyDuplicated(sp$x), 0L)
})

test_that("the nearest-neighbour distances agree across both search paths", {
  x <- withr::with_seed(5, stats::rnorm(400L))
  expect_equal(.knn_kth_sorted(x, 5L), .knn_kth_brute(matrix(x, ncol = 1L), 5L))
  ## Unit square corners: second neighbour of each corner is at distance 1,
  ## third at sqrt(2).
  sq <- matrix(c(0, 0, 1, 1, 0, 1, 0, 1), ncol = 2L)
  expect_equal(.knn_kth_brute(sq, 2L), rep(1, 4L))
  expect_equal(.knn_kth_brute(sq, 3L), rep(sqrt(2), 4L))
})

test_that("the entropy estimate is close to the Gaussian entropy", {
  x <- withr::with_seed(6, matrix(stats::rnorm(6000L), ncol = 2L))
  expect_equal(.entropy_knn(x, 5L), 1 + log(2 * pi), tolerance = 0.03)
})

test_that("unsupported inputs are refused", {
  fit <- laplace_fit(n = 500L, N = 2L)
  g <- gmm(weights = 1, means = list(0), covariances = list(matrix(1)))
  expect_error(proxy_expectation_interval(g, sin), "gmm_fit")
  moment_fit <- gmm_fit(weights = 1, means = list(0),
                        covariances = list(matrix(1)), regime = "moment")
  expect_error(proxy_expectation_interval(moment_fit, sin), "regime")
  no_val <- fit_kld_em(banana_target(), N = 2L, is_size = 1000L,
                       max_iter = 10L, seed = 1L, validation_size = 0L)
  expect_error(proxy_expectation_interval(no_val, sin), "held-out")
  expect_error(proxy_expectation_interval(fit, function(x) 1), "finite")
  expect_error(proxy_expectation_interval(fit, "sin"), "function")
  expect_error(proxy_expectation_interval(fit, sin, level = 1), "level")
  const <- gmm_target_from_samples(matrix(c(rep(1, 40L), rep(seq_len(20L), 2L)), ncol = 2L))
  const_fit <- gmm_fit(weights = 1, means = list(c(1, 10)),
                       covariances = list(diag(c(1, 30))),
                       target = const, regime = "sample")
  expect_error(
    suppressMessages(proxy_expectation_interval(const_fit, function(x) x[, 2L],
                                             n_draws = 1000L)),
    "single value"
  )
})

test_that("a discrete column gives no divergence and the largest approximation term", {
  h <- function(z) stats::plogis(3 * (z[, 1L] - 0.5) + z[, 2L])
  check <- function(xy, n_comp) {
    fit <- suppressWarnings(
      fit_em_samples(gmm_target_from_samples(xy), N = n_comp, seed = 13L, max_iter = 40L)
    )
    expect_warning(
      res <- proxy_expectation_interval(fit, h, n_draws = 2000L, seed = 1L),
      class = "proxymix_discrete_columns"
    )
    expect_true(is.na(res$divergence))
    expect_match(res$divergence_source, "not available")
    expect_true(is.finite(res$half_width) && res$approximation > 0)
    res
  }
  b <- withr::with_seed(1013, stats::rbinom(250L, 1L, 0.4))
  z <- withr::with_seed(1014, stats::rnorm(250L))
  ## Rows repeat in the first case only; both columns pinned at 0 and 1.
  check(cbind(b, round(z, 1L)), 2L)
  res <- check(cbind(b, z), 2L)
  truth <- 0.4 * stats::integrate(function(t) stats::plogis(1.5 + t) * stats::dnorm(t), -Inf, Inf)$value +
    0.6 * stats::integrate(function(t) stats::plogis(-1.5 + t) * stats::dnorm(t), -Inf, Inf)$value
  expect_true(res$conf.low <= truth && truth <= res$conf.high)
  ## More than ten values, with a component pinned on the zeros.
  counts <- withr::with_seed(1015, ifelse(b == 1L, 0L, 5L + stats::rpois(250L, 20)))
  spike <- gmm_fit(weights = c(0.4, 0.6), means = list(c(0, 0), c(25, 0)),
                   covariances = list(diag(c(1e-6, 1)), diag(c(20, 1))),
                   target = gmm_target_from_samples(cbind(counts, z)), regime = "sample")
  expect_warning(
    res <- proxy_expectation_interval(spike, h, n_draws = 2000L, seed = 1L),
    class = "proxymix_discrete_columns"
  )
  expect_true(is.na(res$divergence))
})
