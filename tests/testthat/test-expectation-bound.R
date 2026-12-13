## proxy_expectation_bound(): interval for E_f h around E_ghat h.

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
  res <- proxy_expectation_bound(fit, hl, n_draws = 20000L, seed = 2L)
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
  res <- proxy_expectation_bound(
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
  res <- proxy_expectation_bound(fit, function(x) sin(x[, 1L]),
                                 n_draws = 5000L, seed = 4L)
  expect_equal(res$divergence,
               max(0, q$heldout_kld + stats::qnorm(0.975) * q$heldout_kld_se))
  expect_match(res$divergence_source, "held-out")
  ## The first coordinate of the banana is standard normal, so E sin = 0.
  expect_true(res$conf.low <= 0 && 0 <= res$conf.high)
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
  expect_error(proxy_expectation_bound(g, sin), "gmm_fit")
  moment_fit <- gmm_fit(weights = 1, means = list(0),
                        covariances = list(matrix(1)), regime = "moment")
  expect_error(proxy_expectation_bound(moment_fit, sin), "regime")
  no_val <- fit_kld_em(banana_target(), N = 2L, is_size = 1000L,
                       max_iter = 10L, seed = 1L, validation_size = 0L)
  expect_error(proxy_expectation_bound(no_val, sin), "held-out")
  expect_error(proxy_expectation_bound(fit, function(x) 1), "finite")
  expect_error(proxy_expectation_bound(fit, "sin"), "function")
  expect_error(proxy_expectation_bound(fit, sin, level = 1), "level")
  tied <- gmm_target_from_samples(matrix(rep(c(-1, 0, 2), each = 40L), ncol = 1L))
  tied_fit <- gmm_fit(weights = 1, means = list(1/3), covariances = list(matrix(1.5)),
                      target = tied, regime = "sample")
  expect_error(proxy_expectation_bound(tied_fit, sin, n_draws = 1000L),
               "repeated points")
})
