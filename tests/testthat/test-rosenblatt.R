## Oracles for gmm_rosenblatt() and gmm_rosenblatt_inverse(). Each reference
## is computed independently of the code under test: base chol()/forwardsolve()
## for one component, pgmm() in one dimension, stats::integrate() of a
## hand-written mixture density for the conditional CDF, and the uniformity
## of the transform under draws from the mixture (Rosenblatt 1952).
## Thresholds were fixed before the first run.

## Mixture density written out by hand (no package code).
.dmix_hand <- function(x, w, mus, Ss) {
  d <- length(x)
  sum(vapply(seq_along(w), function(k) {
    r <- x - mus[[k]]
    q <- sum(r * solve(Ss[[k]], r))
    w[k] * exp(-0.5 * q - 0.5 * log(det(Ss[[k]])) - 0.5 * d * log(2 * pi))
  }, numeric(1L)))
}

.g3 <- function() {
  gmm(weights = c(0.3, 0.5, 0.2),
      means = list(c(-1, 0.5, 2), c(1.5, -1, 0), c(0, 2, -1.5)),
      covariances = list(
        matrix(c(1, 0.4, 0.2, 0.4, 0.8, -0.3, 0.2, -0.3, 1.2), 3),
        matrix(c(0.6, -0.2, 0.1, -0.2, 1.1, 0.25, 0.1, 0.25, 0.7), 3),
        matrix(c(1.4, 0.5, -0.4, 0.5, 0.9, 0.1, -0.4, 0.1, 0.5), 3)))
}

test_that("one component: equals pnorm of the whitened residual (base chol)", {
  mu <- c(0.5, -1, 2)
  S <- matrix(c(2, 0.6, -0.3, 0.6, 1, 0.2, -0.3, 0.2, 0.5), 3)
  g <- gmm(weights = 1, means = list(mu), covariances = list(S))
  x <- withr::with_seed(11, matrix(stats::rnorm(15, sd = 2), ncol = 3))
  for (o in list(1:3, c(3L, 1L, 2L))) {
    L <- t(chol(S[o, o]))
    z <- t(forwardsolve(L, t(x[, o]) - mu[o]))
    ref <- matrix(0, nrow(x), 3)
    ref[, o] <- stats::pnorm(z)
    expect_equal(unname(gmm_rosenblatt(x, g, order = o)), ref,
                 tolerance = 1e-12)
  }
})

test_that("one dimension: equals pgmm()", {
  g <- gmm(weights = c(0.4, 0.6), means = list(-2, 1),
           covariances = list(matrix(0.5), matrix(1.3)))
  q <- c(-4, -2, -0.3, 0, 1, 3.5)
  expect_equal(as.numeric(gmm_rosenblatt(matrix(q), g)), pgmm(q, g),
               tolerance = 1e-12)
})

test_that("each column is the conditional CDF given its predecessors (integrate)", {
  g <- .g3()
  w <- g@weights; mus <- g@means; Ss <- g@covariances
  pts <- rbind(c(0.3, -0.2, 1.1), c(-1.5, 1.7, -0.4))
  for (o in list(1:3, c(2L, 3L, 1L))) {
    U <- gmm_rosenblatt(pts, g, order = o)
    for (r in seq_len(nrow(pts))) {
      x <- pts[r, ]
      for (j in seq_len(3)) {
        idx <- o[seq_len(j)]
        mus_j <- lapply(mus, function(m) m[idx])
        Ss_j <- lapply(Ss, function(S) S[idx, idx, drop = FALSE])
        f <- function(t) vapply(t, function(ti) {
          .dmix_hand(c(x[idx[-j]], ti), w, mus_j, Ss_j)
        }, numeric(1L))
        num <- stats::integrate(f, -Inf, x[o[j]], rel.tol = 1e-11)$value
        den <- stats::integrate(f, -Inf, Inf, rel.tol = 1e-11)$value
        expect_equal(U[r, o[j]], num / den, tolerance = 1e-7)
      }
    }
  }
})

test_that("draws from the mixture map to independent uniforms", {
  g <- .g3()
  n <- 4000L
  x <- withr::with_seed(2026, rgmm(n, g))
  U <- gmm_rosenblatt(x, g)
  expect_true(all(U > 0 & U < 1))
  for (j in seq_len(3)) {
    expect_gt(suppressWarnings(stats::ks.test(U[, j], "punif"))$p.value, 0.01)
  }
  C <- stats::cor(U)
  expect_lt(max(abs(C[upper.tri(C)])), 4 / sqrt(n))
  ## Negative control: the same draws against a shifted mixture are not uniform.
  g_bad <- gmm(weights = g@weights,
               means = lapply(g@means, function(m) m + c(0.5, 0, 0)),
               covariances = g@covariances)
  U_bad <- gmm_rosenblatt(x, g_bad)
  expect_lt(suppressWarnings(stats::ks.test(U_bad[, 1], "punif"))$p.value, 1e-6)
})

test_that("inverse round trips and every coordinate order is uniform", {
  g <- .g3()
  u <- withr::with_seed(5, matrix(stats::runif(600, 0.001, 0.999), ncol = 3))
  for (o in list(1:3, c(3L, 1L, 2L), c(2L, 3L, 1L))) {
    x <- gmm_rosenblatt_inverse(u, g, order = o)
    expect_equal(dim(x), dim(u))
    expect_lt(max(abs(gmm_rosenblatt(x, g, order = o) - u)), 1e-8)
  }
  xd <- withr::with_seed(9, rgmm(2000L, g))
  for (o in list(c(3L, 1L, 2L), c(2L, 3L, 1L))) {
    U <- gmm_rosenblatt(xd, g, order = o)
    for (j in seq_len(3)) {
      expect_gt(suppressWarnings(stats::ks.test(U[, j], "punif"))$p.value, 0.01)
    }
    expect_equal(gmm_rosenblatt_inverse(U, g, order = o), xd,
                 tolerance = 1e-6)
  }
})

test_that("the inverse round trips on well-separated components", {
  ## Inside one cluster a conditional weight is 1 to machine precision, and
  ## rounding can put the root on an endpoint of the bracket.
  g <- gmm(weights = c(0.5, 0.5), means = list(c(0, 0), c(10, 3)),
           covariances = list(diag(2), diag(2)))
  x <- withr::with_seed(1, rgmm(2000L, g))
  expect_equal(gmm_rosenblatt_inverse(gmm_rosenblatt(x, g), g), x,
               tolerance = 1e-9)
  row <- rbind(c(0.040339152339242373, 0.0065096828615773513))
  expect_equal(gmm_rosenblatt(gmm_rosenblatt_inverse(row, g), g), row,
               tolerance = 1e-12)
  g_tiny <- gmm(weights = c(1 - 1e-12, 1e-12), means = list(c(0, 0), c(10, 0)),
                covariances = list(diag(2), diag(2)))
  x_tiny <- withr::with_seed(2, rgmm(5000L, g_tiny))
  expect_equal(gmm_rosenblatt_inverse(gmm_rosenblatt(x_tiny, g_tiny), g_tiny),
               x_tiny, tolerance = 1e-9)
})

test_that("lower.tail = FALSE gives survival functions with upper-tail precision", {
  g <- gmm(weights = c(0.5, 0.5), means = list(-1, 2),
           covariances = list(matrix(1), matrix(0.25)))
  q <- c(-3, 0, 3, 6, 8, 10)
  v <- gmm_rosenblatt(matrix(q), g, lower.tail = FALSE)
  expect_equal(as.numeric(v), pgmm(q, g, lower.tail = FALSE), tolerance = 1e-12)
  ## Points 8 and 10 lie 12 and 16 sd out: U rounds to 1, 1 - U does not.
  expect_true(all(gmm_rosenblatt(matrix(q[5:6]), g) == 1))
  expect_true(all(v > 0))
  expect_equal(as.numeric(gmm_rosenblatt_inverse(v, g, lower.tail = FALSE)), q,
               tolerance = 1e-9)
  g3 <- .g3()
  x3 <- withr::with_seed(3, rgmm(200L, g3))
  v3 <- gmm_rosenblatt(x3, g3, order = c(3, 1, 2), lower.tail = FALSE)
  expect_equal(v3, 1 - gmm_rosenblatt(x3, g3, order = c(3, 1, 2)),
               tolerance = 1e-12)
  expect_equal(gmm_rosenblatt_inverse(v3, g3, order = c(3, 1, 2),
                                      lower.tail = FALSE),
               x3, tolerance = 1e-6)
})

test_that("input guards", {
  g <- .g3()
  x <- matrix(0, 2, 3)
  expect_error(gmm_rosenblatt(x, list()), "gmm")
  expect_error(gmm_rosenblatt_inverse(x + 0.5, list()), "gmm")
  expect_error(gmm_rosenblatt(matrix(0, 2, 2), g), "column")
  expect_error(gmm_rosenblatt(c(0, 0), g), "length")
  expect_error(gmm_rosenblatt(rbind(c(0, NA, 0)), g), "finite")
  expect_error(gmm_rosenblatt(rbind(c(0, Inf, 0)), g), "finite")
  for (bad in list(c(1, 2), c(1, 1, 2), c(0, 1, 2), c(1, 2, 4), c(1, 2.5, 3),
                   c(1, NA, 3), "123")) {
    expect_error(gmm_rosenblatt(x, g, order = bad), "permutation")
  }
  expect_error(gmm_rosenblatt_inverse(rbind(c(0.5, 0, 0.5)), g), "inside")
  expect_error(gmm_rosenblatt_inverse(rbind(c(0.5, 1, 0.5)), g), "inside")
  expect_error(gmm_rosenblatt_inverse(rbind(c(0.5, NA, 0.5)), g), "inside")
  ## A length-p vector is one observation.
  expect_equal(dim(gmm_rosenblatt(c(0, 0, 0), g)), c(1L, 3L))
})
