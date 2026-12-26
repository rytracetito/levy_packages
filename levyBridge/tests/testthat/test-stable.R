# FR du pont par intégration numérique de f_{s1}(y) f_{s2}(D - y), lf = log-densité des accroissements
ks_bridge <- function(y, lf, s1, s2, D, inside = FALSE) {
  e <- exp(seq(log(1e-8 * (abs(D) + s1 + s2)), log(1e8 * (abs(D) + s1 + s2)), length.out = 3001))
  g <- sort(unique(c(-e, 0, e, D - e, D + e)))
  if (inside) g <- g[g > 0 & g < D]
  d <- exp(lf(g, s1) + lf(D - g, s2) - lf(D, s1 + s2))
  d[!is.finite(d)] <- 0
  F <- c(0, cumsum((d[-1] + d[-length(d)]) / 2 * diff(g)))
  expect_equal(max(F), 1, tolerance = 1e-3)
  expect_gt(suppressWarnings(ks.test(y, approxfun(g, F, rule = 2)))$p.value, 0.001)
}

test_that("stable-1/2, Cauchy and NIG bridges follow their distribution", {
  set.seed(61)
  y <- stable12_bridge(1, 3, 4, 6, 2, c(c = 0.5), n = 5000)
  ks_bridge(y - 3, function(x, s) log(0.5 * s) - log(2 * pi) / 2 - 1.5 * log(x) - (0.5 * s)^2 / (2 * x), 1, 2, 3, inside = TRUE)
  y <- cauchy_bridge(1, 3, 4, -6, 2, c(gamma = 0.5), n = 5000)
  ks_bridge(y - 3, function(x, s) dcauchy(x, scale = 0.5 * s, log = TRUE), 1, 2, -9)
  lnig <- function(x, s) {
    q <- sqrt(s^2 + (x - 0.2 * s)^2)
    log(2 * s / (pi * q)) + log(besselK(2 * q, 1, TRUE)) - 2 * q + s * sqrt(3.75) + 0.5 * (x - 0.2 * s)
  }
  y <- nig_bridge(1, 3, 4, 6, 2, c(alpha = 2, beta = 0.5, delta = 1, mu = 0.2), n = 5000)
  ks_bridge(y - 3, lnig, 1, 2, 3)
})

test_that("the time of the NIG bridge has its generalized inverse Gaussian distribution, small and large", {
  set.seed(62)
  for (p in list(c(1e-4, 1e-4), c(2, 3), c(1e4, 1e6))) {
    s <- 1 / replicate(3000, rnig_inverse_time(p[1], p[2]))
    expect_gt(ks.test(s, GIGrvg::rgig(20000, lambda = -1, chi = p[1], psi = p[2]))$p.value, 0.001)
  }
})

test_that("the stable density is exact", {
  x <- c(0.01, 1, 10, 1e10)
  expect_equal(stable_law(0.5, 1)$logd(x), -log(2 * pi) / 2 - 1.5 * log(x) - 1 / (2 * x), tolerance = 1e-8)
  expect_equal(stable_law(0.5, 1)$logd(c(-1, 0)), c(-Inf, -Inf))
  for (p in list(c(0.8, -0.5), c(1.2, 1), c(1.5, 0.5), c(1.9, -1))) {
    k <- p[2] * tan(pi * p[1] / 2)
    f <- function(u, x) exp(-u^p[1]) * cos(k * u^p[1] - u * x) / pi
    for (x in c(-1.5, 0, 0.3, 2)) {
      expect_equal(exp(stable_law(p[1], p[2])$logd(x)), integrate(f, 0, 40^(1 / p[1]), x = x, subdivisions = 5000, rel.tol = 1e-9)$value, tolerance = 1e-6)
    }
  }
})

test_that("the strictly stable bridge follows its distribution", {
  set.seed(63)
  for (p in list(c(1.5, 0.5, 4), c(0.7, 1, 10), c(1.8, -1, -3))) {
    lf <- function(x, s) stable_law(p[1], p[2])$logd(x / s^(1 / p[1])) - log(s) / p[1]
    y <- stable_bridge(0, 0, 3, p[3], 1, c(alpha = p[1], beta = p[2], c = 1), n = 1500)
    ks_bridge(y, lf, 1, 2, p[3], inside = p[1] < 1)
  }
})

test_that("a peak very narrow compared with the increment is not lost", {
  set.seed(66)
  y <- stable_bridge(0, 0, 1, 1e8, 1e-6, c(alpha = 0.3, beta = 1, c = 1), n = 2000)
  # un seul grand saut : à gauche, l'accroissement ordinaire sur 1e-6
  expect_gt(ks.test(y, rstable(2000, 0.3, 1) * 1e-6^(1 / 0.3))$p.value, 0.001)
})

test_that("special cases of the strictly stable bridge", {
  set.seed(64); y1 <- stable_bridge(0, 0, 3, 4, 1, c(alpha = 1, beta = 0, c = 0.5), n = 5)
  set.seed(64); y2 <- cauchy_bridge(0, 0, 3, 4, 1, c(gamma = 0.5), n = 5)
  expect_equal(y1, y2)
  set.seed(65); y1 <- stable_bridge(0, 0, 3, -4, 1, c(alpha = 0.5, beta = -1, c = 0.5), n = 5)
  set.seed(65); y2 <- stable12_bridge(0, 0, 3, 4, 1, c(c = 0.5), n = 5)
  expect_equal(y1, -y2)
  expect_equal(stable_bridge(0, 2, 3, 2, 1, c(alpha = 0.7, beta = 1, c = 1), n = 3), rep(2, 3))
})

test_that("impossible data and invalid parameters are refused", {
  expect_error(stable12_bridge(0, 2, 2, 1, 1, c(c = 1)), "increasing")
  expect_error(stable_bridge(0, 2, 2, 1, 1, c(alpha = 0.7, beta = 1, c = 1)), "increasing")
  expect_error(stable_bridge(0, 1, 2, 2, 1, c(alpha = 0.7, beta = -1, c = 1)), "decreasing")
  expect_error(stable_bridge(0, 0, 2, 1e-3, 1, c(alpha = 0.7, beta = 1, c = 1)), "almost impossible")
  expect_error(stable_bridge(0, 0, 2, 1, 1, c(alpha = 2, beta = 0, c = 1)), "alpha")
  expect_error(stable_bridge(0, 0, 2, 1, 1, c(alpha = 1.5, beta = 1.1, c = 1)), "beta")
  expect_error(stable_bridge(0, 0, 2, 1, 1, c(alpha = 1, beta = 0.5, c = 1)), "beta")
  expect_error(cauchy_bridge(0, 0, 2, 1, 1, c(gamma = -1)), "gamma must be positive")
  expect_error(nig_bridge(0, 0, 2, 1, 1, c(alpha = 1, beta = 2, delta = 1, mu = 0)), "beta")
})
