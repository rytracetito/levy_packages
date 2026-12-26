dt <- c(0.3, 1.2, 2, 0.7, 1.5)

test_that("stable12_mle: closed form, exact interval, link with stable_mle", {
  dx <- c(0.8, 3.1, 0.2, 12.5, 0.6)
  d <- increments_data(dx, dt)
  expect_equal(stable12_mle(d), c(c = sqrt(5 / sum(dt^2 / dx))))
  r <- stable12_mle(d, ci = TRUE)
  expect_equal(5 * r$lower^2 / r$estimate^2, qchisq(0.025, 5))
  expect_error(stable12_mle(increments_data(c(1, -1))), "strictly positive")
  expect_equal(stable_loglik(dx, dt, 0.5, 1, log(0.4 / cos(pi / 4))),
               sum(log(0.4 * dt) - log(2 * pi) / 2 - 1.5 * log(dx) - (0.4 * dt)^2 / (2 * dx)), tolerance = 1e-8)
})

test_that("the interval of stable12_mle has the exact level", {
  set.seed(1)
  h <- rep(dt, 2)
  ok <- replicate(4000, {
    r <- stable12_mle(increments_data((0.5 * h)^2 / rnorm(10)^2, h), ci = TRUE)
    r$lower <= 0.5 && 0.5 <= r$upper
  })
  expect_equal(mean(ok), 0.95, tolerance = 0.012)
})

test_that("cauchy_mle maximizes the likelihood and has the standard error of the theory", {
  set.seed(2)
  h <- runif(2000, 0.5, 2)
  d <- increments_data(rcauchy(2000, 0, 0.5 * h), h)
  g <- cauchy_mle(d)
  o <- optimize(function(g) sum(dcauchy(d$dx, 0, g * h, log = TRUE)), c(0.1, 2), maximum = TRUE, tol = 1e-8)
  expect_equal(unname(g), o$maximum, tolerance = 1e-5)
  r <- cauchy_mle(d, ci = TRUE)
  expect_equal(log(r$upper / r$estimate) / qnorm(0.975), sqrt(2 / 2000), tolerance = 0.05)
  expect_equal(unname(cauchy_mle(increments_data(c(-3, 3)))), 3)
  expect_equal(unname(cauchy_mle(increments_data(c(0, 1e-8, 5, -1e9)))) > 0, TRUE)
  expect_warning(r <- cauchy_mle(increments_data(c(0, 0, 1, 2))), "does not exist")
  expect_true(is.na(r))
})

test_that("the NIG density integrates to 1 and nig_mle recovers the parameters", {
  f <- function(x) vapply(x, function(x) exp(nig_loglik(x, 0.7, 1.3, 0.5, 0.8)), 0)
  expect_equal(integrate(f, -Inf, Inf)$value, 1, tolerance = 1e-6)
  expect_equal(integrate(function(x) x * f(x), -Inf, Inf)$value, 0.5 * 0.7, tolerance = 1e-6)
  skip_if_not_installed("DegradSim")
  set.seed(3)
  t <- c(0, cumsum(runif(5000, 0.5, 1.5)))
  x <- DegradSim::sim_nig(t, alpha = sqrt(1.25), beta = 0.5, delta = 1, mu = 0)
  p <- nig_mle(x)
  expect_equal(p, c(c = 1, theta = 0.5, sigma = 1), tolerance = 0.1)
  r <- nig_mle(x, ci = TRUE, level = 0.999)
  expect_true(all(r$lower < c(1, 0.5, 1) & c(1, 0.5, 1) < r$upper))
  # changement d'unité de temps et de dégradation
  d <- increments(x, NULL)
  q <- nig_mle(increments_data(100 * d$dx, 1000 * d$dt))
  expect_equal(unname(q), unname(p) * c(1 / sqrt(1000), 0.1, 100 / sqrt(1000)), tolerance = 1e-3)
})

test_that("nig_mle recognizes its limits", {
  expect_warning(r <- nig_mle(increments_data(c(-1.2, 0.4, 1.9, 0.8, -0.3, 1.1, 0.1, 2))), "wiener_mle")
  expect_true(all(is.na(r)))
  set.seed(4)
  x <- c(0, cumsum(rnorm(50)^2))
  skip_if_not_installed("DegradSim")
  y <- DegradSim::sim_ig(0:200, mu = 0.5, eta = 2)
  expect_warning(nig_mle(y), "ig_mle|wiener_mle")
})

test_that("the stable density is that given by the inversion of the characteristic function", {
  for (p in list(c(0.8, -0.4), c(1.5, 0.5), c(1.9, -1))) {
    k <- p[2] * tan(pi * p[1] / 2)
    f <- function(u, x) exp(-u^p[1]) * cos(k * u^p[1] - u * x) / pi
    for (x in c(0.3, 1, 2)) {
      expect_equal(exp(stable_log_half(p[1], p[2])(x)),
                   integrate(f, 0, 40^(1 / p[1]), x = x, subdivisions = 5000, rel.tol = 1e-9)$value, tolerance = 1e-6)
    }
  }
})

test_that("the stable likelihood is continuous at alpha = 1, where it is a Cauchy one", {
  dx <- c(-0.4, 3, 0.2, -5, 1.1)
  v <- pi / 2 * 0.4
  l1 <- sum(dcauchy(dx, 2 * dt * sin(v), 2 * dt * cos(v), log = TRUE))
  for (a in c(0.994, 1, 1.006)) expect_equal(stable_loglik(dx, dt, a, 0.4, log(2)), l1, tolerance = 0.01)
  for (p in list(c(0.7, 0.4, 2), c(1.6, -0.8, 0.5), c(0.7, 1, 2), c(1.6, 1, 2))) {
    expect_equal(unname(stable_par(stable_unpar(c(alpha = p[1], beta = p[2], c = p[3])))), p)
  }
})

test_that("stable_mle recovers the parameters, with regular and irregular durations", {
  skip_if_not_installed("DegradSim")
  set.seed(5)
  for (t in list(0:1000, c(0, cumsum(runif(1000, 0.2, 1.8))))) {
    x <- DegradSim::sim_stable(t, alpha = 1.5, beta = 0.5, c = 1)
    expect_equal(stable_mle(x), c(alpha = 1.5, beta = 0.5, c = 1), tolerance = 0.15)
  }
  r <- stable_mle(x, ci = TRUE, level = 0.999)
  expect_true(all(r$lower < c(1.5, 0.5, 1) & c(1.5, 0.5, 1) < r$upper))
  y <- DegradSim::sim_stable(t, alpha = 0.7, beta = 1, c = 1)
  expect_equal(stable_mle(y, subordinator = TRUE), c(alpha = 0.7, beta = 1, c = 1), tolerance = 0.1)
  s <- stable_mle(y, subordinator = TRUE, ci = TRUE)
  expect_true(is.na(s$lower[2]) && all(s$lower[-2] < s$estimate[-2]) && s$upper[1] < 1)
  expect_error(stable_mle(x, subordinator = TRUE), "strictly positive")
  expect_error(stable_mle(c(0, 1, 1, 2, 3), 0:4), "zero increment")
})
