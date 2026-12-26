int <- function(f, a, b) integrate(function(t) vapply(t, f, 0), a, b, rel.tol = 1e-9, subdivisions = 5000)$value

test_that("NIG: distribution function and ECF agree with numerical integration", {
  set.seed(1)
  for (q in list(c(1, 1, 1), c(0.1, 2, 0.3), c(300, 5, 1))) {
    p <- c(c = q[1], theta = q[2], sigma = q[3])
    y <- rnig(40, p)
    a <- pit_nig(y, p)
    expect_equal(a$F, pit_numeric(y, safe_density(function(x) dnig_log(x, p)), split = 0)$F, tolerance = 1e-8)
    expect_equal(a$F + a$S, rep(1, 40))
  }
  p <- c(c = 1.2, theta = 0.5, sigma = 1)
  y <- rnig(10, p)
  s <- sqrt(1 + 0.5^2 / 1.44)
  phi <- function(u) exp(1.44 * (1 - sqrt(1 - (2i * 0.5 * u - u^2) / 1.44)))
  expect_equal(nig_ECF(y, p), 20 * int(function(t) Mod(mean(exp(1i * t * y / s)) - phi(t / s))^2 * exp(-t), 0, 40),
               tolerance = 1e-6)
})

test_that("NIG: the limit distributions are continuous limits of the model", {
  set.seed(2)
  y <- rnorm(30)
  a <- c(c = Inf, theta = 0, sigma = 1)
  b <- c(c = 900, theta = 0, sigma = 1)
  expect_equal(pit_nig(y, a)$F, pit_nig(y, b)$F, tolerance = 1e-5)
  expect_equal(nig_ECF(y, a), nig_ECF(y, b), tolerance = 1e-4)
  a <- c(c = 2, theta = 2, sigma = 0)
  b <- c(c = 2, theta = 2, sigma = 0.01)
  y <- rnig(30, a)
  expect_equal(pit_nig(y, a)$F, pit_nig(y, b)$F, tolerance = 1e-3)
  expect_equal(pit_nig(-y, c(c = 2, theta = -2, sigma = 0))$S, rev(pit_nig(y, a)$F))
  d <- levyfit::increments_data(rnorm(100, 1))
  p <- fit_nig(d)
  expect_true(is.finite(p[["theta"]]))
})

test_that("stable: distribution function, ECF and energy agree with numerical integration", {
  set.seed(3)
  expect_equal(pit_stable(c(-1, 0.3, 2), 2, 0)$F, pnorm(c(-1, 0.3, 2), sd = sqrt(2)), tolerance = 1e-9)
  expect_equal(pit_stable(c(-1, 0.3, 2), 1, 0)$F, pcauchy(c(-1, 0.3, 2)), tolerance = 1e-9)
  expect_equal(pit_stable(c(0.1, 1, 50), 0.5, 1)$F, 2 * pnorm(-1 / sqrt(c(0.1, 1, 50))), tolerance = 1e-9)
  for (q in list(c(1.5, 0.5), c(0.7, 0.4), c(1.1, 1))) {
    w <- pmax(pmin(rstable(10, q[1], q[2]), 20 + (1:10) / 10), -20 - (1:10) / 10)
    phi <- function(t) exp(-t^q[1] * (1 - 1i * q[2] * tan(pi * q[1] / 2)))
    expect_equal(stable_ECF(w, q[1], q[2]),
                 20 * int(function(t) Mod(mean(exp(1i * t * w)) - phi(t))^2 * exp(-2.5 * t), 0, 15), tolerance = 1e-5)
  }
  expect_equal(stable_energy(w <- rcauchy(20), 1, 0), cauchy_energy(w), tolerance = 1e-6)
})

test_that("stable subordinator: distribution function, Laplace and BDMPP", {
  set.seed(4)
  expect_equal(pit_sub(c(0.05, 1, 30), 0.5)$F, 2 * pnorm(-1 / sqrt(2 * c(0.05, 1, 30))), tolerance = 1e-9)
  w <- rexp(12)
  expect_equal(sub_Laplace(w, 0.7), 12 * int(function(u) (mean(exp(-u * w)) - exp(-u^0.7))^2 * exp(-0.2 * u), 0, 300),
               tolerance = 1e-5)
  expect_equal(mean(exp(-sub_standardize(5 * w))), exp(-1), tolerance = 1e-8)
  expect_equal(sub_BDMPP(sub_standardize(5 * w)), sub_BDMPP(sub_standardize(w)), tolerance = 1e-6)
  z <- replicate(300, sub_BDMPP(sub_standardize(rstable(300, 0.6, 1))))
  expect_lt(abs(mean(z)), 0.25)
  expect_lt(abs(sd(z) - 1), 0.2)
})

test_that("clear alternatives are rejected", {
  set.seed(5)
  a <- test_adequation(rnorm(80, 3 * sample(c(-1, 1), 80, TRUE)), "NIG", B = 39)
  expect_equal(a$test, tests_disponibles("NIG"))
  expect_true(all(a$decision == "reject H0"))
  b <- test_adequation(rgamma(60, 3), "StableSub", B = 39)
  expect_true(all(b$decision == "reject H0"))
  expect_true(is.na(b$critical.value[b$test == "BDMPP"]))
  expect_true(all(test_adequation(c(1, 2, -1, 3), "StableSub", B = 5)$p.value == 0))
  s <- test_adequation(rnorm(50, 3), "Stable", B = 39)
  expect_true(all(s$decision == "reject H0"))
})

test_that("gof.levy handles the NIG and stable processes with irregular inspections", {
  set.seed(6)
  t <- DegradSim::inspection_times("decreasing", n = 25, tmax = 30, digits = 1)$time
  x <- list(NIG = DegradSim::sim_nig(t, alpha = 1, beta = 0.5, delta = 1, mu = 0),
            Stable = DegradSim::sim_stable(t, alpha = 1.5, beta = 0.5, c = 1),
            StableSub = DegradSim::sim_stable(t, alpha = 0.6, beta = 1, c = 1))
  for (m in names(x)) {
    r <- gof.levy(x[[m]], m, B = 5)
    expect_false(r$regular)
    expect_true(all(r$results$decision != "not computed"))
  }
  traj <- as_trajectories(DegradSim::sim_wiener(t, mu = 1, sigma = 1))
  for (p in list(c(c = Inf, theta = 1, sigma = 1), c(c = 1, theta = 1, sigma = 1))) {
    expect_length(bridge_trajectories(traj, "NIG", p, "Bridge"), 1)
  }
  expect_length(bridge_trajectories(traj, "Stable", c(alpha = 2, beta = 0, c = 0.5), "ExtBridge"), 1)
  up <- as_trajectories(DegradSim::sim_ig(t, mu = 1, eta = 1))
  expect_true(all(unlist(attr(bridge_trajectories(up, "NIG", c(c = 1, theta = 1, sigma = 0), "Bridge"), "dx")) > 0))
})
