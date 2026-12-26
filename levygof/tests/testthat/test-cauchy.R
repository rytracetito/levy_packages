test_that("the closed forms of GH, Energy and EEK are the integrals of the articles", {
  set.seed(1)
  w <- rcauchy(12)
  n <- length(w)
  int <- function(f, to) integrate(function(t) vapply(t, f, 0), 0, to, rel.tol = 1e-9, subdivisions = 5000)$value
  phi <- function(t) mean(exp(1i * t * w))
  expect_equal(cauchy_GH(w), 2 * n * int(function(t) Mod(phi(t) - exp(-t))^2 * exp(-5 * t), 10), tolerance = 1e-6)
  z <- cauchy_standardize(w)
  g <- 2 * z / (1 + z^2)
  expect_equal(c(mean(g), mean(1 / (1 + z^2))), c(0, 0.5), tolerance = 1e-7) # équations de vraisemblance
  expect_equal(cauchy_EEK(w), 2 * n * int(function(t) Mod(mean((1i * t - g) * exp(1i * t * z)))^2 * exp(-3 * t), 15),
               tolerance = 1e-6)
  expect_equal(cauchy_EEK(3 * w + 2), cauchy_EEK(w), tolerance = 1e-6)
  # distance d'énergie : écart entre fonctions caractéristiques avec le poids |t|^(-1 - s) / C(s)
  s <- 1 / 3
  C <- 2 * sqrt(pi) * gamma(1 - s / 2) / (s * 2^s * gamma((1 + s) / 2))
  E <- function(x) mean(abs(x - qcauchy(ppoints(2e6)))^s)
  expect_equal(cauchy_energy(w), 2 * sum(vapply(w, E, 0)) - n * 2^s / cos(pi * s / 2) - sum(abs(outer(w, w, "-"))^s) / n,
               tolerance = 1e-3)
  v <- function(u) Mod(phi(exp(u)) - exp(-exp(u)))^2 * exp(-s * u)
  u <- seq(-30, 9, by = 2e-4)
  reste <- exp(-9 * s) / s / n # queue de l'intégrale, où |phi|^2 vaut 1 / n en moyenne
  expect_equal(cauchy_energy(w), 2 * n / C * (sum(vapply(u, v, 0)) * 2e-4 + reste), tolerance = 0.01)
})

test_that("the statistics do not depend on the scale and use the estimate of levyfit", {
  set.seed(3)
  dx <- rcauchy(40, scale = 0.5)
  set.seed(4)
  r1 <- test_adequation(dx, "Cauchy", B = 60)
  set.seed(4)
  r2 <- test_adequation(1000 * dx, "cauchy", B = 60)
  expect_equal(r1$test, tests_disponibles("Cauchy"))
  expect_equal(r1$statistic, r2$statistic, tolerance = 1e-6)
  expect_equal(r1$p.value, r2$p.value)
  expect_false(anyNA(r1$critical.value))
  g <- levyfit::cauchy_mle(levyfit::increments_data(dx))[["gamma"]]
  expect_equal(r1$statistic[1], unname(ks.test(dx, "pcauchy", 0, g)$statistic))
})

test_that("normal, shifted and very heavy-tailed increments are rejected", {
  set.seed(5)
  # contre la loi normale, position fixée à 0, les tests KS, CvM et AD sont peu puissants
  a <- test_adequation(rnorm(200), "Cauchy", test = c("GH", "Energy", "EEK"), B = 99)
  expect_true(all(a$decision == "reject H0"))
  b <- test_adequation(rcauchy(200) + 1.5, "Cauchy", B = 99)
  expect_true(all(b$decision[b$test != "EEK"] == "reject H0")) # EEK estime la position
  d <- test_adequation(rcauchy(200)^3, "Cauchy", B = 99)
  expect_true(all(d$decision[d$test %in% c("AD", "GH", "Energy", "EEK")] == "reject H0"))
  z <- test_adequation(c(0, 0, 0, 1), "Cauchy", test = "KS", B = 10)
  expect_equal(z$decision, "not computed")
})

test_that("gof.levy handles the Cauchy process with the three bridges", {
  set.seed(6)
  plan <- DegradSim::inspection_times("decreasing", n = 25, n_traj = 2, tmax = c(30, 40), digits = 1)
  x <- DegradSim::sim_cauchy(plan, gamma = 0.5)
  for (m in c("Bridge", "MultiBridge", "ExtBridge")) {
    r <- gof.levy(x, "Cauchy", method = m, B = 20)
    expect_named(r$parameters, "gamma")
    expect_true(all(r$results$decision != "not computed"))
  }
})
