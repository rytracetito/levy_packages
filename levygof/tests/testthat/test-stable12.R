test_that("the closed form of LM is the integral of the article", {
  set.seed(1)
  w <- 1 / rnorm(15)^2
  w <- w * mean(1 / w)
  n <- length(w)
  f <- function(t) vapply(t, function(s) (mean(exp(-s * w)) - mean(outer(w, w, function(x, y) exp(-s * (x + y) / 4)))) *
                            exp(-s) * s^1.5, 0)
  expect_equal(levy_LM(w), sqrt(n) * abs(integrate(f, 0, Inf, rel.tol = 1e-9)$value), tolerance = 1e-6)
})

test_that("the null quantiles are those published in the articles (n = 20)", {
  set.seed(2)
  T0 <- replicate(10000, {
    u <- rnorm(20)^2
    w <- mean(u) / u
    c(levy_KB(w), levy_LM(w))
  })
  expect_equal(unname(quantile(T0[1, ], c(0.025, 0.975))), c(-1.378, 3.292), tolerance = 0.05)
  expect_equal(unname(quantile(T0[2, ], 0.95)), 0.2966, tolerance = 0.05)
})

test_that("the statistics do not depend on the scale and use the estimate of levyfit", {
  set.seed(3)
  dx <- (0.5 / rnorm(40))^2
  set.seed(4)
  r1 <- test_adequation(dx, "Stable12", B = 60)
  set.seed(4)
  r2 <- test_adequation(1000 * dx, "stable12", B = 60)
  expect_equal(r1$test, tests_disponibles("Stable12"))
  expect_equal(r1$statistic, r2$statistic)
  expect_equal(r1$p.value, r2$p.value)
  expect_equal(is.na(r1$critical.value), r1$test == "KB")
  c2 <- levyfit::stable12_mle(levyfit::increments_data(dx))[["c"]]^2
  p <- function(x) 2 * pnorm(-sqrt(c2 / x))
  expect_equal(r1$statistic[1], unname(ks.test(dx, p)$statistic))
})

test_that("KB rejects on both sides and the other models are rejected", {
  set.seed(5)
  a <- test_adequation(rlnorm(100, 0, 0.5), "Stable12", B = 199)
  expect_true(all(a$decision == "reject H0"))
  b <- test_adequation(rlnorm(200, 0, 3), "Stable12", test = "KB", B = 199)
  expect_gt(a$statistic[a$test == "KB"], 0)
  expect_lt(b$statistic, 0)
  expect_equal(b$decision, "reject H0")
  expect_equal(test_adequation(c(1, 0, 2, 3), "Stable12", test = "KS")$p.value, 0)
})

test_that("gof.levy handles the stable-1/2 subordinator with the three bridges", {
  set.seed(6)
  plan <- DegradSim::inspection_times("decreasing", n = 25, n_traj = 2, tmax = c(30, 40), digits = 1)
  x <- DegradSim::sim_stable12(plan, c = 0.5)
  for (m in c("Bridge", "MultiBridge", "ExtBridge")) {
    r <- gof.levy(x, "Stable12", method = m, B = 20)
    expect_named(r$parameters, "c")
    expect_true(all(r$increments$dx > 0))
    expect_true(all(r$results$decision != "not computed"))
    if (m != "Bridge") expect_true("all" %in% r$results$group)
  }
  r <- gof.levy(DegradSim::sim_stable12(0:40, c = 0.5), "Stable12", test = "KB", B = 20)
  expect_null(r$bridge)
  expect_output(print(r), "Stable12")
})
