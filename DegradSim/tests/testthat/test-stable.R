tg <- seq(0, 10, by = 0.5)
A15 <- function(t) t^1.5

# Fonction de répartition par inversion de la fonction caractéristique, s = c dt
pstable <- function(x, alpha, beta, s) {
  k <- beta * tan(pi * alpha / 2)
  f <- function(u, x) exp(-s * u^alpha) * sin(s * k * u^alpha - u * x) / u
  vapply(x, function(x) 0.5 - integrate(f, 0, (40 / s)^(1 / alpha), x = x, subdivisions = 5000, stop.on.error = FALSE)$value / pi, 0)
}
p12 <- function(x, s) 2 * pnorm(-s / sqrt(x))
increments <- function(x) unlist(attr(x, "dx"))

test_that("the stable-1/2 and Cauchy increments have their exact distribution", {
  set.seed(31)
  expect_gt(ks.test(increments(sim_stable12(tg, c = 0.8, n_traj = 200)), p12, s = 0.8 * 0.5)$p.value, 0.01)
  expect_gt(ks.test(increments(sim_cauchy(tg, gamma = 0.8, n_traj = 200)), pcauchy, scale = 0.8 * 0.5)$p.value, 0.01)
})

test_that("the strictly stable increments have the characteristic function of the model", {
  set.seed(32)
  for (p in list(c(0.8, 1), c(1.3, -0.6), c(1.5, 0.5), c(1.8, 1))) {
    x <- sim_stable(c(0, 0.7), alpha = p[1], beta = p[2], c = 1.2, n_traj = 500)
    expect_gt(ks.test(x[2, -1], pstable, alpha = p[1], beta = p[2], s = 1.2 * 0.7)$p.value, 0.01)
  }
})

test_that("sim_stable contains the stable-1/2 and Cauchy processes", {
  set.seed(33)
  x <- increments(sim_stable(tg, alpha = 0.5, beta = 1, c = 0.8, n_traj = 200))
  expect_gt(ks.test(x, p12, s = 0.4)$p.value, 0.01)
  x <- increments(sim_stable(tg, alpha = 1, beta = 0, c = 0.8, n_traj = 200))
  expect_gt(ks.test(x, pcauchy, scale = 0.4)$p.value, 0.01)
})

test_that("the subordinators are increasing", {
  set.seed(34)
  expect_true(all(increments(sim_stable12(tg, c = 1, n_traj = 50)) > 0))
  expect_true(all(increments(sim_stable(tg, alpha = 0.7, beta = 1, c = 1, n_traj = 50)) > 0))
})

test_that("the time-scaled increments have their exact distribution", {
  set.seed(35)
  s <- A15(5) - A15(2)
  expect_gt(ks.test(unclass(sim_stable12(c(0, 2, 5), A = A15, n_traj = 1000))[3, -1], p12, s = A15(5))$p.value, 0.01)
  dx <- sapply(attr(sim_cauchy(c(0, 2, 5), A = A15, n_traj = 1000), "dx"), `[`, 2)
  expect_gt(ks.test(dx, pcauchy, scale = s)$p.value, 0.01)
  dx <- sapply(attr(sim_stable(c(0, 2, 5), alpha = 1.5, beta = 0.5, A = A15, n_traj = 500), "dx"), `[`, 2)
  expect_gt(ks.test(dx, pstable, alpha = 1.5, beta = 0.5, s = s)$p.value, 0.01)
})

test_that("a linear A gives the process with the corresponding parameter", {
  A2 <- function(t) 2 * t
  pairs <- list(list(function() sim_stable12(tg, c = 2), function() sim_stable12(tg, A = A2)),
                list(function() sim_cauchy(tg, gamma = 2), function() sim_cauchy(tg, A = A2)),
                list(function() sim_stable(tg, 1.5, 0.5, c = 2), function() sim_stable(tg, 1.5, 0.5, A = A2)),
                list(function() sim_nig(tg, 2, 0.5, delta = 2, mu = 0.4), function() sim_nig(tg, 2, 0.5, mu = 0.2, A = A2)))
  for (p in pairs) {
    set.seed(36); x <- p[[1]]()
    set.seed(36); y <- p[[2]]()
    expect_equal(as.vector(x), as.vector(y))
  }
})

test_that("the increment is 0 where A is constant", {
  set.seed(37)
  A <- function(t) pmin(t, 3) + pmax(t - 6, 0)
  for (x in list(sim_stable12(0:9, A = A), sim_cauchy(0:9, A = A), sim_stable(0:9, 1.5, 0.5, A = A),
                 sim_stable(0:9, 0.7, 1, A = A), sim_nig(0:9, 2, 0.5, mu = 0.2, A = A))) {
    expect_equal(unname(which(attr(x, "dx")[[1]] == 0)), 4:6)
    expect_true(all(is.finite(x)))
  }
})

test_that("sim_nig with A has the moments of the time-scaled NIG process", {
  set.seed(38)
  x <- sim_nig(tg, 2, 0.5, mu = 0.2, A = A15, n_traj = 4000)
  v <- x[nrow(x), -1]
  ga <- sqrt(2^2 - 0.5^2)
  expect_equal(mean(v), (0.2 + 0.5 / ga) * A15(10), tolerance = 0.03)
  expect_equal(var(v), 4 * A15(10) / ga^3, tolerance = 0.08)
  expect_equal(attr(x, "model"), "time-scaled NIG")
})

test_that("results, printing, plot and maintenance work as for the other processes", {
  sims <- list(function(t, ...) sim_stable12(t, c = 1, ...), function(t, ...) sim_cauchy(t, gamma = 1, ...),
               function(t, ...) sim_stable(t, alpha = 1.5, beta = 0.5, c = 1, ...))
  for (f in sims) {
    x <- f(tg, n_traj = 3)
    expect_equal(dim(x), c(length(tg), 4L))
    expect_output(print(x), "simulation method: RWA")
    expect_s3_class(plot_traj(x), "ggplot")
    y <- f(list(c(0, 1, 3), c(0, 2, 4, 6)))
    expect_equal(vapply(y, nrow, 0L), c(3L, 4L))
    expect_equal(traj_df(y, increments = TRUE)$dX[2:3], attr(y, "dx")[[1]])
    expect_s3_class(sim_maintained(tg, tau = c(3.2, 6.1), rho = 0.5, sim = f), "DegradSim")
  }
  x <- sim_cauchy(tg, A = A15)
  expect_output(print(x), "time-scaling function")
  expect_false(any(grepl("parameters", capture.output(print(x)))))
})

test_that("invalid parameters are refused", {
  expect_error(sim_stable12(tg), "c is missing")
  expect_error(sim_stable12(tg, c = 0), "positive")
  expect_error(sim_stable12(tg, c = 1, A = A15), "not both")
  expect_error(sim_cauchy(tg), "gamma is missing")
  expect_error(sim_cauchy(tg, gamma = -1), "positive")
  expect_error(sim_cauchy(tg, gamma = 1, A = A15), "not both")
  expect_error(sim_stable(tg, alpha = 2, beta = 0, c = 1), "alpha")
  expect_error(sim_stable(tg, alpha = 0, beta = 0, c = 1), "alpha")
  expect_error(sim_stable(tg, alpha = 1.5, beta = 1.2, c = 1), "beta")
  expect_error(sim_stable(tg, alpha = 1, beta = 0.5, c = 1), "strictly stable")
  expect_error(sim_stable(tg, alpha = 1.5, beta = 0), "c is missing")
  expect_error(sim_stable(tg, alpha = 1.5, beta = 0, c = 1, A = A15), "not both")
  expect_error(sim_nig(tg, 2, 0.5, mu = 0), "delta is missing")
  expect_error(sim_nig(tg, 2, 0.5, delta = 1, mu = 0, A = A15), "not both")
})

bridge_sims <- list(
  stable12 = list(f = function(...) sim_stable12(..., c = 0.8), p = function(q) p12(q, 0.8 * 5)),
  cauchy = list(f = function(...) sim_cauchy(..., gamma = 0.8), p = function(q) pcauchy(q, scale = 0.8 * 5)),
  stable = list(f = function(...) sim_stable(..., alpha = 1.5, beta = 0.5, c = 0.8), p = function(q) pstable(q, 1.5, 0.5, 0.8 * 5)),
  nig = list(f = function(...) sim_nig(..., alpha = 2, beta = 0.5, delta = 1, mu = 0.2), p = NULL)
)

test_that("Bridge gives the same forms of result as RWA and the distribution of the increments", {
  t5 <- seq(0, 100, by = 5)
  set.seed(41)
  for (s in bridge_sims) {
    x <- s$f(t5, method = "Bridge", n_traj = 40)
    expect_equal(dim(x), c(21L, 41L))
    expect_equal(attr(x, "method"), "Bridge")
    expect_null(attr(x, "dx"))
    dx <- as.vector(diff(unclass(x)[, -1]))
    if (is.null(s$p)) expect_gt(ks.test(dx, increments(s$f(t5, n_traj = 1000)))$p.value, 0.001)
    else expect_gt(ks.test(dx, s$p)$p.value, 0.001)
    expect_equal(vapply(s$f(list(c(0, 1, 3), c(0, 2, 4, 6)), method = "Bridge"), nrow, 0L), c(3L, 4L))
  }
})

test_that("Bridge with a time-scaling function, constant where A is constant", {
  set.seed(42)
  A <- function(t) pmin(t, 3) + pmax(t - 6, 0)
  for (x in list(sim_stable12(0:9, A = A, method = "Bridge"), sim_cauchy(0:9, A = A, method = "Bridge"),
                 sim_stable(0:9, 1.5, 0.5, A = A, method = "Bridge"), sim_nig(0:9, 2, 0.5, mu = 0.2, A = A, method = "Bridge"))) {
    expect_equal(unname(which(diff(x[, 2]) == 0)), 4:6)
    expect_match(attr(x, "model"), "time-scaled")
  }
})
