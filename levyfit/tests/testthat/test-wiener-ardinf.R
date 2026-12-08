skip_if_not(requireNamespace("DegradSim", quietly = TRUE) &&
              "effect" %in% names(formals(DegradSim::sim_maintained)))

sim <- function(scheme = "complete", n_traj = 1, seed = 1) {
  set.seed(seed)
  DegradSim::sim_maintained(seq(0, 60, by = 1), tau = seq(5, 55, by = 5), rho = 0.75,
                            sim = DegradSim::sim_wiener, mu = 1, sigma = 1.5,
                            effect = "ARDinf", n_traj = n_traj, scheme = scheme)
}

test_that("the complete scheme gives rho exactly and the Wiener MLE on the increments", {
  y <- sim()
  f <- wiener_ardinf_mle(y)
  expect_equal(attr(f, "scheme"), "complete")
  expect_equal(f[["rho"]], 0.75)
  d <- y[[1]]
  i <- seq_len(nrow(d))[-1]
  pure <- !(d$position[i - 1] == "before" & d$position[i] == "after")
  dy <- diff(d$X)[pure]
  dt <- diff(d$t)[pure]
  expect_equal(f[["mu"]], sum(dy) / 60)
  expect_equal(f[["sigma2"]], mean((dy - f[["mu"]] * dt)^2 / dt))
})

test_that("the jumps scheme is the weighted regression of Z_j on Z_{j-1} and the time between maintenances", {
  y <- sim("jumps", n_traj = 3)
  f <- wiener_ardinf_mle(y)
  z <- unlist(lapply(y, function(d) d$X))
  zp <- unlist(lapply(y, function(d) c(0, d$X[-nrow(d)])))
  dt <- unlist(lapply(y, function(d) diff(c(0, d$t))))
  b <- coef(lm(z ~ 0 + zp + dt, weights = 1 / dt))
  expect_equal(f[["rho"]], 1 - b[[1]])
  expect_equal(f[["mu"]], -b[[2]] / (1 - b[[1]]))
  expect_equal(wiener_ardinf_mle(sim("complete", 3), scheme = "jumps"), f)
})

test_that("the estimates maximize the likelihood of the observed jumps", {
  y <- sim("general", n_traj = 2)
  f <- wiener_ardinf_mle(y)
  ll <- function(mu, s2, rho) {
    sum(vapply(y, function(d) {
      tau <- seq(5, 55, by = 5)
      m <- findInterval(d$t, tau, left.open = TRUE)
      i <- seq_len(nrow(d))[-1]
      cut <- m[i] != m[i - 1]
      dt <- diff(d$t)
      s <- d$t[i - 1]; u <- d$t[i]; tj <- tau[pmax(m[i], 1)]
      a <- ifelse(cut, (1 - rho) * (tj - s) + u - tj, dt)
      v <- ifelse(cut, (1 - rho)^2 * (tj - s) + u - tj, dt)
      z <- diff(d$X) + ifelse(cut, rho * d$X[i - 1], 0)
      sum(dnorm(z, mu * a, sqrt(s2 * v), log = TRUE))
    }, 0))
  }
  best <- ll(f[["mu"]], f[["sigma2"]], f[["rho"]])
  for (e in c(-0.01, 0.01)) {
    expect_lt(ll(f[["mu"]] + e, f[["sigma2"]], f[["rho"]]), best)
    expect_lt(ll(f[["mu"]], f[["sigma2"]] + e, f[["rho"]]), best)
    expect_lt(ll(f[["mu"]], f[["sigma2"]], f[["rho"]] + e), best)
  }
})

test_that("the estimates are close to the true values with many trajectories", {
  for (s in c("complete", "before", "after", "general")) {
    f <- wiener_ardinf_mle(sim(s, n_traj = 200))
    expect_equal(attr(f, "scheme"), s)
    expect_equal(unname(f[c("mu", "sigma2", "rho")]), c(1, 2.25, 0.75), tolerance = 0.05)
  }
  f <- wiener_ardinf_mle(sim("jumps", n_traj = 500))
  expect_equal(unname(f[c("mu", "sigma2", "rho")]), c(1, 2.25, 0.75), tolerance = 0.1)
})

test_that("imposing a scheme on complete data gives the scheme simulated directly", {
  y <- sim("complete", n_traj = 2)
  for (s in c("before", "after", "general")) {
    z <- lapply(y, function(d) d[d$position == "inspection" | d$position == c(before = "before", after = "after", general = "")[[s]], ])
    attributes(z) <- attributes(y)
    expect_equal(wiener_ardinf_mle(y, scheme = s), wiener_ardinf_mle(z, scheme = s))
  }
})

test_that("s2 is n / (n - 1) times sigma2 and the errors are clear", {
  f <- wiener_ardinf_mle(sim("after"))
  n <- 60
  expect_equal(f[["s2"]] / f[["sigma2"]], n / (n - 1))
  expect_error(wiener_ardinf_mle(sim("jumps"), scheme = "after"), "jumps")
  y <- sim("complete", n_traj = 2)
  y[[2]] <- y[[2]][y[[2]]$position != "after", ]
  expect_error(wiener_ardinf_mle(y), "same scheme")
  expect_error(wiener_ardinf_mle(data.frame(t = 0:3, X = 0:3)), "tau")
})
