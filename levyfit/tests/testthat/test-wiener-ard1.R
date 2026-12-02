# Trajectoire Wiener avec maintenance ARD1, observée selon un schéma (sans DegradSim)
sim_ard1 <- function(t, tau, mu, sigma2, rho, scheme = "complete") {
  g <- sort(unique(c(t, tau)))
  X <- c(0, cumsum(rnorm(length(g) - 1, mu * diff(g), sqrt(sigma2 * diff(g)))))
  X_tau <- c(0, X[match(tau, g)])
  m <- findInterval(g, tau, left.open = TRUE)
  d <- rbind(data.frame(t = g, X = X - rho * X_tau[m + 1], position = ifelse(g %in% tau, "before", "inspection")),
             data.frame(t = tau, X = (1 - rho) * X_tau[-1], position = "after"))
  d <- d[order(d$t, d$position == "after"), ]
  kept <- switch(scheme, complete = c("inspection", "before", "after"), before = c("inspection", "before"),
                 after = c("inspection", "after"), general = "inspection")
  d <- d[d$position %in% kept, ]
  rownames(d) <- NULL
  d
}

# Vraisemblance exacte, indépendante des formules du package : les niveaux observés sont un vecteur gaussien
exact_mle <- function(paths, tau) {
  pieces <- lapply(paths, function(d) {
    d <- d[d$t > 0, ]
    g <- sort(unique(c(d$t, tau)))
    m <- findInterval(d$t, tau, left.open = TRUE) + (d$position == "after")
    B0 <- outer(match(d$t, g), seq_along(g), `==`) * 1
    Bt <- outer(c(NA, match(tau, g))[m + 1], seq_along(g), `==`) * 1
    Bt[is.na(Bt)] <- 0
    list(y = d$X, g = g, K = outer(g, g, pmin), B0 = B0, Bt = Bt)
  })
  prof <- function(rho, full = FALSE) {
    if (!full) return(tryCatch(prof_value(rho), error = function(e) Inf))
    prof_value(rho, TRUE)
  }
  prof_value <- function(rho, full = FALSE) {
    s <- lapply(pieces, function(p) {
      B <- p$B0 - rho * p$Bt
      V <- B %*% p$K %*% t(B)
      list(V = V, a = drop(B %*% p$g), y = p$y)
    })
    mu <- sum(sapply(s, function(q) sum(q$a * solve(q$V, q$y)))) / sum(sapply(s, function(q) sum(q$a * solve(q$V, q$a))))
    Q <- sum(sapply(s, function(q) { r <- q$y - mu * q$a; sum(r * solve(q$V, r)) }))
    n <- sum(sapply(s, function(q) length(q$y)))
    if (full) return(c(mu = mu, sigma2 = Q / n, rho = rho))
    n / 2 * log(Q / n) + sum(sapply(s, function(q) determinant(q$V)$modulus)) / 2
  }
  grid <- seq(-2, 3, length.out = 501)
  i <- which.min(sapply(grid, prof))
  prof(optimize(prof, grid[c(max(1, i - 1), min(501, i + 1))])$minimum, TRUE)
}

fit <- function(...) as.numeric(wiener_ard1_mle(...)[c("mu", "sigma2", "rho")])

test_that("s2 is the corrected version of sigma2 in the four schemes (Leroy, 2024, appendix A.2)", {
  set.seed(8)
  tau <- c(6, 12, 18)
  d <- sim_ard1(seq(0, 24, by = 2), tau, 2, 5, 0.5)
  N <- sum(d$position == "inspection") - 2
  k <- length(tau)
  for (s in c("complete", "before", "after", "general")) {
    x <- if (s %in% c("after", "general")) d[-nrow(d), ] else d
    e <- wiener_ard1_mle(x, tau, scheme = s)
    n <- switch(s, complete = , before = N + k + 1, after = N + k, general = N)
    expect_named(e, c("mu", "sigma2", "rho", "s2"))
    expect_equal(e[["s2"]], n / (n - 1) * e[["sigma2"]])
  }
})

test_that("the complete scheme gives the Wiener MLE of the increments, without rho", {
  set.seed(1)
  d <- sim_ard1(0:20, c(5, 10, 15), mu = 2, sigma2 = 2, rho = 0.5)
  e <- wiener_ard1_mle(d, c(5, 10, 15))
  keep <- !(d$position[-1] == "after")
  w <- wiener_mle(increments_data(diff(d$X)[keep], diff(d$t)[keep]))
  expect_equal(unname(e[c("mu", "sigma2", "s2")]), unname(w[c("mu", "sigma2", "s2")]))
  expect_true(is.na(e[["rho"]]))
  expect_equal(attr(e, "scheme"), "complete")
})

test_that("the schemes before, after and general give the exact MLE, regular or irregular times", {
  cases <- list(list(t = seq(0, 24, by = 2), tau = c(6, 12, 18)),
                list(t = c(0, 1, 2.5, 7, 12.2, 12.6, 15, 18, 21), tau = c(4, 11, 13)))
  for (cs in cases) for (s in c("before", "after", "general")) {
    set.seed(2)
    for (r in 1:5) {
      d <- sim_ard1(cs$t, cs$tau, mu = 2, sigma2 = 5, rho = 0.5, scheme = s)
      expect_equal(suppressWarnings(fit(d, cs$tau)), as.numeric(exact_mle(list(d), cs$tau)),
                   tolerance = 1e-3)
    }
  }
})

test_that("scheme before works without inspection between two maintenances", {
  set.seed(3)
  tau <- seq(5, 55, by = 5)
  d <- sim_ard1(c(0, 60), tau, mu = 2, sigma2 = 4, rho = 0.6, scheme = "before")
  expect_equal(nrow(d), length(tau) + 2)
  expect_equal(fit(d, tau), as.numeric(exact_mle(list(d), tau)), tolerance = 1e-3)
})

test_that("several trajectories are pooled, possibly with their own times", {
  set.seed(4)
  tau <- c(6, 12, 18)
  paths <- list(sim_ard1(seq(0, 24, by = 2), tau, 2, 5, 0.5, "general"),
                sim_ard1(c(0, 1, 5, 7, 10, 14, 16, 20, 23), tau, 2, 5, 0.5, "general"),
                sim_ard1(seq(0, 24, by = 3), tau, 2, 5, 0.5, "general"))
  expect_equal(fit(paths, tau), as.numeric(exact_mle(paths, tau)), tolerance = 1e-3)
})

test_that("an imposed scheme removes the observations it does not see", {
  set.seed(5)
  d <- sim_ard1(seq(0, 24, by = 2), c(6, 12, 18), 2, 5, 0.5)
  for (s in c("before", "after", "general")) {
    expect_equal(wiener_ard1_mle(d, c(6, 12, 18), scheme = s),
                 wiener_ard1_mle(d[d$position %in% c("inspection", sub("general", "", s)), ], c(6, 12, 18)))
  }
})

test_that("the estimates are close to the true values with many trajectories", {
  set.seed(6)
  tau <- c(6, 12, 18)
  for (s in c("before", "after", "general")) {
    paths <- replicate(200, sim_ard1(seq(0, 24, by = 2), tau, 2, 5, 0.5, s), simplify = FALSE)
    e <- fit(paths, tau)
    expect_equal(e, c(2, 5, 0.5), tolerance = 0.1)
  }
})

test_that("non identifiable data and wrong data give clear messages", {
  set.seed(7)
  tau <- c(5, 10, 15)
  d <- sim_ard1(c(0, 20), tau, 2, 2, 0.5, "after")
  d <- d[d$position == "after" | d$t == 0, ]
  expect_warning(e <- wiener_ard1_mle(d, tau), "not identifiable")
  expect_true(all(is.na(e)))
  d <- sim_ard1(c(0, 7, 12, 18, 20), tau, 2, 2, 0.5, "general")
  expect_error(wiener_ard1_mle(d, tau), "at least one inspection")
  d <- sim_ard1(c(0, 2, 7, 12, 17, 20), tau, 2, 2, 0.5)
  expect_error(wiener_ard1_mle(d[-4, ], tau), "same way")
  expect_error(wiener_ard1_mle(d[-1, ], tau), "t = 0")
  expect_error(wiener_ard1_mle(d), "tau")
  expect_error(wiener_ard1_mle(d, tau, scheme = "other"))
})
