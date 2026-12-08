#' Maximum likelihood estimation for the Wiener process with ARD1 maintenance
#'
#' Computes the maximum likelihood estimator (MLE) of the drift \eqn{\mu}, the
#' variance \eqn{\sigma^2} and the maintenance efficiency \eqn{\rho} of a
#' Wiener degradation process with imperfect maintenance actions of type ARD1,
#' from one or several trajectories, under the four observation schemes of
#' Leroy (2024, chapter 2). The maintenance and inspection times can be regular
#' or not.
#'
#' @section Model:
#' The underlying process is the Wiener process \eqn{X_t = \mu t + \sigma B_t}
#' (see [wiener_mle()]). Maintenance actions are instantaneous and take place at
#' the times \eqn{0 < \tau_1 < \dots < \tau_k}. Each maintenance removes the
#' proportion \eqn{\rho} of the degradation accumulated since the previous
#' maintenance (Mercier and Castro, 2019; Leroy, 2024, section 2.1.2): the
#' degradation \eqn{Y} of the maintained system is
#' \deqn{Y_t = X_t - \rho X_{\tau_j}, \qquad \tau_j < t < \tau_{j+1},}
#' with \eqn{X_{\tau_0} = 0}, and just before and just after the \eqn{j}-th
#' maintenance
#' \deqn{Y_{\tau_j^-} = X_{\tau_j} - \rho X_{\tau_{j-1}}, \qquad
#' Y_{\tau_j^+} = (1 - \rho) X_{\tau_j}.}
#' The trajectories simulated by `DegradSim::sim_maintained()` follow this
#' model.
#'
#' @section Observation schemes:
#' Between two maintenances, \eqn{Y} is observed at inspection times. At a
#' maintenance time, the level is observed (Leroy, 2024, section 2.1.3):
#' * `"complete"`: just before and just after the maintenance;
#' * `"before"`: just before, not just after;
#' * `"after"`: just after, not just before;
#' * `"general"`: neither just before nor just after.
#'
#' The scheme is the same for all the maintenances of a trajectory. It is read
#' from the column `position` of the data (`"inspection"`, `"before"` or
#' `"after"`), or imposed with the argument `scheme`: the observations that the
#' chosen scheme does not see are then removed, which allows to compare the
#' schemes on the same trajectories, as in Leroy (2024, section 2.3).
#'
#' @section Likelihood:
#' The observations are of two kinds (Leroy, 2024, section 2.2).
#' * **Increments** between two observations with no maintenance between them:
#'   increments of \eqn{X}, independent, of distribution
#'   \eqn{\mathcal{N}(\mu \Delta t, \sigma^2 \Delta t)}.
#' * **Observed jumps** between the last observation before a maintenance and
#'   the first observation after it. Their distribution given the past
#'   depends on the scheme:
#'   * `"complete"`: the jump is \eqn{-\rho} times the degradation accumulated
#'     since the previous maintenance, entirely determined by the past. It
#'     brings no information on \eqn{\mu} and \eqn{\sigma^2}, and \eqn{\rho} is
#'     not estimated (Leroy, 2024, section 2.2.1). The MLE is that of
#'     [wiener_mle()] computed on the increments, equations (2.9) and (2.10).
#'   * `"before"`: the level just after the maintenance is a known function of
#'     the levels observed just before the maintenances,
#'     \eqn{Y_{\tau_j^+} = (1 - \rho) \sum_{i=1}^{j} \rho^{j-i} Y_{\tau_i^-}}
#'     (equation (2.12)), so that the next observation minus this level is a
#'     normal increment (equations (2.13) to (2.15)). This also holds without
#'     inspection between two maintenances.
#'   * `"after"`: the jump is
#'     \eqn{-\rho} times the observed degradation accumulated since the
#'     previous maintenance plus \eqn{(1 - \rho)} times an increment of
#'     \eqn{X}, of variance \eqn{\sigma^2 (1 - \rho)^2 \Delta t}
#'     (equations (2.20) to (2.22)).
#'   * `"general"`: two consecutive jumps share an unobserved increment, so the
#'     jumps form a Gaussian vector with a tridiagonal covariance matrix
#'     \eqn{\sigma^2 \Sigma(\rho)} (equations (2.26) to (2.31)). At least one
#'     inspection is needed between two maintenances.
#'
#' In every scheme, for a given \eqn{\rho}, the observations \eqn{z(\rho)}
#' (increments and jumps corrected by the observed past) are therefore a
#' Gaussian vector of mean \eqn{\mu\, a(\rho)} and covariance
#' \eqn{\sigma^2 V(\rho)}, where \eqn{V(\rho)} is diagonal except for the jumps
#' of the general scheme. The log-likelihood of the \eqn{n} observations of all
#' the trajectories is
#' \deqn{\ell(\mu, \sigma^2, \rho) = -\frac{n}{2} \ln(2 \pi \sigma^2)
#'   - \frac{1}{2} \ln \det V(\rho)
#'   - \frac{1}{2 \sigma^2} (z - \mu a)^\top V^{-1} (z - \mu a).}
#'
#' @section Maximum likelihood estimator:
#' For a given \eqn{\rho}, the MLE of \eqn{\mu} and \eqn{\sigma^2} is explicit:
#' \deqn{\hat\mu(\rho) = \frac{a^\top V^{-1} z}{a^\top V^{-1} a}, \qquad
#'   \hat\sigma^2(\rho) = \frac{1}{n} (z - \hat\mu a)^\top V^{-1} (z - \hat\mu a),}
#' which are equations (2.17) and (2.18), (2.23) and (2.24), (2.32) and (2.33)
#' of Leroy (2024) for one trajectory. \eqn{\hat\rho} maximizes the profile
#' log-likelihood, that is minimizes
#' \deqn{\frac{n}{2} \ln \hat\sigma^2(\rho) + \frac{1}{2} \ln \det V(\rho)}
#' (Leroy, 2024, sections 2.2.2 to 2.2.4). This function of one variable is
#' evaluated on a grid of `rho_interval`, then minimized by [stats::optimize()]
#' around the best point of the grid, to avoid stopping at a local minimum. As
#' in Leroy (2024), \eqn{\rho} is not constrained to \eqn{[0, 1]}: an estimate
#' outside this interval indicates that the data bring little information on
#' the maintenance. A warning is given when \eqn{\hat\rho} is at a bound of
#' `rho_interval`.
#'
#' In the `"after"` scheme without any increment between two observations of a
#' same segment (only the levels just after the maintenances are observed),
#' different values of \eqn{(\mu, \sigma^2, \rho)} give the same distribution
#' of the data: the model is not identifiable (Leroy, 2024, end of section
#' 2.2.3), and the function returns `NA` with a warning.
#'
#' @section Bias:
#' \eqn{\hat\sigma^2} is biased downwards. The function also returns the
#' corrected version of Leroy (2024, appendix A.2), in the four schemes:
#' \deqn{s^2 = \frac{n}{n - 1} \hat\sigma^2,}
#' where \eqn{n} is the number of observations in the likelihood (increments
#' and, except in the complete scheme, observed jumps). For one trajectory with
#' \eqn{N} inspections between the maintenances and \eqn{k} maintenances,
#' \eqn{n = N + k + 1} in the schemes `"complete"` and `"before"`,
#' \eqn{n = N + k} in the scheme `"after"` and \eqn{n = N} in the scheme
#' `"general"` (in the last two schemes, \eqn{N} includes the last
#' observation).
#'
#' In the complete scheme, \eqn{s^2} is an unbiased estimator of
#' \eqn{\sigma^2}. In the three other schemes, it is unbiased only when
#' \eqn{\rho} is known: the proof of Leroy (2024, appendix A.2) treats
#' \eqn{\hat\rho} as a constant. When \eqn{\rho} is estimated, \eqn{s^2} reduces
#' the bias without removing it.
#'
#' @param x The data: the result of `DegradSim::sim_maintained()`, or a data
#'   frame, or a list of data frames (one per trajectory), with the columns
#'   `t` (observation times, starting at 0 with the level 0), `X` (levels of
#'   the maintained system) and `position` (`"inspection"`, `"before"` or
#'   `"after"`; the column can be omitted in the general scheme). At a
#'   maintenance time observed just before and just after, the row `"before"`
#'   comes first.
#' @param tau Maintenance times, positive and strictly increasing: a vector,
#'   common to all the trajectories, or a list of vectors, one per trajectory.
#'   Not needed for a result of `DegradSim::sim_maintained()`, which contains
#'   them. The maintenance times after the last observation time of a
#'   trajectory are ignored.
#' @param scheme `NULL` (default) to read the observation scheme of each
#'   trajectory from the column `position`, or one of `"complete"`,
#'   `"before"`, `"after"`, `"general"` to impose it (see the section
#'   Observation schemes).
#' @param rho_interval Interval in which \eqn{\hat\rho} is searched (default
#'   `c(-2, 3)`). In the `"after"` scheme, its upper bound is reduced below 1,
#'   where the likelihood is not defined.
#'
#' @return A named vector with the maximum likelihood estimates `mu`,
#'   `sigma2` and `rho` (`NA` in the complete scheme, where it is not
#'   estimated), and the corrected estimate `s2` of \eqn{\sigma^2} (see the
#'   section Bias). The attribute `scheme` gives the observation scheme of the
#'   data (several schemes when the trajectories are not observed in the same way).
#'
#' @references
#' Leroy, M. (2024). *Degradation in Presence of Different Types of
#' Maintenance: Modeling, Inference and Decision Making*. PhD thesis,
#' Université Grenoble Alpes. Chapter 2, sections 2.1 and 2.2, and appendix A.2.
#'
#' Mercier, S. and Castro, I. T. (2019). Stochastic comparisons of imperfect
#' maintenance models for a gamma deteriorating system. *European Journal of
#' Operational Research*, 273(1), 237-248. \doi{10.1016/j.ejor.2018.06.020}
#'
#' @seealso [wiener_mle()] for the Wiener process without maintenance.
#'
#' @examplesIf requireNamespace("DegradSim", quietly = TRUE) && exists("sim_maintained", asNamespace("DegradSim"))
#' # 1. One trajectory, a maintenance every 6 time units, two inspections
#' #    between two maintenances, complete observation scheme
#' tau <- c(6, 12, 18)
#' t <- seq(0, 24, by = 2)
#' set.seed(1)
#' y <- DegradSim::sim_maintained(t, tau, rho = 0.5, sim = DegradSim::sim_wiener, mu = 2, sigma = sqrt(5))
#' wiener_ard1_mle(y)
#'
#' # 2. The four schemes on the same trajectory
#' for (s in c("complete", "before", "after", "general")) print(wiener_ard1_mle(y, scheme = s))
#'
#' # 3. Scheme "before" simulated directly, with irregular maintenance times
#' y <- DegradSim::sim_maintained(seq(0, 40, by = 1), tau = c(5, 13, 20, 31), rho = 0.6,
#'                                sim = DegradSim::sim_wiener, mu = 2, sigma = 2, scheme = "before")
#' wiener_ard1_mle(y)
#'
#' # 4. Scheme "before" with no inspection between two maintenances: only the
#' #    levels just before the maintenances and the last level are observed
#' y <- DegradSim::sim_maintained(c(0, 60), tau = seq(5, 55, by = 5), rho = 0.6,
#'                                sim = DegradSim::sim_wiener, mu = 2, sigma = 2, scheme = "before")
#' y[[1]]
#' wiener_ard1_mle(y)
#'
#' # 5. Several trajectories: the estimates use all of them
#' y <- DegradSim::sim_maintained(seq(0, 24, by = 2), tau = c(6, 12, 18), rho = 0.5,
#'                                sim = DegradSim::sim_wiener, mu = 2, sigma = sqrt(5),
#'                                n_traj = 20, scheme = "general")
#' wiener_ard1_mle(y)
#'
#' # 6. Your own data: a data frame with the columns t, X and position,
#' #    and the maintenance times
#' d <- data.frame(t = c(0, 2, 4, 6, 6, 8, 10, 12, 12, 14, 16),
#'                 X = c(0, 3.1, 5.2, 9.8, 4.9, 8.1, 9.7, 13.2, 8.6, 12.0, 15.3),
#'                 position = c("inspection", "inspection", "inspection", "before", "after",
#'                              "inspection", "inspection", "before", "after",
#'                              "inspection", "inspection"))
#' wiener_ard1_mle(d, tau = c(6, 12))
#'
#' # 7. Monte Carlo: distribution of the estimates in the scheme "after"
#' est <- t(replicate(200, wiener_ard1_mle(DegradSim::sim_maintained(
#'   seq(0, 24, by = 2), tau = c(6, 12, 18), rho = 0.5, sim = DegradSim::sim_wiener,
#'   mu = 2, sigma = sqrt(5), scheme = "after"))))
#' summary(est)
#' @export
wiener_ard1_mle <- function(x, tau = NULL, scheme = NULL, rho_interval = c(-2, 3)) {
  if (!is.null(scheme)) scheme <- match.arg(scheme, c("complete", "before", "after", "general"))
  if (!is.numeric(rho_interval) || length(rho_interval) != 2 || !(rho_interval[1] < rho_interval[2])) {
    stop("rho_interval must be two increasing numbers")
  }
  if (is.null(tau)) tau <- attr(x, "maintenance")$tau
  if (is.null(tau)) stop("give the maintenance times tau")
  paths <- if (is.data.frame(x)) list(x) else unclass(x)
  if (!is.list(paths) || !all(vapply(paths, is.data.frame, TRUE))) {
    stop("x must be a data frame or a list of data frames with the columns t, X and position")
  }
  taus <- if (is.list(tau)) tau else rep(list(tau), length(paths))
  if (length(taus) != length(paths)) stop("tau must be a vector or a list with one vector per trajectory")

  blocks <- lapply(seq_along(paths), function(k) ard1_data(paths[[k]], taus[[k]], scheme, k))
  schemes <- vapply(blocks, `[[`, "", "scheme")
  n_pure <- sum(vapply(blocks, function(b) length(b$dt), 0))
  if (all(schemes == "after") && n_pure == 0) {
    warning("estimation impossible: only the levels just after the maintenances are observed, ",
            "the model is not identifiable (Leroy, 2024, section 2.2.3)", call. = FALSE)
    return(structure(c(mu = NA_real_, sigma2 = NA_real_, rho = NA_real_, s2 = NA_real_), scheme = unique(schemes)))
  }

  if (all(schemes == "complete")) {
    fit <- ard1_profile(blocks, NA)
    n <- fit[["n"]]
    out <- c(mu = fit[["mu"]], sigma2 = fit[["Q"]] / n, rho = NA_real_, s2 = fit[["Q"]] / (n - 1))
    return(structure(out, scheme = unique(schemes)))
  }

  if (any(schemes == "after")) rho_interval[2] <- min(rho_interval[2], 1 - 1e-6)
  crit <- function(rho) {
    f <- ard1_profile(blocks, rho)
    if (!is.finite(f[["logdet"]]) || !(f[["Q"]] > 0)) return(Inf)
    f[["n"]] / 2 * log(f[["Q"]] / f[["n"]]) + f[["logdet"]] / 2
  }
  grid <- seq(rho_interval[1], rho_interval[2], length.out = 201)
  values <- vapply(grid, crit, 0)
  if (!any(is.finite(values))) stop("the likelihood cannot be computed on rho_interval")
  i <- which.min(values)
  rho <- if (i == 1 || i == length(grid)) grid[i] else stats::optimize(crit, grid[c(i - 1, i + 1)])$minimum
  if (i == 1 || i == length(grid)) {
    warning("the estimate of rho is at a bound of rho_interval: widen rho_interval", call. = FALSE)
  }
  fit <- ard1_profile(blocks, rho)
  n <- fit[["n"]]
  out <- c(mu = fit[["mu"]], sigma2 = fit[["Q"]] / n, rho = rho, s2 = fit[["Q"]] / (n - 1))
  structure(out, scheme = unique(schemes))
}

# Observations d'une trajectoire : accroissements sans maintenance (dt, dy) et sauts observés autour
# de chaque maintenance, selon le schéma (Leroy, 2024, section 2.2)
ard1_data <- function(d, tau, scheme, k, effect = "ARD1") {
  if (!all(c("t", "X") %in% names(d))) stop("trajectory ", k, ": the columns t and X are needed")
  t <- d$t
  y <- d$X
  pos <- if (is.null(d$position)) rep("inspection", nrow(d)) else as.character(d$position)
  if (anyNA(t) || anyNA(y) || length(t) < 2) stop("trajectory ", k, ": at least two observations, without NA")
  if (!all(pos %in% c("inspection", "before", "after"))) {
    stop("trajectory ", k, ": position must be \"inspection\", \"before\" or \"after\"")
  }
  if (t[1] != 0 || y[1] != 0) stop("trajectory ", k, ": the first observation must be t = 0 with the level 0")
  if (!is.numeric(tau) || any(!is.finite(tau)) || any(tau <= 0) || any(diff(tau) <= 0)) {
    stop("tau must be positive and strictly increasing maintenance times")
  }
  tau <- tau[tau <= t[length(t)]]
  if (any(diff(t) < 0)) stop("trajectory ", k, ": the times must be increasing")
  if (any(pos != "inspection" & !(t %in% tau))) {
    stop("trajectory ", k, ": a level \"before\" or \"after\" is not at a maintenance time")
  }
  if (any(pos == "inspection" & t %in% tau)) {
    stop("trajectory ", k, ": an inspection at a maintenance time must be labelled \"before\" or \"after\"")
  }
  if (!is.null(scheme)) {
    keep <- pos == "inspection" | (pos == "before" & scheme %in% c("complete", "before")) |
      (pos == "after" & scheme %in% c("complete", "after"))
    t <- t[keep]
    y <- y[keep]
    pos <- pos[keep]
  }
  b <- pos == "before"
  a <- pos == "after"
  s <- if (any(b) && any(a)) "complete" else if (any(b)) "before" else if (any(a)) "after" else "general"
  if (!is.null(scheme) && s != scheme) stop("trajectory ", k, ": the data do not contain the observations of the scheme ", scheme)
  same <- function(u) length(u) == length(tau) && all(u == tau)
  if ((s %in% c("complete", "before") && !same(t[b])) || (s %in% c("complete", "after") && !same(t[a]))) {
    stop("trajectory ", k, ": in the scheme ", s, ", each maintenance must be observed in the same way")
  }
  m <- findInterval(t, tau, left.open = TRUE) + a
  if (any(diff(m) > 1)) stop("trajectory ", k, ": two maintenances without observation between them")

  pure <- which(diff(m) == 0) + 1
  out <- list(scheme = s, dt = t[pure] - t[pure - 1], dy = y[pure] - y[pure - 1], tau = tau)
  if (s == "complete" || length(tau) == 0) return(out)

  nxt <- match(seq_along(tau), m)
  nxt <- nxt[!is.na(nxt)]
  prv <- nxt - 1
  out$tau <- tau[seq_along(nxt)]
  tau <- out$tau
  if (length(tau) == 0) return(out)
  if (s == "before") {
    out$y_next <- y[nxt]
    out$y_before <- y[b]
    out$d_next <- t[nxt] - tau
  } else if (s == "after") {
    start <- c(1, nxt[-length(nxt)])
    out$jump <- y[nxt] - y[prv]
    out$past <- y[prv] - y[start]
    out$y_prev <- y[prv]
    out$d_last <- tau - t[prv]
  } else {
    if (effect == "ARD1" && prv[1] == 1) {
      stop("trajectory ", k, ": the general scheme needs at least one inspection between two maintenances")
    }
    start <- c(1, nxt[-length(nxt)])
    out$jump <- y[nxt] - y[prv]
    out$past <- y[prv] - y[start]
    out$y_prev <- y[prv]
    out$d_next <- t[nxt] - tau
    out$d_last <- tau - t[prv]
  }
  out
}

# Pour rho donné, chaque trajectoire donne z ~ N(mu a, sigma2 V) : V diagonale (v), sauf les sauts du
# schéma général (matrice W tridiagonale) ; on cumule a'V^-1 a, a'V^-1 z, la forme quadratique et ln det V
ard1_profile <- function(blocks, rho) {
  parts <- lapply(blocks, function(b) {
    p <- list(z = b$dy, a = b$dt, v = b$dt, W = NULL)
    if (length(b$tau) == 0 || b$scheme == "complete") return(p)
    if (b$scheme == "before") {
      reset <- vapply(seq_along(b$tau), function(j) (1 - rho) * sum(rho^(j - seq_len(j)) * b$y_before[seq_len(j)]), 0)
      p$z <- c(p$z, b$y_next - reset)
      p$a <- c(p$a, b$d_next)
      p$v <- c(p$v, b$d_next)
    } else if (b$scheme == "after") {
      p$z <- c(p$z, b$jump + rho * b$past)
      p$a <- c(p$a, (1 - rho) * b$d_last)
      p$v <- c(p$v, (1 - rho)^2 * b$d_last)
    } else {
      k <- length(b$tau)
      prev <- c(0, b$d_next[-k])
      p$z <- c(p$z, b$jump + rho * b$past)
      p$a <- c(p$a, b$d_next - rho * prev + (1 - rho) * b$d_last)
      p$W <- diag(b$d_next + rho^2 * prev + (1 - rho)^2 * b$d_last, k)
      if (k > 1) p$W[cbind(2:k, 2:k - 1)] <- p$W[cbind(2:k - 1, 2:k)] <- -rho * prev[-1]
    }
    p
  })
  sums <- function(p, mu) {
    i <- seq_along(p$v)
    r <- p$z - mu * p$a
    out <- c(aa = sum(p$a[i]^2 / p$v), az = sum(p$a[i] * p$z[i] / p$v), Q = sum(r[i]^2 / p$v),
             logdet = sum(log(p$v)), n = length(p$z))
    if (is.null(p$W)) return(out)
    j <- length(p$v) + seq_len(nrow(p$W))
    ch <- tryCatch(chol(p$W), error = function(e) NULL)
    if (is.null(ch)) return(c(aa = NA, az = NA, Q = NA, logdet = Inf, n = length(p$z)))
    Wi <- chol2inv(ch)
    out + c(sum(p$a[j] * (Wi %*% p$a[j])), sum(p$a[j] * (Wi %*% p$z[j])), sum(r[j] * (Wi %*% r[j])),
            2 * sum(log(diag(ch))), 0)
  }
  first <- Reduce(`+`, lapply(parts, sums, mu = 0))
  mu <- first[["az"]] / first[["aa"]]
  s <- Reduce(`+`, lapply(parts, sums, mu = mu))
  c(mu = mu, Q = s[["Q"]], logdet = s[["logdet"]], n = s[["n"]])
}
