#' Maximum likelihood estimation for the Wiener process with ARDinf maintenance
#'
#' Computes the maximum likelihood estimator (MLE) of the drift \eqn{\mu}, the
#' variance \eqn{\sigma^2} and the maintenance efficiency \eqn{\rho} of a
#' Wiener degradation process with imperfect maintenance actions of type
#' ARD\eqn{_\infty}, from one or several trajectories, under the five
#' observation schemes of Bautista et al. (2026). The maintenance and
#' inspection times can be regular or not.
#'
#' @section Model:
#' The underlying process is the Wiener process \eqn{X_t = \mu t + \sigma B_t}
#' (see [wiener_mle()]). Maintenance actions are instantaneous and take place at
#' the times \eqn{0 < \tau_1 < \dots < \tau_k}. Each maintenance removes the
#' proportion \eqn{\rho} of the whole degradation accumulated since time 0
#' (Mercier and Castro, 2019; Bautista et al., 2026, section 2):
#' \deqn{Y_{\tau_j^+} = (1 - \rho)\, Y_{\tau_j^-},}
#' and between two maintenances the degradation \eqn{Y} of the maintained system
#' increases as \eqn{X}. The trajectories simulated by
#' `DegradSim::sim_maintained(..., effect = "ARDinf")` follow this model.
#'
#' @section Observation schemes:
#' The schemes of Bautista et al. (2026, section 3), with their name in
#' `DegradSim::sim_maintained()`:
#' * `"jumps"` (scheme 0): only the jumps
#'   \eqn{Y_{\tau_j^+} - Y_{\tau_j^-} = -\rho\, Y_{\tau_j^-}} are observed, no
#'   level;
#' * `"complete"` (scheme 1): the levels at the inspections, just before and
#'   just after each maintenance;
#' * `"before"` (scheme 2): the levels at the inspections and just before each
#'   maintenance;
#' * `"after"` (scheme 3): the levels at the inspections and just after each
#'   maintenance;
#' * `"general"` (scheme 4): the levels at the inspections only.
#'
#' The scheme is the same for all the trajectories. It is read from the column
#' `position` of the data (`"inspection"`, `"before"`, `"after"` or `"jump"`),
#' or imposed with the argument `scheme`: the observations that the chosen
#' scheme does not see are then removed, which allows to compare the schemes on
#' the same trajectories. The scheme `"jumps"` can be imposed on data observed
#' just before and just after the maintenances.
#'
#' @section Estimators:
#' Given the past, the observations of every scheme are independent normal
#' variables, which gives the following estimators (Bautista et al., 2026,
#' section 4). They are computed from all the trajectories together.
#' * `"jumps"`: with \eqn{Z_j} the \eqn{j}-th jump and \eqn{Z_0 = 0},
#'   \deqn{Z_j = (1 - \rho) Z_{j-1} - \rho \mu (\tau_j - \tau_{j-1}) + \varepsilon_j,
#'   \qquad \varepsilon_j \sim \mathcal{N}\big(0, \rho^2 \sigma^2 (\tau_j - \tau_{j-1})\big).}
#'   The weighted regression of \eqn{Z_j} on \eqn{Z_{j-1}} and
#'   \eqn{\tau_j - \tau_{j-1}}, with the weights \eqn{1 / (\tau_j - \tau_{j-1})},
#'   gives \eqn{\hat\rho}, \eqn{\hat\mu} and
#'   \eqn{\hat\sigma^2 = Q / (n \hat\rho^2)}, with \eqn{Q} the weighted sum of
#'   the squared residuals and \eqn{n} the number of jumps (equations (11), (12)
#'   and (14)).
#' * `"complete"`: \eqn{\hat\mu} and \eqn{\hat\sigma^2} are those of
#'   [wiener_mle()] computed on the increments with no maintenance between them
#'   (equations (16) and (17)), and \eqn{\rho} is known exactly from any jump:
#'   \eqn{\rho = 1 - Y_{\tau_j^+} / Y_{\tau_j^-}}. The function returns the mean
#'   of these ratios, with a warning when they differ (the data do not follow the
#'   model).
#' * `"before"`: the first observation after \eqn{\tau_j} is
#'   \eqn{(1 - \rho) Y_{\tau_j^-}} plus a normal increment of \eqn{X}. With the
#'   increments with no maintenance between them, this is a weighted linear
#'   regression in \eqn{(\mu, 1 - \rho)}, solved in closed form (equations (22)
#'   and (24)).
#' * `"after"`: the jump between the last inspection before \eqn{\tau_j}, at
#'   time \eqn{s}, and the level just after \eqn{\tau_j} is
#'   \deqn{Y_{\tau_j^+} - Y_s = -\rho\, Y_s + (1 - \rho)(X_{\tau_j} - X_s),}
#'   normal of mean \eqn{-\rho Y_s + (1 - \rho) \mu (\tau_j - s)} and variance
#'   \eqn{(1 - \rho)^2 \sigma^2 (\tau_j - s)}.
#' * `"general"`: the jump between the last inspection before \eqn{\tau_j}, at
#'   time \eqn{s}, and the first one after it, at time \eqn{u}, is
#'   \deqn{Y_u - Y_s = -\rho\, Y_s + (1 - \rho)(X_{\tau_j} - X_s) + (X_u - X_{\tau_j}),}
#'   normal of mean \eqn{-\rho Y_s + \mu \big((1 - \rho)(\tau_j - s) + u - \tau_j\big)}
#'   and variance \eqn{\sigma^2 \big((1 - \rho)^2 (\tau_j - s) + u - \tau_j\big)}.
#'
#' In the schemes `"after"` and `"general"`, for a given \eqn{\rho}, the
#' observations corrected by \eqn{\rho Y_s} have the mean \eqn{\mu a_i} and the
#' variance \eqn{\sigma^2 v_i}, and \eqn{\hat\mu(\rho)}, \eqn{\hat\sigma^2(\rho)}
#' are explicit, as in [wiener_ard1_mle()]. \eqn{\hat\rho} minimizes
#' \deqn{\frac{n}{2} \ln \hat\sigma^2(\rho) + \frac{1}{2} \sum_i \ln v_i,}
#' evaluated on a grid of `rho_interval`, then minimized by [stats::optimize()]
#' around the best point of the grid. In the scheme `"after"`, this gives the
#' term \eqn{-k \ln(1 - \rho)} for each trajectory with \eqn{k} maintenances.
#'
#' @section Corrections to the article:
#' The function uses the corrected forms of two equations of Bautista et al.
#' (2026), checked against the exact Gaussian likelihood of the observations:
#' * scheme 3, equation (28): \eqn{\hat\mu(\rho)} uses the time and the level of
#'   the last observation, not \eqn{T_{max}} and \eqn{Y_{T_{max}}}, which are not
#'   observed;
#' * scheme 4, equation (37): the profile log-likelihood has no term
#'   \eqn{-k \ln(1 - \rho)}; with this term, \eqn{\hat\rho} is biased upwards.
#'
#' @section Bias:
#' As in [wiener_ard1_mle()], the function also returns
#' \deqn{s^2 = \frac{n}{n - 1} \hat\sigma^2,}
#' where \eqn{n} is the number of observations in the likelihood. It reduces the
#' downward bias of \eqn{\hat\sigma^2} without removing it when \eqn{\rho} is
#' estimated.
#'
#' @param x The data: the result of
#'   `DegradSim::sim_maintained(..., effect = "ARDinf")`, or a data frame, or a
#'   list of data frames (one per trajectory), with the columns `t`, `X` and
#'   `position`. For the levels, `t` starts at 0 with the level 0 and
#'   `position` is `"inspection"`, `"before"` or `"after"` (the column can be
#'   omitted in the general scheme); at a maintenance time observed just before
#'   and just after, the row `"before"` comes first. For the scheme `"jumps"`,
#'   one row per maintenance: `t` the maintenance time, `X` the jump and
#'   `position` `"jump"`.
#' @param tau Maintenance times, positive and strictly increasing: a vector,
#'   common to all the trajectories, or a list of vectors, one per trajectory.
#'   Not needed for a result of `DegradSim::sim_maintained()`, which contains
#'   them, nor for the scheme `"jumps"`. The maintenance times after the last
#'   observation time of a trajectory are ignored.
#' @param scheme `NULL` (default) to read the observation scheme from the column
#'   `position`, or one of `"jumps"`, `"complete"`, `"before"`, `"after"`,
#'   `"general"` to impose it (see the section Observation schemes).
#' @param rho_interval Interval in which \eqn{\hat\rho} is searched in the
#'   schemes `"after"` and `"general"` (default `c(-2, 3)`). In the scheme
#'   `"after"`, its upper bound is reduced below 1, where the likelihood is not
#'   defined.
#'
#' @return A named vector with the maximum likelihood estimates `mu`, `sigma2`
#'   and `rho`, and the corrected estimate `s2` of \eqn{\sigma^2} (see the
#'   section Bias). The attribute `scheme` gives the observation scheme.
#'
#' @references
#' Bautista, L., Castro, I. T., Bérenguer, C., Gaudoin, O. and Doyen, L. (2026).
#' Parameter estimation in an ARD\eqn{_\infty} Wiener degradation and
#' maintenance model under different observation schemes. *Proceedings of the
#' Institution of Mechanical Engineers, Part O: Journal of Risk and
#' Reliability*, 240(1), 261-277. \doi{10.1177/1748006X251348825}
#'
#' Mercier, S. and Castro, I. T. (2019). Stochastic comparisons of imperfect
#' maintenance models for a gamma deteriorating system. *European Journal of
#' Operational Research*, 273(1), 237-248. \doi{10.1016/j.ejor.2018.06.020}
#'
#' @seealso [wiener_ard1_mle()] for the ARD1 maintenance, [wiener_mle()] for
#'   the Wiener process without maintenance.
#'
#' @examplesIf requireNamespace("DegradSim", quietly = TRUE) && exists("sim_maintained", asNamespace("DegradSim"))
#' # 1. One trajectory, a maintenance every 5 time units, complete scheme
#' t <- seq(0, 100, by = 1)
#' tau <- seq(5, 95, by = 5)
#' set.seed(1)
#' y <- DegradSim::sim_maintained(t, tau, rho = 0.75, sim = DegradSim::sim_wiener, mu = 1, sigma = 1.5,
#'                                effect = "ARDinf")
#' wiener_ardinf_mle(y)
#'
#' # 2. The five schemes on the same trajectory
#' for (s in c("jumps", "complete", "before", "after", "general")) print(wiener_ardinf_mle(y, scheme = s))
#'
#' # 3. Only the jumps observed, simulated directly
#' y <- DegradSim::sim_maintained(t, tau, rho = 0.75, sim = DegradSim::sim_wiener, mu = 1, sigma = 1.5,
#'                                effect = "ARDinf", scheme = "jumps")
#' y[[1]]
#' wiener_ardinf_mle(y)
#'
#' # 4. Several trajectories, general scheme, irregular maintenance times
#' y <- DegradSim::sim_maintained(seq(0, 40, by = 1), tau = c(5, 13, 20, 31), rho = 0.6,
#'                                sim = DegradSim::sim_wiener, mu = 2, sigma = 2,
#'                                effect = "ARDinf", n_traj = 20, scheme = "general")
#' wiener_ardinf_mle(y)
#'
#' # 5. Your own data: a data frame with the columns t, X and position,
#' #    and the maintenance times
#' d <- data.frame(t = c(0, 2, 4, 6, 8, 10, 12, 14, 16),
#'                 X = c(0, 3.1, 5.2, 9.8, 4.1, 6.3, 9.0, 5.2, 7.4),
#'                 position = c("inspection", "inspection", "inspection", "before",
#'                              "inspection", "inspection", "before",
#'                              "inspection", "inspection"))
#' wiener_ardinf_mle(d, tau = c(6, 12))
#'
#' # 6. Monte Carlo: distribution of the estimates in the scheme "after"
#' est <- t(replicate(200, wiener_ardinf_mle(DegradSim::sim_maintained(
#'   seq(0, 60, by = 1), tau = seq(5, 55, by = 5), rho = 0.75, sim = DegradSim::sim_wiener,
#'   mu = 1, sigma = 1.5, effect = "ARDinf", scheme = "after"))))
#' summary(est)
#' @export
wiener_ardinf_mle <- function(x, tau = NULL, scheme = NULL, rho_interval = c(-2, 3)) {
  if (!is.null(scheme)) scheme <- match.arg(scheme, c("jumps", "complete", "before", "after", "general"))
  if (!is.numeric(rho_interval) || length(rho_interval) != 2 || !(rho_interval[1] < rho_interval[2])) {
    stop("rho_interval must be two increasing numbers")
  }
  if (is.null(tau)) tau <- attr(x, "maintenance")$tau
  paths <- if (is.data.frame(x)) list(x) else unclass(x)
  if (!is.list(paths) || !all(vapply(paths, is.data.frame, TRUE))) {
    stop("x must be a data frame or a list of data frames with the columns t, X and position")
  }
  is_jump <- vapply(paths, function(d) !is.null(d$position) && all(d$position == "jump"), TRUE)
  if (any(is_jump) || identical(scheme, "jumps")) {
    if (!is.null(scheme) && scheme != "jumps") stop("the data contain only the jumps: use scheme = \"jumps\"")
    return(ardinf_jumps_mle(lapply(seq_along(paths), function(k) ardinf_jumps(paths[[k]], k))))
  }
  if (is.null(tau)) stop("give the maintenance times tau")
  taus <- if (is.list(tau)) tau else rep(list(tau), length(paths))
  if (length(taus) != length(paths)) stop("tau must be a vector or a list with one vector per trajectory")

  blocks <- lapply(seq_along(paths), function(k) ard1_data(paths[[k]], taus[[k]], scheme, k, effect = "ARDinf"))
  s <- unique(vapply(blocks, `[[`, "", "scheme"))
  if (length(s) > 1) stop("all the trajectories must be observed with the same scheme")

  if (s == "complete") {
    fit <- ard1_profile(blocks, NA)
    n <- fit[["n"]]
    ratio <- unlist(lapply(paths, function(d) 1 - d$X[d$position == "after"] / d$X[d$position == "before"]))
    if (diff(range(ratio)) > 1e-8 * max(1, abs(mean(ratio)))) {
      warning("the ratios 1 - Y(tau+) / Y(tau-) are not all equal: the data do not follow the ARDinf model", call. = FALSE)
    }
    out <- c(mu = fit[["mu"]], sigma2 = fit[["Q"]] / n, rho = mean(ratio), s2 = fit[["Q"]] / (n - 1))
    return(structure(out, scheme = s))
  }

  if (s == "before") {
    a1 <- unlist(lapply(blocks, function(b) c(b$dt, b$d_next)))
    a2 <- unlist(lapply(blocks, function(b) c(0 * b$dt, b$y_before[seq_along(b$tau)])))
    z <- unlist(lapply(blocks, function(b) c(b$dy, b$y_next)))
    fit <- stats::lm.wfit(cbind(a1, a2), z, 1 / a1)
    n <- length(z)
    Q <- sum(fit$residuals^2 / a1)
    out <- c(mu = fit$coefficients[[1]], sigma2 = Q / n, rho = 1 - fit$coefficients[[2]], s2 = Q / (n - 1))
    return(structure(out, scheme = s))
  }

  if (s == "after") rho_interval[2] <- min(rho_interval[2], 1 - 1e-6)
  crit <- function(rho) {
    f <- ardinf_profile(blocks, rho)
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
  fit <- ardinf_profile(blocks, rho)
  n <- fit[["n"]]
  out <- c(mu = fit[["mu"]], sigma2 = fit[["Q"]] / n, rho = rho, s2 = fit[["Q"]] / (n - 1))
  structure(out, scheme = s)
}

# Sauts d'une trajectoire : lus directement (position "jump") ou calculés à partir des niveaux juste avant et juste après
ardinf_jumps <- function(d, k) {
  if (!all(c("t", "X", "position") %in% names(d))) stop("trajectory ", k, ": the columns t, X and position are needed")
  pos <- as.character(d$position)
  if (all(pos == "jump")) {
    tj <- d$t
    z <- d$X
  } else {
    b <- pos == "before"
    a <- pos == "after"
    if (!any(b) || sum(b) != sum(a) || any(d$t[b] != d$t[a])) {
      stop("trajectory ", k, ": the scheme \"jumps\" needs the levels just before and just after each maintenance")
    }
    tj <- d$t[b]
    z <- d$X[a] - d$X[b]
  }
  if (anyNA(tj) || anyNA(z) || any(tj <= 0) || any(diff(tj) <= 0)) {
    stop("trajectory ", k, ": the maintenance times must be positive and strictly increasing, without NA")
  }
  list(z = z, z_prev = c(0, z[-length(z)]), dtau = diff(c(0, tj)))
}

# Schéma 0 : régression pondérée de Z_j sur Z_{j-1} et tau_j - tau_{j-1}, poids 1 / (tau_j - tau_{j-1})
ardinf_jumps_mle <- function(J) {
  z <- unlist(lapply(J, `[[`, "z"))
  z_prev <- unlist(lapply(J, `[[`, "z_prev"))
  dtau <- unlist(lapply(J, `[[`, "dtau"))
  n <- length(z)
  if (n < 3) stop("at least three jumps are needed")
  fit <- stats::lm.wfit(cbind(z_prev, dtau), z, 1 / dtau)
  rho <- 1 - fit$coefficients[[1]]
  Q <- sum(fit$residuals^2 / dtau)
  out <- c(mu = -fit$coefficients[[2]] / rho, sigma2 = Q / (n * rho^2), rho = rho, s2 = Q / ((n - 1) * rho^2))
  structure(out, scheme = "jumps")
}

# Schémas "after" et "general" : pour rho donné, z = saut + rho Y_s ~ N(mu a, sigma2 v), v diagonale
ardinf_profile <- function(blocks, rho) {
  parts <- lapply(blocks, function(b) {
    p <- list(z = b$dy, a = b$dt, v = b$dt)
    if (length(b$tau) == 0) return(p)
    d_next <- if (b$scheme == "after") 0 else b$d_next
    p$z <- c(p$z, b$jump + rho * b$y_prev)
    p$a <- c(p$a, d_next + (1 - rho) * b$d_last)
    p$v <- c(p$v, d_next + (1 - rho)^2 * b$d_last)
    p
  })
  z <- unlist(lapply(parts, `[[`, "z"))
  a <- unlist(lapply(parts, `[[`, "a"))
  v <- unlist(lapply(parts, `[[`, "v"))
  if (any(v <= 0)) return(c(mu = NA, Q = NA, logdet = Inf, n = length(z)))
  mu <- sum(a * z / v) / sum(a^2 / v)
  c(mu = mu, Q = sum((z - mu * a)^2 / v), logdet = sum(log(v)), n = length(z))
}
