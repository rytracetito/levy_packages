#' Simulation of a degradation process with imperfect maintenance
#'
#' Simulates exactly, at given inspection times, one or several trajectories of
#' a system that degrades according to a process of the package (gamma,
#' Wiener, inverse Gaussian, ...) and undergoes imperfect maintenance actions
#' at given times. The effect of maintenance is an arithmetic reduction of
#' degradation of order 1 (ARD1) or of infinite order (ARDinf).
#'
#' @section Model:
#' \eqn{X} is the degradation of the system if it were never maintained,
#' called the underlying process: any process simulated by a `sim_` function,
#' with or without a time-scaling function \eqn{A}. \eqn{Y} is the degradation
#' of the maintained system. Maintenance actions are instantaneous and take
#' place at the times \eqn{0 < \tau_1 < \tau_2 < \dots < \tau_k}, regular or
#' not.
#'
#' **ARD1 effect** (Mercier and Castro, 2019; Leroy, 2024, section 2.1.2).
#' Each maintenance removes a proportion \eqn{\rho \in [0, 1]} of the
#' degradation accumulated since the previous maintenance. Before the first
#' maintenance, \eqn{Y_t = X_t}. Just before and just after the \eqn{j}-th
#' maintenance,
#' \deqn{Y_{\tau_j^-} = X_{\tau_j} - \rho X_{\tau_{j-1}}, \qquad
#' Y_{\tau_j^+} = (1 - \rho) X_{\tau_j},}
#' with \eqn{X_{\tau_0} = 0}, and between two maintenances the system degrades
#' again according to \eqn{X}:
#' \deqn{Y_t = X_t - \rho X_{\tau_j}, \qquad \tau_j < t < \tau_{j+1}.}
#' The jump at the \eqn{j}-th maintenance is therefore
#' \deqn{Y_{\tau_j^+} - Y_{\tau_j^-} = -\rho (X_{\tau_j} - X_{\tau_{j-1}}).}
#' With \eqn{\rho = 0} the maintenance has no effect (\eqn{Y = X}, "as bad as
#' old"); with \eqn{\rho = 1} the degradation accumulated since the previous
#' maintenance is entirely removed.
#'
#' **ARDinf effect** (`effect = "ARDinf"`; Bautista et al., 2026).
#' Each maintenance removes a proportion \eqn{\rho \in [0, 1]}
#' of the **whole** degradation, accumulated since time 0:
#' \deqn{Y_{\tau_j^+} = (1 - \rho)\, Y_{\tau_j^-},}
#' and between two maintenances the system degrades again according to
#' \eqn{X}: \eqn{Y_t = Y_{\tau_j^+} + X_t - X_{\tau_j}} for
#' \eqn{\tau_j < t < \tau_{j+1}}, with \eqn{Y_t = X_t} before the first
#' maintenance. Hence, with \eqn{X_{\tau_0} = 0},
#' \deqn{Y_{\tau_j^-} = \sum_{i=1}^{j} (1 - \rho)^{j-i} (X_{\tau_i} - X_{\tau_{i-1}}),}
#' the jump at the \eqn{j}-th maintenance is
#' \deqn{Y_{\tau_j^+} - Y_{\tau_j^-} = -\rho\, Y_{\tau_j^-},}
#' and \eqn{Y_t = X_t + \sum_{i \le j} (Y_{\tau_i^+} - Y_{\tau_i^-})} after the
#' \eqn{j}-th maintenance. With \eqn{\rho = 0} the maintenance has no effect;
#' with \eqn{\rho = 1} each maintenance brings the system back to the level 0.
#'
#' Between two maintenances, the increments of \eqn{Y} are those of \eqn{X}
#' (for both effects): they have the distribution of the increments of the
#' underlying process. For a gamma or inverse Gaussian process, \eqn{Y} stays
#' non-negative.
#'
#' @section Observation schemes:
#' The levels are observed at the inspection times `t`. At a maintenance time,
#' the level can be observed just before the maintenance, just after, both or
#' none, which gives the four observation schemes of Leroy (2024, section
#' 2.1.3):
#' * `"complete"`: just before and just after each maintenance. The time
#'   \eqn{\tau_j} then appears twice, with the levels \eqn{Y_{\tau_j^-}} and
#'   \eqn{Y_{\tau_j^+}};
#' * `"before"`: just before each maintenance, not just after;
#' * `"after"`: just after each maintenance, not just before;
#' * `"general"`: neither just before nor just after: only the inspection
#'   times. An inspection time equal to a maintenance time is then not
#'   observed;
#' * `"jumps"`, only with `effect = "ARDinf"` (zero observation scheme of
#'   Bautista et al., 2026): only the jumps
#'   \eqn{Y_{\tau_j^+} - Y_{\tau_j^-}} are observed, no level. The inspection
#'   times `t` are then only used to simulate the underlying process (and to
#'   draw it).
#'
#' @section Exact simulation:
#' The underlying process \eqn{X} is simulated by the function `sim`, with its
#' parameters and its method (`"RWA"` or `"Bridge"`), at the inspection times
#' and at the maintenance times together. The levels of \eqn{Y} are then
#' computed from \eqn{X} with the formulas of the section Model: a single
#' trajectory of \eqn{X} is needed for each trajectory of \eqn{Y}. The values
#' of \eqn{Y} at the observed times have therefore exactly the distribution of
#' the model.
#'
#' The increments of \eqn{Y} between two consecutive observations are also
#' computed exactly, as sums of the increments drawn for \eqn{X}, and not as
#' differences of levels: a very small increment (gamma process with a small
#' shape, for instance) is kept as drawn instead of being rounded to 0. They
#' are stored in the attribute `dx` and given by `traj_df(y, increments =
#' TRUE)`. With `method = "Bridge"`, the levels are drawn directly and the
#' increments are differences of levels, as for the `sim_` functions.
#'
#' @param t Inspection times, in one of the three forms accepted by the `sim_`
#'   functions (see [DegradSim-package]): a vector of times starting at 0, a
#'   list of such vectors (one per trajectory) or the result of
#'   [inspection_times()].
#' @param tau Maintenance times, strictly increasing, positive and smaller than
#'   the last inspection time of each trajectory. They are the same for all the
#'   trajectories and need not be regular.
#' @param rho Efficiency of the maintenance, \eqn{0 \le \rho \le 1}: proportion
#'   of the degradation removed by each maintenance, accumulated since the
#'   previous maintenance (ARD1) or since time 0 (ARDinf).
#' @param sim Simulation function of the underlying process, for instance
#'   [sim_wiener()] or [sim_gamma()].
#' @param ... Arguments of `sim`: the parameters of the process (for instance
#'   `mu` and `sigma` for [sim_wiener()]), and possibly `A` and `method`.
#' @param effect Effect of the maintenance, see the section Model:
#'   * `"ARD1"` (default): arithmetic reduction of degradation of order 1;
#'   * `"ARDinf"`: arithmetic reduction of degradation of infinite order.
#' @param scheme Observation scheme: `"complete"` (default), `"before"`,
#'   `"after"`, `"general"` or `"jumps"` (ARDinf only), see the section Observation schemes.
#' @param n_traj Number of trajectories when `t` is a vector of times.
#'
#' @return An object of class `DegradSim`: a list with one data frame per
#'   trajectory, with the columns
#'   * `t`: observation time;
#'   * `X`: level \eqn{Y_t} of the maintained system;
#'   * `position`: `"inspection"` for an inspection between two maintenances
#'     (or at time 0), `"before"` just before a maintenance, `"after"` just
#'     after a maintenance, `"jump"` for a jump (scheme `"jumps"`: one row per
#'     maintenance, with `t` the maintenance time and `X` the jump). The
#'     values present depend on `scheme`.
#'
#'   The attributes `model`, `parameters` and `method` are those of the
#'   underlying process; the attribute `maintenance` gives `effect`, `rho`,
#'   `tau` and `scheme`; the attribute `underlying` gives, for each
#'   trajectory, the data frame (`t`, `X`) of the underlying process at the
#'   inspection and maintenance times; the attribute `dx` (method `"RWA"`)
#'   gives, for each trajectory, the exact increments of \eqn{Y} between two
#'   consecutive observations (see the section Exact simulation). [traj_df()] keeps the column
#'   `position`, and [plot_traj()] draws the maintenance times and the jumps.
#'
#' @references
#' Mercier, S. and Castro, I. T. (2019). Stochastic comparisons of imperfect
#' maintenance models for a gamma deteriorating system. *European Journal of
#' Operational Research*, 273(1), 237-248. \doi{10.1016/j.ejor.2018.06.020}
#'
#' Bautista, L., Castro, I. T., Bérenguer, C., Gaudoin, O. and Doyen, L. (2026).
#' Parameter estimation in an ARD\eqn{_\infty} Wiener degradation and
#' maintenance model under different observation schemes. *Proceedings of the
#' Institution of Mechanical Engineers, Part O: Journal of Risk and
#' Reliability*, 240(1), 261-277. \doi{10.1177/1748006X251348825}
#'
#' Leroy, M. (2024). *Degradation in Presence of Different Types of
#' Maintenance: Modeling, Inference and Decision Making*. PhD thesis,
#' Université Grenoble Alpes.
#'
#' @seealso [sim_random_maintenance()] for maintenance actions of random
#'   effect, [plot_traj()], [traj_df()], [inspection_times()], and the
#'   simulation functions of the underlying processes: [sim_gamma()],
#'   [sim_wiener()], [sim_ig()], [sim_vg()], [sim_meixner()], [sim_nig()],
#'   [sim_stable12()], [sim_cauchy()], [sim_stable()], [sim_cpoisson()].
#'
#' @examples
#' # 1. Wiener process, a maintenance every 5 time units, an inspection every
#' #    time unit, complete observation scheme (as in Leroy, 2024, Figure 2.2)
#' t <- inspection_times("regular", n = 20, tmax = 20)$time
#' set.seed(1)
#' y <- sim_maintained(t, tau = c(5, 10, 15), rho = 0.5, sim = sim_wiener, mu = 2, sigma = sqrt(2))
#' y
#' y[[1]]
#' plot_traj(y)
#'
#' # 2. The same trajectory with the underlying process (no maintenance)
#' plot_traj(y, underlying = TRUE)
#'
#' # 3. Irregular maintenance times
#' y <- sim_maintained(t, tau = c(3, 11, 14), rho = 0.5, sim = sim_wiener, mu = 2, sigma = sqrt(2))
#' plot_traj(y)
#'
#' # 4. The four observation schemes, on the same simulated trajectory
#' for (s in c("complete", "before", "after", "general")) {
#'   set.seed(2)
#'   y <- sim_maintained(t, tau = c(5, 10, 15), rho = 0.5, sim = sim_wiener,
#'                       mu = 2, sigma = sqrt(2), scheme = s)
#'   print(table(y[[1]]$position))
#'   print(plot_traj(y, paste("Observation scheme:", s)))
#' }
#'
#' # 5. Gamma process, ten trajectories, maintenance times given by a pattern
#' tau <- inspection_times("decreasing", n = 6, tmax = 100)$time[2:6]
#' tau
#' y <- sim_maintained(inspection_times("regular", n = 50, tmax = 100)$time, tau = tau,
#'                     rho = 0.7, sim = sim_gamma, a = 1, b = 1, n_traj = 10)
#' plot_traj(y)
#'
#' # 6. Inspection plans of inspection_times(), one per trajectory
#' plan <- inspection_times("inc-dec", n = 30, n_traj = 5, tmax = 100)
#' y <- sim_maintained(plan, tau = c(25, 50, 75), rho = 0.5, sim = sim_ig, mu = 1, eta = 3)
#' plot_traj(y, underlying = TRUE)
#'
#' # 7. Time-scaled underlying process and Bridge method
#' y <- sim_maintained(t, tau = c(5, 10, 15), rho = 0.5, sim = sim_gamma, b = 1,
#'                     A = function(t) 0.5 * t^1.5, method = "Bridge", n_traj = 5)
#' y
#' plot_traj(y)
#'
#' # 8. Data frame of the observations, with the increments; dt = 0 at the jumps
#' y <- sim_maintained(t, tau = c(5, 10, 15), rho = 0.5, sim = sim_wiener, mu = 2, sigma = sqrt(2))
#' head(traj_df(y, increments = TRUE), 8)
#'
#' # 9. Each jump is -rho times the degradation accumulated since the previous
#' #    maintenance
#' d <- y[[1]]
#' d$X[d$position == "after"] - d$X[d$position == "before"]
#' u <- attr(y, "underlying")[[1]]
#' -0.5 * diff(c(0, u$X[u$t %in% c(5, 10, 15)]))
#'
#' # 10. Between two maintenances, the increments have the distribution of the
#' #     underlying process: histogram and exact density N(2, 2)
#' y <- sim_maintained(t, tau = c(5, 10, 15), rho = 0.5, sim = sim_wiener, mu = 2, sigma = sqrt(2),
#'                     n_traj = 2000)
#' d <- traj_df(y, increments = TRUE)
#' d <- d[!is.na(d$dt) & d$dt > 0, ]
#' ggplot2::ggplot(d, ggplot2::aes(dX)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = 50,
#'                           fill = "grey80", colour = "grey50") +
#'   ggplot2::stat_function(fun = function(x) dnorm(x, 2, sqrt(2)), colour = "red") +
#'   ggplot2::labs(x = "dY", y = "Density", title = "Increments between two maintenances")
#'
#' # 11. Extreme efficiencies: rho = 0 gives the underlying process, rho = 1
#' #     removes all the degradation accumulated since the previous maintenance
#' y0 <- sim_maintained(t, tau = c(5, 10, 15), rho = 0, sim = sim_gamma, a = 1, b = 1)
#' all.equal(y0[[1]]$X[y0[[1]]$position != "after"],
#'           attr(y0, "underlying")[[1]]$X)
#' y1 <- sim_maintained(t, tau = c(5, 10, 15), rho = 1, sim = sim_gamma, a = 1, b = 1)
#' plot_traj(y1, underlying = TRUE)
#'
#' # 12. ARDinf effect: each maintenance removes a proportion rho of the whole
#' #     degradation (Bautista et al., 2026, Wiener process)
#' set.seed(3)
#' y <- sim_maintained(t, tau = c(5, 10, 15), rho = 0.75, sim = sim_wiener, mu = 1, sigma = 1.5,
#'                     effect = "ARDinf")
#' y
#' plot_traj(y, underlying = TRUE)
#'
#' # 13. ARDinf: each jump is -rho times the level just before the maintenance
#' d <- y[[1]]
#' d$X[d$position == "after"] - d$X[d$position == "before"]
#' -0.75 * d$X[d$position == "before"]
#'
#' # 14. ARD1 and ARDinf on the same underlying trajectory
#' for (e in c("ARD1", "ARDinf")) {
#'   set.seed(4)
#'   y <- sim_maintained(t, tau = c(5, 10, 15), rho = 0.5, sim = sim_gamma, a = 1, b = 1, effect = e)
#'   print(plot_traj(y, paste("Effect", e), underlying = TRUE))
#' }
#'
#' # 15. ARDinf, Wiener process: histogram of the level just before the second
#' #     maintenance and its exact density, normal with mean
#' #     mu ((1 - rho) 5 + 5) and variance sigma^2 ((1 - rho)^2 5 + 5)
#' y <- sim_maintained(t, tau = c(5, 10, 15), rho = 0.75, sim = sim_wiener, mu = 1, sigma = 1.5,
#'                     effect = "ARDinf", n_traj = 3000)
#' v <- sapply(y, function(d) d$X[d$t == 10 & d$position == "before"])
#' ggplot2::ggplot(data.frame(v), ggplot2::aes(v)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = 50,
#'                           fill = "grey80", colour = "grey50") +
#'   ggplot2::stat_function(fun = function(x) dnorm(x, 0.25 * 5 + 5, 1.5 * sqrt(0.25^2 * 5 + 5)),
#'                          colour = "red") +
#'   ggplot2::labs(x = "Y(10-)", y = "Density", title = "ARDinf: level just before the second maintenance")
#'
#' # 16. ARDinf, zero observation scheme (Bautista et al., 2026): only the jumps
#' #     are observed, one row per maintenance
#' set.seed(5)
#' y <- sim_maintained(t, tau = c(5, 10, 15), rho = 0.75, sim = sim_wiener, mu = 1, sigma = 1.5,
#'                     effect = "ARDinf", scheme = "jumps")
#' y[[1]]
#' plot_traj(y)
#' @export
sim_maintained <- function(t, tau, rho, sim, ..., effect = "ARD1", scheme = "complete", n_traj = 1) {
  effect <- match.arg(effect, c("ARD1", "ARDinf"))
  scheme <- match.arg(scheme, c("complete", "before", "after", "general", "jumps"))
  if (scheme == "jumps" && effect != "ARDinf") stop("the scheme \"jumps\" is available only with effect = \"ARDinf\"")
  if (!is.function(sim)) stop("sim must be a simulation function of the package, for instance sim_wiener")
  if (!is.numeric(rho) || length(rho) != 1 || is.na(rho) || rho < 0 || rho > 1) {
    stop("rho must be a number between 0 and 1")
  }
  if (!is.numeric(tau) || length(tau) < 1 || any(!is.finite(tau)) || any(tau <= 0) || any(diff(tau) <= 0)) {
    stop("tau must be positive and strictly increasing maintenance times")
  }
  plans <- as_plans(t, n_traj)
  if (any(vapply(plans, function(tt) tau[length(tau)] >= tt[length(tt)], TRUE))) {
    stop("the maintenance times must be smaller than the last inspection time of each trajectory")
  }
  grids <- lapply(plans, function(tt) sort(unique(c(tt, tau))))
  x <- sim(grids, ...)
  underlying <- lapply(as_path_list(x), function(p) data.frame(t = p$t, X = p$X))
  kept <- switch(scheme, complete = c("inspection", "before", "after"), before = c("inspection", "before"),
                 after = c("inspection", "after"), general = "inspection", jumps = NULL)
  paths <- lapply(seq_along(plans), function(k) {
    d <- maintained_levels(underlying[[k]], tau, rho, effect)
    if (scheme == "jumps") {
      return(data.frame(t = tau, X = d$X[d$position == "after"] - d$X[d$position == "before"], position = "jump"))
    }
    d <- d[d$position %in% kept, ]
    rownames(d) <- NULL
    d
  })
  class(paths) <- "DegradSim"
  dx <- attr(x, "dx")
  if (!is.null(dx) && scheme != "jumps") {
    attr(paths, "dx") <- lapply(seq_along(paths), function(k) maintained_dx(paths[[k]], underlying[[k]], dx[[k]], tau, rho, effect))
  }
  for (a in c("model", "parameters", "method", "A", "jumps")) attr(paths, a) <- attr(x, a)
  attr(paths, "maintenance") <- list(effect = effect, rho = rho, tau = tau, scheme = scheme)
  attr(paths, "underlying") <- underlying
  paths
}

# Dégradation retirée par les j premières maintenances, C_0 = 0, ..., C_k : Y = X - C_j après la j-ième maintenance
# ARD1 : C_j = rho X(tau_j) ; ARDinf : C_j = C_{j-1} + rho Y(tau_j-) = (1 - rho) C_{j-1} + rho X(tau_j)
removed <- function(X_tau, rho, effect) {
  C <- numeric(length(X_tau))
  for (j in seq_along(X_tau)[-1]) C[j] <- if (effect == "ARD1") rho * X_tau[j] else (1 - rho) * C[j - 1] + rho * X_tau[j]
  C
}

# Niveaux du système maintenu aux instants de x, avec deux lignes (avant, après) à chaque maintenance
maintained_levels <- function(x, tau, rho, effect = "ARD1") {
  X_tau <- c(0, x$X[match(tau, x$t)])
  C <- removed(X_tau, rho, effect)
  m <- findInterval(x$t, tau, left.open = TRUE)
  d <- rbind(data.frame(t = x$t, X = x$X - C[m + 1],
                        position = ifelse(x$t %in% tau, "before", "inspection")),
             data.frame(t = tau, X = X_tau[-1] - C[-1], position = "after"))
  d[order(d$t, d$position == "after"), ]
}

# Accroissements exacts de Y entre deux observations : la partie de X est une somme des accroissements tirés,
# sans différence de niveaux ; la partie retirée par les maintenances est rho fois une somme d'accroissements (ARD1)
# ou une différence des C (ARDinf, saut proportionnel au niveau, jamais minuscule)
maintained_dx <- function(d, x, dx, tau, rho, effect = "ARD1") {
  i <- match(d$t, x$t)
  k <- c(1, match(tau, x$t))
  m <- findInterval(d$t, tau, left.open = TRUE) + (d$position == "after")
  s <- function(a, b) if (b > a) sum(dx[a:(b - 1)]) else 0
  C <- removed(c(0, x$X[k[-1]]), rho, effect)
  vapply(seq_len(nrow(d))[-1], function(r) {
    retire <- if (effect == "ARD1") rho * s(k[m[r - 1] + 1], k[m[r] + 1]) else C[m[r] + 1] - C[m[r - 1] + 1]
    s(i[r - 1], i[r]) - retire
  }, 0)
}
