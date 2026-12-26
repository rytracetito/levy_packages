#' Simulation of the normal inverse Gaussian process
#'
#' Simulates exactly, at given inspection times, one or several trajectories of
#' a normal inverse Gaussian (NIG) process (a Levy process) or of a time-scaled
#' NIG process, obtained with a time-scaling function \eqn{A}.
#'
#' @section Model:
#' The \eqn{NIG(\alpha, \beta, \delta, \mu)} distribution, with
#' \eqn{0 \le |\beta| < \alpha}, \eqn{\delta > 0} and \eqn{\mu} real, has
#' density
#' \deqn{f(x) = \frac{\alpha \delta\, K_1\big(\alpha \sqrt{\delta^2 + (x - \mu)^2}\big)}
#'   {\pi \sqrt{\delta^2 + (x - \mu)^2}} \exp\big(\delta \gamma + \beta (x - \mu)\big),
#'   \qquad x \in \mathbb{R},}
#' where \eqn{\gamma = \sqrt{\alpha^2 - \beta^2}} and \eqn{K_1} is the modified
#' Bessel function of the second kind (Barndorff-Nielsen, 1997). It is
#' infinitely divisible: for independent
#' \eqn{Y_1 \sim NIG(\alpha, \beta, \delta_1, \mu_1)} and
#' \eqn{Y_2 \sim NIG(\alpha, \beta, \delta_2, \mu_2)},
#' \deqn{Y_1 + Y_2 \sim NIG(\alpha, \beta, \delta_1 + \delta_2, \mu_1 + \mu_2).}
#'
#' **NIG process.** The process satisfies \eqn{X_0 = 0}, has independent increments, and for
#' \eqn{0 \le s < t},
#' \deqn{X_t - X_s \sim NIG\big(\alpha, \beta, \delta (t - s), \mu (t - s)\big).}
#' Hence \eqn{E[X_t] = (\mu + \delta \beta / \gamma)\, t} and
#' \eqn{Var(X_t) = \delta \alpha^2 t / \gamma^3}. It is a Levy process whose
#' trajectories are not monotone, purely made of jumps, of infinite
#' variation: \eqn{\alpha} sets the tails, \eqn{\beta} the asymmetry,
#' \eqn{\delta} the scale and \eqn{\mu} the location. It is a subordinated
#' Brownian motion (Hoyle, 2010, section 2.10):
#' \eqn{X_t = \mu t + \beta Z_t + W_{Z_t}}, where \eqn{W} is a standard
#' Brownian motion and \eqn{Z} an independent inverse Gaussian process with
#' \eqn{Z_t - Z_s \sim IG(\delta (t - s) / \gamma, \delta^2 (t - s)^2)}
#' (mean, shape), as the variance-gamma process is a Brownian motion
#' subordinated by a gamma process.
#'
#' Without location (\eqn{\mu = 0}), the process is also written
#' \eqn{X_t = \theta S_t + \sigma W_{S_t}}, where \eqn{S} is an inverse Gaussian
#' process with \eqn{S_t - S_s \sim IG(t - s, c^2 (t - s)^2)} (mean, shape). The
#' parameters \eqn{(c, \theta, \sigma)} of this form correspond to
#' \deqn{\alpha = \frac{\sqrt{\theta^2 + c^2 \sigma^2}}{\sigma^2}, \qquad
#'   \beta = \frac{\theta}{\sigma^2}, \qquad \delta = c \sigma.}
#'
#' **Time-scaled NIG process** (`A` given). With the time-scaling function
#' \eqn{A} defined in [DegradSim-package], \eqn{X_t = Y_{A(t)}}, where \eqn{Y}
#' is the NIG process with \eqn{\delta = 1} (identifiability, see
#' [DegradSim-package]):
#' \deqn{X_t - X_s \sim NIG\big(\alpha, \beta, A(t) - A(s), \mu (A(t) - A(s))\big),}
#' \eqn{E[X_t] = (\mu + \beta / \gamma)\, A(t)} and
#' \eqn{Var(X_t) = \alpha^2 A(t) / \gamma^3}.
#'
#' @section Exact simulation:
#' Random walk approximation, described in [DegradSim-package]: with
#' \eqn{\Delta t_i = t_i - t_{i-1}}, each increment is drawn by subordination,
#' then the increments are cumulated:
#' 1. draw \eqn{\Delta Z_i \sim IG(\delta \Delta t_i / \gamma, (\delta \Delta t_i)^2)}
#'    (mean, shape) by the method of Michael, Schucany and Haas (1976), as in
#'    [sim_ig()];
#' 2. compute \eqn{\Delta X_i = \mu \Delta t_i + \beta \Delta Z_i + \sqrt{\Delta Z_i}\, \xi_i},
#'    with \eqn{\xi_i} independent \eqn{\mathcal{N}(0, 1)}.
#'
#' Conditionally on \eqn{\Delta Z_i}, the increment is
#' \eqn{\mathcal{N}(\mu \Delta t_i + \beta \Delta Z_i, \Delta Z_i)}, and its
#' mixture over the IG distribution of \eqn{\Delta Z_i} is the
#' \eqn{NIG(\alpha, \beta, \delta \Delta t_i, \mu \Delta t_i)} distribution. For
#' the time-scaled process, \eqn{\delta = 1} and \eqn{\Delta t_i} is replaced by
#' \eqn{A(t_i) - A(t_{i-1})}; the increment is 0 where this difference is 0.
#'
#' With `method = "Bridge"`, the values are drawn by
#' [levyBridge::nig_bridge()]: see the section Simulation methods of
#' [DegradSim-package]. For the time-scaled process, the bridge is applied at
#' the times \eqn{A(t_i)}, with \eqn{\delta = 1}.
#'
#' @inheritParams sim_gamma
#' @param alpha Tail parameter, \eqn{\alpha > 0}: the larger \eqn{\alpha}, the
#'   lighter the tails.
#' @param beta Asymmetry parameter, \eqn{|\beta| < \alpha}: \eqn{\beta = 0}
#'   gives symmetric increments, \eqn{\beta > 0} increments skewed to the right.
#' @param delta Scale parameter per unit of time, \eqn{\delta > 0}. Not given
#'   when `A` is given (then \eqn{\delta = 1}).
#' @param mu Location parameter per unit of time (per unit of \eqn{A(t)} for the
#'   time-scaled process), real.
#' @param A `NULL` (default) for the NIG process, or the time-scaling function
#'   \eqn{A} of the time-scaled process (defined in [DegradSim-package]): a
#'   vectorized R function of `t`, for instance `function(t) t^1.5`.
#'
#' @inherit sim_gamma return
#'
#' @references
#' Barndorff-Nielsen, O. E. (1997). Normal inverse Gaussian distributions and
#' stochastic volatility modelling. *Scandinavian Journal of Statistics*,
#' 24(1), 1-13. \doi{10.1111/1467-9469.00045}
#'
#' Hoyle, A. E. V. (2010). *Information-Based Models for Finance and
#' Insurance*. PhD thesis, Imperial College London. arXiv:1010.0829.
#'
#' Michael, J. R., Schucany, W. R. and Haas, R. W. (1976). Generating random
#' variates using transformations with multiple roots. *The American
#' Statistician*, 30(2), 88-90.\cr
#' \doi{10.1080/00031305.1976.10479147}
#'
#' @seealso [sim_vg()], [plot_traj()], [traj_df()], [inspection_times()],
#'   [plot_plan()]
#'
#' @examples
#' # 1. One trajectory with 20 regular inspections up to 100 (step 5)
#' t <- inspection_times("regular", n = 20, tmax = 100)$time
#' set.seed(1)
#' x <- sim_nig(t, alpha = 2, beta = 0.5, delta = 1, mu = 0.2)
#' x
#' plot_traj(x)
#'
#' # 1b. One trajectory with 20 inspections up to 100 whose steps increase
#' #     (inspections less and less frequent)
#' t_inc <- inspection_times("increasing", n = 20, tmax = 100)$time
#' round(diff(t_inc), 2)
#' x <- sim_nig(t_inc, alpha = 2, beta = 0.5, delta = 1, mu = 0.2)
#' plot_traj(x)
#'
#' # 2. Ten trajectories with the same inspection times
#' x <- sim_nig(t, alpha = 2, beta = 0.5, delta = 1, mu = 0.2, n_traj = 10)
#' plot_traj(x)
#'
#' # Same times for all the trajectories: a matrix with the column t,
#' # then one column per trajectory (X1, X2, ...)
#' head(x[, 1:4])
#'
#' # 3. Irregular inspections, more and more frequent over time
#' plan <- inspection_times("decreasing", n = 20, n_traj = 5, tmax = 100)
#' x <- sim_nig(plan, alpha = 2, beta = 0.5, delta = 1, mu = 0.2)
#' plot_traj(x)
#'
#' # 4. Different inspection times for each trajectory: a list of data frames
#' x <- sim_nig(list(c(0, 1, 3, 6), c(0, 2, 4, 6, 8, 10)),
#'              alpha = 2, beta = 0.5, delta = 1, mu = 0.2)
#' x[[2]]
#' x[[2]]$X
#'
#' # 5. Heavier tails (small alpha) and symmetric increments (beta = 0)
#' x <- sim_nig(t, alpha = 0.5, beta = 0, delta = 1, mu = 0.2, n_traj = 10)
#' plot_traj(x, "NIG process with alpha = 0.5")
#'
#' # 6. All the simulated data in a single data frame, with the increments
#' head(traj_df(x))
#' head(traj_df(x, increments = TRUE))
#'
#' # 7. Histogram of the increments, with the density of the increments in red.
#' #    Constant step h = 5: the increments are i.i.d.
#' #    with distribution NIG(alpha, beta, delta h, mu h)
#' t7 <- inspection_times("regular", n = 20, tmax = 100)$time
#' x <- sim_nig(t7, alpha = 2, beta = 0.5, delta = 1, mu = 0.2, n_traj = 100)
#' dx <- traj_df(x, increments = TRUE)$dX
#' dx <- dx[!is.na(dx)]
#' dnig <- function(y, alpha = 2, beta = 0.5, delta = 1 * 5, mu = 0.2 * 5) {
#'   gamma <- sqrt(alpha^2 - beta^2)
#'   q <- sqrt(delta^2 + (y - mu)^2)
#'   alpha * delta / (pi * q) * besselK(alpha * q, 1, expon.scaled = TRUE) *
#'     exp(delta * gamma + beta * (y - mu) - alpha * q)
#' }
#' ggplot2::ggplot(data.frame(dx), ggplot2::aes(dx)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
#'                           bins = 30, fill = "grey80", colour = "grey40") +
#'   ggplot2::stat_function(fun = dnig, colour = "red") +
#'   ggplot2::labs(x = "dX", y = "Density", title = "Increments of the NIG process")
#'
#' # 8. Time-scaled NIG process X_t = Y_{A(t)}, Y with delta = 1:
#' #    concave A(t) = t^0.5 and convex A(t) = t^1.5
#' x <- sim_nig(t, alpha = 2, beta = 0.5, mu = 0.2, A = function(t) t^0.5, n_traj = 10)
#' x
#' plot_traj(x, "Time-scaled NIG process, A(t) = t^0.5")
#' x <- sim_nig(t, alpha = 2, beta = 0.5, mu = 0.2, A = function(t) t^1.5, n_traj = 10)
#' plot_traj(x, "Time-scaled NIG process, A(t) = t^1.5")
#'
#' # 9. With A(t) = k t, the time-scaled process is the NIG process with
#' #    delta = k and location k mu (here k = 1.5)
#' set.seed(2)
#' y1 <- sim_nig(t, alpha = 2, beta = 0.5, mu = 0.2, A = function(t) 1.5 * t)
#' set.seed(2)
#' y2 <- sim_nig(t, alpha = 2, beta = 0.5, delta = 1.5, mu = 1.5 * 0.2)
#' all.equal(unclass(y1)[, 2], unclass(y2)[, 2])
#'
#' # 10. Bridge sampling: one trajectory. The printed result gives the method
#' x <- sim_nig(t, alpha = 2, beta = 0.5, delta = 1, mu = 0.2, method = "Bridge")
#' x
#' plot_traj(x)
#'
#' # 11. Bridge sampling: irregular inspections, the same as above
#' x <- sim_nig(plan, alpha = 2, beta = 0.5, delta = 1, mu = 0.2, method = "Bridge")
#' plot_traj(x)
#'
#' # 12. Bridge sampling: time-scaled process with A(t) = t^1.5
#' x <- sim_nig(t, alpha = 2, beta = 0.5, mu = 0.2, A = function(t) t^1.5, method = "Bridge", n_traj = 5)
#' plot_traj(x, "NIG process, A(t) = t^1.5, bridge")
#' @export
sim_nig <- function(t, alpha, beta, delta, mu, A = NULL, method = "RWA", type = NULL, n_traj = 1) {
  method <- check_sim_method(method, type, bridge = TRUE)
  if (missing(alpha) || !is.numeric(alpha) || length(alpha) != 1 || !(alpha > 0)) stop("alpha must be a positive number")
  if (missing(beta) || !is.numeric(beta) || length(beta) != 1 || !(abs(beta) < alpha)) stop("beta must satisfy |beta| < alpha")
  if (missing(mu) || !is.numeric(mu) || length(mu) != 1 || !is.finite(mu)) stop("mu must be a real number")
  if (is.null(A)) {
    if (missing(delta)) stop("delta is missing: give delta (NIG process) or A (time-scaled NIG process)")
    if (!is.numeric(delta) || length(delta) != 1 || !(delta > 0)) stop("delta must be a positive number")
    clock <- function(t) diff(t)
    model <- "NIG"
    parameters <- c(alpha = alpha, beta = beta, delta = delta, mu = mu)
  } else {
    if (!missing(delta)) stop("give delta or A, not both: with A, delta = 1")
    delta <- 1
    clock <- function(t) time_change(A, t)
    model <- "time-scaled NIG"
    parameters <- c(alpha = alpha, beta = beta, mu = mu)
  }
  gamma <- sqrt(alpha^2 - beta^2)
  rwa_path <- function(t) {
    dA <- clock(t)
    dZ <- numeric(length(dA))
    pos <- dA > 0
    dZ[pos] <- rig(sum(pos), delta * dA[pos] / gamma, (delta * dA[pos])^2)
    cumul(mu * dA + beta * dZ + sqrt(dZ) * stats::rnorm(length(dA)))
  }
  one_path <- if (method == "RWA") rwa_path else bridge_one_path(rwa_path, function(t_A, x_A, t_B, x_B, s) {
    levyBridge::nig_bridge(t_A, x_A, t_B, x_B, s, theta = c(alpha = alpha, beta = beta, delta = delta, mu = mu))
  }, A)
  simulate_paths(t, n_traj, one_path, model, parameters, A, method)
}
