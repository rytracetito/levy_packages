#' Simulation of the Cauchy process
#'
#' Simulates exactly, at given inspection times, one or several trajectories of
#' a Cauchy process (a Levy process) or of a time-scaled Cauchy process,
#' obtained with a time-scaling function \eqn{A}.
#'
#' @section Model:
#' **Cauchy process** (Hoyle, 2010, section 2.9). Let \eqn{\gamma > 0}. The
#' process satisfies \eqn{X_0 = 0}, has independent increments, and for
#' \eqn{0 \le s < t},
#' \deqn{X_t - X_s \sim Cauchy\big(0, \gamma (t - s)\big),}
#' with the density
#' \deqn{f_{t-s}(x) = \frac{\gamma (t - s)}{\pi \big(x^2 + \gamma^2 (t - s)^2\big)}, \qquad x \in \mathbb{R}.}
#' It is a symmetric Levy process, purely made of jumps, whose trajectories are
#' not monotone. Its mean is not defined and its second moment is infinite:
#' \eqn{\gamma (t - s)} is a scale (the half-width of the interquartile range of
#' the increment), not a standard deviation. It is the process of [sim_stable()]
#' with \eqn{\alpha = 1}, \eqn{\beta = 0} and \eqn{c = \gamma}.
#'
#' **Time-scaled Cauchy process** (`A` given). With the time-scaling function
#' \eqn{A} defined in [DegradSim-package], \eqn{X_t = Y_{A(t)}}, where \eqn{Y}
#' is the Cauchy process with \eqn{\gamma = 1} (identifiability, see
#' [DegradSim-package]):
#' \deqn{X_t - X_s \sim Cauchy\big(0, A(t) - A(s)\big).}
#'
#' @section Exact simulation:
#' Random walk approximation, described in [DegradSim-package]: the increments
#' \eqn{\Delta X_i \sim Cauchy(0, \gamma \Delta t_i)}, with
#' \eqn{\Delta t_i = t_i - t_{i-1}}, are drawn independently by
#' [stats::rcauchy()], then cumulated. For the time-scaled process,
#' \eqn{\gamma = 1} and \eqn{\Delta t_i} is replaced by
#' \eqn{A(t_i) - A(t_{i-1})}.
#'
#' With `method = "Bridge"`, the values are drawn by
#' [levyBridge::cauchy_bridge()]: see the section Simulation methods of
#' [DegradSim-package]. For the time-scaled process, the bridge is applied at
#' the times \eqn{A(t_i)}, with \eqn{\gamma = 1}.
#'
#' @inheritParams sim_gamma
#' @param gamma Scale parameter per unit of time, \eqn{\gamma > 0}. Not given
#'   when `A` is given (then \eqn{\gamma = 1}).
#' @param A `NULL` (default) for the Cauchy process, or the time-scaling
#'   function \eqn{A} of the time-scaled process (defined in
#'   [DegradSim-package]): a vectorized R function of `t`, for instance
#'   `function(t) t^1.5`.
#'
#' @inherit sim_gamma return
#'
#' @references
#' Hoyle, A. E. V. (2010). *Information-Based Models for Finance and
#' Insurance*. PhD thesis, Imperial College London. arXiv:1010.0829.
#'
#' @seealso
#' * [sim_stable()], [sim_stable12()]: the other stable processes;
#' * [plot_traj()], [traj_df()], [inspection_times()], [plot_plan()].
#'
#' @examples
#' # 1. One trajectory with 20 regular inspections up to 100 (step 5)
#' t <- inspection_times("regular", n = 20, tmax = 100)$time
#' set.seed(1)
#' x <- sim_cauchy(t, gamma = 0.5)
#' x
#' plot_traj(x)
#'
#' # 1b. One trajectory with 20 inspections up to 100 whose steps increase
#' #     (inspections less and less frequent)
#' t_inc <- inspection_times("increasing", n = 20, tmax = 100)$time
#' round(diff(t_inc), 2)
#' x <- sim_cauchy(t_inc, gamma = 0.5)
#' plot_traj(x)
#'
#' # 2. Five trajectories with the same inspection times
#' x <- sim_cauchy(t, gamma = 0.5, n_traj = 5)
#' plot_traj(x)
#'
#' # Same times for all the trajectories: a matrix with the column t,
#' # then one column per trajectory (X1, X2, ...)
#' head(x[, 1:4])
#'
#' # 3. Irregular inspections, more and more frequent over time
#' plan <- inspection_times("decreasing", n = 20, n_traj = 5, tmax = 100)
#' x <- sim_cauchy(plan, gamma = 0.5)
#' plot_traj(x)
#'
#' # 4. Different inspection times for each trajectory: a list of data frames
#' x <- sim_cauchy(list(c(0, 1, 3, 6), c(0, 2, 4, 6, 8, 10)), gamma = 0.5)
#' x[[2]]
#' x[[2]]$X
#'
#' # 5. All the simulated data in a single data frame, with the increments
#' head(traj_df(x))
#' head(traj_df(x, increments = TRUE))
#'
#' # 6. Histogram of the increments, with the density of the increments in red.
#' #    Constant step h = 5: the increments are i.i.d. The extreme values (5 per
#' #    cent on each side) are not drawn, but are counted in the density
#' x <- sim_cauchy(t, gamma = 0.5, n_traj = 200)
#' dx <- traj_df(x, increments = TRUE)$dX
#' dx <- dx[!is.na(dx)]
#' b <- seq(quantile(dx, 0.05), quantile(dx, 0.95), length.out = 41)
#' ggplot2::ggplot(data.frame(dx), ggplot2::aes(dx)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(count) / length(dx) / (b[2] - b[1])),
#'                           breaks = b, fill = "grey80", colour = "grey40") +
#'   ggplot2::stat_function(fun = dcauchy, args = list(scale = 0.5 * 5), colour = "red", xlim = range(b)) +
#'   ggplot2::labs(x = "dX", y = "Density", title = "Increments of the Cauchy process")
#'
#' # 7. Time-scaled process X_t = Y_{A(t)}, Y with gamma = 1:
#' #    concave A(t) = t^0.5 and convex A(t) = t^1.5
#' x <- sim_cauchy(t, A = function(t) t^0.5, n_traj = 5)
#' x
#' plot_traj(x, "Time-scaled Cauchy process, A(t) = t^0.5")
#' x <- sim_cauchy(t, A = function(t) t^1.5, n_traj = 5)
#' plot_traj(x, "Time-scaled Cauchy process, A(t) = t^1.5")
#'
#' # 8. With A(t) = gamma t, the time-scaled process is the Cauchy process
#' #    with parameter gamma
#' set.seed(2)
#' y1 <- sim_cauchy(t, A = function(t) 0.5 * t)
#' set.seed(2)
#' y2 <- sim_cauchy(t, gamma = 0.5)
#' all.equal(unclass(y1)[, 2], unclass(y2)[, 2])
#'
#' # 9. Bridge sampling: one trajectory. The printed result gives the method
#' x <- sim_cauchy(t, gamma = 0.5, method = "Bridge")
#' x
#' plot_traj(x)
#'
#' # 10. Bridge sampling: irregular inspections, the same as above
#' x <- sim_cauchy(plan, gamma = 0.5, method = "Bridge")
#' plot_traj(x)
#'
#' # 11. Bridge sampling: time-scaled process with A(t) = t^1.5
#' x <- sim_cauchy(t, A = function(t) t^1.5, method = "Bridge", n_traj = 5)
#' plot_traj(x, "Cauchy process, A(t) = t^1.5, bridge")
#' @export
sim_cauchy <- function(t, gamma, A = NULL, method = "RWA", type = NULL, n_traj = 1) {
  method <- check_sim_method(method, type, bridge = TRUE)
  if (is.null(A)) {
    if (missing(gamma)) stop("gamma is missing: give gamma (Cauchy process) or A (time-scaled Cauchy process)")
    if (!is.numeric(gamma) || length(gamma) != 1 || !(gamma > 0)) stop("gamma must be a positive number")
    clock <- function(t) gamma * diff(t)
    model <- "Cauchy"
    parameters <- c(gamma = gamma)
  } else {
    if (!missing(gamma)) stop("give gamma or A, not both: with A, gamma = 1")
    gamma <- 1
    clock <- function(t) time_change(A, t)
    model <- "time-scaled Cauchy"
    parameters <- numeric(0)
  }
  rwa_path <- function(t) {
    dA <- clock(t)
    cumul(stats::rcauchy(length(dA), scale = dA))
  }
  one_path <- if (method == "RWA") rwa_path else bridge_one_path(rwa_path, function(t_A, x_A, t_B, x_B, s) {
    levyBridge::cauchy_bridge(t_A, x_A, t_B, x_B, s, theta = c(gamma = gamma))
  }, A)
  simulate_paths(t, n_traj, one_path, model, parameters, A, method)
}
