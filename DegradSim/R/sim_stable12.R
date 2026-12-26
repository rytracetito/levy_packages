#' Simulation of the stable-1/2 subordinator
#'
#' Simulates exactly, at given inspection times, one or several trajectories of
#' a stable-1/2 subordinator (an increasing Levy process) or of a time-scaled
#' stable-1/2 subordinator, obtained with a time-scaling function \eqn{A}.
#'
#' @section Model:
#' **Stable-1/2 subordinator** (Hoyle, 2010, section 2.8). Let \eqn{c > 0}. The
#' process satisfies \eqn{X_0 = 0}, has independent increments, and for
#' \eqn{0 \le s < t} the increment \eqn{X_t - X_s} has the density
#' \deqn{f_{t-s}(x) = \frac{c (t - s)}{\sqrt{2 \pi}\, x^{3/2}}
#'   \exp\Big(-\frac{c^2 (t - s)^2}{2 x}\Big), \qquad x > 0,}
#' called the Levy distribution. Its distribution function is
#' \eqn{2 \Phi(-c (t - s) / \sqrt{x})}, where \eqn{\Phi} is the distribution
#' function of \eqn{\mathcal{N}(0, 1)}. It is a Levy process, increasing and
#' purely made of jumps, whose mean is infinite: \eqn{E[X_t^p]} is finite only
#' for \eqn{p < 1/2}. The level is therefore dominated by a few very large
#' jumps. It is the process of [sim_stable()] with \eqn{\alpha = 1/2},
#' \eqn{\beta = 1} and the same \eqn{c}.
#'
#' **Time-scaled stable-1/2 subordinator** (`A` given). With the time-scaling
#' function \eqn{A} defined in [DegradSim-package], \eqn{X_t = Y_{A(t)}}, where
#' \eqn{Y} is the stable-1/2 subordinator with \eqn{c = 1} (identifiability, see
#' [DegradSim-package]): the density of \eqn{X_t - X_s} is the one above, with
#' \eqn{c (t - s)} replaced by \eqn{A(t) - A(s)}.
#'
#' @section Exact simulation:
#' Random walk approximation, described in [DegradSim-package]. If
#' \eqn{Z \sim \mathcal{N}(0, 1)}, then \eqn{1 / Z^2} has the density above with
#' \eqn{c (t - s) = 1} (Hoyle, 2010, equation (2.96): \eqn{1 / X_t} has a gamma
#' distribution). The increments are therefore drawn as
#' \deqn{\Delta X_i = \frac{(c\, \Delta t_i)^2}{Z_i^2}, \qquad \Delta t_i = t_i - t_{i-1},}
#' with \eqn{Z_i} independent \eqn{\mathcal{N}(0, 1)}, then cumulated. For the
#' time-scaled process, \eqn{c = 1} and \eqn{\Delta t_i} is replaced by
#' \eqn{A(t_i) - A(t_{i-1})}.
#'
#' With `method = "Bridge"`, the values are drawn by
#' [levyBridge::stable12_bridge()]: see the section Simulation methods of
#' [DegradSim-package]. For the time-scaled process, the bridge is applied at
#' the times \eqn{A(t_i)}, with \eqn{c = 1}.
#'
#' @inheritParams sim_gamma
#' @param c Activity parameter, \eqn{c > 0}: the larger \eqn{c}, the larger the
#'   increments. Not given when `A` is given (then \eqn{c = 1}).
#' @param A `NULL` (default) for the stable-1/2 subordinator, or the
#'   time-scaling function \eqn{A} of the time-scaled process (defined in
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
#' * [sim_stable()], [sim_cauchy()]: the other stable processes;
#' * [plot_traj()], [traj_df()], [inspection_times()], [plot_plan()].
#'
#' @examples
#' # 1. One trajectory with 20 regular inspections up to 100 (step 5)
#' t <- inspection_times("regular", n = 20, tmax = 100)$time
#' set.seed(1)
#' x <- sim_stable12(t, c = 0.5)
#' x
#' plot_traj(x)
#'
#' # 1b. One trajectory with 20 inspections up to 100 whose steps increase
#' #     (inspections less and less frequent)
#' t_inc <- inspection_times("increasing", n = 20, tmax = 100)$time
#' round(diff(t_inc), 2)
#' x <- sim_stable12(t_inc, c = 0.5)
#' plot_traj(x)
#'
#' # 2. Five trajectories with the same inspection times
#' x <- sim_stable12(t, c = 0.5, n_traj = 5)
#' plot_traj(x)
#'
#' # Same times for all the trajectories: a matrix with the column t,
#' # then one column per trajectory (X1, X2, ...)
#' head(x[, 1:4])
#'
#' # The levels are easier to compare on a logarithmic scale
#' plot_traj(x) + ggplot2::scale_y_log10()
#'
#' # 3. Irregular inspections, more and more frequent over time
#' plan <- inspection_times("decreasing", n = 20, n_traj = 5, tmax = 100)
#' x <- sim_stable12(plan, c = 0.5)
#' plot_traj(x)
#'
#' # 4. Different inspection times for each trajectory: a list of data frames
#' x <- sim_stable12(list(c(0, 1, 3, 6), c(0, 2, 4, 6, 8, 10)), c = 0.5)
#' x[[2]]
#' x[[2]]$X
#'
#' # 5. All the simulated data in a single data frame, with the increments
#' head(traj_df(x))
#' head(traj_df(x, increments = TRUE))
#'
#' # 6. Histogram of the increments, with the density of the increments in red.
#' #    Constant step h = 5: the increments are i.i.d. The very large values
#' #    (beyond the quantile 0.80) are not drawn, but are counted in the density
#' x <- sim_stable12(t, c = 0.5, n_traj = 200)
#' dx <- traj_df(x, increments = TRUE)$dX
#' dx <- dx[!is.na(dx)]
#' ch <- 0.5 * 5
#' dens <- function(y) ch / sqrt(2 * pi * y^3) * exp(-ch^2 / (2 * y))
#' b <- seq(0, quantile(dx, 0.80), length.out = 41)
#' ggplot2::ggplot(data.frame(dx), ggplot2::aes(dx)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(count) / length(dx) / b[2]),
#'                           breaks = b, fill = "grey80", colour = "grey40") +
#'   ggplot2::stat_function(fun = dens, colour = "red", xlim = c(1e-6, max(b))) +
#'   ggplot2::labs(x = "dX", y = "Density", title = "Increments of the stable-1/2 subordinator")
#'
#' # 7. Time-scaled process X_t = Y_{A(t)}, Y with c = 1:
#' #    concave A(t) = t^0.5 and convex A(t) = t^1.5
#' x <- sim_stable12(t, A = function(t) t^0.5, n_traj = 5)
#' x
#' plot_traj(x, "Time-scaled stable-1/2 subordinator, A(t) = t^0.5")
#' x <- sim_stable12(t, A = function(t) t^1.5, n_traj = 5)
#' plot_traj(x, "Time-scaled stable-1/2 subordinator, A(t) = t^1.5")
#'
#' # 8. With A(t) = c t, the time-scaled process is the subordinator with parameter c
#' set.seed(2)
#' y1 <- sim_stable12(t, A = function(t) 0.5 * t)
#' set.seed(2)
#' y2 <- sim_stable12(t, c = 0.5)
#' all.equal(unclass(y1)[, 2], unclass(y2)[, 2])
#'
#' # 9. Bridge sampling: one trajectory. The printed result gives the method
#' x <- sim_stable12(t, c = 0.5, method = "Bridge")
#' x
#' plot_traj(x)
#'
#' # 10. Bridge sampling: irregular inspections, the same as above
#' x <- sim_stable12(plan, c = 0.5, method = "Bridge")
#' plot_traj(x)
#'
#' # 11. Bridge sampling: time-scaled process with A(t) = t^1.5
#' x <- sim_stable12(t, A = function(t) t^1.5, method = "Bridge", n_traj = 5)
#' plot_traj(x, "Stable-1/2 subordinator, A(t) = t^1.5, bridge")
#' @export
sim_stable12 <- function(t, c, A = NULL, method = "RWA", type = NULL, n_traj = 1) {
  method <- check_sim_method(method, type, bridge = TRUE)
  if (is.null(A)) {
    if (missing(c)) stop("c is missing: give c (stable-1/2 subordinator) or A (time-scaled stable-1/2 subordinator)")
    if (!is.numeric(c) || length(c) != 1 || !(c > 0)) stop("c must be a positive number")
    clock <- function(t) c * diff(t)
    model <- "stable-1/2"
    parameters <- c(c = c)
  } else {
    if (!missing(c)) stop("give c or A, not both: with A, c = 1")
    c <- 1
    clock <- function(t) time_change(A, t)
    model <- "time-scaled stable-1/2"
    parameters <- numeric(0)
  }
  rwa_path <- function(t) {
    dA <- clock(t)
    cumul(dA^2 / stats::rnorm(length(dA))^2)
  }
  one_path <- if (method == "RWA") rwa_path else bridge_one_path(rwa_path, function(t_A, x_A, t_B, x_B, s) {
    levyBridge::stable12_bridge(t_A, x_A, t_B, x_B, s, theta = c(c = c))
  }, A)
  simulate_paths(t, n_traj, one_path, model, parameters, A, method)
}
