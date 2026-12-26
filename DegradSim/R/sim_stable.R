#' Simulation of the strictly stable processes
#'
#' Simulates exactly, at given inspection times, one or several trajectories of
#' a strictly \eqn{\alpha}-stable process (a Levy process), with
#' \eqn{0 < \alpha < 2}, or of a time-scaled strictly \eqn{\alpha}-stable
#' process, obtained with a time-scaling function \eqn{A}.
#'
#' @section Model:
#' **Strictly \eqn{\alpha}-stable process** (Sato, 1999, theorem 14.15). Let
#' \eqn{0 < \alpha < 2}, \eqn{-1 \le \beta \le 1} and \eqn{c > 0}, with
#' \eqn{\beta = 0} if \eqn{\alpha = 1}. The process satisfies \eqn{X_0 = 0}, has
#' independent increments, and for \eqn{0 \le s < t} the characteristic function
#' of \eqn{X_t - X_s} is
#' \deqn{E\big[e^{i u (X_t - X_s)}\big] = \exp\Big(-c (t - s)\, |u|^\alpha
#'   \Big(1 - i \beta \tan\frac{\pi \alpha}{2}\, \mathrm{sgn}(u)\Big)\Big), \qquad u \in \mathbb{R}.}
#' The density has no simple expression in general. The process is
#' self-similar: \eqn{X_t} has the distribution of \eqn{t^{1/\alpha} X_1}. It is
#' purely made of jumps:
#' * \eqn{\alpha} sets the tails: the smaller \eqn{\alpha}, the heavier the
#'   tails. The variance is always infinite; the mean is 0 for
#'   \eqn{\alpha > 1} and does not exist or is infinite for \eqn{\alpha \le 1};
#' * \eqn{\beta} sets the asymmetry: \eqn{\beta = 0} gives symmetric increments,
#'   \eqn{\beta = 1} only positive jumps. For \eqn{\alpha < 1} and
#'   \eqn{\beta = 1} the process is increasing (stable subordinator).
#'
#' Special cases: \eqn{\alpha = 1/2}, \eqn{\beta = 1} is the stable-1/2
#' subordinator of [sim_stable12()] with the same \eqn{c}; \eqn{\alpha = 1},
#' \eqn{\beta = 0} is the Cauchy process of [sim_cauchy()] with
#' \eqn{\gamma = c}. The case \eqn{\alpha = 1}, \eqn{\beta \ne 0} is refused,
#' because the process is then not strictly stable, and \eqn{\alpha = 2} is a
#' Wiener process without drift, given by [sim_wiener()].
#'
#' **Time-scaled strictly \eqn{\alpha}-stable process** (`A` given). With the
#' time-scaling function \eqn{A} defined in [DegradSim-package],
#' \eqn{X_t = Y_{A(t)}}, where \eqn{Y} is the strictly \eqn{\alpha}-stable
#' process with \eqn{c = 1} (identifiability, see [DegradSim-package]): in the
#' characteristic function above, \eqn{c (t - s)} is replaced by
#' \eqn{A(t) - A(s)}.
#'
#' @section Exact simulation:
#' Random walk approximation, described in [DegradSim-package]. The increments
#' are drawn by the method of Chambers, Mallows and Stuck (1976), based on a
#' representation of Zolotarev (Devroye, 1986, theorem IV.6.7), then cumulated.
#' With \eqn{\Delta t_i = t_i - t_{i-1}} and
#' \eqn{\theta = \arctan(\beta \tan(\pi \alpha / 2))}, for each increment:
#' 1. draw \eqn{U} uniform on \eqn{]-\pi/2, \pi/2[} and \eqn{E} exponential with
#'    mean 1, independent;
#' 2. compute
#'    \deqn{\Delta X_i = \Big(\frac{c\, \Delta t_i}{\cos \theta}\Big)^{1/\alpha}
#'      \frac{\sin(\alpha U + \theta)}{(\cos U)^{1/\alpha}}
#'      \Big(\frac{\cos((1 - \alpha) U - \theta)}{E}\Big)^{(1 - \alpha)/\alpha}.}
#'
#' For the time-scaled process, \eqn{c = 1} and \eqn{\Delta t_i} is replaced by
#' \eqn{A(t_i) - A(t_{i-1})}.
#'
#' With `method = "Bridge"`, the values are drawn by
#' [levyBridge::stable_bridge()]: see the section Simulation methods of
#' [DegradSim-package]. For the time-scaled process, the bridge is applied at
#' the times \eqn{A(t_i)}, with \eqn{c = 1}.
#' The bridge of the strictly stable process is drawn by acceptance-rejection
#' with numerically computed densities: this method is much slower than `"RWA"`,
#' of the order of 5 to 20 milliseconds per simulated value. For a small
#' \eqn{\alpha} (below 0.4), one jump can be so large that the other increments
#' are lost in the rounding of the levels: use `"RWA"`, which keeps the
#' increments in `attr(x, "dx")`.
#'
#' @inheritParams sim_gamma
#' @param alpha Stability index, \eqn{0 < \alpha < 2}: the smaller
#'   \eqn{\alpha}, the heavier the tails.
#' @param beta Asymmetry parameter, \eqn{-1 \le \beta \le 1}; it must be 0 when
#'   \eqn{\alpha = 1}.
#' @param c Scale parameter per unit of time, \eqn{c > 0}: the increments are
#'   proportional to \eqn{c^{1/\alpha}}. Not given when `A` is given (then
#'   \eqn{c = 1}).
#' @param A `NULL` (default) for the strictly stable process, or the
#'   time-scaling function \eqn{A} of the time-scaled process (defined in
#'   [DegradSim-package]): a vectorized R function of `t`, for instance
#'   `function(t) t^1.5`.
#'
#' @inherit sim_gamma return
#'
#' @references
#' Chambers, J. M., Mallows, C. L. and Stuck, B. W. (1976). A method for
#' simulating stable random variables. *Journal of the American Statistical
#' Association*, 71(354), 340-344.
#'
#' Devroye, L. (1986). *Non-Uniform Random Variate Generation*. Springer, New
#' York.
#'
#' Sato, K. (1999). *Lévy Processes and Infinitely Divisible Distributions*.
#' Cambridge University Press, Cambridge.
#'
#' @seealso
#' * [sim_stable12()], [sim_cauchy()]: the two special cases;
#' * [plot_traj()], [traj_df()], [inspection_times()], [plot_plan()].
#'
#' @examples
#' # 1. One trajectory with 20 regular inspections up to 100 (step 5)
#' t <- inspection_times("regular", n = 20, tmax = 100)$time
#' set.seed(1)
#' x <- sim_stable(t, alpha = 1.5, beta = 0.5, c = 1)
#' x
#' plot_traj(x)
#'
#' # 1b. One trajectory with 20 inspections up to 100 whose steps increase
#' #     (inspections less and less frequent)
#' t_inc <- inspection_times("increasing", n = 20, tmax = 100)$time
#' round(diff(t_inc), 2)
#' x <- sim_stable(t_inc, alpha = 1.5, beta = 0.5, c = 1)
#' plot_traj(x)
#'
#' # 2. Five trajectories with the same inspection times
#' x <- sim_stable(t, alpha = 1.5, beta = 0.5, c = 1, n_traj = 5)
#' plot_traj(x)
#'
#' # Same times for all the trajectories: a matrix with the column t,
#' # then one column per trajectory (X1, X2, ...)
#' head(x[, 1:4])
#'
#' # 3. Irregular inspections, more and more frequent over time
#' plan <- inspection_times("decreasing", n = 20, n_traj = 5, tmax = 100)
#' x <- sim_stable(plan, alpha = 1.5, beta = 0.5, c = 1)
#' plot_traj(x)
#'
#' # 4. Different inspection times for each trajectory: a list of data frames
#' x <- sim_stable(list(c(0, 1, 3, 6), c(0, 2, 4, 6, 8, 10)), alpha = 1.5, beta = 0.5, c = 1)
#' x[[2]]
#' x[[2]]$X
#'
#' # 5. Increasing process: stable subordinator (alpha < 1 and beta = 1)
#' x <- sim_stable(t, alpha = 0.8, beta = 1, c = 0.5, n_traj = 5)
#' plot_traj(x, "Stable subordinator, alpha = 0.8")
#'
#' # 6. Symmetric increments (beta = 0)
#' x <- sim_stable(t, alpha = 1.5, beta = 0, c = 1, n_traj = 5)
#' plot_traj(x, "Symmetric stable process, alpha = 1.5")
#'
#' # 7. All the simulated data in a single data frame, with the increments
#' head(traj_df(x))
#' head(traj_df(x, increments = TRUE))
#'
#' # 8. Histogram of the increments, with the density of the increments in red,
#' #    computed by numerical inversion of the characteristic function.
#' #    Constant step h = 5: the increments are i.i.d. The extreme values (2 per
#' #    cent on each side) are not drawn, but are counted in the density
#' x <- sim_stable(t, alpha = 1.5, beta = 0.5, c = 1, n_traj = 200)
#' dx <- traj_df(x, increments = TRUE)$dX
#' dx <- dx[!is.na(dx)]
#' dstable <- function(y, alpha = 1.5, beta = 0.5, ch = 1 * 5) {
#'   k <- beta * tan(pi * alpha / 2)
#'   f <- function(u, y) exp(-ch * u^alpha) * cos(ch * k * u^alpha - u * y) / pi
#'   sapply(y, function(y) integrate(f, 0, (40 / ch)^(1 / alpha), y = y, subdivisions = 2000)$value)
#' }
#' b <- seq(quantile(dx, 0.02), quantile(dx, 0.98), length.out = 41)
#' ggplot2::ggplot(data.frame(dx), ggplot2::aes(dx)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(count) / length(dx) / (b[2] - b[1])),
#'                           breaks = b, fill = "grey80", colour = "grey40") +
#'   ggplot2::stat_function(fun = dstable, colour = "red", xlim = range(b)) +
#'   ggplot2::labs(x = "dX", y = "Density", title = "Increments of the strictly stable process")
#'
#' # 9. Time-scaled process X_t = Y_{A(t)}, Y with c = 1:
#' #    concave A(t) = t^0.5 and convex A(t) = t^1.5
#' x <- sim_stable(t, alpha = 1.5, beta = 0.5, A = function(t) t^0.5, n_traj = 5)
#' x
#' plot_traj(x, "Time-scaled stable process, A(t) = t^0.5")
#' x <- sim_stable(t, alpha = 1.5, beta = 0.5, A = function(t) t^1.5, n_traj = 5)
#' plot_traj(x, "Time-scaled stable process, A(t) = t^1.5")
#'
#' # 10. With A(t) = c t, the time-scaled process is the stable process with parameter c
#' set.seed(2)
#' y1 <- sim_stable(t, alpha = 1.5, beta = 0.5, A = function(t) 2 * t)
#' set.seed(2)
#' y2 <- sim_stable(t, alpha = 1.5, beta = 0.5, c = 2)
#' all.equal(unclass(y1)[, 2], unclass(y2)[, 2])
#'
#' # 11. Bridge sampling: one trajectory. The printed result gives the method
#' x <- sim_stable(t, alpha = 1.5, beta = 0.5, c = 1, method = "Bridge")
#' x
#' plot_traj(x)
#'
#' # 12. Bridge sampling: irregular inspections, the same as above
#' x <- sim_stable(plan, alpha = 1.5, beta = 0.5, c = 1, method = "Bridge")
#' plot_traj(x)
#'
#' # 13. Bridge sampling: time-scaled process with A(t) = t^1.5
#' x <- sim_stable(t, alpha = 1.5, beta = 0.5, A = function(t) t^1.5, method = "Bridge", n_traj = 5)
#' plot_traj(x, "Strictly stable process, A(t) = t^1.5, bridge")
#' @export
sim_stable <- function(t, alpha, beta, c, A = NULL, method = "RWA", type = NULL, n_traj = 1) {
  method <- check_sim_method(method, type, bridge = TRUE)
  if (missing(alpha) || !is.numeric(alpha) || length(alpha) != 1 || !(alpha > 0 && alpha < 2)) stop("alpha must be in (0, 2)")
  if (missing(beta) || !is.numeric(beta) || length(beta) != 1 || !(abs(beta) <= 1)) stop("beta must be in [-1, 1]")
  if (alpha == 1 && beta != 0) stop("beta must be 0 when alpha = 1: otherwise the process is not strictly stable")
  if (is.null(A)) {
    if (missing(c)) stop("c is missing: give c (stable process) or A (time-scaled stable process)")
    if (!is.numeric(c) || length(c) != 1 || !(c > 0)) stop("c must be a positive number")
    clock <- function(t) c * diff(t)
    model <- "strictly stable"
    parameters <- c(alpha = alpha, beta = beta, c = c)
  } else {
    if (!missing(c)) stop("give c or A, not both: with A, c = 1")
    c <- 1
    clock <- function(t) time_change(A, t)
    model <- "time-scaled strictly stable"
    parameters <- c(alpha = alpha, beta = beta)
  }
  rwa_path <- function(t) {
    dA <- clock(t)
    cumul(dA^(1 / alpha) * rstable(length(dA), alpha, beta))
  }
  one_path <- if (method == "RWA") rwa_path else bridge_one_path(rwa_path, function(t_A, x_A, t_B, x_B, s) {
    levyBridge::stable_bridge(t_A, x_A, t_B, x_B, s, theta = c(alpha = alpha, beta = beta, c = c))
  }, A)
  simulate_paths(t, n_traj, one_path, model, parameters, A, method)
}

rstable <- function(n, alpha, beta) {
  theta <- atan(beta * tan(pi * alpha / 2))
  U <- stats::runif(n, -pi / 2, pi / 2)
  E <- stats::rexp(n)
  sin(alpha * U + theta) / (cos(theta) * cos(U))^(1 / alpha) * (cos((1 - alpha) * U - theta) / E)^((1 - alpha) / alpha)
}
