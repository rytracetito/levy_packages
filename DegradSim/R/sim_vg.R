#' Simulation of the variance-gamma process
#'
#' Simulates exactly, at given inspection times, one or several trajectories of
#' a variance-gamma (VG) process (a Levy process) or of a time-scaled
#' variance-gamma process, obtained with a time-scaling function \eqn{A}.
#'
#' @section Model:
#' Let \eqn{\theta} be real, \eqn{\sigma > 0} and \eqn{\nu > 0}. Let \eqn{G}
#' be a gamma process with
#' \eqn{G_t - G_s \sim \Gamma((t - s) / \nu, \text{rate } 1 / \nu)}, so that
#' \eqn{E[G_t] = t} and \eqn{Var(G_t) = \nu t}, and \eqn{B} an independent
#' standard Brownian motion. The VG process is the Brownian motion with drift
#' evaluated at the random time \eqn{G_t} given by the gamma process \eqn{G}:
#' \deqn{X_t = \theta G_t + \sigma B_{G_t}, \qquad t \ge 0.}
#' It is a Levy process: \eqn{X_0 = 0}, its increments are independent and
#' stationary, \eqn{E[X_t] = \theta t} and
#' \eqn{Var(X_t) = (\sigma^2 + \theta^2 \nu)\, t}. The trajectories are not
#' monotone, purely made of jumps, of finite variation. As \eqn{\nu \to 0}, the
#' VG process tends to the Wiener process \eqn{\theta t + \sigma B_t}.
#'
#' **Time-scaled variance-gamma process** (`A` given). With the time-scaling
#' function \eqn{A} defined in [DegradSim-package], \eqn{X_t = Y_{A(t)}}, where
#' \eqn{Y} is the VG process with \eqn{\nu = 1} (identifiability, see
#' [DegradSim-package]) and parameters \eqn{\theta}, \eqn{\sigma}:
#' \deqn{X_t = \theta\, G_{A(t)} + \sigma B_{G_{A(t)}},}
#' where \eqn{G} is the gamma process with \eqn{\nu = 1}. The gamma clock
#' \eqn{H_t = G_{A(t)}} is then the time-scaled gamma process of [sim_gamma()]
#' with rate 1, \eqn{H_t - H_s \sim \Gamma\big(A(t) - A(s),\ 1\big)}, and
#' conditionally on its increment \eqn{\Delta H},
#' \eqn{X_t - X_s \sim \mathcal{N}(\theta \Delta H, \sigma^2 \Delta H)}.
#' Then \eqn{E[X_t] = \theta A(t)} and
#' \eqn{Var(X_t) = (\sigma^2 + \theta^2) A(t)}. A classical choice is
#' \eqn{A(t) = c\, t^\beta}.
#'
#' @section Exact simulation:
#' Random walk approximation, described in [DegradSim-package]: each
#' increment, over a time \eqn{\Delta t_i = t_i - t_{i-1}}, is drawn by one of
#' two exact algorithms (argument `increments`), which give the same distribution,
#' then the increments are cumulated. For the time-scaled process, the
#' algorithms below are applied with \eqn{\nu = 1} and the time step
#' \eqn{\Delta t_i} replaced by \eqn{A(t_i) - A(t_{i-1})}.
#'
#' **Algorithm 1, subordination** (`increments = "subordination"`, default).
#' Conditionally on the increment \eqn{\Delta G} of the gamma process,
#' \eqn{X_t - X_s \sim \mathcal{N}(\theta \Delta G, \sigma^2 \Delta G)}:
#' 1. draw independently \eqn{\Delta G_i \sim \Gamma(\Delta t_i / \nu)} with
#'    scale \eqn{\nu};
#' 2. compute \eqn{\Delta X_i = \theta \Delta G_i + \sigma \sqrt{\Delta G_i}\, Z_i},
#'    with \eqn{Z_i} independent \eqn{\mathcal{N}(0, 1)}.
#'
#' This algorithm follows the definition of the process and also gives the
#' gamma process \eqn{G}.
#'
#' **Algorithm 2, difference of two gamma processes** (`increments = "difference"`).
#' Let
#' \deqn{\mu_\pm = \frac{1}{2} \sqrt{\theta^2 + \frac{2 \sigma^2}{\nu}} \pm \frac{\theta}{2} > 0,}
#' and \eqn{G_+}, \eqn{G_-} two independent gamma processes with shapes
#' \eqn{t / \nu} and scales \eqn{\nu \mu_\pm}. Then \eqn{X} has the same
#' distribution as \eqn{G_+ - G_-}: since \eqn{\mu_+ - \mu_- = \theta} and
#' \eqn{\nu^2 \mu_+ \mu_- = \sigma^2 \nu / 2}, the characteristic function of
#' \eqn{\Delta G_+ - \Delta G_-} over a time \eqn{\Delta t} is
#' \deqn{(1 - i u \nu \mu_+)^{-\Delta t / \nu} (1 + i u \nu \mu_-)^{-\Delta t / \nu}
#'   = \big(1 - i u \theta \nu + \sigma^2 \nu u^2 / 2\big)^{-\Delta t / \nu},}
#' which is the characteristic function of the VG increment (Madan et al.,
#' 1998).
#' 1. Draw independently \eqn{\Delta G^+_i \sim \Gamma(\Delta t_i / \nu)} with
#'    scale \eqn{\nu \mu_+} and \eqn{\Delta G^-_i \sim \Gamma(\Delta t_i / \nu)}
#'    with scale \eqn{\nu \mu_-};
#' 2. compute \eqn{\Delta X_i = \Delta G^+_i - \Delta G^-_i}.
#'
#' This algorithm only uses gamma draws.
#'
#' With `method = "Bridge"`, the values are drawn by
#' [levyBridge::vg_bridge()]: see the section Simulation methods of
#' [DegradSim-package].
#' The argument `increments` then only concerns the draw of the value at the
#' last inspection time. For the time-scaled process, the bridge is applied at
#' the times \eqn{A(t_i)}, with \eqn{\nu = 1}.
#'
#' @inheritParams sim_gamma
#' @param theta Drift of the subordinated Brownian motion, real: mean
#'   degradation per unit of time (per unit of \eqn{A(t)} for the time-scaled
#'   process).
#' @param sigma Diffusion coefficient of the subordinated Brownian motion,
#'   \eqn{\sigma > 0} (standard deviation, not variance).
#' @param nu Variance rate of the gamma process \eqn{G}, \eqn{\nu > 0}: the larger
#'   \eqn{\nu}, the larger the jumps; as \eqn{\nu \to 0} the process becomes a
#'   Wiener process. Not given when `A` is given (then \eqn{\nu = 1}).
#' @param A `NULL` (default) for the variance-gamma process, or the
#'   time-scaling function \eqn{A} of the time-scaled process (defined in
#'   [DegradSim-package]): a vectorized R function of `t`, for instance
#'   `function(t) t^1.5`.
#' @param increments Algorithm that draws each increment:
#'   * `"subordination"` (default);
#'   * `"difference"`: difference of two gamma processes.
#'
#'   Both are exact and give the same distribution; see the section Exact
#'   simulation.
#'
#' @inherit sim_gamma return
#'
#' @references
#' Madan, D. B., Carr, P. P. and Chang, E. C. (1998). The variance gamma
#' process and option pricing. *European Finance Review*, 2(1), 79-105.
#' \doi{10.1023/A:1009703431535}
#'
#' @seealso
#' * [sim_gamma()], [sim_wiener()], [sim_ig()], [sim_meixner()]: the other
#'   time-scaled processes;
#' * [plot_traj()], [traj_df()], [inspection_times()], [plot_plan()].
#'
#' @examples
#' # 1. One trajectory with 20 regular inspections up to 100 (step 5)
#' t <- inspection_times("regular", n = 20, tmax = 100)$time
#' set.seed(1)
#' x <- sim_vg(t, theta = 0.5, sigma = 1.2, nu = 0.8)
#' x
#' plot_traj(x)
#'
#' # 1b. One trajectory with 20 inspections up to 100 whose steps increase
#' #     (inspections less and less frequent)
#' t_inc <- inspection_times("increasing", n = 20, tmax = 100)$time
#' round(diff(t_inc), 2)
#' x <- sim_vg(t_inc, theta = 0.5, sigma = 1.2, nu = 0.8)
#' plot_traj(x)
#'
#' # 2. Ten trajectories, simulated by subordination (default)
#' x <- sim_vg(t, theta = 0.5, sigma = 1.2, nu = 0.8, n_traj = 10)
#' plot_traj(x)
#'
#' # Same times for all the trajectories: a matrix with the column t,
#' # then one column per trajectory (X1, X2, ...)
#' head(x[, 1:4])
#'
#' # 3. The same model simulated as a difference of two gamma processes
#' y <- sim_vg(t, theta = 0.5, sigma = 1.2, nu = 0.8, increments = "difference", n_traj = 10)
#' plot_traj(y, "Variance-gamma process, difference of two gamma processes")
#'
#' # 4. Irregular inspections, more and more frequent over time
#' plan <- inspection_times("decreasing", n = 20, n_traj = 5, tmax = 100)
#' x <- sim_vg(plan, theta = 0.5, sigma = 1.2, nu = 0.8)
#' plot_traj(x)
#'
#' # 5. Different inspection times for each trajectory: a list of data frames
#' x <- sim_vg(list(c(0, 1, 3, 6), c(0, 2, 4, 6, 8, 10)), theta = 0.5, sigma = 1.2, nu = 0.8)
#' x[[2]]
#' x[[2]]$X
#'
#' # 6. Small nu: the trajectories look like those of a Wiener process
#' x <- sim_vg(t, theta = 0.5, sigma = 1.2, nu = 0.01, n_traj = 10)
#' plot_traj(x, "Variance-gamma process with nu = 0.01")
#'
#' # 7. All the simulated data in a single data frame, with the increments
#' head(traj_df(x))
#' head(traj_df(x, increments = TRUE))
#'
#' # 8. Histogram of the increments, with the density of the increments in red.
#' #    Constant step h = 5: the increments are i.i.d.
#' #    with the VG density of Madan et al. (1998), written with besselK()
#' t8 <- inspection_times("regular", n = 20, tmax = 100)$time
#' x <- sim_vg(t8, theta = 0.5, sigma = 1.2, nu = 0.8, n_traj = 100)
#' dx <- traj_df(x, increments = TRUE)$dX
#' dx <- dx[!is.na(dx)]
#' dvg <- function(y, h = 5, theta = 0.5, sigma = 1.2, nu = 0.8) {
#'   r <- sqrt(theta^2 + 2 * sigma^2 / nu)
#'   z <- abs(y) * r / sigma^2
#'   2 / (nu^(h / nu) * sqrt(2 * pi) * sigma * gamma(h / nu)) * (abs(y) / r)^(h / nu - 0.5) *
#'     besselK(z, h / nu - 0.5, expon.scaled = TRUE) * exp(theta * y / sigma^2 - z)
#' }
#' ggplot2::ggplot(data.frame(dx), ggplot2::aes(dx)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
#'                           bins = 30, fill = "grey80", colour = "grey40") +
#'   ggplot2::stat_function(fun = dvg, colour = "red") +
#'   ggplot2::labs(x = "dX", y = "Density", title = "Increments of the variance-gamma process")
#'
#' # 9. Bridge sampling: one trajectory. The printed result gives the method
#' x <- sim_vg(t, theta = 0.5, sigma = 1.2, nu = 0.8, method = "Bridge")
#' x
#' plot_traj(x)
#'
#' # 10. Bridge sampling: ten trajectories with the same inspection times
#' x <- sim_vg(t, theta = 0.5, sigma = 1.2, nu = 0.8, n_traj = 10, method = "Bridge")
#' plot_traj(x)
#' head(x[, 1:4])
#'
#' # 11. Bridge sampling: irregular inspections, the same as above
#' x <- sim_vg(plan, theta = 0.5, sigma = 1.2, nu = 0.8, method = "Bridge")
#' plot_traj(x)
#'
#' # 12. Bridge sampling: all the simulated data in a single data frame, with the increments
#' head(traj_df(x, increments = TRUE))
#'
#' # 13. Bridge sampling: different inspection times for each trajectory
#' x <- sim_vg(list(c(0, 1, 3, 6), c(0, 2, 4, 6, 8, 10)), theta = 0.5, sigma = 1.2, nu = 0.8,
#'             method = "Bridge")
#' x[[2]]
#'
#' # 14. Bridge sampling: last value drawn as a difference of two gamma processes
#' y <- sim_vg(t, theta = 0.5, sigma = 1.2, nu = 0.8, increments = "difference", n_traj = 10,
#'             method = "Bridge")
#' plot_traj(y, "Variance-gamma process, bridge")
#'
#' # 15. Bridge sampling: histogram of the increments, with the same density as above
#' x <- sim_vg(t8, theta = 0.5, sigma = 1.2, nu = 0.8, n_traj = 100, method = "Bridge")
#' dx <- traj_df(x, increments = TRUE)$dX
#' dx <- dx[!is.na(dx)]
#' dvg <- function(y, h = 5, theta = 0.5, sigma = 1.2, nu = 0.8) {
#'   r <- sqrt(theta^2 + 2 * sigma^2 / nu)
#'   z <- abs(y) * r / sigma^2
#'   2 / (nu^(h / nu) * sqrt(2 * pi) * sigma * gamma(h / nu)) * (abs(y) / r)^(h / nu - 0.5) *
#'     besselK(z, h / nu - 0.5, expon.scaled = TRUE) * exp(theta * y / sigma^2 - z)
#' }
#' ggplot2::ggplot(data.frame(dx), ggplot2::aes(dx)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
#'                           bins = 30, fill = "grey80", colour = "grey40") +
#'   ggplot2::stat_function(fun = dvg, colour = "red") +
#'   ggplot2::labs(x = "dX", y = "Density", title = "Variance-gamma process, bridge")
#'
#' # 16. Time-scaled variance-gamma process X_t = Y_{A(t)}, Y with nu = 1:
#' #     concave A(t) = t^0.5 and convex A(t) = t^1.5
#' x <- sim_vg(t, theta = 0.5, sigma = 1.2, A = function(t) t^0.5, n_traj = 10)
#' x
#' plot_traj(x, "Time-scaled variance-gamma process, A(t) = t^0.5")
#' x <- sim_vg(t, theta = 0.5, sigma = 1.2, A = function(t) t^1.5, n_traj = 10)
#' plot_traj(x, "Time-scaled variance-gamma process, A(t) = t^1.5")
#'
#' # 17. With A(t) = c t, the time-scaled process is the VG process with
#' #     parameters c theta, sqrt(c) sigma and nu = 1 / c (here c = 2)
#' set.seed(2)
#' y1 <- sim_vg(t, theta = 0.5, sigma = 1.2, A = function(t) 2 * t)
#' set.seed(2)
#' y2 <- sim_vg(t, theta = 2 * 0.5, sigma = sqrt(2) * 1.2, nu = 1 / 2)
#' all.equal(unclass(y1)[, 2], unclass(y2)[, 2])
#'
#' # 18. Histogram of the increments between t8[11] = 50 and t8[12] = 55,
#' #     A(t) = t^1.5, with their density in red: the VG density with nu = 1
#' #     over the time h = A(t8[12]) - A(t8[11])
#' A <- function(t) t^1.5
#' x <- sim_vg(t8, theta = 0.5, sigma = 1.2, A = A, n_traj = 2000)
#' dx <- unclass(x)[12, -1] - unclass(x)[11, -1]
#' ggplot2::ggplot(data.frame(dx), ggplot2::aes(dx)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
#'                           bins = 40, fill = "grey80", colour = "grey40") +
#'   ggplot2::stat_function(fun = dvg, args = list(h = A(t8[12]) - A(t8[11]), nu = 1), colour = "red") +
#'   ggplot2::labs(x = "dX", y = "Density", title = "Increments of the time-scaled variance-gamma process")
#'
#' # 19. Bridge sampling: time-scaled process with A(t) = t^1.5
#' x <- sim_vg(t8, theta = 0.5, sigma = 1.2, A = A, method = "Bridge", n_traj = 5)
#' plot_traj(x)
#' @export
sim_vg <- function(t, theta, sigma, nu, A = NULL, increments = "subordination", method = "RWA", type = NULL,
                   n_traj = 1) {
  method <- check_sim_method(method, type, bridge = TRUE)
  if (missing(theta) || !is.numeric(theta) || length(theta) != 1 || !is.finite(theta)) stop("theta must be a real number")
  if (missing(sigma) || !is.numeric(sigma) || length(sigma) != 1 || !(sigma > 0)) stop("sigma must be a positive number")
  if (is.null(A)) {
    if (missing(nu)) stop("nu is missing: give nu (variance-gamma process) or A (time-scaled variance-gamma process)")
    if (!is.numeric(nu) || length(nu) != 1 || !(nu > 0)) stop("nu must be a positive number")
    clock <- function(t) diff(t)
    model <- "variance-gamma"
    parameters <- c(theta = theta, sigma = sigma, nu = nu)
  } else {
    if (!missing(nu)) stop("give nu or A, not both: with A, the gamma clock G has G_t - G_s ~ Gamma(A(t) - A(s), 1) (nu = 1)")
    nu <- 1
    clock <- function(t) time_change(A, t)
    model <- "time-scaled variance-gamma"
    parameters <- c(theta = theta, sigma = sigma)
  }
  if (!identical(increments, "subordination") && !identical(increments, "difference")) {
    stop("increments must be \"subordination\" or \"difference\"")
  }
  r <- sqrt(theta^2 + 2 * sigma^2 / nu) / 2
  rwa_path <- function(t) {
    dt <- clock(t)
    n <- length(dt)
    if (increments == "subordination") {
      dG <- stats::rgamma(n, shape = dt / nu, scale = nu)
      dX <- theta * dG + sigma * sqrt(dG) * stats::rnorm(n)
    } else {
      dX <- stats::rgamma(n, shape = dt / nu, scale = nu * (r + theta / 2)) -
        stats::rgamma(n, shape = dt / nu, scale = nu * (r - theta / 2))
    }
    cumul(dX)
  }
  one_path <- if (method == "RWA") rwa_path else bridge_one_path(rwa_path, function(t_A, x_A, t_B, x_B, s) {
    levyBridge::vg_bridge(t_A, x_A, t_B, x_B, s, theta = c(theta = theta, sigma = sigma, nu = nu))
  }, A)
  simulate_paths(t, n_traj, one_path, model, parameters, A, method)
}
