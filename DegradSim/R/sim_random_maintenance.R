#' Simulation of a degradation process with maintenance actions of random effect
#'
#' Simulates exactly, at given inspection times, one or several trajectories of
#' a system that degrades according to a Levy process and undergoes maintenance
#' actions at given times. Each maintenance keeps a **random fraction** of the
#' degradation level, drawn from a distribution on \eqn{[0, 1]}.
#'
#' @section Model:
#' \eqn{X} is the degradation of the system if it were never maintained, called
#' the underlying process. \eqn{Y} is the degradation of the maintained system,
#' with \eqn{Y_0 = X_0 = 0}. Maintenance actions are instantaneous and take
#' place at the times \eqn{0 < \tau_1 < \tau_2 < \dots < \tau_k}, regular or
#' not. The \eqn{j}-th maintenance multiplies the level by a random factor
#' \eqn{U_j}:
#' \deqn{Y_{\tau_j^+} = U_j \, Y_{\tau_j^-},}
#' where \eqn{Y_{\tau_j^-}} is the level just before the maintenance and
#' \eqn{Y_{\tau_j^+}} the level just after. The factors \eqn{U_1, \dots, U_k}
#' are independent, identically distributed and independent of \eqn{X}. Between
#' two maintenances, the system degrades again according to \eqn{X}:
#' \deqn{Y_t = Y_{\tau_j^+} + X_t - X_{\tau_j}, \qquad \tau_j < t < \tau_{j+1},}
#' with \eqn{Y_t = X_t} before the first maintenance.
#'
#' With a constant factor \eqn{U_j = 1 - \rho}, this is the ARDinf effect of
#' [sim_maintained()].
#'
#' @section Underlying process:
#' The argument `under` chooses the underlying process and `theta` gives its
#' parameters, a named vector. The table gives the distribution of the
#' increment of \eqn{X} over a duration \eqn{h}.
#'
#' | `under` | `theta` | Increment over a duration \eqn{h} | Function |
#' |:--------|:--------|:----------------------------------|:---------|
#' | `"wiener"` | `mu`, `sigma` | normal, mean \eqn{\mu h}, variance \eqn{\sigma^2 h} | [sim_wiener()] |
#' | `"gamma"` | `a`, `b` | gamma, shape \eqn{a h}, rate \eqn{b} | [sim_gamma()] |
#' | `"ig"` | `mu`, `eta` | inverse Gaussian, mean \eqn{\mu h}, shape \eqn{\eta h^2} | [sim_ig()] |
#' | `"vg"` | `theta`, `sigma`, `nu` | variance-gamma, mean \eqn{\theta h}, variance \eqn{(\sigma^2 + \nu \theta^2) h} | [sim_vg()] |
#' | `"meixner"` | `a`, `b`, `d`, `m` | Meixner\eqn{(a, b, d h, m h)} | [sim_meixner()] |
#'
#' With the gamma and inverse Gaussian processes, \eqn{Y} is never negative.
#' With the three others it can be, mostly when the variance is large compared
#' with the mean.
#'
#' @section Effect of the maintenance:
#' The distribution of the factors \eqn{U_j} cannot be chosen freely: **it must
#' take its values in \eqn{[0, 1]}**, because \eqn{U_j} is the fraction of the
#' level kept by the maintenance:
#' * \eqn{U_j = 0}: the maintenance brings the level back to 0;
#' * \eqn{0 < U_j < 1}: the maintenance removes the proportion \eqn{1 - U_j} of
#'   the level;
#' * \eqn{U_j = 1}: the maintenance has no effect.
#'
#' With \eqn{U_j > 1} the maintenance would increase a positive level, and with
#' \eqn{U_j < 0} it would make it negative. A normal, gamma or exponential
#' distribution is therefore not suitable as it is. The argument `effect`
#' chooses the distribution and `theta_U` gives its parameters.
#'
#' | `effect` | `theta_U` | Distribution of \eqn{U_j} |
#' |:---------|:----------|:--------------------------|
#' | `"beta"` | `a`, `b` | beta\eqn{(a, b)}, with \eqn{a, b > 0} |
#' | `"kumaraswamy"` | `a`, `b` | distribution function \eqn{1 - (1 - u^a)^b}, with \eqn{a, b > 0} |
#' | `"uniform"` | `min`, `max` | uniform on \eqn{[\min, \max]}, with \eqn{0 \le \min < \max \le 1} |
#' | `"triangular"` | `min`, `mode`, `max` | triangular on \eqn{[\min, \max]}, most likely value `mode` |
#' | `"truncated_normal"` | `mu`, `sigma` | normal\eqn{(\mu, \sigma^2)} restricted to \eqn{[0, 1]}, with \eqn{0 \le \mu \le 1} |
#' | `"logit_normal"` | `mu`, `sigma` | \eqn{\ln(U_j / (1 - U_j))} is normal\eqn{(\mu, \sigma^2)} |
#'
#' For the triangular distribution, `min`, `mode` and `max` are in increasing
#' order between 0 and 1, with `min` smaller than `max`.
#' For the truncated normal distribution, \eqn{\mu} is the most likely value,
#' which is not exactly the mean.
#'
#' @section Unit distributions:
#' A distribution on \eqn{[0, 1]} can also be built from a positive random
#' variable \eqn{V}. The argument `effect` then chooses the transformation,
#' `law_X` the distribution of the positive variable and `theta_U` its
#' parameters. In the names of the transformations, `X` stands for this positive
#' variable \eqn{V}, not for the underlying process.
#'
#' | `effect` | \eqn{U_j} | \eqn{V} close to 0 | \eqn{V} large |
#' |:---------|:----------|:-------------------|:--------------|
#' | `"1/(1+X)"` | \eqn{1 / (1 + V)} | no effect | very efficient maintenance |
#' | `"exp(-X)"` | \eqn{e^{-V}} | no effect | very efficient maintenance |
#' | `"X/(1+X)"` | \eqn{V / (1 + V)} | very efficient maintenance | almost no effect |
#'
#' The distribution of \eqn{V} cannot be chosen freely either: **\eqn{V} must be
#' positive**, otherwise \eqn{U_j} would leave \eqn{[0, 1]}. For instance, with
#' \eqn{V = -0.5} the three transformations give 2, 1.65 and -1. The normal,
#' Student and Cauchy distributions are therefore not suitable. The available
#' distributions are:
#'
#' | `law_X` | `theta_U` | Distribution of \eqn{V} | Example |
#' |:--------|:----------|:------------------------|:--------|
#' | `"gamma"` | `a`, `b` | gamma, shape \eqn{a}, rate \eqn{b}; exponential if \eqn{a = 1} | `c(a = 2, b = 2)` |
#' | `"weibull"` | `shape`, `scale` | Weibull | `c(shape = 2, scale = 1)` |
#' | `"lognormal"` | `mu`, `sigma` | \eqn{\ln V} is normal\eqn{(\mu, \sigma^2)} | `c(mu = 0, sigma = 0.7)` |
#' | `"ig"` | `mu`, `eta` | inverse Gaussian, mean \eqn{\mu}, shape \eqn{\eta} | `c(mu = 1, eta = 2)` |
#'
#' All these parameters are positive, except `mu` of the lognormal distribution,
#' which is any real number. If \eqn{f} is the density of \eqn{V}, the density of
#' \eqn{U_j} at \eqn{u \in (0, 1)} is
#' \deqn{\frac{1}{u^2} f\left(\frac{1}{u} - 1\right), \qquad
#' \frac{1}{u} f(-\ln u), \qquad
#' \frac{1}{(1 - u)^2} f\left(\frac{u}{1 - u}\right)}
#' for `"1/(1+X)"`, `"exp(-X)"` and `"X/(1+X)"`.
#'
#' @section Observation schemes:
#' The argument `scheme` chooses the observed levels among seven schemes:
#'
#' | `scheme` | Just before | Just after | Between maintenances | Final level |
#' |:--------:|:-----------:|:----------:|:--------------------:|:-----------:|
#' | `"a"` | yes | yes | no | yes |
#' | `"b"` | yes | yes | yes | yes |
#' | `"c"` | no | no | yes | no |
#' | `"d"` | yes | no | no | no |
#' | `"e"` | no | yes | no | no |
#' | `"f"` | yes | no | yes | yes |
#' | `"g"` | no | yes | yes | no |
#'
#' The final level is the level at the last inspection time. The level
#' \eqn{Y_0 = 0} is known in all the schemes. [observe_scheme()] gives the
#' observations of the same simulated trajectories in another scheme.
#'
#' @section Exact simulation:
#' The underlying process is simulated by its `sim_` function at the inspection
#' times and at the maintenance times together, then the factors \eqn{U_j} are
#' drawn and the levels of \eqn{Y} are computed with the formulas of the section
#' Model. The values of \eqn{Y} at the observed times have therefore exactly the
#' distribution of the model. The increments of \eqn{Y} are computed from the
#' increments drawn for \eqn{X}, so that a very small increment is not rounded
#' to 0; they are given by `traj_df(y, increments = TRUE)`. With
#' `method = "Bridge"`, they are differences of levels.
#'
#' @param t Inspection times, in one of the three forms accepted by the `sim_`
#'   functions (see [DegradSim-package]): a vector of times starting at 0, a
#'   list of such vectors (one per trajectory) or the result of
#'   [inspection_times()]. The last time of a trajectory is the end of its
#'   observation.
#' @param tau Maintenance times, strictly increasing, positive and smaller than
#'   the last inspection time of each trajectory. They are the same for all the
#'   trajectories. A maintenance time can also be an inspection time.
#' @param under Underlying process: `"wiener"` (default), `"gamma"`, `"ig"`,
#'   `"vg"` or `"meixner"`, see the section Underlying process.
#' @param theta Parameters of the underlying process, a named vector, for
#'   instance `c(mu = 1, sigma = 1.5)`.
#' @param effect Distribution of the factors \eqn{U_j}, with values in
#'   \eqn{[0, 1]}: `"beta"` (default), `"uniform"`, `"triangular"`,
#'   `"kumaraswamy"`, `"truncated_normal"`, `"logit_normal"` (see the section
#'   Effect of the maintenance), `"1/(1+X)"`, `"exp(-X)"` or `"X/(1+X)"` (see
#'   the section Unit distributions).
#' @param theta_U Parameters of this distribution, a named vector, for instance
#'   `c(a = 2, b = 3)`.
#' @param law_X Only when `effect` is a unit distribution: the distribution of
#'   the positive variable, `"gamma"`, `"weibull"`, `"lognormal"` or `"ig"`.
#'   Do not give it otherwise.
#' @param scheme Observation scheme, `"a"`, `"b"` (default, all the levels),
#'   `"c"`, `"d"`, `"e"`, `"f"` or `"g"`, see the section Observation schemes.
#' @param method Simulation method of the underlying process, `"RWA"` (default)
#'   or `"Bridge"`, see [DegradSim-package].
#' @param n_traj Number of trajectories when `t` is a vector of times. The
#'   trajectories are independent.
#'
#' @return An object of class `DegradSim`: a list with one data frame per
#'   trajectory, with the columns
#'   * `t`: observation time;
#'   * `X`: level \eqn{Y_t} of the maintained system;
#'   * `position`: `"before"` just before a maintenance, `"after"` just after a
#'     maintenance, `"final"` at the last inspection time, `"inspection"` for the
#'     other inspections and at time 0.
#'
#'   The attributes `model`, `parameters` and `method` are those of the
#'   underlying process. The attribute `maintenance` is a list with `effect`,
#'   `theta_U`, `law_X`, `tau`, `scheme` and `U`, the list of the factors drawn
#'   for each trajectory. The attribute `underlying` gives, for each trajectory,
#'   the data frame (`t`, `X`) of the underlying process at the inspection and
#'   maintenance times. The attribute `dx` (method `"RWA"`) gives the increments
#'   of \eqn{Y} between two consecutive observations.
#'
#' @seealso [observe_scheme()], [plot_traj()], [traj_df()],
#'   [inspection_times()], and [sim_maintained()] for a maintenance of constant
#'   efficiency.
#'
#' @examples
#' t <- seq(0, 24, by = 1.5)
#' tau <- c(6, 12, 18)
#'
#' # 1. Wiener process and beta distribution, all the levels observed
#' set.seed(1)
#' y <- sim_random_maintenance(t, tau, under = "wiener", theta = c(mu = 1, sigma = 1.5),
#'                             effect = "beta", theta_U = c(a = 2, b = 3))
#' y
#' y[[1]]
#' plot_traj(y)
#' plot_traj(y, underlying = TRUE)
#'
#' # 2. Factors drawn, equal to the ratios of the levels just after and just before
#' attr(y, "maintenance")$U[[1]]
#' d <- y[[1]]
#' d$X[d$position == "after"] / d$X[d$position == "before"]
#'
#' # 3. The seven observation schemes, on the same trajectory
#' for (s in c("a", "b", "c", "d", "e", "f", "g")) {
#'   print(plot_traj(observe_scheme(y, s), paste("Observation scheme", s)))
#' }
#'
#' # 4. The other underlying processes
#' y <- sim_random_maintenance(t, tau, under = "gamma", theta = c(a = 1, b = 1),
#'                             effect = "beta", theta_U = c(a = 2, b = 3))
#' plot_traj(y)
#' y <- sim_random_maintenance(t, tau, under = "ig", theta = c(mu = 1, eta = 3),
#'                             effect = "beta", theta_U = c(a = 2, b = 3))
#' plot_traj(y)
#' y <- sim_random_maintenance(t, tau, under = "vg", theta = c(theta = 1, sigma = 0.5, nu = 2),
#'                             effect = "beta", theta_U = c(a = 2, b = 3))
#' plot_traj(y)
#' y <- sim_random_maintenance(t, tau, under = "meixner",
#'                             theta = c(a = 1, b = 0.3, d = 1.5, m = 0.8),
#'                             effect = "beta", theta_U = c(a = 2, b = 3))
#' plot_traj(y)
#'
#' # 5. The other distributions on [0, 1]
#' effects <- list(kumaraswamy = c(a = 2, b = 5), uniform = c(min = 0.2, max = 0.6),
#'                 triangular = c(min = 0.1, mode = 0.3, max = 0.6),
#'                 truncated_normal = c(mu = 0.4, sigma = 0.2),
#'                 logit_normal = c(mu = -0.5, sigma = 1))
#' for (e in names(effects)) {
#'   y <- sim_random_maintenance(t, tau, under = "gamma", theta = c(a = 1, b = 1),
#'                               effect = e, theta_U = effects[[e]])
#'   print(plot_traj(y))
#' }
#'
#' # 6. Unit distributions: law_X gives the distribution of the positive variable
#' y <- sim_random_maintenance(t, tau, under = "gamma", theta = c(a = 1, b = 1),
#'                             effect = "exp(-X)", law_X = "gamma", theta_U = c(a = 2, b = 2))
#' plot_traj(y)
#' y <- sim_random_maintenance(t, tau, under = "gamma", theta = c(a = 1, b = 1),
#'                             effect = "1/(1+X)", law_X = "weibull",
#'                             theta_U = c(shape = 2, scale = 1))
#' plot_traj(y)
#' y <- sim_random_maintenance(t, tau, under = "gamma", theta = c(a = 1, b = 1),
#'                             effect = "X/(1+X)", law_X = "lognormal",
#'                             theta_U = c(mu = 0, sigma = 0.7))
#' plot_traj(y)
#' y <- sim_random_maintenance(t, tau, under = "gamma", theta = c(a = 1, b = 1),
#'                             effect = "exp(-X)", law_X = "ig", theta_U = c(mu = 1, eta = 2))
#' plot_traj(y)
#'
#' # 7. Efficient maintenances (small factors), then maintenances of little effect
#' y <- sim_random_maintenance(t, tau, under = "gamma", theta = c(a = 1, b = 1),
#'                             effect = "beta", theta_U = c(a = 2, b = 20))
#' plot_traj(y)
#' y <- sim_random_maintenance(t, tau, under = "gamma", theta = c(a = 1, b = 1),
#'                             effect = "beta", theta_U = c(a = 20, b = 2))
#' plot_traj(y)
#'
#' # 8. Several trajectories, then different inspection times for each one
#' y <- sim_random_maintenance(t, tau, under = "gamma", theta = c(a = 1, b = 1),
#'                             effect = "beta", theta_U = c(a = 2, b = 3), n_traj = 5)
#' plot_traj(y)
#' plan <- inspection_times("inc-dec", n = 20, n_traj = 3, tmax = 24)
#' y <- sim_random_maintenance(plan, tau, under = "wiener", theta = c(mu = 1, sigma = 0.5),
#'                             effect = "beta", theta_U = c(a = 2, b = 3), scheme = "f")
#' plot_traj(y)
#'
#' # 9. Underlying process simulated with the Bridge method
#' y <- sim_random_maintenance(t, tau, under = "gamma", theta = c(a = 1, b = 1),
#'                             effect = "beta", theta_U = c(a = 2, b = 3), method = "Bridge")
#' y
#'
#' # 10. Data frame of the observations, with the increments; dt = 0 at the jumps
#' head(traj_df(y, increments = TRUE), 8)
#'
#' # 11. Histogram of the factors and exact density
#' y <- sim_random_maintenance(t, tau, under = "gamma", theta = c(a = 1, b = 1),
#'                             effect = "exp(-X)", law_X = "gamma", theta_U = c(a = 2, b = 2),
#'                             n_traj = 1000)
#' U <- unlist(attr(y, "maintenance")$U)
#' ggplot2::ggplot(data.frame(U), ggplot2::aes(U)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = 40,
#'                           boundary = 0, fill = "grey80", colour = "grey50") +
#'   ggplot2::stat_function(fun = function(u) dgamma(-log(u), 2, 2) / u, colour = "red") +
#'   ggplot2::labs(x = "U", y = "Density")
#'
#' # 12. Histogram of the increments between two maintenances and exact density
#' d <- traj_df(y, increments = TRUE)
#' d <- d[!is.na(d$dt) & d$dt > 0, ]
#' ggplot2::ggplot(d, ggplot2::aes(dX)) +
#'   ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = 50,
#'                           boundary = 0, fill = "grey80", colour = "grey50") +
#'   ggplot2::stat_function(fun = function(x) dgamma(x, 1.5, 1), colour = "red") +
#'   ggplot2::labs(x = "dY", y = "Density")
#' @export
sim_random_maintenance <- function(t, tau, under = "wiener", theta, effect = "beta", theta_U, law_X = NULL,
                                   scheme = "b", method = "RWA", n_traj = 1) {
  processes <- list(wiener = c("mu", "sigma"), gamma = c("a", "b"), ig = c("mu", "eta"),
                    vg = c("theta", "sigma", "nu"), meixner = c("a", "b", "d", "m"))
  under <- match.arg(under, names(processes))
  check_parameters(theta, processes[[under]], "theta", paste0("under = \"", under, "\""))
  check_scheme(scheme)
  if (!is.numeric(tau) || length(tau) < 1 || any(!is.finite(tau)) || any(tau <= 0) || any(diff(tau) <= 0)) {
    stop("tau must be positive and strictly increasing maintenance times")
  }
  plans <- as_plans(t, n_traj)
  for (tt in plans) {
    if (max(tau) >= max(tt)) stop("the maintenance times must be smaller than the last inspection time of each trajectory")
  }

  # l'arrondi reconnaît une inspection qui tombe sur une maintenance
  tau <- round(tau, 10)
  grids <- lapply(plans, function(tt) sort(unique(c(round(tt, 10), tau))))
  sim <- switch(under, wiener = sim_wiener, gamma = sim_gamma, ig = sim_ig, vg = sim_vg, meixner = sim_meixner)
  x <- do.call(sim, c(list(t = grids, method = method), as.list(theta)))
  underlying <- lapply(as_path_list(x), function(p) data.frame(t = p$t, X = p$X))
  attr(underlying, "dx") <- attr(x, "dx")
  U <- lapply(plans, function(tt) draw_effect(length(tau), effect, theta_U, law_X))

  paths <- structure(list(), class = "DegradSim")
  for (a in c("model", "parameters", "method")) attr(paths, a) <- attr(x, a)
  attr(paths, "maintenance") <- list(effect = effect, theta_U = theta_U, law_X = law_X, tau = tau, U = U)
  attr(paths, "underlying") <- underlying
  observe_scheme(paths, scheme)
}

#' Observations of a maintained system in another scheme
#'
#' Gives the observations of trajectories simulated by
#' [sim_random_maintenance()] in another observation scheme. The trajectories
#' are the same: only the observed levels change.
#'
#' @param x Result of [sim_random_maintenance()].
#' @param scheme Observation scheme, `"a"`, `"b"`, `"c"`, `"d"`, `"e"`, `"f"`
#'   or `"g"`, see the section Observation schemes of
#'   [sim_random_maintenance()].
#'
#' @return An object of the same form as the result of
#'   [sim_random_maintenance()], with the levels observed in the scheme. No
#'   information is lost: the scheme can be changed again, whatever the scheme
#'   of `x`.
#'
#' @seealso [sim_random_maintenance()], [plot_traj()], [traj_df()]
#'
#' @examples
#' set.seed(1)
#' y <- sim_random_maintenance(seq(0, 24, by = 1.5), tau = c(6, 12, 18),
#'                             under = "wiener", theta = c(mu = 1, sigma = 1.5),
#'                             effect = "beta", theta_U = c(a = 2, b = 3))
#'
#' # Levels just before and just after each maintenance, and final level
#' a <- observe_scheme(y, "a")
#' a[[1]]
#' plot_traj(a)
#'
#' # Levels between the maintenances only
#' observe_scheme(y, "c")[[1]]
#'
#' # From one scheme to another: the same result as observe_scheme(y, "f")
#' f <- observe_scheme(a, "f")
#' identical(f, observe_scheme(y, "f"))
#' traj_df(f, increments = TRUE)
#' @export
observe_scheme <- function(x, scheme) {
  m <- attr(x, "maintenance")
  if (is.null(m$U)) stop("x must be a result of sim_random_maintenance()")
  check_scheme(scheme)
  kept <- switch(scheme, a = c("before", "after", "final"), b = c("before", "after", "inspection", "final"),
                 c = "inspection", d = "before", e = "after", f = c("before", "inspection", "final"),
                 g = c("after", "inspection"))
  underlying <- attr(x, "underlying")
  dx <- attr(underlying, "dx")
  y <- list()
  dy <- list()
  for (k in seq_along(underlying)) {
    d <- random_levels(underlying[[k]], m$tau, m$U[[k]])
    d <- d[d$t == 0 | d$position %in% kept, ]
    rownames(d) <- NULL
    y[[k]] <- d
    if (!is.null(dx)) dy[[k]] <- random_dx(d, underlying[[k]], dx[[k]], m$tau, m$U[[k]])
  }
  m$scheme <- scheme
  attributes(y) <- attributes(x)[c("class", "model", "parameters", "method")]
  attr(y, "maintenance") <- m
  attr(y, "underlying") <- underlying
  if (!is.null(dx)) attr(y, "dx") <- dy
  y
}

check_scheme <- function(scheme) {
  if (!is.character(scheme) || length(scheme) != 1 || !scheme %in% c("a", "b", "c", "d", "e", "f", "g")) {
    stop("scheme must be \"a\", \"b\", \"c\", \"d\", \"e\", \"f\" or \"g\"", call. = FALSE)
  }
}

check_parameters <- function(p, expected, name, choice) {
  if (!is.numeric(p) || any(!is.finite(p)) || length(p) != length(expected) || !setequal(names(p), expected)) {
    stop(name, " must be a numeric vector with the names ", paste(expected, collapse = ", "), " for ", choice, call. = FALSE)
  }
}

# Niveaux juste avant et juste après chaque maintenance
maintenance_levels <- function(X_tau, U) {
  k <- length(U)
  before <- numeric(k)
  after <- numeric(k)
  for (j in 1:k) {
    before[j] <- if (j == 1) X_tau[1] else after[j - 1] + X_tau[j] - X_tau[j - 1]
    after[j] <- U[j] * before[j]
  }
  list(before = before, after = after)
}

# Tous les niveaux du système maintenu, avec deux lignes (avant, après) à chaque maintenance
random_levels <- function(x, tau, U) {
  X_tau <- x$X[match(tau, x$t)]
  l <- maintenance_levels(X_tau, U)
  j <- findInterval(x$t, tau, left.open = TRUE) + 1
  position <- rep("inspection", nrow(x))
  position[x$t %in% tau] <- "before"
  position[nrow(x)] <- "final"
  d <- rbind(data.frame(t = x$t, X = c(0, l$after)[j] + (x$X - c(0, X_tau)[j]), position),
             data.frame(t = tau, X = l$after, position = "after"))
  d[order(d$t, d$position == "after"), ]
}

# Accroissements de Y entre deux observations : somme des accroissements tirés pour X et des sauts
random_dx <- function(d, x, dx, tau, U) {
  l <- maintenance_levels(x$X[match(tau, x$t)], U)
  jump <- l$after - l$before
  i <- match(d$t, x$t)
  j <- findInterval(d$t, tau, left.open = TRUE) + (d$position == "after")
  dy <- numeric(nrow(d) - 1)
  for (r in seq_along(dy)) {
    if (i[r + 1] > i[r]) dy[r] <- sum(dx[i[r]:(i[r + 1] - 1)])
    if (j[r + 1] > j[r]) dy[r] <- dy[r] + sum(jump[(j[r] + 1):j[r + 1]])
  }
  dy
}

unit_effects <- c("1/(1+X)", "exp(-X)", "X/(1+X)")

# k facteurs de maintenance, à valeurs dans [0, 1]
draw_effect <- function(k, effect, theta_U, law_X = NULL) {
  laws <- list(beta = c("a", "b"), kumaraswamy = c("a", "b"), uniform = c("min", "max"),
               triangular = c("min", "mode", "max"), truncated_normal = c("mu", "sigma"),
               logit_normal = c("mu", "sigma"))
  if (!is.character(effect) || length(effect) != 1 || !effect %in% c(names(laws), unit_effects)) {
    stop("effect must be one of: ", paste(c(names(laws), unit_effects), collapse = ", "), call. = FALSE)
  }
  if (effect %in% unit_effects) {
    v <- draw_positive(k, law_X, theta_U)
    return(switch(effect, "1/(1+X)" = 1 / (1 + v), "exp(-X)" = exp(-v), "X/(1+X)" = v / (1 + v)))
  }
  if (!is.null(law_X)) stop("law_X is used only when effect is ", paste(unit_effects, collapse = ", "), call. = FALSE)
  check_parameters(theta_U, laws[[effect]], "theta_U", paste0("effect = \"", effect, "\""))
  p <- as.list(theta_U)

  if (effect %in% c("beta", "kumaraswamy")) {
    if (p$a <= 0 || p$b <= 0) stop("a and b must be positive", call. = FALSE)
    if (effect == "beta") return(stats::rbeta(k, p$a, p$b))
    return((1 - stats::runif(k)^(1 / p$b))^(1 / p$a))
  }

  if (effect == "uniform") {
    if (p$min < 0 || p$max > 1 || p$min >= p$max) stop("0 <= min < max <= 1 is needed", call. = FALSE)
    return(stats::runif(k, p$min, p$max))
  }

  if (effect == "triangular") {
    if (p$min < 0 || p$max > 1 || p$min >= p$max || p$mode < p$min || p$mode > p$max) {
      stop("0 <= min <= mode <= max <= 1 is needed, with min < max", call. = FALSE)
    }
    v <- stats::runif(k)
    left <- v < (p$mode - p$min) / (p$max - p$min)
    return(ifelse(left, p$min + sqrt(v * (p$max - p$min) * (p$mode - p$min)),
                  p$max - sqrt((1 - v) * (p$max - p$min) * (p$max - p$mode))))
  }

  if (p$sigma <= 0) stop("sigma must be positive", call. = FALSE)
  if (effect == "logit_normal") return(stats::plogis(stats::rnorm(k, p$mu, p$sigma)))
  if (p$mu < 0 || p$mu > 1) stop("mu must be between 0 and 1", call. = FALSE)
  limits <- stats::pnorm(c(0, 1), p$mu, p$sigma)
  stats::qnorm(stats::runif(k, limits[1], limits[2]), p$mu, p$sigma)
}

# k valeurs de la variable positive d'une unit distribution
draw_positive <- function(k, law_X, theta_U) {
  laws <- list(gamma = c("a", "b"), weibull = c("shape", "scale"), lognormal = c("mu", "sigma"), ig = c("mu", "eta"))
  if (!is.character(law_X) || length(law_X) != 1 || !law_X %in% names(laws)) {
    stop("for a unit distribution, law_X must be one of the positive distributions: ",
         paste(names(laws), collapse = ", "), call. = FALSE)
  }
  check_parameters(theta_U, laws[[law_X]], "theta_U", paste0("law_X = \"", law_X, "\""))
  positive <- setdiff(laws[[law_X]], if (law_X == "lognormal") "mu")
  if (any(theta_U[positive] <= 0)) stop(paste(positive, collapse = " and "), " must be positive", call. = FALSE)
  p <- as.list(theta_U)
  switch(law_X,
         gamma = stats::rgamma(k, shape = p$a, rate = p$b),
         weibull = stats::rweibull(k, shape = p$shape, scale = p$scale),
         lognormal = stats::rlnorm(k, p$mu, p$sigma),
         ig = rig(k, p$mu, p$eta))
}

# Loi de l'effet en une ligne, pour l'affichage et le titre des figures
effect_label <- function(m) {
  p <- paste(names(m$theta_U), signif(m$theta_U, 4), sep = " = ", collapse = ", ")
  if (is.null(m$law_X)) paste0(m$effect, "(", p, ")") else paste0(m$effect, " with X ", m$law_X, "(", p, ")")
}
