#' Maximum likelihood estimation for the Meixner process
#'
#' Computes the maximum likelihood estimator of the four parameters
#' \eqn{(a, b, d, m)} of the Meixner process from one or several trajectories
#' observed at regular or irregular inspection times. The likelihood is
#' maximized numerically from several starting points.
#'
#' @section Source and notation:
#' The distribution written here \eqn{Meixner(a, b, d, m)} is the
#' \eqn{MXN(m, a, b, d)} of Grigoletto and Provasi (2008, section 2): \eqn{m} is a
#' location parameter, \eqn{a > 0} a scale parameter, and
#' \eqn{b \in (-\pi, \pi)} and \eqn{d > 0} are shape parameters. Schoutens (2002),
#' whose Meixner process is used here, has the same notation. Grigoletto and
#' Provasi (2008) treat an i.i.d. sample; the extension to increments over unequal
#' durations is a choice of this implementation.
#'
#' @section Model and data:
#' The density of \eqn{Meixner(a, b, d, m)} is (Grigoletto and Provasi, 2008, section 2)
#' \deqn{f(x) = \frac{(2 \cos(b/2))^{2 d}}{2 a \pi\, \Gamma(2 d)}
#'   \exp\Big(\frac{b (x - m)}{a}\Big) \Big|\Gamma\Big(d + i\, \frac{x - m}{a}\Big)\Big|^2,
#'   \qquad x \in (-\infty, \infty),}
#' where \eqn{i} is the imaginary unit. Its characteristic function is
#' \eqn{e^{i m u} \big(\cos(b/2) / \cosh((a u - i b)/2)\big)^{2 d}}
#' (Schoutens, 2002, section 2), so that the distribution is infinitely
#' divisible. Its mean and variance are \eqn{m + a d \tan(b/2)} and
#' \eqn{a^2 d / (1 + \cos b)} (Grigoletto and Provasi, 2008, equation (1)).
#'
#' The Meixner process \eqn{X} is the Levy process associated with this
#' distribution: \eqn{X_0 = 0}, its increments are independent and
#' stationary, and \eqn{X_s \sim Meixner(a, b, d s, m s)} (Schoutens, 2002,
#' section 2, where the increment over \eqn{[s, s + t]} has the characteristic
#' function of \eqn{Meixner(a, b, d, m)} raised to the power \eqn{t}): an
#' increment over a duration
#' \eqn{\Delta t} has the density \eqn{f_{\Delta t}} obtained by replacing
#' \eqn{d} by \eqn{d \Delta t} and \eqn{m} by \eqn{m \Delta t} in \eqn{f}. The
#' mean and the variance of the process per unit of time are
#' \eqn{\kappa_1 = m + a d \tan(b/2)} and \eqn{\kappa_2 = a^2 d / (1 + \cos b)}.
#'
#' The data are the \eqn{n} increments \eqn{(\Delta t_j, \Delta x_j)},
#' \eqn{j = 1, \dots, n}, pooled over the trajectories, with
#' \eqn{T = \sum_{j=1}^{n} \Delta t_j} and \eqn{S = \sum_{j=1}^{n} \Delta x_j}
#' (see the section Notation of [levyfit-package]). To shorten the formulas, let
#' \deqn{s_j = d \Delta t_j, \qquad y_j = \frac{\Delta x_j - m \Delta t_j}{a}, \qquad j = 1, \dots, n;}
#' \eqn{y_j} is the standardized value \eqn{z_j = (x_j - m)/a} of Grigoletto and Provasi (2008)
#' (section 4.2) for an increment over \eqn{\Delta t_j}.
#'
#' @section Likelihood and score:
#' The increments being independent, the log-likelihood is
#' \deqn{\ell(a, b, d, m) = \sum_{j=1}^{n} \Big[2 s_j \ln(2 \cos(b/2)) - \ln(2 a \pi) - \ln \Gamma(2 s_j)
#'   + b y_j + \ln |\Gamma(s_j + i y_j)|^2\Big].}
#' With equal durations \eqn{\Delta t_j = 1}, it is \eqn{n} times the average
#' log-likelihood \eqn{\ell_n(\theta)} of Grigoletto and Provasi (2008, equation (6)); with unequal
#' durations, it is its extension to the process.
#'
#' The first derivatives (the score) are explicit (Grigoletto and Provasi, 2008,
#' appendix A, for an i.i.d. sample). With \eqn{\psi} the digamma function and
#' \eqn{\psi_j = \psi(s_j + i y_j)}, the score is
#' \deqn{\frac{\partial \ell}{\partial a} = \frac{1}{a} \sum_{j=1}^{n} \big(-1 - b y_j + 2 y_j\, \mathrm{Im}\,\psi_j\big),}
#' \deqn{\frac{\partial \ell}{\partial b} = \sum_{j=1}^{n} y_j - \tan(b/2) \sum_{j=1}^{n} s_j,}
#' \deqn{\frac{\partial \ell}{\partial d} = \sum_{j=1}^{n} \Delta t_j \big(2 \ln(2 \cos(b/2)) - 2 \psi(2 s_j) + 2\, \mathrm{Re}\,\psi_j\big),}
#' \deqn{\frac{\partial \ell}{\partial m} = \frac{1}{a} \sum_{j=1}^{n} \Delta t_j \big(2\, \mathrm{Im}\,\psi_j - b\big).}
#'
#' @section Profile in b:
#' For fixed \eqn{(a, d, m)}, \eqn{\partial \ell / \partial b = 0} has the
#' unique solution
#' \deqn{\hat b(a, d, m) = 2 \arctan \frac{S - m T}{a d T},}
#' which is the lemma of Grigoletto and Provasi (2008, section 4.2),
#' \eqn{\hat b = 2 \tan^{-1}(\bar z / \hat d)}, written for increments over
#' unequal durations. It is a maximum, since
#' \eqn{\partial^2 \ell / \partial b^2 = -\sum_{j=1}^{n} s_j / (1 + \cos b) < 0}
#' (Grigoletto and Provasi, 2008, appendix A). It makes the expected total
#' increment \eqn{\kappa_1 T} equal to \eqn{S}. The maximization is therefore
#' done in dimension 3, on the profile log-likelihood
#' \eqn{\ell_p(a, d, m) = \ell(a, \hat b(a, d, m), d, m)}, as suggested by
#' Grigoletto and Provasi (2008, section 4.2).
#'
#' @section Method of moments:
#' With unequal durations (extension of Grigoletto and Provasi, 2008, section 4.1), the mean and the
#' higher cumulants of the process per unit of time are estimated by
#' \eqn{k_1 = S / T} and, with the residuals
#' \eqn{e_j = \Delta x_j - k_1 \Delta t_j},
#' \deqn{k_2 = \frac{1}{T} \sum_{j=1}^{n} e_j^2, \qquad
#'   k_3 = \frac{1}{T} \sum_{j=1}^{n} e_j^3, \qquad
#'   k_4 = \frac{1}{T} \Big(\sum_{j=1}^{n} e_j^4 - 3 k_2^2 \sum_{j=1}^{n} \Delta t_j^2\Big).}
#' Let \eqn{\gamma_1 = k_3 / k_2^{3/2}} and \eqn{\gamma_2 = k_4 / k_2^2} be
#' the skewness and the excess kurtosis of \eqn{X_1}. Since the skewness of
#' \eqn{Meixner(a, b, d, m)} is \eqn{\sin b / \sqrt{d (1 + \cos b)}} and its
#' kurtosis \eqn{3 + (2 - \cos b) / d} (Grigoletto and Provasi, 2008, equation (1)), that is
#' \eqn{\gamma_1^2 = (1 - \cos b) / d} and \eqn{\gamma_2 = (2 - \cos b) / d},
#' the moment estimates are (Grigoletto and Provasi, 2008, section 4.1, with the excess kurtosis)
#' \deqn{d = \frac{1}{\gamma_2 - \gamma_1^2}, \quad
#'   b = \mathrm{sign}(\gamma_1) \arccos(2 - d \gamma_2), \quad
#'   a = \sqrt{k_2 (1 + \cos b) / d}, \quad m = k_1 - a d \tan(b/2).}
#' They exist if and only if \eqn{d > 0} and \eqn{-1 < 2 - d \gamma_2 \le 1},
#' so that \eqn{b \in (-\pi, \pi)}. Since
#' \eqn{2 - d \gamma_2 = (\gamma_2 - 2 \gamma_1^2) / (\gamma_2 - \gamma_1^2)},
#' this is \eqn{\gamma_2 > \frac{3}{2} \gamma_1^2}. When \eqn{b} ranges over
#' \eqn{(-\pi, \pi)}, the ratio
#' \eqn{\gamma_2 / \gamma_1^2 = (2 - \cos b) / (1 - \cos b)} takes all the
#' values larger than \eqn{3/2}: the condition says that the sample skewness
#' and kurtosis are those of a Meixner distribution. Grigoletto and Provasi
#' (2008, section 4.1) write that the estimates do not exist when the
#' kurtosis \eqn{\gamma_2 + 3} is smaller than \eqn{2 \gamma_1^2 + 3}, that
#' is \eqn{\gamma_2 < 2 \gamma_1^2}. The bound \eqn{2} instead of \eqn{3/2} corresponds to \eqn{|b| = \pi/2}: it
#' excludes the Meixner distributions with \eqn{\pi/2 < |b| < \pi}, for which
#' the estimates exist. With
#' equal durations \eqn{\Delta t}, they are the estimates of Grigoletto and Provasi (2008, section 4.1)
#' computed on the increments, with the variance divided by \eqn{n}, and with
#' \eqn{d} and \eqn{m} divided by \eqn{\Delta t}.
#'
#' @section Algorithm:
#' The likelihood is not bounded: for \eqn{b \to \pi}, \eqn{a \to 0}, with \eqn{m}
#' on the smallest ratio \eqn{\Delta x_j / \Delta t_j} and
#' \eqn{2 d \Delta t_j < 1} for that increment, \eqn{\ell \to +\infty} (proof in
#' the document of demonstrations). The global maximum therefore does not exist,
#' and the estimate returned is the best local maximum found inside the parameter
#' space.
#'
#' At least four increments are required (error otherwise). When all the ratios
#' \eqn{\Delta x_j / \Delta t_j} are equal, the optimization fails and the
#' function returns `NA` with a warning.
#'
#' Grigoletto and Provasi (2008, section 4.2) propose to maximize the
#' likelihood by a Newton-type algorithm with the first and second
#' derivatives, and note that the moment estimates can be used as starting
#' points. These estimates do not always exist (see Method of
#' moments). Over a long time, the Meixner process is close to a Brownian
#' motion (Kawai and Masuda, 2011, section 1): with long durations
#' \eqn{\Delta t_j}, the increments are close to normal, their skewness and
#' excess kurtosis are close to 0, and the condition of existence may fail.
#' This implementation therefore uses several starting points, and the
#' first derivatives only. The additional starting points, the bounds and the
#' thresholds below are choices of this implementation, without a source.
#' 1. To build the additional starting points of step 2, estimate the mean
#'    \eqn{\kappa_1} and the variance \eqn{\kappa_2} of the process per unit of
#'    time (see Model and data) by
#'    \deqn{\hat\kappa_1 = \frac{\sum_{j=1}^{n} \Delta x_j}{\sum_{j=1}^{n} \Delta t_j} = \frac{S}{T}, \qquad
#'      \hat\kappa_2 = \frac{1}{n} \sum_{j=1}^{n} \frac{(\Delta x_j - \hat\kappa_1 \Delta t_j)^2}{\Delta t_j},}
#'    and compute the mean duration \eqn{\overline{\Delta t} = T / n}.
#' 2. Build the starting points \eqn{(a_0, d_0, m_0)} (the value of \eqn{b}
#'    is always \eqn{\hat b(a, d, m)}, see Profile in b):
#'    * the moment estimates of \eqn{a}, \eqn{d}, \eqn{m} (see Method of
#'      moments), when they exist, as suggested by Grigoletto and Provasi
#'      (2008, section 4.2);
#'    * the point \eqn{b_0 = 0}, \eqn{d_0 = 1 / \overline{\Delta t}};
#'    * `n_start - 1` random points: \eqn{b_0} drawn uniformly on
#'      \eqn{(-\pi + 0.1, \pi - 0.1)}, and \eqn{d_0 = u / \overline{\Delta t}}
#'      with \eqn{\ln u} drawn uniformly on \eqn{(\ln 0.2, \ln 5)}.
#'
#'    For the last two kinds of points, \eqn{a_0} and \eqn{m_0} are then
#'    chosen so that the mean and the variance of the model are equal to
#'    their estimates, that is \eqn{\kappa_1 = \hat\kappa_1} and
#'    \eqn{\kappa_2 = \hat\kappa_2}:
#'    \deqn{a_0 = \sqrt{\frac{\hat\kappa_2 (1 + \cos b_0)}{d_0}}, \qquad
#'      m_0 = \hat\kappa_1 - a_0 d_0 \tan(b_0/2).}
#' 3. From each starting point, maximize \eqn{\ell_p} by L-BFGS-B
#'    ([stats::optim()]) on \eqn{(\ln a, \ln d, m)}, with the exact gradient,
#'    and with the bounds
#'    \eqn{10^{-3} \sqrt{\hat\kappa_2} \le a \le 10^{3} \sqrt{\hat\kappa_2}},
#'    \eqn{10^{-3} / \max_j \Delta t_j \le d \le 10^{3} / \min_j \Delta t_j} and
#'    \eqn{|m - \hat\kappa_1| \le 100 \sqrt{\hat\kappa_2}}.
#' 4. Discard the solutions at the edge of the parameter space: those with
#'    \eqn{|\hat b| > \pi - 0.1}, with \eqn{d \max_j \Delta t_j > 1000}, or on
#'    one of the bounds of step 3. Among the remaining solutions, keep the one
#'    of largest likelihood (when several reach the same maximum, one where
#'    L-BFGS-B converged). When all the solutions are discarded, the function
#'    returns `NA` with a warning. A warning is also given when L-BFGS-B did
#'    not converge at the solution kept, or when a discarded solution has a
#'    larger likelihood than the solution kept.
#'
#' Because of the random starting points, call [set.seed()] before
#' `meixner_mle()` to reproduce a result exactly.
#'
#' Grigoletto and Provasi (2008, section 4.2) find that the convergence of the estimator to its
#' asymptotic normal distribution is very slow, with a speed inversely related
#' to \eqn{d}, and that inference based on asymptotic normality must be carefully
#' evaluated even for medium samples.
#'
#' @section Hessian:
#' The second derivatives of \eqn{\ell} are explicit (Grigoletto and Provasi, 2008,
#' appendix A, for an i.i.d. sample). With \eqn{\psi'} the trigamma function,
#' \eqn{\psi'_j = \psi'(s_j + i y_j)} and
#' \deqn{G_j = b - 2\, \mathrm{Im}\,\psi_j, \qquad R_j = \mathrm{Re}\,\psi'_j, \qquad I_j = \mathrm{Im}\,\psi'_j,}
#' they are
#' \deqn{\frac{\partial^2 \ell}{\partial a^2} = \frac{1}{a^2} \sum_{j=1}^{n} \big(1 - 2 R_j y_j^2 + 2 G_j y_j\big), \qquad
#'   \frac{\partial^2 \ell}{\partial a \partial b} = -\frac{1}{a} \sum_{j=1}^{n} y_j, \qquad
#'   \frac{\partial^2 \ell}{\partial a \partial d} = \frac{2}{a} \sum_{j=1}^{n} I_j y_j \Delta t_j,}
#' \deqn{\frac{\partial^2 \ell}{\partial a \partial m} = \frac{1}{a^2} \sum_{j=1}^{n} \Delta t_j \big(G_j - 2 R_j y_j\big), \qquad
#'   \frac{\partial^2 \ell}{\partial b^2} = -\frac{1}{1 + \cos b} \sum_{j=1}^{n} s_j,}
#' \deqn{\frac{\partial^2 \ell}{\partial b \partial d} = -T \tan(b/2), \qquad
#'   \frac{\partial^2 \ell}{\partial b \partial m} = -\frac{T}{a}, \qquad
#'   \frac{\partial^2 \ell}{\partial d^2} = \sum_{j=1}^{n} \Delta t_j^2 \big(2 R_j - 4 \psi'(2 s_j)\big),}
#' \deqn{\frac{\partial^2 \ell}{\partial d \partial m} = \frac{2}{a} \sum_{j=1}^{n} I_j \Delta t_j^2, \qquad
#'   \frac{\partial^2 \ell}{\partial m^2} = -\frac{2}{a^2} \sum_{j=1}^{n} R_j \Delta t_j^2.}
#' With `ci = TRUE`, the observed Fisher information is minus this Hessian at
#' the estimate, as proposed by Grigoletto and Provasi (2008, section 4.2), instead of the numerical
#' Hessian used by the other models.
#'
#' @inheritParams wiener_mle
#' @param x Degradation levels of one trajectory; or a list of data frames,
#'   one per trajectory, whose first column contains the inspection times and
#'   second column the degradation levels.
#'   The increments can also be given directly, with the function
#'   [increments_data()].
#' @param t Inspection times of the trajectory, strictly increasing. Not used
#'   when `x` is a list.
#' @param n_start Number of starting points built from \eqn{\hat\kappa_1} and
#'   \eqn{\hat\kappa_2} (see Algorithm), in addition to the moment estimates.
#'
#' @return A named vector with the estimates `a`, `b`, `d` and `m`.
#'
#'   With `ci = TRUE`, a data frame with one row per parameter and the columns
#'   `parameter`, `estimate`, `lower` and `upper` (bounds of the confidence
#'   interval). When the estimator does not exist, the estimates (and bounds)
#'   are `NA`, with a warning.
#'
#' @references
#' Grigoletto, M. and Provasi, C. (2008). Simulation and estimation of the
#' Meixner distribution. *Communications in Statistics - Simulation and
#' Computation*, 38(1), 58-77.\cr
#' \doi{10.1080/03610910802395679}. Sections 2, 4.1 and 4.2, equations (1) and
#' (6), appendix A.
#'
#' Kawai, R. and Masuda, H. (2011). On the local asymptotic behavior of the
#' likelihood function for Meixner Levy processes under high-frequency
#' sampling. *Statistics and Probability Letters*, 81(4), 460-469.
#' \doi{10.1016/j.spl.2010.12.011}. Section 1.
#'
#' Schoutens, W. (2002). The Meixner process: theory and applications in
#' finance. Preprint, K.U. Leuven, February 12, 2002. Section 2.
#'
#' @seealso [vg_mle()]
#'
#' @examplesIf requireNamespace("DegradSim", quietly = TRUE)
#' # 1. One trajectory with 5000 inspections up to 500 (step 0.1)
#' #    (a = 1, b = 0.3, d = 1.5, m = 0.2)
#' t <- DegradSim::inspection_times("regular", n = 5000, tmax = 500)$time
#' set.seed(1)
#' x <- DegradSim::sim_meixner(t, a = 1, b = 0.3, d = 1.5, m = 0.2)
#' meixner_mle(x)
#'
#' # The same trajectory given as two vectors: degradation levels, then times
#' meixner_mle(x[, "X1"], t)
#'
#' # 2. The same duration with a step 1 (500 increments); comparison of the
#' #    mean and the variance of an increment over one time unit, true and
#' #    fitted
#' t1 <- DegradSim::inspection_times("regular", n = 500, tmax = 500)$time
#' set.seed(1)
#' x1 <- DegradSim::sim_meixner(t1, a = 1, b = 0.3, d = 1.5, m = 0.2)
#' p <- meixner_mle(x1)
#' p
#' c(true = 0.2 + 1.5 * tan(0.15), fitted = p[["m"]] + p[["a"]] * p[["d"]] * tan(p[["b"]] / 2))
#' c(true = 1.5 / (2 * cos(0.15)^2), fitted = p[["a"]]^2 * p[["d"]] / (2 * cos(p[["b"]] / 2)^2))
#'
#' # 3. Twenty trajectories with the same inspection times (step 0.1)
#' t <- DegradSim::inspection_times("regular", n = 200, tmax = 20)$time
#' x <- DegradSim::sim_meixner(t, a = 1, b = 0.3, d = 1.5, m = 0.2, n_traj = 20)
#' meixner_mle(x)
#'
#' # 4. Estimates with 95 % confidence intervals
#' meixner_mle(x, ci = TRUE)
#'
#' # 5. Ten increments over long intervals: when no maximum is found inside the
#' #    parameter space, the function gives a warning and NA estimates
#' t10 <- DegradSim::inspection_times("regular", n = 10, tmax = 100)$time
#' y <- DegradSim::sim_meixner(t10, a = 1, b = 0.3, d = 1.5, m = 0.2)
#' meixner_mle(y)
#'
#' # 6. Your own data: a list of data frames, one per trajectory, with the times
#' #    in the first column and the levels in the second
#' t1 <- seq(0, 30, by = 0.1)
#' t2 <- seq(0, 40, by = 0.1)
#' x1 <- DegradSim::sim_meixner(t1, a = 1, b = 0.3, d = 1.5, m = 0.2)
#' x2 <- DegradSim::sim_meixner(t2, a = 1, b = 0.3, d = 1.5, m = 0.2)
#' liste <- list(data.frame(t = t1, X = x1[, "X1"]), data.frame(t = t2, X = x2[, "X1"]))
#' meixner_mle(liste)
#'
#' # 7. The increments given directly
#' d <- DegradSim::traj_df(x, increments = TRUE)
#' d <- d[!is.na(d$dX), ]
#' meixner_mle(increments_data(d$dX, d$dt))
#' @export
meixner_mle <- function(x, t = NULL, ci = FALSE, level = 0.95, n_start = 5) {
  if (!is.numeric(n_start) || length(n_start) != 1 || is.na(n_start) || n_start < 1 || n_start != round(n_start)) {
    stop("n_start must be a positive integer")
  }
  estimate("meixner", x, t, ci, level, n_start = n_start)
}

meixner_est <- function(x, t = NULL, n_start = 5) {
  d <- increments(x, t)
  dt <- d$dt
  dx <- d$dx
  if (length(dx) < 4) stop("at least four increments are needed to estimate four parameters")
  Tt <- sum(dt)

  b_hat <- function(a, d, m) 2 * atan(sum((dx - m * dt) / a) / (d * Tt))
  nlp <- function(p) {
    a <- exp(p[1]); d <- exp(p[2])
    -meixner_loglik(dx, dt, a, b_hat(a, d, p[3]), d, p[3])
  }
  grp <- function(p) {
    a <- exp(p[1]); d <- exp(p[2])
    g <- meixner_score(dx, dt, a, b_hat(a, d, p[3]), d, p[3])
    -c(a * g[["a"]], d * g[["d"]], g[["m"]])
  }

  c1 <- sum(dx) / Tt
  s0 <- sqrt(mean((dx - c1 * dt)^2 / dt))
  lower <- c(log(1e-3 * s0), log(1e-3 / max(dt)), c1 - 100 * s0)
  upper <- c(log(1e3 * s0), log(1e3 / min(dt)), c1 + 100 * s0)
  fits <- lapply(meixner_starts(dx, dt, n_start), function(st)
    tryCatch(optim(st, nlp, grp, method = "L-BFGS-B", lower = lower, upper = upper,
                   control = list(factr = 1e4, maxit = 2000)),
             error = function(e) NULL))
  fits <- Filter(Negate(is.null), fits)
  if (length(fits) == 0) no_mle("the optimization failed from all starting points")

  deg <- vapply(fits, function(f) {
    a <- exp(f$par[1]); d <- exp(f$par[2])
    pi - abs(b_hat(a, d, f$par[3])) < 0.1 || d * max(dt) > 1e3 ||
      any(abs(f$par - lower) < 1e-6) || any(abs(f$par - upper) < 1e-6)
  }, TRUE)
  if (all(deg)) no_mle("no maximum found inside the parameter space: the likelihood increases towards its edge")
  ll <- -vapply(fits, function(f) f$value, 0)
  conv <- vapply(fits, function(f) f$convergence == 0, TRUE)
  ll_max <- max(ll[!deg])
  top <- which(!deg & ll >= ll_max - 1e-8 * (abs(ll_max) + 1))
  best <- fits[[if (any(conv[top])) top[conv[top]][1] else top[1]]]
  if (any(deg) && max(ll[deg]) > -best$value) {
    warning("a discarded solution has a larger likelihood than the maximum returned")
  }
  if (best$convergence != 0) warning("optim did not converge (code ", best$convergence, ")")

  a <- exp(best$par[1]); d <- exp(best$par[2]); m <- best$par[3]
  c(a = a, b = b_hat(a, d, m), d = d, m = m)
}

meixner_loglik <- function(dx, dt, a, b, d, m) {
  y <- (dx - m * dt) / a
  sum(2 * d * dt * log(2 * cos(b / 2)) - log(2 * a * pi) - lgamma(2 * d * dt) + b * y + log_abs_gamma2(d * dt, y))
}

meixner_score <- function(dx, dt, a, b, d, m) {
  y <- (dx - m * dt) / a
  ps <- complex_digamma(complex(real = d * dt, imaginary = y))
  c(a = sum(-1 / a - b * y / a + 2 * Im(ps) * y / a),
    b = sum(-d * dt * tan(b / 2) + y),
    d = sum(dt * (2 * log(2 * cos(b / 2)) - 2 * digamma(2 * d * dt) + 2 * Re(ps))),
    m = sum(dt / a * (2 * Im(ps) - b)))
}

log_abs_gamma2 <- function(x, y) {
  n <- max(length(x), length(y))
  2 * Re(gsl::lngamma_complex(rep_len(x, n), rep_len(y, n)))
}

complex_digamma <- function(z) {
  n <- pmax(0, ceiling(10 - Re(z)))
  s <- complex(length(z))
  for (k in seq_len(max(n, 0)) - 1) s <- s + ifelse(k < n, 1 / (z + k), 0)
  w <- z + n
  w2 <- 1 / w^2
  log(w) - 1 / (2 * w) - w2 * (1 / 12 - w2 * (1 / 120 - w2 * (1 / 252 - w2 * (1 / 240 - w2 / 132)))) - s
}

meixner_starts <- function(dx, dt, n_start) {
  Tt <- sum(dt)
  c1 <- sum(dx) / Tt
  c2 <- mean((dx - c1 * dt)^2 / dt)
  b0 <- c(0, runif(n_start - 1, -pi + 0.1, pi - 0.1))
  d0 <- c(1, exp(runif(n_start - 1, log(0.2), log(5)))) / mean(dt)
  starts <- lapply(seq_len(n_start), function(k) {
    a0 <- sqrt(2 * c2 * cos(b0[k] / 2)^2 / d0[k])
    c(log(a0), log(d0[k]), c1 - a0 * d0[k] * tan(b0[k] / 2))
  })
  mom <- meixner_moments(dx, dt)
  if (is.null(mom)) starts else c(list(c(log(mom[["a"]]), log(mom[["d"]]), mom[["m"]])), starts)
}

meixner_moments <- function(dx, dt) {
  Tt <- sum(dt)
  k1 <- sum(dx) / Tt
  r <- dx - k1 * dt
  k2 <- sum(r^2) / Tt
  k3 <- sum(r^3) / Tt
  k4 <- (sum(r^4) - 3 * k2^2 * sum(dt^2)) / Tt
  g1 <- k3 / k2^1.5
  g2 <- k4 / k2^2
  d <- 1 / (g2 - g1^2)
  cb <- 2 - d * g2
  if (!is.finite(d) || d <= 0 || !is.finite(cb) || cb <= -1 || cb > 1) return(NULL)
  b <- sign(g1) * acos(cb)
  a <- sqrt(k2 * (1 + cb) / d)
  c(a = a, b = b, d = d, m = k1 - a * d * tan(b / 2))
}

complex_trigamma <- function(z) {
  n <- pmax(0, ceiling(10 - Re(z)))
  s <- complex(length(z))
  for (k in seq_len(max(n, 0)) - 1) s <- s + ifelse(k < n, 1 / (z + k)^2, 0)
  w <- z + n
  w2 <- 1 / w^2
  s + 1 / w + w2 / 2 + w2 / w * (1 / 6 - w2 * (1 / 30 - w2 * (1 / 42 - w2 * (1 / 30 - w2 * 5 / 66))))
}

meixner_hessian <- function(dx, dt, a, b, d, m) {
  y <- (dx - m * dt) / a
  z <- complex(real = d * dt, imaginary = y)
  ps <- complex_digamma(z)
  p1 <- complex_trigamma(z)
  Gy <- -2 * Im(ps)
  Gyy <- -2 * Re(p1)
  Guy <- -2 * Im(p1)
  Guu <- 2 * Re(p1)
  ya <- -y / a
  ym <- -dt / a
  h <- matrix(0, 4, 4, dimnames = list(c("a", "b", "d", "m"), c("a", "b", "d", "m")))
  h["a", "a"] <- sum(1 / a^2 + Gyy * ya^2 + (b + Gy) * 2 * y / a^2)
  h["a", "b"] <- sum(ya)
  h["a", "d"] <- sum(Guy * dt * ya)
  h["a", "m"] <- sum(Gyy * ya * ym + (b + Gy) * dt / a^2)
  h["b", "b"] <- -sum(d * dt) / (2 * cos(b / 2)^2)
  h["b", "d"] <- -sum(dt) * tan(b / 2)
  h["b", "m"] <- sum(ym)
  h["d", "d"] <- sum(dt^2 * (Guu - 4 * trigamma(2 * d * dt)))
  h["d", "m"] <- sum(Guy * dt * ym)
  h["m", "m"] <- sum(Gyy * ym^2)
  h[lower.tri(h)] <- t(h)[lower.tri(h)]
  h
}
