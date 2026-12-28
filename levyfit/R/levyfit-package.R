#' levyfit: maximum likelihood estimation for degradation processes
#'
#' `levyfit` estimates the parameters of stochastic degradation models from one
#' or several degradation trajectories observed at regular or irregular
#' inspection times. All the parameters are estimated by maximum likelihood
#' (maximum likelihood estimator, MLE). The help page of each function gives
#' the model, the likelihood and how the estimator is computed.
#'
#' @section Functions of the package:
#' Estimation of the parameters:
#'
#' | Function | Process | Parameters | Computation |
#' |---|---|---|---|
#' | [wiener_mle()] | Wiener with drift | `mu`, `sigma2`, `s2` | closed form |
#' | [gamma_mle()] | gamma | shape `a`, rate `b` | root of one equation |
#' | [ig_mle()] | inverse Gaussian | `mu`, `eta`, `eta_unbiased` | closed form |
#' | [vg_mle()] | variance-gamma | `theta`, `sigma`, `nu` | EM, then L-BFGS-B |
#' | [meixner_mle()] | Meixner | `a`, `b`, `d`, `m` | profile likelihood |
#' | [stable12_mle()] | stable-1/2 subordinator | `c` | closed form |
#' | [cauchy_mle()] | Cauchy | `gamma` | root of one equation |
#' | [nig_mle()] | normal inverse Gaussian | `c`, `theta`, `sigma` | EM, then L-BFGS-B |
#' | [stable_mle()] | strictly stable, stable subordinator | `alpha`, `beta`, `c` | numerical density and maximization |
#'
#' Estimation with imperfect maintenance actions:
#'
#' | Function | Process | Parameters | Computation |
#' |---|---|---|---|
#' | [wiener_ard1_mle()] | Wiener with ARD1 maintenance | `mu`, `sigma2`, `rho`, `s2` | profile likelihood in `rho` |
#' | [wiener_ardinf_mle()] | Wiener with ARDinf maintenance | `mu`, `sigma2`, `rho`, `s2` | closed forms (schemes jumps, complete, before), profile likelihood in `rho` (after, general) |
#'
#' [wiener_ard1_mle()] and [wiener_ardinf_mle()] take the data simulated by
#' `DegradSim::sim_maintained()` (levels observed at inspections and, according
#' to the observation scheme, just before and/or just after the maintenances,
#' or only the jumps for [wiener_ardinf_mle()]) and have no confidence intervals.
#'
#' `s2` and `eta_unbiased` are the unbiased versions of `sigma2` and `eta`
#' (for [wiener_ard1_mle()] and [wiener_ardinf_mle()], `s2` is exactly
#' unbiased only when `rho` is known, see their section Bias).
#' Every other estimation function returns the point estimates and, with
#' `ci = TRUE`, asymptotic confidence intervals. [increments_data()] gives the
#' data by their increments
#' instead of their levels.
#'
#' Inspection times following a chosen pattern, and simulated trajectories
#' to try the estimators, are given by the package `DegradSim`
#' (`DegradSim::inspection_times()` and its simulation functions).
#'
#' @section Data:
#' Every estimation function accepts the data in four forms (shown here with
#' [gamma_mle()]; the call is the same for all the estimation functions):
#' * one trajectory: `gamma_mle(x, t)`, with `x` the degradation levels and
#'   `t` the inspection times;
#' * several trajectories with the same inspection times: `gamma_mle(x)`,
#'   with `x` the matrix returned by the `DegradSim` simulation functions
#'   (columns `t`, `X1`, `X2`, ...);
#' * several trajectories, each with its own inspection times:
#'   `gamma_mle(liste)`, with `liste` a list of data frames, one per
#'   trajectory, whose first column contains the inspection times and second
#'   column the degradation levels;
#' * the increments themselves, given with the function
#'   [increments_data()].
#'
#' When `x` is returned by a `DegradSim` simulation function (a matrix or a
#' list), the exact increments kept by `DegradSim` are used instead of the
#' differences of the levels. A very small increment can be rounded to 0 when
#' computed as a difference of levels (see [increments_data()]), which would
#' stop [gamma_mle()] and [ig_mle()]; this happens for instance with a gamma
#' process observed over short durations.
#'
#' The trajectories are assumed independent and with the same distribution.
#' The increments are computed within each trajectory and then pooled. The
#' inspection times are assumed fixed in advance or independent of the process.
#' When the first inspection time is not 0, the first level only serves as the
#' origin of the increments.
#'
#' @section Notation:
#' The same notation is used in all the help pages of the package.
#' * \eqn{(\Delta t_j, \Delta x_j)}, \eqn{j = 1, \dots, n}: the durations and
#'   the degradation increments between two consecutive inspections of a same
#'   trajectory, pooled over all the trajectories, so that \eqn{n} is the
#'   total number of increments. The durations \eqn{\Delta t_j} can be equal
#'   (regular inspections) or not: all the formulas hold in both cases.
#' * \eqn{T = \sum_{j=1}^{n} \Delta t_j}, the total observed time, and
#'   \eqn{S = \sum_{j=1}^{n} \Delta x_j}, the total degradation.
#' * \eqn{\vartheta}: the vector of the parameters of the Levy process, for
#'   instance \eqn{\vartheta = (a, b)} for the gamma process.
#' * \eqn{f_{\Delta t}(x; \vartheta)}: the density of an increment of the
#'   process over a duration \eqn{\Delta t}.
#' * \eqn{\psi} and \eqn{\psi'}: the digamma and trigamma functions, the first
#'   and second derivatives of \eqn{\ln \Gamma}.
#'
#' @section Computation of the estimators:
#' The increments of a Levy process being independent, the log-likelihood is
#' \deqn{\ell(\vartheta) = \sum_{j=1}^{n} \ln f_{\Delta t_j}(\Delta x_j; \vartheta).}
#' * **Closed form**: Wiener and inverse Gaussian, with
#'   \eqn{\hat\mu = S / T}, and stable-1/2 subordinator.
#' * **Root of one equation**: gamma. The estimator \eqn{\hat b = \hat a T / S} is explicit
#'   and \eqn{\hat a} is the unique root of a decreasing function, found by
#'   [stats::uniroot()] from the method of moments estimator; the result does
#'   not depend on this starting point. The estimator of the Cauchy process is
#'   also the unique root of a monotone function.
#' * **Numerical maximization**: variance-gamma, Meixner, normal inverse
#'   Gaussian and stable.
#'   * Variance-gamma: the process is a Brownian motion observed at a random
#'     time given by a gamma process. The EM algorithm treats this random time
#'     as a hidden variable (each step is explicit or a unique root); it starts
#'     from moment estimates and is followed by L-BFGS-B ([stats::optim()]).
#'   * Meixner: L-BFGS-B ([stats::optim()]) on the likelihood profiled in
#'     \eqn{b} (\eqn{\hat b} is explicit for given \eqn{a}, \eqn{d}, \eqn{m}),
#'     with the exact gradient, from several starting points: the moment
#'     estimates when they exist, and points built from the empirical mean
#'     and variance (`n_start`); among the solutions not at the edge of the
#'     parameter space, the one of largest likelihood is kept (see
#'     [meixner_mle()]).
#'   * Normal inverse Gaussian: EM algorithm, where the hidden variable is an
#'     inverse Gaussian time, followed by L-BFGS-B.
#'   * Stable: the density is an integral computed numerically; the likelihood
#'     is maximized by [stats::nlminb()] (see [stable_mle()]).
#'
#' @section Confidence intervals:
#' With `ci = TRUE`, the intervals rely on the asymptotic normality of the MLE.
#' For i.i.d. observations, that is equal durations, and under regularity
#' conditions, the MLE is asymptotically normal with covariance matrix the
#' inverse of the Fisher information (van der Vaart, 1998, Theorem 5.39). These
#' conditions are not checked here for each model; with unequal durations the
#' increments are not identically distributed, and the same normal approximation
#' is used. The intervals are therefore approximations and can be too narrow. Let
#' \eqn{\hat\vartheta} be the MLE. The Fisher information is estimated by the
#' observed information
#' \eqn{J = -\partial^2 \ell / \partial \vartheta \partial \vartheta^\top} taken at
#' \eqn{\hat\vartheta} (Grigoletto and Provasi, 2008, section 4.2), computed
#' numerically by [stats::optimHess()], except for the Meixner process whose
#' Hessian is explicit (see [meixner_mle()]). The interval of [stable12_mle()] is
#' exact, and [stable_mle()] uses the delta method (see its section Precision). The standard error of the
#' \eqn{k}-th parameter is \eqn{se_k = \sqrt{(J^{-1})_{kk}}}; replacing the
#' unknown standard deviation by a consistent estimate keeps the asymptotic
#' level of the interval (van der Vaart, 1998, section 3.2). Let
#' \eqn{z = \Phi^{-1}((1 + level) / 2)}, where \eqn{\Phi} is the distribution
#' function of the standard normal distribution: \eqn{(1 + level) / 2} is the
#' order of the quantile for a two-sided interval, for instance
#' \eqn{z = 1.96} for `level = 0.95`. The interval is
#' * \eqn{\hat\vartheta_k \pm z\, se_k} for a real parameter (`mu` of the
#'   Wiener process, `theta` of the variance-gamma and normal inverse Gaussian
#'   processes, `b` and `m` of the Meixner process, `beta` of the stable process);
#' * \eqn{[\hat\vartheta_k e^{-z\, se_k / \hat\vartheta_k},\ \hat\vartheta_k e^{z\, se_k / \hat\vartheta_k}]}
#'   for a positive parameter (all the others): this is the interval
#'   \eqn{\ln \hat\vartheta_k \pm z\, se_k / \hat\vartheta_k} for
#'   \eqn{\ln \vartheta_k}, whose standard error \eqn{se_k / \hat\vartheta_k} is
#'   given by the delta method (van der Vaart, 1998, Theorem 3.1); since
#'   \eqn{\ln} is monotone, this interval is transformed back into an interval
#'   for \eqn{\vartheta_k} (van der Vaart, 1998, section 3.2), which always stays
#'   positive.
#'
#' The unbiased estimates `s2` (Wiener) and `eta_unbiased` (inverse Gaussian)
#' are given without interval. When \eqn{J} is not positive definite, the
#' bounds are `NA`.
#'
#' For the Wiener process, the information matrix of Kahle, Mercier and
#' Paroissin (2016, equation \[1.17\]), written for the \eqn{n} increments,
#' gives \eqn{se(\hat\mu) = \hat\sigma / \sqrt{T}} and
#' \eqn{se(\hat\sigma^2) = \hat\sigma^2 \sqrt{2 / n}}.
#'
#' @section Parametrizations:
#' * Wiener: \eqn{X_t - X_s \sim \mathcal{N}(\mu (t - s), \sigma^2 (t - s))}
#'   (Kahle et al., 2016, definition 1.11).
#' * Gamma: \eqn{X_t - X_s \sim \Gamma(a (t - s), b)}, with shape
#'   \eqn{a(t - s)} and rate \eqn{b} (scale \eqn{1 / b}), so that
#'   \eqn{E[X_t] = a t / b} (Kahle et al., 2016, definition 2.24 and
#'   section 2.7.1.2).
#' * Inverse Gaussian: \eqn{X_t - X_s \sim IG(\mu (t - s), \eta (t - s)^2)},
#'   the process of Wang and Xu (2010) with \eqn{\Lambda(t) = \mu t} (see
#'   [ig_mle()] for the correspondence of the parameters).
#' * Variance-gamma: \eqn{X_s = \theta G_s + \sigma W_{G_s}}, with
#'   \eqn{G_s} of mean \eqn{s} and variance \eqn{\nu s} (Seneta, 2004;
#'   Bee, Dickson and Santi, 2018).
#' * Meixner: \eqn{X_s \sim Meixner(a, b, d s, m s)}, the Levy process
#'   associated with the Meixner distribution of Grigoletto and Provasi
#'   (2008) (see [meixner_mle()]).
#' * Stable-1/2: \eqn{c^2 (t - s)^2 / (X_t - X_s) \sim \chi^2_1} (see [stable12_mle()]).
#' * Cauchy: \eqn{X_t - X_s} has the Cauchy distribution of location 0 and scale
#'   \eqn{\gamma (t - s)} (see [cauchy_mle()]).
#' * Normal inverse Gaussian: \eqn{X_s = \theta S_s + \sigma W_{S_s}}, with
#'   \eqn{S_t - S_s \sim IG(t - s, c^2 (t - s)^2)} (Karlis, 2002; see [nig_mle()]
#'   for the correspondence with the parameters of `DegradSim::sim_nig()`).
#' * Stable: \eqn{X_t - X_s} has the distribution of \eqn{(c (t - s))^{1/\alpha} Z},
#'   with \eqn{Z} strictly stable of parameters \eqn{(\alpha, \beta)} (see
#'   [stable_mle()]).
#'
#' @references
#' **Degradation processes**: Kahle, W., Mercier, S. and Paroissin, C. (2016).
#' *Degradation Processes in Reliability*. ISTE and Wiley, London. Chapter 1
#' (Wiener process) and chapter 2 (gamma process, in particular section 2.7 on
#' the maximum likelihood and moment estimators).
#'
#' **Gamma process**: van Noortwijk, J. M. (2009). A survey of the application
#' of gamma processes in maintenance. *Reliability Engineering & System
#' Safety*, 94(1), 2-21. \doi{10.1016/j.ress.2007.03.019}. Section 3.7.1
#' (maximum likelihood estimation).
#'
#' **Wiener process**: Whitmore, G. A. (1995). Estimating degradation by a
#' Wiener diffusion process subject to measurement error. *Lifetime Data
#' Analysis*, 1, 307-319.
#'
#' **Inverse Gaussian process**: Wang, X. and Xu, D. (2010). An inverse
#' Gaussian process model for degradation data. *Technometrics*, 52(2),
#' 188-197. \doi{10.1198/TECH.2009.08197}
#'
#' **Variance-gamma process**: Seneta, E. (2004). Fitting the variance-gamma
#' model to financial data. *Journal of Applied Probability*, 41A, 177-187.
#' \doi{10.1017/S0021900200112288}. Bee, M., Dickson, M. M. and Santi, F.
#' (2018). Likelihood-based risk estimation for variance-gamma models.
#' *Statistical Methods & Applications*.
#' \doi{10.1007/s10260-017-0393-z}
#'
#' **Meixner process**: Grigoletto, M. and Provasi, C. (2008). Simulation and
#' estimation of the Meixner distribution. *Communications in Statistics -
#' Simulation and Computation*, 38(1), 58-77.\cr
#' \doi{10.1080/03610910802395679}
#'
#' **Stable-1/2, Cauchy, normal inverse Gaussian and stable processes**: see
#' [stable12_mle()], [cauchy_mle()], [nig_mle()] and [stable_mle()].
#'
#' **Confidence intervals**: van der Vaart, A. W. (1998). *Asymptotic
#' Statistics*. Cambridge University Press. \doi{10.1017/CBO9780511802256}.
#' Theorem 3.1, section 3.2 and Theorem 5.39.
#'
#' The references of each method are given in the help page of each function.
#'
#' @examplesIf requireNamespace("DegradSim", quietly = TRUE)
#' # 1. Inspection times: 10 trajectories inspected more and more often
#' plan <- DegradSim::inspection_times("decreasing", n = 20, n_traj = 10, tmax = 100)
#'
#' # 2. Simulated data, here a gamma process (a = 2, b = 3)
#' set.seed(1)
#' x <- DegradSim::sim_gamma(plan, a = 2, b = 3)
#'
#' # 3. Estimation of several models on the same data
#' gamma_mle(x)
#' wiener_mle(x)
#' ig_mle(x)
#'
#' # 4. Estimates with 95 % confidence intervals
#' gamma_mle(x, ci = TRUE)
#' @keywords package
"_PACKAGE"

#' @importFrom libstable4u stable_pdf
#' @importFrom stats dcauchy dgamma dnorm integrate nlminb optim optimHess optimize qchisq qnorm runif sd uniroot
NULL
