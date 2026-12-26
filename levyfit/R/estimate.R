no_mle <- function(message) {
  stop(structure(class = c("no_mle", "error", "condition"), list(message = message, call = NULL)))
}

parameter_names <- list(gamma = c("a", "b"), wiener = c("mu", "sigma2", "s2"),
                        ig = c("mu", "eta", "eta_unbiased"), vg = c("theta", "sigma", "nu"),
                        meixner = c("a", "b", "d", "m"), stable12 = "c", cauchy = "gamma",
                        nig = c("c", "theta", "sigma"), stable = c("alpha", "beta", "c"))

estimate <- function(model, x, t, ci, level, ...) {
  if (!is.logical(ci) || length(ci) != 1 || is.na(ci)) stop("ci must be TRUE or FALSE")
  if (!is.numeric(level) || length(level) != 1 || is.na(level) || level <= 0 || level >= 1) {
    stop("level must be a number between 0 and 1")
  }
  fit <- tryCatch(switch(model, gamma = gamma_est(x, t), wiener = wiener_est(x, t), ig = ig_est(x, t),
                         vg = vg_est(x, t), meixner = meixner_est(x, t, ...), stable12 = stable12_est(x, t),
                         cauchy = cauchy_est(x, t), nig = nig_est(x, t), stable = stable_est(x, t, ...)),
                  no_mle = function(e) e)
  if (inherits(fit, "no_mle")) {
    warning("estimation impossible: ", conditionMessage(fit), call. = FALSE)
    out <- stats::setNames(rep(NA_real_, length(parameter_names[[model]])), parameter_names[[model]])
    if (ci) out <- data.frame(parameter = names(out), estimate = NA_real_, lower = NA_real_, upper = NA_real_)
    attr(out, "message") <- conditionMessage(fit)
    return(out)
  }
  if (!ci) return(fit)
  confidence_intervals(model, x, t, fit, level, ...)
}

confidence_intervals <- function(model, x, t, fit, level, ...) {
  if (model == "stable12") {
    # Intervalle exact : n c^2 / c_hat^2 suit la loi du khi-deux à n degrés de liberté
    n <- length(increments(x, t)$dx)
    k <- sqrt(qchisq((1 + c(-level, level)) / 2, n) / n)
    return(data.frame(parameter = "c", estimate = unname(fit), lower = unname(fit) * k[1], upper = unname(fit) * k[2]))
  }
  par <- switch(model, wiener = fit[c("mu", "sigma2")], ig = fit[c("mu", "eta")], fit)
  real <- names(par) %in% switch(model, wiener = "mu", vg = "theta", meixner = c("b", "m"), nig = "theta", stable = "beta",
                                 character(0))

  if (model == "stable") {
    d <- increments(x, t)
    V <- stable_vcov(d$dx, d$dt, fit, ...)
  } else {
    V <- observed_vcov(model, x, t, par)
  }
  se <- sqrt(ifelse(diag(V) > 0, diag(V), NA))

  z <- qnorm((1 + level) / 2)
  lower <- ifelse(real, par - z * se, par * exp(-z * se / par))
  upper <- ifelse(real, par + z * se, par * exp(z * se / par))
  if (model == "stable") {
    lower <- pmax(lower, c(0, -1, 0))
    upper <- pmin(upper, c(if (fit[["beta"]] == 1 && fit[["alpha"]] < 1) 1 else 2, 1, Inf))
  }
  out <- data.frame(parameter = names(fit), estimate = unname(fit), lower = NA_real_, upper = NA_real_)
  out$lower[match(names(par), out$parameter)] <- lower
  out$upper[match(names(par), out$parameter)] <- upper
  out
}

observed_vcov <- function(model, x, t, par) {
  ll <- loglik_fun(x, t, model)
  if (model == "meixner") {
    d <- increments(x, t)
    H <- -meixner_hessian(d$dx, d$dt, par[["a"]], par[["b"]], par[["d"]], par[["m"]])
  } else {
    # Pas relatifs : parscale ne s'applique pas au pas extérieur d'optimHess, qui
    # resterait 1e-3 en absolu et sortirait de l'espace des paramètres quand ils sont petits
    h <- 1e-3 * pmax(abs(par), 1e-8)
    # theta du NIG peut être presque nul : pas au moins égal au centième de son erreur type approchée
    if (model == "nig") h[2] <- max(h[2], 0.01 * sqrt((par[[3]]^2 + (par[[2]] / par[[1]])^2) / sum(increments(x, t)$dt)))
    H <- optimHess(par, function(p) -ll(p), control = list(ndeps = h))
  }
  tryCatch(chol2inv(chol(H)), error = function(e) matrix(NA, length(par), length(par)))
}

loglik_fun <- function(x, t, model) {
  d <- increments(x, t)
  dt <- d$dt
  dx <- d$dx
  switch(model,
    gamma = function(p) sum(dgamma(dx, shape = p[1] * dt, rate = p[2], log = TRUE)),
    wiener = function(p) sum(dnorm(dx, p[1] * dt, sqrt(p[2] * dt), log = TRUE)),
    ig = function(p) {
      mu <- p[1] * dt
      la <- p[2] * dt^2
      sum(0.5 * log(la / (2 * pi * dx^3)) - la * (dx - mu)^2 / (2 * mu^2 * dx))
    },
    cauchy = function(p) sum(dcauchy(dx, 0, p[1] * dt, log = TRUE)),
    nig = function(p) nig_loglik(dx, dt, p[1], p[2], p[3]),
    vg = function(p) vg_loglik(dx, dt, p[1], p[2], p[3]),
    meixner = function(p) meixner_loglik(dx, dt, p[1], p[2], p[3], p[4]))
}
