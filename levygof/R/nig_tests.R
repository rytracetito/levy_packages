# Tests du processus NIG X_t = theta S_t + sigma W(S_t), où S est un processus inverse gaussien de paramètre c.
# Les accroissements sont ramenés à un pas 1. Deux limites du modèle sont permises : c = Inf (loi normale) et
# sigma = 0 (loi inverse gaussienne, portée par les réels du signe de theta).

dnig_log <- function(x, p, dt = 1) {
  c <- p[["c"]]
  s <- p[["sigma"]]
  r <- sqrt(c^2 * s^2 * dt^2 + x^2)
  v <- sqrt(p[["theta"]]^2 + c^2 * s^2) / s^2
  log(c * s * v * dt / (pi * r)) + c^2 * dt + p[["theta"]] * x / s^2 - v * r + log(besselK(v * r, 1, TRUE))
}

fit_nig <- function(d) {
  p <- suppressWarnings(levyfit::nig_mle(d))
  if (!anyNA(p)) return(p)
  if (grepl("Wiener limit", attr(p, "message"))) {
    w <- levyfit::wiener_mle(d)
    return(c(c = Inf, theta = w[["mu"]], sigma = sqrt(w[["sigma2"]])))
  }
  if (grepl("inverse Gaussian limit", attr(p, "message"))) {
    w <- levyfit::ig_mle(levyfit::increments_data(abs(d$dx), d$dt))
    return(c(c = sqrt(w[["eta"]] / w[["mu"]]), theta = sign(d$dx[1]) * w[["mu"]], sigma = 0))
  }
  stop(attr(p, "message"), call. = FALSE)
}

rnig <- function(n, p) {
  g <- if (is.infinite(p[["c"]])) 1 else rig(n, 1, p[["c"]]^2)
  p[["theta"]] * g + p[["sigma"]] * sqrt(g) * stats::rnorm(n)
}

# F(y_(j)) et 1 - F(y_(j)) : densité NIG intégrée par la formule de Gauss-Legendre à 8 points entre les données
# et les points de deux grilles, l'une autour de 0 à l'échelle c sigma, l'autre autour de theta à l'échelle de
# l'écart-type : la densité varie peu entre deux points voisins, quels que soient les paramètres
pit_grid <- function(y, p) {
  y <- sort(y)
  d <- p[["c"]] * p[["sigma"]]
  s <- sqrt(p[["sigma"]]^2 + p[["theta"]]^2 / p[["c"]]^2)
  # la densité décroît comme exp(-rate |x|)
  v <- sqrt(p[["theta"]]^2 + d^2)
  rate <- d^2 / (v + abs(p[["theta"]])) / p[["sigma"]]^2
  end <- max(abs(y)) + 40 / rate + 40 * s
  around <- function(m, u) m + u * sinh(seq(-asinh(end / u), asinh(end / u), length.out = 2 * ceiling(asinh(end / u) / 0.3) + 1))
  b <- sort(unique(c(y, around(0, d), around(p[["theta"]], s))))
  x <- c(0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363)
  g <- c(0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763)
  half <- diff(b) / 2
  f <- safe_density(function(z) dnig_log(z, p))
  I <- half * matrix(f(outer(half, c(-x, x)) + (b[-1] + b[-length(b)]) / 2), length(half)) %*% c(g, g)
  i <- match(y, b)
  F <- pmax(c(0, cumsum(I))[i], 1e-300)
  S <- pmax(rev(c(0, cumsum(rev(I))))[i], 1e-300)
  list(F = F / (F + S), S = S / (F + S))
}

pit_nig <- function(y, p) {
  if (is.infinite(p[["c"]])) return(pit_normal(y, p[["theta"]], p[["sigma"]]))
  if (p[["sigma"]] > 0) return(pit_grid(y, p))
  x <- sort(y / p[["theta"]])
  l <- p[["c"]]^2
  a <- exp(2 * l + stats::pnorm(-sqrt(l / x) * (x + 1), log.p = TRUE))
  F <- pmax(stats::pnorm(sqrt(l / x) * (x - 1)) + a, 1e-300)
  S <- pmax(stats::pnorm(-sqrt(l / x) * (x - 1)) - a, 1e-300)
  if (p[["theta"]] > 0) list(F = F, S = S) else list(F = rev(S), S = rev(F))
}

# Écart entre fonctions caractéristiques avec le poids exp(-k |t|), pour l'accroissement centré et réduit par
# l'espérance et l'écart-type de la loi NIG estimée. Intégrale par la règle de Simpson
nig_ECF <- function(y, p, k = 1) {
  s <- sqrt(p[["sigma"]]^2 + p[["theta"]]^2 / p[["c"]]^2)
  w <- (y - p[["theta"]]) / s
  t <- seq(0, 40 / k, length.out = 801)
  u <- t / s
  phi <- if (is.infinite(p[["c"]])) exp(-t^2 / 2) else {
    c2 <- p[["c"]]^2
    exp(c2 * (1 - sqrt(1 - (2i * p[["theta"]] * u - p[["sigma"]]^2 * u^2) / c2)) - 1i * p[["theta"]] * u)
  }
  tw <- outer(t, w)
  f <- ((rowMeans(cos(tw)) - Re(phi))^2 + (rowMeans(sin(tw)) - Im(phi))^2) * exp(-k * t)
  2 * length(y) * t[2] / 3 * sum(f * c(1, rep(c(4, 2), 399), 4, 1))
}
