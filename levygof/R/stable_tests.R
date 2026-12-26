# Tests des processus strictement stables et du subordinateur stable. Un accroissement divisé par son échelle
# a la fonction caractéristique exp(-|t|^alpha (1 - i beta tan(pi alpha / 2) sgn(t))).
# alpha = 2 : limite brownienne du modèle, loi normale centrée de variance 2.

rstable <- function(n, alpha, beta) {
  v <- atan(beta * tan(pi * alpha / 2))
  u <- stats::runif(n, -pi / 2, pi / 2)
  e <- stats::rexp(n)
  sin(alpha * u + v) / (cos(v) * cos(u))^(1 / alpha) * (cos((1 - alpha) * u - v) / e)^((1 - alpha) / alpha)
}

# Intégrales sur t > 0 de exp(-i w t) g(t) / t, pour chaque w (lignes) et chaque fonction g (colonnes).
# Le chemin est tourné, t = u exp(-i r) pour w > 0 et u exp(i r) pour w < 0 : exp(-i w t) décroît alors sans
# osciller, même pour un w immense. L'intégrale en log(u) est calculée par la règle des trapèzes.
# phi : fonction caractéristique sur ce chemin
stable_integrals <- function(w, alpha, beta, g) {
  v <- atan(beta * tan(pi * alpha / 2))
  out <- matrix(0i, length(w), length(g))
  for (s in c(1, -1)) {
    side <- which(s * w > 0)
    if (length(side) == 0) next
    r <- min(pi / 4, (pi / 2 - s * v) / alpha / 2)
    lu <- seq(-40 / alpha, max(log(60 / sin(r)) - log(min(abs(w[side]))), 5), by = r / 4)
    t <- exp(lu - 1i * s * r)
    phi <- exp(-exp(alpha * (lu - 1i * s * r) - 1i * v) / cos(v))
    phi[is.nan(phi)] <- 0
    G <- r / 4 * vapply(g, function(f) f(t, phi), t)
    for (j in split(side, ceiling(seq_along(side) / 200))) {
      e <- exp(-1i * outer(w[j], t))
      e[is.nan(e)] <- 0
      out[j, ] <- e %*% G
    }
  }
  out
}

# Fonction de répartition, par la formule de Gil-Pelaez
pit_stable <- function(w, alpha, beta) {
  w <- sort(w)
  I <- Im(stable_integrals(w, alpha, beta, list(function(t, phi) 1 - phi))[, 1]) / pi
  list(F = pmin(pmax((w > 0) + I, 1e-12), 1), S = pmin(pmax((w < 0) - I, 1e-12), 1))
}

# Matsui et Takemura (2008), fonction caractéristique, réglage k = 2.5, étendu à beta différent de 0
stable_ECF <- function(w, alpha, beta, k = 2.5) {
  n <- length(w)
  double <- sum(vapply(w, function(x) sum(k / (k^2 + (x - w)^2)), 0))
  cross <- stable_integrals(w, alpha, beta, list(function(t, phi) t * phi * exp(-k * t)))
  square <- stats::integrate(function(t) exp(-2 * t^alpha - k * t), 0, Inf, rel.tol = 1e-10)$value
  2 / n * double - 4 * sum(Re(cross)) + 2 * n * square
}

# Yang (2012), test de l'énergie, exposant s = alpha / 3
stable_energy <- function(w, alpha, beta) {
  s <- alpha / 3
  n <- length(w)
  K <- 2 / pi * gamma(1 + s) * sin(pi * s / 2)
  E <- abs(w)^s + K * Re(stable_integrals(w, alpha, beta, list(function(t, phi) (1 - phi) * t^(-s))))
  double <- sum(vapply(w, function(x) sum(abs(x - w)^s), 0))
  2 * sum(E) - n * K / s * 2^(s / alpha) * gamma(1 - s / alpha) - double / n
}

# Maximum de vraisemblance. À la limite alpha = 2, la loi ajustée est la loi normale centrée
fit_stable <- function(d) {
  p <- suppressWarnings(levyfit::stable_mle(d))
  if (!anyNA(p)) return(p)
  if (!grepl("Brownian limit", attr(p, "message"))) stop(attr(p, "message"), call. = FALSE)
  c(alpha = 2, beta = 0, c = mean(d$dx^2 / d$dt) / 2)
}

fit_stable_sub <- function(d) {
  p <- suppressWarnings(levyfit::stable_mle(d, subordinator = TRUE))
  if (anyNA(p)) stop(attr(p, "message"), call. = FALSE)
  p
}

# Subordinateur stable : Barabesi et al. (2026). w : accroissements multipliés par A, où A > 0 est tel que
# la moyenne de exp(-w) vaut exp(-1). A et e fois la moyenne de w exp(-w) sont
# leurs estimateurs explicites de l'échelle et de alpha.
sub_standardize <- function(x) {
  f <- function(la) mean(exp(-exp(la) * x)) - exp(-1)
  exp(stats::uniroot(f, -log(range(x)[2:1]), tol = 1e-12, extendInt = "yes")$root) * x
}

# Accroissements ramenés à la loi de transformée de Laplace exp(-u^alpha)
laplace_scale <- function(y, p) y * (cos(pi * p[["alpha"]] / 2) / p[["c"]])^(1 / p[["alpha"]])

# Fonction de répartition de la loi de transformée de Laplace exp(-u^alpha), par une intégrale sur un angle
pit_sub <- function(w, alpha) {
  w <- sort(w)
  h <- min(0.1, (1 - alpha) / 2)
  z <- seq(-40, 40, by = h)
  q <- stats::plogis(-z)
  p <- pi * stats::plogis(z)
  lA <- log(sin((1 - alpha) * p)) + alpha / (1 - alpha) * log(sin(alpha * p)) - log(sin(pi * pmin(q, 1 - q))) / (1 - alpha)
  dp <- h * stats::plogis(z) * q
  g <- function(x) exp(lA - alpha / (1 - alpha) * log(x))
  list(F = pmax(vapply(w, function(x) sum(dp * exp(-g(x))), 0), 1e-300),
       S = pmax(vapply(w, function(x) sum(-dp * expm1(-g(x))), 0), 1e-300))
}

sub_BDMPP <- function(w) {
  e <- exp(-w)
  m <- vapply(1:3, function(r) mean(w^r * e), 0)
  y <- e * ((m[3] - 2 * m[2]) / m[1] + w * (1 - w))
  sqrt(length(w)) * (m[2] - m[1]) / sqrt(mean((y - mean(y))^2))
}

# Transformée de Laplace, avec le poids exp(-a u), a = 0.2. w : accroissements de transformée exp(-u^alpha)
sub_Laplace <- function(w, alpha, a = 0.2) {
  n <- length(w)
  lu <- seq(-40, log(60 / a), by = 0.05)
  u <- exp(lu)
  L <- vapply(u, function(u) mean(exp(-u * w)), 0)
  n * 0.05 * sum((L - exp(-u^alpha))^2 * exp(-a * u) * u)
}
