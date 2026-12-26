catalogue <- list(
  HGP     = c("HME1", "BE", "VGE", "KS", "CvM", "AD", "Watson"),
  HWP     = c("AD", "CvM", "SW", "Lilliefors", "JB", "DAgostinoPearson"),
  InvGaus = c("ABEV1", "ABEV2", "HK1", "HK2", "KS", "CvM", "AD", "VGE_ratio", "VGE_gamma", "BG"),
  VG      = c("KS", "CvM", "AD", "Watson"),
  Meixner = c("KS", "CvM", "AD", "Watson"),
  Stable12 = c("KS", "CvM", "AD", "KB", "LM"),
  Cauchy  = c("KS", "CvM", "AD", "GH", "Energy", "EEK"),
  NIG     = c("KS", "CvM", "AD", "ECF"),
  Stable  = c("KS", "CvM", "AD", "ECF", "Energy"),
  StableSub = c("KS", "CvM", "AD", "Laplace", "BDMPP")
)

# Processus croissants : un accroissement négatif ou nul est impossible sous H0
increasing_models <- c("HGP", "InvGaus", "Stable12", "StableSub")

#' Available goodness-of-fit tests
#'
#' Lists the tests that [gof.levy()] and [test_adequation()] can apply to
#' each model.
#'
#' @param model `NULL` (default) for all the models, or one model: `"HGP"`
#'   (gamma process), `"HWP"` (Wiener process), `"InvGaus"` (inverse Gaussian
#'   process), `"VG"` (variance-gamma process), `"Meixner"` (Meixner
#'   process), `"Stable12"` (stable-1/2 subordinator), `"Cauchy"` (Cauchy
#'   process), `"NIG"` (normal inverse Gaussian process), `"Stable"` (strictly
#'   stable process) or `"StableSub"` (stable subordinator). Upper or lower case does
#'   not matter.
#'
#' @return With `model = NULL`, a named list with one vector of test names
#'   per model; otherwise the vector of test names of this model.
#'
#' @section The tests:
#' **Common bootstrap.** For the Wiener, inverse Gaussian (all the tests
#' except BG), variance-gamma, Meixner, stable-1/2, Cauchy, NIG and stable
#' models, the tests of a same model use the same `B` bootstrap samples: each sample is simulated
#' and estimated once, and all the statistics are computed on it. The p-value
#' of each test has the same distribution as with a bootstrap of its own; the
#' computation is much faster when several tests are applied. The tests
#' HME1, BE, KS, CvM, AD and Watson of the gamma model each have their own
#' bootstrap, as in the package `gofgamma`.
#'
#' All the tests are tests of a composite hypothesis: the increments
#' \eqn{\Delta x_1, \dots, \Delta x_n} are i.i.d. with a distribution of the family of
#' the model, whose parameters are unknown and estimated on the sample.
#'
#' **Gamma process (`"HGP"`)**, increments \eqn{\Gamma(a \Delta, b)}:
#' * `"HME1"`: Henze, Meintanis and Ebner (2012), Laplace transform
#'   (statistic `gofgamma::HME1`, tuning parameter 1);
#' * `"BE"`: Betsch and Ebner (2019), characterization by a fixed point
#'   (same statistic as `gofgamma::BE`, tuning parameter 1, computed in a way
#'   that stays exact when some increments are very small);
#' * `"VGE"`: test of Villasenor and Gonzalez-Estrada (2015), ratio of two
#'   variance estimators (function `goft::gamma_test`), with a p-value by
#'   parametric bootstrap;
#' * `"KS"`, `"CvM"`, `"AD"`, `"Watson"`: Kolmogorov-Smirnov,
#'   Cramer-von Mises, Anderson-Darling and Watson (`gofgamma`).
#'
#' The tests HME1, BE, KS, CvM, AD and Watson repeat step by step the
#' functions `test.HME1()`, `test.BE()`, `test.KS()`, `test.CM()`,
#' `test.AD()` and `test.WA()` of the package `gofgamma`: the shape is
#' estimated by `gofgamma::gamma_est`, `B` samples of the gamma distribution
#' with this shape are drawn and estimated again, the critical value is the
#' one of `gofgamma::crit.values`, and H0 is rejected when the statistic
#' exceeds it. With the same random seed, the statistic, the critical value
#' and the decision are those of `gofgamma`. The bootstrap statistics are
#' also kept to give the p-value, the proportion of bootstrap statistics
#' larger than or equal to the observed one. One exception: when
#' \eqn{\ln(\bar{x}) - \overline{\ln x} > 17} (estimated shape below about
#' 0.05), `gofgamma::gamma_est` uses the rough approximation
#' \eqn{1 / (\ln(\bar{x}) - \overline{\ln x})}, which overestimates the shape
#' and makes the tests lose their power; the shape is then the maximum
#' likelihood estimate of [levyfit::gamma_mle()], for the data and for each
#' bootstrap sample.
#'
#' **Wiener process (`"HWP"`)**, increments
#' \eqn{\mathcal{N}(\mu \Delta, \sigma^2 \Delta)}: tests of normality with estimated
#' mean and variance.
#' * `"AD"`, `"CvM"` and `"Lilliefors"`: Anderson-Darling, Cramer-von
#'   Mises and Lilliefors statistics (package `nortest`). The Lilliefors test
#'   is the Kolmogorov-Smirnov test with estimated mean and variance: `"KS"`
#'   is also accepted for it, and the result is labelled `"Lilliefors"`;
#' * `"SW"`: Shapiro-Wilk statistic \eqn{W} (`stats::shapiro.test`), H0
#'   being rejected for small values of \eqn{W};
#' * `"JB"`: Jarque-Bera statistic (`tseries::jarque.bera.test`);
#' * `"DAgostinoPearson"`: D'Agostino-Pearson omnibus statistic \eqn{K^2},
#'   combining skewness and kurtosis (`fBasics::dagoTest`).
#'
#' The p-values of the six tests are computed by parametric bootstrap, with
#' the statistics of these packages: the mean and the standard deviation are
#' estimated, `B` normal samples with these parameters are drawn, and the
#' statistics are computed again on each one (the statistics standardize the
#' sample, so that the parameters are estimated again). The p-value is the
#' proportion of bootstrap statistics at least as extreme as the observed one
#' (plus one, divided by `B` plus one). The p-values given by the packages
#' themselves (approximations, or asymptotic chi-squared distributions for JB
#' and DAgostinoPearson) are not used.
#'
#' **Inverse Gaussian process (`"InvGaus"`)**, increments
#' \eqn{IG(\mu \Delta, \eta \Delta^2)}:
#' * `"ABEV1"`, `"ABEV2"`: Allison, Betsch, Ebner and Visagie (2022)
#'   (`gofIG`, tuning parameter 10, maximum likelihood), characterization of
#'   the distribution function (see below);
#' * `"HK1"`, `"HK2"`: Henze and Klar (2002) (`gofIG`), empirical Laplace
#'   transform (see below);
#' * `"KS"`, `"CvM"`, `"AD"`: Kolmogorov-Smirnov, Cramer-von Mises and
#'   Anderson-Darling (`gofIG`);
#' * `"VGE_ratio"`: Villasenor and Gonzalez-Estrada (2015), ratio of two
#'   variance estimators (statistic of `goft::ig_test`, method `"ratio"`;
#'   the absolute value of the standardized ratio is used, the test being
#'   two-sided);
#' * `"VGE_gamma"`: Villasenor and Gonzalez-Estrada (2015), transformation of
#'   the data to gamma variables of shape 1/2 and Anderson-Darling statistic
#'   (`goft::ig_test`, method `"transf"`);
#' * `"BG"`: Baringhaus and Gaigall (2015) (`gofIG`), independence test (see
#'   below). It is slow and is not applied by default: give `test = "BG"`.
#'
#' **Test BG.** For two independent positive variables \eqn{X_1} and
#' \eqn{X_2} with the same distribution (with finite moments
#' \eqn{E[X_1^2]} and \eqn{E[1/X_1]}), the variables
#' \eqn{Y = (X_1 + X_2)/2} and \eqn{Z = (1/X_1 + 1/X_2)/2 - 1/Y} are
#' independent if and only if this distribution is inverse Gaussian (a
#' characterization due to Khatri, recalled by Baringhaus and Gaigall, 2015,
#' Example 1.1 (3)). The test computes \eqn{Y} and \eqn{Z} for all the pairs
#' \eqn{(X_i, X_j)}, \eqn{i \neq j}, of the sample and measures their dependence
#' with the Hoeffding-Blum-Kiefer-Rosenblatt criterion (Baringhaus and
#' Gaigall, 2015, section 1); H0 is rejected for large values, and the p-value
#' is obtained by parametric bootstrap with the maximum likelihood estimators
#' (Baringhaus and Gaigall, 2015, sections 3 and 5). `gofIG` compares every pair with every other pair:
#' the cost grows as \eqn{n^4}, times \eqn{B + 1}. One statistic already takes
#' a few seconds for \eqn{n = 100}: use BG only with small samples, a few
#' dozen increments (a warning is given above 50 increments).
#'
#' **Tests ABEV1, ABEV2, HK1 and HK2.** Let \eqn{X_1, \dots, X_n} be the
#' sample, \eqn{IG(m, \lambda)} the inverse Gaussian distribution of mean \eqn{m} and
#' shape \eqn{\lambda}, \eqn{\hat m = \bar X} and
#' \eqn{\hat\lambda = 1 / \overline{(1/X - 1/\bar X)}} the maximum likelihood
#' estimators. The four tests use the scaled data
#' \eqn{Y_j = X_j / \hat m} and \eqn{\hat\varphi = \hat\lambda / \hat m}: under
#' H0, \eqn{Y_j} is close to \eqn{IG(1, \varphi)}, and the distribution of the
#' statistic only depends on \eqn{\varphi}. Each statistic is a weighted
#' \eqn{L^2} distance, H0 is rejected for large values, and the p-value is
#' obtained by parametric bootstrap: `B` samples of \eqn{IG(1, \hat\varphi)}
#' of size \eqn{n}, the statistic being computed again (with new estimates)
#' on each one. As in `gofIG`, the p-value is the proportion of bootstrap
#' statistics strictly larger than the observed one, and the column
#' `critical.value` is `NA`.
#'
#' * `"HK2"` compares the empirical Laplace transform
#'   \eqn{L_n(t) = \frac{1}{n} \sum_j e^{-t Y_j}} with the fitted one
#'   \eqn{L_{\hat\varphi}(t) = \exp(\hat\varphi (1 - \sqrt{1 + 2t/\hat\varphi}))}:
#'   \deqn{HK2 = n \int_0^\infty (L_n(t) - L_{\hat\varphi}(t))^2\, dt.}
#' * `"HK1"` uses the differential equation
#'   \eqn{L(t) + \sqrt{1 + 2t/\varphi}\, L'(t) = 0}, which characterizes the
#'   Laplace transform of \eqn{IG(1, \varphi)}; the statistic measures how
#'   far \eqn{L_n} is from satisfying it:
#'   \deqn{HK1 \propto n \int_0^\infty \left(L_n(t) + \sqrt{1 + 2t/\hat\varphi}\, L_n'(t)\right)^2 e^{-a t}\, dt,}
#'   with \eqn{a = 0}.
#' * `"ABEV1"` and `"ABEV2"` use a characterization of the distribution
#'   function: with the score
#'   \eqn{\tau(y) = -f'(y)/f(y) = \frac{1}{2}(\varphi + 3/y - \varphi/y^2)} of
#'   the density \eqn{f} of \eqn{IG(1, \varphi)}, a positive variable
#'   \eqn{Y} has this distribution if and only if
#'   \eqn{F(t) = E[\tau(Y) \min(Y, t)]} for all \eqn{t > 0}. With
#'   \eqn{F_n} the empirical distribution function,
#'   \deqn{ABEV = n \int_0^\infty \left(\frac{1}{n} \sum_j \hat\tau(Y_j) \min(Y_j, t) - F_n(t)\right)^2 w(t)\, dt,}
#'   with the weight \eqn{w(t) = e^{-a t}} for ABEV1 and
#'   \eqn{w(t) = e^{-a t^2}} for ABEV2, and \eqn{a = 10}.
#'
#' The four statistics are double sums over the sample, computed with R
#' loops: their cost grows as \eqn{n^2}, times \eqn{B + 1} for the bootstrap.
#' For \eqn{n = 300} and `B = 200`, one test takes about 8 seconds for HK2,
#' 2 minutes for ABEV1 and HK1, and 7 minutes for ABEV2. With many
#' increments (for instance the method `"ExtBridge"` of [gof.levy()]), prefer
#' HK2 or the other tests.
#'
#' **Variance-gamma (`"VG"`) and Meixner (`"Meixner"`) processes**:
#' `"KS"`, `"CvM"`, `"AD"` and `"Watson"`, the Kolmogorov-Smirnov,
#' Cramer-von Mises, Anderson-Darling and Watson statistics (Stephens,
#' 1986). The parameters are
#' estimated by maximum likelihood with the package `levyfit` (functions
#' [levyfit::vg_mle()] and [levyfit::meixner_mle()]); the distribution function is computed by
#' numerical integration of the density, and the p-value is obtained by
#' parametric bootstrap (Stute, Gonzalez Manteiga and Presedo Quindimil,
#' 1993). With a small sample, [levyfit::meixner_mle()] may give no estimate
#' (see the section Algorithm of its help): the test is then not computed,
#' with this message.
#'
#' The Wiener process is the limit of the variance-gamma process when
#' \eqn{\nu} tends to 0. On increments without jumps (for instance normal
#' increments), the likelihood of the VG model may increase without bound as
#' \eqn{\nu} tends to 0, and [levyfit::vg_mle()] gives no estimate. The VG
#' tests then use this limit: the fitted distribution is the normal
#' distribution of the maximum likelihood estimates (noted \eqn{\nu = 0}), the
#' bootstrap samples are drawn from it and each sample is fitted again with
#' the same rule. The column `message` then says "VG fitted at its Brownian
#' limit". Such data are compatible with a VG process whose \eqn{\nu} is close
#' to 0: no test can tell them apart from a Wiener process, so compare also
#' with the Wiener model (`"HWP"`).
#'
#' **Stable-1/2 subordinator (`"Stable12"`)**, whose increments follow the
#' one-sided Levy distribution of location 0 and scale
#' \eqn{\varsigma = c^2 \Delta^2}, the distribution of
#' \eqn{\varsigma / Z^2} with \eqn{Z \sim \mathcal{N}(0, 1)}. With the
#' maximum likelihood estimator
#' \eqn{\hat\varsigma = n / \sum_j (1 / \Delta x_j)}, that is
#' [levyfit::stable12_mle()], the tests use the scaled increments
#' \eqn{W_j = \Delta x_j / \hat\varsigma}:
#' * `"KS"`, `"CvM"`, `"AD"`: Kolmogorov-Smirnov, Cramer-von Mises and
#'   Anderson-Darling statistics with
#'   \eqn{F(w) = 2 (1 - \Phi(1 / \sqrt{w}))};
#' * `"KB"`: Kumari and Bhati (2024), ratio of two estimators of the scale.
#'   With \eqn{U_j = 1 / W_j}, \eqn{\mathrm{Cov}(U, \log U) = 2} under H0, and
#'   \deqn{KB = \sqrt{\frac{4 n}{\pi^2 - 4}}
#'   \left(\frac{2 \bar U}{\mathrm{Cov}_n(U, \log U)} - 1\right).}
#'   The test is two-sided: H0 is rejected for the small and for the large
#'   values. The p-value is twice the smaller of the two one-sided bootstrap
#'   p-values, and `critical.value` is `NA`;
#' * `"LM"`: Lukić and Milošević (2023), empirical Laplace transform. If
#'   \eqn{X}, \eqn{Y} and \eqn{Z} are independent with this distribution,
#'   \eqn{(X + Y) / 4} has the same distribution as \eqn{Z}. The statistic is
#'   \eqn{\sqrt{n}\, |R|}, with
#'   \deqn{R = \int_0^\infty \Big(\frac{1}{n} \sum_i e^{-t W_i}
#'   - \frac{1}{n^2} \sum_{i,j} e^{-t (W_i + W_j) / 4}\Big) e^{-t}\, t^{3/2}\, dt}
#'   (tuning parameter 1; the authors recommend a value between 0.5 and 1).
#'
#' These statistics do not change when the increments are multiplied by a
#' constant. The parametric bootstrap therefore draws samples of scale 1, whose
#' scale is estimated again. LM is a double sum over the sample: its cost
#' grows as \eqn{n^2}, times \eqn{B + 1}.
#'
#' **Cauchy process (`"Cauchy"`)**, whose increments follow the Cauchy
#' distribution of location 0 and scale \eqn{\gamma \Delta}. The scale is
#' estimated by maximum likelihood ([levyfit::cauchy_mle()]), and the tests use
#' the increments \eqn{W_1, \dots, W_n} divided by this estimate. The location is
#' known, equal to 0: except for EEK, it is not estimated, unlike in the
#' articles below, whose tables of critical values therefore do not apply. H0
#' is rejected for the large values of each statistic.
#' * `"KS"`, `"CvM"`, `"AD"`: Kolmogorov-Smirnov, Cramer-von Mises and
#'   Anderson-Darling statistics;
#' * `"GH"`: Gürtler and Henze (2000), distance between the empirical
#'   characteristic function \eqn{\varphi_n} of the \eqn{W_j} and the one of the
#'   Cauchy distribution,
#'   \deqn{GH = n \int_{-\infty}^{\infty} \big|\varphi_n(t) - e^{-|t|}\big|^2 e^{-5 |t|}\, dt}
#'   (tuning parameter 5, the choice of Ebner, Eid and Klar, 2024);
#' * `"Energy"`: Yang (2012), energy distance. With \eqn{X} and \eqn{X'}
#'   independent standard Cauchy variables and \eqn{s = 1/3},
#'   \deqn{Energy = n \Big(\frac{2}{n} \sum_j E|W_j - X|^s - E|X - X'|^s
#'   - \frac{1}{n^2} \sum_{j,k} |W_j - W_k|^s\Big),}
#'   the expectations being explicit (the author recommends an exponent close to
#'   one third of the stability index, which is 1 for the Cauchy distribution);
#' * `"EEK"`: Ebner, Eid and Klar (2024), characterization of the Cauchy
#'   distribution,
#'   \deqn{EEK = n \int_{-\infty}^{\infty} \Big|\frac{1}{n} \sum_j
#'   \Big(i t - \frac{2 Z_j}{1 + Z_j^2}\Big) e^{i t Z_j}\Big|^2 e^{-3 |t|}\, dt}
#'   (tuning parameter 3, recommended by the authors). As in the article,
#'   \eqn{Z_j} is the increment standardized by the maximum likelihood
#'   estimates of the location and of the scale: with the location fixed at 0,
#'   the test loses most of its power against symmetric distributions.
#'
#' The tests are complementary. KS, CvM and AD have little power against
#' symmetric distributions, such as the normal distribution, for which GH,
#' Energy and EEK are much better. EEK cannot detect a Cauchy distribution whose
#' location is not 0, which the five other tests detect.
#'
#' As for the stable-1/2 model, the statistics do not depend on the scale and
#' the parametric bootstrap draws samples of scale 1, whose scale is estimated
#' again. GH, Energy and EEK are double sums: their cost grows as \eqn{n^2},
#' times \eqn{B + 1}.
#'
#' **NIG process (`"NIG"`)**, \eqn{X_t = \theta S_t + \sigma W_{S_t}}, where
#' \eqn{S} is an inverse Gaussian process of parameter \eqn{c} (see
#' [levyfit::nig_mle()], which estimates \eqn{c}, \eqn{\theta} and
#' \eqn{\sigma} by maximum likelihood).
#' * `"KS"`, `"CvM"`, `"AD"`: the distribution function is computed by numerical
#'   integration of the density;
#' * `"ECF"`: distance between the empirical characteristic function
#'   \eqn{\varphi_n} of the increments \eqn{W_j}, centered and scaled by the
#'   mean and the standard deviation of the fitted NIG distribution, and the
#'   characteristic function \eqn{\varphi} of this distribution,
#'   \deqn{ECF = n \int_{-\infty}^{\infty} \big|\varphi_n(t) - \varphi(t)\big|^2 e^{-|t|}\, dt.}
#'   This is the principle of the test of Matsui and Takemura (2008) for the
#'   stable distributions, applied here to the NIG distribution. No article
#'   studies this extension.
#'
#' The normal distribution (\eqn{c \to \infty}) and the inverse Gaussian
#' distribution (\eqn{\sigma \to 0}) are limits of the NIG distribution. When
#' the likelihood increases towards one of them, the fitted distribution is this
#' limit, the column `message` says it, and the bridge is the one of the limit
#' process. Wiener or inverse Gaussian data are thus compatible with the NIG
#' model. More generally the NIG distribution is very flexible: the tests have
#' little power against some other distributions, such as the gamma distribution
#' of shape 2 or the Laplace distribution.
#'
#' **Strictly stable process (`"Stable"`)**, with the parameters \eqn{\alpha},
#' \eqn{\beta} and \eqn{c} of [levyfit::stable_mle()], estimated by maximum
#' likelihood. The tests use the increments \eqn{W_j} divided by
#' \eqn{(c \Delta)^{1 / \alpha}}, whose characteristic function is
#' \eqn{\varphi(t) = \exp(-|t|^\alpha (1 - i \beta \tan(\pi \alpha / 2)\, \mathrm{sgn}(t)))}.
#' * `"KS"`, `"CvM"`, `"AD"`: the distribution function is computed by numerical
#'   inversion of the characteristic function;
#' * `"ECF"`: Matsui and Takemura (2008), extended here to
#'   \eqn{\beta \ne 0}, which the article does not study,
#'   \deqn{ECF = n \int_{-\infty}^{\infty} \big|\varphi_n(t) - \varphi(t)\big|^2 e^{-2.5 |t|}\, dt.}
#'   With the larger parameter 5, the test loses its power against light tails;
#' * `"Energy"`: Yang (2012), energy distance. With \eqn{X} and \eqn{X'}
#'   independent of the fitted distribution and \eqn{s = \alpha / 3}, the
#'   exponent recommended by the author,
#'   \deqn{Energy = n \Big(\frac{2}{n} \sum_j E|W_j - X|^s - E|X - X'|^s
#'   - \frac{1}{n^2} \sum_{j,k} |W_j - W_k|^s\Big).}
#'
#' When the likelihood increases towards \eqn{\alpha = 2}, the fitted
#' distribution is the centered normal distribution, limit of the model: Wiener
#' data without drift are compatible with the stable model.
#'
#' **Stable subordinator (`"StableSub"`)**: strictly stable process with
#' \eqn{\alpha < 1} and \eqn{\beta = 1}, which is increasing. The parameters
#' are estimated by [levyfit::stable_mle()] with `subordinator = TRUE`. The
#' tests use the increments \eqn{W_j} multiplied by
#' \eqn{(\cos(\pi \alpha / 2) / (c \Delta))^{1 / \alpha}}, whose Laplace
#' transform is \eqn{e^{-u^\alpha}}.
#' * `"KS"`, `"CvM"`, `"AD"`: the distribution function is computed as an
#'   integral over an angle;
#' * `"Laplace"`: distance between the empirical Laplace transform \eqn{L_n} of
#'   the \eqn{W_j} and the theoretical one, a statistic of the form studied by
#'   Meintanis and Swanepoel (2007),
#'   \deqn{Laplace = n \int_0^{\infty} \big(L_n(u) - e^{-u^\alpha}\big)^2 e^{-0.2 u}\, du;}
#' * `"BDMPP"`: Barabesi, Di Noia, Marcheselli, Pisani and Pratelli (2026).
#'   With \eqn{A} such that the mean of \eqn{e^{-A \Delta X_j}} is \eqn{e^{-1}},
#'   \eqn{Y_j = A \Delta X_j} and \eqn{m_r} the mean of \eqn{Y_j^r e^{-Y_j}},
#'   \deqn{BDMPP = \frac{\sqrt{n}\, (m_2 - m_1)}{s},}
#'   where \eqn{s} is the empirical standard deviation of the
#'   \eqn{e^{-Y_j} \big((m_3 - 2 m_2) / m_1 + Y_j (1 - Y_j)\big)}. The test is
#'   two-sided, as KB: `critical.value` is `NA`.
#'
#' The stable models are slow: the maximum likelihood estimation is done again on
#' each bootstrap sample. For \eqn{n = 100} and `B = 200`, count about 2
#' minutes for the stable process, 1 to 6 minutes for the stable subordinator
#' (the slowest when \eqn{\alpha} is close to 1) and a few seconds for the NIG
#' process.
#'
#' @references
#' **Gamma distribution**
#'
#' Henze, N., Meintanis, S. G. and Ebner, B. (2012). Goodness-of-fit tests
#' for the Gamma distribution based on the empirical Laplace transform.
#' *Communications in Statistics - Theory and Methods*, 41(9), 1543-1556.
#' \doi{10.1080/03610926.2010.542851} (tests HME1, KS, CvM, AD and Watson of
#' `gofgamma`)
#'
#' Betsch, S. and Ebner, B. (2019). A new characterization of the Gamma
#' distribution and associated goodness of fit tests. *Metrika*, 82(7),
#' 779-806. \doi{10.1007/s00184-019-00708-7} (test BE)
#'
#' Villasenor, J. A. and Gonzalez-Estrada, E. (2015). A variance ratio test of
#' fit for Gamma distributions. *Statistics and Probability Letters*, 96,
#' 281-286. \doi{10.1016/j.spl.2014.10.001} (test VGE)
#'
#' **Normal distribution (Wiener process)**
#'
#' Shapiro, S. S. and Wilk, M. B. (1965). An analysis of variance test for
#' normality (complete samples). *Biometrika*, 52(3-4), 591-611.
#' \doi{10.1093/biomet/52.3-4.591} (test SW)
#'
#' Royston, P. (1995). Remark AS R94: A remark on Algorithm AS 181: The W test
#' for normality. *Applied Statistics*, 44, 547-551. \doi{10.2307/2986146}
#' (computation of the test SW in `stats::shapiro.test`)
#'
#' Lilliefors, H. W. (1967). On the Kolmogorov-Smirnov test for normality with
#' mean and variance unknown. *Journal of the American Statistical
#' Association*, 62(318), 399-402. \doi{10.1080/01621459.1967.10482916}
#' (test Lilliefors)
#'
#' Stephens, M. A. (1986). Tests based on EDF statistics. In D'Agostino, R. B.
#' and Stephens, M. A. (eds.), *Goodness-of-Fit Techniques*, Marcel Dekker,
#' New York. (statistics AD and CvM with estimated parameters, and the EDF
#' statistics of the VG and Meixner tests)
#'
#' Jarque, C. M. and Bera, A. K. (1987). A test for normality of observations
#' and regression residuals. *International Statistical Review*, 55(2),
#' 163-172. \doi{10.2307/1403192} (test JB)
#'
#' D'Agostino, R. B. and Pearson, E. S. (1973). Tests for departure from
#' normality. Empirical results for the distributions of \eqn{b_2} and
#' \eqn{\sqrt{b_1}}. *Biometrika*, 60(3), 613-622.
#' \doi{10.1093/biomet/60.3.613} (test DAgostinoPearson)
#'
#' **Inverse Gaussian distribution**
#'
#' Allison, J. S., Betsch, S., Ebner, B. and Visagie, I. J. H. (2022). On
#' testing the adequacy of the inverse Gaussian distribution. *Mathematics*,
#' 10(3), 350. \doi{10.3390/math10030350} (tests ABEV1,
#' ABEV2, KS, CvM and AD of `gofIG`)
#'
#' Henze, N. and Klar, B. (2002). Goodness-of-fit tests for the inverse
#' Gaussian distribution based on the empirical Laplace transform. *Annals of
#' the Institute of Statistical Mathematics*, 54(2), 425-444.
#' \doi{10.1023/A:1022442506681} (tests HK1 and HK2)
#'
#' Villasenor, J. A. and Gonzalez-Estrada, E. (2015). Tests of fit for
#' inverse Gaussian distributions. *Statistics and Probability Letters*, 105,
#' 189-194. \doi{10.1016/j.spl.2015.06.017} (tests VGE_ratio and VGE_gamma)
#'
#' Baringhaus, L. and Gaigall, D. (2015). On an independence test approach to
#' the goodness-of-fit problem. *Journal of Multivariate Analysis*, 140,
#' 193-208. \doi{10.1016/j.jmva.2015.05.013} (test BG)
#'
#' **EDF statistics and parametric bootstrap (VG and Meixner)**
#'
#' Anderson, T. W. and Darling, D. A. (1954). A test of goodness of fit.
#' *Journal of the American Statistical Association*, 49, 765-769.
#'
#' Watson, G. S. (1961). Goodness-of-fit tests on a circle. *Biometrika*,
#' 48(1-2), 109-114.
#'
#' Stute, W., Gonzalez Manteiga, W. and Presedo Quindimil, M. (1993).
#' Bootstrap based goodness-of-fit-tests. *Metrika*, 40, 243-256.
#'
#' **One-sided Levy distribution (stable-1/2 subordinator)**
#'
#' Kumari, A. and Bhati, D. (2024). Goodness-of-fit test for the one-sided
#' Lévy distribution. *Journal of Applied Statistics*, 51(10), 1961-1975.
#' (test KB)
#'
#' Lukić, Ž. and Milošević, B. (2023). Characterization-based approach for
#' construction of goodness-of-fit test for Lévy distribution. *Statistics*,
#' 57(5), 1087-1116. (test LM)
#'
#' **Cauchy distribution**
#'
#' Gürtler, N. and Henze, N. (2000). Goodness-of-fit tests for the Cauchy
#' distribution based on the empirical characteristic function. *Annals of the
#' Institute of Statistical Mathematics*, 52(2), 267-286. (test GH)
#'
#' Yang, G. (2012). *The energy goodness-of-fit test for univariate stable
#' distributions*. PhD thesis, Bowling Green State University. (test Energy)
#'
#' Ebner, B., Eid, L. and Klar, B. (2024). Cauchy or not Cauchy? New
#' goodness-of-fit tests for the Cauchy distribution. *Statistical Papers*,
#' 65(1), 45-78. \doi{10.1007/s00362-022-01382-0} (test EEK)
#'
#' **Stable and normal inverse Gaussian distributions**
#'
#' Matsui, M. and Takemura, A. (2008). Goodness-of-fit tests for symmetric
#' stable distributions: empirical characteristic function approach. *Test*,
#' 17(3), 546-566. (principle of the tests ECF)
#'
#' Yang, G. (2012), cited above. (test Energy)
#'
#' Barabesi, L., Di Noia, A., Marcheselli, M., Pisani, C. and Pratelli, L.
#' (2026). Estimation and goodness-of-fit testing for non-negative random
#' variables with explicit Laplace transform. *Statistica Sinica*, 36(3),
#' 1367-1388. (test BDMPP)
#'
#' Meintanis, S. G. and Swanepoel, J. (2007). Bootstrap goodness-of-fit tests
#' with estimated parameters based on empirical transforms. *Statistics and
#' Probability Letters*, 77(10), 1004-1013. \doi{10.1016/j.spl.2007.01.014}
#' (test Laplace, and bootstrap of the tests ECF)
#'
#' @seealso [gof.levy()], [test_adequation()]
#'
#' @examples
#' # All the models and their tests
#' tests_disponibles()
#'
#' # The tests of one model (upper or lower case)
#' tests_disponibles("HGP")
#' tests_disponibles("meixner")
#' tests_disponibles("Stable12")
#' tests_disponibles("Cauchy")
#' tests_disponibles("NIG")
#' tests_disponibles("StableSub")
#' @export
tests_disponibles <- function(model = NULL) {
  if (is.null(model)) return(catalogue)
  catalogue[[model_name(model)]]
}

model_name <- function(model) {
  if (!is.character(model) || length(model) != 1 || is.na(model)) stop("model must be a character string", call. = FALSE)
  k <- match(tolower(model), tolower(names(catalogue)))
  if (is.na(k)) stop("unknown model '", model, "'; available models: ", paste(names(catalogue), collapse = ", "), call. = FALSE)
  names(catalogue)[k]
}

# Autres noms acceptés : pour la loi normale, le test de Kolmogorov-Smirnov à moyenne et variance estimées
# est le test de Lilliefors
aliases <- list(HWP = c(KS = "Lilliefors"))

test_names <- function(test, model) {
  dispo <- catalogue[[model]]
  if (is.null(test)) return(setdiff(dispo, "BG"))
  if (!is.character(test) || length(test) == 0 || anyNA(test)) stop("test must be a vector of test names", call. = FALSE)
  al <- aliases[[model]]
  if (!is.null(al)) {
    i <- match(tolower(test), tolower(names(al)))
    test[!is.na(i)] <- al[i[!is.na(i)]]
  }
  k <- match(tolower(test), tolower(dispo))
  if (anyNA(k)) {
    stop("unknown test for the model ", model, ": ", paste(test[is.na(k)], collapse = ", "),
         "; available tests: ", paste(dispo, collapse = ", "), call. = FALSE)
  }
  unique(dispo[k])
}

check_alpha_B <- function(alpha, B) {
  if (!is.numeric(alpha) || length(alpha) != 1 || is.na(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a number strictly between 0 and 1", call. = FALSE)
  }
  if (!is.numeric(B) || length(B) != 1 || is.na(B) || B < 1 || B != round(B)) {
    stop("B must be an integer greater than or equal to 1", call. = FALSE)
  }
}
