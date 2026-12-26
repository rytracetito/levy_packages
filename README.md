# levy_packages

R packages for degradation models based on Levy and time-scaled Levy processes.

| Package | Content | Status |
|---|---|---|
| `DegradSim` | Exact simulation of one or several trajectories of Levy processes (gamma, Wiener, inverse Gaussian, variance-gamma, Meixner, normal inverse Gaussian, stable-1/2, Cauchy, strictly stable, compound Poisson) and of time-scaled Levy processes X_t = Y_{A(t)} (all except compound Poisson), by the methods "RWA" and "Bridge" (bridges of `levyBridge`, for all except compound Poisson), plots and data, inspection schedules | In progress |
| `levyfit` | Maximum likelihood estimation for the gamma, Wiener, inverse Gaussian, variance-gamma, Meixner, normal inverse Gaussian, stable-1/2, Cauchy and strictly stable processes, from one or several trajectories inspected at regular or irregular times | In progress |
| `levyBridge` | Exact simulation of the bridges of the gamma, Wiener, inverse Gaussian, variance-gamma, Meixner, normal inverse Gaussian, stable-1/2, Cauchy and strictly stable processes, and resampling of trajectories observed at irregular times onto a regular grid (Grall-Maës, 2012); reconstructed increments for the tests | In progress |
| `levygof` | Goodness-of-fit tests for the gamma, Wiener, inverse Gaussian, variance-gamma, Meixner, stable-1/2, Cauchy, normal inverse Gaussian and strictly stable processes, from one or several trajectories inspected at regular or irregular times (estimation with `levyfit`, bridges with `levyBridge`, methods "Bridge", "ExtBridge" and "MultiBridge") | In progress |

## Installation

```r
remotes::install_github("rytracetito/levy_packages", subdir = "DegradSim")
remotes::install_github("rytracetito/levy_packages", subdir = "levyfit")
remotes::install_github("rytracetito/levy_packages", subdir = "levyBridge")
remotes::install_github("rytracetito/levy_packages", subdir = "levygof")
```

`DegradSim` also installs `levyfit` and `levyBridge`. Installed alone, `levyfit` or `levyBridge` do not install `DegradSim`, which the examples of their help pages use: install it as well.
