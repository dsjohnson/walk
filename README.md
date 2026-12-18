
<!-- README.md is generated from README.Rmd. Please edit that file -->

# walk: Model Animal Movement With Continuous-Time Markov Chains

<p align="center">
  <img src="logo/walk_logo.png" height="250" align="middle"/> 
  &nbsp; &nbsp; &nbsp; &nbsp;
  <img src="logo/noaa_fisheries.png" height="175" align="middle"/>
</p>

<!-- badges: start -->

[![walk status badge](https://dsjohnson.r-universe.dev/badges/walk)](https://dsjohnson.r-universe.dev/walk) [![License: CC0](https://img.shields.io/badge/License-CC0_1.0-lightgrey.svg)](https://creativecommons.org/publicdomain/zero/1.0/) <!-- badges: end -->

`walk` fits continuous-time Markov chain (CTMC) animal movement and space-use models directly to noisy animal telemetry data (GPS or Argos) over gridded `terra::SpatRaster` landscapes. Rather than relying on track imputation or discrete-time approximations, `walk` formulates the CTMC on the raster graph as a sparse hidden Markov model (HMM) and evaluates the exact continuous-time likelihood in C++.

## Key Features

- **Direct telemetry error integration:** Converts `ctmm` telemetry objects (`proc_telem()`) or `langevinSSM` data (`proc_Langevin()`) into sparse cell-level observation likelihoods by integrating bivariate normal error ellipses over raster cells in C++.
- **Hard spatial barriers:** Accounts for complex movement barriers (e.g., islands, coastlines, fenced boundaries) by excluding masked cells (`set_barrier_mask()`) from the CTMC state space.
- **Three movement rate parameterizations (`ctmc_control()`):**
  - **`form = "logistic"` (Reversible Barker process):** Transition rates $q_{ij} = \lambda_i \, \mathrm{logistic}((x_j - x_i)^\top \beta)$ yield an exact, closed-form limiting utilization distribution $u_i \propto \exp(x_i^\top \beta) / \lambda_i$ (`lim_ud_logistic()`, `get_lim_ud()`), directly connecting fine-scale movement to resource selection and predictive space use.
  - **`form = "mult"` (Multiplicative residency × movement):** General CTMC rates $q_{ij} = r_i \, m_{ij}$ (or normalized transition probabilities $r_i \, m_{ij} / \sum_{k \in N_i} m_{ik}$ with `norm = TRUE`), supporting `"log"`, `"soft_plus"`, and bounded `"logit"` links.
  - **`form = "sde"` (Discretized Langevin diffusion):** Grid approximation to Langevin diffusion with hard-plus or smooth soft-plus (`sde_a`) drift along habitat gradients.
- **Fast C++ inference & smoothing:** Exact forward-mode analytic gradients (`ctmc_n2ll_grad()`) with step-adaptive uniformization, joint multi-individual/multi-segment fitting (`fit_ctmc()`), and sparse forward-backward trajectory reconstruction (`predict_ctmc()`) with OpenMP support.

## Installation

### R-Universe (Recommended)

Pre-compiled binaries for Windows and macOS (alongside required dependencies) can be installed directly from R-Universe:

``` r
install.packages(
  "walk",
  repos = c(
    "[https://dsjohnson.r-universe.dev](https://dsjohnson.r-universe.dev)",
    "[https://bmcclintock.r-universe.dev](https://bmcclintock.r-universe.dev)",
    "[https://cloud.r-project.org](https://cloud.r-project.org)"
  )
)
```

To compile from source via R-Universe (requires a C++ toolchain such as Rtools on Windows or Xcode Command Line Tools on macOS):

``` r
install.packages(
  "walk",
  type  = "source",
  repos = c(
    "[https://dsjohnson.r-universe.dev](https://dsjohnson.r-universe.dev)",
    "[https://bmcclintock.r-universe.dev](https://bmcclintock.r-universe.dev)",
    "[https://cloud.r-project.org](https://cloud.r-project.org)"
  )
)
```

### GitHub

To install the development version from the `walk/` package subdirectory on GitHub (requires a C++ compiler):

``` r
# install.packages("remotes")
remotes::install_github("dsjohnson/walk/walk")
```

## Worked Example: Simulated Movement Around a Barrier

The example below demonstrates a complete `walk` analysis: building a covariate landscape with an impassable barrier, simulating noisy GPS tracks for multiple individuals from a reversible logistic CTMC, fitting the joint HMM, recovering the limiting utilization distribution (UD), and reconstructing continuous-time movement paths.

### 1. Create a Habitat Landscape and Barrier Mask

We construct a projected $1 \times 1\text{ km}$ raster grid ($50\text{ m}$ cells, UTM Zone 4N) with two standardized spatial covariates—`forage` (driving directional movement preference) and `roughness` (driving local residency time)—separated by an impassable central island polygon masked with `set_barrier_mask()`.

``` r
library(walk)
library(terra)
library(sf)
library(ctmm)
library(ggplot2)

set.seed(2026)

# 20 x 20 grid at 50 m resolution in projected meter coordinates (UTM Zone 4N)
tmpl <- terra::rast(
  nrows = 20, ncols = 20,
  xmin  = 500000, xmax = 501000,
  ymin  = 2300000, ymax = 2301000,
  crs   = "EPSG:32604"
)
xy <- terra::crds(tmpl)
cx <- (xy[, 1] - 500500) / 250
cy <- (xy[, 2] - 2300500) / 250

# Two habitat layers: two high-forage basins + spatially varying terrain roughness
forage_raw <- exp(-0.6 * ((cx + 0.7)^2 + (cy - 0.5)^2)) +
              0.8 * exp(-0.7 * ((cx - 0.8)^2 + (cy + 0.6)^2)) -
              0.25 * (cx^2 + cy^2)
rough_raw  <- sin(1.3 * cx) * cos(1.1 * cy) + 0.3 * cx

r_forage <- r_rough <- tmpl
terra::values(r_forage) <- forage_raw
terra::values(r_rough)  <- rough_raw

hab_rast <- c(raster_z(r_forage), raster_z(r_rough))
names(hab_rast) <- c("forage", "roughness")

# Mask an impassable 100 m x 300 m central island between the two forage basins
island_coords <- rbind(
  c(500450, 2300350),
  c(500550, 2300350),
  c(500550, 2300650),
  c(500450, 2300650),
  c(500450, 2300350)
)
island_sf <- sf::st_sf(
  id       = 1L,
  geometry = sf::st_sfc(sf::st_polygon(list(island_coords)), crs = 32604)
)

hab_masked <- set_barrier_mask(hab_rast, island_sf, overlap = 0.5)
```

### 2. Simulate Continuous-Time Tracks and Process Telemetry

Under the reversible `"logistic"` model with a log residency link:

$$q_{ij} = \frac{\exp(\alpha_0 + \alpha_1 \, \text{roughness}_i)}{1 + \exp\!\big(-\beta_1 (\text{forage}_j - \text{forage}_i)\big)}, \qquad u_i \propto \exp(\beta_1 \, \text{forage}_i - \alpha_1 \, \text{roughness}_i).$$

Positive $\beta_1$ directs movement up gradients of `forage`, while negative $\alpha_1$ slows movement (increases residence time) in high-`roughness` cells. We extract the exact generator $\mathbf{Q}$ and stationary UD from `walk`, simulate continuous-time trajectories for three animals sampled every 30 minutes over 60 hours, add bivariate normal GPS error, and build the `walk_ddl` design object via `proc_telem()` and `make_walk_data()`.

``` r
true_par <- list(beta_q_r = c(0.7, -0.4), beta_q_m = 1.1)

ctrl <- ctmc_control(
  form  = "logistic",
  q_r   = ctmc_model(~ roughness, link = "log"),
  q_m   = ctmc_model(~ forage),
  delta = "stationary"
)

# Extract the true rate matrix Q and stationary UD on the masked landscape
admissible <- which(!is.na(terra::values(hab_masked[[1]], mat = FALSE)))
init_proc <- list(
  L = Matrix::sparseMatrix(
    i = 1:2, j = admissible[1:2], x = 1,
    dims = c(2, terra::ncell(hab_masked))
  ),
  times = data.frame(obs = 1:2, id = "init", seg = 1L, timestamp = c(0, 1), dt = c(0, 1))
)
init_ddl <- make_walk_data(init_proc, hab_masked, rast_mask = hab_masked[[1]], directions = "rook")
sim_spec <- fit_ctmc(init_ddl, model_parameters = ctrl, start = true_par, fit = FALSE, hessian = FALSE)

Q_true  <- get_Q(sim_spec)
ud_true <- get_lim_ud(sim_spec)

# Exact Gillespie simulator for a continuous-time Markov chain
sim_ctmc_track <- function(Q, cells_df, ud_prob, t_obs, id) {
  Q_off <- as.matrix(Q)
  rates <- -diag(Q_off)
  diag(Q_off) <- 0

  state  <- sample.int(nrow(Q_off), 1L, prob = ud_prob)
  t_next <- t_obs[1] + stats::rexp(1L, rates[state])
  states <- integer(length(t_obs))

  for (k in seq_along(t_obs)) {
    while (t_next <= t_obs[k]) {
      state  <- sample.int(nrow(Q_off), 1L, prob = Q_off[state, ])
      t_next <- t_next + stats::rexp(1L, rates[state])
    }
    states[k] <- state
  }

  data.frame(
    id        = id,
    timestamp = as.POSIXct("2026-06-01 00:00:00", tz = "UTC") + t_obs * 3600,
    x_true    = cells_df$x[states],
    y_true    = cells_df$y[states]
  )
}

t_obs <- seq(0, 60, by = 0.5)
tracks_true <- do.call(rbind, lapply(c("tag_1", "tag_2", "tag_3"), function(id) {
  sim_ctmc_track(Q_true, ud_true, ud_true$ud, t_obs, id = id)
}))

# Add GPS observation error (~18-32 m SD per coordinate at 10 m RMS UERE)
n_tot    <- nrow(tracks_true)
hdop     <- stats::runif(n_tot, min = 2.5, max = 4.5)
sigma_xy <- hdop * 10 / sqrt(2)

ext_v <- as.vector(terra::ext(hab_masked))
x_obs <- pmin(pmax(tracks_true$x_true + stats::rnorm(n_tot, 0, sigma_xy), ext_v[["xmin"]] + 5), ext_v[["xmax"]] - 5)
y_obs <- pmin(pmax(tracks_true$y_true + stats::rnorm(n_tot, 0, sigma_xy), ext_v[["ymin"]] + 5), ext_v[["ymax"]] - 5)

ll <- terra::crds(
  terra::project(terra::vect(cbind(x_obs, y_obs), crs = terra::crs(hab_masked)), "EPSG:4326")
)

telem_df <- data.frame(
  individual.local.identifier = tracks_true$id,
  timestamp                   = tracks_true$timestamp,
  location.long               = ll[, 1],
  location.lat                = ll[, 2],
  HDOP                        = hdop
)

# Convert to ctmm telemetry, integrate cell error likelihoods, and build walk design data
telem <- ctmm::as.telemetry(telem_df, projection = terra::crs(hab_masked, proj = TRUE))
ctmm::uere(telem) <- 10

proc      <- proc_telem(telem, cell_data = hab_masked, time_unit = "hours")
walk_data <- make_walk_data(proc, cell_data = hab_masked, rast_mask = hab_masked[[1]], directions = "rook")
walk_data
#> CTMC walk design data (walk_ddl)
#>   Observations : 363 (3 individuals, 3 segments)
#>   Habitat      : 388 cells, 1456 directed edges (rook)
#>   Cell covs    : forage, roughness

plot(walk_data, col = "forage") +
  ggtitle("Forage covariate, island barrier, and likelihood-weighted telemetry")
```

<img src="figures/README-simulate-and-prep-1.png" alt="" width="100%" style="display: block; margin: auto;" />

### 3. Fit the Joint CTMC Movement Model

`fit_ctmc()` jointly optimizes the shared movement and residency parameters across all individuals using the exact forward-mode analytic gradient and computes the Hessian-based variance-covariance matrix. Standard extractor methods (`summary()`, `coef()`, `vcov()`, `confint()`, `logLik()`, `AIC()`) are provided.

``` r
fit <- fit_ctmc(walk_data, model_parameters = ctrl)
summary(fit)
#> Summary of CTMC movement model fit (form = "logistic")
#>   Observations : 363 (3 individuals, 3 segments)
#>   Segment size : min = 121, median = 121, max = 121
#>   Habitat      : 388 cells, 1456 directed edges
#>   Residency    : ~roughness  [link = "log"]
#>   Movement     : ~forage  [link = "logistic"]
#>   Options      : delta = stationary, norm = FALSE, clip = 0
#>   Convergence  : 0 (converged)
#>   Fit criteria : logLik = -1071.6714 (df = 3), AIC = 2149.3429, BIC = 2161.0261
#> 
#> Residency parameters (q_r):
#>             Estimate Std. Error    2.5 %   97.5 % z value Pr(>|z|)    
#> (Intercept)  0.62567    0.09234  0.44468  0.80666   6.775 1.24e-11 ***
#> roughness   -0.38419    0.09836 -0.57698 -0.19140  -3.906 9.39e-05 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Movement parameters (q_m):
#>        Estimate Std. Error  2.5 % 97.5 % z value Pr(>|z|)    
#> forage   1.9253     0.4101 1.1216 2.7290   4.695 2.66e-06 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# Compare true simulation parameters against MLEs and 95% Wald confidence intervals
round(
  cbind(
    True     = c(true_par$beta_q_r, true_par$beta_q_m),
    Estimate = coef(fit),
    confint(fit)
  ),
  digits = 3
)
#>                 True Estimate  2.5 % 97.5 %
#> q_r:(Intercept)  0.7    0.626  0.445  0.807
#> q_r:roughness   -0.4   -0.384 -0.577 -0.191
#> q_m:forage       1.1    1.925  1.122  2.729
```

### 4. Limiting Utilization Distribution and Residence Time

`get_lim_ud()` computes the predictive stationary utilization distribution (using the closed-form solution automatically for symmetric `"logistic"` models, or sparse LU deflation for general models) along with optional highest probability density (HPD) regions.

``` r
ud <- get_lim_ud(fit, hpd = c(0.5, 0.95))
ud
#> CTMC limiting utilization distribution (388 cells)
#>   UD range : [6.823e-06, 0.02193]  (median = 0.0005891, sum = 1)
#>   HPD cols : hpd_50 (35 cells), hpd_95 (174 cells)
#> 
#>   cell cellx      x       y        ud hpd_50 hpd_95
#> 1    1     1 500025 2300975 9.396e-06     NA     NA
#> 2    2     2 500075 2300975 1.869e-05     NA     NA
#> 3    3     3 500125 2300975 3.483e-05     NA     NA
#> 4    4     4 500175 2300975 6.001e-05     NA     NA
#> 5    5     5 500225 2300975 9.439e-05     NA     NA
#> 6    6     6 500275 2300975 1.340e-04     NA     NA
#> # ... with 382 more rows

# Bhattacharyya similarity (1 = identical distributions) between true and estimated UDs
r_ud_true <- r_ud_hat <- hab_masked[[1]]
v_true <- v_hat <- rep(NA_real_, terra::ncell(hab_masked))
v_true[ud_true$cell] <- ud_true$ud
v_hat[ud$cell]       <- ud$ud
terra::values(r_ud_true) <- v_true
terra::values(r_ud_hat)  <- v_hat

bc_similarity <- bc_raster(r_ud_true, r_ud_hat)
round(bc_similarity, 4)
#> [1] 0.9655

plot(fit, what = "ud") +
  ggtitle("Estimated limiting utilization distribution")
```

<img src="figures/README-plot-ud-1.png" alt="" width="100%" style="display: block; margin: auto;" />

`plot.ctmc_fit()` can also map expected cell residence times ($-1 / Q_{ii}$) or total cell leaving rates ($-Q_{ii}$):

``` r
plot(fit, what = "residence") +
  ggtitle("Expected cell residence time (hours)")
```

<img src="figures/README-plot-residence-1.png" alt="" width="100%" style="display: block; margin: auto;" />

### 5. Continuous-Time Path Reconstruction

`predict_ctmc()` runs the sparse forward-backward smoother across observed and user-supplied auxiliary timestamps (`aux_timestamp`), returning posterior cell occupancy probabilities at every time step while respecting impassable barriers.

``` r
# Reconstruct state probabilities on a 10-minute grid
t_grid <- seq(
  min(walk_data$times$timestamp),
  max(walk_data$times$timestamp),
  by = "10 mins"
)
t_grid <- t_grid[!t_grid %in% walk_data$times$timestamp]

pred <- predict_ctmc(fit, walk_data, aux_timestamp = t_grid)
pred
#> CTMC movement path prediction
#>   Time steps  : 1083 (363 observed, 720 auxiliary)
#>   Individuals : 3 (3 segments)
#>   Time range  : 2026-06-01 to 2026-06-03 12:00:00 [unit: hours]
#>   Habitat     : 388 cells
#>   Storage     : sparse (dgCMatrix, 9.20% non-zero)

# Zoomed 24-hour trajectory and posterior uncertainty corridor for tag_1
t_win <- min(walk_data$times$timestamp) + c(0, 24) * 3600
obs_sub <- data.frame(
  x         = x_obs,
  y         = y_obs,
  id        = tracks_true$id,
  timestamp = tracks_true$timestamp
)
obs_sub <- obs_sub[
  obs_sub$id == "tag_1" &
    obs_sub$timestamp >= t_win[1] &
    obs_sub$timestamp <= t_win[2],
]

plot(pred, id = "tag_1", time_range = t_win, prob = "max", obs = obs_sub) +
  ggtitle("Smoothed path and posterior uncertainty corridor (tag_1, first 24 h)")
```

<img src="figures/README-predict-paths-1.png" alt="" width="100%" style="display: block; margin: auto;" />

Overlaying all reconstructed individual tracks onto the log-transformed limiting UD surface illustrates how short-term movement trajectories align with long-term predicted space use:

``` r
plot(pred, bg = ud, bg_trans = "log", zoom = FALSE) +
  ggtitle("Reconstructed multi-individual trajectories over log(UD)")
```

<img src="figures/README-plot-pred-ud-1.png" alt="" width="100%" style="display: block; margin: auto;" />

## Core Workflow Overview

| Step | Function(s) | Purpose |
|:---|:---|:---|
| **1. Habitat prep** | `raster_z()`, `raster_fill()`, `get_grad()`, `set_barrier_mask()` | Standardize or infill raster covariates, compute spatial gradients, and mask impassable polygon barriers. |
| **2. Error integration** | `proc_telem()`, `proc_Langevin()`, `bind_proc_data()` | Integrate telemetry location error ellipses over raster cells into sparse observation likelihood matrices. |
| **3. Design data** | `make_walk_data()` | Assemble cell/edge covariate tables (`walk_ddl`), apply masks, and verify habitat graph irreducibility. |
| **4. Model fitting** | `ctmc_model()`, `ctmc_control()`, `fit_ctmc()` | Specify residency/movement formulas and fit the CTMC HMM via exact analytic gradients. |
| **5. Inference & UDs** | `summary()`, `confint()`, `get_Q()`, `get_lim_ud()`, `bc_raster()` | Inspect parameter tables, extract sparse rate matrices, and compute limiting UDs and HPD regions. |
| **6. Path smoothing** | `predict_ctmc()`, `plot()` | Reconstruct posterior location distributions at arbitrary timestamps and visualize paths and surfaces. |

For an additional real-data application using archival tag data, see [`examples/pacific_cod/`](examples/pacific_cod).

## Disclaimer

<img src="logo/noaa_fisheries.png" alt="NOAA Fisheries" width="160" />

*This software package is developed and maintained by scientists at the NOAA Fisheries Pacific Islands Fisheries Science Center and should be considered a fundamental research communication. The recommendations and conclusions presented here are those of the authors and this software should not be construed as official communication by NMFS, NOAA, or the U.S. Dept. of Commerce. In addition, reference to trade names does not imply endorsement by the National Marine Fisheries Service, NOAA. While the best efforts have been made to insure the highest quality, tools such as this are under constant development and are subject to change.*
