# walk master vs devel: benchmark report

Generated 2026-12-09 18:07 by `bench_walk_master_vs_devel.R`. Run time 35.3 min.

## Setup

- **master:** https://github.com/dsjohnson/walk.git @ `master` (360af40).
- **devel:** https://github.com/dsjohnson/walk.git @ devel (4612c3b).
- **Versions loaded:** walk 0.0.1.9005 (master) and 0.0.2.9002 (devel; OpenMP TRUE). Each ran in its own R process.
- **Simulated data:** langevinSSM 0.0.4, `simLangevin` (underdamped, beta = (-4, 6, 5, -0.1), sigma = 5, gamma = 0.5) on `exampleCovs`.
  - 4 animals, 1200 fixes, subsampled to irregular times (median dt 0.070).
  - Argos-type error ellipses (median smaj 2.38).
- **Grids:** `exampleCovs` aggregated by 4, 2, 1, i.e. 10,000, 40,000, 160,000 cells.
- **Model:** movement `~cov1 + cov2 + cov3`, log links, `norm = FALSE`. −2ll evaluated at 3 parameter vectors.
- **Timing:** median of 3 run(s) after one warm-up. Machine: Darwin, 12 cores, R 4.5.2.

## Checks

- **L (`proc_Langevin`), master vs devel `buffer` (abs tol 1e-10): PASS.**
  - grid4: 15094 vs 15094 non-zeros, 0/0 cells only in one version, max abs diff 3.33e-16.
  - grid2: 42695 vs 42695 non-zeros, 0/0 cells only in one version, max abs diff 9.22e-16.
  - grid1: 138579 vs 138579 non-zeros, 0/0 cells only in one version, max abs diff 3.16e-15.
- **L (`proc_telem`), master vs devel `buffer` (abs tol 1e-10): PASS.**
  - grid4: 15095 vs 15095 non-zeros, 0/0 cells only in one version, max abs diff 3.89e-16.
  - grid2: 42700 vs 42700 non-zeros, 0/0 cells only in one version, max abs diff 9.97e-16.
  - grid1: 138587 vs 138587 non-zeros, 0/0 cells only in one version, max abs diff 3.04e-15.
- **−2ll, master vs devel (`buffer` L, and the devel likelihood on master's own L), rel tol 1e-08: PASS.**
  - Max relative difference 5.75e-09 over 36 comparisons.
- **Joint call vs sum of per-animal values (devel):** max abs diff 0.
- **−2ll with `p = 0.05` (p2), master vs devel (incl. `ctmc_n2ll_grad`), rel tol 1e-08: PASS.**
  - Max relative difference 6.86e-09 over 18 comparisons (joint vs per-animal max abs diff 0).
- **`predict_ctmc` (p2), master vs devel (abs tol 1e-05) and joint vs per-animal (abs tol 1e-10): PASS.**
  - grid4, master vs devel (per animal): max abs diff 6.41e-08 (max row-sum err 4.44e-16).
  - grid4, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid4, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid2, master vs devel (per animal): max abs diff 2.22e-06 (max row-sum err 4.44e-16).
  - grid2, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid2, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid1, master vs devel (per animal): max abs diff 3.83e-06 (max row-sum err 6.66e-16).
  - grid1, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 6.66e-16).
  - grid1, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 6.66e-16).
- **`predict_ctmc` with `p = 0.05` (p2), master vs devel (abs tol 1e-05) and joint vs per-animal (abs tol 1e-10): PASS.**
  - grid4, master vs devel (per animal): max abs diff 5.74e-08 (max row-sum err 3.33e-16).
  - grid4, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid4, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid2, master vs devel (per animal): max abs diff 3e-06 (max row-sum err 4.44e-16).
  - grid2, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid2, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid1, master vs devel (per animal): max abs diff 2.94e-06 (max row-sum err 6.66e-16).
  - grid1, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 6.66e-16).
  - grid1, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 6.66e-16).
- **`get_lim_ud` (p2), abs tol 1e-10: PASS.**
  - grid4, master vs devel (mult, lu): max abs diff 0.
  - grid4, devel logistic (closed vs lu): max abs diff 3.98e-18.
  - grid2, master vs devel (mult, lu): max abs diff 0.
  - grid2, devel logistic (closed vs lu): max abs diff 3.62e-18.
  - grid1, master vs devel (mult, lu): max abs diff 0.
  - grid1, devel logistic (closed vs lu): max abs diff 6.41e-18.
- **Full fit of animal 1 (`p = 0`)** (10,000 cells, nlminb, same start):
  - −2ll: master 817.4255665, devel 817.4255665 (difference -6.18e-08).
  - Max abs parameter difference 3.59e-07; convergence codes 0/0.
- **Full fit of animal 1 (`p = TRUE`, start `p = 0.05`)** (10,000 cells, nlminb, same start):
  - −2ll: master 817.4255666, devel 817.4255666 (difference -6.49e-08).
  - Max abs parameter difference 0.0166; convergence codes 0/0.
- **`disc` vs `buffer` (not expected to be identical):**
  - Extra cells in `disc` that the polygonised buffer misses (`proc_Langevin`): 10,000 cells: 18; 40,000 cells: 62; 160,000 cells: 280.
  - Its −2ll differs from master by 2.1e-07 to 8e-07 (relative).

## Speed

Speed-up = master time / devel time (or LU time / closed-form time for `form = "logistic"` in `get_lim_ud`). All track times are for all animals together.

### `proc_Langevin`

| cells | master | buffer, per animal, 1 thr | buffer, one call, 2 thr | disc, per animal, 1 thr | disc, one call, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 2.53 s | 0.124 s (20×) | 0.114 s (22×) | 0.017 s (147×) | 0.007 s (338×) |
| 40,000 | 7.92 s | 0.231 s (34×) | 0.209 s (38×) | 0.030 s (260×) | 0.013 s (606×) |
| 160,000 | 28.39 s | 0.644 s (44×) | 0.534 s (53×) | 0.065 s (439×) | 0.032 s (893×) |

### `proc_telem`

| cells | master | buffer, per animal, 1 thr | buffer, list call, 2 thr | disc, per animal, 1 thr | disc, list call, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 2.65 s | 0.180 s (15×) | 0.149 s (18×) | 0.027 s (100×) | 0.011 s (248×) |
| 40,000 | 7.21 s | 0.286 s (25×) | 0.273 s (26×) | 0.039 s (187×) | 0.018 s (402×) |
| 160,000 | 34.63 s | 0.656 s (53×) | 0.590 s (59×) | 0.072 s (482×) | 0.035 s (982×) |

### −2 log-likelihood (one evaluation; range over parameter vectors)

| cells | master | per animal, master's L | per animal, buffer | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 0.63–0.99 s | 0.030–0.046 s (21–22×) | 0.031–0.044 s (20–22×) | 0.011–0.025 s (39–59×) | 0.009–0.017 s (60–77×) |
| 40,000 | 2.59–3.96 s | 0.137–0.227 s (17–23×) | 0.134–0.229 s (17–23×) | 0.046–0.139 s (29–64×) | 0.040–0.087 s (45–74×) |
| 160,000 | 10.58–29.29 s | 0.610–3.417 s (9–39×) | 0.601–3.344 s (9–39×) | 0.199–2.999 s (10–110×) | 0.174–1.700 s (17–132×) |

### −2 log-likelihood with `p = 0.05` (p2, one evaluation, all animals)

| cells | master | per animal, master's L | joint, 1 thr | joint, 2 thr | grad, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 0.68 s | 0.169 s (4.0×) | 0.142 s (4.8×) | 0.101 s (6.7×) | 0.108 s (6.3×) |
| 40,000 | 2.72 s | 0.859 s (3.2×) | 0.769 s (3.5×) | 0.490 s (5.6×) | 0.851 s (3.2×) |
| 160,000 | 14.63 s | 7.439 s (2.0×) | 7.182 s (2.0×) | 4.663 s (3.1×) | 10.685 s (1.4×) |

### `predict_ctmc` (p2, all animals)

| cells | master | per animal, 1 thr | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|
| 10,000 | 1.62 s | 0.043 s (38×) | 0.020 s (81×) | 0.015 s (109×) |
| 40,000 | 6.16 s | 0.164 s (38×) | 0.071 s (86×) | 0.051 s (122×) |
| 160,000 | 36.34 s | 0.720 s (50×) | 0.317 s (115×) | 0.227 s (160×) |

### `predict_ctmc` with `p = 0.05` (p2, all animals)

| cells | master | per animal, 1 thr | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|
| 10,000 | 1.66 s | 0.642 s (2.6×) | 0.608 s (2.7×) | 0.333 s (5.0×) |
| 40,000 | 6.58 s | 3.228 s (2.0×) | 3.389 s (1.9×) | 1.811 s (3.6×) |
| 160,000 | 33.55 s | 21.854 s (1.5×) | 22.745 s (1.5×) | 12.642 s (2.7×) |

### `get_lim_ud` (p2)

| cells | master (mult, lu) | devel (mult, lu) | devel (logistic, lu) | devel (logistic, closed) |
|---|---|---|---|---|
| 10,000 | 0.0531 s | 0.0645 s (0.8×) | 0.0518 s | 0.0006 s (81.2×) |
| 40,000 | 0.3911 s | 0.4043 s (1.0×) | 0.4050 s | 0.0014 s (296.0×) |
| 160,000 | 2.7731 s | 3.0069 s (0.9×) | 2.9883 s | 0.0051 s (590.7×) |

**Full fit, animal 1 (`p = 0`):** master 21.7 s → devel 0.20 s (110×).
**Full fit, animal 1 (`p = TRUE`):** master 81.6 s → devel 1.46 s (55.8×).

## Notes

- **master has no joint likelihood or prediction,** so master figures are per-animal (`ctmc_n2ll` summed; `ctmc_predict_arma` looped per animal).
- **`predict_ctmc` on master:** master's `predict_ctmc()` R wrapper omits `hij`, `l_r`, and `u_r` when calling `ctmc_predict_arma()`. The master baseline calls master's `ctmc_predict_arma()` directly with those three arguments supplied from `data_list` (dense forward-backward), while devel runs `predict_ctmc()` (sparse active-set `ctmc_predict_joint_arma`).
- **`proc_telem`:** evaluated on the same simulated tracks assigned a local LAEA projected CRS (meters), converted to EPSG:4326 `telemetry` objects with Argos error covariances (`COV.x.x`, `COV.y.y`, `COV.x.y`).
- **`get_lim_ud`:** compares `form = "mult"` (`method = "lu"`) across master and devel, and on devel compares the new exact closed-form `method = "closed"` against `method = "lu"` for `form = "logistic"`.
- **"per animal, master's L"** runs the devel likelihood on exactly the inputs master used. It isolates the likelihood code from the `proc_Langevin` step.
- **`disc`** uses every cell that touches the exact error circle, while `buffer` uses `terra::buffer` + `terra::cells(touches = TRUE)`. Only `buffer` is expected to match master.
- **Files:** `walkbench_summary.txt` (all tables), `walkbench_*.csv`, `walkbench_results.rds`.
