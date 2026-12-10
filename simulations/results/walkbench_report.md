# walk master vs devel: benchmark report

Generated 2026-12-10 13:49 by `bench_walk_master_vs_devel.R`. Run time 28.7 min.

## Setup

- **master:** https://github.com/dsjohnson/walk.git @ `master` (360af40).
- **devel:** https://github.com/dsjohnson/walk.git @ devel (b86aa17).
- **Versions loaded:** walk 0.0.1.9005 (master) and 0.0.2.9003 (devel; OpenMP TRUE). Each ran in its own R process.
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
  - grid4, master vs devel (per animal): max abs diff 6.41e-08 (max row-sum err 3.33e-16).
  - grid4, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid4, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid2, master vs devel (per animal): max abs diff 2.22e-06 (max row-sum err 4.44e-16).
  - grid2, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid2, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid1, master vs devel (per animal): max abs diff 3.83e-06 (max row-sum err 6.66e-16).
  - grid1, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 6.66e-16).
  - grid1, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 6.66e-16).
- **`predict_ctmc` with `p = 0.05` (p2), master vs devel (abs tol 1e-05) and joint vs per-animal (abs tol 1e-10): PASS.**
  - grid4, master vs devel (per animal): max abs diff 5.74e-08 (max row-sum err 2.22e-16).
  - grid4, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 2.22e-16).
  - grid4, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 2.22e-16).
  - grid2, master vs devel (per animal): max abs diff 3e-06 (max row-sum err 4.44e-16).
  - grid2, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid2, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid1, master vs devel (per animal): max abs diff 2.94e-06 (max row-sum err 8.88e-16).
  - grid1, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 8.88e-16).
  - grid1, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 8.88e-16).
- **`get_lim_ud` (p2), abs tol 1e-10: PASS.**
  - grid4, master vs devel (mult, lu): max abs diff 2.39e-17.
  - grid4, devel logistic (closed vs lu): max abs diff 8.81e-18.
  - grid2, master vs devel (mult, lu): max abs diff 1.09e-17.
  - grid2, devel logistic (closed vs lu): max abs diff 3.63e-18.
  - grid1, master vs devel (mult, lu): max abs diff 5.32e-17.
  - grid1, devel logistic (closed vs lu): max abs diff 2.45e-18.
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
| 10,000 | 2.30 s | 0.124 s (19×) | 0.105 s (22×) | 0.018 s (130×) | 0.007 s (315×) |
| 40,000 | 7.10 s | 0.223 s (32×) | 0.207 s (34×) | 0.028 s (255×) | 0.013 s (553×) |
| 160,000 | 24.66 s | 0.609 s (41×) | 0.531 s (46×) | 0.061 s (406×) | 0.030 s (810×) |

### `proc_telem`

| cells | master | buffer, per animal, 1 thr | buffer, list call, 2 thr | disc, per animal, 1 thr | disc, list call, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 2.32 s | 0.179 s (13×) | 0.151 s (15×) | 0.025 s (94×) | 0.011 s (215×) |
| 40,000 | 7.15 s | 0.285 s (25×) | 0.243 s (29×) | 0.034 s (209×) | 0.016 s (444×) |
| 160,000 | 24.56 s | 0.657 s (37×) | 0.579 s (42×) | 0.069 s (354×) | 0.034 s (726×) |

### −2 log-likelihood (one evaluation; range over parameter vectors)

| cells | master | per animal, master's L | per animal, buffer | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 0.64–0.95 s | 0.030–0.052 s (18–22×) | 0.029–0.044 s (22–23×) | 0.011–0.025 s (38–60×) | 0.009–0.017 s (57–74×) |
| 40,000 | 2.13–3.57 s | 0.125–0.208 s (17–19×) | 0.123–0.208 s (17–19×) | 0.042–0.124 s (29–54×) | 0.034–0.081 s (44–64×) |
| 160,000 | 7.50–16.49 s | 0.505–2.952 s (6–17×) | 0.517–2.956 s (6–17×) | 0.175–2.601 s (6–46×) | 0.144–1.390 s (12–57×) |

### −2 log-likelihood with `p = 0.05` (p2, one evaluation, all animals)

| cells | master | per animal, master's L | joint, 1 thr | joint, 2 thr | grad, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 0.71 s | 0.161 s (4.4×) | 0.142 s (5.0×) | 0.097 s (7.3×) | 0.106 s (6.6×) |
| 40,000 | 2.43 s | 0.861 s (2.8×) | 0.772 s (3.1×) | 0.485 s (5.0×) | 0.874 s (2.8×) |
| 160,000 | 9.76 s | 6.700 s (1.5×) | 6.292 s (1.6×) | 3.938 s (2.5×) | 8.812 s (1.1×) |

### `predict_ctmc` (p2, all animals)

| cells | master | per animal, 1 thr | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|
| 10,000 | 1.65 s | 0.043 s (39×) | 0.019 s (86×) | 0.015 s (111×) |
| 40,000 | 6.04 s | 0.154 s (39×) | 0.065 s (93×) | 0.048 s (125×) |
| 160,000 | 28.94 s | 0.637 s (45×) | 0.267 s (108×) | 0.198 s (146×) |

### `predict_ctmc` with `p = 0.05` (p2, all animals)

| cells | master | per animal, 1 thr | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|
| 10,000 | 1.59 s | 0.663 s (2.4×) | 0.622 s (2.6×) | 0.328 s (4.8×) |
| 40,000 | 5.98 s | 3.234 s (1.8×) | 3.118 s (1.9×) | 1.607 s (3.7×) |
| 160,000 | 31.20 s | 19.769 s (1.6×) | 19.374 s (1.6×) | 10.070 s (3.1×) |

### `get_lim_ud` (p2)

| cells | master (mult, lu) | devel (mult, lu) | devel (logistic, lu) | devel (logistic, closed) |
|---|---|---|---|---|
| 10,000 | 0.0505 s | 0.0720 s (0.7×) | 0.0549 s | 0.0005 s (113.5×) |
| 40,000 | 0.3616 s | 0.3926 s (0.9×) | 0.3711 s | 0.0013 s (281.5×) |
| 160,000 | 2.7960 s | 3.9008 s (0.7×) | 2.8863 s | 0.0046 s (624.9×) |

**Full fit, animal 1 (`p = 0`):** master 17.7 s → devel 0.21 s (82×).
**Full fit, animal 1 (`p = TRUE`):** master 68.0 s → devel 1.49 s (45.7×).

## Notes

- **master has no joint likelihood or prediction,** so master figures are per-animal (`ctmc_n2ll` summed; `ctmc_predict_arma` looped per animal).
- **`predict_ctmc` on master:** master's `predict_ctmc()` R wrapper omits `hij`, `l_r`, and `u_r` when calling `ctmc_predict_arma()`. The master baseline calls master's `ctmc_predict_arma()` directly with those three arguments supplied from `data_list` (dense forward-backward), while devel runs `predict_ctmc()` (sparse active-set `ctmc_predict_joint_arma`).
- **`proc_telem`:** evaluated on the same simulated tracks assigned a local LAEA projected CRS (meters), converted to EPSG:4326 `telemetry` objects with Argos error covariances (`COV.x.x`, `COV.y.y`, `COV.x.y`).
- **`get_lim_ud`:** compares `form = "mult"` (`method = "lu"`) across master and devel, and on devel compares the new exact closed-form `method = "closed"` against `method = "lu"` for `form = "logistic"`.
- **"per animal, master's L"** runs the devel likelihood on exactly the inputs master used. It isolates the likelihood code from the `proc_Langevin` step.
- **`disc`** uses every cell that touches the exact error circle, while `buffer` uses `terra::buffer` + `terra::cells(touches = TRUE)`. Only `buffer` is expected to match master.
- **Files:** `walkbench_summary.txt` (all tables), `walkbench_*.csv`, `walkbench_results.rds`.
