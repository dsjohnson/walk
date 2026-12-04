# walk master vs devel: benchmark report

Generated 2026-12-04 09:17 by `bench_walk_master_vs_devel.R`. Run time 30.1 min.

## Setup

- **master:** https://github.com/dsjohnson/walk.git @ `master` (360af40).
- **devel:** https://github.com/dsjohnson/walk.git @ devel (99ed8a5).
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
  - Max relative difference 5.37e-09 over 36 comparisons.
- **Joint call vs sum of per-animal values (devel):** max abs diff 0.
- **−2ll with `p = 0.05` (p2), master vs devel (incl. `ctmc_n2ll_grad`), rel tol 1e-08: PASS.**
  - Max relative difference 6.2e-09 over 18 comparisons (joint vs per-animal max abs diff 0).
- **`predict_ctmc` (p2), master vs devel (abs tol 1e-05) and joint vs per-animal (abs tol 1e-10): PASS.**
  - grid4, master vs devel (per animal): max abs diff 4.36e-08 (max row-sum err 2.22e-16).
  - grid4, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 2.22e-16).
  - grid4, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 2.22e-16).
  - grid2, master vs devel (per animal): max abs diff 2.53e-06 (max row-sum err 4.44e-16).
  - grid2, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid2, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid1, master vs devel (per animal): max abs diff 3.89e-06 (max row-sum err 7.77e-16).
  - grid1, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 7.77e-16).
  - grid1, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 7.77e-16).
- **`predict_ctmc` with `p = 0.05` (p2), master vs devel (abs tol 1e-05) and joint vs per-animal (abs tol 1e-10): PASS.**
  - grid4, master vs devel (per animal): max abs diff 4.79e-08 (max row-sum err 3.33e-16).
  - grid4, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid4, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid2, master vs devel (per animal): max abs diff 3.1e-06 (max row-sum err 5.55e-16).
  - grid2, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 5.55e-16).
  - grid2, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 5.55e-16).
  - grid1, master vs devel (per animal): max abs diff 2.86e-06 (max row-sum err 7.77e-16).
  - grid1, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 7.77e-16).
  - grid1, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 7.77e-16).
- **`get_lim_ud` (p2), abs tol 1e-10: PASS.**
  - grid4, master vs devel (mult, lu): max abs diff 0.
  - grid4, devel logistic (closed vs lu): max abs diff 3.98e-18.
  - grid2, master vs devel (mult, lu): max abs diff 0.
  - grid2, devel logistic (closed vs lu): max abs diff 3.62e-18.
  - grid1, master vs devel (mult, lu): max abs diff 0.
  - grid1, devel logistic (closed vs lu): max abs diff 6.41e-18.
- **Full fit of animal 1 (`p = 0`)** (10,000 cells, nlminb, same start):
  - −2ll: master 817.4255665, devel 817.4255665 (difference -6.19e-08).
  - Max abs parameter difference 3.59e-07; convergence codes 0/0.
- **Full fit of animal 1 (`p = TRUE`, start `p = 0.05`)** (10,000 cells, nlminb, same start):
  - −2ll: master 817.4255666, devel 817.4255666 (difference -6.14e-08).
  - Max abs parameter difference 0.0166; convergence codes 0/0.
- **`disc` vs `buffer` (not expected to be identical):**
  - Extra cells in `disc` that the polygonised buffer misses (`proc_Langevin`): 10,000 cells: 18; 40,000 cells: 62; 160,000 cells: 280.
  - Its −2ll differs from master by 2.1e-07 to 8e-07 (relative).

## Speed

Speed-up = master time / devel time (or LU time / closed-form time for `form = "logistic"` in `get_lim_ud`). All track times are for all animals together.

### `proc_Langevin`

| cells | master | buffer, per animal, 1 thr | buffer, one call, 2 thr | disc, per animal, 1 thr | disc, one call, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 2.31 s | 0.117 s (20×) | 0.103 s (22×) | 0.017 s (136×) | 0.007 s (327×) |
| 40,000 | 6.96 s | 0.217 s (32×) | 0.190 s (37×) | 0.027 s (256×) | 0.013 s (544×) |
| 160,000 | 24.61 s | 0.575 s (43×) | 0.541 s (45×) | 0.059 s (419×) | 0.030 s (815×) |

### `proc_telem`

| cells | master | buffer, per animal, 1 thr | buffer, list call, 2 thr | disc, per animal, 1 thr | disc, list call, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 2.30 s | 0.175 s (13×) | 0.150 s (15×) | 0.024 s (96×) | 0.010 s (222×) |
| 40,000 | 6.99 s | 0.276 s (25×) | 0.249 s (28×) | 0.035 s (200×) | 0.016 s (437×) |
| 160,000 | 24.88 s | 0.625 s (40×) | 0.533 s (47×) | 0.066 s (375×) | 0.033 s (744×) |

### −2 log-likelihood (one evaluation; range over parameter vectors)

| cells | master | per animal, master's L | per animal, buffer | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 0.58–0.86 s | 0.029–0.043 s (20–22×) | 0.028–0.043 s (20–22×) | 0.010–0.024 s (35–59×) | 0.008–0.016 s (55–74×) |
| 40,000 | 2.35–3.72 s | 0.116–0.196 s (19–20×) | 0.118–0.196 s (19–20×) | 0.037–0.118 s (31–63×) | 0.033–0.076 s (49–71×) |
| 160,000 | 8.88–16.33 s | 0.505–2.348 s (7–19×) | 0.502–2.397 s (7–19×) | 0.163–2.059 s (8–57×) | 0.140–1.097 s (15–67×) |

### −2 log-likelihood with `p = 0.05` (p2, one evaluation, all animals)

| cells | master | per animal, master's L | joint, 1 thr | joint, 2 thr | grad, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 0.63 s | 0.170 s (3.7×) | 0.153 s (4.1×) | 0.107 s (5.9×) | 0.094 s (6.7×) |
| 40,000 | 2.21 s | 1.026 s (2.2×) | 0.911 s (2.4×) | 0.568 s (3.9×) | 0.716 s (3.1×) |
| 160,000 | 9.63 s | 7.828 s (1.2×) | 7.505 s (1.3×) | 4.396 s (2.2×) | 6.874 s (1.4×) |

### `predict_ctmc` (p2, all animals)

| cells | master | per animal, 1 thr | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|
| 10,000 | 1.60 s | 0.040 s (40×) | 0.019 s (86×) | 0.014 s (111×) |
| 40,000 | 5.84 s | 0.144 s (40×) | 0.060 s (97×) | 0.047 s (125×) |
| 160,000 | 28.06 s | 0.614 s (46×) | 0.250 s (112×) | 0.189 s (148×) |

### `predict_ctmc` with `p = 0.05` (p2, all animals)

| cells | master | per animal, 1 thr | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|
| 10,000 | 1.47 s | 1.203 s (1.2×) | 1.182 s (1.2×) | 0.625 s (2.3×) |
| 40,000 | 6.57 s | 6.003 s (1.1×) | 5.883 s (1.1×) | 3.017 s (2.2×) |
| 160,000 | 25.83 s | 29.784 s (0.9×) | 29.321 s (0.9×) | 16.481 s (1.6×) |

### `get_lim_ud` (p2)

| cells | master (mult, lu) | devel (mult, lu) | devel (logistic, lu) | devel (logistic, closed) |
|---|---|---|---|---|
| 10,000 | 0.0539 s | 0.0487 s (1.1×) | 0.0514 s | 0.0005 s (111.8×) |
| 40,000 | 0.3577 s | 0.3564 s (1.0×) | 0.3532 s | 0.0013 s (273.2×) |
| 160,000 | 2.6305 s | 2.6197 s (1.0×) | 2.6179 s | 0.0047 s (559.2×) |

**Full fit, animal 1 (`p = 0`):** master 15.7 s → devel 0.18 s (87×).
**Full fit, animal 1 (`p = TRUE`):** master 62.3 s → devel 1.38 s (45.2×).

## Notes

- **master has no joint likelihood or prediction,** so master figures are per-animal (`ctmc_n2ll` summed; `ctmc_predict_arma` looped per animal).
- **`predict_ctmc` on master:** master's `predict_ctmc()` R wrapper omits `hij`, `l_r`, and `u_r` when calling `ctmc_predict_arma()`. The master baseline calls master's `ctmc_predict_arma()` directly with those three arguments supplied from `data_list` (dense forward-backward), while devel runs `predict_ctmc()` (sparse active-set `ctmc_predict_joint_arma`).
- **`proc_telem`:** evaluated on the same simulated tracks assigned a local LAEA projected CRS (meters), converted to EPSG:4326 `telemetry` objects with Argos error covariances (`COV.x.x`, `COV.y.y`, `COV.x.y`).
- **`get_lim_ud`:** compares `form = "mult"` (`method = "lu"`) across master and devel, and on devel compares the new exact closed-form `method = "closed"` against `method = "lu"` for `form = "logistic"`.
- **"per animal, master's L"** runs the devel likelihood on exactly the inputs master used. It isolates the likelihood code from the `proc_Langevin` step.
- **`disc`** uses every cell that touches the exact error circle, while `buffer` uses `terra::buffer` + `terra::cells(touches = TRUE)`. Only `buffer` is expected to match master.
- **Files:** `walkbench_summary.txt` (all tables), `walkbench_*.csv`, `walkbench_results.rds`.
