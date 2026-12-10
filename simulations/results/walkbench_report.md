# walk master vs ctmcCore: benchmark report

Generated 2026-12-10 09:48 by `bench_walk_master_vs_ctmcCore.R`. Run time 27.3 min.

## Setup

- **master:** https://github.com/dsjohnson/walk.git @ `master` (360af40).
- **ctmcCore:** https://github.com/dsjohnson/walk.git @ ctmcCore (a3ee914).
- **Versions loaded:** walk 0.0.1.9005 (master) and 0.0.2.9003 (ctmcCore; OpenMP TRUE). Each ran in its own R process.
- **Simulated data:** langevinSSM 0.0.4, `simLangevin` (underdamped, beta = (-4, 6, 5, -0.1), sigma = 5, gamma = 0.5) on `exampleCovs`.
  - 4 animals, 1200 fixes, subsampled to irregular times (median dt 0.070).
  - Argos-type error ellipses (median smaj 2.38).
- **Grids:** `exampleCovs` aggregated by 4, 2, 1, i.e. 10,000, 40,000, 160,000 cells.
- **Model:** movement `~cov1 + cov2 + cov3`, log links, `norm = FALSE`. −2ll evaluated at 3 parameter vectors.
- **Timing:** median of 3 run(s) after one warm-up. Machine: Darwin, 12 cores, R 4.5.2.

## Checks

- **L (`proc_Langevin`), master vs ctmcCore `buffer` (abs tol 1e-10): PASS.**
  - grid4: 15094 vs 15094 non-zeros, 0/0 cells only in one version, max abs diff 3.33e-16.
  - grid2: 42695 vs 42695 non-zeros, 0/0 cells only in one version, max abs diff 9.22e-16.
  - grid1: 138579 vs 138579 non-zeros, 0/0 cells only in one version, max abs diff 3.16e-15.
- **L (`proc_telem`), master vs ctmcCore `buffer` (abs tol 1e-10): PASS.**
  - grid4: 15095 vs 15095 non-zeros, 0/0 cells only in one version, max abs diff 3.89e-16.
  - grid2: 42700 vs 42700 non-zeros, 0/0 cells only in one version, max abs diff 9.97e-16.
  - grid1: 138587 vs 138587 non-zeros, 0/0 cells only in one version, max abs diff 3.04e-15.
- **−2ll, master vs ctmcCore (`buffer` L, and the ctmcCore likelihood on master's own L), rel tol 1e-08: PASS.**
  - Max relative difference 8.74e-09 over 36 comparisons.
- **Joint call vs sum of per-animal values (ctmcCore):** max abs diff 0.
- **−2ll with `p = 0.05` (p2), master vs ctmcCore (incl. `ctmc_n2ll_grad`), rel tol 1e-08: PASS.**
  - Max relative difference 2.94e-09 over 18 comparisons (joint vs per-animal max abs diff 0).
- **`predict_ctmc` (p2), master vs ctmcCore (abs tol 1e-05) and joint vs per-animal (abs tol 1e-10): FAIL.**
  - grid4, master vs ctmcCore (per animal): max abs diff 1.57e-06 (max row-sum err 3.33e-16).
  - grid4, ctmcCore joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid4, ctmcCore joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid2, master vs ctmcCore (per animal): max abs diff 1.58e-05 (max row-sum err 4.44e-16).
  - grid2, ctmcCore joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid2, ctmcCore joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid1, master vs ctmcCore (per animal): max abs diff 2.35e-05 (max row-sum err 5.55e-16).
  - grid1, ctmcCore joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 5.55e-16).
  - grid1, ctmcCore joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 5.55e-16).
- **`predict_ctmc` with `p = 0.05` (p2), master vs ctmcCore (abs tol 1e-05) and joint vs per-animal (abs tol 1e-10): PASS.**
  - grid4, master vs ctmcCore (per animal): max abs diff 5.95e-07 (max row-sum err 3.33e-16).
  - grid4, ctmcCore joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid4, ctmcCore joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid2, master vs ctmcCore (per animal): max abs diff 6.65e-07 (max row-sum err 4.44e-16).
  - grid2, ctmcCore joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid2, ctmcCore joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid1, master vs ctmcCore (per animal): max abs diff 1.3e-06 (max row-sum err 6.66e-16).
  - grid1, ctmcCore joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 6.66e-16).
  - grid1, ctmcCore joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 6.66e-16).
- **`get_lim_ud` (p2), abs tol 1e-10: PASS.**
  - grid4, master vs ctmcCore (mult, lu): max abs diff 2.39e-17.
  - grid4, ctmcCore logistic (closed vs lu): max abs diff 8.81e-18.
  - grid2, master vs ctmcCore (mult, lu): max abs diff 1.09e-17.
  - grid2, ctmcCore logistic (closed vs lu): max abs diff 3.63e-18.
  - grid1, master vs ctmcCore (mult, lu): max abs diff 5.32e-17.
  - grid1, ctmcCore logistic (closed vs lu): max abs diff 2.45e-18.
- **Full fit of animal 1 (`p = 0`)** (10,000 cells, nlminb, same start):
  - −2ll: master 817.4255665, ctmcCore 817.4255668 (difference 2.43e-07).
  - Max abs parameter difference 3.68e-07; convergence codes 0/0.
- **Full fit of animal 1 (`p = TRUE`, start `p = 0.05`)** (10,000 cells, nlminb, same start):
  - −2ll: master 817.4255666, ctmcCore 817.4255668 (difference 2.06e-07).
  - Max abs parameter difference 0.0166; convergence codes 0/0.
- **`disc` vs `buffer` (not expected to be identical):**
  - Extra cells in `disc` that the polygonised buffer misses (`proc_Langevin`): 10,000 cells: 18; 40,000 cells: 62; 160,000 cells: 280.
  - Its −2ll differs from master by 2.1e-07 to 8e-07 (relative).

## Speed

Speed-up = master time / ctmcCore time (or LU time / closed-form time for `form = "logistic"` in `get_lim_ud`). All track times are for all animals together.

### `proc_Langevin`

| cells | master | buffer, per animal, 1 thr | buffer, one call, 2 thr | disc, per animal, 1 thr | disc, one call, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 2.37 s | 0.123 s (19×) | 0.099 s (24×) | 0.018 s (134×) | 0.007 s (323×) |
| 40,000 | 6.99 s | 0.229 s (31×) | 0.191 s (37×) | 0.029 s (245×) | 0.013 s (552×) |
| 160,000 | 24.88 s | 0.579 s (43×) | 0.515 s (48×) | 0.059 s (420×) | 0.030 s (825×) |

### `proc_telem`

| cells | master | buffer, per animal, 1 thr | buffer, list call, 2 thr | disc, per animal, 1 thr | disc, list call, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 2.31 s | 0.170 s (14×) | 0.156 s (15×) | 0.025 s (92×) | 0.011 s (218×) |
| 40,000 | 7.02 s | 0.280 s (25×) | 0.244 s (29×) | 0.034 s (208×) | 0.016 s (436×) |
| 160,000 | 24.28 s | 0.624 s (39×) | 0.539 s (45×) | 0.066 s (368×) | 0.033 s (730×) |

### −2 log-likelihood (one evaluation; range over parameter vectors)

| cells | master | per animal, master's L | per animal, buffer | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 0.64–0.94 s | 0.029–0.040 s (22–24×) | 0.029–0.041 s (22–24×) | 0.010–0.022 s (43–65×) | 0.009–0.015 s (62–79×) |
| 40,000 | 2.27–3.61 s | 0.118–0.190 s (17–22×) | 0.121–0.191 s (19–20×) | 0.039–0.113 s (32–63×) | 0.035–0.072 s (50–71×) |
| 160,000 | 8.07–14.92 s | 0.500–2.850 s (5–16×) | 0.506–2.832 s (5–16×) | 0.165–2.538 s (6–49×) | 0.143–1.340 s (11–56×) |

### −2 log-likelihood with `p = 0.05` (p2, one evaluation, all animals)

| cells | master | per animal, master's L | joint, 1 thr | joint, 2 thr | grad, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 0.69 s | 0.157 s (4.4×) | 0.135 s (5.1×) | 0.090 s (7.7×) | 0.099 s (7.0×) |
| 40,000 | 2.56 s | 0.782 s (3.3×) | 0.697 s (3.7×) | 0.440 s (5.8×) | 0.780 s (3.3×) |
| 160,000 | 9.22 s | 6.412 s (1.4×) | 6.051 s (1.5×) | 3.624 s (2.5×) | 8.277 s (1.1×) |

### `predict_ctmc` (p2, all animals)

| cells | master | per animal, 1 thr | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|
| 10,000 | 1.62 s | 0.038 s (43×) | 0.017 s (97×) | 0.014 s (117×) |
| 40,000 | 6.07 s | 0.138 s (44×) | 0.054 s (112×) | 0.043 s (141×) |
| 160,000 | 25.04 s | 0.609 s (41×) | 0.249 s (100×) | 0.185 s (135×) |

### `predict_ctmc` with `p = 0.05` (p2, all animals)

| cells | master | per animal, 1 thr | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|
| 10,000 | 1.55 s | 0.584 s (2.7×) | 0.565 s (2.7×) | 0.314 s (4.9×) |
| 40,000 | 6.06 s | 2.843 s (2.1×) | 2.752 s (2.2×) | 1.406 s (4.3×) |
| 160,000 | 24.10 s | 18.767 s (1.3×) | 18.419 s (1.3×) | 9.425 s (2.6×) |

### `get_lim_ud` (p2)

| cells | master (mult, lu) | ctmcCore (mult, lu) | ctmcCore (logistic, lu) | ctmcCore (logistic, closed) |
|---|---|---|---|---|
| 10,000 | 0.0508 s | 0.0711 s (0.7×) | 0.0547 s | 0.0005 s (111.9×) |
| 40,000 | 0.3560 s | 0.3801 s (0.9×) | 0.3660 s | 0.0013 s (276.4×) |
| 160,000 | 2.6705 s | 3.8690 s (0.7×) | 2.8637 s | 0.0047 s (614.7×) |

**Full fit, animal 1 (`p = 0`):** master 17.1 s → ctmcCore 0.18 s (95×).
**Full fit, animal 1 (`p = TRUE`):** master 69.8 s → ctmcCore 1.36 s (51.4×).

## Notes

- **master has no joint likelihood or prediction,** so master figures are per-animal (`ctmc_n2ll` summed; `ctmc_predict_arma` looped per animal).
- **`predict_ctmc` on master:** master's `predict_ctmc()` R wrapper omits `hij`, `l_r`, and `u_r` when calling `ctmc_predict_arma()`. The master baseline calls master's `ctmc_predict_arma()` directly with those three arguments supplied from `data_list` (dense forward-backward), while ctmcCore runs `predict_ctmc()` (sparse active-set `ctmc_predict_joint_arma`).
- **`proc_telem`:** evaluated on the same simulated tracks assigned a local LAEA projected CRS (meters), converted to EPSG:4326 `telemetry` objects with Argos error covariances (`COV.x.x`, `COV.y.y`, `COV.x.y`).
- **`get_lim_ud`:** compares `form = "mult"` (`method = "lu"`) across master and ctmcCore, and on ctmcCore compares the new exact closed-form `method = "closed"` against `method = "lu"` for `form = "logistic"`.
- **"per animal, master's L"** runs the ctmcCore likelihood on exactly the inputs master used. It isolates the likelihood code from the `proc_Langevin` step.
- **`disc`** uses every cell that touches the exact error circle, while `buffer` uses `terra::buffer` + `terra::cells(touches = TRUE)`. Only `buffer` is expected to match master.
- **Files:** `walkbench_summary.txt` (all tables), `walkbench_*.csv`, `walkbench_results.rds`.
