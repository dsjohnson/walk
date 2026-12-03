# walk master vs devel: benchmark report

Generated 2026-12-02 17:35 by `bench_walk_master_vs_devel.R`. Run time 16.0 min.

## Setup

- **master:** https://github.com/dsjohnson/walk.git @ `master` (360af40).
- **devel:** https://github.com/dsjohnson/walk.git @ devel (9c08f74).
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
  - Max relative difference 9.44e-10 over 36 comparisons.
- **Joint call vs sum of per-animal values (devel):** max abs diff 0.
- **`predict_ctmc` (p2), master vs devel (abs tol 1e-06) and joint vs per-animal (abs tol 1e-10): PASS.**
  - grid4, master vs devel (per animal): max abs diff 1.31e-08 (max row-sum err 3.33e-16).
  - grid4, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid4, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid2, master vs devel (per animal): max abs diff 3.03e-08 (max row-sum err 4.44e-16).
  - grid2, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid2, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid1, master vs devel (per animal): max abs diff 4.73e-07 (max row-sum err 6.66e-16).
  - grid1, devel joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 6.66e-16).
  - grid1, devel joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 6.66e-16).
- **`get_lim_ud` (p2), abs tol 1e-10: PASS.**
  - grid4, master vs devel (mult, lu): max abs diff 0.
  - grid4, devel logistic (closed vs lu): max abs diff 3.98e-18.
  - grid2, master vs devel (mult, lu): max abs diff 0.
  - grid2, devel logistic (closed vs lu): max abs diff 3.62e-18.
  - grid1, master vs devel (mult, lu): max abs diff 0.
  - grid1, devel logistic (closed vs lu): max abs diff 6.41e-18.
- **Full fit of animal 1** (10,000 cells, nlminb, same start):
  - −2ll: master 817.4255665, devel 817.4255665 (difference 1.82e-12).
  - Max abs parameter difference 3.59e-07; convergence codes 0/0.
- **`disc` vs `buffer` (not expected to be identical):**
  - Extra cells in `disc` that the polygonised buffer misses (`proc_Langevin`): 10,000 cells: 18; 40,000 cells: 62; 160,000 cells: 280.
  - Its −2ll differs from master by 2.1e-07 to 8e-07 (relative).

## Speed

Speed-up = master time / devel time (or LU time / closed-form time for `form = "logistic"` in `get_lim_ud`). All track times are for all animals together.

### `proc_Langevin`

| cells | master | buffer, per animal, 1 thr | buffer, one call, 2 thr | disc, per animal, 1 thr | disc, one call, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 2.34 s | 0.121 s (19×) | 0.108 s (22×) | 0.018 s (131×) | 0.007 s (329×) |
| 40,000 | 7.22 s | 0.224 s (32×) | 0.209 s (35×) | 0.028 s (259×) | 0.013 s (558×) |
| 160,000 | 25.34 s | 0.581 s (44×) | 0.533 s (48×) | 0.061 s (414×) | 0.030 s (835×) |

### `proc_telem`

| cells | master | buffer, per animal, 1 thr | buffer, list call, 2 thr | disc, per animal, 1 thr | disc, list call, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 2.49 s | 0.175 s (14×) | 0.153 s (16×) | 0.024 s (102×) | 0.011 s (234×) |
| 40,000 | 7.24 s | 0.273 s (27×) | 0.245 s (30×) | 0.037 s (198×) | 0.016 s (462×) |
| 160,000 | 25.34 s | 0.654 s (39×) | 0.578 s (44×) | 0.068 s (374×) | 0.034 s (752×) |

### −2 log-likelihood (one evaluation; range over parameter vectors)

| cells | master | per animal, master's L | per animal, buffer | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 0.61–0.93 s | 0.032–0.043 s (19–22×) | 0.031–0.047 s (20–21×) | 0.010–0.025 s (38–62×) | 0.008–0.016 s (58–76×) |
| 40,000 | 2.39–3.84 s | 0.125–0.214 s (18–20×) | 0.123–0.213 s (18–20×) | 0.040–0.131 s (29–60×) | 0.037–0.087 s (44–66×) |
| 160,000 | 8.44–17.93 s | 0.532–2.656 s (7–18×) | 0.531–2.662 s (7–18×) | 0.163–2.297 s (8–52×) | 0.145–1.322 s (14–58×) |

### `predict_ctmc` (p2, all animals)

| cells | master | per animal, 1 thr | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|
| 10,000 | 1.69 s | 0.042 s (40×) | 0.018 s (94×) | 0.017 s (99×) |
| 40,000 | 5.98 s | 0.157 s (38×) | 0.062 s (96×) | 0.054 s (112×) |
| 160,000 | 27.36 s | 0.693 s (39×) | 0.297 s (92×) | 0.230 s (119×) |

### `get_lim_ud` (p2)

| cells | master (mult, lu) | devel (mult, lu) | devel (logistic, lu) | devel (logistic, closed) |
|---|---|---|---|---|
| 10,000 | 0.0551 s | 0.0499 s (1.1×) | 0.0526 s | 0.0005 s (101.1×) |
| 40,000 | 0.3642 s | 0.3728 s (1.0×) | 0.3762 s | 0.0013 s (288.3×) |
| 160,000 | 2.6676 s | 2.6746 s (1.0×) | 2.6979 s | 0.0049 s (554.2×) |

**Full fit, animal 1:** master 17.9 s → devel 0.18 s (98×).

## Notes

- **master has no joint likelihood or prediction,** so master figures are per-animal (`ctmc_n2ll` summed; `ctmc_predict_arma` looped per animal).
- **`predict_ctmc` on master:** master's `predict_ctmc()` R wrapper omits `hij`, `l_r`, and `u_r` when calling `ctmc_predict_arma()`. The master baseline calls master's `ctmc_predict_arma()` directly with those three arguments supplied from `data_list` (dense forward-backward), while devel runs `predict_ctmc()` (sparse active-set `ctmc_predict_joint_arma`).
- **`proc_telem`:** evaluated on the same simulated tracks assigned a local LAEA projected CRS (meters), converted to EPSG:4326 `telemetry` objects with Argos error covariances (`COV.x.x`, `COV.y.y`, `COV.x.y`).
- **`get_lim_ud`:** compares `form = "mult"` (`method = "lu"`) across master and devel, and on devel compares the new exact closed-form `method = "closed"` against `method = "lu"` for `form = "logistic"`.
- **"per animal, master's L"** runs the devel likelihood on exactly the inputs master used. It isolates the likelihood code from the `proc_Langevin` step.
- **`disc`** uses every cell that touches the exact error circle, while `buffer` uses `terra::buffer` + `terra::cells(touches = TRUE)`. Only `buffer` is expected to match master.
- **Files:** `walkbench_summary.txt` (all tables), `walkbench_*.csv`, `walkbench_results.rds`.
