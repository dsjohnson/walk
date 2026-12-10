# walk master vs ctmcCore: benchmark report

Generated 2026-12-10 11:56 by `bench_walk_master_vs_ctmcCore.R`. Run time 27.9 min.

## Setup

- **master:** https://github.com/dsjohnson/walk.git @ `master` (360af40).
- **ctmcCore:** https://github.com/dsjohnson/walk.git @ ctmcCore (54e062f).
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
  - Max relative difference 5.75e-09 over 36 comparisons.
- **Joint call vs sum of per-animal values (ctmcCore):** max abs diff 0.
- **−2ll with `p = 0.05` (p2), master vs ctmcCore (incl. `ctmc_n2ll_grad`), rel tol 1e-08: PASS.**
  - Max relative difference 6.86e-09 over 18 comparisons (joint vs per-animal max abs diff 0).
- **`predict_ctmc` (p2), master vs ctmcCore (abs tol 1e-05) and joint vs per-animal (abs tol 1e-10): PASS.**
  - grid4, master vs ctmcCore (per animal): max abs diff 6.41e-08 (max row-sum err 3.33e-16).
  - grid4, ctmcCore joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid4, ctmcCore joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 3.33e-16).
  - grid2, master vs ctmcCore (per animal): max abs diff 2.22e-06 (max row-sum err 4.44e-16).
  - grid2, ctmcCore joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid2, ctmcCore joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid1, master vs ctmcCore (per animal): max abs diff 3.83e-06 (max row-sum err 6.66e-16).
  - grid1, ctmcCore joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 6.66e-16).
  - grid1, ctmcCore joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 6.66e-16).
- **`predict_ctmc` with `p = 0.05` (p2), master vs ctmcCore (abs tol 1e-05) and joint vs per-animal (abs tol 1e-10): PASS.**
  - grid4, master vs ctmcCore (per animal): max abs diff 5.74e-08 (max row-sum err 2.22e-16).
  - grid4, ctmcCore joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 2.22e-16).
  - grid4, ctmcCore joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 2.22e-16).
  - grid2, master vs ctmcCore (per animal): max abs diff 3e-06 (max row-sum err 4.44e-16).
  - grid2, ctmcCore joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid2, ctmcCore joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 4.44e-16).
  - grid1, master vs ctmcCore (per animal): max abs diff 2.94e-06 (max row-sum err 8.88e-16).
  - grid1, ctmcCore joint (1 thr) vs per animal: max abs diff 0 (max row-sum err 8.88e-16).
  - grid1, ctmcCore joint (2 thr) vs per animal: max abs diff 0 (max row-sum err 8.88e-16).
- **`get_lim_ud` (p2), abs tol 1e-10: PASS.**
  - grid4, master vs ctmcCore (mult, lu): max abs diff 2.39e-17.
  - grid4, ctmcCore logistic (closed vs lu): max abs diff 8.81e-18.
  - grid2, master vs ctmcCore (mult, lu): max abs diff 1.09e-17.
  - grid2, ctmcCore logistic (closed vs lu): max abs diff 3.63e-18.
  - grid1, master vs ctmcCore (mult, lu): max abs diff 5.32e-17.
  - grid1, ctmcCore logistic (closed vs lu): max abs diff 2.45e-18.
- **Full fit of animal 1 (`p = 0`)** (10,000 cells, nlminb, same start):
  - −2ll: master 817.4255665, ctmcCore 817.4255665 (difference -6.18e-08).
  - Max abs parameter difference 3.59e-07; convergence codes 0/0.
- **Full fit of animal 1 (`p = TRUE`, start `p = 0.05`)** (10,000 cells, nlminb, same start):
  - −2ll: master 817.4255666, ctmcCore 817.4255666 (difference -6.49e-08).
  - Max abs parameter difference 0.0166; convergence codes 0/0.
- **`disc` vs `buffer` (not expected to be identical):**
  - Extra cells in `disc` that the polygonised buffer misses (`proc_Langevin`): 10,000 cells: 18; 40,000 cells: 62; 160,000 cells: 280.
  - Its −2ll differs from master by 2.1e-07 to 8e-07 (relative).

## Speed

Speed-up = master time / ctmcCore time (or LU time / closed-form time for `form = "logistic"` in `get_lim_ud`). All track times are for all animals together.

### `proc_Langevin`

| cells | master | buffer, per animal, 1 thr | buffer, one call, 2 thr | disc, per animal, 1 thr | disc, one call, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 2.31 s | 0.124 s (19×) | 0.104 s (22×) | 0.017 s (136×) | 0.007 s (324×) |
| 40,000 | 7.36 s | 0.225 s (33×) | 0.194 s (38×) | 0.027 s (271×) | 0.012 s (594×) |
| 160,000 | 24.60 s | 0.572 s (43×) | 0.496 s (50×) | 0.059 s (416×) | 0.030 s (821×) |

### `proc_telem`

| cells | master | buffer, per animal, 1 thr | buffer, list call, 2 thr | disc, per animal, 1 thr | disc, list call, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 2.33 s | 0.169 s (14×) | 0.148 s (16×) | 0.024 s (97×) | 0.010 s (225×) |
| 40,000 | 7.05 s | 0.267 s (26×) | 0.256 s (28×) | 0.034 s (205×) | 0.016 s (452×) |
| 160,000 | 24.62 s | 0.621 s (40×) | 0.598 s (41×) | 0.066 s (372×) | 0.034 s (732×) |

### −2 log-likelihood (one evaluation; range over parameter vectors)

| cells | master | per animal, master's L | per animal, buffer | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 0.63–0.99 s | 0.028–0.042 s (23–24×) | 0.029–0.042 s (22–24×) | 0.010–0.024 s (41–63×) | 0.008–0.016 s (63–80×) |
| 40,000 | 2.32–3.86 s | 0.119–0.199 s (20×) | 0.116–0.199 s (19–20×) | 0.040–0.120 s (32–59×) | 0.034–0.077 s (50–70×) |
| 160,000 | 8.20–15.40 s | 0.509–2.876 s (5–17×) | 0.501–2.935 s (5–17×) | 0.174–2.543 s (6–48×) | 0.144–1.354 s (11–60×) |

### −2 log-likelihood with `p = 0.05` (p2, one evaluation, all animals)

| cells | master | per animal, master's L | joint, 1 thr | joint, 2 thr | grad, 2 thr |
|---|---|---|---|---|---|
| 10,000 | 0.64 s | 0.155 s (4.1×) | 0.137 s (4.7×) | 0.093 s (6.9×) | 0.102 s (6.3×) |
| 40,000 | 2.58 s | 0.822 s (3.1×) | 0.739 s (3.5×) | 0.463 s (5.6×) | 0.786 s (3.3×) |
| 160,000 | 9.47 s | 6.646 s (1.4×) | 6.288 s (1.5×) | 3.918 s (2.4×) | 9.008 s (1.1×) |

### `predict_ctmc` (p2, all animals)

| cells | master | per animal, 1 thr | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|
| 10,000 | 1.66 s | 0.040 s (42×) | 0.018 s (91×) | 0.014 s (118×) |
| 40,000 | 6.38 s | 0.144 s (44×) | 0.060 s (107×) | 0.046 s (140×) |
| 160,000 | 24.48 s | 0.625 s (39×) | 0.257 s (95×) | 0.196 s (125×) |

### `predict_ctmc` with `p = 0.05` (p2, all animals)

| cells | master | per animal, 1 thr | joint, 1 thr | joint, 2 thr |
|---|---|---|---|---|
| 10,000 | 1.55 s | 0.622 s (2.5×) | 0.597 s (2.6×) | 0.322 s (4.8×) |
| 40,000 | 6.39 s | 3.084 s (2.1×) | 2.998 s (2.1×) | 1.528 s (4.2×) |
| 160,000 | 25.31 s | 19.932 s (1.3×) | 19.527 s (1.3×) | 9.994 s (2.5×) |

### `get_lim_ud` (p2)

| cells | master (mult, lu) | ctmcCore (mult, lu) | ctmcCore (logistic, lu) | ctmcCore (logistic, closed) |
|---|---|---|---|---|
| 10,000 | 0.0518 s | 0.0671 s (0.8×) | 0.0543 s | 0.0006 s (90.1×) |
| 40,000 | 0.3690 s | 0.3770 s (1.0×) | 0.3629 s | 0.0013 s (280.9×) |
| 160,000 | 2.6281 s | 3.8756 s (0.7×) | 2.8552 s | 0.0048 s (598.3×) |

**Full fit, animal 1 (`p = 0`):** master 16.8 s → ctmcCore 0.19 s (89×).
**Full fit, animal 1 (`p = TRUE`):** master 67.6 s → ctmcCore 1.40 s (48.3×).

## Notes

- **master has no joint likelihood or prediction,** so master figures are per-animal (`ctmc_n2ll` summed; `ctmc_predict_arma` looped per animal).
- **`predict_ctmc` on master:** master's `predict_ctmc()` R wrapper omits `hij`, `l_r`, and `u_r` when calling `ctmc_predict_arma()`. The master baseline calls master's `ctmc_predict_arma()` directly with those three arguments supplied from `data_list` (dense forward-backward), while ctmcCore runs `predict_ctmc()` (sparse active-set `ctmc_predict_joint_arma`).
- **`proc_telem`:** evaluated on the same simulated tracks assigned a local LAEA projected CRS (meters), converted to EPSG:4326 `telemetry` objects with Argos error covariances (`COV.x.x`, `COV.y.y`, `COV.x.y`).
- **`get_lim_ud`:** compares `form = "mult"` (`method = "lu"`) across master and ctmcCore, and on ctmcCore compares the new exact closed-form `method = "closed"` against `method = "lu"` for `form = "logistic"`.
- **"per animal, master's L"** runs the ctmcCore likelihood on exactly the inputs master used. It isolates the likelihood code from the `proc_Langevin` step.
- **`disc`** uses every cell that touches the exact error circle, while `buffer` uses `terra::buffer` + `terra::cells(touches = TRUE)`. Only `buffer` is expected to match master.
- **Files:** `walkbench_summary.txt` (all tables), `walkbench_*.csv`, `walkbench_results.rds`.
