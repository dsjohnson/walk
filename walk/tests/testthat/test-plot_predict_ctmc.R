make_mock_pred <- function(sparse = TRUE, multi = FALSE, aux = FALSE, posix = TRUE) {
  grid <- expand.grid(x = seq(0.5, 4.5, by = 1), y = seq(0.5, 4.5, by = 1))
  # Remove one interior cell to simulate a masked barrier
  grid <- grid[!(grid$x == 2.5 & grid$y == 2.5), , drop = FALSE]
  rownames(grid) <- NULL
  ns <- nrow(grid)
  cells <- data.frame(
    cell = seq_len(ns),
    cellx = seq_len(ns),
    x = grid$x,
    y = grid$y
  )

  n1 <- 4L
  t0 <- as.POSIXct("2026-01-01 00:00:00", tz = "UTC")
  ts1 <- if (posix) t0 + (seq_len(n1) - 1L) * 3600 else seq_len(n1) - 1
  type1 <- if (aux) c("o", "p", "o", "p") else rep("o", n1)

  if (!multi) {
    times <- data.frame(
      timestamp = ts1,
      type = type1,
      obs = ifelse(type1 == "o", seq_len(n1), NA_integer_),
      id = "a",
      seg = 1L,
      dt = c(0, rep(1, n1 - 1L)),
      row = seq_len(n1),
      stringsAsFactors = FALSE
    )
    mat <- matrix(0, nrow = n1, ncol = ns)
    mat[1, c(1, 2)] <- c(0.8, 0.2)
    mat[2, c(2, 3, 7)] <- c(0.5, 0.3, 0.2)
    mat[3, c(7, 8)] <- c(0.4, 0.6)
    mat[4, c(8, 12)] <- c(0.3, 0.7)
  } else {
    n2 <- 3L
    ts2 <- if (posix) t0 + (seq_len(n2) - 1L) * 3600 else seq_len(n2) - 1
    type2 <- if (aux) c("o", "p", "o") else rep("o", n2)
    times <- data.frame(
      timestamp = c(ts1, ts2),
      type = c(type1, type2),
      obs = c(ifelse(type1 == "o", seq_len(n1), NA_integer_),
              ifelse(type2 == "o", seq_len(n2), NA_integer_)),
      id = c(rep("a", n1), rep("b", n2)),
      seg = c(rep(1L, n1), rep(2L, n2)),
      dt = c(0, rep(1, n1 - 1L), 0, rep(1, n2 - 1L)),
      row = seq_len(n1 + n2),
      stringsAsFactors = FALSE
    )
    mat <- matrix(0, nrow = n1 + n2, ncol = ns)
    mat[1, c(1, 2)] <- c(0.8, 0.2)
    mat[2, c(2, 3)] <- c(0.6, 0.4)
    mat[3, c(3, 8)] <- c(0.5, 0.5)
    mat[4, c(8, 9)] <- c(0.4, 0.6)
    mat[5, c(20, 21)] <- c(0.7, 0.3)
    mat[6, c(21, 22)] <- c(0.6, 0.4)
    mat[7, c(22, 23)] <- c(0.5, 0.5)
  }

  lsp <- if (sparse) methods::as(Matrix::Matrix(mat, sparse = TRUE), "dgCMatrix") else mat
  out <- list(local_state_prob = lsp, times = times, cells = cells)
  class(out) <- c("ctmc_pred", "list")
  out
}

test_that("summarize_pred_path computes exact posterior mean and mode", {
  pred_sp <- make_mock_pred(sparse = TRUE)
  pred_dn <- make_mock_pred(sparse = FALSE)

  mean_sp <- summarize_pred_path(pred_sp$local_state_prob, pred_sp$times, pred_sp$cells, "mean")
  mean_dn <- summarize_pred_path(pred_dn$local_state_prob, pred_dn$times, pred_dn$cells, "mean")
  mode_sp <- summarize_pred_path(pred_sp$local_state_prob, pred_sp$times, pred_sp$cells, "mode")
  mode_dn <- summarize_pred_path(pred_dn$local_state_prob, pred_dn$times, pred_dn$cells, "mode")

  expect_equal(mean_sp$x, mean_dn$x)
  expect_equal(mean_sp$y, mean_dn$y)
  expect_equal(mode_sp$x, mode_dn$x)
  expect_equal(mode_sp$y, mode_dn$y)

  # Row 1: 0.8 * cell 1 (0.5, 0.5) + 0.2 * cell 2 (1.5, 0.5) -> (0.7, 0.5); mode -> (0.5, 0.5)
  expect_equal(mean_sp$x[1], 0.7)
  expect_equal(mean_sp$y[1], 0.5)
  expect_equal(mode_sp$x[1], 0.5)
  expect_equal(mode_sp$y[1], 0.5)
})

test_that("plot.ctmc_pred returns valid ggplot for default, mode, and prob options", {
  pred <- make_mock_pred(sparse = TRUE, aux = TRUE)

  for (sm in c("mean", "mode")) {
    for (pr in c("max", "mean", "sum", "none")) {
      p <- plot(pred, summary = sm, prob = pr)
      expect_s3_class(p, "ggplot")
      expect_no_warning(ggplot2::ggplot_build(p))
    }
  }

  pred_dn <- make_mock_pred(sparse = FALSE)
  p_dn <- plot(pred_dn)
  expect_s3_class(p_dn, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_dn))
})

test_that("plot.ctmc_pred handles multi-individual, faceting, filtering, and numeric timestamps", {
  pred <- make_mock_pred(multi = TRUE, posix = FALSE)

  p_auto <- plot(pred)
  expect_s3_class(p_auto, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_auto))

  p_facet <- plot(pred, facet = TRUE, color_by = "time")
  expect_s3_class(p_facet, "ggplot")
  b_facet <- ggplot2::ggplot_build(p_facet)
  expect_equal(nrow(b_facet$layout$layout), 2L)

  p_sub <- plot(pred, id = "b", time_range = c(0, 1))
  expect_s3_class(p_sub, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_sub))

  p_seg <- plot(pred, seg = 1L, color_by = "seg", zoom = FALSE)
  expect_s3_class(p_seg, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_seg))
})

test_that("plot.ctmc_pred supports background SpatRaster and obs overlays", {
  pred <- make_mock_pred(multi = TRUE)
  r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
  terra::values(r) <- seq_len(terra::ncell(r))
  names(r) <- "habitat"

  obs_df <- data.frame(x = c(0.6, 1.4, 3.8), y = c(0.6, 0.7, 4.1), id = c("a", "a", "b"))
  obs_sf <- sf::st_as_sf(obs_df, coords = c("x", "y"))

  p_bg <- plot(pred, bg = r, obs = obs_df)
  expect_s3_class(p_bg, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_bg))

  p_bg_prob <- plot(pred, bg = r, prob = "max", obs = obs_sf, color_by = "none")
  expect_s3_class(p_bg_prob, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_bg_prob))

  # Multi-layer SpatRaster with bg_col
  r2 <- c(r, r * 2)
  names(r2) <- c("habitat", "depth")
  p_lyr <- plot(pred, bg = r2, bg_col = "depth")
  expect_s3_class(p_lyr, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_lyr))

  # Numeric vector background and log transform
  bg_vec <- seq_len(nrow(pred$cells)) / nrow(pred$cells)
  p_vec <- plot(pred, bg = bg_vec, bg_trans = "log10")
  expect_s3_class(p_vec, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_vec))
})

test_that("plot.ctmc_pred handles single time step, zero-probability rows, and walk_data fallback", {
  pred <- make_mock_pred()

  # Single time step should not warn about single-observation geom_path
  p_one <- plot(pred, time_range = c(pred$times$timestamp[1], pred$times$timestamp[1]))
  expect_s3_class(p_one, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_one))

  # Zero-probability row handled as NA
  pred_zero <- pred
  pred_zero$local_state_prob[2, ] <- 0
  p_zero <- plot(pred_zero)
  expect_s3_class(p_zero, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_zero))

  # Legacy object without $cells using walk_data fallback
  legacy <- list(local_state_prob = pred$local_state_prob, times = pred$times)
  class(legacy) <- c("ctmc_pred", "list")
  p_leg <- plot(legacy, walk_data = list(q_r = pred$cells))
  expect_s3_class(p_leg, "ggplot")
})

test_that("predict_ctmc returns ctmc_pred object that plots directly", {
  r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6, ymin = 0, ymax = 6)
  terra::values(r) <- seq_len(terra::ncell(r))
  names(r) <- "cov1"

  # Build simple observation likelihoods across 5 steps
  L <- Matrix::sparseMatrix(
    i = 1:5,
    j = c(8, 9, 15, 21, 22),
    x = 1,
    dims = c(5, terra::ncell(r))
  )
  times <- data.frame(
    obs = 1:5,
    id = "1",
    seg = 1L,
    timestamp = as.POSIXct("2026-01-01 00:00:00", tz = "UTC") + (0:4) * 3600,
    dt = c(0, 1, 1, 1, 1)
  )
  attr(times, "time_unit") <- "hours"
  pdata <- list(L = L, times = times)

  wdata <- make_walk_data(pdata, r)
  ctrl <- ctmc_control(
    q_r = ctmc_model(~1, link = "log"),
    q_m = ctmc_model(~1, link = "log"),
    delta = "uniform"
  )
  fit <- fit_ctmc(wdata, model_parameters = ctrl, fit = FALSE, hessian = FALSE)
  aux_ts <- times$timestamp[1] + c(1800, 5400)
  pred <- predict_ctmc(fit, wdata, aux_timestamp = aux_ts)

  expect_s3_class(pred, "ctmc_pred")
  expect_named(pred$cells, c("cell", "cellx", "x", "y"))
  expect_equal(nrow(pred$cells), ncol(pred$local_state_prob))

  p <- plot(pred)
  expect_s3_class(p, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p))

  # Direct get_lim_ud(fit) data frame as background UD (including HPD column & log transform)
  ud <- get_lim_ud(fit, hpd = c(0.5, 0.95))
  p_ud <- plot(pred, bg = ud, zoom = FALSE)
  expect_s3_class(p_ud, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_ud))

  p_ud_log <- plot(pred, bg = ud, bg_trans = "log", zoom = FALSE)
  expect_s3_class(p_ud_log, "ggplot")
  expect_no_warning(b_log <- ggplot2::ggplot_build(p_ud_log))
  expect_equal(b_log$plot$scales$get_scales("fill")$name, "log(UD)")

  p_ud_logfn <- plot(pred, bg = ud, bg_trans = log, zoom = FALSE)
  expect_s3_class(p_ud_logfn, "ggplot")
  expect_no_warning(b_logfn <- ggplot2::ggplot_build(p_ud_logfn))
  expect_equal(b_logfn$plot$scales$get_scales("fill")$name, "log(UD)")

  p_hpd <- plot(pred, bg = ud, bg_col = "hpd_95", zoom = FALSE)
  expect_s3_class(p_hpd, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_hpd))
})

test_that("plot.ctmc_pred handles many timestamps cleanly without legend crowding or point clutter", {
  pred <- make_mock_pred()
  n <- 500L
  idx <- rep(seq_len(nrow(pred$cells)), length.out = n)
  lsp <- Matrix::sparseMatrix(i = seq_len(n), j = idx, x = 1, dims = c(n, nrow(pred$cells)))
  times <- data.frame(
    timestamp = as.POSIXct("2026-01-01 00:00:00", tz = "UTC") + (seq_len(n) - 1L) * 3600 * 6,
    type = rep(c("o", rep("p", 9L)), length.out = n),
    obs = seq_len(n),
    id = "a",
    seg = 1L,
    dt = c(0, rep(6, n - 1L)),
    row = seq_len(n),
    stringsAsFactors = FALSE
  )
  big_pred <- structure(
    list(local_state_prob = lsp, times = times, cells = pred$cells),
    class = c("ctmc_pred", "list")
  )

  # 500 total rows, 50 observed -> auto shows only the 50 observed points
  p_auto <- plot(big_pred)
  b_auto <- ggplot2::ggplot_build(p_auto)
  pt_layer <- b_auto$data[[length(b_auto$data)]]
  expect_equal(nrow(pt_layer), 50L)

  # Time colorbar stays compact (<= 5 labels)
  col_scale <- b_auto$plot$scales$get_scales("colour")
  expect_lte(length(col_scale$get_labels()), 5L)

  # All >100 observed -> auto suppresses points completely
  big_pred$times$type <- "o"
  p_dense <- plot(big_pred)
  b_dense <- ggplot2::ggplot_build(p_dense)
  expect_false(any(vapply(p_dense$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1))))
})

test_that("plot.ctmc_pred validates inputs", {
  pred <- make_mock_pred()

  expect_error(plot(pred, id = "missing"), "No predicted rows remain")
  expect_error(plot(pred, bg = "not_a_raster"), "SpatRaster")
  expect_error(plot(pred, obs = data.frame(a = 1)), "'x' and 'y' columns")
  expect_error(plot(pred, facet = "bad"), "'facet' must be")
  expect_error(plot(pred, time_range = 1), "length-2 vector")

  legacy <- list(local_state_prob = pred$local_state_prob, times = pred$times)
  class(legacy) <- c("ctmc_pred", "list")
  expect_error(plot(legacy), "Cell coordinates")
})
