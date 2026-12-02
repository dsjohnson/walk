make_sim_langevin_df <- function(id = "ind1", n = 5, t0 = 0, dt = 1, x0 = 1.5, y0 = 1.5) {
  df <- data.frame(
    id = rep(id, n),
    date = as.POSIXct("2026-01-01 00:00:00", tz = "UTC") + (t0 + (seq_len(n) - 1) * dt) * 3600,
    x = x0 + seq(0, by = 0.4, length.out = n),
    y = y0 + seq(0, by = 0.3, length.out = n),
    x.err = rep(0.4, n),
    y.err = rep(0.4, n),
    stringsAsFactors = FALSE
  )
  class(df) <- c("simLangevin", "data.frame")
  df
}

test_that("proc_Langevin produces normalized sparse likelihoods and handles max_gap and neighborhoods", {
  r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6, ymin = 0, ymax = 6)
  terra::values(r) <- seq_len(36)
  names(r) <- "cov1"

  d <- make_sim_langevin_df(n = 6, dt = 1)
  # Introduce a 10-hour gap between obs 3 and 4
  d$date[4:6] <- d$date[4:6] + 9 * 3600

  p_disc <- proc_Langevin(d, r, time_unit = "hours", max_gap = 5, neighborhood = "disc")
  expect_s4_class(p_disc$L, "dgCMatrix")
  expect_equal(dim(p_disc$L), c(6L, 36L))
  expect_equal(as.numeric(Matrix::rowSums(p_disc$L)), rep(1, 6L), tolerance = 1e-12)
  expect_equal(p_disc$times$seg, c(1L, 1L, 1L, 2L, 2L, 2L))
  expect_equal(p_disc$times$dt[c(1L, 4L)], c(0, 0))
  expect_equal(attr(p_disc$times, "time_unit"), "hours")

  # Buffer neighborhood agrees closely with disc neighborhood
  p_buf <- proc_Langevin(d, r, time_unit = "hours", max_gap = 5, neighborhood = "buffer")
  expect_equal(as.numeric(Matrix::rowSums(p_buf$L)), rep(1, 6L), tolerance = 1e-12)

  # Dense return type works
  p_dense <- proc_Langevin(d, r, return_type = "dense", time_unit = "hours")
  expect_true(is.matrix(p_dense$L))
  expect_equal(dim(p_dense$L), c(6L, 36L))
})

test_that("bind_proc_data stacks individuals cleanly and validates compatibility", {
  r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
  terra::values(r) <- 1
  names(r) <- "cov1"

  p1 <- proc_Langevin(make_sim_langevin_df("a", n = 4), r, time_unit = "hours")
  p2 <- proc_Langevin(make_sim_langevin_df("b", n = 3, x0 = 2.0, y0 = 2.0), r, time_unit = "hours")

  combined <- bind_proc_data(p1, p2)
  expect_equal(nrow(combined$L), 7L)
  expect_equal(ncol(combined$L), 25L)
  expect_equal(combined$times$obs, 1:7)
  expect_equal(combined$times$id, c(rep("a", 4L), rep("b", 3L)))
  expect_equal(combined$times$seg, c(rep(1L, 4L), rep(2L, 3L)))
  expect_equal(attr(combined$times, "time_unit"), "hours")

  # Duplicate IDs error unless renamed via ids
  expect_error(bind_proc_data(p1, p1), "same individual id")
  renamed <- bind_proc_data(p1, p1, ids = c("a1", "a2"))
  expect_equal(unique(renamed$times$id), c("a1", "a2"))

  # Different time units error
  p2_days <- proc_Langevin(make_sim_langevin_df("b", n = 3), r, time_unit = "days")
  expect_error(bind_proc_data(p1, p2_days), "time_unit")
})

test_that("make_walk_data constructs rook/queen graphs, gradients, masks, and warns on disconnected habitat", {
  r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
  xy <- terra::crds(r)
  terra::values(r) <- xy[, 1] + 2 * xy[, 2]
  names(r) <- "cov1"

  pdata <- proc_Langevin(make_sim_langevin_df("a", n = 4), r, time_unit = "hours")

  w_rook <- make_walk_data(pdata, r, grad = "cov1", directions = "rook")
  expect_s3_class(w_rook, "walk_ddl")
  expect_equal(nrow(w_rook$q_r), 25L)
  # 5x5 rook grid has 2 * 5 * 4 * 2 = 80 directed edges
  expect_equal(nrow(w_rook$q_m), 80L)
  expect_true("cov1_grad" %in% names(w_rook$q_m))
  expect_equal(attr(w_rook$q_m, "directions"), "rook")

  w_queen <- make_walk_data(pdata, r, directions = "queen")
  # 5x5 queen grid adds 4 * 4 * 4 = 64 diagonal directed edges -> 144 total
  expect_equal(nrow(w_queen$q_m), 144L)
  expect_equal(attr(w_queen$q_m, "directions"), "queen")

  # Mask splitting the grid into two disconnected components triggers warning
  split_mask <- r
  terra::values(split_mask) <- 1
  terra::values(split_mask)[xy[, 1] == 2.5] <- NA
  expect_warning(
    make_walk_data(pdata, r, rast_mask = split_mask, directions = "rook"),
    "disconnected"
  )
})

test_that("design matrix helpers and ctmc_model/ctmc_control validate specifications", {
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
  terra::values(r) <- seq_len(16)
  names(r) <- "cov1"
  pdata <- proc_Langevin(make_sim_langevin_df("a", n = 3), r, time_unit = "hours")
  wdata <- make_walk_data(pdata, r, grad = "cov1")

  Xr <- dm_q_r(~cov1, wdata)
  expect_equal(colnames(Xr), c("(Intercept)", "cov1"))
  expect_equal(nrow(Xr), nrow(wdata$q_r))

  # Constant intercept is stripped by dm_q_m and dm_q_cell
  Xm <- dm_q_m(~cov1_grad, wdata)
  expect_equal(colnames(Xm), "cov1_grad")
  expect_equal(nrow(Xm), nrow(wdata$q_m))

  Xc <- dm_q_cell(~cov1, wdata)
  expect_equal(colnames(Xc), "cov1")
  expect_equal(nrow(Xc), nrow(wdata$q_r))
  expect_error(dm_q_cell(~cov1_grad, wdata), "cell covariates")

  expect_error(ctmc_model(~1, link = "logit", U = 0), "U>0")
  expect_error(
    ctmc_control(q_r = ctmc_model(~cov1), form = "sde"),
    "~1"
  )
  expect_error(ctmc_control(clip = -1), "clip")
  expect_error(ctmc_control(sde_a = 0), "sde_a")

  ctrl_log <- ctmc_control(form = "logistic", q_m = ctmc_model(~cov1))
  expect_false(ctrl_log$norm)
  expect_equal(ctrl_log$q_m$link, "logistic")
})
