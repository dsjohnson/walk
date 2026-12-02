make_small_walk_fixture <- function(fit_model = FALSE) {
  r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6, ymin = 0, ymax = 6)
  xy <- terra::crds(r)
  terra::values(r) <- -0.1 * ((xy[, 1] - 3)^2 + (xy[, 2] - 3)^2)
  names(r) <- "hab"

  mask_r <- r
  terra::values(mask_r) <- 1
  terra::values(mask_r)[c(15, 16)] <- NA

  L <- Matrix::sparseMatrix(
    i = 1:6,
    j = c(8, 9, 10, 21, 22, 28),
    x = 1,
    dims = c(6, terra::ncell(r))
  )
  times <- data.frame(
    obs = 1:6,
    id = c("a", "a", "a", "b", "b", "b"),
    seg = c(1L, 1L, 1L, 2L, 2L, 2L),
    timestamp = as.POSIXct("2026-01-01 00:00:00", tz = "UTC") + c(0, 1, 2, 0, 1, 2) * 3600,
    dt = c(0, 1, 1, 0, 1, 1),
    stringsAsFactors = FALSE
  )
  attr(times, "time_unit") <- "hours"
  pdata <- list(L = L, times = times)

  wdata <- make_walk_data(pdata, r, rast_mask = mask_r)
  ctrl <- ctmc_control(
    form = "logistic",
    q_r = ctmc_model(~1, link = "log"),
    q_m = ctmc_model(~hab),
    delta = "stationary"
  )
  fit <- fit_ctmc(
    wdata,
    model_parameters = ctrl,
    start = list(beta_q_r = 0, beta_q_m = 1),
    fit = fit_model,
    hessian = fit_model
  )
  ud <- get_lim_ud(fit, hpd = c(0.5, 0.95))
  pred <- predict_ctmc(fit, wdata, aux_timestamp = times$timestamp[1] + 1800)

  list(wdata = wdata, ctrl = ctrl, fit = fit, ud = ud, pred = pred, obs = data.frame(x = c(1.5, 2.5), y = c(4.5, 4.5)))
}

test_that("fit_ctmc and get_lim_ud return expected S3 classes and coordinates", {
  fx <- make_small_walk_fixture(fit_model = FALSE)

  expect_s3_class(fx$wdata, "walk_ddl")
  expect_s3_class(fx$ctrl, "ctmc_cont")
  expect_s3_class(fx$ctrl$q_r, "ctmc_mod")
  expect_s3_class(fx$fit, "ctmc_fit")
  expect_s3_class(fx$ud, c("ctmc_ud", "data.frame"))
  expect_s3_class(fx$pred, "ctmc_pred")

  expect_named(fx$fit$data_list$cell_map, c("cell", "cellx", "x", "y"))
  expect_named(fx$ud, c("cell", "cellx", "x", "y", "ud", "hpd_50", "hpd_95"))
})

test_that("print methods run cleanly and invisibly return x", {
  fx <- make_small_walk_fixture(fit_model = FALSE)

  out_mod <- capture.output(ret_mod <- print(fx$ctrl$q_r))
  expect_identical(ret_mod, fx$ctrl$q_r)
  expect_match(paste(out_mod, collapse = "\n"), "CTMC model component")

  out_cont <- capture.output(ret_cont <- print(fx$ctrl))
  expect_identical(ret_cont, fx$ctrl)
  expect_match(paste(out_cont, collapse = "\n"), "CTMC model specification")

  out_ddl <- capture.output(ret_ddl <- print(fx$wdata))
  expect_identical(ret_ddl, fx$wdata)
  expect_match(paste(out_ddl, collapse = "\n"), "walk_ddl")

  out_fit <- capture.output(ret_fit <- print(fx$fit))
  expect_identical(ret_fit, fx$fit)
  expect_match(paste(out_fit, collapse = "\n"), "CTMC movement model fit")
  expect_match(paste(out_fit, collapse = "\n"), "Residency parameters")

  out_ud <- capture.output(ret_ud <- print(fx$ud, n = 4))
  expect_identical(ret_ud, fx$ud)
  expect_match(paste(out_ud, collapse = "\n"), "CTMC limiting utilization distribution")
  expect_match(paste(out_ud, collapse = "\n"), "HPD cols")
  expect_match(paste(out_ud, collapse = "\n"), "more rows")

  out_pred <- capture.output(ret_pred <- print(fx$pred))
  expect_identical(ret_pred, fx$pred)
  expect_match(paste(out_pred, collapse = "\n"), "CTMC movement path prediction")
  expect_match(paste(out_pred, collapse = "\n"), "observed")
})

test_that("plot.ctmc_ud plots UD, log(UD), HPD columns, and obs overlay", {
  fx <- make_small_walk_fixture(fit_model = FALSE)

  p_ud <- plot(fx$ud)
  expect_s3_class(p_ud, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_ud))

  p_log <- plot(fx$ud, trans = "log")
  expect_s3_class(p_log, "ggplot")
  expect_no_warning(b_log <- ggplot2::ggplot_build(p_log))
  expect_equal(b_log$plot$scales$get_scales("fill")$name, "log(UD)")

  p_logfn <- plot(fx$ud, trans = log)
  expect_s3_class(p_logfn, "ggplot")
  expect_no_warning(b_logfn <- ggplot2::ggplot_build(p_logfn))
  expect_equal(b_logfn$plot$scales$get_scales("fill")$name, "log(UD)")

  p_hpd <- plot(fx$ud, col = "hpd_95", obs = fx$obs)
  expect_s3_class(p_hpd, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_hpd))

  # Backwards compatibility: ud without x/y using walk_data fallback
  ud_old <- fx$ud[, c("cell", "cellx", "ud")]
  class(ud_old) <- c("ctmc_ud", "data.frame")
  p_old <- plot(ud_old, walk_data = fx$wdata)
  expect_s3_class(p_old, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_old))
})

test_that("plot.ctmc_fit plots ud, residence, and rate surfaces", {
  fx <- make_small_walk_fixture(fit_model = FALSE)

  p_ud <- plot(fx$fit)
  expect_s3_class(p_ud, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_ud))

  p_log <- plot(fx$fit, what = "ud", trans = "log", obs = fx$obs)
  expect_s3_class(p_log, "ggplot")
  expect_no_warning(b_log <- ggplot2::ggplot_build(p_log))
  expect_equal(b_log$plot$scales$get_scales("fill")$name, "log(UD)")

  p_hpd <- plot(fx$fit, what = "ud", hpd = 0.95)
  expect_s3_class(p_hpd, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_hpd))

  p_res <- plot(fx$fit, what = "residence", trans = log)
  expect_s3_class(p_res, "ggplot")
  expect_no_warning(b_res <- ggplot2::ggplot_build(p_res))
  expect_equal(b_res$plot$scales$get_scales("fill")$name, "log(E[residence])")

  p_rate <- plot(fx$fit, what = "rate")
  expect_s3_class(p_rate, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_rate))
})

test_that("plot.walk_ddl plots covariates and observation locations", {
  fx <- make_small_walk_fixture(fit_model = FALSE)

  p_cov <- plot(fx$wdata)
  expect_s3_class(p_cov, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_cov))

  p_noobs <- plot(fx$wdata, col = "hab", show_obs = FALSE)
  expect_s3_class(p_noobs, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p_noobs))
})
