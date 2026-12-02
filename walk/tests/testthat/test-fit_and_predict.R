make_fit_predict_fixture <- function() {
  r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
  xy <- terra::crds(r)
  terra::values(r) <- -0.15 * ((xy[, 1] - 2.5)^2 + (xy[, 2] - 2.5)^2)
  names(r) <- "hab"

  cells_seq <- c(7, 8, 13, 14, 13, 12, 13, 18, 13, 8, 13, 14)
  n <- length(cells_seq)
  L <- Matrix::sparseMatrix(i = seq_len(n), j = cells_seq, x = 1, dims = c(n, 25))
  times <- data.frame(
    obs = seq_len(n),
    id = rep(c("a", "b"), each = 6L),
    seg = rep(c(1L, 2L), each = 6L),
    timestamp = as.POSIXct("2026-01-01 00:00:00", tz = "UTC") + c(0:5, 0:5) * 3600,
    dt = rep(c(0, rep(1, 5L)), 2L),
    stringsAsFactors = FALSE
  )
  attr(times, "time_unit") <- "hours"
  wdata <- make_walk_data(list(L = L, times = times), r, grad = "hab")
  wdata$q_m$d_hab <- 0.5 * (wdata$q_m$hab - wdata$q_m$from_hab)
  list(wdata = wdata, cells_seq = cells_seq)
}

test_that("fit_ctmc converges for mult, sde, and logistic forms and analytic vs FD gradients agree", {
  fx <- make_fit_predict_fixture()
  wdata <- fx$wdata

  ctrl_log <- ctmc_control(
    form = "logistic",
    q_r = ctmc_model(~1, link = "log"),
    q_m = ctmc_model(~hab),
    delta = "stationary"
  )
  fit_grad <- suppressMessages(fit_ctmc(wdata, model_parameters = ctrl_log, gradient = TRUE, hessian = TRUE))
  fit_fd <- suppressMessages(fit_ctmc(wdata, model_parameters = ctrl_log, gradient = FALSE, hessian = FALSE))

  expect_equal(fit_grad$opt$convergence, 0)
  expect_equal(fit_fd$opt$convergence, 0)
  expect_equal(fit_grad$par, fit_fd$par, tolerance = 1e-3)
  expect_equal(fit_grad$log_lik, fit_fd$log_lik, tolerance = 1e-4)

  # Positive preference for center habitat
  expect_gt(stats::coef(fit_grad)[["q_m:hab"]], 0)

  # Also verify mult and sde forms optimize cleanly
  ctrl_mult <- ctmc_control(
    form = "mult",
    q_r = ctmc_model(~1, link = "log"),
    q_m = ctmc_model(~d_hab, link = "log"),
    norm = FALSE,
    delta = "stationary"
  )
  fit_mult <- suppressMessages(fit_ctmc(wdata, model_parameters = ctrl_mult, hessian = FALSE))
  expect_equal(fit_mult$opt$convergence, 0)

  ctrl_sde <- ctmc_control(
    form = "sde",
    q_r = ctmc_model(~1, link = "log"),
    q_m = ctmc_model(~hab_grad),
    delta = "uniform",
    sde_a = 10
  )
  fit_sde <- suppressMessages(fit_ctmc(wdata, model_parameters = ctrl_sde, hessian = FALSE))
  expect_equal(fit_sde$opt$convergence, 0)
})

test_that("predict_ctmc produces normalized distributions, exact observed anchors, and sparse/dense parity", {
  fx <- make_fit_predict_fixture()
  wdata <- fx$wdata
  ctrl <- ctmc_control(
    form = "logistic",
    q_r = ctmc_model(~1, link = "log"),
    q_m = ctmc_model(~hab),
    delta = "stationary"
  )
  fit <- suppressMessages(fit_ctmc(wdata, model_parameters = ctrl, hessian = FALSE))

  t0 <- wdata$times$timestamp[1]
  aux_ts <- t0 + c(1800, 5400, 12600)

  pred_sp <- predict_ctmc(fit, wdata, aux_timestamp = aux_ts, sparse = TRUE)
  pred_dn <- predict_ctmc(fit, wdata, aux_timestamp = aux_ts, sparse = FALSE)

  expect_s3_class(pred_sp, "ctmc_pred")
  expect_s4_class(pred_sp$local_state_prob, "dgCMatrix")
  expect_true(is.matrix(pred_dn$local_state_prob))
  expect_equal(as.matrix(pred_sp$local_state_prob), pred_dn$local_state_prob, tolerance = 1e-12)

  # 12 observed rows + 3 aux times in each of the 2 segments = 18 rows
  expect_equal(nrow(pred_sp$times), 18L)
  expect_equal(sum(pred_sp$times$type == "o"), 12L)
  expect_equal(sum(pred_sp$times$type == "p"), 6L)

  # Every row is a valid probability distribution
  rs <- as.numeric(Matrix::rowSums(pred_sp$local_state_prob))
  expect_equal(rs, rep(1, 18L), tolerance = 1e-5)
  expect_true(all(pred_sp$local_state_prob@x >= 0))

  # At exact observed timestamps (delta likelihood), posterior mass = 1 at observed cell
  obs_rows <- which(pred_sp$times$type == "o")
  obs_probs <- pred_sp$local_state_prob[cbind(obs_rows, fx$cells_seq)]
  expect_equal(as.numeric(obs_probs), rep(1, 12L), tolerance = 1e-8)

  # Segment starts reset dt to 0
  seg_starts <- which(c(TRUE, pred_sp$times$seg[-1] != pred_sp$times$seg[-nrow(pred_sp$times)]))
  expect_equal(pred_sp$times$dt[seg_starts], c(0, 0))
})
