make_tiny_fit_data <- function() {
  r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
  xy <- terra::crds(r)
  terra::values(r) <- -0.15 * ((xy[, 1] - 2.5)^2 + (xy[, 2] - 2.5)^2)
  names(r) <- "hab"

  # Track staying near the center so parameters are well-identified
  cells_seq <- c(7, 8, 13, 14, 13, 12, 13, 18, 13, 8, 13, 14)
  n <- length(cells_seq)
  L <- Matrix::sparseMatrix(i = seq_len(n), j = cells_seq, x = 1, dims = c(n, terra::ncell(r)))
  times <- data.frame(
    obs = seq_len(n),
    id = rep(c("a", "b"), each = n / 2L),
    seg = rep(c(1L, 2L), each = n / 2L),
    timestamp = as.POSIXct("2026-01-01 00:00:00", tz = "UTC") +
      c(0:(n / 2L - 1L), 0:(n / 2L - 1L)) * 3600,
    dt = rep(c(0, rep(1, n / 2L - 1L)), 2L),
    stringsAsFactors = FALSE
  )
  attr(times, "time_unit") <- "hours"
  make_walk_data(list(L = L, times = times), r)
}

test_that("coef, vcov, logLik, nobs, AIC, BIC, and confint work on fitted ctmc_fit", {
  wdata <- make_tiny_fit_data()
  ctrl1 <- ctmc_control(
    form = "logistic",
    q_r = ctmc_model(~1, link = "log"),
    q_m = ctmc_model(~hab),
    delta = "stationary"
  )
  ctrl0 <- ctmc_control(
    form = "logistic",
    q_r = ctmc_model(~1, link = "log"),
    q_m = ctmc_model(~1),
    delta = "stationary"
  )

  fit1 <- suppressMessages(fit_ctmc(wdata, model_parameters = ctrl1, hessian = TRUE))
  fit0 <- suppressMessages(fit_ctmc(wdata, model_parameters = ctrl0, hessian = FALSE))

  cf <- stats::coef(fit1)
  expect_named(cf, c("q_r:(Intercept)", "q_m:hab"))
  expect_equal(unname(cf), fit1$par)

  V <- stats::vcov(fit1)
  expect_equal(dim(V), c(2L, 2L))
  expect_equal(rownames(V), names(cf))
  expect_equal(colnames(V), names(cf))
  expect_equal(V, t(V))
  expect_null(stats::vcov(fit0))

  expect_equal(stats::nobs(fit1), nrow(wdata$L))

  ll1 <- stats::logLik(fit1)
  expect_s3_class(ll1, "logLik")
  expect_equal(as.numeric(ll1), fit1$log_lik)
  expect_equal(attr(ll1, "df"), length(fit1$par))
  expect_equal(attr(ll1, "nobs"), nrow(wdata$L))

  expect_equal(stats::AIC(fit1), fit1$aic)
  aic_cmp <- stats::AIC(fit1, fit0)
  expect_s3_class(aic_cmp, "data.frame")
  expect_equal(rownames(aic_cmp), c("fit1", "fit0"))
  expect_equal(aic_cmp$df, c(length(fit1$par), length(fit0$par)))
  expect_equal(aic_cmp$AIC, c(fit1$aic, fit0$aic))

  expect_equal(stats::BIC(fit1), -2 * fit1$log_lik + log(nrow(wdata$L)) * length(fit1$par))

  ci <- stats::confint(fit1, level = 0.95)
  expect_equal(dim(ci), c(2L, 2L))
  expect_equal(rownames(ci), names(cf))
  expect_equal(colnames(ci), c("2.5 %", "97.5 %"))
  se <- sqrt(diag(V))
  expect_equal(ci[, 1L], cf - stats::qnorm(0.975) * se)
  expect_equal(ci[, 2L], cf + stats::qnorm(0.975) * se)

  ci_sub <- stats::confint(fit1, parm = "q_m:hab")
  expect_equal(rownames(ci_sub), "q_m:hab")
  expect_equal(nrow(ci_sub), 1L)

  expect_error(stats::confint(fit0), "Variance-covariance matrix is not available")
})

test_that("summary.ctmc_fit and print.summary.ctmc_fit work with and without vcov and outlier p", {
  wdata <- make_tiny_fit_data()
  ctrl <- ctmc_control(
    form = "logistic",
    q_r = ctmc_model(~1, link = "log"),
    q_m = ctmc_model(~hab),
    p = TRUE,
    delta = "stationary"
  )

  fit_full <- suppressMessages(fit_ctmc(wdata, model_parameters = ctrl, hessian = TRUE))
  s_full <- summary(fit_full)
  expect_s3_class(s_full, "summary.ctmc_fit")
  expect_equal(s_full$aic, fit_full$aic)
  expect_equal(s_full$n_obs, nrow(wdata$L))
  expect_equal(ncol(s_full$coefficients$q_r), 6L)
  expect_equal(ncol(s_full$coefficients$q_m), 6L)
  expect_equal(ncol(s_full$coefficients$p), 6L)
  expect_equal(length(s_full$outlier_prob), 3L)

  out_full <- capture.output(ret_full <- print(s_full))
  expect_identical(ret_full, s_full)
  txt_full <- paste(out_full, collapse = "\n")
  expect_match(txt_full, "Summary of CTMC movement model fit")
  expect_match(txt_full, "Fit criteria")
  expect_match(txt_full, "Back-transformed outlier probability")

  # Unfitted object (fit = FALSE, hessian = FALSE)
  fit_unopt <- fit_ctmc(wdata, model_parameters = ctrl, fit = FALSE, hessian = FALSE)
  s_unopt <- summary(fit_unopt)
  expect_s3_class(s_unopt, "summary.ctmc_fit")
  expect_false(s_unopt$fitted)
  expect_false(s_unopt$has_vcov)
  expect_equal(ncol(s_unopt$coefficients$q_r), 1L)
  expect_equal(as.numeric(stats::logLik(fit_unopt)), -0.5 * fit_unopt$opt$objective)

  out_unopt <- capture.output(ret_unopt <- print(s_unopt))
  expect_identical(ret_unopt, s_unopt)
  expect_match(paste(out_unopt, collapse = "\n"), "not optimized")
})
