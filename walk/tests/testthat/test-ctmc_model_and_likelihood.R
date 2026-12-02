make_4x4_walk_data <- function() {
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
  xy <- terra::crds(r)
  terra::values(r) <- -0.2 * ((xy[, 1] - 2)^2 + (xy[, 2] - 2)^2)
  names(r) <- "hab"

  L <- Matrix::sparseMatrix(
    i = 1:8,
    j = c(6, 7, 11, 10, 6, 10, 11, 7),
    x = 1,
    dims = c(8, 16)
  )
  times <- data.frame(
    obs = 1:8,
    id = rep(c("a", "b"), each = 4L),
    seg = rep(c(1L, 2L), each = 4L),
    timestamp = c(0, 1, 2, 3, 0, 1, 2, 3),
    dt = c(0, 1, 1, 1, 0, 1, 1, 1),
    stringsAsFactors = FALSE
  )
  wdata <- make_walk_data(list(L = L, times = times), r, grad = "hab")
  wdata$q_m$d_hab <- 0.5 * (wdata$q_m$hab - wdata$q_m$from_hab)
  wdata
}

test_that("get_Q builds valid irreducible CTMC generators for mult, sde, and logistic forms", {
  wdata <- make_4x4_walk_data()

  specs <- list(
    mult = ctmc_control(
      form = "mult",
      q_r = ctmc_model(~hab, link = "log"),
      q_m = ctmc_model(~d_hab, link = "log"),
      clip = 5
    ),
    sde = ctmc_control(
      form = "sde",
      q_r = ctmc_model(~1, link = "log"),
      q_m = ctmc_model(~hab_grad),
      sde_a = 10
    ),
    logistic = ctmc_control(
      form = "logistic",
      q_r = ctmc_model(~1, link = "log"),
      q_m = ctmc_model(~hab)
    )
  )

  for (nm in names(specs)) {
    fit <- fit_ctmc(wdata, model_parameters = specs[[nm]], fit = FALSE, hessian = FALSE)
    Q <- get_Q(fit)
    expect_equal(dim(Q), c(16L, 16L))
    expect_equal(as.numeric(Matrix::rowSums(Q)), rep(0, 16L), tolerance = 1e-12)
    expect_true(all(Matrix::diag(Q) < 0))
    off_diag <- Q - Matrix::Diagonal(x = Matrix::diag(Q))
    expect_true(all(off_diag@x >= 0))
    expect_true(check_irreducibility(Q)$irreducible)
    if (nm == "mult") {
      expect_true(all(-Matrix::diag(Q) <= 5 + 1e-12))
    }
  }
})

test_that("get_lim_ud and lim_ud_logistic satisfy stationary equations and analytic gradients", {
  wdata <- make_4x4_walk_data()
  ctrl <- ctmc_control(
    form = "logistic",
    q_r = ctmc_model(~hab, link = "log"),
    q_m = ctmc_model(~hab),
    delta = "stationary"
  )
  fit <- fit_ctmc(
    wdata,
    model_parameters = ctrl,
    start = list(beta_q_r = c(0.1, -0.3), beta_q_m = 0.8),
    fit = FALSE,
    hessian = FALSE
  )

  ud_closed <- get_lim_ud(fit, method = "closed", hpd = c(0.5, 0.95))
  ud_lu <- get_lim_ud(fit, method = "lu")

  expect_equal(sum(ud_closed$ud), 1, tolerance = 1e-12)
  expect_true(all(ud_closed$ud > 0))
  expect_equal(ud_closed$ud, ud_lu$ud, tolerance = 1e-10)

  # Stationary equation: pi' Q = 0
  Q <- get_Q(fit)
  expect_lt(max(abs(as.numeric(ud_closed$ud %*% Q))), 1e-10)

  # HPD columns keep cells with cumulative mass <= target and nest properly
  s50 <- sum(ud_closed$hpd_50, na.rm = TRUE)
  s95 <- sum(ud_closed$hpd_95, na.rm = TRUE)
  expect_gt(s50, 0)
  expect_lte(s50, 0.5)
  expect_gt(s95, s50)
  expect_lte(s95, 0.95)
  expect_true(all(!is.na(ud_closed$hpd_95[!is.na(ud_closed$hpd_50)])))

  # Analytic gradient of closed-form logistic UD matches numDeriv::jacobian
  lu_g <- lim_ud_logistic(fit$par, fit$data_list, grad = TRUE)
  fd_g <- numDeriv::jacobian(
    function(p) lim_ud_logistic(p, fit$data_list, grad = FALSE)$ud,
    fit$par
  )
  expect_equal(lu_g$dud, fd_g, tolerance = 1e-6)
})

test_that("ctmc_n2ll, ctmc_n2ll_joint, and analytic ctmc_n2ll_grad agree across model forms", {
  wdata <- make_4x4_walk_data()

  # Single-segment equivalence of ctmc_n2ll and ctmc_n2ll_joint
  w1 <- wdata
  w1$L <- wdata$L[1:4, , drop = FALSE]
  w1$times <- wdata$times[1:4, , drop = FALSE]
  ctrl_m <- ctmc_control(
    form = "mult",
    q_r = ctmc_model(~1, link = "log"),
    q_m = ctmc_model(~d_hab, link = "log"),
    delta = "uniform"
  )
  f1 <- fit_ctmc(w1, model_parameters = ctrl_m, start = list(beta_q_r = 0.2, beta_q_m = 0.5), fit = FALSE, hessian = FALSE)
  expect_equal(
    as.numeric(ctmc_n2ll(f1$par, f1$data_list)),
    as.numeric(ctmc_n2ll_joint(f1$par, f1$data_list)),
    tolerance = 1e-7
  )

  # Multi-segment by_segment sums to joint total, and analytic gradient matches finite differences
  cases <- list(
    mult = list(
      ctrl = ctmc_control(
        form = "mult",
        q_r = ctmc_model(~hab, link = "log"),
        q_m = ctmc_model(~d_hab, link = "log"),
        delta = "stationary"
      ),
      start = list(beta_q_r = c(0.1, -0.2), beta_q_m = 0.4)
    ),
    sde = list(
      ctrl = ctmc_control(
        form = "sde",
        q_r = ctmc_model(~1, link = "log"),
        q_m = ctmc_model(~hab_grad),
        delta = "uniform",
        sde_a = 10
      ),
      start = list(beta_q_r = 0.2, beta_q_m = 0.6)
    ),
    logistic = list(
      ctrl = ctmc_control(
        form = "logistic",
        q_r = ctmc_model(~1, link = "logit", L = 0, U = 10),
        q_m = ctmc_model(~hab),
        p = TRUE,
        delta = "stationary"
      ),
      start = list(beta_q_r = -0.5, beta_q_m = 0.7, logit_p = stats::qlogis(0.05))
    )
  )

  for (nm in names(cases)) {
    f <- fit_ctmc(
      wdata,
      model_parameters = cases[[nm]]$ctrl,
      start = cases[[nm]]$start,
      fit = FALSE,
      hessian = FALSE
    )
    expect_true(grad_supported(f$data_list))

    n2ll_tot <- ctmc_n2ll_joint(f$par, f$data_list, by_segment = FALSE)
    n2ll_seg <- ctmc_n2ll_joint(f$par, f$data_list, by_segment = TRUE)
    expect_equal(length(n2ll_seg), 2L)
    expect_equal(sum(n2ll_seg), as.numeric(n2ll_tot), tolerance = 1e-10)

    g_val <- ctmc_n2ll_grad(f$par, f$data_list)
    expect_equal(as.numeric(g_val), as.numeric(n2ll_tot), tolerance = 1e-8)

    fd <- numDeriv::grad(function(p) ctmc_n2ll_joint(p, f$data_list), f$par)
    expect_equal(attr(g_val, "gradient"), fd, tolerance = 1e-5)
  }
})

test_that("sde_drift_check reports zero extra diffusion at Inf and decreases with larger sde_a", {
  wdata <- make_4x4_walk_data()
  ctrl <- ctmc_control(
    form = "sde",
    q_r = ctmc_model(~1, link = "log"),
    q_m = ctmc_model(~hab_grad),
    sde_a = 5
  )
  fit <- fit_ctmc(
    wdata,
    model_parameters = ctrl,
    start = list(beta_q_r = 0, beta_q_m = 0.5),
    fit = FALSE,
    hessian = FALSE
  )

  chk <- sde_drift_check(fit, sde_a = c(2, 20, Inf))
  expect_equal(nrow(chk), 3L)
  expect_equal(chk$rel_extra_max[3], 0)
  expect_equal(chk$prop_smoothed[3], 0)
  expect_gt(chk$rel_extra_median[1], chk$rel_extra_median[2])
})
