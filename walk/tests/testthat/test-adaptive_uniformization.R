make_hotspot_fixture <- function(nrow = 12, ncol = 12, corner_val = 6.0) {
  r <- terra::rast(nrows = nrow, ncols = ncol, xmin = 0, xmax = ncol, ymin = 0, ymax = nrow)
  xy <- terra::crds(r)
  # Covariate is ~0 near bottom-left track, spikes sharply in top-right corner
  d_corner <- sqrt((xy[, 1] - (ncol - 0.5))^2 + (xy[, 2] - (nrow - 0.5))^2)
  terra::values(r) <- ifelse(d_corner < 1.5, corner_val, 0.05 * xy[, 1] / ncol)
  names(r) <- "hot"

  # Track stays in bottom-left 5x5 region (far from top-right hotspot)
  pts <- rbind(c(2.5, 2.5), c(3.5, 2.5), c(3.5, 3.5), c(4.5, 3.5), c(4.5, 4.5), c(3.5, 4.5))
  obs_cells <- terra::cellFromXY(r, pts)
  n <- length(obs_cells)
  L <- Matrix::sparseMatrix(i = seq_len(n), j = obs_cells, x = 1, dims = c(n, terra::ncell(r)))
  times <- data.frame(
    obs = seq_len(n),
    id = "a",
    seg = 1L,
    timestamp = as.POSIXct("2026-01-01 00:00:00", tz = "UTC") + (seq_len(n) - 1L) * 3600,
    dt = c(0, rep(1, n - 1L)),
    stringsAsFactors = FALSE
  )
  attr(times, "time_unit") <- "hours"
  wdata <- make_walk_data(list(L = L, times = times), r, grad = "hot")
  wdata$q_m$d_hot <- 0.5 * (wdata$q_m$hot - wdata$q_m$from_hot)
  wdata$q_m$g_hot <- (wdata$q_m$hot - wdata$q_m$from_hot) / wdata$q_m$h
  list(wdata = wdata, r = r)
}

test_that("step-adaptive uniformization matches global alpha_0 across mult, sde, and logistic forms", {
  fx <- make_hotspot_fixture(nrow = 10, ncol = 10, corner_val = 5.0)
  wdata <- fx$wdata

  cases <- list(
    logistic = list(
      ctrl = ctmc_control(
        form = "logistic",
        q_r = ctmc_model(~hot, link = "log"),
        q_m = ctmc_model(~hot),
        delta = "uniform"
      ),
      start = list(beta_q_r = c(0.0, 1.0), beta_q_m = 0.2)
    ),
    mult = list(
      ctrl = ctmc_control(
        form = "mult",
        q_r = ctmc_model(~hot, link = "log"),
        q_m = ctmc_model(~d_hot, link = "log"),
        norm = FALSE,
        delta = "uniform"
      ),
      start = list(beta_q_r = c(0.0, 1.0), beta_q_m = 0.3)
    ),
    sde = list(
      ctrl = ctmc_control(
        form = "sde",
        q_r = ctmc_model(~1, link = "log"),
        q_m = ctmc_model(~g_hot - 1),
        delta = "uniform",
        sde_a = 10
      ),
      start = list(beta_q_r = 0.0, beta_q_m = 1.5)
    )
  )

  aux_ts <- wdata$times$timestamp[1] + c(1800, 9000)

  for (nm in names(cases)) {
    fit <- fit_ctmc(
      wdata,
      model_parameters = cases[[nm]]$ctrl,
      start = cases[[nm]]$start,
      fit = FALSE,
      hessian = FALSE
    )

    # Exact parity with global alpha_0 baseline ctmc_n2ll()
    ll_global <- as.numeric(ctmc_n2ll(fit$par, fit$data_list))
    ll_adapt <- as.numeric(ctmc_n2ll_joint(fit$par, fit$data_list))
    expect_equal(ll_adapt, ll_global, tolerance = 1e-6)

    # Exact parity for analytic gradient (drop = 0 and drop = 1e-8) against tight FD reference
    dl_ref <- fit$data_list
    dl_ref$eq_prec <- 1e-12
    g_fd <- numDeriv::grad(function(p) ctmc_n2ll(p, dl_ref), fit$par, method.args = list(r = 2))
    for (dr in c(0, 1e-8)) {
      dl <- fit$data_list
      dl$drop <- dr
      g_adapt <- ctmc_n2ll_grad(fit$par, dl)
      expect_equal(as.numeric(g_adapt), ll_global, tolerance = 1e-5)
      expect_equal(attr(g_adapt, "gradient"), g_fd, tolerance = 1e-5)
    }

    # Exact parity of predict_ctmc (forward + backward) with global-alpha_0 dense ctmc_predict_arma
    pred_adapt <- predict_ctmc(fit, wdata, aux_timestamp = aux_ts, sparse = FALSE)
    dl <- fit$data_list
    Ntot <- nrow(pred_adapt$times)
    obs_idx <- which(pred_adapt$times$type == "o")
    Lpred <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(dl$ns, Ntot))
    Lpred[, obs_idx] <- dl$Lt
    ref <- walk:::ctmc_predict_arma(
      L = methods::as(Lpred, "dgCMatrix"),
      dt = pred_adapt$times$dt,
      ns = dl$ns,
      from_to = t(cbind(dl$from, dl$to)),
      Xb_q_r = as.matrix(dl$X_q_r %*% fit$par[dl$par_map$beta_q_r]),
      Xb_q_m = as.matrix(dl$X_q_m %*% fit$par[dl$par_map$beta_q_m]),
      p = 0,
      delta = matrix(dl$delta, nrow = 1),
      hij = dl$hij,
      eq_prec = dl$eq_prec,
      trunc_tol = 1e-8,
      link_r = walk:::link_r_code(dl),
      a_r = dl$a_r, l_r = dl$l_r, u_r = dl$u_r,
      link_m = walk:::link_m_code(dl),
      a_m = dl$a_m,
      form = walk:::form_code(dl),
      k = dl$k, norm = dl$norm, clip = dl$clip,
      sde_a = walk:::sde_a_of(dl)
    )
    expect_equal(unname(pred_adapt$local_state_prob), unname(ref), tolerance = 1e-6)
  }
})

test_that("step-adaptive restarts handle steep rate jumps encountered mid-step", {
  # Animal transitions across a sharp 30x rate boundary inside a single step
  r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6, ymin = 0, ymax = 6)
  xy <- terra::crds(r)
  terra::values(r) <- ifelse(xy[, 1] > 3, 3.5, 0.0)
  names(r) <- "fast"

  pts <- rbind(c(1.5, 3.5), c(2.5, 3.5), c(4.5, 3.5), c(2.5, 3.5))
  obs_cells <- terra::cellFromXY(r, pts)
  L <- Matrix::sparseMatrix(i = 1:4, j = obs_cells, x = 1, dims = c(4, 36))
  times <- data.frame(obs = 1:4, id = "a", seg = 1L, timestamp = 0:3, dt = c(0, 1, 1, 1))
  wdata <- make_walk_data(list(L = L, times = times), r)

  ctrl <- ctmc_control(
    form = "logistic",
    q_r = ctmc_model(~fast, link = "log"),
    q_m = ctmc_model(~fast),
    delta = "stationary"
  )
  fit <- fit_ctmc(
    wdata,
    model_parameters = ctrl,
    start = list(beta_q_r = c(-0.5, 1.0), beta_q_m = 0.2),
    fit = FALSE,
    hessian = FALSE
  )

  ll_ref <- as.numeric(ctmc_n2ll(fit$par, fit$data_list))
  ll_adapt <- as.numeric(ctmc_n2ll_joint(fit$par, fit$data_list))
  expect_equal(ll_adapt, ll_ref, tolerance = 1e-6)

  g_adapt <- ctmc_n2ll_grad(fit$par, fit$data_list)
  g_fd <- numDeriv::grad(function(p) ctmc_n2ll(p, fit$data_list), fit$par)
  expect_equal(as.numeric(g_adapt), ll_ref, tolerance = 1e-6)
  expect_equal(attr(g_adapt, "gradient"), g_fd, tolerance = 1e-4)

  pred <- predict_ctmc(fit, wdata, aux_timestamp = c(1.5, 2.5), sparse = TRUE)
  expect_equal(as.numeric(Matrix::rowSums(pred$local_state_prob)), rep(1, 6L), tolerance = 1e-5)
})

test_that("observed-support rate guard ignores distant spikes when p = FALSE and checks globally when p = TRUE", {
  fx <- make_hotspot_fixture(nrow = 10, ncol = 10, corner_val = 6.0)
  wdata <- fx$wdata

  ctrl_nop <- ctmc_control(
    form = "logistic",
    q_r = ctmc_model(~hot, link = "log"),
    q_m = ctmc_model(~hot),
    p = FALSE
  )
  fit_nop <- fit_ctmc(wdata, model_parameters = ctrl_nop, fit = FALSE, hessian = FALSE)
  guard_nop <- walk:::make_rate_guard(fit_nop$data_list, factor = 10)

  # Baseline point accepted
  expect_false(guard_nop(c(0, 0, 0)))
  # Increasing slope on 'hot' spikes distant corner by exp(6) ~ 403x,
  # while track cells barely move -> NOT rejected when p = FALSE
  expect_false(guard_nop(c(0, 1.0, 0)))
  # Spiking intercept raises rates everywhere (including track) by exp(4) ~ 55x -> rejected
  expect_true(guard_nop(c(4.0, 0, 0)))

  # With p = TRUE, all cells are active so distant corner spike IS rejected
  ctrl_p <- ctmc_control(
    form = "logistic",
    q_r = ctmc_model(~hot, link = "log"),
    q_m = ctmc_model(~hot),
    p = TRUE
  )
  fit_p <- fit_ctmc(wdata, model_parameters = ctrl_p, fit = FALSE, hessian = FALSE)
  guard_p <- walk:::make_rate_guard(fit_p$data_list, factor = 10)
  expect_false(guard_p(c(0, 0, 0, -3)))
  expect_true(guard_p(c(0, 1.0, 0, -3)))
})

test_that("p > 0 outlier mixture matches legacy global alpha_0 across mult, sde, and logistic forms", {
  r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6, ymin = 0, ymax = 6)
  xy <- terra::crds(r)
  cov_hab <- -0.1 * ((xy[, 1] - 3)^2 + (xy[, 2] - 3)^2)
  cov_hot <- ifelse(xy[, 1] > 4.5 & xy[, 2] > 4.5, 3.0, 0.0)
  stk <- c(r, r)
  terra::values(stk[[1]]) <- cov_hab
  terra::values(stk[[2]]) <- cov_hot
  names(stk) <- c("hab", "hot")

  # Single-segment track with a deliberate outlier jump to corner (5.5, 5.5) at obs 4
  pts <- rbind(c(1.5, 1.5), c(2.5, 1.5), c(2.5, 2.5), c(5.5, 5.5), c(2.5, 3.5), c(1.5, 3.5))
  obs_cells <- terra::cellFromXY(stk, pts)
  n <- length(obs_cells)
  L <- Matrix::sparseMatrix(i = seq_len(n), j = obs_cells, x = 1, dims = c(n, terra::ncell(stk)))
  times <- data.frame(obs = seq_len(n), id = "a", seg = 1L, timestamp = 0:(n - 1L), dt = c(0, rep(1, n - 1L)))
  wdata <- make_walk_data(list(L = L, times = times), stk)
  wdata$q_m$d_hab <- 0.5 * (wdata$q_m$hab - wdata$q_m$from_hab)
  wdata$q_m$g_hab <- (wdata$q_m$hab - wdata$q_m$from_hab) / wdata$q_m$h

  cases <- list(
    mult = list(
      ctrl = ctmc_control(
        form = "mult",
        q_r = ctmc_model(~hot, link = "log"),
        q_m = ctmc_model(~d_hab, link = "log"),
        p = TRUE, norm = FALSE, delta = "stationary"
      ),
      start = list(beta_q_r = c(-0.3, 0.5), beta_q_m = 0.4, logit_p = stats::qlogis(0.1))
    ),
    sde = list(
      ctrl = ctmc_control(
        form = "sde",
        q_r = ctmc_model(~1, link = "log"),
        q_m = ctmc_model(~g_hab - 1),
        p = TRUE, delta = "uniform", sde_a = 10
      ),
      start = list(beta_q_r = -0.3, beta_q_m = 0.5, logit_p = stats::qlogis(0.1))
    ),
    logistic = list(
      ctrl = ctmc_control(
        form = "logistic",
        q_r = ctmc_model(~hot, link = "log"),
        q_m = ctmc_model(~hab),
        p = TRUE, delta = "stationary"
      ),
      start = list(beta_q_r = c(-0.2, 0.5), beta_q_m = 0.5, logit_p = stats::qlogis(0.1))
    )
  )

  for (nm in names(cases)) {
    f0 <- fit_ctmc(wdata, model_parameters = cases[[nm]]$ctrl, start = cases[[nm]]$start, fit = FALSE, hessian = FALSE)
    dl_ref <- f0$data_list
    dl_ref$eq_prec <- 1e-12

    ll_ref <- as.numeric(ctmc_n2ll(f0$par, f0$data_list))
    ll_joint <- as.numeric(ctmc_n2ll_joint(f0$par, f0$data_list))
    expect_equal(ll_joint, ll_ref, tolerance = 1e-6)

    g_fd <- numDeriv::grad(function(p) ctmc_n2ll(p, dl_ref), f0$par, method.args = list(r = 2))
    for (dr in c(0, 1e-8)) {
      dl <- f0$data_list
      dl$drop <- dr
      g <- ctmc_n2ll_grad(f0$par, dl)
      expect_equal(as.numeric(g), ll_ref, tolerance = 1e-5)
      expect_equal(attr(g, "gradient"), g_fd, tolerance = 1e-5)
    }

    # Exact parity of predict_ctmc (p > 0) against legacy dense ctmc_predict_arma
    pred <- predict_ctmc(f0, wdata, aux_timestamp = c(1.5, 3.5), sparse = FALSE)
    dl <- f0$data_list
    Ntot <- nrow(pred$times)
    obs_idx <- which(pred$times$type == "o")
    Lpred <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(dl$ns, Ntot))
    Lpred[, obs_idx] <- dl$Lt
    ref <- walk:::ctmc_predict_arma(
      L = methods::as(Lpred, "dgCMatrix"),
      dt = pred$times$dt,
      ns = dl$ns,
      from_to = t(cbind(dl$from, dl$to)),
      Xb_q_r = as.matrix(dl$X_q_r %*% f0$par[dl$par_map$beta_q_r]),
      Xb_q_m = as.matrix(dl$X_q_m %*% f0$par[dl$par_map$beta_q_m]),
      p = stats::plogis(f0$par[dl$par_map$logit_p]),
      delta = matrix(
        if (is.character(dl$delta) && dl$delta == "stationary") get_lim_ud(f0)$ud else dl$delta,
        nrow = 1
      ),
      hij = dl$hij,
      eq_prec = dl$eq_prec,
      trunc_tol = 1e-8,
      link_r = walk:::link_r_code(dl),
      a_r = dl$a_r, l_r = dl$l_r, u_r = dl$u_r,
      link_m = walk:::link_m_code(dl),
      a_m = dl$a_m,
      form = walk:::form_code(dl),
      k = dl$k, norm = dl$norm, clip = dl$clip,
      sde_a = walk:::sde_a_of(dl)
    )
    expect_equal(unname(pred$local_state_prob), unname(ref), tolerance = 1e-6)
    expect_equal(rowSums(pred$local_state_prob), rep(1, Ntot), tolerance = 1e-5)

    # Full fit converges with p > 0 (use uniform delta for 6-obs mult to avoid ill-conditioned LU on unidentifiable corner slope)
    ctrl_fit <- cases[[nm]]$ctrl
    if (nm == "mult") ctrl_fit$delta <- "uniform"
    fit <- suppressMessages(fit_ctmc(wdata, model_parameters = ctrl_fit, start = cases[[nm]]$start, hessian = FALSE))
    expect_equal(fit$opt$convergence, 0)
  }
})
