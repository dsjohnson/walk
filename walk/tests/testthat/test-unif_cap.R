make_fast_fixture <- function() {
  set.seed(11)
  m <- 6
  r <- terra::rast(nrows = m, ncols = m, xmin = 0, xmax = m, ymin = 0, ymax = m)
  terra::values(r) <- rnorm(m * m, 0, 2)
  names(r) <- "hab"
  n <- 8
  L <- Matrix::sparseMatrix(i = 1:n, j = sample(m * m, n, TRUE), x = 1, dims = c(n, m * m))
  times <- data.frame(obs = 1:n, id = "a", seg = 1L, timestamp = 0:(n - 1), dt = c(0, rep(1, n - 1)))
  wd <- suppressWarnings(make_walk_data(list(L = L, times = times), r, grad = "hab"))
  wd$q_m$d_hab <- 0.5 * (wd$q_m$hab - wd$q_m$from_hab)
  mp <- ctmc_control(form = "mult", q_r = ctmc_model(~hab, link = "log"),
                     q_m = ctmc_model(~d_hab, link = "log"), norm = FALSE, delta = "uniform")
  list(wd = wd, mp = mp)
}

test_that("max_unif stops runaway uniformization instead of hanging", {
  fx <- make_fast_fixture()
  # rates exp(8 * hab) etc.: alpha * dt far above the default cap of 1e6
  bad <- list(beta_q_r = c(0, 8), beta_q_m = 4)
  f0 <- fit_ctmc(fx$wd, model_parameters = fx$mp, start = bad, fit = FALSE, hessian = FALSE)
  expect_equal(f0$data_list$max_unif, 1e6)
  expect_gt(max(-Matrix::diag(get_Q(f0))), 1e6)
  t0 <- proc.time()[3]
  expect_error(ctmc_n2ll(f0$par, f0$data_list), "^walk_unif_cap")
  expect_error(ctmc_n2ll_joint(f0$par, f0$data_list), "^walk_unif_cap")
  expect_error(ctmc_n2ll_grad(f0$par, f0$data_list), "^walk_unif_cap")
  expect_error(predict_ctmc(f0, fx$wd), "^walk_unif_cap")
  expect_error(suppressMessages(fit_ctmc(fx$wd, model_parameters = fx$mp, start = bad, hessian = FALSE)),
               "starting values imply more than max_unif")
  expect_lt(proc.time()[3] - t0, 20)
  # data_list objects created before max_unif existed get the default cap
  dl <- f0$data_list; dl$max_unif <- NULL
  expect_error(ctmc_n2ll_joint(f0$par, dl), "^walk_unif_cap")
})

test_that("max_unif does not change fits that stay below it, and warns when it binds", {
  # track moving to a neighbouring cell each step: finite MLE for the movement rate
  m <- 6
  r <- terra::rast(nrows = m, ncols = m, xmin = 0, xmax = m, ymin = 0, ymax = m)
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  terra::values(r) <- -0.1 * ((xy[, 1] - 3)^2 + (xy[, 2] - 3)^2)
  names(r) <- "hab"
  pts <- rbind(c(2.5, 2.5), c(3.5, 2.5), c(3.5, 3.5), c(2.5, 3.5), c(2.5, 2.5), c(1.5, 2.5),
               c(1.5, 3.5), c(2.5, 3.5), c(3.5, 3.5), c(4.5, 3.5))
  n <- nrow(pts)
  L <- Matrix::sparseMatrix(i = 1:n, j = terra::cellFromXY(r, pts), x = 1, dims = c(n, m * m))
  times <- data.frame(obs = 1:n, id = "a", seg = 1L, timestamp = 0:(n - 1), dt = c(0, rep(1, n - 1)))
  wd <- suppressWarnings(make_walk_data(list(L = L, times = times), r, grad = "hab"))
  wd$q_m$d_hab <- 0.5 * (wd$q_m$hab - wd$q_m$from_hab)
  mp <- ctmc_control(form = "mult", q_r = ctmc_model(~1, link = "log"),
                     q_m = ctmc_model(~d_hab, link = "log"), norm = FALSE, delta = "uniform")
  f_cap <- suppressMessages(fit_ctmc(wd, model_parameters = mp, hessian = FALSE))
  f_nocap <- suppressMessages(fit_ctmc(wd, model_parameters = mp, hessian = FALSE, max_unif = 0))
  expect_identical(f_cap$par, f_nocap$par)
  a_hat <- max(-Matrix::diag(get_Q(f_nocap)))
  expect_lt(a_hat, 1e3)
  # start well inside the cap (a slow process), so only the optimiser's path runs into it
  # When the cap binds, the optimiser usually also reports non-convergence (it was stopped by the
  # Inf wall, not by a stationary point), so collect all warnings and look for the max_unif one.
  w <- character(0)
  withCallingHandlers(
    suppressMessages(fit_ctmc(wd, model_parameters = mp, hessian = FALSE, max_unif = a_hat / 4,
                              start = list(beta_q_r = log(a_hat / 40), beta_q_m = 0))),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") }
  )
  expect_true(any(grepl("limited by max_unif", w)))
})
