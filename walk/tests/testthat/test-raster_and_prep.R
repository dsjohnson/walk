test_that("raster_z standardizes raster values with and without NAs", {
  r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
  vals <- seq_len(25) * 2 + 10
  vals[c(1, 13)] <- NA
  terra::values(r) <- vals

  rz <- raster_z(r)
  expect_s4_class(rz, "SpatRaster")
  expect_equal(terra::global(rz, "mean", na.rm = TRUE)[1, 1], 0, tolerance = 1e-12)
  expect_equal(terra::global(rz, "sd", na.rm = TRUE)[1, 1], 1, tolerance = 1e-12)
  expect_equal(which(is.na(terra::values(rz))), c(1L, 13L))
})

test_that("bc_raster satisfies Bhattacharyya coefficient properties", {
  r1 <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
  r2 <- terra::rast(r1)
  r3 <- terra::rast(r1)
  terra::values(r1) <- c(rep(2, 8), rep(0, 8))
  terra::values(r2) <- c(rep(0, 8), rep(5, 8))
  terra::values(r3) <- seq_len(16)

  # Identical up to scaling -> 1; disjoint -> 0; symmetric and in [0, 1]
  expect_equal(bc_raster(r1, r1 * 3), 1, tolerance = 1e-12)
  expect_equal(bc_raster(r1, r2), 0, tolerance = 1e-12)
  bc13 <- bc_raster(r1, r3)
  expect_equal(bc13, bc_raster(r3, r1), tolerance = 1e-12)
  expect_gt(bc13, 0)
  expect_lt(bc13, 1)
})

test_that("get_grad returns dx and dy layers and respects scale", {
  r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 12, ymin = 0, ymax = 12)
  xy <- terra::crds(r)
  terra::values(r) <- 2 * xy[, 1] - 3 * xy[, 2]

  g_scaled <- get_grad(r, scale = TRUE)
  g_unscaled <- get_grad(r, scale = FALSE)

  expect_equal(names(g_scaled), c("dx", "dy"))
  expect_equal(terra::nlyr(g_scaled), 2L)
  expect_equal(
    terra::values(g_scaled[["dx"]]),
    terra::res(r)[1] * terra::values(g_unscaled[["dx"]]),
    tolerance = 1e-12
  )
  expect_equal(
    terra::values(g_scaled[["dy"]]),
    terra::res(r)[2] * terra::values(g_unscaled[["dy"]]),
    tolerance = 1e-12
  )
})

test_that("raster_fill infills NA holes and preserves layer names", {
  r1 <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
  terra::values(r1) <- 10
  terra::values(r1)[13] <- NA
  r2 <- r1 * 2
  stk <- c(r1, r2)
  names(stk) <- c("a", "b")

  filled <- raster_fill(stk)
  expect_equal(names(filled), c("a", "b"))
  expect_equal(sum(is.na(terra::values(filled))), 0L)
  expect_equal(terra::values(filled[["a"]])[13], 10, tolerance = 1e-12)
  expect_equal(terra::values(filled[["b"]])[13], 20, tolerance = 1e-12)
})

test_that("set_barrier_mask masks cells inside sf and SpatVector polygons", {
  r <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6, ymin = 0, ymax = 6)
  terra::values(r) <- 1
  poly_coords <- rbind(c(2, 2), c(4, 2), c(4, 4), c(2, 4), c(2, 2))
  poly_sf <- sf::st_sf(id = 1, geometry = sf::st_sfc(sf::st_polygon(list(poly_coords))))
  poly_sv <- terra::vect(poly_sf)

  m_sf <- set_barrier_mask(r, poly_sf, overlap = 0.95)
  m_sv <- set_barrier_mask(r, poly_sv, overlap = 0.95)

  expect_equal(sum(is.na(terra::values(m_sf))), 4L)
  expect_equal(terra::values(m_sf), terra::values(m_sv))

  expect_error(set_barrier_mask("not_rast", poly_sf), "SpatRaster")
  expect_error(set_barrier_mask(r, "not_poly"), "SpatVector")
})

test_that("argos_diag_to_cov computes valid covariance matrices and validates inputs", {
  # Isotropic circle: equal x/y variance, zero covariance
  iso <- argos_diag_to_cov(Major = 100, Minor = 100, Orientation = 37)
  expect_equal(iso$cov.x.x, iso$cov.y.y, tolerance = 1e-12)
  expect_equal(iso$cov.x.y, 0, tolerance = 1e-12)
  expect_true(iso$cov.check)

  # North-South (0 deg) vs East-West (90 deg) swaps cov.x.x and cov.y.y
  aniso <- argos_diag_to_cov(Major = c(200, 200), Minor = c(50, 50), Orientation = c(0, 90))
  expect_equal(aniso$cov.x.x[1], aniso$cov.y.y[2], tolerance = 1e-10)
  expect_equal(aniso$cov.y.y[1], aniso$cov.x.x[2], tolerance = 1e-10)
  expect_equal(aniso$cov.x.y, c(0, 0), tolerance = 1e-10)
  expect_equal(aniso$cov.check, c(TRUE, TRUE))

  expect_error(argos_diag_to_cov(100, 0, 45), "minor ellipse")
  expect_error(argos_diag_to_cov(100, 50, 200), "orientation")
  expect_error(argos_diag_to_cov(-10, 50, 45), "major axis")
})

test_that("find_clip, softPlus, and gen_invLogit satisfy analytic identities", {
  for (f_val in c(0.01, 0.1, 1.0)) {
    lam <- find_clip(f = f_val, prob = 0.9)
    expect_equal(stats::pexp(lam * f_val), 0.9, tolerance = 1e-12)
  }
  expect_equal(find_clip(f = 0.001, prob = 0.9, upper = 1000), 1000)
  expect_error(find_clip(f = 0), "positive")
  expect_error(find_clip(f = 0.1, prob = 1), "between 0 and 1")

  expect_gt(as.numeric(softPlus(0, a = 1)), 0)
  expect_equal(as.numeric(softPlus(0, a = 2)), log(2) / 2, tolerance = 1e-12)
  expect_equal(as.numeric(gen_invLogit(0, L = 2, U = 10)), 6, tolerance = 1e-12)
})
