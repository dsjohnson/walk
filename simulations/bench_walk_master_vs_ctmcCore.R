#!/usr/bin/env Rscript
###############################################################################
## Benchmark: walk 'master' vs 'ctmcCore' (GitHub, dsjohnson/walk)
##
## 1. Clones the repository and installs two versions side by side, each in
##    its own library (both are called 'walk', so each is run in a separate R
##    process with callr):
##      master    : https://github.com/dsjohnson/walk   @ master
##      ctmcCore     : https://github.com/dsjohnson/walk   @ ctmcCore
## 2. Simulates tracks with langevinSSM::simLangevin (exampleCovs, Argos-type
##    error ellipses, irregular sampling).
## 3. For each grid resolution, in each version:
##      * proc_Langevin per animal (master: terra::buffer + mvtnorm::pmvnorm in R;
##        ctmcCore: neighborhood = "buffer" and "disc", 1 and 2 threads), plus
##        the ctmcCore one-call version with id = "id";
##      * proc_telem per animal on projected ctmm-style telemetry objects
##        (master: terra::buffer + mvtnorm::pmvnorm in R; ctmcCore: neighborhood =
##        "buffer" and "disc", 1 and 2 threads, per animal and list one-call);
##      * make_walk_data + fit_ctmc(fit = FALSE);
##      * -2 log-likelihood at several parameter vectors (with p = 0 and p > 0)
##        (master: ctmc_n2ll per animal, summed, because master has no joint
##         likelihood; ctmcCore: ctmc_n2ll_joint per animal and in one joint
##         call with 1 and 2 threads, plus ctmc_n2ll_grad with p > 0);
##      * predict_ctmc at p2 with p = 0 and p > 0 (master: ctmc_predict_arma per
##        animal via thin wrapper supplying hij/l_r/u_r omitted by master's
##        predict_ctmc; ctmcCore: predict_ctmc per animal and one joint call with
##        1 and 2 threads);
##      * get_lim_ud at p2 (master & ctmcCore: form = "mult" with method = "lu";
##        ctmcCore: form = "logistic" with method = "lu" and method = "closed").
##    The ctmcCore version also evaluates its likelihood on master's own L
##    matrices, which isolates the likelihood code from the proc step.
## 4. Checks: L (master vs ctmcCore buffer) identical sparsity pattern and values
##    for both proc_Langevin and proc_telem; -2ll master vs ctmcCore (buffer) equal
##    to a relative tolerance (both p = 0 and p > 0); joint = sum of per-animal;
##    predict_ctmc master vs ctmcCore and joint vs per-animal (both p = 0 and p > 0);
##    get_lim_ud master vs ctmcCore (mult, lu) and ctmcCore logistic (closed vs lu);
##    disc vs buffer reported (not expected to be identical: disc also picks up
##    the edge cells the polygonised buffer misses).
## 5. Optional: full nlminb fit of one animal in both versions (p = 0 and p > 0).
##
## Usage:   Rscript bench_walk_master_vs_ctmcCore.R [quick]
##          or, in an R session: source("bench_walk_master_vs_ctmcCore.R")
##          (set QUICK <- TRUE before source() for the quick run)
## Env:     WALKBENCH_OUT  output dir for results and write-up (default: working directory)
##          WALKBENCH_DIR  build/scratch dir: clones, libraries (default: <tempdir>/walkbench)
##          WALK_ctmcCore_REPO, WALK_ctmcCore_REF   override the ctmcCore repo / branch
##          LANGEVIN_TAR   langevinSSM source tarball; only used if langevinSSM is not
##                         installed (the installed version is used otherwise)
## Output (in the working directory):
##          walkbench_report.md   write-up: setup, checks, speed-up tables
##          walkbench_summary.txt full printed tables and checks
##          walkbench_{proc_times,proc_telem_times,lik_times,lik_values,
##                     lik_p_times,lik_p_values,L_compare,L_telem_compare,
##                     predict_times,predict_compare,predict_p_times,
##                     predict_p_compare,ud_times,ud_compare,fit,fit_p}.csv
##          walkbench_results.rds everything above + config + sessionInfo
###############################################################################

args  <- commandArgs(trailingOnly = TRUE)
if (!exists("QUICK")) QUICK <- "quick" %in% args

CFG <- list(
  work        = Sys.getenv("WALKBENCH_DIR", file.path(tempdir(), "walkbench")),
  repo        = "https://github.com/dsjohnson/walk.git",
  master_ref  = "origin/master",
  ctmcCore_repo  = Sys.getenv("WALK_ctmcCore_REPO", "https://github.com/dsjohnson/walk.git"),
  ctmcCore_ref   = Sys.getenv("WALK_ctmcCore_REF", "ctmcCore"),
  out         = normalizePath(Sys.getenv("WALKBENCH_OUT", here::here("simulations","results")), mustWork = TRUE),
  langevin_tar = Sys.getenv("LANGEVIN_TAR", ""),
  strip_missing = TRUE,              # drop ctmm / rARPACK from DESCRIPTION/NAMESPACE only if not installed
  # simulation (langevinSSM units: exampleCovs are 400 x 400 cells of size 1)
  seed        = 1,
  par         = list(beta = c(-4, 6, 5, -0.1), sigma = 5, gamma = 0.5),
  nbAnimals   = 4,
  obsPerAnimal = 3000,               # simulation steps (timeStep 0.01) before subsampling
  samplingRate = 10,                 # keep ~1 in 10 -> irregular dt, ~300 fixes per animal
  me          = list(smaj.sd = 3, smin.sd = 1.5, eor.lim = c(0, 180)),
  # grids: aggregation factor of exampleCovs (cell size = factor)
  grids       = c(4, 2, 1),                 
  form_m      = ~ cov1 + cov2 + cov3,
  threads     = c(1, 2),
  nrep        = 3,                    # repeats per timing (median reported)
  rel_tol     = 1e-8,                 # -2ll agreement tolerance (relative)
  L_tol       = 1e-10,                # L agreement tolerance (absolute)
  pred_tol    = 1e-5,                 # predict_ctmc master-vs-ctmcCore tolerance (master has ~3e-6 tail error at eq_prec = 1e-8)
  ud_tol      = 1e-10,                # get_lim_ud agreement tolerance (absolute)
  p_outlier   = 0.05,                 # outlier probability p > 0 for outlier-mixture checks
  fit_one     = TRUE                  # full fit of animal 1 on the coarsest grid (p = 0 and p > 0)
)
if (QUICK) { CFG$grids <- 4; CFG$nbAnimals <- 2; CFG$obsPerAnimal <- 1000; CFG$nrep <- 1 }
if (exists("GRIDS")) CFG$grids <- GRIDS   # e.g. GRIDS <- c(4, 2) before source() to skip the 1-cell grid

dir.create(CFG$work, recursive = TRUE, showWarnings = FALSE)
res_dir <- CFG$out
outf <- function(x) file.path(res_dir, paste0("walkbench_", x))
logf <- outf("summary.txt")
t_start <- Sys.time()
say <- function(...) { m <- sprintf(...); cat(m, "\n"); cat(m, "\n", file = logf, append = TRUE) }
cat("", file = logf)
run <- function(cmd, args, wd = NULL, ...) {
  old <- if (!is.null(wd)) setwd(wd); on.exit(if (!is.null(old)) setwd(old))
  out <- suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = TRUE, ...))
  st <- attr(out, "status"); if (!is.null(st) && st != 0) { cat(out, sep = "\n"); stop(cmd, " failed") }
  invisible(out)
}
for (p in c("callr", "terra", "Matrix")) if (!requireNamespace(p, quietly = TRUE)) stop("Package '", p, "' is required.")

## ---- 1. Build both versions ----------------------------------------------------
repo_dir <- file.path(CFG$work, "walk_repo")
if (!dir.exists(repo_dir)) run("git", c("clone", "-q", CFG$repo, repo_dir))
run("git", c("fetch", "-q", "origin"), wd = repo_dir)
master_sha <- run("git", c("rev-parse", "--short", CFG$master_ref), wd = repo_dir)

prep_src <- function(dir) {   # remove compiled objects; strip unavailable optional imports
  unlink(list.files(file.path(dir, "src"), "\\.(o|so|dll)$", full.names = TRUE))
  if (!CFG$strip_missing) return(invisible())
  d <- readLines(file.path(dir, "DESCRIPTION")); n <- readLines(file.path(dir, "NAMESPACE"))
  for (p in c("ctmm", "rARPACK")) if (!requireNamespace(p, quietly = TRUE)) {
    d <- gsub(paste0("\\b", p, ",\\s*"), "", d); d <- gsub(paste0(",\\s*", p, "\\b"), "", d)
    n <- n[!grepl(paste0("importFrom\\(", p, ","), n)]
    message("note: '", p, "' not installed; stripped from ", basename(dir), " DESCRIPTION/NAMESPACE")
  }
  writeLines(d, file.path(dir, "DESCRIPTION")); writeLines(n, file.path(dir, "NAMESPACE"))
}
install_to <- function(src, lib) {
  unlink(lib, recursive = TRUE); dir.create(lib, recursive = TRUE)
  run(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--no-test-load", "--no-docs", "--no-multiarch",
                                       "-l", shQuote(lib), shQuote(src)), env = paste0("R_LIBS=", paste(c(lib, .libPaths()), collapse = .Platform$path.sep)))
}

say("== Building walk versions (work dir: %s)", CFG$work)
src_master <- file.path(CFG$work, "src_master"); unlink(src_master, recursive = TRUE)
run("git", c("worktree", "prune"), wd = repo_dir)
run("git", c("worktree", "add", "-f", "--detach", src_master, CFG$master_ref), wd = repo_dir)
prep_src(file.path(src_master, "walk"))
lib_master <- file.path(CFG$work, "lib_master"); install_to(file.path(src_master, "walk"), lib_master)
say("master : %s @ master (%s) -> %s", CFG$repo, master_sha, lib_master)

# ctmcCore: dsjohnson/walk @ ctmcCore, fetched into the same clone as a second remote
remotes <- run("git", c("remote"), wd = repo_dir)
if (!"ctmcCore" %in% remotes) run("git", c("remote", "add", "ctmcCore", CFG$ctmcCore_repo), wd = repo_dir) else
  run("git", c("remote", "set-url", "ctmcCore", CFG$ctmcCore_repo), wd = repo_dir)
run("git", c("fetch", "-q", "ctmcCore", CFG$ctmcCore_ref), wd = repo_dir)
ctmcCore_sha <- run("git", c("rev-parse", "--short", "FETCH_HEAD"), wd = repo_dir)
src_ctmcCore <- file.path(CFG$work, "src_ctmcCore"); unlink(src_ctmcCore, recursive = TRUE)
run("git", c("worktree", "prune"), wd = repo_dir)
run("git", c("worktree", "add", "-f", "--detach", src_ctmcCore, ctmcCore_sha), wd = repo_dir)
src_ctmcCore_pkg <- file.path(src_ctmcCore, "walk")
ctmcCore_desc <- sprintf("%s @ %s (%s)", CFG$ctmcCore_repo, CFG$ctmcCore_ref, ctmcCore_sha)
prep_src(src_ctmcCore_pkg)
lib_ctmcCore <- file.path(CFG$work, "lib_ctmcCore"); install_to(src_ctmcCore_pkg, lib_ctmcCore)
say("ctmcCore  : %s -> %s", ctmcCore_desc, lib_ctmcCore)

## langevinSSM (simulation only)
# Use the installed langevinSSM; install from LANGEVIN_TAR into the work dir only if it is missing.
lib_lsm <- file.path(CFG$work, "lib_langevinSSM")
have_ver <- tryCatch(as.character(packageVersion("langevinSSM", lib.loc = c(lib_lsm, .libPaths()))), error = function(e) "")
if (!nzchar(have_ver)) {
  if (!nzchar(CFG$langevin_tar) || !file.exists(CFG$langevin_tar))
    stop("langevinSSM is not installed; install it or set LANGEVIN_TAR to the source tarball.")
  dir.create(lib_lsm, showWarnings = FALSE)
  say("installing langevinSSM from %s", CFG$langevin_tar)
  run(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--no-docs", "--no-multiarch", "-l", shQuote(lib_lsm), shQuote(CFG$langevin_tar)),
      # one make job: the TMB translation unit needs ~2-3 GB of RAM on its own
      env = c(paste0("R_LIBS=", paste(c(lib_lsm, .libPaths()), collapse = .Platform$path.sep)), "MAKEFLAGS=-j1"))
}
base_libs <- unique(c(lib_lsm, .libPaths()))

## ---- 2. Simulate tracks ----------------------------------------------------------
sim_file <- file.path(CFG$work, "sim.rds")
invisible(callr::r(function(cfg, out) {
  suppressPackageStartupMessages({ library(langevinSSM); library(terra) })
  set.seed(cfg$seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
  s <- simLangevin(par = cfg$par, spatialCovs = exampleCovs, nbAnimals = cfg$nbAnimals,
                   obsPerAnimal = cfg$obsPerAnimal, measurementError = cfg$me,
                   subSample = list(samplingRate = cfg$samplingRate))
  s$id <- as.character(s$id)
  covs <- terra::wrap(c(exampleCovs$cov1, exampleCovs$cov2, exampleCovs$cov3))
  saveRDS(list(sim = s, covs = covs, version = as.character(packageVersion("langevinSSM"))), out)
  invisible(NULL)
}, args = list(cfg = CFG, out = sim_file), libpath = base_libs))
S <- readRDS(sim_file)
say("simulated (langevinSSM %s): %d animals, %d fixes (%s), median dt %.3f, median smaj %.2f",
    S$version, length(unique(S$sim$id)), nrow(S$sim), paste(table(S$sim$id), collapse = "/"),
    median(S$sim$dt[S$sim$dt > 0]), median(S$sim$smaj))

## ---- 3. Worker run inside each version ----------------------------------------
worker <- function(version, cfg, sim_file, master_file) {
  suppressPackageStartupMessages({ library(walk); library(terra); library(Matrix) })
  S <- readRDS(sim_file); s <- S$sim; ids <- unique(s$id)
  # median of n timed runs, after one untimed warm-up run (first-call / allocation effects)
  tmed <- function(expr, n) { e <- substitute(expr); pf <- parent.frame()
  v <- eval(e, pf); tt <- numeric(n); for (k in seq_len(n)) { gc(FALSE); t0 <- Sys.time(); v <- eval(e, pf); tt[k] <- as.numeric(difftime(Sys.time(), t0, units = "secs")) }
  list(value = v, time = median(tt)) }
  is_ctmcCore <- version == "ctmcCore"
  mst <- if (is_ctmcCore) readRDS(master_file) else NULL
  # master's predict_ctmc() omits hij, l_r, u_r in its call to ctmc_predict_arma();
  # this thin wrapper mirrors master::predict_ctmc() while supplying those three fields.
  master_predict <- function(fit, wd, trunc_tol = 1e-8) {
    dl <- fit$data_list; times <- wd$times; par <- fit$par; pm <- dl$par_map
    from_to <- t(cbind(dl$from, dl$to))
    Xb_q_r <- dl$X_q_r %*% par[pm$beta_q_r]; Xb_q_m <- dl$X_q_m %*% par[pm$beta_q_m]
    p <- if (!is.null(pm$logit_p)) plogis(par[pm$logit_p]) else 0
    delta <- if (is.character(dl$delta) && dl$delta == "stationary") { u <- get_lim_ud(fit)$ud; u / sum(u) } else dl$delta
    out <- walk:::ctmc_predict_arma(
      L = Matrix::t(dl$L), dt = times$dt, ns = dl$ns, from_to = from_to,
      Xb_q_r = Xb_q_r, Xb_q_m = Xb_q_m, p = p, delta = matrix(delta, nrow = 1),
      hij = dl$hij, eq_prec = dl$eq_prec, trunc_tol = trunc_tol,
      link_r = which(dl$link_r == c("soft_plus", "log", "logit")), a_r = dl$a_r, l_r = dl$l_r, u_r = dl$u_r,
      link_m = which(dl$link_m == c("soft_plus", "log")), a_m = dl$a_m,
      form = which(dl$form == c("mult", "add", "sde")), k = dl$k, norm = dl$norm, clip = dl$clip)
    list(local_state_prob = out, times = times)
  }
  # Projected CRS (meters) and ctmm-style telemetry objects derived from the simulated tracks
  prj <- "+proj=laea +lat_0=45 +lon_0=-120 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
  telem_list <- setNames(lapply(ids, function(i) {
    d <- s[s$id == i, ]
    ll <- terra::crds(terra::project(terra::vect(cbind(d$x, d$y), crs = prj), "epsg:4326"))
    cv <- argos_diag_to_cov(d$smaj, d$smin, 180 * d$eor / pi)
    df <- data.frame(timestamp = as.POSIXct("2026-01-01 00:00:00", tz = "UTC") + d$date * 3600,
                     longitude = ll[, 1], latitude = ll[, 2],
                     COV.x.x = cv$cov.x.x, COV.y.y = cv$cov.y.y, COV.x.y = cv$cov.x.y)
    attr(df, "info") <- list(identity = i)
    class(df) <- c("telemetry", "data.frame")
    df
  }), ids)
  proc_t <- list(); telem_t <- list(); lik_t <- list(); lik_v <- list()
  lik_p_t <- list(); lik_p_v <- list()
  pred_t <- list(); pred_p_t <- list(); ud_t <- list()
  Ls <- list(); L_telem <- list(); preds <- list(); preds_p <- list(); uds <- list()
  fit <- NULL; fit_p <- NULL
  for (g in cfg$grids) {
    covs <- terra::unwrap(S$covs)
    if (g > 1) covs <- terra::aggregate(covs, g, fun = "mean")
    covs_prj <- covs; terra::crs(covs_prj) <- prj
    h <- terra::res(covs)[1]; G <- paste0("grid", g)
    sub_i <- function(i) { d <- s[s$id == i, ]; class(d) <- class(s); d }
    pars <- list(
      p1 = c(log(2^2 / (2 * h^2)), 0, 0, 0),
      p2 = c(log(2^2 / (2 * h^2)), 0.5, -0.5, 0.3),
      p3 = c(log(4^2 / (2 * h^2)), -1, 1, 0.5))
    mp <- ctmc_control(q_r = ctmc_model(~1, link = "log"), q_m = ctmc_model(cfg$form_m, link = "log"), norm = FALSE)
    mp_p <- ctmc_control(q_r = ctmc_model(~1, link = "log"), q_m = ctmc_model(cfg$form_m, link = "log"), norm = FALSE, p = TRUE)
    # proc variants
    variants <- if (is_ctmcCore) {
      do.call(c, lapply(c("buffer", "disc"), function(nb) lapply(cfg$threads, function(th) list(nb = nb, th = th))))
    } else list(list(nb = "buffer", th = 1))
    walkdat <- list()
    for (v in variants) {
      key <- paste0(v$nb, "_t", v$th)
      r <- tmed(lapply(ids, function(i) {
        if (is_ctmcCore) suppressWarnings(proc_Langevin(sub_i(i), covs, neighborhood = v$nb, nthreads = v$th, time_unit = "secs"))
        else suppressWarnings(proc_Langevin(sub_i(i), covs))
      }), cfg$nrep)
      proc_t[[length(proc_t) + 1]] <- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                                 neighborhood = v$nb, threads = v$th, call = "per animal", time = r$time)
      if (v$th == 1) {
        Ls[[G]][[v$nb]] <- lapply(r$value, function(z) z$L)
        walkdat[[v$nb]] <- lapply(r$value, function(pd) suppressWarnings(make_walk_data(pd, covs)))
      }
      if (is_ctmcCore) {   # one call for all animals (id column), as used for joint fits
        rj <- tmed(suppressWarnings(proc_Langevin(s, covs, id = "id", neighborhood = v$nb, nthreads = v$th,
                                                  time_unit = "secs")), cfg$nrep)
        proc_t[[length(proc_t) + 1]] <- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                                   neighborhood = v$nb, threads = v$th, call = "one call (id)", time = rj$time)
        if (v$th == 1) walkdat[[paste0(v$nb, "_joint")]] <- suppressWarnings(make_walk_data(rj$value, covs))
      }
      # proc_telem (same projected grid and Argos error covariances)
      rt <- tmed(lapply(telem_list, function(d) {
        if (is_ctmcCore) suppressWarnings(proc_telem(d, covs_prj, time_unit = "hours", neighborhood = v$nb, nthreads = v$th))
        else suppressWarnings(proc_telem(d, covs_prj, time_unit = "hours"))
      }), cfg$nrep)
      telem_t[[length(telem_t) + 1]] <- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                                   neighborhood = v$nb, threads = v$th, call = "per animal", time = rt$time)
      if (v$th == 1) L_telem[[G]][[v$nb]] <- lapply(rt$value, function(z) z$L)
      if (is_ctmcCore) {
        rtj <- tmed(suppressWarnings(proc_telem(telem_list, covs_prj, time_unit = "hours",
                                                neighborhood = v$nb, nthreads = v$th)), cfg$nrep)
        telem_t[[length(telem_t) + 1]] <- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                                     neighborhood = v$nb, threads = v$th, call = "one call (list)", time = rtj$time)
      }
    }
    if (is_ctmcCore) {   # master's own L matrices, evaluated with the ctmcCore likelihood
      walkdat$mstL <- lapply(seq_along(ids), function(k) {
        pd <- list(L = mst$Ls[[G]]$buffer[[k]], times = data.frame(obs = seq_len(nrow(mst$Ls[[G]]$buffer[[k]])),
                                                                   timestamp = sub_i(ids[k])$date, dt = c(0, diff(sub_i(ids[k])$date))))
        attr(pd$times, "time_unit") <- "secs"
        suppressWarnings(make_walk_data(pd, covs)) })
    }
    dls <- lapply(walkdat, function(w) {
      one <- function(wd) suppressWarnings(fit_ctmc(wd, mp, start = list(beta_q_r = pars$p1[1], beta_q_m = pars$p1[-1]),
                                                    fit = FALSE, hessian = FALSE))$data_list
      if (inherits(w, "walk_ddl")) one(w) else lapply(w, one) })
    for (pn in names(pars)) {
      p <- pars[[pn]]
      add <- function(L_from, how, th, r) {
        lik_t[[length(lik_t) + 1]] <<- data.frame(version = version, grid = g, cells = terra::ncell(covs), par = pn,
                                                  L_from = L_from, how = how, threads = th, time = r$time)
        lik_v[[length(lik_v) + 1]] <<- data.frame(version = version, grid = g, par = pn, L_from = L_from, how = how,
                                                  threads = th, n2ll = r$value)
      }
      if (!is_ctmcCore) {
        add("master buffer", "ctmc_n2ll per animal", 1,
            tmed(sum(vapply(dls$buffer, function(dl) as.numeric(ctmc_n2ll(p, dl)), 0)), cfg$nrep))
      } else {
        for (nb in c("buffer", "disc", "mstL")) {
          lab <- c(buffer = "ctmcCore buffer", disc = "ctmcCore disc", mstL = "master buffer")[[nb]]
          add(lab, "ctmc_n2ll_joint per animal", 1,
              tmed(sum(vapply(dls[[nb]], function(dl) as.numeric(ctmc_n2ll_joint(p, dl)), 0)), cfg$nrep))
          if (nb != "mstL") for (th in cfg$threads) {
            dl <- dls[[paste0(nb, "_joint")]]; dl$nthreads <- as.integer(th)
            add(lab, "ctmc_n2ll_joint one joint call", th, tmed(as.numeric(ctmc_n2ll_joint(p, dl)), cfg$nrep))
          }
        }
      }
    }
    # predict_ctmc at p2 (all animals)
    p_pred <- pars$p2
    fits_buf <- lapply(dls$buffer, function(dl) list(par = p_pred, data_list = dl))
    if (!is_ctmcCore) {
      rp <- tmed(lapply(seq_along(ids), function(k) master_predict(fits_buf[[k]], walkdat$buffer[[k]])), cfg$nrep)
      pred_t[[length(pred_t) + 1]] <- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                                 how = "ctmc_predict_arma per animal", threads = 1, time = rp$time)
      preds[[G]]$per_animal <- lapply(rp$value, function(z) Matrix::drop0(Matrix::Matrix(z$local_state_prob, sparse = TRUE)))
    } else {
      rp <- tmed(lapply(seq_along(ids), function(k) {
        suppressWarnings(predict_ctmc(fits_buf[[k]], walkdat$buffer[[k]], nthreads = 1L))
      }), cfg$nrep)
      pred_t[[length(pred_t) + 1]] <- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                                 how = "predict_ctmc per animal", threads = 1, time = rp$time)
      preds[[G]]$per_animal <- lapply(rp$value, function(z) z$local_state_prob)
      fit_j <- list(par = p_pred, data_list = dls$buffer_joint)
      for (th in cfg$threads) {
        rpj <- tmed(suppressWarnings(predict_ctmc(fit_j, walkdat$buffer_joint, nthreads = as.integer(th))), cfg$nrep)
        pred_t[[length(pred_t) + 1]] <- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                                   how = "predict_ctmc one joint call", threads = th, time = rpj$time)
        preds[[G]][[paste0("joint_t", th)]] <- rpj$value$local_state_prob
      }
    }
    # p > 0 (outlier mixture) checks at p2 + qlogis(cfg$p_outlier): likelihood, gradient, predict_ctmc
    p_out <- c(pars$p2, qlogis(cfg$p_outlier))
    wd_p_keys <- if (is_ctmcCore) c("buffer", "buffer_joint", "mstL") else "buffer"
    dls_p <- lapply(walkdat[wd_p_keys], function(w) {
      one <- function(wd) suppressWarnings(fit_ctmc(
        wd, mp_p,
        start = list(beta_q_r = pars$p2[1], beta_q_m = pars$p2[-1], logit_p = qlogis(cfg$p_outlier)),
        fit = FALSE, hessian = FALSE
      ))$data_list
      if (inherits(w, "walk_ddl")) one(w) else lapply(w, one)
    })
    add_p <- function(L_from, how, th, r) {
      lik_p_t[[length(lik_p_t) + 1]] <<- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                                    L_from = L_from, how = how, threads = th, time = r$time)
      lik_p_v[[length(lik_p_v) + 1]] <<- data.frame(version = version, grid = g, L_from = L_from, how = how,
                                                    threads = th, n2ll = r$value)
    }
    if (!is_ctmcCore) {
      add_p("master buffer", "ctmc_n2ll per animal", 1,
            tmed(sum(vapply(dls_p$buffer, function(dl) as.numeric(ctmc_n2ll(p_out, dl)), 0)), cfg$nrep))
    } else {
      for (nb in c("buffer", "mstL")) {
        lab <- c(buffer = "ctmcCore buffer", mstL = "master buffer")[[nb]]
        add_p(lab, "ctmc_n2ll_joint per animal", 1,
              tmed(sum(vapply(dls_p[[nb]], function(dl) as.numeric(ctmc_n2ll_joint(p_out, dl)), 0)), cfg$nrep))
      }
      for (th in cfg$threads) {
        dl <- dls_p$buffer_joint; dl$nthreads <- as.integer(th)
        add_p("ctmcCore buffer", "ctmc_n2ll_joint one joint call", th, tmed(as.numeric(ctmc_n2ll_joint(p_out, dl)), cfg$nrep))
        add_p("ctmcCore buffer", "ctmc_n2ll_grad one joint call", th, tmed(as.numeric(ctmc_n2ll_grad(p_out, dl)), cfg$nrep))
      }
    }
    fits_buf_p <- lapply(dls_p$buffer, function(dl) list(par = p_out, data_list = dl))
    if (!is_ctmcCore) {
      rpp <- tmed(lapply(seq_along(ids), function(k) master_predict(fits_buf_p[[k]], walkdat$buffer[[k]])), cfg$nrep)
      pred_p_t[[length(pred_p_t) + 1]] <- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                                     how = "ctmc_predict_arma per animal", threads = 1, time = rpp$time)
      preds_p[[G]]$per_animal <- lapply(rpp$value, function(z) Matrix::drop0(Matrix::Matrix(z$local_state_prob, sparse = TRUE)))
    } else {
      rpp <- tmed(lapply(seq_along(ids), function(k) {
        suppressWarnings(predict_ctmc(fits_buf_p[[k]], walkdat$buffer[[k]], nthreads = 1L))
      }), cfg$nrep)
      pred_p_t[[length(pred_p_t) + 1]] <- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                                     how = "predict_ctmc per animal", threads = 1, time = rpp$time)
      preds_p[[G]]$per_animal <- lapply(rpp$value, function(z) z$local_state_prob)
      fit_jp <- list(par = p_out, data_list = dls_p$buffer_joint)
      for (th in cfg$threads) {
        rppj <- tmed(suppressWarnings(predict_ctmc(fit_jp, walkdat$buffer_joint, nthreads = as.integer(th))), cfg$nrep)
        pred_p_t[[length(pred_p_t) + 1]] <- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                                       how = "predict_ctmc one joint call", threads = th, time = rppj$time)
        preds_p[[G]][[paste0("joint_t", th)]] <- rppj$value$local_state_prob
      }
    }
    # get_lim_ud at p2 (mult LU in both versions; logistic LU and closed-form in ctmcCore)
    fit_mult <- list(par = pars$p2, data_list = dls$buffer[[1]])
    ru_m <- tmed(suppressWarnings(get_lim_ud(fit_mult, method = "lu")), cfg$nrep)
    ud_t[[length(ud_t) + 1]] <- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                           form = "mult", method = "lu", time = ru_m$time)
    uds[[G]]$mult_lu <- ru_m$value$ud
    if (is_ctmcCore) {
      mp_log <- ctmc_control(form = "logistic", q_r = ctmc_model(~1, link = "log"), q_m = ctmc_model(cfg$form_m))
      dl_log <- suppressWarnings(fit_ctmc(walkdat$buffer[[1]], mp_log,
                                          start = list(beta_q_r = pars$p2[1], beta_q_m = pars$p2[-1]),
                                          fit = FALSE, hessian = FALSE))$data_list
      fit_log <- list(par = pars$p2, data_list = dl_log)
      ru_lu <- tmed(suppressWarnings(get_lim_ud(fit_log, method = "lu")), cfg$nrep)
      ud_t[[length(ud_t) + 1]] <- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                             form = "logistic", method = "lu", time = ru_lu$time)
      uds[[G]]$logistic_lu <- ru_lu$value$ud
      ru_cl <- tmed(suppressWarnings(get_lim_ud(fit_log, method = "closed")), cfg$nrep)
      ud_t[[length(ud_t) + 1]] <- data.frame(version = version, grid = g, cells = terra::ncell(covs),
                                             form = "logistic", method = "closed", time = ru_cl$time)
      uds[[G]]$logistic_closed <- ru_cl$value$ud
    }
    if (cfg$fit_one && g == max(cfg$grids)) {   # full fit, animal 1, same start, same optimiser
      dl1 <- walkdat$buffer[[1]]
      tf <- system.time(f <- suppressWarnings(fit_ctmc(dl1, mp, start = list(beta_q_r = pars$p1[1], beta_q_m = pars$p1[-1]),
                                                       hessian = FALSE, method = "nlminb")))[["elapsed"]]
      fit <- data.frame(version = version, grid = g, time = tf, n2ll = -2 * as.numeric(f$log_lik),
                        convergence = f$opt$convergence, par = I(list(f$par)))
      tfp <- system.time(fp <- suppressWarnings(fit_ctmc(
        dl1, mp_p,
        start = list(beta_q_r = pars$p1[1], beta_q_m = pars$p1[-1], logit_p = qlogis(cfg$p_outlier)),
        hessian = FALSE, method = "nlminb"
      )))[["elapsed"]]
      fit_p <- data.frame(version = version, grid = g, time = tfp, n2ll = -2 * as.numeric(fp$log_lik),
                          convergence = fp$opt$convergence, par = I(list(fp$par)))
    }
  }
  list(version = version, walk = as.character(packageVersion("walk")), path = find.package("walk"),
       openmp = if (is_ctmcCore) walk:::omp_info()$enabled else NA,
       proc_t = do.call(rbind, proc_t), telem_t = do.call(rbind, telem_t),
       lik_t = do.call(rbind, lik_t), lik_v = do.call(rbind, lik_v),
       lik_p_t = do.call(rbind, lik_p_t), lik_p_v = do.call(rbind, lik_p_v),
       pred_t = do.call(rbind, pred_t), pred_p_t = do.call(rbind, pred_p_t), ud_t = do.call(rbind, ud_t),
       Ls = Ls, L_telem = L_telem, preds = preds, preds_p = preds_p, uds = uds, fit = fit, fit_p = fit_p)
}

say("== Running master")
master_file <- file.path(CFG$work, "master_out.rds")
M <- callr::r(worker, args = list(version = "master", cfg = CFG, sim_file = sim_file, master_file = NULL),
              libpath = c(lib_master, base_libs), show = TRUE)
saveRDS(M, master_file)
say("== Running ctmcCore")
D <- callr::r(worker, args = list(version = "ctmcCore", cfg = CFG, sim_file = sim_file, master_file = master_file),
              libpath = c(lib_ctmcCore, base_libs), show = TRUE)
say("walk loaded from: master %s (%s) | ctmcCore %s (%s, OpenMP %s)", M$path, M$walk, D$path, D$walk, D$openmp)

## ---- 4. Compare -----------------------------------------------------------------
cmpL <- function(A, B) {   # lists of per-animal sparse L (same dims)
  r <- lapply(seq_along(A), function(k) {
    a <- as(A[[k]], "TsparseMatrix"); b <- as(B[[k]], "TsparseMatrix")
    ka <- paste(a@i, a@j); kb <- paste(b@i, b@j); common <- intersect(ka, kb)
    va <- setNames(a@x, ka)[common]; vb <- setNames(b@x, kb)[common]
    dx <- Matrix::drop0(as(A[[k]], "CsparseMatrix") - as(B[[k]], "CsparseMatrix"))@x
    c(nnz_a = length(ka), nnz_b = length(kb), only_a = length(setdiff(ka, kb)), only_b = length(setdiff(kb, ka)),
      max_abs = if (length(common)) max(abs(va - vb)) else NA, max_abs_all = if (length(dx)) max(abs(dx)) else 0)
  })
  r <- do.call(rbind, r)
  c(colSums(r[, 1:4, drop = FALSE]), max_abs = max(r[, "max_abs"]), max_abs_all = max(r[, "max_abs_all"]))
}
Lc <- do.call(rbind, lapply(names(M$Ls), function(G) rbind(
  data.frame(grid = G, compare = "master vs ctmcCore buffer", t(cmpL(M$Ls[[G]]$buffer, D$Ls[[G]]$buffer))),
  data.frame(grid = G, compare = "master vs ctmcCore disc",   t(cmpL(M$Ls[[G]]$buffer, D$Ls[[G]]$disc))))))
Lc$identical_pattern <- Lc$only_a == 0 & Lc$only_b == 0
Lc$pass <- ifelse(Lc$compare == "master vs ctmcCore buffer", Lc$identical_pattern & Lc$max_abs_all <= CFG$L_tol, NA)

Lc_telem <- do.call(rbind, lapply(names(M$L_telem), function(G) rbind(
  data.frame(grid = G, compare = "master vs ctmcCore buffer", t(cmpL(M$L_telem[[G]]$buffer, D$L_telem[[G]]$buffer))),
  data.frame(grid = G, compare = "master vs ctmcCore disc",   t(cmpL(M$L_telem[[G]]$buffer, D$L_telem[[G]]$disc))))))
Lc_telem$identical_pattern <- Lc_telem$only_a == 0 & Lc_telem$only_b == 0
Lc_telem$pass <- ifelse(Lc_telem$compare == "master vs ctmcCore buffer",
                        Lc_telem$identical_pattern & Lc_telem$max_abs_all <= CFG$L_tol, NA)

V <- rbind(M$lik_v, D$lik_v)
ref <- subset(M$lik_v, select = c(grid, par, n2ll)); names(ref)[3] <- "n2ll_master"
V <- merge(V, ref, by = c("grid", "par"))
V$abs_diff <- V$n2ll - V$n2ll_master; V$rel_diff <- abs(V$abs_diff) / abs(V$n2ll_master)
V$expect_equal <- V$L_from %in% c("master buffer", "ctmcCore buffer")
V$pass <- ifelse(V$expect_equal, V$rel_diff <= CFG$rel_tol, NA)

VP <- rbind(M$lik_p_v, D$lik_p_v)
refp <- subset(M$lik_p_v, select = c(grid, n2ll)); names(refp)[2] <- "n2ll_master"
VP <- merge(VP, refp, by = "grid")
VP$abs_diff <- VP$n2ll - VP$n2ll_master; VP$rel_diff <- abs(VP$abs_diff) / abs(VP$n2ll_master)
VP$pass <- VP$rel_diff <= CFG$rel_tol

PT <- rbind(M$proc_t, D$proc_t)
pm <- subset(M$proc_t, select = c(grid, time)); names(pm)[2] <- "master_time"
PT <- merge(PT, pm, by = "grid"); PT$speedup <- PT$master_time / PT$time

PT_telem <- rbind(M$telem_t, D$telem_t)
pmt <- subset(M$telem_t, select = c(grid, time)); names(pmt)[2] <- "master_time"
PT_telem <- merge(PT_telem, pmt, by = "grid"); PT_telem$speedup <- PT_telem$master_time / PT_telem$time

LT <- rbind(M$lik_t, D$lik_t)
lm <- subset(M$lik_t, select = c(grid, par, time)); names(lm)[3] <- "master_time"
LT <- merge(LT, lm, by = c("grid", "par")); LT$speedup <- LT$master_time / LT$time

LTP <- rbind(M$lik_p_t, D$lik_p_t)
lmp <- subset(M$lik_p_t, select = c(grid, time)); names(lmp)[2] <- "master_time"
LTP <- merge(LTP, lmp, by = "grid"); LTP$speedup <- LTP$master_time / LTP$time

PRT <- rbind(M$pred_t, D$pred_t)
prm <- subset(M$pred_t, select = c(grid, time)); names(prm)[2] <- "master_time"
PRT <- merge(PRT, prm, by = "grid"); PRT$speedup <- PRT$master_time / PRT$time

PRTP <- rbind(M$pred_p_t, D$pred_p_t)
prmp <- subset(M$pred_p_t, select = c(grid, time)); names(prmp)[2] <- "master_time"
PRTP <- merge(PRTP, prmp, by = "grid"); PRTP$speedup <- PRTP$master_time / PRTP$time

max_sp_diff <- function(A, B) {
  dx <- Matrix::drop0(as(A, "CsparseMatrix") - as(B, "CsparseMatrix"))@x
  if (length(dx)) max(abs(dx)) else 0
}
PRV <- do.call(rbind, lapply(names(M$preds), function(G) {
  m_st <- do.call(rbind, M$preds[[G]]$per_animal)
  d_st <- do.call(rbind, D$preds[[G]]$per_animal)
  rows <- list(data.frame(grid = G, compare = "master vs ctmcCore (per animal)",
                          max_abs = max_sp_diff(m_st, d_st),
                          max_rowsum_err = max(abs(Matrix::rowSums(d_st) - 1))))
  for (th in CFG$threads) {
    dj <- D$preds[[G]][[paste0("joint_t", th)]]
    rows[[length(rows) + 1]] <- data.frame(grid = G, compare = sprintf("ctmcCore joint (%d thr) vs per animal", th),
                                           max_abs = max_sp_diff(d_st, dj),
                                           max_rowsum_err = max(abs(Matrix::rowSums(dj) - 1)))
  }
  do.call(rbind, rows)
}))
PRV$pass <- PRV$max_abs <= ifelse(grepl("^master", PRV$compare), CFG$pred_tol, CFG$L_tol)

PRVP <- do.call(rbind, lapply(names(M$preds_p), function(G) {
  m_st <- do.call(rbind, M$preds_p[[G]]$per_animal)
  d_st <- do.call(rbind, D$preds_p[[G]]$per_animal)
  rows <- list(data.frame(grid = G, compare = "master vs ctmcCore (per animal)",
                          max_abs = max_sp_diff(m_st, d_st),
                          max_rowsum_err = max(abs(Matrix::rowSums(d_st) - 1))))
  for (th in CFG$threads) {
    dj <- D$preds_p[[G]][[paste0("joint_t", th)]]
    rows[[length(rows) + 1]] <- data.frame(grid = G, compare = sprintf("ctmcCore joint (%d thr) vs per animal", th),
                                           max_abs = max_sp_diff(d_st, dj),
                                           max_rowsum_err = max(abs(Matrix::rowSums(dj) - 1)))
  }
  do.call(rbind, rows)
}))
PRVP$pass <- PRVP$max_abs <= ifelse(grepl("^master", PRVP$compare), CFG$pred_tol, CFG$L_tol)

UDT <- rbind(M$ud_t, D$ud_t)
ud_ref <- rbind(
  transform(subset(M$ud_t, select = c(grid, form, time)), lu_time = time)[, c("grid", "form", "lu_time")],
  transform(subset(D$ud_t, form == "logistic" & method == "lu", select = c(grid, form, time)), lu_time = time)[, c("grid", "form", "lu_time")]
)
UDT <- merge(UDT, ud_ref, by = c("grid", "form")); UDT$speedup <- UDT$lu_time / UDT$time

UDV <- do.call(rbind, lapply(names(M$uds), function(G) rbind(
  data.frame(grid = G, compare = "master vs ctmcCore (mult, lu)",
             max_abs = max(abs(M$uds[[G]]$mult_lu - D$uds[[G]]$mult_lu)),
             sum_diff = abs(sum(D$uds[[G]]$mult_lu) - 1)),
  data.frame(grid = G, compare = "ctmcCore logistic (closed vs lu)",
             max_abs = max(abs(D$uds[[G]]$logistic_closed - D$uds[[G]]$logistic_lu)),
             sum_diff = abs(sum(D$uds[[G]]$logistic_closed) - 1))
)))
UDV$pass <- UDV$max_abs <= CFG$ud_tol

FT <- rbind(M$fit, D$fit)
FTP <- rbind(M$fit_p, D$fit_p)
write.csv(PT,       outf("proc_times.csv"),       row.names = FALSE)
write.csv(PT_telem, outf("proc_telem_times.csv"), row.names = FALSE)
write.csv(LT,       outf("lik_times.csv"),        row.names = FALSE)
write.csv(V,        outf("lik_values.csv"),       row.names = FALSE)
write.csv(LTP,      outf("lik_p_times.csv"),      row.names = FALSE)
write.csv(VP,       outf("lik_p_values.csv"),     row.names = FALSE)
write.csv(Lc,       outf("L_compare.csv"),        row.names = FALSE)
write.csv(Lc_telem, outf("L_telem_compare.csv"),  row.names = FALSE)
write.csv(PRT,      outf("predict_times.csv"),    row.names = FALSE)
write.csv(PRV,      outf("predict_compare.csv"),  row.names = FALSE)
write.csv(PRTP,     outf("predict_p_times.csv"),  row.names = FALSE)
write.csv(PRVP,     outf("predict_p_compare.csv"), row.names = FALSE)
write.csv(UDT,      outf("ud_times.csv"),         row.names = FALSE)
write.csv(UDV,      outf("ud_compare.csv"),       row.names = FALSE)
if (!is.null(FT)) write.csv(transform(FT, par = sapply(par, function(x) paste(signif(x, 8), collapse = " "))),
                            outf("fit.csv"), row.names = FALSE)
if (!is.null(FTP)) write.csv(transform(FTP, par = sapply(par, function(x) paste(signif(x, 8), collapse = " "))),
                             outf("fit_p.csv"), row.names = FALSE)
saveRDS(list(cfg = CFG, master_sha = master_sha, ctmcCore = ctmcCore_desc, ctmcCore_sha = ctmcCore_sha,
             proc = PT, proc_telem = PT_telem, lik_time = LT, lik_value = V,
             lik_p_time = LTP, lik_p_value = VP,
             L = Lc, L_telem = Lc_telem, predict_time = PRT, predict_compare = PRV,
             predict_p_time = PRTP, predict_p_compare = PRVP,
             ud_time = UDT, ud_compare = UDV, fit = FT, fit_p = FTP, sessionInfo = sessionInfo()),
        outf("results.rds"))

## ---- 5. Report -------------------------------------------------------------------
op <- options(width = 200, digits = 10)
pr <- function(title, x) { say("\n== %s", title); o <- capture.output(print(x, row.names = FALSE)); cat(o, sep = "\n"); cat(o, sep = "\n", file = logf, append = TRUE) }
pr("proc_Langevin time (s, median of nrep; all animals)",
   transform(PT[order(PT$grid, PT$version, PT$neighborhood, PT$threads), ], time = round(time, 3), master_time = round(master_time, 3), speedup = round(speedup, 1)))
pr("L (proc_Langevin): master vs ctmcCore", Lc)
pr("proc_telem time (s, median of nrep; all animals)",
   transform(PT_telem[order(PT_telem$grid, PT_telem$version, PT_telem$neighborhood, PT_telem$threads), ],
             time = round(time, 3), master_time = round(master_time, 3), speedup = round(speedup, 1)))
pr("L (proc_telem): master vs ctmcCore", Lc_telem)
pr("-2 log-likelihood (summed over animals)",
   transform(V[order(V$grid, V$par, V$version, V$L_from), c("grid", "par", "version", "L_from", "how", "threads", "n2ll", "abs_diff", "rel_diff", "pass")],
             rel_diff = signif(rel_diff, 3), abs_diff = signif(abs_diff, 3)))
pr("Likelihood time (s, one evaluation, all animals)",
   transform(LT[order(LT$grid, LT$par, LT$version), c("grid", "cells", "par", "version", "L_from", "how", "threads", "time", "speedup")],
             time = round(time, 4), speedup = round(speedup, 1)))
pr(sprintf("-2 log-likelihood with p = %g (p2, summed over animals)", CFG$p_outlier),
   transform(VP[order(VP$grid, VP$version, VP$L_from, VP$how, VP$threads),
                c("grid", "version", "L_from", "how", "threads", "n2ll", "abs_diff", "rel_diff", "pass")],
             rel_diff = signif(rel_diff, 3), abs_diff = signif(abs_diff, 3)))
pr(sprintf("Likelihood time with p = %g (s, p2, all animals)", CFG$p_outlier),
   transform(LTP[order(LTP$grid, LTP$version, LTP$how, LTP$threads),
                 c("grid", "cells", "version", "L_from", "how", "threads", "time", "master_time", "speedup")],
             time = round(time, 4), master_time = round(master_time, 4), speedup = round(speedup, 1)))
pr("predict_ctmc time (s, p2, all animals)",
   transform(PRT[order(PRT$grid, PRT$version, PRT$how, PRT$threads), c("grid", "cells", "version", "how", "threads", "time", "master_time", "speedup")],
             time = round(time, 4), master_time = round(master_time, 4), speedup = round(speedup, 1)))
pr("predict_ctmc checks (p2)",
   transform(PRV, max_abs = signif(max_abs, 3), max_rowsum_err = signif(max_rowsum_err, 3)))
pr(sprintf("predict_ctmc time with p = %g (s, p2, all animals)", CFG$p_outlier),
   transform(PRTP[order(PRTP$grid, PRTP$version, PRTP$how, PRTP$threads),
                  c("grid", "cells", "version", "how", "threads", "time", "master_time", "speedup")],
             time = round(time, 4), master_time = round(master_time, 4), speedup = round(speedup, 1)))
pr(sprintf("predict_ctmc checks with p = %g (p2)", CFG$p_outlier),
   transform(PRVP, max_abs = signif(max_abs, 3), max_rowsum_err = signif(max_rowsum_err, 3)))
pr("get_lim_ud time (s, p2)",
   transform(UDT[order(UDT$grid, UDT$form, UDT$version, UDT$method), c("grid", "cells", "form", "version", "method", "time", "lu_time", "speedup")],
             time = round(time, 4), lu_time = round(lu_time, 4), speedup = round(speedup, 1)))
pr("get_lim_ud checks (p2)",
   transform(UDV, max_abs = signif(max_abs, 3), sum_diff = signif(sum_diff, 3)))
if (!is.null(FT)) pr("Full fit, animal 1, coarsest grid (p = 0, nlminb, no Hessian)",
                     transform(FT, par = sapply(par, function(x) paste(signif(x, 8), collapse = " "))))
if (!is.null(FTP)) pr(sprintf("Full fit, animal 1, coarsest grid (p = TRUE, start p = %g, nlminb, no Hessian)", CFG$p_outlier),
                      transform(FTP, par = sapply(par, function(x) paste(signif(x, 8), collapse = " "))))
options(op)

## ---- 6. Write-up (Markdown) -------------------------------------------------------
write_report <- function() {
  f <- outf("report.md"); L <- character()
  w <- function(...) L <<- c(L, sprintf(...))
  md_tab <- function(df) {
    df <- as.data.frame(df); df[] <- lapply(df, function(x) if (is.numeric(x)) format(x, trim = TRUE, drop0trailing = TRUE) else as.character(x))
    c(paste0("| ", paste(names(df), collapse = " | "), " |"), paste0("|", strrep("---|", ncol(df))),
      apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
  }
  rng <- function(x, d = 1) if (length(x) == 0) "NA" else if (diff(range(x)) < 10^-d) sprintf(paste0("%.", d, "f"), x[1]) else
    sprintf(paste0("%.", d, "f–%.", d, "f"), min(x), max(x))
  cells <- setNames(unique(PT[, c("grid", "cells")])$cells, unique(PT[, c("grid", "cells")])$grid)
  gs <- sort(unique(PT$grid), decreasing = TRUE)
  
  w("# walk master vs ctmcCore: benchmark report")
  w("")
  w("Generated %s by `bench_walk_master_vs_ctmcCore.R`%s. Run time %.1f min.", format(Sys.time(), "%Y-%m-%d %H:%M"),
    if (QUICK) " (quick mode)" else "", as.numeric(difftime(Sys.time(), t_start, units = "mins")))
  w("")
  w("## Setup")
  w("")
  w("- **master:** %s @ `master` (%s).", CFG$repo, master_sha)
  w("- **ctmcCore:** %s.", ctmcCore_desc)
  w("- **Versions loaded:** walk %s (master) and %s (ctmcCore; OpenMP %s). Each ran in its own R process.", M$walk, D$walk, D$openmp)
  w("- **Simulated data:** langevinSSM %s, `simLangevin` (underdamped, beta = (%s), sigma = %g, gamma = %g) on `exampleCovs`.",
    S$version, paste(CFG$par$beta, collapse = ", "), CFG$par$sigma, CFG$par$gamma)
  w("  - %d animals, %d fixes, subsampled to irregular times (median dt %.3f).", length(unique(S$sim$id)), nrow(S$sim),
    median(S$sim$dt[S$sim$dt > 0]))
  w("  - Argos-type error ellipses (median smaj %.2f).", median(S$sim$smaj))
  w("- **Grids:** `exampleCovs` aggregated by %s, i.e. %s cells.", paste(gs, collapse = ", "),
    paste(format(cells[as.character(gs)], big.mark = ",", trim = TRUE), collapse = ", "))
  w("- **Model:** movement `%s`, log links, `norm = FALSE`. −2ll evaluated at %d parameter vectors.",
    deparse(CFG$form_m), length(unique(V$par)))
  w("- **Timing:** median of %d run(s) after one warm-up. Machine: %s, %d cores, R %s.", CFG$nrep, Sys.info()[["sysname"]],
    parallel::detectCores(), getRversion())
  w("")
  w("## Checks")
  w("")
  w("- **L (`proc_Langevin`), master vs ctmcCore `buffer` (abs tol %g): %s.**", CFG$L_tol, if (ok_L) "PASS" else "FAIL")
  for (i in which(Lc$compare == "master vs ctmcCore buffer"))
    w("  - %s: %d vs %d non-zeros, %d/%d cells only in one version, max abs diff %.3g.", Lc$grid[i], Lc$nnz_a[i], Lc$nnz_b[i],
      Lc$only_a[i], Lc$only_b[i], Lc$max_abs_all[i])
  w("- **L (`proc_telem`), master vs ctmcCore `buffer` (abs tol %g): %s.**", CFG$L_tol, if (ok_Lt) "PASS" else "FAIL")
  for (i in which(Lc_telem$compare == "master vs ctmcCore buffer"))
    w("  - %s: %d vs %d non-zeros, %d/%d cells only in one version, max abs diff %.3g.", Lc_telem$grid[i], Lc_telem$nnz_a[i], Lc_telem$nnz_b[i],
      Lc_telem$only_a[i], Lc_telem$only_b[i], Lc_telem$max_abs_all[i])
  w("- **−2ll, master vs ctmcCore (`buffer` L, and the ctmcCore likelihood on master's own L), rel tol %g: %s.**",
    CFG$rel_tol, if (ok_V) "PASS" else "FAIL")
  w("  - Max relative difference %.3g over %d comparisons.", max(V$rel_diff[V$expect_equal]), sum(V$expect_equal & V$version == "ctmcCore"))
  w("- **Joint call vs sum of per-animal values (ctmcCore):** max abs diff %.3g.", max(abs(jt$n2ll.x - jt$n2ll.y)))
  w("- **−2ll with `p = %g` (p2), master vs ctmcCore (incl. `ctmc_n2ll_grad`), rel tol %g: %s.**",
    CFG$p_outlier, CFG$rel_tol, if (ok_VP) "PASS" else "FAIL")
  w("  - Max relative difference %.3g over %d comparisons (joint vs per-animal max abs diff %.3g).",
    max(VP$rel_diff[VP$version == "ctmcCore"]), sum(VP$version == "ctmcCore"), max(abs(jtp$n2ll.x - jtp$n2ll.y)))
  w("- **`predict_ctmc` (p2), master vs ctmcCore (abs tol %g) and joint vs per-animal (abs tol %g): %s.**",
    CFG$pred_tol, CFG$L_tol, if (ok_PR) "PASS" else "FAIL")
  for (i in seq_len(nrow(PRV)))
    w("  - %s, %s: max abs diff %.3g (max row-sum err %.3g).", PRV$grid[i], PRV$compare[i], PRV$max_abs[i], PRV$max_rowsum_err[i])
  w("- **`predict_ctmc` with `p = %g` (p2), master vs ctmcCore (abs tol %g) and joint vs per-animal (abs tol %g): %s.**",
    CFG$p_outlier, CFG$pred_tol, CFG$L_tol, if (ok_PRP) "PASS" else "FAIL")
  for (i in seq_len(nrow(PRVP)))
    w("  - %s, %s: max abs diff %.3g (max row-sum err %.3g).", PRVP$grid[i], PRVP$compare[i], PRVP$max_abs[i], PRVP$max_rowsum_err[i])
  w("- **`get_lim_ud` (p2), abs tol %g: %s.**", CFG$ud_tol, if (ok_UD) "PASS" else "FAIL")
  for (i in seq_len(nrow(UDV)))
    w("  - %s, %s: max abs diff %.3g.", UDV$grid[i], UDV$compare[i], UDV$max_abs[i])
  if (!is.null(FT) && nrow(FT) == 2) {
    w("- **Full fit of animal 1 (`p = 0`)** (%s cells, nlminb, same start):", format(cells[as.character(FT$grid[1])], big.mark = ","))
    w("  - −2ll: master %.7f, ctmcCore %.7f (difference %.3g).", FT$n2ll[1], FT$n2ll[2], FT$n2ll[2] - FT$n2ll[1])
    w("  - Max abs parameter difference %.3g; convergence codes %s.", max(abs(FT$par[[1]] - FT$par[[2]])), paste(FT$convergence, collapse = "/"))
  }
  if (!is.null(FTP) && nrow(FTP) == 2) {
    w("- **Full fit of animal 1 (`p = TRUE`, start `p = %g`)** (%s cells, nlminb, same start):", CFG$p_outlier, format(cells[as.character(FTP$grid[1])], big.mark = ","))
    w("  - −2ll: master %.7f, ctmcCore %.7f (difference %.3g).", FTP$n2ll[1], FTP$n2ll[2], FTP$n2ll[2] - FTP$n2ll[1])
    w("  - Max abs parameter difference %.3g; convergence codes %s.", max(abs(FTP$par[[1]] - FTP$par[[2]])), paste(FTP$convergence, collapse = "/"))
  }
  dsc <- Lc[Lc$compare == "master vs ctmcCore disc", ]
  dv <- V[V$L_from == "ctmcCore disc", ]
  w("- **`disc` vs `buffer` (not expected to be identical):**")
  w("  - Extra cells in `disc` that the polygonised buffer misses (`proc_Langevin`): %s.",
    paste(sprintf("%s cells: %d", format(cells[sub("^grid", "", dsc$grid)], big.mark = ",", trim = TRUE), dsc$only_b), collapse = "; "))
  w("  - Its −2ll differs from master by %.2g to %.2g (relative).", min(dv$rel_diff), max(dv$rel_diff))
  w("")
  w("## Speed")
  w("")
  w("Speed-up = master time / ctmcCore time (or LU time / closed-form time for `form = \"logistic\"` in `get_lim_ud`). All track times are for all animals together.")
  w("")
  w("### `proc_Langevin`")
  w("")
  pt <- PT[PT$version == "ctmcCore", ]
  tab <- do.call(rbind, lapply(gs, function(g) {
    d <- pt[pt$grid == g, ]; mv <- PT$master_time[PT$grid == g][1]
    cell <- function(nb, cl, th) { r <- d[d$neighborhood == nb & d$call == cl & d$threads == th, ]
    if (nrow(r)) sprintf("%.3f s (%.0f×)", r$time, r$speedup) else "—" }
    data.frame(cells = format(cells[as.character(g)], big.mark = ","), master = sprintf("%.2f s", mv),
               `buffer, per animal, 1 thr` = cell("buffer", "per animal", 1), `buffer, one call, 2 thr` = cell("buffer", "one call (id)", max(CFG$threads)),
               `disc, per animal, 1 thr` = cell("disc", "per animal", 1), `disc, one call, 2 thr` = cell("disc", "one call (id)", max(CFG$threads)),
               check.names = FALSE)
  }))
  L <- c(L, md_tab(tab)); w("")
  w("### `proc_telem`")
  w("")
  ptt <- PT_telem[PT_telem$version == "ctmcCore", ]
  tab <- do.call(rbind, lapply(gs, function(g) {
    d <- ptt[ptt$grid == g, ]; mv <- PT_telem$master_time[PT_telem$grid == g][1]
    cell <- function(nb, cl, th) { r <- d[d$neighborhood == nb & d$call == cl & d$threads == th, ]
    if (nrow(r)) sprintf("%.3f s (%.0f×)", r$time, r$speedup) else "—" }
    data.frame(cells = format(cells[as.character(g)], big.mark = ","), master = sprintf("%.2f s", mv),
               `buffer, per animal, 1 thr` = cell("buffer", "per animal", 1), `buffer, list call, 2 thr` = cell("buffer", "one call (list)", max(CFG$threads)),
               `disc, per animal, 1 thr` = cell("disc", "per animal", 1), `disc, list call, 2 thr` = cell("disc", "one call (list)", max(CFG$threads)),
               check.names = FALSE)
  }))
  L <- c(L, md_tab(tab)); w("")
  w("### −2 log-likelihood (one evaluation; range over parameter vectors)")
  w("")
  lt <- LT[LT$version == "ctmcCore", ]
  tab <- do.call(rbind, lapply(gs, function(g) {
    d <- lt[lt$grid == g, ]; mv <- unique(LT[LT$grid == g & LT$version == "master", c("par", "time")])
    cell <- function(Lf, how, th) { r <- d[d$L_from == Lf & d$how == how & d$threads == th, ]
    if (nrow(r)) sprintf("%s s (%s×)", rng(r$time, 3), rng(r$speedup, 0)) else "—" }
    data.frame(cells = format(cells[as.character(g)], big.mark = ","), master = sprintf("%s s", rng(mv$time, 2)),
               `per animal, master's L` = cell("master buffer", "ctmc_n2ll_joint per animal", 1),
               `per animal, buffer` = cell("ctmcCore buffer", "ctmc_n2ll_joint per animal", 1),
               `joint, 1 thr` = cell("ctmcCore buffer", "ctmc_n2ll_joint one joint call", 1),
               `joint, 2 thr` = cell("ctmcCore buffer", "ctmc_n2ll_joint one joint call", max(CFG$threads)),
               check.names = FALSE)
  }))
  L <- c(L, md_tab(tab)); w("")
  w("### −2 log-likelihood with `p = %g` (p2, one evaluation, all animals)", CFG$p_outlier)
  w("")
  ltp <- LTP[LTP$version == "ctmcCore", ]
  tab <- do.call(rbind, lapply(gs, function(g) {
    d <- ltp[ltp$grid == g, ]; mv <- LTP$master_time[LTP$grid == g][1]
    cell <- function(Lf, how, th) { r <- d[d$L_from == Lf & d$how == how & d$threads == th, ]
    if (nrow(r)) sprintf("%.3f s (%.1f×)", r$time, r$speedup) else "—" }
    data.frame(cells = format(cells[as.character(g)], big.mark = ","), master = sprintf("%.2f s", mv),
               `per animal, master's L` = cell("master buffer", "ctmc_n2ll_joint per animal", 1),
               `joint, 1 thr` = cell("ctmcCore buffer", "ctmc_n2ll_joint one joint call", 1),
               `joint, 2 thr` = cell("ctmcCore buffer", "ctmc_n2ll_joint one joint call", max(CFG$threads)),
               `grad, 2 thr` = cell("ctmcCore buffer", "ctmc_n2ll_grad one joint call", max(CFG$threads)),
               check.names = FALSE)
  }))
  L <- c(L, md_tab(tab)); w("")
  w("### `predict_ctmc` (p2, all animals)")
  w("")
  prt <- PRT[PRT$version == "ctmcCore", ]
  tab <- do.call(rbind, lapply(gs, function(g) {
    d <- prt[prt$grid == g, ]; mv <- PRT$master_time[PRT$grid == g][1]
    cell <- function(how, th) { r <- d[d$how == how & d$threads == th, ]
    if (nrow(r)) sprintf("%.3f s (%.0f×)", r$time, r$speedup) else "—" }
    data.frame(cells = format(cells[as.character(g)], big.mark = ","), master = sprintf("%.2f s", mv),
               `per animal, 1 thr` = cell("predict_ctmc per animal", 1),
               `joint, 1 thr` = cell("predict_ctmc one joint call", 1),
               `joint, 2 thr` = cell("predict_ctmc one joint call", max(CFG$threads)),
               check.names = FALSE)
  }))
  L <- c(L, md_tab(tab)); w("")
  w("### `predict_ctmc` with `p = %g` (p2, all animals)", CFG$p_outlier)
  w("")
  prtp <- PRTP[PRTP$version == "ctmcCore", ]
  tab <- do.call(rbind, lapply(gs, function(g) {
    d <- prtp[prtp$grid == g, ]; mv <- PRTP$master_time[PRTP$grid == g][1]
    cell <- function(how, th) { r <- d[d$how == how & d$threads == th, ]
    if (nrow(r)) sprintf("%.3f s (%.1f×)", r$time, r$speedup) else "—" }
    data.frame(cells = format(cells[as.character(g)], big.mark = ","), master = sprintf("%.2f s", mv),
               `per animal, 1 thr` = cell("predict_ctmc per animal", 1),
               `joint, 1 thr` = cell("predict_ctmc one joint call", 1),
               `joint, 2 thr` = cell("predict_ctmc one joint call", max(CFG$threads)),
               check.names = FALSE)
  }))
  L <- c(L, md_tab(tab)); w("")
  w("### `get_lim_ud` (p2)")
  w("")
  tab <- do.call(rbind, lapply(gs, function(g) {
    d <- UDT[UDT$grid == g, ]
    cell <- function(ver, fm, meth) { r <- d[d$version == ver & d$form == fm & d$method == meth, ]
    if (nrow(r)) sprintf("%.4f s (%.1f×)", r$time, r$speedup) else "—" }
    mv <- d$time[d$version == "master" & d$form == "mult" & d$method == "lu"][1]
    lv <- d$time[d$version == "ctmcCore" & d$form == "logistic" & d$method == "lu"][1]
    data.frame(cells = format(cells[as.character(g)], big.mark = ","),
               `master (mult, lu)` = sprintf("%.4f s", mv),
               `ctmcCore (mult, lu)` = cell("ctmcCore", "mult", "lu"),
               `ctmcCore (logistic, lu)` = sprintf("%.4f s", lv),
               `ctmcCore (logistic, closed)` = cell("ctmcCore", "logistic", "closed"),
               check.names = FALSE)
  }))
  L <- c(L, md_tab(tab)); w("")
  if (!is.null(FT) && nrow(FT) == 2)
    w("**Full fit, animal 1 (`p = 0`):** master %.1f s → ctmcCore %.2f s (%.0f×).", FT$time[1], FT$time[2], FT$time[1] / FT$time[2])
  if (!is.null(FTP) && nrow(FTP) == 2)
    w("**Full fit, animal 1 (`p = TRUE`):** master %.1f s → ctmcCore %.2f s (%.1f×).", FTP$time[1], FTP$time[2], FTP$time[1] / FTP$time[2])
  w("")
  w("## Notes")
  w("")
  w("- **master has no joint likelihood or prediction,** so master figures are per-animal (`ctmc_n2ll` summed; `ctmc_predict_arma` looped per animal).")
  w("- **`predict_ctmc` on master:** master's `predict_ctmc()` R wrapper omits `hij`, `l_r`, and `u_r` when calling `ctmc_predict_arma()`. The master baseline calls master's `ctmc_predict_arma()` directly with those three arguments supplied from `data_list` (dense forward-backward), while ctmcCore runs `predict_ctmc()` (sparse active-set `ctmc_predict_joint_arma`).")
  w("- **`proc_telem`:** evaluated on the same simulated tracks assigned a local LAEA projected CRS (meters), converted to EPSG:4326 `telemetry` objects with Argos error covariances (`COV.x.x`, `COV.y.y`, `COV.x.y`).")
  w("- **`get_lim_ud`:** compares `form = \"mult\"` (`method = \"lu\"`) across master and ctmcCore, and on ctmcCore compares the new exact closed-form `method = \"closed\"` against `method = \"lu\"` for `form = \"logistic\"`.")
  w("- **\"per animal, master's L\"** runs the ctmcCore likelihood on exactly the inputs master used. It isolates the likelihood code from the `proc_Langevin` step.")
  w("- **`disc`** uses every cell that touches the exact error circle, while `buffer` uses `terra::buffer` + `terra::cells(touches = TRUE)`. Only `buffer` is expected to match master.")
  if (any(!vapply(c("ctmm", "rARPACK"), requireNamespace, TRUE, quietly = TRUE)))
    w("- **`ctmm`/`rARPACK`:** not installed on this machine, so they were removed from DESCRIPTION/NAMESPACE of both builds before installing.")
  w("- **Files:** `walkbench_summary.txt` (all tables), `walkbench_*.csv`, `walkbench_results.rds`.")
  writeLines(L, f, useBytes = TRUE)
  invisible(f)
}

ok_L  <- all(Lc$pass, na.rm = TRUE); ok_Lt <- all(Lc_telem$pass, na.rm = TRUE)
ok_V  <- all(V$pass, na.rm = TRUE);  ok_VP <- all(VP$pass, na.rm = TRUE)
ok_PR <- all(PRV$pass, na.rm = TRUE); ok_PRP <- all(PRVP$pass, na.rm = TRUE)
ok_UD <- all(UDV$pass, na.rm = TRUE)
say("\nCHECK  L identical (proc_Langevin, master vs ctmcCore buffer, tol %g): %s", CFG$L_tol, if (ok_L) "PASS" else "FAIL")
say("CHECK  L identical (proc_telem,    master vs ctmcCore buffer, tol %g): %s", CFG$L_tol, if (ok_Lt) "PASS" else "FAIL")
say("CHECK  -2ll equal (master vs ctmcCore, buffer / master L, rel tol %g): %s  (max rel diff %.3g)",
    CFG$rel_tol, if (ok_V) "PASS" else "FAIL", max(V$rel_diff[V$expect_equal]))
jt <- merge(subset(V, version == "ctmcCore" & how == "ctmc_n2ll_joint per animal", c(grid, par, L_from, n2ll)),
            subset(V, version == "ctmcCore" & how == "ctmc_n2ll_joint one joint call", c(grid, par, L_from, threads, n2ll)),
            by = c("grid", "par", "L_from"))
say("CHECK  joint call = sum of per-animal (ctmcCore): max abs diff %.3g", max(abs(jt$n2ll.x - jt$n2ll.y)))
jtp <- merge(subset(VP, version == "ctmcCore" & how == "ctmc_n2ll_joint per animal", c(grid, L_from, n2ll)),
             subset(VP, version == "ctmcCore" & how == "ctmc_n2ll_joint one joint call", c(grid, L_from, threads, n2ll)),
             by = c("grid", "L_from"))
say("CHECK  -2ll with p = %g equal (master vs ctmcCore incl. grad, rel tol %g): %s  (max rel diff %.3g; joint vs per-animal %.3g)",
    CFG$p_outlier, CFG$rel_tol, if (ok_VP) "PASS" else "FAIL",
    max(VP$rel_diff[VP$version == "ctmcCore"]), max(abs(jtp$n2ll.x - jtp$n2ll.y)))
say("CHECK  predict_ctmc (master vs ctmcCore tol %g, joint vs per-animal tol %g): %s  (max abs diff %.3g)",
    CFG$pred_tol, CFG$L_tol, if (ok_PR) "PASS" else "FAIL", max(PRV$max_abs))
say("CHECK  predict_ctmc with p = %g (master vs ctmcCore tol %g, joint vs per-animal tol %g): %s  (max abs diff %.3g)",
    CFG$p_outlier, CFG$pred_tol, CFG$L_tol, if (ok_PRP) "PASS" else "FAIL", max(PRVP$max_abs))
say("CHECK  get_lim_ud (mult master vs ctmcCore & logistic closed vs lu, tol %g): %s  (max abs diff %.3g)",
    CFG$ud_tol, if (ok_UD) "PASS" else "FAIL", max(UDV$max_abs))
write_report()
say("Results and write-up (walkbench_report.md) written to %s", res_dir)
