library(tidyverse)
library(terra)
library(viridis)
library(ggplot2)
library(tidyterra)
library(patchwork)
library(sf)
library(Rcpp)
library(fields)
library(future)
library(furrr)
library(langevinSSM) # remotes::install_github('bmcclintock/langevinSSM)
library(here)
library(walk)  # remotes::install_github('dsjohnson/walk@logistic', subdir="walk")

#' -----------------------------------------------------------------------------
#' Simulation parameters
#' -----------------------------------------------------------------------------
nsims <- 100
nbAnimals <- 5 # number of tracks
obsPerAnimal <- 100000 # number of simulated locations per track
timeStep <- 0.01 # time scale of simulation (should be small to help prevent discretization error)

models <- c("underdamped","overdamped")

betaList <- list(             # resource selection coefficients for the spatial covariates (cov_1, cov_2, ... cov_ncov, d2c)
  c(-4, 6, 5, -0.1),    # High Gradient - Fast Diffusion
  c(-1, 2, 0, -0.1))    # Low Gradient - Slow Diffusion

sigmaList <- list(      # diffusion (or speed) parameter
  2.5, # Fast Diffusion
  1)   # Slow Diffusion

gamma <- 0.5 # friction parameter (smaller value -> more directional persistence); ignored unless model=="underdamped"
psi <- 1 # error ellipse scaling parameter

includeBarrier <- TRUE
if(includeBarrier) betaList <- lapply(betaList,function(x) c(x,-0.1)) # add d2coast covariate

## sampling rate, missing data, and measurement error
samplingRate <- 1 # for subsampling observations from true continuous-time model (e.g. if samplingRate = 2 then data are roughly thinned by 2); must be >= 1; note bias increases with samplingRate, but relationships largely preserved
propMissingVec <- c(0.99,0.995,0.998)

smaj.sdVec <- c(0.5,2.5,5,10) # SD for semi-major error ellipse axis; smaj ~ abs(Normal(0,smaj.sd))
eor.lim <- c(0,180) # range for error ellipse orientation (in degrees from north); eor ~ Uniform(eor.lim[1],eor.lim[2])

## specify scale and spatial autocorrelation for covariates
sca <- 200 # bounding box scale for Langevin diffusion
obsBuff <- 10 # buffer around observed locations for defining raster extent for {walk}
covRange <- c(0.1,0.5) # lower and upper bounds for covariate spatial range parameter (lower has less spatial autocorrelation)

langRes <- 1 # cell resolution for Langevin diffusion simulation and fitting
walkResVec <- c(1,2,5,8) # cell resolution for walk model fitting (should be >= langRes)

nthreads <- nbAnimals

#' -----------------------------------------------------------------------------
#' walk model form (requires walk with walk_logistic_form.patch applied)
#' -----------------------------------------------------------------------------
#' "mult"     : q_ij = exp(b0) * exp((x_j - x_i)'b)            UD ~ exp(2 x'b)        => beta = 2 b
#' "sde"      : q_ij = exp(b0)/(k h^2) + f(mu_ij)/((k/2) h),    mu_ij = b'(x_j - x_i)/h (Langevin drift along the edge)
#'                                                              UD ~ exp(2 x'b/exp(b0)) => beta = 2 b / exp(b0)
#' "logistic" : q_ij = lambda * logistic((x_j - x_i)'b)         UD ~ exp(x'b)/lambda    => beta = b
#'              lambda = U*logistic(a0) (link "logit", bounded by U) or exp(a0) (link "log")
#' 'beta' columns of parMat are on the Langevin (UD) scale for every form, so they are directly
#' comparable with the true beta and with parMatLang; the raw walk estimates are kept in parMatRaw.
walkForm <- "mult"          # one of "mult", "sde", "logistic"
walkForm <- match.arg(walkForm, c("mult", "sde", "logistic"))
sdeA <- Inf                 # "sde" only: drift transform; Inf = hard plus max(0,x) (default), finite = soft plus (see ?ctmc_control)
logisticLink <- "logit"     # "logistic" only: residency link, "logit" (rate bounded by U) or "log" (unbounded)
logisticUmult <- 10         # "logistic" + "logit" only: U = logisticUmult * (2 D / h^2), where 2 D / h^2 is the value of
# lambda implied by the true diffusion D (see below). U is fixed, not estimated; with real data
# set it from an upper bound on the diffusion rate instead.
walkClip <- 0               # optional cap on the total leaving rate of a cell (0 = none), see ?ctmc_control

#' -----------------------------------------------------------------------------
#' Memory
#' -----------------------------------------------------------------------------
#' Each replicate's simulated track (nbAnimals*obsPerAnimal rows, ~60 MB) and walk fit (whose data_list holds the
#' observation likelihood matrix L twice, as L and Lt; its size grows with the error-ellipse area, ~smaj^2, divided
#' by the cell area) used to be kept for all nsims replicates, so memory grew with every replicate until R crashed.
#' Now they are dropped after each replicate unless keepObjects = TRUE; only the results matrices are kept.
keepObjects <- FALSE        # TRUE keeps every replicate's data and fits in the lists below (many GB for large smaj.sd)
showPlots <- TRUE           # per-replicate UD plots (the plot history is cleared each replicate)
plotPathMax <- 20000        # the true path in the plot is thinned to at most this many points (it has nbAnimals*obsPerAnimal)
useSubprocess <- TRUE       # run every replicate in a new R process (needs the 'callr' package); see the loop below
repFile <- "simulations/walk_sim_replicate.R"   # the replicate (simulate + fit); sourced in the subprocess or here
# A checkpoint (<results file>_checkpoint.RData) is saved after every replicate. After a crash, re-running the script
# resumes at the next replicate with the same random number stream, so the results equal those of an uninterrupted run.

if(useSubprocess && !requireNamespace("callr", quietly = TRUE)) stop("useSubprocess = TRUE needs the 'callr' package: install.packages('callr')")

# memory of this R process (MB), as seen by the operating system (R heap + C++ memory)
procMB <- function() suppressWarnings(as.numeric(system(sprintf("ps -o rss= -p %d", Sys.getpid()), intern = TRUE))) / 1024
# Diagnostic for useSubprocess = FALSE: ask the C allocator to give free memory back to the OS (macOS:
# malloc_zone_pressure_relief, Linux: malloc_trim). If the process memory then drops a lot, the growth is memory that
# was freed but kept by the allocator; if it does not, something is still holding (leaking) it.
trimMallocAvailable <- !useSubprocess && !inherits(try(Rcpp::cppFunction(includes = "
#ifdef __APPLE__
#include <malloc/malloc.h>
#elif defined(__GLIBC__)
#include <malloc.h>
#endif
", code = "
double trimMalloc() {
#ifdef __APPLE__
  return (double) malloc_zone_pressure_relief(NULL, 0);
#elif defined(__GLIBC__)
  return (double) malloc_trim(0);
#else
  return 0.0;
#endif
}"), silent = TRUE), "try-error")

## coastline placement (see simLand.R): the coast passes coastDist*udSD from the UD centre (origin)
source("simulations/simLand.R")
coastDist <- c(0.3, 1)   # in units of the d2c UD scale sqrt(sca / (2 |beta_d2c|))
landBuff <- 3            # walk mask keeps land cells within landBuff (coordinate units) of the coast

rasterMetrics <- function(r1, r2) {
  
  # Ensure NAs match perfectly before calculating
  overlap_mask <- terra::mask(r1, r2)
  r2 <- terra::mask(r2, overlap_mask)
  
  # Extract values as vectors, dropping NAs
  v1 <- terra::values(overlap_mask, mat = FALSE, na.rm = TRUE)
  v2 <- terra::values(r2, mat = FALSE, na.rm = TRUE)
  
  if (length(v1) == 0 || length(v2) == 0) return(c(BA = NA, SchoenerD = NA, RMSE_log = NA))
  
  # Normalize to true probability distributions (sum to 1)
  p <- v1 / sum(v1)
  q <- v2 / sum(v2)
  
  # Bhattacharyya's Affinity (Pattern / Colocation)
  BA <- sum(sqrt(p * q))
  
  # Schoener's D (Absolute Probability Intersection)
  SchoenerD <- 1 - 0.5 * sum(abs(p - q))
  
  # RMSE of log(UD) (Magnitude / Intensity deviation)
  # Prevent log(0) by filtering out 0s if any exist
  valid_idx <- p > 0 & q > 0
  RMSE_log <- sqrt(mean((log(p[valid_idx]) - log(q[valid_idx]))^2))
  
  return(c(BA = BA, SchoenerD = SchoenerD, RMSE_log = RMSE_log))
}

for(ind in 1:length(sigmaList)){
  
  sigma <- sigmaList[[ind]]
  beta <- betaList[[ind]]
  
  ncov <- length(beta) - 1 - includeBarrier # number of spatial covariates to be generated using simCov
  
  for(model in models){
    
    #' -----------------------------------------------------------------------------
    #' Discretization & Stability Checks
    #' -----------------------------------------------------------------------------
    if (model == "underdamped") {
      # Expected distance traveled in one timeStep
      exp_step <- (sigma / sqrt(2 * gamma)) * timeStep
      
      # Temporal stability check: gamma * dt should be << 1
      if ((gamma * timeStep) > 0.1) {
        warning(sprintf("Temporal instability risk: gamma * timeStep (%.3f) is large. Euler integration may be unstable. Consider decreasing timeStep.", 
                        gamma * timeStep),immediate. = TRUE)
      }
    } else if (model == "overdamped") {
      # Expected distance traveled in one timeStep (2D Brownian motion)
      exp_step <- sigma * sqrt((pi / 2) * timeStep)
    }
    
    # Spatial sampling check: step length should be << langRes
    step_ratio <- exp_step / langRes
    
    if (step_ratio > 0.25) {
      warning(sprintf(
        "Expected step length (%.4f) is large relative to langRes (%g). Consider decreasing timeStep or increasing langRes.", 
        exp_step, langRes
      ), immediate. = TRUE)
    }
    
    for(propMissing in propMissingVec){
      
      for(smaj.sd in smaj.sdVec){
        
        smin.sd <- smaj.sd/2 # SD for semi-minor error ellipse axis; smin ~ abs(Normal(0,smin.sd))
        
        measurementError <- list(smaj.sd=smaj.sd,smin.sd=smin.sd,eor.lim=eor.lim) 
        
        if(smaj.sd==2.5) resInd <- walkResVec
        else resInd <- 2
        
        for(walkRes in resInd){
          
          simLang <- subDatWalk <- spatialCovs <- spatialCovsWalk <- langFit <- walkFit <- vector("list",nsims)
          
          parMat <- matrix(NA,nrow=nsims,ncov+5+includeBarrier)
          colnames(parMat) <- c(paste0("beta",1:(ncov+1+includeBarrier)),"sigma_eq","BA","SchoenerD","RMSE_log")
          # raw walk estimates (beta_q_r, beta_q_m) on the scale of the walk model
          parMatRaw <- matrix(NA,nrow=nsims,ncov+2+includeBarrier)
          colnames(parMatRaw) <- c("beta_q_r",paste0("beta_q_m",1:(ncov+1+includeBarrier)))
          
          parMatLang <- matrix(NA,nrow=nsims,ncov+5+1+includeBarrier)
          colnames(parMatLang) <- c(paste0("beta",1:(ncov+1+includeBarrier)),"sigma","gamma","BA","SchoenerD","RMSE_log")
          
          cur_params <- list(
            model = model,
            nsims = nsims,
            nbAnimals = nbAnimals,
            obsPerAnimal = obsPerAnimal,
            timeStep = timeStep,
            sigma = sigma,
            gamma = gamma,
            psi = psi,
            includeBarrier = includeBarrier,
            samplingRate = samplingRate,
            propMissing = propMissing,
            smaj.sd = smaj.sd,
            sca = sca,
            langRes = langRes,
            walkRes = walkRes,
            walkForm = walkForm
          )
          if(walkForm == "sde" && is.finite(sdeA)) cur_params$sdeA <- sdeA
          if(walkForm == "logistic"){
            cur_params$logisticLink <- logisticLink
            if(logisticLink == "logit") cur_params$logisticUmult <- logisticUmult
          }
          if(walkClip > 0) cur_params$walkClip <- walkClip
          
          # Collapse all parameters into key=value pairs separated by underscores
          param_tags <- paste(names(cur_params), cur_params, sep = "=", collapse = "_")
          
          # Construct the fileName
          fileName <- paste0("simulations/results/sim_results_", param_tags, ".RData")
          
          print(cur_params)
          
          if(!file.exists(fileName)){
            
            #' -----------------------------------------------------------------------------
            #' Begin simulation here
            #' -----------------------------------------------------------------------------
            set.seed(1,kind="Mersenne-Twister",normal.kind="Inversion")
            ckptFile <- sub("\\.RData$", "_checkpoint.RData", fileName)
            isimStart <- 1
            if(file.exists(ckptFile)){
              load(ckptFile)   # parMat, parMatRaw, parMatLang, ckpt_isim, ckpt_seed
              assign(".Random.seed", ckpt_seed, envir = .GlobalEnv)
              isimStart <- ckpt_isim + 1
              message("Resuming from checkpoint after simulation ", ckpt_isim)
            }
            for(isim in seq(isimStart, length.out = max(0, nsims - isimStart + 1))){
              
              message("Simulation ",isim)
              
              if(walkRes < langRes) stop("walkRes must be >= langRes)")
              
              if(useSubprocess){
                # The whole replicate runs in a new R process. When it ends, the operating system takes back all of
                # its memory, including the C++ memory (TMB tapes, CHOLMOD factors, terra, walk) that R's gc() cannot see
                # and that the macOS allocator does not give back while the process lives. The random number state is
                # passed in and returned, so the results are the same as with useSubprocess = FALSE.
                # Settings the replicate uses: every object of this session whose name appears in the replicate script.
                repNames <- intersect(all.names(parse(repFile)), ls(envir = environment(), all.names = FALSE))
                repVars <- mget(repNames, envir = environment())
                repVars <- repVars[!vapply(repVars, function(x) inherits(x, c("SpatRaster", "SpatVector")), TRUE)]
                rep_seed <- get(".Random.seed", envir = .GlobalEnv)
                res <- NULL
                for(attempt in 1:3){
                  res <- tryCatch(callr::r(function(vars, seed, repFile, wd){
                    setwd(wd)
                    list2env(vars, envir = globalenv())
                    assign(".Random.seed", seed, envir = globalenv())
                    source(repFile, local = globalenv())
                    isim <- get("isim", envir = globalenv())
                    rss <- suppressWarnings(as.numeric(system(sprintf("ps -o rss= -p %d", Sys.getpid()), intern = TRUE))) / 1024
                    list(parMat = parMat[isim, ], parMatRaw = parMatRaw[isim, ], parMatLang = parMatLang[isim, ],
                         seed = get(".Random.seed", envir = globalenv()), plot = repPlot, rss = rss)
                  }, args = list(vars = repVars, seed = rep_seed, repFile = normalizePath(repFile), wd = getwd()),
                  show = TRUE, stderr = "2>&1", spinner = FALSE, libpath = .libPaths()),
                  error = function(e) e)
                  if(!inherits(res, "error")) break
                  # the subprocess failed (an uncaught error, or it was killed, e.g. out of memory); this session is
                  # unaffected. Advance the random numbers so that the next attempt is a different replicate.
                  message("    Simulation ", isim, ": the subprocess failed (", conditionMessage(res), "); attempt ", attempt + 1)
                  assign(".Random.seed", rep_seed, envir = .GlobalEnv); invisible(runif(attempt))
                  rep_seed <- get(".Random.seed", envir = .GlobalEnv)
                }
                if(inherits(res, "error")) stop("Simulation ", isim, " failed 3 times: ", conditionMessage(res))
                parMat[isim, ] <- res$parMat; parMatRaw[isim, ] <- res$parMatRaw; parMatLang[isim, ] <- res$parMatLang
                assign(".Random.seed", res$seed, envir = .GlobalEnv)
                if(showPlots && !is.null(res$plot)){
                  if(!is.null(grDevices::dev.list())) grDevices::dev.off()
                  print(res$plot)
                }
                childRSS <- res$rss
                rm(res, repVars)
              } else {
                source(repFile, local = environment())
                if(showPlots && !is.null(repPlot)){
                  # close the previous plot first: RStudio keeps every plot of the session in the Plots pane history
                  if(!is.null(grDevices::dev.list())) grDevices::dev.off()
                  print(repPlot)
                }
                childRSS <- NA
                # free this replicate's data, fits and temporary objects (only the results matrices are kept)
                if(!keepObjects){
                  simLang[isim] <- subDatWalk[isim] <- spatialCovs[isim] <- spatialCovsWalk[isim] <- langFit[isim] <- walkFit[isim] <- list(NULL)
                }
                rm(list = intersect(c("out_data", "pt_data", "walk_data", "ud", "Q", "cells", "coarse_ud", "est_ud_resampled",
                                      "exptrueUD", "plot_ud", "p1", "p2", "p3", "pathTrue", "trueUD", "langUD", "cropCovs",
                                      "cropCovsWalk", "maskRast", "ff", "ff2", "tmp", "fail_fit", "repPlot"), ls()))
              }
              mem <- gc(verbose = FALSE)
              rss <- procMB()
              trimmed <- if(!useSubprocess && trimMallocAvailable) { trimMalloc(); procMB() } else NA
              message(sprintf("    Simulation %d done; R heap %.0f MB, this process %.0f MB%s%s", isim, sum(mem[, 2]), rss,
                              if(is.finite(trimmed)) sprintf(" (%.0f MB after returning free memory to the OS)", trimmed) else "",
                              if(is.finite(childRSS)) sprintf(", replicate subprocess at its end %.0f MB", childRSS) else ""))
              
              # checkpoint (see 'Memory' above)
              ckpt_isim <- isim
              ckpt_seed <- get(".Random.seed", envir = .GlobalEnv)
              save(parMat, parMatRaw, parMatLang, cur_params, ckpt_isim, ckpt_seed, file = ckptFile)
            }
            
            save(parMat, parMatRaw, parMatLang, cur_params, file = fileName)
            unlink(ckptFile)
          } else {
            load(fileName)
            print(apply(parMat,2,mean,na.rm=TRUE))
            print(apply(parMatLang,2,mean,na.rm=TRUE))
          }
        }
      }
    }
  }
}
