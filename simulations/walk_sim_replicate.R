#' -----------------------------------------------------------------------------
#' One replicate of walk_sim_test.R (simulate, fit langevinSSM, fit walk).
#' Sourced by walk_sim_test.R, in a fresh R process (useSubprocess = TRUE) or in the session itself.
#' Uses the settings of the main script (isim, model, par, ...) and fills row isim of parMat, parMatRaw and
#' parMatLang; repPlot is the UD plot (or NULL).
#' -----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse); library(terra); library(ggplot2); library(tidyterra); library(patchwork); library(sf)
  library(langevinSSM); library(walk)
})
repPlot <- NULL
# Simulate path
if(model=="underdamped"){
  par <- list(beta=beta,sigma=sigma,gamma=gamma,psi=psi)
} else {
  par <- list(beta=beta,sigma=sigma,psi=psi)
}

# simulate "high resolution" tracks
simLang[[isim]] <- walkFit[[isim]] <- tryCatch(stop(),error=function(e) e)
while(inherits(simLang[[isim]],"error") | inherits(walkFit[[isim]],"error")){
  simLang[[isim]] <- walkFit[[isim]] <- tryCatch(stop(),error=function(e) e)
  
  # Simulate spatial habitat
  covNames <- c("cov1","cov2","cov3","d2c")
  spatialCovs[[isim]] <- list()
  
  for(i in 1:ncov) {
    spatialCovs[[isim]][[i]] <- list()
    irange <- runif(1,covRange[1],covRange[2])
    
    # Generate the covariate natively at langRes by passing it to simCov
    spatialCovs[[isim]][[i]] <- simCov(sca = sca, res = langRes, irange=irange, sigma2 = 0.1, kappa = 1.5)
    
    names(spatialCovs[[isim]][[i]]) <- paste0("cov",i)
    # terra::crs(spatialCovs[[isim]][[i]]) <- "epsg:3416"
  }
  
  coords <- terra::crds(spatialCovs[[isim]][[1]])
  dist2 <- (coords[, "x"]^2 + coords[, "y"]^2) / sca
  
  spatialCovs[[isim]][[4]] <- terra::setValues(spatialCovs[[isim]][[1]][[1]], dist2)
  names(spatialCovs[[isim]][[4]]) <- covNames[4]
  names(spatialCovs[[isim]]) <- covNames
  
  while(inherits(simLang[[isim]],"error")){
    
    if(includeBarrier){
      
      # simulate coastline (mainland + islands) through the animal's range
      udSD <- sqrt(sca / (2 * abs(beta[ncov + 1])))   # d2c term: UD ~ N(0, udSD^2) per axis
      water_mask <- simLand(spatialCovs[[isim]]$cov1, udSD = udSD, coastDist = coastDist)
      
      barrier <- suppressMessages(prepBarrier(water_mask))
      water_mask <- ifel(water_mask>0,1,NA)
      
      spatialCovs[[isim]]$d2coast <- barrier
      
    } else {
      barrier <- NULL
      water_mask <- NULL
    }
    
    simLang[[isim]] <- tryCatch({
      out_data <- suppressMessages(simLangevin(
        model = model,
        nbAnimals = nbAnimals,
        obsPerAnimal = obsPerAnimal,
        timeStep = timeStep,
        measurementError = measurementError,
        par=par,
        barrier = barrier,
        spatialCovs = spatialCovs[[isim]],
        subSample = list(samplingRate = samplingRate, propMissing = propMissing)
      ))
      
      if(includeBarrier){  
        pts <- cbind(out_data$x, out_data$y)
        dist_vals <- terra::extract(barrier, pts)[, 1]
        land_idx <- which(dist_vals <= 0)
        
        if (length(land_idx) == 0) stop("No observed locations on land. Resimulating...")
      }
      
      out_data
    },error=function(e) e)
    if(inherits(simLang[[isim]],"error")){
      message("    Retrying Simulation ",isim,": ",simLang[[isim]]$message)
    }
  }
  
  subDatWalk[[isim]] <- filter(simLang[[isim]], !is.na(x))
  
  # Format for {walk}
  obsXY <- cbind(c(simLang[[isim]]$x,simLang[[isim]]$mu.x),c(simLang[[isim]]$y,simLang[[isim]]$mu.y))
  obsXY <- obsXY[stats::complete.cases(obsXY), , drop=FALSE]
  obsExt <- terra::ext(min(obsXY[,1]), max(obsXY[,1]), min(obsXY[,2]), max(obsXY[,2]))
  subDatWalk[[isim]]$dt <- stats::ave(subDatWalk[[isim]]$date, subDatWalk[[isim]]$id,
                                      FUN = function(z) c(0, diff(z)))
  cropCovs <- lapply(spatialCovs[[isim]],function(x) crop(x,obsExt+obsBuff))
  
  if(includeBarrier) {
    water_mask <- crop(water_mask,obsExt+obsBuff)
  }
  
  langFit[[isim]] <- tryCatch(
    suppressMessages(fitLangevin(subDatWalk[[isim]], model = model,
                                 spatialCovs = spatialCovs[[isim]], barrier = barrier,
                                 calcSE = FALSE, ncores = nthreads)),
    error = function(e) e
  )
  if(inherits(langFit[[isim]], "error") || langFit[[isim]]$convergence != 0){
    ff <- if(!inherits(langFit[[isim]], "error")){
      tryCatch(
        suppressMessages(fixFolds(langFit[[isim]], subDatWalk[[isim]], spatialCovs[[isim]], verbose = FALSE)),
        error = function(e) e
      )
    } else langFit[[isim]]
    if(!inherits(ff, "error") && ff$fit$convergence == 0){
      n_drop <- if(is.null(ff$dropped)) 0L else nrow(ff$dropped)
      message("    Simulation ", isim, ": fixFolds recovered convergence (dropped ", n_drop, " fix(es))")
      langFit[[isim]] <- ff$fit
    } else {
      tmp <- tryCatch(
        suppressMessages(fitLangevin(subDatWalk[[isim]], model = model, par = par,
                                     map = list(psi = factor(NA)), spatialCovs = spatialCovs[[isim]],
                                     barrier = barrier, calcSE = FALSE, ncores = nthreads)),
        error = function(e) e
      )
      if(inherits(tmp, "error")){
        message("    Retrying Simulation ", isim, ": LangFit error: ", tmp$message)
        next
      }
      if(tmp$convergence != 0){
        ff2 <- tryCatch(
          suppressMessages(fixFolds(tmp, subDatWalk[[isim]], spatialCovs[[isim]], verbose = FALSE)),
          error = function(e) e
        )
        if(!inherits(ff2, "error") && ff2$fit$convergence == 0){
          n_drop <- if(is.null(ff2$dropped)) 0L else nrow(ff2$dropped)
          message("    Simulation ", isim, ": fixFolds (true-par retry) recovered convergence (dropped ", n_drop, " fix(es))")
          langFit[[isim]] <- ff2$fit
        } else {
          fail_fit <- if(!inherits(ff2, "error")) ff2$fit else tmp
          message("    Retrying Simulation ", isim, ": LangFit did not converge (code ",
                  fail_fit$convergence, ": ", fail_fit$message, ")")
          next
        }
      } else {
        langFit[[isim]] <- tmp
      }
    }
  }
  langPar <- getPar(langFit[[isim]])
  parMatLang[isim,1:(ncov+1+includeBarrier)] <- getPar(langFit[[isim]])$beta
  parMatLang[isim,"sigma"] <- getPar(langFit[[isim]])$sigma
  if(model=="underdamped") parMatLang[isim,"gamma"] <- getPar(langFit[[isim]])$gamma
  
  if(includeBarrier) barrier <- crop(barrier,obsExt+obsBuff)
  
  trueUD <- getUD(cropCovs,beta=par$beta,barrier=barrier,lambda=attr(simLang[[isim]],"lambda"),plot=FALSE,maskRast=water_mask,log=TRUE)
  langUD <- suppressMessages(getUD(cropCovs,beta=getPar(langFit[[isim]])$beta,barrier=barrier,lambda=attr(simLang[[isim]],"lambda"),maskRast=water_mask,log=TRUE,plot=FALSE))
  
  langMetrics <- rasterMetrics(exp(langUD$log_UD),exp(trueUD))
  parMatLang[isim,"BA"] <- langMetrics["BA"] 
  parMatLang[isim,"SchoenerD"] <- langMetrics["SchoenerD"] 
  parMatLang[isim,"RMSE_log"] <- langMetrics["RMSE_log"] 
  
  # Aggregation step: coarsen the rasters for the walk model relative to langRes
  aggFactWalk <- walkRes / langRes
  if(aggFactWalk > 1) {
    cropCovsWalk <- lapply(cropCovs, function(x) terra::aggregate(x, fact = aggFactWalk, fun = mean, na.rm = TRUE))
  } else if (aggFactWalk < 1) {
    cropCovsWalk <- lapply(cropCovs, function(x) terra::disagg(x, fact = 1/aggFactWalk))
  } else {
    cropCovsWalk <- cropCovs
  }
  
  maskRast <- NULL
  if(includeBarrier){
    # Allowed cells for walk: water plus land within landBuff of the coast. The barrier is
    # soft, so true locations reach ~1.5 cells inland; masking all land then gives
    # observations with zero likelihood in every cell.
    maskRast <- crop(ifel(barrier > -landBuff, 1, NA), obsExt+obsBuff)
    # Coarsen the barrier mask preserving the barrier (use max)
    if(aggFactWalk > 1) {
      maskRast <- terra::aggregate(maskRast, fact = aggFactWalk, fun = max, na.rm = TRUE)
    } else if (aggFactWalk < 1) {
      maskRast <- terra::disagg(maskRast, fact = 1/aggFactWalk)
    }
  }
  spatialCovsWalk[[isim]] <- rast(cropCovsWalk)
  pt_data <- tryCatch(proc_Langevin(subDatWalk[[isim]], spatialCovsWalk[[isim]],neighborhood="buffer"),error=function(e) e)
  
  if(inherits(pt_data,"error")){
    message("    Retrying Simulation ",isim,": ",pt_data$message)
    next
  }
  
  walk_data <- tryCatch({
    withCallingHandlers(
      make_walk_data(pt_data, spatialCovsWalk[[isim]], rast_mask=maskRast),
      warning = function(w) {
        if (grepl("likelihood values of 0 in all ras cells", w$message)) {
          stop(w$message) 
        }
      }
    )
  }, error = function(e) e)
  
  # Standard retry logic to catch the new error and trigger the while loop to resimulate
  if (inherits(walk_data, "error")) {
    message("    Retrying Simulation ", isim, ": ", walk_data$message)
    next
  }
  
  # Covariates of the potential (beta order: cov1..cov3, d2c[, d2coast])
  potCovs <- c("cov1","cov2","cov3","d2c")
  if(includeBarrier) potCovs <- c(potCovs, "d2coast")
  
  # Long-run diffusion coefficient D of the simulated Langevin process (per axis, position units^2 / time):
  # overdamped D = sigma^2/2; underdamped D = sigma^2/gamma. Used only for starting values
  # (and for U of the bounded logistic form).
  D_true <- if(model == "underdamped") sigma^2/gamma else sigma^2/2
  h_walk <- walkRes
  
  if(walkForm == "mult"){
    # differences x_j - x_i on each edge
    for(v in potCovs) walk_data$q_m[[paste0("d_", v)]] <- walk_data$q_m[[v]] - walk_data$q_m[[paste0("from_", v)]]
    qmForm <- reformulate(paste0("d_", potCovs))
    model_parameters <- ctmc_control(
      q_r = ctmc_model(form = ~ 1, link="log"), 
      q_m = ctmc_model(form= qmForm, link="log"),
      norm=FALSE, delta="uniform", form="mult", clip=walkClip)
    startWalk <- list(beta_q_r=sigma/2)
  } else if(walkForm == "sde"){
    # directional gradient of each covariate along the edge, (x_j - x_i)/h
    # (q_m formula must have no intercept; q_r must be ~1)
    for(v in potCovs) walk_data$q_m[[paste0("g_", v)]] <- (walk_data$q_m[[v]] - walk_data$q_m[[paste0("from_", v)]])/walk_data$q_m$h
    qmForm <- reformulate(c(paste0("g_", potCovs), "-1"))
    model_parameters <- ctmc_control(
      q_r = ctmc_model(form = ~ 1, link="log"),        # exp(beta_q_r) = 2 D (= sigma^2 overdamped)
      q_m = ctmc_model(form= qmForm),                  # beta_q_m = D * beta
      delta="uniform", form="sde", sde_a=sdeA, clip=walkClip)
    startWalk <- list(beta_q_r=log(2*D_true))
  } else {
    # cell covariates (columns of walk_data$q_r); the edge design x_j - x_i is built by fit_ctmc
    qmForm <- reformulate(potCovs)
    lam0 <- 2*D_true/h_walk^2    # lambda giving diffusion D: each of the 4 rook rates is lambda/2 at b = 0
    if(logisticLink == "logit"){
      U <- logisticUmult*lam0
      q_r_mod <- ctmc_model(form = ~ 1, link="logit", U=U)
      startWalk <- list(beta_q_r=qlogis(lam0/U))
    } else {
      q_r_mod <- ctmc_model(form = ~ 1, link="log")
      startWalk <- list(beta_q_r=log(lam0))
    }
    model_parameters <- ctmc_control(
      q_r = q_r_mod,
      q_m = ctmc_model(form= qmForm),                  # link is set to logistic by form="logistic"
      delta="uniform", form="logistic", clip=walkClip)
  }
  
  walkFit[[isim]] <- tryCatch(suppressMessages(fit_ctmc(walk_data, model_parameters = model_parameters, nthreads = nthreads,
                                                        start=startWalk#,control=list(trace=1)
  )),error=function(e) e)
  # beta <- c(2*walkFit[[isim]]$results$q_m$est)
  
  if(!inherits(walkFit[[isim]],"error")){
    # Get UD
    ud <- tryCatch(get_lim_ud(walkFit[[isim]]),error=function(e) e)
    
    if(!inherits(ud,"error")){
      # Get parameter estimates
      beta_q_r <- walkFit[[isim]]$results$q_r$est
      beta_q_m <- walkFit[[isim]]$results$q_m$est
      # convert to the Langevin scale: UD ~ exp(x'beta); sigma_eq = sqrt(2 D_hat) is the
      # overdamped-equivalent sigma implied by the fitted diffusion rate
      if(walkForm == "mult"){
        beta_walk <- 2*beta_q_m
        sigma_eq <- h_walk*sqrt(2*exp(beta_q_r))
      } else if(walkForm == "sde"){
        beta_walk <- 2*beta_q_m/exp(beta_q_r)
        sigma_eq <- sqrt(exp(beta_q_r))
      } else {
        lam_hat <- if(logisticLink == "logit") U*plogis(beta_q_r) else exp(beta_q_r)
        beta_walk <- beta_q_m
        sigma_eq <- h_walk*sqrt(lam_hat)
      }
      # Calculate preference function from parameters
      #ud$pref <- beta_q_m[1]*walk_data$q_r$cov1 + beta_q_m[2]*walk_data$q_r$cov2 + beta_q_m[3]*walk_data$q_r$cov3 +  beta_q_m[4]*walk_data$q_r$d2c
      #if(includeBarrier) ud$pref <- ud$pref + beta_q_m[4]*walk_data$q_r$d2c
      # Get movement-rate (generator) matrix
      # Q <- get_Q(walkFit[[isim]])   # not used
      # Get expected residence time from diagonal of movement-rate matrix
      #ud$res <- -1/diag(Q)
      
      cells <- rast(spatialCovsWalk[[isim]]$d2c)
      cells[['UD']] <- 0
      cells[ud$cell] <- ud$ud
      exptrueUD <- exp(trueUD$log_UD)
      
      # convert coarse NAs to 0
      coarse_ud <- cells$UD
      coarse_ud[is.na(coarse_ud)] <- 0
      
      # expand the coarse bounding box to match the True UD before resampling
      coarse_ud <- terra::extend(coarse_ud, exptrueUD, fill = 0)
      
      # resample 
      est_ud_resampled <- terra::resample(coarse_ud, exptrueUD, method = "bilinear")
      
      if(includeBarrier) {
        est_ud_resampled <- terra::mask(est_ud_resampled, water_mask) 
      }
      
      # renormalize 
      est_ud_sum <- terra::global(est_ud_resampled, "sum", na.rm = TRUE)[[1]]
      est_ud_resampled <- est_ud_resampled / est_ud_sum
      
      # Calculate metrics safely
      walkMetrics <- tryCatch(rasterMetrics(est_ud_resampled, exptrueUD), error=function(e) e)
      
      if(!inherits(walkMetrics,"error")){
        
        if(is.na(walkMetrics["BA"])) {
          walkFit[[isim]] <- tryCatch(stop(),error=function(e) e)
          message("    Retrying Simulation ",isim,": Raster metrics evaluated to NA.")
          next
        }
        
        plot_ud <- est_ud_resampled
        plot_ud[plot_ud == 0] <- min(values(exptrueUD), na.rm = TRUE)
        
        shared_limits <- range(c(log(values(plot_ud)), values(trueUD$log_UD)), na.rm = TRUE)
        
        p1 <- ggplot2::ggplot() +
          ggplot2::geom_raster(data = as.data.frame(log(plot_ud), xy = TRUE), ggplot2::aes(x = x, y = y, fill = UD)) +
          ggplot2::scale_fill_viridis_c(
            name = "log(UD)", 
            option = "viridis", 
            na.value = "transparent",
            limits = shared_limits 
          ) + ggplot2::coord_equal() +
          labs(subtitle=paste0("walk UD (", walkForm, ")"), title=paste("Simulation",isim)) + 
          ggplot2::theme_minimal() +
          ggplot2::theme(
            axis.title.x = ggplot2::element_blank(),
            axis.text.x = ggplot2::element_blank(),
            axis.title.y = ggplot2::element_blank() 
          ) + geom_path(aes(x=x,y=y, group = id),data=subDatWalk[[isim]],col="orange")
        
        p2 <- ggplot2::ggplot() +
          ggplot2::geom_raster(data = as.data.frame(langUD$log_UD, xy = TRUE), ggplot2::aes(x = x, y = y, fill = log_UD)) +
          ggplot2::scale_fill_viridis_c(
            name = "log(UD)", 
            option = "viridis", 
            na.value = "transparent",
            limits = shared_limits 
          ) + ggplot2::coord_equal() +
          labs(subtitle="langevinSSM UD") + 
          ggplot2::theme_minimal() +
          ggplot2::theme(
            axis.title.x = ggplot2::element_blank(),
            axis.text.x = ggplot2::element_blank(),
            axis.title.y = ggplot2::element_blank() 
          ) + geom_path(aes(x=x,y=y, group = id),data=subDatWalk[[isim]],col="orange")
        
        
        # thinned true path: plotting all nbAnimals*obsPerAnimal points makes every stored plot very large
        pathTrue <- simLang[[isim]][unique(round(seq(1, nrow(simLang[[isim]]), length.out = min(plotPathMax, nrow(simLang[[isim]]))))), ]
        
        p3 <- ggplot2::ggplot() +
          ggplot2::geom_raster(data = as.data.frame(trueUD$log_UD, xy = TRUE), ggplot2::aes(x = x, y = y, fill = log_UD)) +
          ggplot2::scale_fill_viridis_c(
            name = "log(UD)", 
            option = "viridis", 
            na.value = "transparent",
            limits = shared_limits 
          ) + ggplot2::coord_equal() +
          labs(subtitle="True UD") + 
          ggplot2::theme_minimal() +
          ggplot2::theme(
            axis.title.x = ggplot2::element_blank(),
            axis.title.y = ggplot2::element_blank() 
          ) + geom_path(aes(x=mu.x,y=mu.y, group=id),data=pathTrue,col="orange")
        
        
        # printed by the main script (a subprocess has no plot window)
        repPlot <- if(showPlots) p1 + p2 + p3 + patchwork::plot_layout(ncol = 3, nrow = 1, guides = "collect") else NULL
        
        parMat[isim,1:(ncov+1+includeBarrier)] <- beta_walk
        parMat[isim,"sigma_eq"] <- sigma_eq
        parMatRaw[isim,] <- c(beta_q_r, beta_q_m)
        parMat[isim,"BA"] <- walkMetrics["BA"] 
        parMat[isim,"SchoenerD"] <- walkMetrics["SchoenerD"] 
        parMat[isim,"RMSE_log"] <- walkMetrics["RMSE_log"] 
        
        cat("current:\n")
        print(parMat[isim,])
        cat("\n overall:\n")
        print(apply(parMat,2,mean,na.rm=TRUE))
        
        cat("current:\n")
        print(parMatLang[isim,])
        cat("\n overall:\n")
        print(apply(parMatLang,2,mean,na.rm=TRUE))
        
      } else {
        walkFit[[isim]] <- tryCatch(stop(),error=function(e) e)
        message("    Retrying Simulation ",isim,": ",walkMetrics$message)
        next
      }
    } else {
      walkFit[[isim]] <- tryCatch(stop(),error=function(e) e)
      message("    Retrying Simulation ",isim,": ",ud$message)
      next
    }
  } else {
    message("    Retrying Simulation ",isim,": ",walkFit[[isim]]$message)
  }
}
