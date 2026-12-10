#' @title Predict Movement Path From Fitted CTMC Model
#' @param fit A fitted model object produced by \code{\link[walk]{fit_ctmc}}
#' @param walk_data A design data list produced by the function \code{\link{make_walk_data}}.
#' @param aux_timestamp Additional POSIX times for which location prediction is desired.
#' For data with several segments (individuals or `max_gap` bursts) each segment gets the
#' `aux_timestamp` times that fall within its time span.
#' @param trunc_tol Level for truncating small location prediction probabilities. 
#' @param nthreads Number of OpenMP threads; independent segments are smoothed in parallel.
#' Defaults to the value used in \code{fit_ctmc}.
#' @param drop Probability mass that may be dropped per time step in the forward (filtering)
#' pass, as in \code{fit_ctmc}. A step is recomputed exactly whenever the dropped mass could
#' noticeably change its observation's predictive probability. The default \code{drop = 0}
#' is exact.
#' @param sparse Logical. If \code{TRUE} (default) \code{local_state_prob} is returned as a sparse
#' \code{dgCMatrix} (only the probabilities \code{>= trunc_tol} are stored). If \code{FALSE} a
#' dense matrix is returned, as in earlier versions (needs \code{8 * nrow * ns} bytes).
#' @param debug Developer debugging. 
#' @param ... Ignored.
#' @details Each independent segment (`walk_data$times$seg`) is smoothed separately with the
#' shared fitted rate matrix, and the results are stacked in the rows of `local_state_prob`.
#' 
#' The forward-backward recursions only visit the cells that carry probability (forward pass) or
#' likelihood (backward pass) at each step, and their neighbors, so the cost depends on the part
#' of the raster the animal can reach rather than on the size of the raster. Rows of a segment
#' with an impossible observation (zero predictive probability) are returned as zeros, with a
#' warning.
#' @return An object of class \code{"ctmc_pred"} (a list) with elements:
#' \describe{
#'   \item{local_state_prob}{Matrix of posterior state probabilities (rows = \code{times$row},
#'   columns = admissible cells in \code{cells$cellx} order).}
#'   \item{times}{Data frame of observation and auxiliary prediction timestamps, segment/ID
#'   indices, and row mapping.}
#'   \item{cells}{Data frame mapping column index (\code{cellx}) to raster cell index
#'   (\code{cell}) and cell center coordinates (\code{x}, \code{y}).}
#' }
#' @seealso \code{\link{plot.ctmc_pred}} for plotting predicted movement paths.
#' @references Hewitt, J., Gelfand, A. E., & Schick, R. S. (2023). Time-discretization approximation enriches continuous-time discrete-space models for animal movement. The Annals of Applied Statistics, 17:740-760.
#' @author Devin S. Johnson
#' @import optimx dplyr numDeriv
#' @importFrom stats ppois qlogis
#' @export
predict_ctmc <- function(fit, walk_data, aux_timestamp=NULL, trunc_tol=1.0e-8,
                         nthreads=NULL, drop=0, sparse=TRUE, debug=0, ...){
  if(debug==1) browser()
  data_list <- fit$data_list
  ns <- data_list$ns
  if(is.null(nthreads)) nthreads <- if(is.null(data_list$nthreads)) 1L else data_list$nthreads
  times_all <- walk_data$times
  time_unit <- attr(times_all, "time_unit")
  if(is.null(times_all$seg)) times_all$seg <- 1L
  if(is.null(times_all$id)) times_all$id <- "1"
  times_all$row_obs <- seq_len(nrow(times_all))
  segs <- unique(times_all$seg)
  
  from_to <- t(cbind(data_list$from, data_list$to))
  par_map <- data_list$par_map
  par <- fit$par
  beta_q_r <- par[par_map$beta_q_r]
  beta_q_m <- par[par_map$beta_q_m]
  logit_p <- par[par_map$logit_p]
  
  Xb_q_r <- data_list$X_q_r %*% beta_q_r
  Xb_q_m <- data_list$X_q_m %*% beta_q_m
  
  if(!is.null(par_map$logit_p)){
    p <- plogis(logit_p)
  } else{
    p <- 0
  }
  
  if(is.character(data_list$delta) && data_list$delta=="stationary"){
      delta <- get_lim_ud(fit)$ud
      delta <- delta/sum(delta)
  } else{
    delta <- data_list$delta
  }
  
  # time differences in the units of the fit
  get_dt <- function(ts){
    if(length(ts) < 2) return(rep(0, length(ts)))
    if(inherits(ts, "POSIXt") && !is.null(time_unit)){
      dt <- diff(ts)
      units(dt) <- time_unit
      c(0, as.numeric(dt))
    } else c(0, diff(as.numeric(ts)))
  }
  
  if(debug==2) browser()
  # prediction time table of every segment (observations + aux_timestamp)
  res_T <- vector("list", length(segs))
  for(k in seq_along(segs)){
    tk <- times_all[times_all$seg == segs[k], , drop=FALSE]
    tk$type <- "o"
    if(!is.null(aux_timestamp)){
      ak <- aux_timestamp
      if(length(segs) > 1) ak <- ak[ak >= min(tk$timestamp) & ak <= max(tk$timestamp)]
      if(length(ak)){
        aux_ts <- data.frame(timestamp=ak, type="p")
        tk <- merge(tk, aux_ts, by=c("timestamp","type"), all=TRUE)
        tk$seg <- segs[k]; tk$id <- tk$id[!is.na(tk$id)][1]
      }
    }
    tk <- tk[order(tk$timestamp, tk$type),]
    tk <- tk[!duplicated(tk[,c("timestamp","type")]),]
    tk$dt <- get_dt(tk$timestamp)
    res_T[[k]] <- tk
  }
  n_k <- vapply(res_T, nrow, 1L)
  seg_start <- c(0L, cumsum(n_k)[-length(n_k)])
  times <- do.call(rbind, res_T)
  rm(res_T)
  rownames(times) <- NULL
  Ntot <- nrow(times)
  
  # observation likelihoods as an ns x Ntot sparse matrix (empty column = prediction time),
  # taken directly from the columns of t(L) (no dense row assignment / transpose)
  Lt <- data_list$Lt
  if(is.null(Lt)) Lt <- as(Matrix::t(data_list$L), "dgCMatrix")
  obs_time <- which(times$type == "o")
  Lsub <- as(Lt[, times$row_obs[obs_time], drop=FALSE], "CsparseMatrix")
  cnt <- diff(Lsub@p)
  Lpred <- Matrix::sparseMatrix(i = Lsub@i + 1L, j = rep.int(obs_time, cnt), x = Lsub@x,
                                dims = c(ns, Ntot))
  Lpred <- as(Lpred, "dgCMatrix")
  rm(Lsub)
  
  out <- ctmc_predict_joint_arma(
    L = Lpred,
    dt = times$dt,
    seg_start = as.integer(seg_start),
    ns = ns, 
    from_to = from_to, 
    Xb_q_r = Xb_q_r, Xb_q_m = Xb_q_m, p = p, 
    delta = matrix(delta, nrow=1),
    hij = data_list$hij,
    eq_prec = data_list$eq_prec, 
    trunc_tol = trunc_tol,
    link_r = link_r_code(data_list),
    a_r = data_list$a_r,
    l_r = data_list$l_r,
    u_r = data_list$u_r,
    link_m = link_m_code(data_list),
    a_m = data_list$a_m,
    form = form_code(data_list),
    k = data_list$k,
    norm = data_list$norm,
    clip = data_list$clip,
    nthreads = as.integer(nthreads),
    drop = drop,
    sde_a = sde_a_of(data_list),
    max_unif = unif_cap(data_list)
  )
  rm(Lpred)
  if(length(out$zero_obs)){
    bad <- unique(times$seg[out$zero_obs])
    warning("Observation(s) with zero predictive probability at row(s) ",
            paste(head(out$zero_obs, 10), collapse=", "),
            "; local_state_prob is 0 for segment(s) ", paste(bad, collapse=", "), ".")
  }
  lsp <- Matrix::sparseMatrix(i = out$i + 1L, j = out$j + 1L, x = out$x,
                              dims = c(Ntot, ns), repr = "C")
  rm(out)
  if(!sparse) lsp <- as.matrix(lsp)
  
  times$row_obs <- NULL
  times$row <- seq_len(Ntot)
  attr(times, "time_unit") <- time_unit
  
  cell_cols <- intersect(c("cell", "cellx", "x", "y"), names(walk_data$q_r))
  cells <- as.data.frame(walk_data$q_r[, cell_cols, drop = FALSE])
  if("cellx" %in% names(cells)){
    cells <- cells[order(cells$cellx), , drop = FALSE]
    rownames(cells) <- NULL
  }
  
  if(debug==3) browser()
  
  out <- list(local_state_prob = lsp, times = times, cells = cells)
  class(out) <- c("ctmc_pred", "list")
  return(out)
  
}
