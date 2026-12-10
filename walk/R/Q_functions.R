#' @title Check for irreducibility of a CTMC rate matrix
#' @param Q A sparse adjacency matrix
#' @importFrom igraph graph_from_adjacency_matrix components
#' @export
check_irreducibility <- function(Q){
  g <- graph_from_adjacency_matrix(Q, mode = "directed", weighted = TRUE, diag = FALSE)
  scc <- components(g, mode = "strong")
  groups <- data.frame(cellx=1:nrow(Q), group=scc$membership)
  return(list(groups=groups, irreducible=(scc$no==1)))
}


#' @title Get movement transition matrix from fitted moveMMP object
#' @param fit A fitted model object from \code{\link[walk]{fit_ctmc}}.
#' @param clip Logical. If truncation was used for the rate matrix during model fitting, should it be used here?
#' @param sparse Logical. Should the matrix be returned in a sparse format from the \code{Matrix}
#' package. Defaults to \code{sparse = TRUE}.
#' @author Devin S. Johnson
#' @export
get_Q <- function(fit, clip=TRUE, sparse=TRUE){
  par <- fit$par
  dl <- fit$data_list
  par_map <- dl$par_map
  beta_q_r <- par[par_map$beta_q_r]
  beta_q_m <- par[par_map$beta_q_m]
  Xb_q_r <- dl$X_q_r %*% beta_q_r
  Xb_q_m <- dl$X_q_m %*% beta_q_m
  from_to <- t(cbind(dl$from, dl$to))
  clip <- as.numeric(clip*dl$clip)
  if(dl$form %in% c("mult", "logistic")){
    Q <- load_Q(from_to, Xb_q_r, Xb_q_m, dl$ns, 
                     link_r = link_r_code(dl), 
                     a_r = dl$a_r, l_r=dl$l_r, u_r=dl$u_r,
                     link_m = link_m_code(dl), 
                     a_m=dl$a_m, dl$norm, clip)
  } 
    # else if(dl$form=="add"){
  #   Q <- load_Q_add(from_to, Xb_q_r, Xb_q_m, dl$ns,  
  #                   link_r = which(dl$link_r==c("soft_plus", "log")), 
  #                   link_m = which(dl$link_m==c("soft_plus", "log")), 
  #                   a_r = dl$a_r, a_m=dl$a_m, dl$clip) 
  # } 
    else{
    Q <- load_Q_sde(from_to, Xb_q_r, Xb_q_m, dl$hij, dl$ns, dl$k, clip, sde_a_of(dl))
  }
  if(!sparse) Q <- as.matrix(Q)
  return(Q)
}

#' @title Get the limiting utilization distribution of the CTMC movement process
#' @param fit A fitted model object from \code{\link[walk]{fit_ctmc}}.
#' @param hpd A vector of probabilities. Will return columns with highest probability area for each specified probability. E.g., 
#' \code{hpd=c(0.5, 0.95)} will return 2 extra columns with 50 and 95% HPD densities. 
#' @param clip If truncation was used for the rate matrix during model fitting, should it be used here?
#' @param method Either \code{"lu"} (sparse direct solve, the default for general models) or
#' \code{"closed"} (exact closed form for `form = "logistic"` with symmetric neighborhoods, the default
#' there; see \code{\link{lim_ud_logistic}}). \code{"lu"} solves \eqn{\pi Q = 0} by deflation: it removes
#' the state \eqn{k} with the largest exit rate, solves the remaining (nonsingular for an irreducible
#' \eqn{Q}) sparse system \eqn{Q^T_{-k,-k}\pi_{-k} = -Q^T_{-k,k}} with \eqn{\pi_k = 1}, and normalises.
#' @return An object of class \code{"ctmc_ud"} (a \code{data.frame}) containing cell
#' identifiers (\code{cell}, \code{cellx}), coordinates (\code{x}, \code{y} when available),
#' the limiting utilization distribution (\code{ud}), and optional HPD columns.
#' @seealso \code{\link{plot.ctmc_ud}}, \code{\link{print.ctmc_ud}}
#' @author Devin S. Johnson
#' @export
get_lim_ud <- function(fit=NULL, hpd=NULL, clip=TRUE, method=NULL,...){
  
  if(is.null(method)) method <- if(ud_closed_ok(fit$data_list)) "closed" else "lu"
  if(method=="closed"){
    if(!ud_closed_ok(fit$data_list)) stop("method = 'closed' needs form = 'logistic' with symmetric neighborhoods.")
    ud <- lim_ud_logistic(fit$par, fit$data_list, clip = clip)$ud
    return(lim_ud_finish(ud, fit, hpd))
  }
  if(method!="lu") stop("'method' must be 'lu' or 'closed'.")
  Q <- get_Q(fit, clip = clip)
  if(!check_irreducibility(Q)$irreducible){
    stop("The CTMC defined by the model appears to be reducible, there is no limiting distribution! ",
         "Check that the masked habitat is not divided into seperate regions.")
  }
  # Deflation: pi Q = 0  <=>  t(Q) pi = 0. Fix pi_k = 1 for the state with the largest exit rate and
  # solve the remaining equations; the (n-1)x(n-1) principal submatrix of an irreducible generator
  # is nonsingular (the old U[n,n] = 1 LU trick failed with 'near-singular A' on some grids).
  tQ <- methods::as(Matrix::t(Q), "CsparseMatrix")
  k <- which.max(abs(Matrix::diag(tQ)))
  ud <- numeric(nrow(tQ))
  ud[-k] <- as.numeric(Matrix::solve(tQ[-k, -k, drop = FALSE], -as.numeric(tQ[-k, k])))
  ud[k] <- 1
  ud <- ud/sum(ud)
  ud <- pmax(0,ud)
  ud <- ud/sum(ud)
  lim_ud_finish(ud, fit, hpd)
}

# attach the cell map and the HPD columns (shared by all methods of get_lim_ud())
#' @noRd
lim_ud_finish <- function(ud, fit, hpd){
  ud <- cbind(fit$data_list$cell_map, ud = ud)
  if(!is.null(hpd)){
    hpd <- round(hpd*100,0)
    ud <- ud[order(ud$ud, decreasing=TRUE),]
    val <- cumsum(ud$ud)
    hpd_df <- NULL
    for(i in seq_along(hpd)){
      col_i <- ud$ud
      col_i[val>hpd[i]/100] <- NA
      hpd_df <- cbind(hpd_df, col_i)
    }
    colnames(hpd_df) <- paste0("hpd_",hpd)
    ud <- cbind(ud, hpd_df)
    ud <- ud[order(ud$cellx),]
  }
  rownames(ud) <- NULL
  class(ud) <- c("ctmc_ud", "data.frame")
  return(ud)
}
