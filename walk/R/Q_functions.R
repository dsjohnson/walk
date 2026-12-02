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
#' @param method Method used for eigen decomposition. One of \code{"lu"} or \code{"arpack"}. For
#' `form = "logistic"` (with symmetric neighbourhoods) the default is the exact closed form
#' (\code{"closed"}, see \code{\link{lim_ud_logistic}}); \code{"lu"} or \code{"arpack"} can still be requested.
#' @param ... Extra arguments to pass to \code{\link[rARPACK]{eigs}}
#' @return An object of class \code{"ctmc_ud"} (a \code{data.frame}) containing cell
#' identifiers (\code{cell}, \code{cellx}), coordinates (\code{x}, \code{y} when available),
#' the limiting utilization distribution (\code{ud}), and optional HPD columns.
#' @seealso \code{\link{plot.ctmc_ud}}, \code{\link{print.ctmc_ud}}
#' @author Devin S. Johnson
#' @export
#' @importFrom Matrix t lu expand Matrix
#' @importFrom stats median
#' @importFrom rARPACK eigs
get_lim_ud <- function(fit=NULL, hpd=NULL, clip=TRUE, method=NULL,...){
  
  if(is.null(method)) method <- if(ud_closed_ok(fit$data_list)) "closed" else "lu"
  if(method=="closed"){
    if(!ud_closed_ok(fit$data_list)) stop("method = 'closed' needs form = 'logistic' with symmetric neighbourhoods.")
    ud <- lim_ud_logistic(fit$par, fit$data_list, clip = clip)$ud
    return(lim_ud_finish(ud, fit, hpd))
  }
  clip <- as.numeric(clip*fit$data_list$clip)
  Q <- get_Q(fit)
  if(!check_irreducibility(Q)$irreducible){
    stop("The CTMC defined by the model appears to be reducible, there is no limiting distribution! ",
         "Check that the masked habitat is not divided into seperate regions.")
  }
  tQ <- t(Q)
  
  if(method=="lu"){
    # browser()
    n <- nrow(tQ)
    LU.decomp=Matrix::lu(tQ)
    LU=Matrix::expand(LU.decomp)
    P=LU$P
    Q=LU$Q
    L=LU$L
    U=LU$U
    ## so t(G)=P'LUQ
    ## max(abs(t(G)-t(P)%*%L%*%U%*%Q)/max(G))
    
    ## unit vector
    e.n=Matrix(0,n,1,sparse=T)
    e.n[n,1]=1
    
    ## solve (UQ)pi=e.n
    U[n,n]=1
    Qpi=Matrix::solve(U,e.n)
    ud=t(Q)%*%Qpi |> as.vector()
    ud <-Re(ud) * sign(median(Re(ud)))
    # ud <- pmax(0,ud)
  } else if(method=="arpack"){
    ud <- rARPACK::eigs(tQ, 3, "LM", sigma=0, ...)$vectors 
    ud <-Re(ud) * sign(median(Re(ud)))
    # ud <- pmax(0,ud)
  } else {
    stop("Unknown method for calculation! Should be either 'lu' or 'arpack'")
  }
  ud <- ud/sum(ud)
  ud <- pmax(0,ud)
  ud <- ud/sum(ud)
  lim_ud_finish(ud, fit, hpd)
}

# attach the cell map and the HPD columns (shared by all methods of get_lim_ud())
#' @noRd
lim_ud_finish <- function(ud, fit, hpd){
  ud <- cbind(fit$data_list$cell_map, ud)
  if(!is.null(hpd)){
    hpd <- round(hpd*100,0)
    ud <- ud[order(ud$ud, decreasing=TRUE),]
    val <- cumsum(ud$ud)
    hpd_df <- NULL
    for(i in 1:length(hpd)){
      hpd_df <- cbind(hpd_df, ud$ud)
      hpd_df[val>hpd[i]/100,i] <- NA
    }
    colnames(hpd_df) <- paste0("hpd_",hpd)
    ud <- cbind(ud, hpd_df)
    ud <- ud[order(ud$cellx),]
  }
  rownames(ud) <- NULL
  class(ud) <- c("ctmc_ud", "data.frame")
  return(ud)
}