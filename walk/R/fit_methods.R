#' @title Summary and Extractor Methods for Fitted CTMC Models
#' @description Standard model summary and extractor methods for objects of class
#' \code{"ctmc_fit"} returned by \code{\link{fit_ctmc}}.
#' @name ctmc_fit_methods
#' @param object An object of class \code{"ctmc_fit"} returned by \code{\link{fit_ctmc}}.
#' @param x An object of class \code{"summary.ctmc_fit"} returned by \code{summary.ctmc_fit}.
#' @param level Confidence level for Wald confidence intervals. Defaults to \code{0.95}.
#' @param parm A specification of which parameters are to be given confidence intervals,
#' either a numeric vector of indices or a character vector of names (matching
#' \code{names(coef(object))}). If missing, all parameters are considered.
#' @param k Numeric penalty per parameter for \code{AIC}. Defaults to \code{2}.
#' @param digits Minimum number of significant digits to print.
#' @param signif.stars Logical. Should significance stars be printed in
#' \code{print.summary.ctmc_fit}? Defaults to \code{getOption("show.signif.stars")}.
#' @param ... Additional objects (for \code{AIC}) or unused arguments.
#' @seealso \code{\link{fit_ctmc}}, \code{\link{plot.ctmc_fit}}, \code{\link{print.ctmc_fit}}
#' @importFrom stats AIC coef confint logLik nobs vcov
NULL

#' @rdname ctmc_fit_methods
#' @export
#' @method coef ctmc_fit
coef.ctmc_fit <- function(object, ...) {
  par <- as.numeric(object$par)
  names(par) <- ctmc_par_names(object)
  par
}

#' @rdname ctmc_fit_methods
#' @export
#' @method vcov ctmc_fit
vcov.ctmc_fit <- function(object, ...) {
  V <- object$vcov
  if (is.null(V)) return(NULL)
  V <- as.matrix(V)
  nms <- ctmc_par_names(object)
  if (length(nms) == nrow(V) && length(nms) == ncol(V)) {
    dimnames(V) <- list(nms, nms)
  }
  V
}

#' @rdname ctmc_fit_methods
#' @export
#' @method nobs ctmc_fit
nobs.ctmc_fit <- function(object, ...) {
  if (!is.null(object$data_list$N)) {
    return(as.integer(object$data_list$N))
  }
  if (!is.null(object$seg_info)) {
    return(as.integer(sum(object$seg_info$n)))
  }
  NA_integer_
}

#' @rdname ctmc_fit_methods
#' @export
#' @method logLik ctmc_fit
logLik.ctmc_fit <- function(object, ...) {
  if (length(object$log_lik) == 1L && is.finite(object$log_lik)) {
    val <- as.numeric(object$log_lik)
  } else if (!is.null(object$opt$objective) && is.finite(object$opt$objective)) {
    val <- -0.5 * as.numeric(object$opt$objective)
  } else {
    val <- NA_real_
  }
  attr(val, "df") <- length(object$par)
  attr(val, "nobs") <- stats::nobs(object)
  class(val) <- "logLik"
  val
}

#' @rdname ctmc_fit_methods
#' @export
#' @method AIC ctmc_fit
AIC.ctmc_fit <- function(object, ..., k = 2) {
  if (missing(...)) {
    ll <- stats::logLik(object)
    return(-2 * as.numeric(ll) + k * attr(ll, "df"))
  }
  objs <- list(object, ...)
  lls <- lapply(objs, stats::logLik)
  df <- vapply(lls, function(el) as.numeric(attr(el, "df")), numeric(1L))
  ll_val <- vapply(lls, as.numeric, numeric(1L))
  nobs_vec <- vapply(lls, function(el) {
    no <- attr(el, "nobs")
    if (is.null(no)) NA_integer_ else as.integer(no)
  }, integer(1L))
  nos <- stats::na.omit(nobs_vec)
  if (length(nos) > 1L && any(nos != nos[1L])) {
    warning("models are not all fitted to the same number of observations", call. = FALSE)
  }
  val <- data.frame(df = df, AIC = -2 * ll_val + k * df)
  cl <- match.call()
  cl$k <- NULL
  rownames(val) <- make.unique(as.character(cl[-1L]))
  val
}

#' @rdname ctmc_fit_methods
#' @export
#' @method confint ctmc_fit
confint.ctmc_fit <- function(object, parm, level = 0.95, ...) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) {
    stop("'level' must be a single number strictly between 0 and 1.", call. = FALSE)
  }
  cf <- stats::coef(object)
  V <- stats::vcov(object)
  if (is.null(V)) {
    stop("Variance-covariance matrix is not available (re-fit with hessian = TRUE).", call. = FALSE)
  }
  pnames <- names(cf)
  if (missing(parm)) {
    parm <- pnames
  } else if (is.numeric(parm)) {
    parm <- pnames[parm]
  }
  a <- (1 - level) / 2
  pct <- paste(format(100 * c(a, 1 - a), trim = TRUE, scientific = FALSE, digits = 3L), "%")
  z <- stats::qnorm(1 - a)
  se <- sqrt(diag(V))[parm]
  ci <- array(NA_real_, dim = c(length(parm), 2L), dimnames = list(parm, pct))
  ci[, 1L] <- cf[parm] - z * se
  ci[, 2L] <- cf[parm] + z * se
  ci
}

#' @rdname ctmc_fit_methods
#' @export
#' @method summary ctmc_fit
summary.ctmc_fit <- function(object, level = 0.95, ...) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level <= 0 || level >= 1) {
    stop("'level' must be a single number strictly between 0 and 1.", call. = FALSE)
  }

  dl <- object$data_list
  mp <- object$model_parameters
  ll <- stats::logLik(object)
  n_obs <- stats::nobs(object)
  n_par <- length(object$par)
  fitted_flag <- length(object$log_lik) == 1L && is.finite(object$log_lik)

  a <- (1 - level) / 2
  z_crit <- stats::qnorm(1 - a)
  pct <- paste(format(100 * c(a, 1 - a), trim = TRUE, scientific = FALSE, digits = 3L), "%")

  format_coef_tab <- function(df) {
    if (is.null(df) || nrow(df) == 0L) return(NULL)
    rn <- make.unique(as.character(df$parameter))
    if ("stdErr" %in% names(df)) {
      mat <- cbind(
        Estimate = df$est,
        `Std. Error` = df$stdErr,
        df$est - z_crit * df$stdErr,
        df$est + z_crit * df$stdErr,
        `z value` = df$z,
        `Pr(>|z|)` = df$p_value
      )
      colnames(mat)[3L:4L] <- pct
    } else {
      mat <- cbind(Estimate = df$est)
    }
    rownames(mat) <- rn
    mat
  }

  coefs <- list(
    q_r = format_coef_tab(object$results$q_r),
    q_m = format_coef_tab(object$results$q_m),
    p = format_coef_tab(object$results$p)
  )

  outlier_prob <- NULL
  if (!is.null(object$results$p) && nrow(object$results$p) == 1L) {
    lp <- object$results$p$est[1L]
    if ("stdErr" %in% names(object$results$p)) {
      se_lp <- object$results$p$stdErr[1L]
      outlier_prob <- c(
        est = stats::plogis(lp),
        lower = stats::plogis(lp - z_crit * se_lp),
        upper = stats::plogis(lp + z_crit * se_lp)
      )
      names(outlier_prob)[2L:3L] <- pct
    } else {
      outlier_prob <- c(est = stats::plogis(lp))
    }
  }

  n_id <- if (!is.null(object$seg_info)) length(unique(object$seg_info$id)) else 1L
  n_seg <- if (!is.null(object$seg_info)) nrow(object$seg_info) else 1L

  out <- list(
    form = if (!is.null(dl$form)) dl$form else mp$form,
    q_r_spec = if (!is.null(mp$q_r)) format_ctmc_mod(mp$q_r, link_override = dl$link_r) else NULL,
    q_m_spec = if (!is.null(mp$q_m)) format_ctmc_mod(mp$q_m, link_override = dl$link_m) else NULL,
    delta = if (is.character(mp$delta)) mp$delta else "custom numeric",
    norm = isTRUE(dl$norm),
    clip = if (is.null(dl$clip)) 0 else dl$clip,
    sde_a = dl$sde_a,
    n_obs = n_obs,
    n_id = n_id,
    n_seg = n_seg,
    seg_info = object$seg_info,
    n_cells = dl$ns,
    n_edges = length(dl$from),
    n_par = n_par,
    fitted = fitted_flag,
    log_lik = as.numeric(ll),
    aic = stats::AIC(object),
    bic = if (!is.na(n_obs) && n_obs > 0L) -2 * as.numeric(ll) + log(n_obs) * n_par else NA_real_,
    convergence = object$opt$convergence,
    opt_message = object$opt$message,
    has_vcov = !is.null(object$vcov),
    level = level,
    coefficients = coefs,
    outlier_prob = outlier_prob
  )
  class(out) <- c("summary.ctmc_fit", "list")
  out
}

#' @rdname ctmc_fit_methods
#' @export
#' @method print summary.ctmc_fit
print.summary.ctmc_fit <- function(
  x,
  digits = max(3L, getOption("digits") - 3L),
  signif.stars = getOption("show.signif.stars"),
  ...
) {
  cat("Summary of CTMC movement model fit (form = \"", x$form, "\")\n", sep = "")
  cat(
    "  Observations : ", x$n_obs, " (", x$n_id, " ",
    if (x$n_id == 1L) "individual" else "individuals", ", ",
    x$n_seg, " ", if (x$n_seg == 1L) "segment" else "segments", ")\n",
    sep = ""
  )
  if (!is.null(x$seg_info) && nrow(x$seg_info) > 1L) {
    seg_n <- x$seg_info$n
    cat(
      "  Segment size : min = ", min(seg_n),
      ", median = ", stats::median(seg_n),
      ", max = ", max(seg_n), "\n",
      sep = ""
    )
  }
  cat("  Habitat      : ", x$n_cells, " cells, ", x$n_edges, " directed edges\n", sep = "")
  if (!is.null(x$q_r_spec)) cat("  Residency    : ", x$q_r_spec, "\n", sep = "")
  if (!is.null(x$q_m_spec)) cat("  Movement     : ", x$q_m_spec, "\n", sep = "")
  cat(
    "  Options      : delta = ", x$delta,
    ", norm = ", x$norm,
    ", clip = ", x$clip,
    sep = ""
  )
  if (identical(x$form, "sde") && !is.null(x$sde_a)) {
    cat(", sde_a = ", x$sde_a, sep = "")
  }
  cat("\n")

  status_str <- if (!isTRUE(x$fitted)) {
    "not optimized (fit = FALSE)"
  } else if (identical(as.integer(x$convergence), 0L)) {
    "0 (converged)"
  } else {
    paste0(x$convergence, if (!is.null(x$opt_message)) paste0(" (", x$opt_message, ")") else "")
  }
  cat("  Convergence  : ", status_str, "\n", sep = "")

  if (is.finite(x$log_lik)) {
    cat(
      "  Fit criteria : logLik = ", formatC(x$log_lik, digits = digits, format = "f"),
      " (df = ", x$n_par, ")",
      ", AIC = ", formatC(x$aic, digits = digits, format = "f"),
      if (is.finite(x$bic)) paste0(", BIC = ", formatC(x$bic, digits = digits, format = "f")) else "",
      "\n",
      sep = ""
    )
  }

  print_summary_coef_block(
    "Residency parameters (q_r):",
    x$coefficients$q_r,
    has_vcov = x$has_vcov,
    digits = digits,
    signif.stars = signif.stars
  )
  print_summary_coef_block(
    "Movement parameters (q_m):",
    x$coefficients$q_m,
    has_vcov = x$has_vcov,
    digits = digits,
    signif.stars = signif.stars
  )
  print_summary_coef_block(
    "Outlier parameter (p):",
    x$coefficients$p,
    has_vcov = x$has_vcov,
    digits = digits,
    signif.stars = signif.stars
  )

  if (!is.null(x$outlier_prob)) {
    op <- x$outlier_prob
    if (length(op) == 3L) {
      cat(
        "\nBack-transformed outlier probability p = ",
        format(op[1L], digits = digits),
        " (", round(100 * x$level, 1), "% CI: [",
        format(op[2L], digits = digits), ", ",
        format(op[3L], digits = digits), "])\n",
        sep = ""
      )
    } else {
      cat("\nBack-transformed outlier probability p = ", format(op[1L], digits = digits), "\n", sep = "")
    }
  }

  if (!isTRUE(x$has_vcov)) {
    cat("\n(Standard errors and confidence intervals not computed; fit with hessian = TRUE.)\n")
  }

  invisible(x)
}

#' @noRd
ctmc_par_names <- function(object) {
  dl <- object$data_list
  pm <- dl$par_map
  nms <- character(length(object$par))
  if (length(pm$beta_q_r) > 0L) {
    cn <- colnames(dl$X_q_r)
    if (is.null(cn)) cn <- paste0("b", seq_along(pm$beta_q_r))
    nms[pm$beta_q_r] <- paste0("q_r:", cn)
  }
  if (length(pm$beta_q_m) > 0L) {
    cn <- colnames(dl$X_q_m)
    if (is.null(cn)) cn <- paste0("b", seq_along(pm$beta_q_m))
    nms[pm$beta_q_m] <- paste0("q_m:", cn)
  }
  if (length(pm$logit_p) > 0L) {
    nms[pm$logit_p] <- "logit_p"
  }
  nms
}

#' @noRd
print_summary_coef_block <- function(title, mat, has_vcov, digits, signif.stars) {
  if (is.null(mat) || nrow(mat) == 0L) return(invisible(NULL))
  cat("\n", title, "\n", sep = "")
  if (isTRUE(has_vcov) && ncol(mat) == 6L) {
    stats::printCoefmat(
      mat,
      digits = digits,
      signif.stars = isTRUE(signif.stars),
      P.values = TRUE,
      has.Pvalue = TRUE,
      cs.ind = 1L:4L,
      tst.ind = 5L
    )
  } else {
    print(mat, digits = digits)
  }
  invisible(NULL)
}
