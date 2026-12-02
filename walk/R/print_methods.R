#' @title Print Methods for walk Objects
#' @description Concise summary print methods for objects produced by
#' \code{\link{fit_ctmc}}, \code{\link{get_lim_ud}}, \code{\link{predict_ctmc}},
#' \code{\link{make_walk_data}}, \code{\link{ctmc_model}}, and \code{\link{ctmc_control}}.
#' @name print_walk
#' @param x Object to print.
#' @param digits Minimum number of significant digits to display.
#' @param n Maximum number of rows to preview for \code{ctmc_ud} objects.
#' @param ... Additional arguments (currently unused).
#' @return Invisibly returns \code{x}.
NULL

#' @rdname print_walk
#' @export
#' @method print ctmc_fit
print.ctmc_fit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  dl <- x$data_list
  mp <- x$model_parameters
  form_str <- if (!is.null(dl$form)) dl$form else if (!is.null(mp$form)) mp$form else "unknown"

  cat("CTMC movement model fit (form = \"", form_str, "\")\n", sep = "")

  if (!is.null(x$seg_info)) {
    n_obs <- sum(x$seg_info$n)
    n_id <- length(unique(x$seg_info$id))
    n_seg <- nrow(x$seg_info)
    cat(
      "  Observations : ", n_obs, " (", n_id, " ",
      if (n_id == 1L) "individual" else "individuals", ", ",
      n_seg, " ", if (n_seg == 1L) "segment" else "segments", ")\n",
      sep = ""
    )
  } else if (!is.null(dl$N)) {
    cat("  Observations : ", dl$N, "\n", sep = "")
  }

  if (!is.null(dl$ns)) {
    n_edges <- length(dl$from)
    cat("  Habitat      : ", dl$ns, " cells, ", n_edges, " directed edges\n", sep = "")
  }

  if (!is.null(mp$q_r)) {
    cat("  Residency    : ", format_ctmc_mod(mp$q_r, link_override = dl$link_r), "\n", sep = "")
  }
  if (!is.null(mp$q_m)) {
    cat("  Movement     : ", format_ctmc_mod(mp$q_m, link_override = dl$link_m), "\n", sep = "")
  }

  delta_str <- if (is.character(mp$delta)) {
    mp$delta
  } else if (is.numeric(mp$delta)) {
    "custom numeric"
  } else {
    "unknown"
  }
  cat(
    "  Options      : delta = ", delta_str,
    ", norm = ", isTRUE(dl$norm),
    ", clip = ", if (is.null(dl$clip)) 0 else dl$clip,
    sep = ""
  )
  if (identical(form_str, "sde") && !is.null(dl$sde_a)) {
    cat(", sde_a = ", dl$sde_a, sep = "")
  }
  cat("\n")

  n_par <- length(x$par)
  if (length(x$log_lik) == 1L && is.finite(x$log_lik)) {
    cat(
      "  Log-lik      : ", formatC(x$log_lik, digits = digits, format = "f"),
      "  |  AIC : ", formatC(x$aic, digits = digits, format = "f"),
      "  (", n_par, " ", if (n_par == 1L) "parameter" else "parameters", ")\n",
      sep = ""
    )
  } else if (!is.null(x$opt$objective) && is.finite(x$opt$objective)) {
    cat(
      "  Log-lik      : ", formatC(-0.5 * x$opt$objective, digits = digits, format = "f"),
      "  (not optimized; ", n_par, " ", if (n_par == 1L) "parameter" else "parameters", ")\n",
      sep = ""
    )
  }

  if (!is.null(x$opt$convergence)) {
    conv_msg <- if (identical(as.integer(x$opt$convergence), 0L)) "converged" else "check opt$message"
    cat("  Convergence  : ", x$opt$convergence, " (", conv_msg, ")\n", sep = "")
  }

  print_beta_block("Residency parameters (q_r):", x$results$q_r, digits = digits)
  print_beta_block("Movement parameters (q_m):", x$results$q_m, digits = digits)
  print_beta_block("Outlier parameter (p):", x$results$p, digits = digits)

  invisible(x)
}

#' @rdname print_walk
#' @export
#' @method print ctmc_ud
print.ctmc_ud <- function(x, n = 6L, digits = max(3L, getOption("digits") - 3L), ...) {
  nr <- nrow(x)
  cat("CTMC limiting utilization distribution (", nr, " cells)\n", sep = "")
  if ("ud" %in% names(x) && nr > 0L) {
    u <- x$ud
    rng <- range(u, na.rm = TRUE)
    cat(
      "  UD range : [", format(rng[1L], digits = digits), ", ",
      format(rng[2L], digits = digits), "]  (median = ",
      format(stats::median(u, na.rm = TRUE), digits = digits),
      ", sum = ", format(sum(u, na.rm = TRUE), digits = digits), ")\n",
      sep = ""
    )
  }

  hpd_cols <- grep("^hpd_", names(x), value = TRUE)
  if (length(hpd_cols) > 0L) {
    hpd_info <- vapply(hpd_cols, function(cc) {
      paste0(cc, " (", sum(!is.na(x[[cc]])), " cells)")
    }, character(1L))
    cat("  HPD cols : ", paste(hpd_info, collapse = ", "), "\n", sep = "")
  }

  n_show <- if (is.infinite(n)) nr else min(nr, max(0L, as.integer(n)))
  if (n_show > 0L) {
    cat("\n")
    df_show <- as.data.frame(x[seq_len(n_show), , drop = FALSE])
    print(df_show, digits = digits)
    if (nr > n_show) {
      cat("# ... with ", nr - n_show, " more rows\n", sep = "")
    }
  }
  invisible(x)
}

#' @rdname print_walk
#' @export
#' @method print ctmc_pred
print.ctmc_pred <- function(x, ...) {
  times <- x$times
  lsp <- x$local_state_prob
  n_tot <- nrow(times)
  n_obs <- if (!is.null(times$type)) sum(times$type == "o") else n_tot
  n_aux <- if (!is.null(times$type)) sum(times$type == "p") else 0L
  n_id <- if (!is.null(times$id)) length(unique(times$id)) else 1L
  n_seg <- if (!is.null(times$seg)) length(unique(times$seg)) else 1L
  ns <- ncol(lsp)

  cat("CTMC movement path prediction\n")
  cat("  Time steps  : ", n_tot, " (", n_obs, " observed, ", n_aux, " auxiliary)\n", sep = "")
  cat(
    "  Individuals : ", n_id, " (", n_seg, " ",
    if (n_seg == 1L) "segment" else "segments", ")\n",
    sep = ""
  )
  if (!is.null(times$timestamp) && n_tot > 0L) {
    ts_rng <- range(times$timestamp, na.rm = TRUE)
    tu <- attr(times, "time_unit")
    tu_str <- if (!is.null(tu)) paste0(" [unit: ", tu, "]") else ""
    cat("  Time range  : ", format(ts_rng[1L]), " to ", format(ts_rng[2L]), tu_str, "\n", sep = "")
  }
  cat("  Habitat     : ", ns, " cells\n", sep = "")
  if (inherits(lsp, "sparseMatrix")) {
    nnz <- length(lsp@x)
    pct <- if (n_tot * ns > 0) 100 * nnz / (as.numeric(n_tot) * as.numeric(ns)) else 0
    cat(
      "  Storage     : sparse (", class(lsp)[1L], ", ",
      formatC(pct, digits = 2L, format = "f"), "% non-zero)\n",
      sep = ""
    )
  } else {
    cat("  Storage     : dense matrix (", n_tot, " x ", ns, ")\n", sep = "")
  }
  invisible(x)
}

#' @rdname print_walk
#' @export
#' @method print walk_ddl
print.walk_ddl <- function(x, ...) {
  times <- x$times
  n_obs <- nrow(x$L)
  n_id <- if (!is.null(times$id)) length(unique(times$id)) else 1L
  n_seg <- if (!is.null(times$seg)) length(unique(times$seg)) else 1L
  n_cells <- nrow(x$q_r)
  n_edges <- nrow(x$q_m)
  dirs <- attr(x$q_m, "directions")
  dir_str <- if (!is.null(dirs)) paste0(" (", dirs, ")") else ""

  cell_covs <- setdiff(names(x$q_r), c("cell", "cellx", "x", "y"))
  std_edge <- c(
    "from_cell", "cell", "from_cellx", "cellx",
    "from_x", "from_y", "x", "y", "h", "w_x", "w_y",
    cell_covs, paste0("from_", cell_covs)
  )
  edge_covs <- setdiff(names(x$q_m), std_edge)

  cat("CTMC walk design data (walk_ddl)\n")
  cat(
    "  Observations : ", n_obs, " (", n_id, " ",
    if (n_id == 1L) "individual" else "individuals", ", ",
    n_seg, " ", if (n_seg == 1L) "segment" else "segments", ")\n",
    sep = ""
  )
  cat("  Habitat      : ", n_cells, " cells, ", n_edges, " directed edges", dir_str, "\n", sep = "")
  cat(
    "  Cell covs    : ",
    if (length(cell_covs) > 0L) paste(cell_covs, collapse = ", ") else "(none)",
    "\n",
    sep = ""
  )
  if (length(edge_covs) > 0L) {
    cat("  Edge covs    : ", paste(edge_covs, collapse = ", "), "\n", sep = "")
  }
  invisible(x)
}

#' @rdname print_walk
#' @export
#' @method print ctmc_mod
print.ctmc_mod <- function(x, ...) {
  cat("CTMC model component: ", format_ctmc_mod(x), "\n", sep = "")
  invisible(x)
}

#' @rdname print_walk
#' @export
#' @method print ctmc_cont
print.ctmc_cont <- function(x, ...) {
  cat("CTMC model specification (form = \"", x$form, "\")\n", sep = "")
  cat("  Residency (q_r) : ", format_ctmc_mod(x$q_r), "\n", sep = "")
  cat("  Movement  (q_m) : ", format_ctmc_mod(x$q_m), "\n", sep = "")
  delta_str <- if (is.character(x$delta)) x$delta else paste0("numeric (length ", length(x$delta), ")")
  cat("  Initial dist    : ", delta_str, "\n", sep = "")
  cat(
    "  Options         : norm = ", isTRUE(x$norm),
    ", clip = ", x$clip,
    ", outlier (p) = ", isTRUE(x$p),
    sep = ""
  )
  if (identical(x$form, "sde")) {
    cat(", sde_a = ", x$sde_a, sep = "")
  }
  cat("\n")
  invisible(x)
}

#' @noRd
format_ctmc_mod <- function(mod, link_override = NULL) {
  f_str <- paste(deparse(mod$form), collapse = " ")
  lnk <- if (!is.null(link_override)) link_override else mod$link
  extra <- character(0L)
  if (identical(lnk, "soft_plus") && !is.null(mod$a)) {
    extra <- c(extra, paste0("a = ", mod$a))
  } else if (identical(lnk, "logit")) {
    extra <- c(extra, paste0("L = ", mod$L), paste0("U = ", mod$U))
  }
  detail <- paste(c(paste0("link = \"", lnk, "\""), extra), collapse = ", ")
  paste0(f_str, "  [", detail, "]")
}

#' @noRd
print_beta_block <- function(title, df, digits = 4L) {
  if (is.null(df) || nrow(df) == 0L) return(invisible(NULL))
  cat("\n", title, "\n", sep = "")
  tab <- as.data.frame(df)
  if ("parameter" %in% names(tab)) {
    rownames(tab) <- make.unique(as.character(tab$parameter))
    tab$parameter <- NULL
  }
  print(tab, digits = digits)
  invisible(NULL)
}
