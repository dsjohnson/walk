#' @title Plot Limiting Utilization Distribution
#' @description Plot a limiting utilization distribution (or derived cell surface)
#' returned by \code{\link{get_lim_ud}}.
#' @param x An object of class \code{"ctmc_ud"} returned by \code{\link{get_lim_ud}}.
#' @param col Optional column name in \code{x} to plot. Defaults to \code{"ud"} if present,
#' otherwise the first non-coordinate column (e.g., \code{"hpd_95"}).
#' @param trans Transformation for plotted values: \code{"identity"} (default),
#' \code{"log"}, \code{"log10"}, \code{"log2"}, a function (e.g., \code{log} or \code{log10}),
#' or another ggplot2 scale transform name (such as \code{"sqrt"}). For log transforms and
#' functions, values are transformed directly and the legend is labeled accordingly (e.g.,
#' \code{"log(UD)"}), with non-positive/non-finite values mapped to \code{NA}.
#' @param obs Optional data frame (with columns \code{x} and \code{y}) or \code{sf} point
#' object of observed or true locations to overlay on the plot.
#' @param walk_data Optional design data list from \code{\link{make_walk_data}}. Only needed
#' for backwards compatibility if \code{x} does not contain \code{x} and \code{y} columns.
#' @param ... Additional arguments passed to \code{\link[ggplot2]{geom_tile}}.
#' @return A \code{\link[ggplot2]{ggplot}} object.
#' @seealso \code{\link{get_lim_ud}}, \code{\link{plot.ctmc_fit}}, \code{\link{plot.ctmc_pred}}
#' @export
#' @method plot ctmc_ud
plot.ctmc_ud <- function(
  x,
  col = NULL,
  trans = "identity",
  obs = NULL,
  walk_data = NULL,
  ...
) {
  trans_name <- if (is.symbol(substitute(trans))) deparse(substitute(trans)) else NULL
  plot_ctmc_ud_impl(
    x = x,
    col = col,
    trans = trans,
    trans_name = trans_name,
    obs = obs,
    walk_data = walk_data,
    ...
  )
}

#' @title Plot Fitted CTMC Movement Model
#' @description Plot spatial quantities derived from a fitted CTMC movement model returned
#' by \code{\link{fit_ctmc}}: the limiting utilization distribution (\code{"ud"}), expected
#' cell residence time (\code{"residence"}), or total cell leaving rate (\code{"rate"}).
#' @param x An object of class \code{"ctmc_fit"} returned by \code{\link{fit_ctmc}}.
#' @param what Character string specifying what to plot: \code{"ud"} (default, limiting
#' utilization distribution via \code{\link{get_lim_ud}}), \code{"residence"} (expected
#' residence time \code{-1 / diag(Q)}), or \code{"rate"} (total leaving rate
#' \code{-diag(Q)}).
#' @param trans Transformation for plotted values: \code{"identity"} (default),
#' \code{"log"}, \code{"log10"}, \code{"log2"}, a function (e.g., \code{log} or \code{log10}),
#' or another ggplot2 scale transform name.
#' @param hpd Optional probability (e.g., \code{0.95}) passed to \code{\link{get_lim_ud}}
#' when \code{what = "ud"} to display only the corresponding highest probability density
#' region.
#' @param obs Optional data frame (with columns \code{x} and \code{y}) or \code{sf} point
#' object of observed or true locations to overlay on the plot.
#' @param clip Logical. Passed to \code{\link{get_lim_ud}} and \code{\link{get_Q}}. Defaults
#' to \code{TRUE}.
#' @param method Optional method passed to \code{\link{get_lim_ud}} when \code{what = "ud"}.
#' @param walk_data Optional design data list from \code{\link{make_walk_data}}. Only needed
#' for backwards compatibility if \code{x$data_list$cell_map} lacks \code{x} and \code{y}
#' coordinates.
#' @param ... Additional arguments passed to \code{\link[ggplot2]{geom_tile}}.
#' @return A \code{\link[ggplot2]{ggplot}} object.
#' @seealso \code{\link{fit_ctmc}}, \code{\link{plot.ctmc_ud}}, \code{\link{plot.ctmc_pred}}
#' @export
#' @method plot ctmc_fit
plot.ctmc_fit <- function(
  x,
  what = c("ud", "residence", "rate"),
  trans = "identity",
  hpd = NULL,
  obs = NULL,
  clip = TRUE,
  method = NULL,
  walk_data = NULL,
  ...
) {
  what <- match.arg(what)
  trans_name <- if (is.symbol(substitute(trans))) deparse(substitute(trans)) else NULL

  if (what == "ud") {
    ud <- get_lim_ud(x, hpd = hpd, clip = clip, method = method)
    col_use <- if (!is.null(hpd)) paste0("hpd_", round(hpd[1L] * 100, 0)) else "ud"
    return(plot_ctmc_ud_impl(
      x = ud,
      col = col_use,
      trans = trans,
      trans_name = trans_name,
      obs = obs,
      walk_data = walk_data,
      ...
    ))
  }

  coords <- extract_fit_cells(x, walk_data)
  Q <- get_Q(x, clip = clip)
  leaving_rate <- -as.numeric(Matrix::diag(Q))
  if (what == "residence") {
    vals <- ifelse(leaving_rate > 0, 1 / leaving_rate, NA_real_)
    base_label <- "E[residence]"
  } else {
    vals <- leaving_rate
    base_label <- "Leaving rate"
  }

  surf <- data.frame(x = coords$x, y = coords$y, val = vals)
  plot_tile_surface(
    df = surf,
    coords = coords,
    base_label = base_label,
    trans = trans,
    trans_name = trans_name,
    obs = obs,
    ...
  )
}

#' @title Plot Walk Design Data
#' @description Plot a habitat covariate surface (or admissible domain) from a
#' \code{\link{make_walk_data}} object, optionally overlaying expected observation
#' locations derived from the observation likelihood matrix \code{L}.
#' @param x An object of class \code{"walk_ddl"} returned by \code{\link{make_walk_data}}.
#' @param col Optional covariate column name in \code{x$q_r} to plot. Defaults to the first
#' covariate column if present; if \code{NULL} and no covariates exist, shades the
#' admissible habitat domain.
#' @param show_obs Logical. Should approximate observation locations (likelihood-weighted
#' cell centroids from \code{x$L}) be overlaid? Defaults to \code{TRUE}.
#' @param trans Transformation for covariate fill values: \code{"identity"} (default),
#' \code{"log"}, \code{"log10"}, \code{"log2"}, a function (e.g., \code{log}), or another
#' ggplot2 scale transform name.
#' @param ... Additional arguments passed to \code{\link[ggplot2]{geom_tile}}.
#' @return A \code{\link[ggplot2]{ggplot}} object.
#' @seealso \code{\link{make_walk_data}}, \code{\link{plot.ctmc_fit}}, \code{\link{plot.ctmc_pred}}
#' @export
#' @method plot walk_ddl
plot.walk_ddl <- function(
  x,
  col = NULL,
  show_obs = TRUE,
  trans = "identity",
  ...
) {
  trans_name <- if (is.symbol(substitute(trans))) deparse(substitute(trans)) else NULL
  q_r <- as.data.frame(x$q_r)
  if (!all(c("x", "y") %in% names(q_r))) {
    stop("'x$q_r' must contain 'x' and 'y' cell coordinates.", call. = FALSE)
  }
  if ("cellx" %in% names(q_r)) {
    q_r <- q_r[order(q_r$cellx), , drop = FALSE]
  }

  cov_cols <- setdiff(names(q_r), c("cell", "cellx", "x", "y"))
  if (is.null(col)) {
    col_use <- if (length(cov_cols) > 0L) cov_cols[1L] else NULL
  } else {
    if (!is.character(col) || length(col) != 1L || !(col %in% names(q_r))) {
      stop("'col' ('", paste(col, collapse = ", "), "') not found in 'x$q_r'.", call. = FALSE)
    }
    col_use <- col
  }

  cell_res <- infer_cell_res(q_r)
  dx <- cell_res[1L]
  dy <- cell_res[2L]

  y <- val <- id <- NULL
  p <- ggplot2::ggplot()

  if (!is.null(col_use)) {
    tr <- apply_surface_transform(q_r[[col_use]], col_use, trans, trans_name)
    surf <- data.frame(x = q_r$x, y = q_r$y, val = tr$val)
    p <- p +
      ggplot2::geom_tile(
        data = surf,
        mapping = ggplot2::aes(x = x, y = y, fill = val),
        width = dx,
        height = dy,
        ...
      ) +
      ggplot2::scale_fill_viridis_c(
        name = tr$label,
        option = "viridis",
        transform = tr$scale_trans,
        na.value = "grey94",
        guide = ggplot2::guide_colorbar(barheight = ggplot2::unit(4.5, "lines"))
      )
  } else {
    p <- p +
      ggplot2::geom_tile(
        data = q_r,
        mapping = ggplot2::aes(x = x, y = y),
        width = dx,
        height = dy,
        fill = "grey92",
        ...
      )
  }

  if (isTRUE(show_obs) && !is.null(x$L) && nrow(x$L) > 0L) {
    rs <- as.numeric(Matrix::rowSums(x$L))
    valid <- rs > 0
    if (any(valid)) {
      obs_df <- data.frame(
        x = as.numeric(x$L[valid, , drop = FALSE] %*% q_r$x) / rs[valid],
        y = as.numeric(x$L[valid, , drop = FALSE] %*% q_r$y) / rs[valid],
        stringsAsFactors = FALSE
      )
      ids <- if (!is.null(x$times$id)) as.character(x$times$id[valid]) else rep("1", sum(valid))
      if (length(unique(ids)) > 1L) {
        obs_df$id <- ids
        p <- p +
          ggplot2::geom_point(
            data = obs_df,
            mapping = ggplot2::aes(x = x, y = y, color = id),
            size = 1.4,
            alpha = 0.8
          ) +
          ggplot2::labs(color = "ID")
      } else {
        p <- p +
          ggplot2::geom_point(
            data = obs_df,
            mapping = ggplot2::aes(x = x, y = y),
            shape = 21,
            fill = "white",
            color = "grey20",
            size = 1.5,
            stroke = 0.4,
            alpha = 0.8
          )
      }
    }
  }

  p +
    ggplot2::coord_equal() +
    ggplot2::labs(x = "x", y = "y") +
    ggplot2::theme_minimal()
}

#' @noRd
plot_ctmc_ud_impl <- function(
  x,
  col = NULL,
  trans = "identity",
  trans_name = NULL,
  obs = NULL,
  walk_data = NULL,
  ...
) {
  df <- as.data.frame(x)
  coords <- extract_ud_coords(df, walk_data)

  key_cols <- c("cell", "cellx", "x", "y")
  cand_cols <- setdiff(names(df), key_cols)
  if (!is.null(col)) {
    if (!is.character(col) || length(col) != 1L || !(col %in% names(df))) {
      stop("'col' ('", paste(col, collapse = ", "), "') not found in 'x'.", call. = FALSE)
    }
    col_use <- col
  } else if ("ud" %in% cand_cols) {
    col_use <- "ud"
  } else if (length(cand_cols) >= 1L) {
    col_use <- cand_cols[1L]
  } else {
    stop("No value column found in 'x'.", call. = FALSE)
  }

  base_label <- if (identical(col_use, "ud")) "UD" else col_use
  surf <- data.frame(x = coords$x, y = coords$y, val = df[[col_use]][coords$idx])
  plot_tile_surface(
    df = surf,
    coords = coords,
    base_label = base_label,
    trans = trans,
    trans_name = trans_name,
    obs = obs,
    ...
  )
}

#' @noRd
plot_tile_surface <- function(df, coords, base_label, trans, trans_name, obs = NULL, ...) {
  cell_res <- infer_cell_res(coords)
  dx <- cell_res[1L]
  dy <- cell_res[2L]
  tr <- apply_surface_transform(df$val, base_label, trans, trans_name)
  df$val <- tr$val

  x <- y <- val <- NULL
  p <- ggplot2::ggplot() +
    ggplot2::geom_tile(
      data = df,
      mapping = ggplot2::aes(x = x, y = y, fill = val),
      width = dx,
      height = dy,
      ...
    ) +
    ggplot2::scale_fill_viridis_c(
      name = tr$label,
      option = "viridis",
      transform = tr$scale_trans,
      na.value = "grey94",
      guide = ggplot2::guide_colorbar(barheight = ggplot2::unit(4.5, "lines"))
    )

  obs_df <- prepare_obs_overlay(obs)
  if (!is.null(obs_df) && nrow(obs_df) > 0L) {
    p <- p +
      ggplot2::geom_point(
        data = obs_df,
        mapping = ggplot2::aes(x = x, y = y),
        shape = 21,
        fill = "white",
        color = "grey20",
        size = 1.5,
        stroke = 0.4,
        alpha = 0.75
      )
  }

  p +
    ggplot2::coord_equal() +
    ggplot2::labs(x = "x", y = "y") +
    ggplot2::theme_minimal()
}

#' @noRd
extract_ud_coords <- function(df, walk_data = NULL) {
  if (all(c("x", "y") %in% names(df))) {
    return(list(x = df$x, y = df$y, idx = seq_len(nrow(df))))
  }
  if (!is.null(walk_data) && is.list(walk_data) && !is.null(walk_data$q_r)) {
    qr <- as.data.frame(walk_data$q_r)
    if (all(c("x", "y") %in% names(qr))) {
      if ("cellx" %in% names(df) && "cellx" %in% names(qr)) {
        m <- match(df$cellx, qr$cellx)
        keep <- !is.na(m)
        return(list(x = qr$x[m[keep]], y = qr$y[m[keep]], idx = which(keep)))
      }
      if ("cell" %in% names(df) && "cell" %in% names(qr)) {
        m <- match(df$cell, qr$cell)
        keep <- !is.na(m)
        return(list(x = qr$x[m[keep]], y = qr$y[m[keep]], idx = which(keep)))
      }
    }
  }
  stop(
    "Cell coordinates ('x', 'y') not found in 'x'. ",
    "Re-run fit_ctmc() / get_lim_ud() or pass 'walk_data'.",
    call. = FALSE
  )
}

#' @noRd
extract_fit_cells <- function(fit, walk_data = NULL) {
  cm <- fit$data_list$cell_map
  if (!is.null(cm) && all(c("x", "y") %in% names(cm))) {
    cm <- as.data.frame(cm)
    if ("cellx" %in% names(cm)) cm <- cm[order(cm$cellx), , drop = FALSE]
    return(cm)
  }
  if (!is.null(walk_data) && is.list(walk_data) && !is.null(walk_data$q_r)) {
    qr <- as.data.frame(walk_data$q_r)
    if (all(c("x", "y") %in% names(qr))) {
      if ("cellx" %in% names(qr)) qr <- qr[order(qr$cellx), , drop = FALSE]
      return(qr)
    }
  }
  stop(
    "Cell coordinates ('x', 'y') not found in 'x$data_list$cell_map'. ",
    "Re-run fit_ctmc() or pass 'walk_data'.",
    call. = FALSE
  )
}

#' @noRd
apply_surface_transform <- function(val, base_label, trans = "identity", trans_name = NULL) {
  scale_trans <- "identity"
  label <- base_label

  if (is.function(trans)) {
    val_new <- suppressWarnings(trans(val))
    val_new[!is.finite(val_new)] <- NA_real_
    if (any(!is.na(val)) && all(is.na(val_new))) {
      warning("All values became non-finite after applying transformation.", call. = FALSE)
    }
    val <- val_new
    if (!is.null(trans_name)) {
      label <- paste0(trans_name, "(", base_label, ")")
    }
  } else if (is.character(trans) && length(trans) == 1L && trans %in% c("log", "log10", "log2")) {
    log_fun <- switch(trans, log = log, log10 = log10, log2 = log2)
    pos <- !is.na(val) & val > 0
    if (any(!is.na(val)) && !any(pos)) {
      warning(
        "No positive values to take ", trans,
        "() of (values may already be log-transformed).",
        call. = FALSE
      )
    }
    val_new <- rep(NA_real_, length(val))
    val_new[pos] <- log_fun(val[pos])
    val <- val_new
    label <- paste0(trans, "(", base_label, ")")
  } else {
    scale_trans <- trans
  }

  list(val = val, label = label, scale_trans = scale_trans)
}
