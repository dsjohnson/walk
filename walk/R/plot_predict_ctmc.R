#' @title Plot Predicted Movement Paths From a CTMC Model
#' @description Plot predicted movement paths and posterior location probability surfaces
#' from an object returned by \code{\link{predict_ctmc}}.
#' @param x An object of class \code{"ctmc_pred"} returned by \code{\link{predict_ctmc}}.
#' @param summary Character string specifying how each time step's posterior state
#' distribution is summarized into a path coordinate: \code{"mean"} (default) for the
#' posterior expected location, or \code{"mode"} for the center of the highest-probability
#' cell (guaranteed to lie inside admissible habitat).
#' @param prob Character string controlling the posterior probability surface plotted
#' behind the movement paths: \code{"max"} (maximum posterior probability attained in each
#' cell across plotted time steps, tracing the uncertainty corridor), \code{"mean"}
#' (time-averaged occupancy probability), \code{"sum"} (expected number of plotted time steps
#' spent in each cell), or \code{"none"} (no probability surface). Defaults to \code{"max"}
#' when \code{bg} is \code{NULL}, and \code{"none"} when \code{bg} is provided.
#' @param prob_min Numeric threshold below which aggregated cell probabilities are omitted
#' from the probability surface. Defaults to \code{1e-3}.
#' @param bg Optional background surface plotted behind the movement paths. Can be:
#' \itemize{
#'   \item A \code{\link[terra]{SpatRaster}} (e.g., a habitat covariate or rasterized UD).
#'   \item A data frame returned by \code{\link{get_lim_ud}} (matched to cells via
#'   \code{cellx}, \code{cell}, or \code{x}/\code{y}), plotting the \code{"ud"} column by
#'   default (or another column selected with \code{bg_col}, such as \code{"hpd_95"}).
#'   \item A numeric vector of length equal to the number of admissible cells
#'   (\code{nrow(x$cells)}, in \code{cellx} order).
#' }
#' @param bg_col Optional column name (for a data frame \code{bg}) or layer name/index
#' (for a multi-layer \code{SpatRaster} \code{bg}) to display. Defaults to \code{"ud"} if
#' present in a data frame \code{bg}, otherwise the first value column or raster layer.
#' @param bg_trans Transformation for \code{bg} values: \code{"identity"} (default),
#' \code{"log"}, \code{"log10"}, \code{"log2"}, a function (e.g., \code{log} or \code{log10}),
#' or another ggplot2 scale transform name (such as \code{"sqrt"}). For log transforms and
#' functions, values are transformed directly and the legend is labeled accordingly (e.g.,
#' \code{"log(UD)"}), with non-positive/non-finite values mapped to \code{NA}.
#' @param obs Optional data frame (with columns \code{x} and \code{y}, and optionally
#' \code{id} and/or \code{seg}) or \code{sf} point object of observed or true locations to
#' overlay on the plot.
#' @param id Optional vector of individual IDs (matching \code{x$times$id}) to plot.
#' @param seg Optional vector of segment indices (matching \code{x$times$seg}) to plot.
#' @param time_range Optional length-2 vector \code{c(start, end)} restricting plotted
#' timestamps to \code{timestamp >= start & timestamp <= end}.
#' @param color_by Character string specifying what aesthetic colors the predicted path:
#' \code{"auto"} (default: colors by \code{"id"} when multiple individuals share a panel,
#' otherwise by \code{"time"}), \code{"time"}, \code{"id"}, \code{"seg"}, or \code{"none"}.
#' @param facet Controls faceting across individuals or segments: \code{FALSE} or
#' \code{"none"} (default, single panel), \code{TRUE} (facets by \code{"id"} if multiple
#' IDs are present, otherwise by \code{"seg"} if multiple segments are present),
#' \code{"id"}, or \code{"seg"}.
#' @param show_points Controls whether points are drawn at predicted path locations:
#' \code{"auto"} (default: draws all points when \code{<= 100} rows, only observed
#' \code{type == "o"} points when there are \code{> 100} rows but \code{<= 100} observed
#' rows, and no points when there are \code{> 100} observed rows), \code{"all"} (or
#' \code{TRUE}), \code{"obs"} (observed timestamps only), or \code{"none"} (or
#' \code{FALSE}). When both observed and auxiliary prediction timestamps are drawn, shapes
#' distinguish the two types.
#' @param show_domain Logical. When \code{bg} is \code{NULL}, should all admissible raster
#' cells be lightly shaded so masked barriers and domain boundaries are visible? Defaults to
#' \code{is.null(bg)}.
#' @param zoom Logical. If \code{TRUE} (default), zoom the plot extent to the plotted paths
#' (and displayed probability support, if any) expanded by \code{pad}. If \code{FALSE}, show
#' the full habitat domain (or full \code{bg} extent).
#' @param pad Fractional padding added around the zoomed extent when \code{zoom = TRUE}.
#' Defaults to \code{0.1}.
#' @param walk_data Optional design data list from \code{\link{make_walk_data}}. Only needed
#' for backwards compatibility if \code{x} does not contain a \code{cells} element.
#' @param ... Additional arguments passed to \code{\link[ggplot2]{geom_path}} (for example,
#' \code{linewidth} or \code{alpha}).
#' @return A \code{\link[ggplot2]{ggplot}} object.
#' @seealso \code{\link{predict_ctmc}}, \code{\link{get_lim_ud}}
#' @importFrom graphics plot
#' @export
#' @method plot ctmc_pred
plot.ctmc_pred <- function(
  x,
  summary = c("mean", "mode"),
  prob = c("max", "mean", "sum", "none"),
  prob_min = 1e-3,
  bg = NULL,
  bg_col = NULL,
  bg_trans = "identity",
  obs = NULL,
  id = NULL,
  seg = NULL,
  time_range = NULL,
  color_by = c("auto", "time", "id", "seg", "none"),
  facet = FALSE,
  show_points = c("auto", "all", "obs", "none"),
  show_domain = is.null(bg),
  zoom = TRUE,
  pad = 0.1,
  walk_data = NULL,
  ...
) {
  summary <- match.arg(summary)
  bg_trans_name <- if (is.symbol(substitute(bg_trans))) deparse(substitute(bg_trans)) else NULL
  if (missing(prob)) {
    prob <- if (is.null(bg)) "max" else "none"
  } else {
    prob <- match.arg(prob)
  }
  color_by <- match.arg(color_by)
  if (is.logical(show_points) && length(show_points) == 1L && !is.na(show_points)) {
    show_points <- if (show_points) "all" else "none"
  } else {
    show_points <- match.arg(show_points)
  }

  if (!is.list(x) || is.null(x$local_state_prob) || is.null(x$times)) {
    stop("'x' must be an object returned by predict_ctmc().", call. = FALSE)
  }

  coords <- extract_pred_cells(x, walk_data)
  lsp <- x$local_state_prob
  times <- x$times

  if (ncol(lsp) != nrow(coords)) {
    stop(
      "Number of columns in 'local_state_prob' (", ncol(lsp),
      ") does not match number of cells (", nrow(coords), ").",
      call. = FALSE
    )
  }
  if (nrow(lsp) != nrow(times)) {
    stop(
      "Number of rows in 'local_state_prob' (", nrow(lsp),
      ") does not match 'nrow(times)' (", nrow(times), ").",
      call. = FALSE
    )
  }

  if (is.null(times$seg)) times$seg <- 1L
  if (is.null(times$id)) times$id <- "1"
  if (is.null(times$type)) times$type <- "o"
  times$id <- as.character(times$id)

  # Subset rows by id, seg, and time_range
  keep <- rep(TRUE, nrow(times))
  if (!is.null(id)) keep <- keep & (times$id %in% as.character(id))
  if (!is.null(seg)) keep <- keep & (times$seg %in% seg)
  if (!is.null(time_range)) {
    if (length(time_range) != 2L || any(is.na(time_range))) {
      stop("'time_range' must be a length-2 vector c(start, end) without NAs.", call. = FALSE)
    }
    keep <- keep & (times$timestamp >= time_range[1L]) & (times$timestamp <= time_range[2L])
  }

  idx <- which(keep)
  if (length(idx) == 0L) {
    stop("No predicted rows remain after filtering by 'id', 'seg', and 'time_range'.", call. = FALSE)
  }

  times_sub <- times[idx, , drop = FALSE]
  lsp_sub <- lsp[idx, , drop = FALSE]

  # Compute predicted path coordinates
  path_df <- summarize_pred_path(lsp_sub, times_sub, coords, summary = summary)
  valid_path <- !is.na(path_df$x) & !is.na(path_df$y)
  if (!any(valid_path)) {
    warning("All selected rows have zero state probability; no predicted path can be drawn.", call. = FALSE)
  }

  # Resolve faceting
  facet_var <- resolve_facet(facet, path_df)

  # Resolve path coloring
  n_ids <- length(unique(path_df$id))
  if (color_by == "auto") {
    color_by <- if (n_ids > 1L && !identical(facet_var, "id")) "id" else "time"
  }

  # Validate optional background input (SpatRaster, get_lim_ud data.frame, or numeric vector)
  bg_spec <- validate_bg_input(bg, bg_col = bg_col, coords = coords)
  has_bg <- !is.null(bg_spec)

  # Infer grid cell resolution for tiles
  cell_res <- infer_cell_res(
    coords,
    bg = if (has_bg && bg_spec$type == "raster") bg_spec$raster else NULL
  )
  dx <- cell_res[1L]
  dy <- cell_res[2L]

  # Compute aggregated posterior probability surface (per facet if faceting)
  prob_df <- NULL
  if (prob != "none") {
    prob_df <- aggregate_prob_surface(
      lsp = lsp_sub,
      times = times_sub,
      coords = coords,
      prob = prob,
      prob_min = prob_min,
      facet_var = facet_var
    )
  }

  # Prepare optional observed locations overlay
  obs_df <- prepare_obs_overlay(obs, id = id, seg = seg)

  # Determine plot extent
  xlim <- NULL
  ylim <- NULL
  if (isTRUE(zoom)) {
    xs <- c(
      path_df$x[valid_path],
      if (!is.null(prob_df) && nrow(prob_df) > 0L) prob_df$x,
      if (!is.null(obs_df) && nrow(obs_df) > 0L) obs_df$x
    )
    ys <- c(
      path_df$y[valid_path],
      if (!is.null(prob_df) && nrow(prob_df) > 0L) prob_df$y,
      if (!is.null(obs_df) && nrow(obs_df) > 0L) obs_df$y
    )
    if (length(xs) > 0L && length(ys) > 0L) {
      xr <- range(xs, na.rm = TRUE)
      yr <- range(ys, na.rm = TRUE)
      px <- max(diff(xr) * pad, dx)
      py <- max(diff(yr) * pad, dy)
      xlim <- c(xr[1L] - px, xr[2L] + px)
      ylim <- c(yr[1L] - py, yr[2L] + py)
    }
  }

  # Local bindings for ggplot2 NSE (avoids R CMD check notes)
  y <- val <- prob_val <- type_label <- seg_fac <- timestamp <- NULL

  p <- ggplot2::ggplot()

  # Layer 1: background surface or admissible habitat domain
  if (has_bg) {
    bg_built <- build_bg_df(
      bg_spec,
      xlim = xlim,
      ylim = ylim,
      dx = dx,
      dy = dy,
      bg_trans = bg_trans,
      bg_trans_name = bg_trans_name
    )
    bg_df <- bg_built$df
    bg_label <- bg_built$label
    scale_trans <- bg_built$scale_trans
    if (bg_spec$type == "raster") {
      p <- p +
        ggplot2::geom_raster(
          data = bg_df,
          mapping = ggplot2::aes(x = x, y = y, fill = val)
        ) +
        ggplot2::scale_fill_viridis_c(
          name = bg_label,
          option = "viridis",
          transform = scale_trans,
          na.value = "transparent",
          guide = ggplot2::guide_colorbar(barheight = ggplot2::unit(4, "lines"))
        )
    } else {
      p <- p +
        ggplot2::geom_tile(
          data = bg_df,
          mapping = ggplot2::aes(x = x, y = y, fill = val),
          width = dx,
          height = dy
        ) +
        ggplot2::scale_fill_viridis_c(
          name = bg_label,
          option = "viridis",
          transform = scale_trans,
          na.value = "grey94",
          guide = ggplot2::guide_colorbar(barheight = ggplot2::unit(4, "lines"))
        )
    }
  } else if (isTRUE(show_domain)) {
    dom_df <- coords
    if (!is.null(xlim) && !is.null(ylim)) {
      in_box <- dom_df$x >= (xlim[1L] - dx) & dom_df$x <= (xlim[2L] + dx) &
        dom_df$y >= (ylim[1L] - dy) & dom_df$y <= (ylim[2L] + dy)
      dom_df <- dom_df[in_box, , drop = FALSE]
    }
    if (nrow(dom_df) > 0L) {
      p <- p +
        ggplot2::geom_tile(
          data = dom_df,
          mapping = ggplot2::aes(x = x, y = y),
          width = dx,
          height = dy,
          fill = "grey94"
        )
    }
  }

  # Layer 2: posterior probability surface
  if (!is.null(prob_df) && nrow(prob_df) > 0L) {
    prob_label <- switch(
      prob,
      max = "Max prob.",
      mean = "Mean prob.",
      sum = "Expected steps"
    )
    if (!has_bg) {
      p <- p +
        ggplot2::geom_tile(
          data = prob_df,
          mapping = ggplot2::aes(x = x, y = y, fill = prob_val),
          width = dx,
          height = dy
        ) +
        ggplot2::scale_fill_viridis_c(
          name = prob_label,
          option = "mako",
          direction = -1,
          begin = 0.38,
          end = 0.95,
          guide = ggplot2::guide_colorbar(barheight = ggplot2::unit(4, "lines"))
        )
    } else {
      # When bg already uses the fill scale, overlay probability with alpha
      p <- p +
        ggplot2::geom_tile(
          data = prob_df,
          mapping = ggplot2::aes(x = x, y = y, alpha = prob_val),
          width = dx,
          height = dy,
          fill = "white"
        ) +
        ggplot2::scale_alpha_continuous(name = prob_label, range = c(0.1, 0.7))
    }
  }

  # Layer 3: optional raw observations overlay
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

  # Layer 4: predicted movement path(s)
  path_valid <- path_df[valid_path, , drop = FALSE]
  path_valid$seg_fac <- factor(path_valid$seg)

  # Only pass segments with >= 2 points to geom_path() to avoid single-point warnings
  seg_counts <- table(path_valid$seg)
  multi_segs <- names(seg_counts)[seg_counts >= 2L]
  line_df <- path_valid[as.character(path_valid$seg) %in% multi_segs, , drop = FALSE]

  if (nrow(line_df) > 0L) {
    if (color_by == "time") {
      p <- p +
        ggplot2::geom_path(
          data = line_df,
          mapping = ggplot2::aes(x = x, y = y, group = seg, color = timestamp),
          ...
        )
    } else if (color_by == "id") {
      p <- p +
        ggplot2::geom_path(
          data = line_df,
          mapping = ggplot2::aes(x = x, y = y, group = seg, color = id),
          ...
        )
    } else if (color_by == "seg") {
      p <- p +
        ggplot2::geom_path(
          data = line_df,
          mapping = ggplot2::aes(x = x, y = y, group = seg, color = seg_fac),
          ...
        )
    } else {
      path_col <- if (!has_bg) "#D95F02" else "#FF7F00"
      p <- p +
        ggplot2::geom_path(
          data = line_df,
          mapping = ggplot2::aes(x = x, y = y, group = seg),
          color = path_col,
          ...
        )
    }
  }

  # Layer 5: predicted path points
  pt_df <- select_path_points(path_valid, show_points)
  if (nrow(pt_df) > 0L) {
    has_both_types <- all(c("o", "p") %in% unique(pt_df$type))
    pt_df$type_label <- ifelse(pt_df$type == "p", "Predicted", "Observed")

    if (color_by == "time") {
      pt_map <- if (has_both_types) {
        ggplot2::aes(x = x, y = y, color = timestamp, shape = type_label)
      } else {
        ggplot2::aes(x = x, y = y, color = timestamp)
      }
      p <- p + ggplot2::geom_point(data = pt_df, mapping = pt_map, size = 1.6)
    } else if (color_by == "id") {
      pt_map <- if (has_both_types) {
        ggplot2::aes(x = x, y = y, color = id, shape = type_label)
      } else {
        ggplot2::aes(x = x, y = y, color = id)
      }
      p <- p + ggplot2::geom_point(data = pt_df, mapping = pt_map, size = 1.6)
    } else if (color_by == "seg") {
      pt_map <- if (has_both_types) {
        ggplot2::aes(x = x, y = y, color = seg_fac, shape = type_label)
      } else {
        ggplot2::aes(x = x, y = y, color = seg_fac)
      }
      p <- p + ggplot2::geom_point(data = pt_df, mapping = pt_map, size = 1.6)
    } else {
      path_col <- if (!has_bg) "#D95F02" else "#FF7F00"
      if (has_both_types) {
        p <- p + ggplot2::geom_point(
          data = pt_df,
          mapping = ggplot2::aes(x = x, y = y, shape = type_label),
          color = path_col,
          size = 1.6
        )
      } else {
        p <- p + ggplot2::geom_point(
          data = pt_df,
          mapping = ggplot2::aes(x = x, y = y),
          color = path_col,
          size = 1.6
        )
      }
    }

    if (has_both_types) {
      p <- p + ggplot2::scale_shape_manual(
        name = "Time type",
        values = c(Observed = 16, Predicted = 1)
      )
    }
  }

  # Color scales for paths/points
  if (color_by == "time" && nrow(path_valid) > 0L) {
    time_trans <- if (inherits(path_valid$timestamp, "POSIXt")) {
      "time"
    } else if (inherits(path_valid$timestamp, "Date")) {
      "date"
    } else {
      "identity"
    }
    p <- p + ggplot2::scale_color_viridis_c(
      name = "Time",
      option = "plasma",
      begin = if (has_bg) 0.25 else 0,
      end = if (has_bg) 0.92 else 0.85,
      transform = time_trans,
      n.breaks = 3,
      guide = ggplot2::guide_colorbar(barheight = ggplot2::unit(4.5, "lines"))
    )
  } else if (color_by == "id") {
    p <- p + ggplot2::labs(color = "ID")
  } else if (color_by == "seg") {
    p <- p + ggplot2::labs(color = "Segment")
  }

  # Faceting
  if (!is.null(facet_var)) {
    p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", facet_var)))
  }

  p +
    ggplot2::coord_equal(xlim = xlim, ylim = ylim) +
    ggplot2::labs(x = "x", y = "y") +
    ggplot2::theme_minimal()
}

#' @noRd
extract_pred_cells <- function(x, walk_data = NULL) {
  coords <- x$cells
  if (is.null(coords) && !is.null(walk_data)) {
    if (!is.list(walk_data) || is.null(walk_data$q_r)) {
      stop("'walk_data' must be a design data list from make_walk_data().", call. = FALSE)
    }
    coords <- as.data.frame(walk_data$q_r)
    if ("cellx" %in% names(coords)) {
      coords <- coords[order(coords$cellx), , drop = FALSE]
    }
  }
  if (is.null(coords) || !all(c("x", "y") %in% names(coords))) {
    stop(
      "Cell coordinates ('x', 'y') not found in 'x$cells'. ",
      "Re-run predict_ctmc() or pass 'walk_data'.",
      call. = FALSE
    )
  }
  coords[, intersect(c("cell", "cellx", "x", "y"), names(coords)), drop = FALSE]
}

#' @noRd
summarize_pred_path <- function(lsp, times, coords, summary = "mean") {
  rs <- as.numeric(Matrix::rowSums(lsp))
  valid <- rs > 0

  if (summary == "mean") {
    x_hat <- rep(NA_real_, nrow(lsp))
    y_hat <- rep(NA_real_, nrow(lsp))
    if (any(valid)) {
      x_hat[valid] <- as.numeric(lsp[valid, , drop = FALSE] %*% coords$x) / rs[valid]
      y_hat[valid] <- as.numeric(lsp[valid, , drop = FALSE] %*% coords$y) / rs[valid]
    }
  } else {
    mode_idx <- row_argmax(lsp, valid)
    x_hat <- ifelse(is.na(mode_idx), NA_real_, coords$x[mode_idx])
    y_hat <- ifelse(is.na(mode_idx), NA_real_, coords$y[mode_idx])
  }

  data.frame(
    row = if (is.null(times$row)) seq_len(nrow(times)) else times$row,
    id = as.character(times$id),
    seg = times$seg,
    timestamp = times$timestamp,
    type = as.character(times$type),
    x = x_hat,
    y = y_hat,
    stringsAsFactors = FALSE
  )
}

#' @noRd
row_argmax <- function(M, valid) {
  out <- rep(NA_integer_, nrow(M))
  if (!any(valid)) return(out)

  if (inherits(M, "sparseMatrix")) {
    st <- methods::as(M, "TsparseMatrix")
    pos <- st@x > 0
    if (any(pos)) {
      i <- st@i[pos] + 1L
      j <- st@j[pos] + 1L
      v <- st@x[pos]
      ord <- order(i, -v)
      i_ord <- i[ord]
      first <- !duplicated(i_ord)
      out[i_ord[first]] <- j[ord[first]]
    }
  } else {
    out[valid] <- max.col(M[valid, , drop = FALSE], ties.method = "first")
  }
  out
}

#' @noRd
col_max_prob <- function(M) {
  if (inherits(M, "sparseMatrix")) {
    Mc <- methods::as(M, "CsparseMatrix")
    out <- numeric(ncol(Mc))
    nnz <- diff(Mc@p)
    nz_cols <- which(nnz > 0L)
    if (length(nz_cols) == 0L) return(out)
    j <- rep.int(nz_cols, nnz[nz_cols])
    v <- Mc@x
    ord <- order(j, -v)
    j_ord <- j[ord]
    first <- !duplicated(j_ord)
    out[j_ord[first]] <- pmax(0, v[ord[first]])
    return(out)
  }
  if (nrow(M) == 0L) return(numeric(ncol(M)))
  pmax(0, apply(M, 2L, max))
}

#' @noRd
aggregate_prob_vec <- function(M, prob) {
  if (prob == "max") {
    col_max_prob(M)
  } else if (prob == "sum") {
    as.numeric(Matrix::colSums(M))
  } else {
    n_valid <- sum(Matrix::rowSums(M) > 0)
    if (n_valid == 0L) numeric(ncol(M)) else as.numeric(Matrix::colSums(M)) / n_valid
  }
}

#' @noRd
aggregate_prob_surface <- function(lsp, times, coords, prob, prob_min, facet_var = NULL) {
  if (is.null(facet_var)) {
    pvec <- aggregate_prob_vec(lsp, prob)
    keep <- which(pvec >= prob_min)
    if (length(keep) == 0L) return(data.frame(x = numeric(0), y = numeric(0), prob_val = numeric(0)))
    return(data.frame(
      x = coords$x[keep],
      y = coords$y[keep],
      prob_val = pvec[keep]
    ))
  }

  groups <- unique(times[[facet_var]])
  dfs <- lapply(groups, function(g) {
    rows <- which(times[[facet_var]] == g)
    pvec <- aggregate_prob_vec(lsp[rows, , drop = FALSE], prob)
    keep <- which(pvec >= prob_min)
    if (length(keep) == 0L) return(NULL)
    df <- data.frame(
      x = coords$x[keep],
      y = coords$y[keep],
      prob_val = pvec[keep],
      stringsAsFactors = FALSE
    )
    df[[facet_var]] <- g
    df
  })
  dfs <- Filter(Negate(is.null), dfs)
  if (length(dfs) == 0L) {
    df <- data.frame(x = numeric(0), y = numeric(0), prob_val = numeric(0))
    df[[facet_var]] <- times[[facet_var]][0L]
    return(df)
  }
  do.call(rbind, dfs)
}

#' @noRd
resolve_facet <- function(facet, path_df) {
  if (isFALSE(facet) || identical(facet, "none") || is.null(facet)) {
    return(NULL)
  }
  if (isTRUE(facet)) {
    if (length(unique(path_df$id)) > 1L) return("id")
    if (length(unique(path_df$seg)) > 1L) return("seg")
    return(NULL)
  }
  if (is.character(facet) && length(facet) == 1L && facet %in% c("id", "seg")) {
    return(facet)
  }
  stop("'facet' must be FALSE, TRUE, \"none\", \"id\", or \"seg\".", call. = FALSE)
}

#' @noRd
infer_cell_res <- function(coords, bg = NULL) {
  if (!is.null(bg) && inherits(bg, "SpatRaster")) {
    return(terra::res(bg))
  }
  ux <- sort(unique(coords$x))
  uy <- sort(unique(coords$y))

  dx <- NA_real_
  if (length(ux) > 1L) {
    dxs <- diff(ux)
    dxs <- dxs[dxs > (ux[length(ux)] - ux[1L]) * 1e-9]
    if (length(dxs) > 0L) dx <- min(dxs)
  }

  dy <- NA_real_
  if (length(uy) > 1L) {
    dys <- diff(uy)
    dys <- dys[dys > (uy[length(uy)] - uy[1L]) * 1e-9]
    if (length(dys) > 0L) dy <- min(dys)
  }

  if (is.na(dx) && !is.na(dy)) dx <- dy
  if (is.na(dy) && !is.na(dx)) dy <- dx
  if (is.na(dx)) {
    dx <- 1
    dy <- 1
  }
  c(dx, dy)
}

#' @noRd
prepare_obs_overlay <- function(obs, id = NULL, seg = NULL) {
  if (is.null(obs)) return(NULL)
  if (inherits(obs, "sf")) {
    xy <- sf::st_coordinates(obs)
    df <- sf::st_drop_geometry(obs)
    df$x <- xy[, 1L]
    df$y <- xy[, 2L]
  } else if (is.data.frame(obs)) {
    df <- obs
    if (!all(c("x", "y") %in% names(df))) {
      stop("'obs' data frame must contain 'x' and 'y' columns.", call. = FALSE)
    }
  } else {
    stop("'obs' must be a data.frame with 'x' and 'y' columns or an 'sf' object.", call. = FALSE)
  }

  if (!is.null(id) && "id" %in% names(df)) {
    df <- df[as.character(df$id) %in% as.character(id), , drop = FALSE]
  }
  if (!is.null(seg) && "seg" %in% names(df)) {
    df <- df[df$seg %in% seg, , drop = FALSE]
  }
  if ("id" %in% names(df)) df$id <- as.character(df$id)
  df
}

#' @noRd
validate_bg_input <- function(bg, bg_col = NULL, coords) {
  if (is.null(bg)) return(NULL)

  if (inherits(bg, "SpatRaster")) {
    if (!is.null(bg_col)) {
      if (is.character(bg_col)) {
        if (length(bg_col) != 1L || !(bg_col %in% names(bg))) {
          stop("'bg_col' ('", paste(bg_col, collapse = ", "), "') not found in 'bg' layer names.", call. = FALSE)
        }
      } else if (is.numeric(bg_col)) {
        if (length(bg_col) != 1L || bg_col < 1L || bg_col > terra::nlyr(bg)) {
          stop("'bg_col' index out of range for 'bg'.", call. = FALSE)
        }
      } else {
        stop("'bg_col' must be a single layer name or index.", call. = FALSE)
      }
      r <- bg[[bg_col]]
    } else if (terra::nlyr(bg) > 1L) {
      message("Using the first layer of 'bg' ('", names(bg)[1L], "').")
      r <- bg[[1L]]
    } else {
      r <- bg
    }
    return(list(type = "raster", raster = r, name = names(r)[1L]))
  }

  if (is.data.frame(bg)) {
    key_cols <- c("cell", "cellx", "x", "y")
    cand_cols <- setdiff(names(bg), key_cols)
    if (!is.null(bg_col)) {
      if (!is.character(bg_col) || length(bg_col) != 1L || !(bg_col %in% names(bg))) {
        stop("'bg_col' ('", paste(bg_col, collapse = ", "), "') not found in 'bg'.", call. = FALSE)
      }
      col_use <- bg_col
    } else if ("ud" %in% cand_cols) {
      col_use <- "ud"
    } else if (length(cand_cols) == 1L) {
      col_use <- cand_cols[1L]
    } else if (length(cand_cols) > 1L) {
      message("Using column '", cand_cols[1L], "' from 'bg'.")
      col_use <- cand_cols[1L]
    } else {
      stop("No value column found in 'bg'.", call. = FALSE)
    }

    if ("cellx" %in% names(bg) && "cellx" %in% names(coords)) {
      m <- match(bg$cellx, coords$cellx)
      keep <- !is.na(m)
      df <- data.frame(x = coords$x[m[keep]], y = coords$y[m[keep]], val = bg[[col_use]][keep])
    } else if ("cell" %in% names(bg) && "cell" %in% names(coords)) {
      m <- match(bg$cell, coords$cell)
      keep <- !is.na(m)
      df <- data.frame(x = coords$x[m[keep]], y = coords$y[m[keep]], val = bg[[col_use]][keep])
    } else if (all(c("x", "y") %in% names(bg))) {
      df <- data.frame(x = bg$x, y = bg$y, val = bg[[col_use]])
    } else if (nrow(bg) == nrow(coords)) {
      df <- data.frame(x = coords$x, y = coords$y, val = bg[[col_use]])
    } else {
      stop(
        "'bg' data frame must contain 'cellx', 'cell', or ('x', 'y') columns, ",
        "or have one row per admissible cell (", nrow(coords), ").",
        call. = FALSE
      )
    }
    return(list(type = "tile", df = df, name = col_use))
  }

  if (is.numeric(bg)) {
    if (length(bg) != nrow(coords)) {
      stop(
        "Numeric 'bg' must have length equal to the number of admissible cells (",
        nrow(coords), "), not ", length(bg), ".",
        call. = FALSE
      )
    }
    df <- data.frame(x = coords$x, y = coords$y, val = as.numeric(bg))
    return(list(type = "tile", df = df, name = "Value"))
  }

  stop(
    "'bg' must be a terra::SpatRaster, a data frame (such as from get_lim_ud()), ",
    "or a numeric vector of cell values.",
    call. = FALSE
  )
}

#' @noRd
build_bg_df <- function(bg_spec, xlim, ylim, dx, dy, bg_trans = "identity", bg_trans_name = NULL) {
  if (bg_spec$type == "raster") {
    bg_use <- bg_spec$raster
    if (!is.null(xlim) && !is.null(ylim)) {
      crop_ext <- terra::ext(xlim[1L] - dx, xlim[2L] + dx, ylim[1L] - dy, ylim[2L] + dy)
      bg_use <- tryCatch(
        terra::crop(bg_use, crop_ext, snap = "out"),
        error = function(e) bg_use
      )
    }
    bg_df <- terra::as.data.frame(bg_use, xy = TRUE, na.rm = FALSE)
    bg_name <- names(bg_df)[3L]
    names(bg_df)[3L] <- "val"
  } else {
    bg_df <- bg_spec$df
    bg_name <- bg_spec$name
    if (!is.null(xlim) && !is.null(ylim)) {
      in_box <- bg_df$x >= (xlim[1L] - dx) & bg_df$x <= (xlim[2L] + dx) &
        bg_df$y >= (ylim[1L] - dy) & bg_df$y <= (ylim[2L] + dy)
      bg_df <- bg_df[in_box, , drop = FALSE]
    }
  }

  base_label <- if (identical(bg_name, "ud")) "UD" else bg_name
  tr <- apply_surface_transform(bg_df$val, base_label, bg_trans, bg_trans_name)
  bg_df$val <- tr$val

  list(df = bg_df, label = tr$label, scale_trans = tr$scale_trans)
}

#' @noRd
select_path_points <- function(path_valid, show_points, max_auto = 100L) {
  if (nrow(path_valid) == 0L || show_points == "none") {
    return(path_valid[0L, , drop = FALSE])
  }
  if (show_points == "all") {
    return(path_valid)
  }
  if (show_points == "obs") {
    return(path_valid[path_valid$type == "o", , drop = FALSE])
  }
  # show_points == "auto"
  if (nrow(path_valid) <= max_auto) {
    return(path_valid)
  }
  obs_rows <- path_valid[path_valid$type == "o", , drop = FALSE]
  if (nrow(obs_rows) > 0L && nrow(obs_rows) <= max_auto) {
    return(obs_rows)
  }
  path_valid[0L, , drop = FALSE]
}
