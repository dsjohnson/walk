#' @title Find Clip Value
#' @param f Fraction of time unit in processed telemetry data (must be \code{> 0}).
#' @param prob Cumulative probability of residency time (strictly between 0 and 1).
#' @param upper Optional maximum value for the clip value (default \code{Inf} for uncapped,
#' or a positive upper bound).
#' @description
#' Computes the clipping rate \code{lambda} for the CTMC rate matrix \code{Q} such that
#' \code{Prob(residency in a cell < f) = prob}, i.e. \code{lambda = -log(1 - prob) / f},
#' capped at \code{upper}.
#' @export
find_clip <- function(f, prob = 0.9, upper = Inf) {
  if (!is.numeric(f) || any(is.na(f)) || any(f <= 0)) {
    stop("'f' must be positive numeric.", call. = FALSE)
  }
  if (!is.numeric(prob) || any(is.na(prob)) || any(prob <= 0 | prob >= 1)) {
    stop("'prob' must be strictly between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(upper) || length(upper) != 1L || is.na(upper) || upper <= 0) {
    stop("'upper' must be a single positive number (or Inf).", call. = FALSE)
  }
  pmin(-log(1 - prob) / f, upper)
}
 