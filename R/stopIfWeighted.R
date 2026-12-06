

#' Stop on weights
#'
#' The pairwise procedures compute their means and the MSE unweighted. A
#' weighted fit would be analysed as if unweighted, and a `weights` argument
#' given to a generic would end up unused in `...` of a method: the formula
#' and default methods fit their own model and drop it silently. The generics
#' therefore call `.stopIfWeighted(NULL, ...)` before dispatch, the methods
#' for fitted models `.stopIfWeighted(x)`. Unit weights are accepted.
#'
#' @keywords internal
#' @noRd
.stopIfWeighted <- function(fit = NULL, ...) {

  w <- if (is.null(fit)) NULL else stats::weights(fit)

  if ("weights" %in% ...names() ||
      (!is.null(w) && any(w != 1)))
    stop("weighted models are not supported", call. = FALSE)

  invisible(NULL)
}
