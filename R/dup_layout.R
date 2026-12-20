#' Layout of duplicate probes that \code{lmFit} uses
#'
#' Find the number and spacing of duplicate probes as \code{\link[limma]{lmFit}} does: use the arguments if these are
#' given, then \code{object$printer}, then one. \code{lmFit} ignores duplicates if \code{block} is given.
#'
#' @inheritParams limma_contrasts
#' @return List with elements \code{ndups} and \code{spacing}.
#' @noRd

dup_layout <- function(object, ndups=NULL, spacing=NULL, block=NULL){
  if (!is.null(block)) return(list(ndups=1, spacing=1))
  printer <- if (is.data.frame(object)) NULL else limma::getEAWP(object)$printer
  if (is.null(ndups)) ndups <- printer$ndups
  if (is.null(ndups)) ndups <- 1
  if (is.null(spacing)) spacing <- printer$spacing
  if (is.null(spacing)) spacing <- 1
  list(ndups=ndups, spacing=spacing)
}

#' Name the rows of \code{lmFit} coefficients
#'
#' \code{\link[limma]{lmFit}} loses the row names if there's only one feature or if there are duplicate probes.
#'
#' @param fit Object from \code{lmFit}.
#' @param dups List from \code{dup_layout}.
#' @inheritParams limma_contrasts
#' @return \code{fit} with row names in \code{fit$coefficients}.
#' @noRd

name_fit_rows <- function(fit, object, dups){
  rnms <- rownames(object)
  if (dups$ndups >= 2) rnms <- limma::uniquegenelist(rnms, ndups=dups$ndups, spacing=dups$spacing)
  rownames(fit$coefficients) <- rnms
  fit
}
