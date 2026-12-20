#' Subset sample weights
#'
#' Subset weights to some samples. Feature weights, i.e. a vector that's not per sample, \code{NULL}, and \code{NA} are 
#' returned unchanged.
#' @param weights \code{NA}, \code{NULL}, a vector of sample or feature weights, or a matrix of weights.
#' @param idx Integer indices of samples to keep.
#' @param nsamp Number of samples before subsetting.
#' @return Weights for the samples in \code{idx}.
#' @noRd

subset_sample_weights <- function(weights, idx, nsamp){
  # NA & NULL have length <= 1
  if (length(weights) <= 1) return(weights)
  if (!is.null(dim(weights))) return(weights[, idx, drop=FALSE])
  if (length(weights) == nsamp) return(weights[idx])
  weights
}
