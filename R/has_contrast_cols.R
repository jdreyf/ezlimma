#' Does a feature table have columns for each contrast?
#'
#' Contrast names can contain ".", and \code{\link{limma_contrasts}} removes spaces from contrast names.
#'
#' @param contr.nms Names of contrasts.
#' @param tab.nms Column names of feature table, e.g. \code{"AvsB.logFC"}.
#' @return Logical vector with one element per contrast.
#' @noRd

has_contrast_cols <- function(contr.nms, tab.nms){
  vapply(contr.nms, FUN=function(nm){
    any(vapply(unique(c(nm, gsub(" ", "", nm))), FUN=function(nm2){
      any(tab.nms == nm2 | startsWith(tab.nms, paste0(nm2, ".")))
    }, FUN.VALUE=logical(1)))
  }, FUN.VALUE=logical(1))
}
