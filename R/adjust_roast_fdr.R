#' Adjust rotation test p-values with any method
#'
#' \code{\link[limma:roast]{mroast}} and \code{\link[limma:roast]{fry}} always apply the Benjamini-Hochberg method, so
#' replace their FDR columns when another method is requested.
#'
#' @param roast.res Data frame from \code{mroast} or \code{fry}.
#' @inheritParams roast_contrasts
#' @return \code{roast.res} whose FDR columns are adjusted with \code{adjust.method}.
#' @noRd

adjust_roast_fdr <- function(roast.res, adjust.method){
  # keep limma's values for BH, since mroast calculates these from mid-p-values
  if (adjust.method %in% c("BH", "fdr")) return(roast.res)
  p2fdr <- c(PValue="FDR", PValue.Mixed="FDR.Mixed")
  for (p.nm in names(p2fdr)){
    # fry doesn't return FDRs when there's only one gene set
    if (all(c(p.nm, p2fdr[[p.nm]]) %in% colnames(roast.res))){
      roast.res[, p2fdr[[p.nm]]] <- stats::p.adjust(roast.res[, p.nm], method=adjust.method)
    }
  }
  roast.res
}
