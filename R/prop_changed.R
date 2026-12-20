#' Calculate proportion of changed features per pathway
#' 
#' Calculate proportion of features up & down at p=0.05 per pathway. Features with missing statistics or p-values are ignored.
#' 
#' @param feat.tab Table of feature (e.g. gene) statistics.
#' @param feat.lst Named list, with each element containing names or indices of rows of \code{feat.tab}.
#' @param stat.col Column name or column index with signed statistics.
#' @param p.col Column name or column index with p-values.

prop_changed <- function(feat.tab, feat.lst, stat.col=1, p.col=2){
  p.range <- feat.tab[!is.na(feat.tab[,p.col]), p.col]
  stopifnot(p.range>=0, p.range<=1, ncol(feat.tab) > 1, nrow(feat.tab) > 1)
  prop.tab <- t(sapply(feat.lst, FUN=function(x){
    pv <- feat.tab[x, p.col]
    stat <- feat.tab[x, stat.col]
    ok <- !is.na(pv) & !is.na(stat)
    if (!any(ok)) return(c(PropUpP05=NA, PropDownP05=NA))
    prop.up <- mean(pv[ok] <= 0.05 & stat[ok] > 0)
    prop.down <- mean(pv[ok] <= 0.05 & stat[ok] < 0)
    return(c(PropUpP05=prop.up, PropDownP05=prop.down))
  }))
  return(prop.tab)
}