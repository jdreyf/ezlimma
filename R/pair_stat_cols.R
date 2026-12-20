#' Pair stat columns with p-value columns
#'
#' Order the stat columns to match the p-value columns using the prefixes of their names, e.g. \code{"A"} in
#' \code{"A.p"} and \code{"A.logFC"}. If the prefixes don't identify the pairs or if all columns are given as indices, 
#' then columns are paired by their order.
#'
#' @param p.colnms,stat.colnms Column names returned by \code{grep_cols}.
#' @inheritParams two2one_tailed
#' @return \code{stat.colnms} in the order of \code{p.colnms}.
#' @noRd

pair_stat_cols <- function(p.colnms, stat.colnms, p.cols, stat.cols){
  if (length(p.colnms) != length(stat.colnms)) stop("Lengths of p columns and stat columns must match.", call. = FALSE)
  if (length(p.colnms) == 1 || (is.numeric(p.cols) && is.numeric(stat.cols))) return(stat.colnms)
  
  rm_suffix <- function(nms, cols){
    if (is.numeric(cols)) return(sub("(\\.|^)[^.]*$", "", nms))
    sub(paste0("(\\.|^)(", cols, ")$"), "", nms, ignore.case=TRUE)
  }
  # the suffixes might be complete column names, e.g. p.cols="A.p|B.p", so then use what's before the last "."
  prefix.lst <- list(list(p=rm_suffix(p.colnms, p.cols), stat=rm_suffix(stat.colnms, stat.cols)),
                     list(p=rm_suffix(p.colnms, 1), stat=rm_suffix(stat.colnms, 1)))
  for (pre in prefix.lst){
    if (!anyDuplicated(pre$p) && !anyDuplicated(pre$stat)){
      if (setequal(pre$p, pre$stat)) return(stat.colnms[match(pre$p, pre$stat)])
      if (any(pre$p %in% pre$stat)){
        stop("These p columns have no stat column with the same prefix: ", 
             paste(p.colnms[!(pre$p %in% pre$stat)], collapse=", "), ".", call. = FALSE)
      }
    }
  }
  stat.colnms
}
