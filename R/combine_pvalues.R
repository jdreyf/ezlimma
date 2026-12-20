#' Combine p-values of a feature over multiple p-value columns of an object
#' 
#' Combine p-values of a feature over multiple p-value columns of an object. If \code{alternative!="two.sided"},
#' uses the direction of \code{stat.cols} to transform \code{p.cols} into one-sided p-values; this assumes that
#' these p-values were originally calculated from two-sided tests, as is done in \pkg{limma}.
#' 
#' @param tab Matrix-like object with statistical columns, some containing p-values.
#' @param p.cols Indices or \code{\link{regexp}} with column names or column names suffix of numeric p-value columns.
#' @param stat.cols Indices or \code{\link{regexp}} with column names or column names suffix with numeric signed 
#' statistics, or with \code{"Up", "Down"} values.
#' @param only.p Logical; should only combined p-values be returned? If not, returns matrix with z-scores and FDRs also.
#' @param alternative Direction of change: \code{"two.sided"}; \code{"greater"} or \code{"less"}, or their synonyms  
#' \code{"Up"} or \code{"Down"}.
#' @details Z-transform method is used to combine p-values across rows, similarly to using unweighted 
#' \code{method="z.transform"} in \code{survcomp::combine.test}, except this function slightly adjusts
#' p-values of zero or one to avoid generating z-scores of infinite magnitude. P-values of zero are replaced by 1e-15, or by 
#' half of the smallest positive p-value if that's smaller. \code{NA}s are omitted, so each row is 
#' combined over its non-missing p-values.
#'
#' \code{stat.cols} are ignored if \code{alternative} is \code{"two.sided"}. Otherwise, they are paired with \code{p.cols} by 
#' the prefix of their column names, e.g. \code{"AvsB.p"} and \code{"AvsB.logFC"}. They are paired by order if all are given as 
#' indices or if none of their prefixes match. If a statistic is missing, its one-sided p-value is missing.
#' @return Vector of p-values.
#' @examples
#'  tab <- data.frame(foo.p=(1:9)/9, bar.p=(9:1)/9)
#'  combine_pvalues(tab)
#' @export

combine_pvalues <- function(tab, p.cols="p|PValue", stat.cols="logFC|slope|cor|rho|Direction", only.p=TRUE,
                            alternative=c("two.sided", "greater", "less", "Up", "Down")){
  
  stopifnot(ncol(tab) >= 1, nrow(tab) >= 1, !is.null(colnames(tab)))
  alternative <- match.arg(alternative)
  p.colnms <- grep_cols(tab, p.cols=p.cols)
  tab.p <- as.matrix(tab[, p.colnms, drop=FALSE])
  if (!is.numeric(tab.p)) stop("Some p-value columns of tab are not numeric.")
  if (any(tab.p == 0, na.rm = TRUE)){
    pos.p <- tab.p[which(tab.p > 0)]
    # a p-value of zero, e.g. from limma, is smaller than can be represented, so replace it with a very small number that's
    # also smaller than all positive p-values
    small.p <- 10**(-15)
    if (length(pos.p) > 0){
      half.min <- min(pos.p)/2
      small.p <- min(small.p, half.min)
      # half.min can underflow to zero
      if (small.p == 0) small.p <- min(pos.p)
    }
    warning("p-values should not be zero; these have been converted to ", small.p, ".", call. = FALSE)
    wh <- which(tab.p == 0)
    tab.p[wh] <- small.p
  }
  
  if (alternative != "two.sided"){
    stat.colnms <- pair_stat_cols(p.colnms=p.colnms, stat.colnms=grep_cols(tab, stat.cols=stat.cols), 
                                  p.cols=p.cols, stat.cols=stat.cols)
    # use p-values where zeros have been replaced
    tab[, p.colnms] <- tab.p
    # give indices, since names would be treated as regexp, e.g. "p" also matches "x.p"
    for (col.ind in seq_along(p.colnms)){
      tab.p[, col.ind] <- two2one_tailed(tab, stat.cols=match(stat.colnms[col.ind], colnames(tab)), 
                                         p.cols=match(p.colnms[col.ind], colnames(tab)),
                                         alternative=alternative)
    }
    if (all(is.na(tab.p))) stop("P-values, after accounting for stats, must not be all NA.")
    # halving the smallest positive number gives zero, whose z-score is infinite
    tab.p[which(tab.p == 0)] <- 2**(-1074)
  }

  # account for p-values = 1 after account for alternative
  # largest x st 1-10**-x prints as less than one is x=6
  large.p <- 1 - 10**-15
  if (any(tab.p > large.p, na.rm = TRUE)){
    # p-values can be one in discrete settings
    # message("p-values of one have been converted to ", large.p, ".", call. = FALSE)
    wh <- which(tab.p > large.p)
    tab.p[wh] <- large.p
  }
  
  tab.z <- stats::qnorm(tab.p, lower.tail = FALSE)
  # account for NAs
  combz.v <- apply(tab.z, MARGIN=1, FUN=function(zv){
    zv.nona <- zv[!is.na(zv)]
    if (length(zv.nona) == 0) return(NA_real_)
    sum(zv.nona)/sqrt(length(zv.nona))
  })
  combp.v <- stats::pnorm(combz.v, lower.tail = FALSE)
  if (!only.p){
    return(cbind(z=combz.v, p=combp.v, FDR=stats::p.adjust(combp.v, method = "BH")))
  } else {
    return(combp.v)
  }
}