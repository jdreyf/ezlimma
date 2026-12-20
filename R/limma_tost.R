#' Two one-sided test procedure with \pkg{limma} for statistical equivalence test
#' 
#' Two one-sided test procedure with \pkg{limma} for statistical equivalence test of one contrast.
#' 
#' @param tost.lfc Numeric; smallest logFC that could be of interest.
#' @inheritParams limma_contrasts
#' 
#' @details \code{length(contrast.v)} must be 1. This function is based on \code{\link{limma_contrasts}}, so see there
#' for more details.
#' @seealso \code{\link{limma_contrasts}}.
#' @export

limma_tost <- function(object, grp=NULL, contrast.v, tost.lfc, design=NULL, weights=NA, trend=FALSE, block=NULL, 
                       correlation=NULL, adjust.method="BH", add.means=!is.null(grp), check.names=TRUE){
  
  stopifnot(all(is.na(weights)) || is.null(weights) || 
              (!is.null(dim(weights)) && all(dim(weights)==dim(object))) || length(weights)==nrow(object) || 
              length(weights)==ncol(object), length(contrast.v)==1, tost.lfc>0)
  if (is.vector(object)) stop("'object' must be a matrix-like object; you can coerce it to one with 'as.matrix()'")
  if (is.null(design) || add.means){
    stopifnot(ncol(object)==length(grp))
    if (check.names){ stopifnot(colnames(object)==names(grp)) }
  }
  if (any(duplicated(rownames(object)))) stop("object cannot have duplicated rownames.")
  if (any(rownames(object)=="")) stop("object cannot have an empty rowname ''.")
  
  if (is.null(design)){
    design <- stats::model.matrix(~0+grp)
    colnames(design) <- sub("grp", "", colnames(design), fixed=TRUE)
  }
  
  if (is.null(adjust.method)) adjust.method <- "BH"
  # given weights have length > 1, whereas lmFit uses object$weights if weights is NULL or missing
  if (length(weights) > 1){
    if (!is.matrix(object) && !is.null(object$weights)){ warning("object$weights are being ignored") }
    fit <- limma::lmFit(object, design=design, block = block, correlation = correlation, weights=weights)
  } else {
    fit <- limma::lmFit(object, design=design, block = block, correlation = correlation)
  }
  
  fit <- name_fit_rows(fit, object=object, dups=dup_layout(object=object, block=block))
  
  contr.mat <- limma::makeContrasts(contrasts=contrast.v, levels=design)
  fit2 <- limma::contrasts.fit(fit, contr.mat)
  
  fit2 <- ezebayes(fit2, moderated = TRUE, trend=trend)

  # limma ignores names of contrast.v when it's given as vector
  if (!is.null(names(contrast.v)) && any(colnames(fit2$contrasts) != names(contrast.v))){
    stopifnot(colnames(fit2$contrasts)==contrast.v)
    colnames(fit2$contrasts) <- names(contrast.v)
  }
  
  # tost
  stopifnot(ncol(fit2$coefficients)==1)
  acoef <- abs(fit2$coefficients)
  se <- as.matrix(fit2$stdev.unscaled) * sqrt(fit2$s2.post)
  tstat.right <- (acoef - tost.lfc)/se
  # equivalent to ptost=max(p1, p2) from TOSTER::TOSTtwo.raw & identical expression from equivalence::tost
  pv <- stats::pt(tstat.right, df=fit2$df.total, lower.tail=TRUE)
  qv <- stats::p.adjust(pv, method=adjust.method)
  mtt <- cbind(fit2$coefficients, tstat.right, pv, qv)
  # change FDR to appropriate adjustment name if user doesn't use FDR
  adj.nm <- ifelse(adjust.method %in% c("BH", "fdr"), yes="FDR", no=adjust.method)
  colnames(mtt) <- paste0(names(contrast.v), "_tost.", c("logFC", "t", "p", adj.nm))
  mtt <- mtt[order(mtt[,2]),, drop=FALSE]
  
  # cbind grp means
  if (add.means){
    grp.means <- grp_means(object=object, grp=grp, args.lst=list(block=block))
    mtt <- cbind(grp.means[rownames(mtt),,drop=FALSE], mtt)
  }
  return(mtt)
}