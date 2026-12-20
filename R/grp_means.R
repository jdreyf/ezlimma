#' Calculate group means per feature
#' 
#' Calculate group means per feature (e.g. per gene), accounting for possible intra-sample duplication.
#' 
#' @param args.lst List of arguments to be used in \code{do.call(limma::lmFit, args.list)}. It is only checked
#' for \code{ndups}, \code{spacing}, and \code{block}, which could be \code{NULL}.
#' @inheritParams limma_contrasts
#' @return Matrix of features (e.g. genes) by groups of means of object with column names ending in \code{.avg}.

# no need to export
# this is tested as part of limma_contrasts
grp_means <- function(object, grp, args.lst=list()){
  mtrx <- limma::getEAWP(object)$exprs
  stopifnot(ncol(mtrx)>1, ncol(mtrx)==length(grp), !is.null(dimnames(mtrx)), is.list(args.lst))
  dups <- dup_layout(object=object, ndups=args.lst$ndups, spacing=args.lst$spacing, block=args.lst$block)
  ndups <- dups$ndups
  spacing <- dups$spacing
  stopifnot(is.numeric(ndups), ndups>=1, is.numeric(spacing), spacing>=1)
  
  if (ndups >= 2){
    rnms <- limma::uniquegenelist(rownames(mtrx), ndups = ndups, spacing = spacing)
    mtrx <- limma::unwrapdups(M=mtrx, ndups=ndups, spacing=spacing)
    rownames(mtrx) <- rnms
    grp <- rep(x=grp, each=ndups)
  }
  grp <- as.factor(grp)
  # apply returns a vector instead of a matrix if there is only one group
  grp.means <- t(matrix(apply(X=mtrx, MARGIN=1, FUN=function(v) tapply(X=v, INDEX=grp, FUN=mean, na.rm=TRUE)), 
                        nrow=nlevels(grp), dimnames=list(paste(levels(grp), "avg", sep="."), rownames(mtrx))))
  
  grp.means
}