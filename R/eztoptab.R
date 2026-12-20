#' Wrapper for limma topTable function
#' 
#' Wrapper for \pkg{limma} \code{\link[limma]{topTable}} function that subsets and changes colnames
#' 
#' @param fit Object of class \code{MArrayLM} as produced by \code{\link[limma]{lmFit}} then \code{\link[limma]{eBayes}}.
#' @param coef Column index or column name specifying which coefficient or contrast of the linear model to test. 
#' If \code{length(coef)>1}, an F-test will be performed, and \code{logFC} & \code{FC} will not be returned.
#' @inheritParams limma_contrasts
#' @inheritParams limma_cor
#' @return Data frame.
#' @details If \code{length(coef)>=2}, \code{"z"}, \code{"t"}, \code{"SE"}, \code{"CI.L"}, \code{"CI.R"}, and \code{"B"} will not be returned.
#' @seealso \code{\link[limma]{topTable}}.

# sort by p
# assume that if "logFC" in cols, then want "FC"
# limma_contrasts tests one coef at a time
eztoptab <- function(fit, cols=c("P.Value", "adj.P.Val", "logFC"), adjust.method="BH", prefix=NULL, coef=NULL){
  if (is.null(adjust.method)) adjust.method <- "BH"
  stopifnot(length(cols)>=1, cols %in% c("CI.L", "CI.R", "AveExpr", "z", "t", "F", "P.Value", "adj.P.Val", "B", "logFC", "SE"))
  confint.bool <- ifelse(any(c("CI.L", "CI.R") %in% cols), yes = TRUE, no = FALSE)
  # unmoderated fits don't have the components that topTable needs for confidence intervals
  if (confint.bool && is.null(fit$s2.post)){
    fit$s2.post <- fit$sigma^2
    fit$df.total <- fit$df.residual
  }
  
  if (!is.null(coef) && length(coef)>=2){
    # topTable tests all coefficients using F-test if at least 2 of them
    tt <- limma::topTable(fit, number=Inf, adjust.method=adjust.method, coef=coef, confint = confint.bool)
    # these are per coefficient, so are not defined for an F-test
    cols <- setdiff(cols, c("logFC", "t", "z", "SE", "CI.L", "CI.R", "B"))
  } else {
    tt <- limma::topTable(fit, number=Inf, sort.by="P", adjust.method=adjust.method, coef=coef, confint = confint.bool)
    if ("z" %in% cols){
      tt <- add_zcols(tt, p.suffix = "P.Value")
    }
    # tt has no logFC if it's from an F-test
    if ("SE" %in% cols && "logFC" %in% colnames(tt)){
      # can't use logFC/t, since t from limma::treat() isn't relative to a logFC of zero
      coef.ind <- coef
      if (is.null(coef.ind)){
        # topTable tests the last coefficient for treat(), or else the only one that isn't the intercept
        coef.ind <- seq_len(ncol(fit$coefficients))
        if (is.null(fit$treat.lfc)) coef.ind <- coef.ind[!(colnames(fit$coefficients) %in% "(Intercept)") | length(coef.ind) == 1]
        coef.ind <- max(coef.ind)
      }
      # unmoderated fits don't have s2.post
      s2 <- if (is.null(fit$s2.post)) fit$sigma^2 else fit$s2.post
      se <- as.matrix(fit$stdev.unscaled)[, coef.ind] * sqrt(s2)
      # topTable names rows by index if there aren't unique row names
      rnms <- rownames(fit$coefficients)
      if (is.null(rnms) || anyDuplicated(rnms)) rnms <- seq_along(se)
      tt$SE <- unname(se[match(rownames(tt), rnms)])
    }
  }
  
  missing.cols <- setdiff(cols, colnames(tt))
  if (length(missing.cols) > 0){
    stop("These cols are not available for this test: ", paste(missing.cols, collapse=", "), ".", 
         if ("B" %in% missing.cols) " B needs moderated statistics without treat.lfc.", call. = FALSE)
  }
  
  # FC
  if ("logFC" %in% cols){
    tt$FC <- logfc2fc(tt$logFC)
    cols <- c(cols, "FC")
  }
  
  tt <- tt[, cols, drop=FALSE]
  colnames(tt) <- sub("P.Value", "p", colnames(tt))
  
  # p.adjust says fdr is alias for BH
  if (adjust.method %in% c("BH", "fdr")){
    colnames(tt) <- sub("adj\\.P\\.Val", "FDR", colnames(tt))
  } else {
    colnames(tt) <- sub("adj\\.P\\.Val", adjust.method, colnames(tt))
  } 
  if (!is.null(prefix)){ colnames(tt) <- paste(prefix, colnames(tt), sep=".") }
  return(tt)
}