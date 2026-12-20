#' Write Excel XLSX file with links to CSVs
#' 
#' Create directory and write CSV files with stats from \code{feat.tab} per pathway, and write an Excel XLSX file 
#' using package \code{writexl} that links to the CSVs. If the directory already exists, then its Excel file and the CSV files 
#' in its "pathways" folder are replaced, and its other files are kept.
#' 
#' @param pwy.tab A table of pathway results.
#' @inheritParams prop_changed
#' @inheritParams roast_contrasts
#' @return Invisibly, the data frame that's written to Excel.

write_linked_xl <- function(pwy.tab, feat.lst, feat.tab, name, pwy.nchar=199){
  stopifnot(!is.null(name), nrow(pwy.tab) > 0, !is.null(feat.lst), !is.null(names(feat.lst)), nrow(feat.tab) > 0,
            rownames(pwy.tab) %in% names(feat.lst))
  
  feat.lst <- feat.lst[rownames(pwy.tab)]
  tx <- xl_pwys(pwy.tab=pwy.tab, pwy.nchar=pwy.nchar)
  names(feat.lst) <- rownames(tx)
  
  # get tables before changing any files, in case of an error
  stat.lst <- lapply(feat.lst, FUN=function(feats) order_by_p(feat.tab[feats,, drop=FALSE]))
  
  pwy.dir <- file.path(name, "pathways")
  xl.path <- file.path(name, paste0(basename(name), ".xlsx"))
  dir.create(pwy.dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(pwy.dir)) stop("Cannot create folder '", pwy.dir, "'.", call. = FALSE)
  
  # shorten filenames if the system can't write their full path
  max.nchar <- max_filename_nchar(pwy.dir, nms=paste0(rownames(tx), ".csv")) - nchar(".csv")
  if (max(nchar(rownames(tx))) > max.nchar){
    tx <- xl_pwys(pwy.tab=pwy.tab, pwy.nchar=max.nchar)
    names(stat.lst) <- rownames(tx)
  }
  
  # only remove files that this function writes. unlink doesn't give an error if a file is open in another program.
  if (file.exists(xl.path)){
    unlink(xl.path)
    if (file.exists(xl.path)) stop("Cannot replace '", xl.path, "'; is it open?", call. = FALSE)
  }
  old.csvs <- list.files(pwy.dir, pattern="\\.csv$", full.names=TRUE, ignore.case=TRUE)
  if (length(old.csvs) > 0) unlink(old.csvs)
  
  for (pwy in rownames(tx)){
    utils::write.csv(stat.lst[[pwy]], file.path(pwy.dir, paste0(pwy, ".csv")))
  }
  writexl::write_xlsx(x=tx, path = xl.path)
  
  return(invisible(tx))
}

#' Order rows by p-values
#'
#' Order rows by \code{\link{combine_pvalues}}, ignoring p-value columns whose values are all missing.
#'
#' @param tab Matrix-like object, which might have p-value columns.
#' @return \code{tab} with its rows ordered, if it has p-values.
#' @noRd

order_by_p <- function(tab){
  if (!any(grepl(pattern="(\\.|^)(p|PValue)$", x=colnames(tab)))) return(tab)
  p.ind <- grep(pattern="(\\.|^)(p|PValue)$", x=colnames(tab), ignore.case=TRUE)
  p.ind <- p.ind[colSums(!is.na(tab[, p.ind, drop=FALSE])) > 0]
  if (length(p.ind) == 0) return(tab)
  tab[order(combine_pvalues(tab, p.cols=p.ind)),, drop=FALSE]
}

#' Longest filename that can be written in a folder
#'
#' Windows limits the length of a file's full path, unless long paths are enabled, so try to create a file whose name is as long 
#' as the longest name.
#'
#' @param path Folder that exists.
#' @param nms Filenames to be written to \code{path}.
#' @return Number of characters.
#' @noRd

max_filename_nchar <- function(path, nms){
  can_write <- function(nc){
    ff <- file.path(path, strrep("x", nc))
    # don't touch a file that's already there
    if (file.exists(ff)) return(TRUE)
    ok <- suppressWarnings(file.create(ff))
    if (ok) unlink(ff)
    ok
  }
  longest <- max(nchar(nms))
  if (can_write(longest)) return(longest)
  # 259 characters is the Windows limit for a path
  nc <- min(longest - 1, 259 - nchar(normalizePath(path)) - 1)
  # need some characters to tell names apart
  if (nc < 20 || !can_write(nc)){
    stop("The path of folder '", path, "' is too long to write files in it.", call. = FALSE)
  }
  nc
}
