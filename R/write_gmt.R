#' Write gene set file with GMT extension from a list
#' 
#' Write Gene Matrix Transposed (gmt) file from a list. The first column of
#' the GMT are gene set names, the second are descriptions, then are genes.
#' 
#' @param gmt.lst List of gene sets. Each element has a gene set \code{name}, \code{description}, and \code{genes}.
#' @param file.gmt Name of the GMT file to write to, e.g. \code{"sets.gmt"}. It is replaced if it already exists.
#' @return Invisibly, \code{gmt.lst}.
#' @details This function was adapted from \code{gmtlist2file} in the \pkg{cogena} package.

# returns data input, as per https://style.tidyverse.org/functions.html#return
write_gmt <- function(gmt.lst, file.gmt){
  stopifnot(length(gmt.lst) > 0, is.list(gmt.lst))
  
  gmt.lines <- vapply(gmt.lst, FUN=function(pwy){
    # need a description, since otherwise the first gene would be read as the description
    description <- if (length(pwy$description) == 0) NA else pwy$description
    paste(c(pwy$name, description, pwy$genes), collapse="\t")
  }, FUN.VALUE = character(1))
  writeLines(gmt.lines, con=file.gmt)
  return(invisible(gmt.lst))
}
