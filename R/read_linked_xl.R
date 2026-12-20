#' Read Excel XLSX file with links to CSVs
#' 
#' Read Excel XLSX file with links to CSVs written by \code{write_linked_xl}.
#' 
#' @param file.path Path to the XLSX file.
#' @return Data frame.
#' @export

read_linked_xl <- function(file.path){
  if (!requireNamespace("readxl", quietly = TRUE)){
    stop("Install 'readxl' package.", call. = FALSE)
  }
  if (!requireNamespace("tidyxl", quietly = TRUE)){
    stop("Install 'tidyxl' package.", call. = FALSE)
  }
  
  df1 <- suppressMessages(readxl::read_xlsx(path=file.path))[,-1]
  df1 <- as.data.frame(df1)
  
  df2 <- tidyxl::xlsx_cells(path=file.path)
  # row 1 is the header
  df2 <- df2[df2$col == 1 & df2$row > 1,]
  df2 <- df2[order(df2$row),]
  # 2nd argument of HYPERLINK("url","value"), where quotes inside of an argument are doubled
  link.regex <- '^=?HYPERLINK\\("(?:[^"]|"")*"\\s*,\\s*"((?:[^"]|"")*)"\\)$'
  is.link <- grepl(link.regex, df2$formula, perl=TRUE)
  pwy.nms <- df2$character
  pwy.nms[is.link] <- gsub('""', '"', sub(link.regex, "\\1", df2$formula[is.link], perl=TRUE), fixed=TRUE)
  rownames(df1) <- pwy.nms
  return(df1)
}