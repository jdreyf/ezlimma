#' Alter names to valid filenames
#'
#' Alter names to be valid filenames in both Linux and Windows, and ensure they are unique. Improper characters 
#' are replaced with "_". Filenames are limited to 199 characters for Windows. Names that are the same after this are made 
#' unique by adding "_" or, if they're at the limit, by ending in "_2", "_3", etc.
#'
#' @param nm Character vector of names.
#' @param nm.nchar Numeric maximum number of characters allowed in \code{nm}.
#' @param ignore.case Logical; should names that differ only by case be treated as duplicates? Windows treats these as 
#' the same file.
#' @export

clean_filenames <- function(nm, nm.nchar=199, ignore.case=FALSE){
  stopifnot(is.numeric(nm.nchar), length(nm.nchar)==1, nm.nchar >= 1, is.logical(ignore.case), !is.na(ignore.case))
  fold <- if (ignore.case) tolower else identity
  # https://stackoverflow.com/questions/1976007/what-characters-are-forbidden-in-windows-and-linux-directory-names
  # safe characters
  nm <- gsub("[^[:alnum:]\\.]", "_", nm)
  # can't end in " " or "."
  nm <- gsub("\\.$", "_", nm)
  unsafe <- c("CON", "PRN", "AUX", "NUL",
              "COM1", "COM2", "COM3", "COM4", "COM5", "COM6", "COM7", "COM8", "COM9",
              "LPT1", "LPT2", "LPT3", "LPT4", "LPT5", "LPT6", "LPT7", "LPT8", "LPT9")
  unsafe.ind <- which(toupper(nm) %in% unsafe)
  if (length(unsafe.ind) > 0){
    nm[unsafe.ind] <- paste0(nm[unsafe.ind], "_")
  }
  
  while (any(duplicated(fold(nm)))){
    dup.ind <- which(duplicated(fold(nm)))
    nm[dup.ind] <- paste0(nm[dup.ind], "_")
  }
  
  # limit filenames to 199 characters
  # https://stackoverflow.com/questions/265769/maximum-filename-length-in-ntfs-windows-xp-and-windows-vista
  nm <- substr(x=nm, start=1, stop=nm.nchar)
  # shortened names could end in "." or be duplicated
  nm <- gsub("\\.$", "_", nm)
  dup.ind <- which(duplicated(fold(nm)))
  if (length(dup.ind) > 0){
    used <- new.env(hash=TRUE)
    for (key in fold(nm)) assign(key, TRUE, envir=used)
    # last number tried per shortened name
    last <- new.env(hash=TRUE)
    for (ind in dup.ind){
      key <- fold(nm[ind])
      num <- get0(key, envir=last, inherits=FALSE, ifnotfound=1)
      repeat {
        num <- num + 1
        suffix <- paste0("_", num)
        if (nchar(suffix) >= nm.nchar) stop("nm.nchar=", nm.nchar, " is too small to make unique names.", call. = FALSE)
        new.nm <- paste0(substr(nm[ind], start=1, stop=nm.nchar-nchar(suffix)), suffix)
        if (!exists(fold(new.nm), envir=used, inherits=FALSE)) break
      }
      assign(key, num, envir=last)
      assign(fold(new.nm), TRUE, envir=used)
      nm[ind] <- new.nm
    }
  }
  
  return(nm)
}