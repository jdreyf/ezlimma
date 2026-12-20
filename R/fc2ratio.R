#' Transform fold-change (FC) into a proportional change
#'
#' Transform signed fold-change (FC) into the proportional change, \code{(new - old)/old}, which is the ratio 
#' \code{new/old} minus one. It's assumed \pkg{ezlimma} transformed a ratio less than 1 into a negative FC, e.g. a ratio of 
#' 0.5 gave a FC of -2. So a FC of 2 gives 1 (a 100 percent increase) and a FC of -2 gives -0.5 (a 50 percent decrease).
#'
#' @param FC Numeric vector of fold-changes.
#' @return Vector of corresponding proportional changes.
#' @export

fc2ratio <- function(FC){
  ret <- rep(NA, length(FC))
  fc.pos <- which(FC >= 0)
  if (length(fc.pos) > 0) ret[fc.pos] <- FC[fc.pos]-1
  fc.neg <- which(FC < 0)
  if (length(fc.neg) > 0) ret[fc.neg] <- -1*(1 - 1/abs(FC[fc.neg]))
  ret
}
