#' Restore the random number generator's state when a function exits
#'
#' Allows a function to call \code{set.seed} for reproducible results without changing the random numbers that the user's 
#' session generates afterwards.
#'
#' @param envir Environment of the function whose exit restores the state.
#' @return \code{NULL}, invisibly.
#' @noRd

local_preserve_seed <- function(envir = parent.frame()){
  had.seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old.seed <- if (had.seed) get(".Random.seed", envir = globalenv(), inherits = FALSE)
  restore <- function(){
    if (had.seed){
      assign(".Random.seed", old.seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)){
      rm(".Random.seed", envir = globalenv())
    }
  }
  do.call(base::on.exit, list(bquote(.(restore)()), add = TRUE, after = FALSE), envir = envir)
  invisible(NULL)
}
