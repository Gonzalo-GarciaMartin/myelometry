# =============================================================================
# R/load.R — source every step file in R/
# =============================================================================

#' Source all R library files in `dir`
#'
#' @param dir Directory containing the library `.R` files.
#' @param envir Environment into which the files are sourced.
#' @return Character vector of sourced file paths, invisibly.
source_library <- function(dir = "R", envir = parent.frame()) {
    if (!dir.exists(dir)) {
        stop("Library directory not found: ", dir)
    }
    files <- sort(list.files(dir, pattern = "\\.R$", full.names = TRUE))
    files <- files[basename(files) != "load.R"]
    for (f in files) {
        source(f, local = envir)
    }
    invisible(files)
}
