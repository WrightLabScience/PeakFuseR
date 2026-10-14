#' Save a pipeline checkpoint
#'
#' Writes a named list to an RDS file as a checkpoint for resuming
#' interrupted pipeline runs.
#'
#' @param data Any R object to checkpoint (typically a list of intermediate results).
#' @param path Character: file path for the checkpoint file.
#' @param step Character: descriptive label for the checkpoint (e.g. \code{"step1_gmm"}).
#' @return Invisible \code{path}.
#' @export
save_checkpoint <- function(data, path, step = "unknown") {
  log_message(paste("Saving checkpoint:", step, "->", path))
  saveRDS(data, path)
  invisible(path)
}


#' Load a pipeline checkpoint
#'
#' Reads a previously saved checkpoint RDS file.
#'
#' @param path Character: file path to the checkpoint file.
#' @return The saved R object, or \code{NULL} if the file does not exist.
#' @export
load_checkpoint <- function(path) {
  if (!file.exists(path)) {
    log_message(paste("No checkpoint found at:", path))
    return(NULL)
  }
  log_message(paste("Loading checkpoint:", path))
  readRDS(path)
}
