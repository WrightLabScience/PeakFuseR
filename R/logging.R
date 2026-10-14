#' Log a pipeline message with timestamp and step identifier
#'
#' @param ... Message components, passed to \code{paste0}.
#' @param step Optional step name (e.g., "Step1", "QC").
#' @param level Log level: "INFO", "WARN", or "ERROR".
#' @export
log_message <- function(..., step = NULL, level = "INFO") {
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  prefix <- if (!is.null(step)) paste0("[", level, "] [", step, "]") else paste0("[", level, "]")
  message(ts, " ", prefix, " ", paste0(...))
}
