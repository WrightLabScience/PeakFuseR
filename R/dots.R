# Routing for the `...` pass-through on the Step 1-3 entry points.
#
# Each entry point calls several internals, so `...` cannot simply be forwarded: an
# argument meant for one would be an unused argument in another. dots_for() hands each
# internal only the names it accepts, and check_dots() refuses a name that no internal
# accepts, so a mistyped tuning argument fails loudly instead of silently changing
# nothing. R matches named arguments to formals before `...`, so anything the entry point
# already exposes can never arrive here.

check_dots <- function(dots, targets, reserved = character(), call_name = "this function") {
  if (!length(dots)) return(invisible(TRUE))
  nm <- names(dots)
  if (is.null(nm) || any(!nzchar(nm)))
    stop("every argument passed through ... must be named", call. = FALSE)
  if (anyDuplicated(nm))
    stop("duplicated names in ...: ",
         paste(unique(nm[duplicated(nm)]), collapse = ", "), call. = FALSE)
  clash <- intersect(nm, reserved)
  if (length(clash))
    stop(call_name, " sets these itself; they cannot be passed through ...: ",
         paste(clash, collapse = ", "), call. = FALSE)
  accepted <- setdiff(unique(unlist(lapply(targets, function(f) names(formals(f))))),
                      c(reserved, "..."))
  unknown <- setdiff(nm, accepted)
  if (length(unknown))
    stop("unrecognised argument(s) in ...: ", paste(unknown, collapse = ", "),
         "\n  available here: ", paste(sort(accepted), collapse = ", "), call. = FALSE)
  invisible(TRUE)
}

dots_for <- function(dots, fn) {
  if (!length(dots)) return(list())
  dots[intersect(names(dots), names(formals(fn)))]
}

with_dots <- function(base, dots, fn) {
  extra <- dots_for(dots, fn)
  if (!length(extra)) return(base)
  utils::modifyList(base, extra)
}
