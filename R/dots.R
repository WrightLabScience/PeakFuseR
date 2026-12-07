# Filtered `...` forwarding for the four step entry points.
#
# Each step calls several internals, so `...` cannot just be handed to all of them: an
# argument meant for one is an unused argument in another, which R treats as an error.
# build_feature_matrix(), for instance, calls both join_replicates() and
# find_true_centroids_parallel(); band_size belongs only to the second, and giving it to
# the first would fail.
#
# So each internal is given only the names it accepts. dots_for() does the selecting,
# with_dots() merges the result onto the arguments the step was passing anyway, and
# check_dots() runs once up front to reject anything that could not work:
#
#   * a name no internal accepts, i.e. a typo, which would otherwise change nothing
#   * a name the step sets itself, which would silently override a computed value
#   * an unnamed or a duplicated name
#
# R matches named arguments to a function's own formals before `...`, so an argument the
# step already exposes never reaches here. Only the internals' arguments do.

# Fail on anything in `dots` that cannot reach an internal. `targets` are the functions the
# step calls; `reserved` are the names it sets itself.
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

  # What the internals between them accept, less whatever the step is already setting.
  internal_args <- unique(unlist(lapply(targets, function(f) names(formals(f)))))
  accepted <- setdiff(internal_args, c(reserved, "..."))

  unknown <- setdiff(nm, accepted)
  if (length(unknown))
    stop("unrecognised argument(s) in ...: ", paste(unknown, collapse = ", "),
         "\n  available here: ", paste(sort(accepted), collapse = ", "), call. = FALSE)

  invisible(TRUE)
}

# The subset of `dots` that `fn` accepts.
dots_for <- function(dots, fn) {
  if (!length(dots)) return(list())
  dots[intersect(names(dots), names(formals(fn)))]
}

# `base` is the argument list the step is passing to `fn`; anything in `dots` that `fn`
# accepts is added, overriding `base` where the names collide. Call sites look like
#   do.call(fn, with_dots(list(x = x, y = y), dots, fn))
with_dots <- function(base, dots, fn) {
  extra <- dots_for(dots, fn)
  if (!length(extra)) return(base)
  modifyList(base, extra)
}
