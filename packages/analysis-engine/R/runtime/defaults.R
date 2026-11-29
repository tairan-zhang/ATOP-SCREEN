`%||%` <- function(value, default) {
    if (is.null(value) || length(value) == 0L) default else value
}
