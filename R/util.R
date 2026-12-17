`%||%` <- function(a, b) {
  if (is.null(a)) b else a
}


deparse_str <- function(expr) {
  paste(deparse(expr, width.cutoff = 500L), collapse = " ")
}


is_call_to <- function(expr, fn, nargs = NULL) {
  is.call(expr) && identical(expr[[1]], as.name(fn)) &&
    (is.null(nargs) || length(expr) == nargs + 1L)
}


## Drop array indexing so S[i] and S are treated as the same compartment
strip_index <- function(expr) {
  if (is.call(expr)) {
    if (is_call_to(expr, "[")) {
      return(strip_index(expr[[2]]))
    }
    expr[] <- lapply(as.list(expr), strip_index)
  }
  expr
}


drop_parens <- function(expr) {
  while (is_call_to(expr, "(")) {
    expr <- expr[[2]]
  }
  expr
}
