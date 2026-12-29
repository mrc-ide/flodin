## Thin wrapper around odin2's (unexported) parser. odin2 does not yet
## export an intermediate representation, so we reach in for
## `odin_parse_quo()`; keep every use of odin2 internals in this file so
## there is one place to update if that changes.
##
## Outputs (odin2 lists `output()` equations among the variables) and
## variables that only count a flow (e.g. incidence) are not
## compartments: they are taken out of `variables`, and counters out of
## the compartment equations, listed with what they count in
## `counters`.
odin_parse_model <- function(quo, input_type, call) {
  odin_parse_quo <- utils::getFromNamespace("odin_parse_quo", "odin2")
  dat <- odin_parse_quo(quo, input_type, compatibility = NULL,
                        check_bounds = NULL, call = call)
  dat$variables <- setdiff(dat$variables, dat$output)
  drop_counters(dat)
}


## Variables whose initial() resets them every so often, e.g.
## initial(inc, zero_every = 1), as a counter of a flow does
odin_zero_every <- function(dat) {
  eqs <- dat$phases$initial$variables
  reset <- vapply(eqs, function(eq) !is.null(eq$lhs$args$zero_every), TRUE)
  vapply(eqs[reset], function(eq) eq$lhs$name, "")
}


## Variables read by an equation other than their own: by an
## intermediate equation (e.g. a rate, or a total N) or another
## compartment's equation, but not by an output
odin_read_variables <- function(dat) {
  eqs <- dat$equations[setdiff(names(dat$equations), dat$output)]
  own <- odin_compartment_equations(dat)
  unique(c(
    unlist(lapply(eqs, function(eq) eq$rhs$depends$variables)),
    unlist(lapply(own, function(eq) {
      setdiff(eq$rhs$depends$variables, eq$lhs$name)
    }))))
}


## An expression with odin2's rewriting of reductions undone:
## sum(I) in an equation becomes
## OdinReduce(fn = "sum", what = "I", index = NULL, expr = sum(I)),
## which keeps the original as `expr`
odin_unreduce <- function(expr) {
  if (!is.call(expr)) {
    return(expr)
  }
  if (identical(expr[[1]], as.name("OdinReduce")) && !is.null(expr$expr)) {
    return(expr$expr)
  }
  expr[] <- lapply(as.list(expr), odin_unreduce)
  expr
}


## The equations that move people between compartments: update() for
## discrete-time models, deriv() for continuous-time ones.
odin_compartment_equations <- function(dat) {
  phase <- if (dat$time == "discrete") "update" else "deriv"
  dat$phases[[phase]]$variables
}


## The original right-hand side of an intermediate equation, before
## odin2 rewrote it (e.g. `Binomial(S, p)` rather than the stochastic
## call odin2 generates from it), or NULL if `name` is not an equation.
odin_equation_rhs <- function(dat, name) {
  eq <- dat$equations[[name]]
  if (is.null(eq)) {
    return(NULL)
  }
  strip_index(eq$src$value[[3]])
}


## For each compartment, NULL if it is a scalar, otherwise a list of
## its dimensions as expressions (e.g. list(quote(n_age))). odin2
## records the dimensions once per group of arrays sharing them, on the
## array named in `alias`.
odin_compartment_dims <- function(dat, names = dat$variables) {
  arrays <- dat$storage$arrays
  ret <- lapply(names, function(v) {
    i <- match(v, arrays$name)
    if (is.na(i)) {
      return(NULL)
    }
    arrays$dims[[match(arrays$alias[[i]], arrays$name)]]
  })
  stats::setNames(ret, names)
}


## The dimensions of every array in the model, as strings (e.g.
## "n_age"), by name; odin2 records them once per group of arrays
## sharing them, on the array named in `alias`
odin_array_dims <- function(dat) {
  arrays <- dat$storage$arrays
  ret <- lapply(seq_len(nrow(arrays)), function(i) {
    d <- arrays$dims[[match(arrays$alias[[i]], arrays$name)]]
    vapply(d, deparse_str, "")
  })
  stats::setNames(ret, arrays$name)
}


## odin's index variables, in order of dimension
odin_index_names <- function(rank) {
  c("i", "j", "k", "l", "i5", "i6", "i7", "i8")[seq_len(rank)]
}


## Transitive dependencies of an equation, using the direct
## dependencies odin2 already records.
odin_depends <- function(dat, name) {
  seen <- character()
  todo <- name
  while (length(todo) > 0) {
    deps <- dat$equations[[todo[[1]]]]$rhs$depends$variables
    todo <- todo[-1]
    new <- setdiff(deps, seen)
    seen <- c(seen, new)
    todo <- c(todo, new)
  }
  seen
}
