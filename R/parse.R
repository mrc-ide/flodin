## Thin wrapper around odin2's (unexported) parser. odin2 does not yet
## export an intermediate representation, so we reach in for
## `odin_parse_quo()`; keep every use of odin2 internals in this file so
## there is one place to update if that changes.
odin_parse_model <- function(quo, input_type, call) {
  odin_parse_quo <- utils::getFromNamespace("odin_parse_quo", "odin2")
  odin_parse_quo(quo, input_type, compatibility = NULL, check_bounds = NULL,
                 call = call)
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
odin_compartment_dims <- function(dat) {
  arrays <- dat$storage$arrays
  ret <- lapply(dat$variables, function(v) {
    i <- match(v, arrays$name)
    if (is.na(i)) {
      return(NULL)
    }
    arrays$dims[[match(arrays$alias[[i]], arrays$name)]]
  })
  stats::setNames(ret, dat$variables)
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
