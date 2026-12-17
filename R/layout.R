## A deliberately simple layout: the generated code is a starting point
## for the user to tweak, so it should be easy to read rather than
## optimal.
##
## * Compartments are placed in columns by longest path from the first
##   compartment, ignoring flows that point back up the chain (e.g.
##   waning immunity), which are drawn over the top instead.
## * Compartments sharing a column are stacked about the main row (0).
model_layout <- function(variables, flows) {
  ## flows between strata of one compartment (from == to) are drawn
  ## between layers of a stack, not as part of the layout
  edges <- flows[!is.na(flows$from) & !is.na(flows$to) &
                   flows$from != flows$to, ]
  edges$back <- find_back_edges(variables, edges)

  rank <- stats::setNames(rep(0L, length(variables)), variables)
  fwd <- edges[!edges$back, ]
  repeat {
    changed <- FALSE
    for (i in seq_len(nrow(fwd))) {
      r <- rank[[fwd$from[[i]]]] + 1L
      if (r > rank[[fwd$to[[i]]]]) {
        rank[[fwd$to[[i]]]] <- r
        changed <- TRUE
      }
    }
    if (!changed) {
      break
    }
  }

  row <- stats::setNames(numeric(length(variables)), variables)
  for (r in unique(rank)) {
    v <- variables[rank == r]
    row[v] <- rev(seq_along(v) - (length(v) + 1) / 2)
  }

  list(rank = rank, row = row, edges = edges)
}


## Depth-first search from each compartment in declaration order; a
## flow into a compartment still on the stack closes a loop.
find_back_edges <- function(variables, edges) {
  state <- stats::setNames(rep(0L, length(variables)), variables)
  back <- logical(nrow(edges))
  visit <- function(v) {
    state[[v]] <<- 1L
    for (i in which(edges$from == v)) {
      w <- edges$to[[i]]
      if (state[[w]] == 1L) {
        back[[i]] <<- TRUE
      } else if (state[[w]] == 0L) {
        visit(w)
      }
    }
    state[[v]] <<- 2L
  }
  for (v in variables) {
    if (state[[v]] == 0L) {
      visit(v)
    }
  }
  back
}
