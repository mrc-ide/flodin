## A deliberately simple layout: the generated code is a starting point
## for the user to tweak, so it should be easy to read rather than
## optimal.
##
## * Compartments are placed in columns by longest path from the first
##   compartment, ignoring flows that point back up the chain (e.g.
##   waning immunity), which are drawn over the top instead.
## * Compartments sharing a column are stacked about the main row (0),
##   except that of two flows out of one compartment into the next
##   column that are not a split (by a probability), one carries on in
##   line and the other goes off a row below: see `main_target()`.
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
  for (r in sort(unique(rank))) {
    v <- variables[rank == r]
    row[v] <- rev(seq_along(v) - (length(v) + 1) / 2)
    if (length(v) != 2) {
      next
    }
    for (f in unique(fwd$from[fwd$to %in% v])) {
      k <- which(fwd$from == f)
      if (length(k) == 2 && setequal(fwd$to[k], v) && !is_split(fwd, k)) {
        main <- main_target(fwd, v, rank, variables)
        row[[main]] <- row[[f]]
        row[[setdiff(v, main)]] <- row[[f]] - 1
      }
    }
  }

  list(rank = rank, row = row, edges = edges)
}


## Whether two flows from one compartment (rows `k` of `e`) are a split:
## one rate, divided by fractions
is_split <- function(e, k) {
  !anyNA(e$frac[k]) && e$rate[[k[[1]]]] == e$rate[[k[[2]]]]
}


## Of two compartments flowed into from one, the one to keep in line:
## the one infected, i.e. infectious (appearing in a rate) or leading to
## an infectious one, so infection runs along the main row; otherwise
## the one leading further along the chain; otherwise the one declared
## first.
main_target <- function(fwd, v, rank, variables) {
  infectious <- unique(fwd$to[fwd$to_infectious %in% TRUE])
  reach <- lapply(stats::setNames(v, v), function(t) {
    seen <- t
    repeat {
      new <- setdiff(fwd$to[fwd$from %in% seen], seen)
      if (length(new) == 0) {
        return(seen)
      }
      seen <- c(seen, new)
    }
  })
  infected <- vapply(reach, function(x) any(x %in% infectious), TRUE)
  further <- vapply(reach, function(x) max(rank[x]), 1)
  v[order(-infected, -further, match(v, variables))][[1]]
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
