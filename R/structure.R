##' Read the structure of an odin model: the terms of each compartment's
##' equation, and the flows between compartments they make up.
##'
##' This is the reading of the model that [flodin_flows()] and
##' [flodin()] are built on, with the terms kept as written, array
##' indices included, so that other packages can work from the same
##' reading. Each `update()` (discrete time) or `deriv()` (continuous
##' time) equation is split into the terms it adds and subtracts, and the
##' terms are paired into flows as described in [flodin_flows()]. Before
##' pairing, a term is multiplied out where the model is plainly written
##' with several flows in one product:
##'
##' * an outflow with its rates grouped, `-(sigma + mu) * E`, becomes
##'   `-sigma * E - mu * E` when one of the pieces arrives in another
##'   compartment (`sigma * E` into I), or is split between several;
##' * a term holding a gain and a loss, `I * (beta * S / N - gamma)`,
##'   becomes `I * beta * S / N - I * gamma` when a piece is the other
##'   end of a flow (`-beta * S * I / N` out of S, or `gamma * I` into
##'   R), each loss is from the compartment itself at a per-capita rate,
##'   and no compartment is at the other end of both a gain and a loss.
##'   A sum that scales a flow rather than holding two, such as
##'   `(1 - eff) * beta * V * I / N` or `(beta - red) * V * I / N`, is
##'   left as written.
##'
##' Outputs, and variables that only count a flow (such as cumulative
##' incidence), are not compartments: they have no terms and no flows,
##' and counters are listed separately.
##'
##' @title Read the structure of an odin model
##'
##' @inheritParams flodin_flows
##'
##' @return A list with elements:
##'
##' * `time`: `"continuous"` or `"discrete"`
##' * `compartments`: the names of the compartments, in the order the
##'   model declares them
##' * `counters`: a named list with, for each variable that only counts
##'   a flow, the terms it adds
##' * `terms`: a `data.frame` with one row per term of each
##'   compartment's equation, in the order written, and columns
##'     * `equation`: the left-hand side of the equation as written,
##'       without `deriv()` or `update()` (`S`, `S[i]`, `S[2:n_age]`)
##'     * `compartment`: the compartment the equation is for
##'     * `sign`: `1` for a term that is added, `-1` for one subtracted
##'     * `expr`: the term as written, as a list of expressions
##'     * `term`: the term with array indices dropped, as a string. This
##'       is what terms are paired on
##'     * `carry_over`: `TRUE` for the compartment's own current value
##'       in a discrete-time equation (the `S` in `update(S) <- S - n`),
##'       which is not a flow
##'     * `from`: for an added term, the compartment it flows from, or
##'       `NA` if it is an inflow from outside the model. The same
##'       compartment for a flow between strata
##'     * `frac`: for an added term that is part of a split, the
##'       fraction of the outflow from `from` that it is; otherwise
##'       `NA`. A split is inferred from the term being a multiple of an
##'       outflow (`p * sigma * E` of `sigma * E`), and only where the
##'       pieces add up to the outflow. An inflow in proportion to an
##'       outflow that isn't part of it, such as births to infected
##'       mothers `p * mu * I` beside deaths `mu * I`, is an inflow
##'     * `expanded_from`: for a term that was multiplied out, the term
##'       it was part of as written; otherwise `NA`
##' * `flows`: the flows, as returned by [flodin_flows()], with one more
##'   column, `depends`: a list of the compartments, other than `from`,
##'   that the flow's rate depends on (the infectious compartments, for
##'   a flow that is new infections; see [flodin_infectious()])
##'
##' @export
##' @examples
##' flodin_structure({
##'   deriv(S) <- -beta * S * I / N
##'   deriv(I) <- I * (beta * S / N - gamma)
##'   deriv(R) <- gamma * I
##'   initial(S) <- N - 1
##'   initial(I) <- 1
##'   initial(R) <- 0
##'   N <- parameter(1000)
##'   beta <- parameter(0.2)
##'   gamma <- parameter(0.1)
##' })
flodin_structure <- function(expr, input_type = NULL) {
  call <- environment()
  dat <- odin_parse_model(rlang::enquo(expr), input_type, call)
  model_structure(dat)
}


model_structure <- function(dat) {
  rows <- equation_terms(dat)
  flows <- model_flows(dat, rows)
  written <- attr(flows, "written")

  ## an added term comes from where the flow it arrives by does
  from <- rep(NA_character_, nrow(rows))
  frac <- rep(NA_character_, nrow(rows))
  for (i in which(rows$sign > 0 & !rows$carry_over)) {
    j <- which(!is.na(flows$to) & flows$to == rows$var[[i]] &
                 written == rows$term[[i]])
    if (length(j) > 0) {
      from[[i]] <- flows$from[[j[[1]]]]
      frac[[i]] <- flows$frac[[j[[1]]]]
    }
  }

  flows <- flows[c("from", "to", "term", "rate", "frac")]
  attr(flows, "written") <- NULL
  flows$depends <- lapply(seq_len(nrow(flows)), function(i) {
    used <- numerator_symbols(str2lang(flows$rate[[i]]), dat)
    setdiff(used, flows$from[[i]])
  })

  terms <- data.frame(equation = rows$equation,
                      compartment = rows$var,
                      sign = rows$sign)
  terms$expr <- rows$expr
  terms$term <- rows$term
  terms$carry_over <- rows$carry_over
  terms$from <- from
  terms$frac <- frac
  terms$expanded_from <- rows$expanded_from

  list(time = dat$time,
       compartments = dat$variables,
       counters = dat$counters,
       terms = terms,
       flows = flows)
}


## One row per signed additive term of each compartment equation, as
## written (`expr`, a list column) and with array indices dropped
## (`term`), after multiplying out the terms that hold several flows
equation_terms <- function(dat) {
  is_discrete <- dat$time == "discrete"
  rows <- list()
  for (eq in odin_compartment_equations(dat)) {
    name <- eq$lhs$name
    src <- eq$src$value
    for (t in additive_terms(src[[3]])) {
      if (is.numeric(t$expr) && t$expr == 0) {
        ## deriv(R) <- 0: nothing is added
        next
      }
      term <- deparse_str(strip_index(t$expr))
      rows[[length(rows) + 1]] <- list(
        equation = deparse_str(src[[2]][[2]]),
        var = name,
        sign = t$sign,
        expr = t$expr,
        term = term,
        ## update(S) <- S - n: the leading S is the current state, not a
        ## flow
        carry_over = is_discrete && t$sign > 0 && term == name,
        expanded_from = NA_character_)
    }
  }
  rows <- expand_factored(rows, dat$variables)
  rows <- expand_grouped(rows)

  column <- function(name, mode) {
    vapply(rows, function(r) r[[name]], mode)
  }
  ret <- data.frame(equation = column("equation", ""),
                    var = column("var", ""),
                    sign = column("sign", 1),
                    term = column("term", ""),
                    carry_over = column("carry_over", TRUE),
                    expanded_from = column("expanded_from", ""))
  ret$expr <- lapply(rows, function(r) r$expr)
  ret
}


## The numerator and denominator factors of a term, as strings with
## array indices dropped
index_free_factors <- function(parts) {
  string <- function(x) deparse_str(strip_index(x))
  list(num = vapply(parts$num, string, ""),
       den = vapply(parts$den, string, ""))
}


same_factors <- function(a, b) {
  length(a$num) == length(b$num) && length(a$den) == length(b$den) &&
    factors_within(a, b)
}


factors_within <- function(a, b) {
  multiset_within(a$num, b$num) && multiset_within(a$den, b$den)
}


## A piece of a term that has been multiplied out, as a row: `parts` are
## its numerator and denominator factors. A piece that is another term
## in a different order takes that term's string, so that the two pair
piece_row <- function(row, parts, sign, term = NULL) {
  row$expanded_from <- deparse_str(row$expr)
  row$sign <- sign
  row$expr <- product_build(parts)
  row$term <- term %||% deparse_str(strip_index(row$expr))
  row
}


## An outflow with its rates grouped, -(sigma + mu) * E, is split into
## one term per rate, -sigma * E - mu * E, when one of them is an
## inflow elsewhere (sigma * E into I), or part of a split
## (p * sigma * E), so that it pairs as if the model had been written
## with the terms separate. A term that pairs as written, e.g.
## beta * S * (I + A) / N, is left alone. A piece that matches an
## inflow takes that inflow's term, so `sigma * E` pairs however the
## product is ordered.
expand_grouped <- function(rows) {
  live <- !vapply(rows, function(r) r$carry_over, TRUE)
  sign <- vapply(rows, function(r) r$sign, 1)
  term <- vapply(rows, function(r) r$term, "")
  added <- which(live & sign > 0)
  subtracted <- which(live & sign < 0)
  unpaired <- added[!(term[added] %in% term[subtracted])]
  if (length(subtracted) == 0 || length(unpaired) == 0) {
    return(rows)
  }
  unpaired_factors <- lapply(rows[unpaired], function(r) {
    index_free_factors(product_parts(r$expr))
  })
  out <- list()
  for (i in seq_along(rows)) {
    row <- rows[[i]]
    pieces <- if (i %in% subtracted && !(row$term %in% term[added])) {
      grouped_rate_pieces(row$expr)
    }
    found <- FALSE
    new <- lapply(pieces, function(p) {
      fp <- index_free_factors(p)
      match <- NULL
      for (j in seq_along(unpaired)) {
        if (factors_within(fp, unpaired_factors[[j]])) {
          found <<- TRUE
          if (same_factors(fp, unpaired_factors[[j]])) {
            match <- term[[unpaired[[j]]]]
            break
          }
        }
      }
      piece_row(row, p, row$sign, match)
    })
    out <- c(out, if (found) new else list(row))
  }
  out
}


## The products a term expands to when its first factor that is a sum
## of positive terms is multiplied out, rate first: (sigma + mu) * E
## gives sigma * E and mu * E, as lists of numerator and denominator
## factors. NULL if no factor is such a sum.
grouped_rate_pieces <- function(expr) {
  parts <- product_parts(expr)
  sums <- lapply(parts$num, additive_terms)
  k <- Position(function(s) {
    length(s) > 1 && all(vapply(s, function(x) x$sign > 0, TRUE))
  }, sums)
  if (is.na(k)) {
    return(NULL)
  }
  lapply(sums[[k]], function(s) {
    p <- product_parts(s$expr)
    list(num = c(p$num, parts$num[-k]), den = c(p$den, parts$den))
  })
}


## A term that holds a gain and a loss in one product,
## I * (beta * S / N - gamma), is multiplied out into its pieces,
## + I * beta * S / N and - I * gamma, so that each is read as the flow
## it is. As written it is one added term: an inflow from nowhere, with
## the recovery hidden in it.
##
## Multiplying out is wrong for a sum that scales a flow: with
## (1 - eff) * beta * V * I / N it would make a flow of the whole of
## beta * V * I / N and another back of the part prevented. So a term is
## only multiplied out if
##
## * the sum has pieces of both signs, and none is a number (1 - eff);
## * the term doesn't already pair with a term of the opposite sign in
##   another compartment, as it is or as a fraction of it (a split);
## * every piece that would be a loss from the compartment is
##   proportional to that compartment and to no other, as an outflow at
##   a per-capita rate is (- I * gamma, but not - red * V * I / N);
## * at least one piece is the term, with the opposite sign, of another
##   compartment: the other end of the flow; and
## * no compartment is at the other end of both a gain and a loss. With
##   (beta - red) * V * I / N, where V loses beta * V * I / N and gains
##   red * V * I / N, the second is a reduction of the first, not a flow
##   back.
expand_factored <- function(rows, compartments) {
  parts <- lapply(rows, function(r) product_parts(r$expr))
  factors <- lapply(parts, index_free_factors)
  sign <- vapply(rows, function(r) r$sign, 1)
  var <- vapply(rows, function(r) r$var, "")
  live <- !vapply(rows, function(r) r$carry_over, TRUE)

  out <- list()
  for (i in seq_along(rows)) {
    row <- rows[[i]]
    pieces <- if (live[[i]]) factored_pieces(parts[[i]])
    others <- which(var != var[[i]] & live)
    opposite <- others[sign[others] != row$sign]
    ## pairs as written, or is a fraction of a term elsewhere
    paired <- any(vapply(opposite, function(j) {
      factors_within(factors[[j]], factors[[i]])
    }, TRUE))
    if (is.null(pieces) || paired) {
      out <- c(out, list(row))
      next
    }
    ok <- TRUE
    ends <- list(gain = character(), loss = character())
    new <- list()
    for (p in pieces) {
      s <- row$sign * p$sign
      if (s < 0) {
        mentioned <- intersect(unlist(lapply(p$num, all.vars)), compartments)
        if (!identical(mentioned, row$var)) {
          ok <- FALSE
        }
      }
      fp <- index_free_factors(p)
      match <- others[sign[others] != s]
      match <- match[vapply(match, function(j) {
        same_factors(fp, factors[[j]])
      }, TRUE)]
      side <- if (s > 0) "gain" else "loss"
      ends[[side]] <- c(ends[[side]], var[match])
      new <- c(new, list(piece_row(
        row, p[c("num", "den")], s,
        if (length(match) > 0) rows[[match[[1]]]]$term)))
    }
    if (!ok || length(unlist(ends)) == 0 ||
        length(intersect(ends$gain, ends$loss)) > 0) {
      out <- c(out, list(row))
    } else {
      out <- c(out, new)
    }
  }
  out
}


## The pieces a product multiplies out to, if one of its factors is a
## sum with pieces of both signs and no number among them: each a list
## of numerator and denominator factors, and a sign. NULL otherwise
factored_pieces <- function(parts) {
  sums <- lapply(parts$num, additive_terms)
  k <- Position(function(s) {
    sign <- vapply(s, function(x) x$sign, 1)
    length(s) > 1 && any(sign > 0) && any(sign < 0) &&
      !any(vapply(s, function(x) is.numeric(x$expr), TRUE))
  }, sums)
  if (is.na(k)) {
    return(NULL)
  }
  lapply(sums[[k]], function(s) {
    p <- product_parts(s$expr)
    p <- cancel_factors(list(
      num = c(parts$num[seq_len(k - 1)], p$num, parts$num[-seq_len(k)]),
      den = c(p$den, parts$den)))
    c(p, list(sign = s$sign))
  })
}


## Cancel factors that are in both the numerator and the denominator:
## multiplying out I * (beta * S - gamma * N) / N leaves I * gamma * N / N
cancel_factors <- function(parts) {
  num <- vapply(parts$num, deparse_str, "")
  for (x in vapply(parts$den, deparse_str, "")) {
    i <- match(x, num)
    if (!is.na(i)) {
      parts$num <- parts$num[-i]
      num <- num[-i]
      j <- match(x, vapply(parts$den, deparse_str, ""))
      parts$den <- parts$den[-j]
    }
  }
  parts
}
