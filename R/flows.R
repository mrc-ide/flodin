##' Find the flows between compartments of an odin model.
##'
##' Flows are inferred from the `update()` (discrete time) or `deriv()`
##' (continuous time) equations by splitting each into added and
##' subtracted terms:
##'
##' * a term subtracted from one compartment and added to another is a
##'   flow between them;
##' * a term that is only subtracted is an outflow (e.g. death), and one
##'   that is only added is an inflow (e.g. birth);
##' * an outflow written with its rates grouped, `-(sigma + mu) * E`, is
##'   multiplied out (`-sigma * E - mu * E`) when that lets part of it
##'   pair with an inflow (`sigma * E`), so it is found as it would be if
##'   the terms had been written separately;
##' * an outflow that is shared between several compartments is a split,
##'   recognised either because each inflow is the outflow multiplied by
##'   a fraction (`-sigma * E` into `p * sigma * E` and
##'   `(1 - p) * sigma * E`), or because each inflow is computed from the
##'   outflow (`n_ED <- Binomial(n_E, p)`, `n_EA <- n_E - n_ED`).
##'
##' Array indices are dropped, so each array is a single compartment.
##'
##' @title Find the flows in an odin model
##'
##' @param expr An odin model, given as for [odin2::odin()]: an
##'   expression, a character vector of code, or a path to a file.
##'
##' @param input_type Optionally, the type of `expr`, as for
##'   [odin2::odin()]: one of `"file"`, `"text"` or `"expression"`.
##'
##' @return A `data.frame` with one row per flow and columns:
##'
##' * `from`, `to`: the compartments the flow leaves and enters (`NA`
##'   for inflows and outflows respectively). A flow between strata of
##'   an array compartment (e.g. ageing, `n_age[i]` out and
##'   `n_age[i - 1]` in) has `from` equal to `to`
##' * `term`: the term as written in the model
##' * `rate`: the label for the flow: the per-capita rate, i.e. `term`
##'   with the `from` compartment removed (`mu * E` becomes `mu`). In
##'   discrete-time models a flow drawn with probability
##'   `1 - exp(-r * dt)` is labelled with its rate `r`, so
##'   `n_IR <- Binomial(I, 1 - exp(-gamma * dt))` becomes `gamma`, as
##'   it would be in the continuous-time version of the model
##' * `frac`: for a split, the fraction of the outflow going to `to`,
##'   otherwise `NA`
##'
##' @export
##' @examples
##' flodin_flows({
##'   deriv(S) <- -beta * S * I / N
##'   deriv(I) <- beta * S * I / N - gamma * I
##'   deriv(R) <- gamma * I
##'   initial(S) <- N - 1
##'   initial(I) <- 1
##'   initial(R) <- 0
##'   N <- parameter(1000)
##'   beta <- parameter(0.2)
##'   gamma <- parameter(0.1)
##' })
flodin_flows <- function(expr, input_type = NULL) {
  call <- environment()
  dat <- odin_parse_model(rlang::enquo(expr), input_type, call)
  model_flows(dat)
}


model_flows <- function(dat) {
  terms <- model_terms(dat)
  out <- terms$out
  inn <- terms$inn

  flows <- list()
  used_in <- logical(nrow(inn))
  for (i in seq_len(nrow(out))) {
    j <- which(inn$term == out$term[[i]] & !used_in)[1]
    if (is.na(j)) {
      flows[[length(flows) + 1]] <- flow_row(out$var[[i]], NA, out$term[[i]])
    } else {
      used_in[[j]] <- TRUE
      flows[[length(flows) + 1]] <-
        flow_row(out$var[[i]], inn$var[[j]], out$term[[i]])
    }
  }
  for (j in which(!used_in)) {
    flows[[length(flows) + 1]] <- flow_row(NA, inn$var[[j]], inn$term[[j]])
  }
  ## starting from no rows, for a model with no flows at all
  flows <- do.call(rbind, c(list(flow_row(character(), character(),
                                          character())), flows))
  ## the term as written where the flow arrives, which a split
  ## replaces with the outflow it is part of
  flows$written <- flows$term
  flows <- resolve_splits(flows, dat)
  flows$rate <- vapply(seq_len(nrow(flows)), function(i)
    per_capita_rate(flows$term[[i]], flows$from[[i]], dat), "")
  ## terms are read with array indices dropped; put back the index of
  ## quantities that vary by stratum, so lambda[i] * S[i] is labelled
  ## lambda[i] rather than lambda
  arrays <- odin_array_dims(dat)
  v <- ifelse(is.na(flows$from), flows$to, flows$from)
  flows$rate <- as.character(mapply(index_label, flows$rate, v,
                                    MoreArgs = list(arrays)))
  flows$frac <- as.character(mapply(index_label, flows$frac, v,
                                    MoreArgs = list(arrays)))
  rownames(flows) <- NULL
  structure(flows[c("from", "to", "term", "rate", "frac")],
            written = flows$written)
}


## The signed terms of the compartment equations, split into
## subtracted (`out`) and added (`inn`), with grouped outflows
## multiplied out where that lets them pair
model_terms <- function(dat) {
  terms <- compartment_terms(dat)
  out <- terms[terms$sign < 0, ]
  inn <- terms[terms$sign > 0, ]
  list(out = expand_grouped_outflows(out, inn), inn = inn)
}


## Variables that count a flow rather than hold people: incidence,
## written update(inc) <- inc + n_SI (often with
## initial(inc, zero_every = 1)) or deriv(cum_inc) <- beta * S * I / N.
## A counter never loses anything, and is either reset with zero_every,
## or adds only terms that already arrive somewhere else (are added to
## another compartment too, or are split into pieces that are, as n_E
## into n_ED and n_EA) and is read by no other equation. Each term can
## only be counted as many times as it arrives more often than it
## leaves; where it is ambiguous which variable adding a term is the
## counter, the one declared later is. Returns a named list of the
## terms each counter adds.
model_counters <- function(dat) {
  if (length(dat$variables) < 2) {
    return(list())
  }
  terms <- model_terms(dat)
  inn <- terms$inn
  read <- odin_read_variables(dat)
  reset <- odin_zero_every(dat)
  added <- function(v) unique(inn$term[inn$var == v])
  gains_only <- function(v) !any(terms$out$var == v)
  ## how many more times each term arrives than leaves, counting a
  ## term split into pieces that arrive elsewhere as arriving once
  spare <- vapply(unique(inn$term), function(t) {
    pieces <- vapply(inn$term[inn$term != t], function(x) {
      isTRUE(split_fraction(x, t, dat)$resolved)
    }, TRUE)
    sum(inn$term == t) + any(pieces) - max(sum(terms$out$term == t), 1)
  }, 0)
  counters <- character()
  take <- function(v) {
    counters <<- c(counters, v)
    spare[added(v)] <<- spare[added(v)] - 1
  }
  for (v in intersect(reset, dat$variables)) {
    if (gains_only(v)) {
      take(v)
    }
  }
  for (v in rev(setdiff(dat$variables, reset))) {
    a <- added(v)
    if (length(a) > 0 && gains_only(v) && !(v %in% read) &&
        all(spare[a] > 0)) {
      take(v)
    }
  }
  ## a model needs some compartments left to draw
  if (length(counters) == length(dat$variables)) {
    return(list())
  }
  counters <- dat$variables[dat$variables %in% counters]
  stats::setNames(lapply(counters, added), counters)
}


## Take counters out of a parsed model, keeping them as `counters`
drop_counters <- function(dat) {
  counters <- model_counters(dat)
  dat$counters <- counters
  if (length(counters) > 0) {
    dat$variables <- setdiff(dat$variables, names(counters))
    phase <- if (dat$time == "discrete") "update" else "deriv"
    eqs <- dat$phases[[phase]]$variables
    keep <- !vapply(eqs, function(eq) eq$lhs$name %in% names(counters), TRUE)
    dat$phases[[phase]]$variables <- eqs[keep]
  }
  dat
}


## A label with each array that has the same dimensions as compartment
## `v` indexed as that compartment's stratum: lambda becomes lambda[i]
## (lambda[i, j] for two-dimensional strata). Arrays summed over, as in
## beta * sum(I), are left alone, as are labels of scalar compartments.
index_label <- function(label, v, arrays) {
  if (is.na(label) || is.na(v) || is.null(arrays[[v]])) {
    return(label)
  }
  dims <- arrays[[v]]
  index <- lapply(odin_index_names(length(dims)), as.name)
  reductions <- c("sum", "prod", "min", "max", "mean")
  walk <- function(expr) {
    if (is.name(expr)) {
      d <- arrays[[as.character(expr)]]
      if (!is.null(d) && identical(d, dims)) {
        return(as.call(c(list(as.name("["), expr), index)))
      }
      return(expr)
    }
    if (is.call(expr) && !is_call_to(expr, "[") &&
        !(is.name(expr[[1]]) && as.character(expr[[1]]) %in% reductions)) {
      ## leave the function name alone
      expr[-1] <- lapply(as.list(expr)[-1], walk)
    }
    expr
  }
  deparse_str(walk(str2lang(label)))
}


flow_row <- function(from, to, term) {
  data.frame(from = as.character(from), to = as.character(to), term = term,
             frac = rep(NA_character_, length(term)))
}


## One row per signed additive term of each compartment equation
compartment_terms <- function(dat) {
  is_discrete <- dat$time == "discrete"
  ret <- lapply(odin_compartment_equations(dat), function(eq) {
    name <- eq$lhs$name
    terms <- additive_terms(strip_index(odin_unreduce(eq$rhs$expr)))
    ret <- data.frame(
      var = rep(name, length(terms)),
      sign = vapply(terms, function(x) x$sign, numeric(1)),
      term = vapply(terms, function(x) deparse_str(x$expr), ""))
    if (is_discrete) {
      ## update(S) <- S - n: the leading S is the current state, not a flow
      ret <- ret[!(ret$term == name & ret$sign > 0), ]
    }
    ret
  })
  ## a compartment written as several equations over index ranges
  ## (e.g. S[1] and S[2:n_age]) repeats its terms
  ret <- do.call(rbind, ret)
  ret[!duplicated(ret[c("var", "sign", "term")]), ]
}


## An outflow with its rates grouped, -(sigma + mu) * E, is split into
## one term per rate, -sigma * E - mu * E, when one of them is an
## inflow elsewhere (sigma * E into I), or part of a split
## (p * sigma * E), so that it pairs as if the model had been written
## with the terms separate. A term that pairs as written, e.g.
## beta * S * (I + A) / N, is left alone. A piece that matches an
## inflow takes that inflow's term, so `sigma * E` pairs however the
## product is ordered.
expand_grouped_outflows <- function(out, inn) {
  unpaired <- inn[!(inn$term %in% out$term), ]
  if (nrow(out) == 0 || nrow(unpaired) == 0) {
    return(out)
  }
  unpaired_factors <- lapply(unpaired$term, factor_strings)
  rows <- lapply(seq_len(nrow(out)), function(i) {
    row <- out[i, ]
    if (row$term %in% inn$term) {
      return(row)
    }
    pieces <- grouped_rate_pieces(row$term)
    if (is.null(pieces)) {
      return(row)
    }
    found <- FALSE
    terms <- vapply(pieces, function(p) {
      fp <- list(num = vapply(p$num, deparse_str, ""),
                 den = vapply(p$den, deparse_str, ""))
      for (j in seq_along(unpaired_factors)) {
        fi <- unpaired_factors[[j]]
        if (multiset_within(fp$num, fi$num) &&
            multiset_within(fp$den, fi$den)) {
          found <<- TRUE
          if (length(fp$num) == length(fi$num) &&
              length(fp$den) == length(fi$den)) {
            return(unpaired$term[[j]])
          }
        }
      }
      deparse_str(product_build(p))
    }, "")
    if (!found) {
      return(row)
    }
    data.frame(var = row$var, sign = row$sign, term = terms)
  })
  ret <- do.call(rbind, rows)
  rownames(ret) <- NULL
  ret
}


## The products a term expands to when its first factor that is a sum
## of positive terms is multiplied out, rate first: (sigma + mu) * E
## gives sigma * E and mu * E, as lists of numerator and denominator
## factors. NULL if no factor is such a sum.
grouped_rate_pieces <- function(term) {
  parts <- product_parts(str2lang(term))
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


## Split an expression into signed additive terms
additive_terms <- function(expr, sign = 1) {
  expr <- drop_parens(expr)
  if (is_call_to(expr, "+", 2) || is_call_to(expr, "-", 2)) {
    sign_rhs <- if (is_call_to(expr, "-")) -sign else sign
    return(c(additive_terms(expr[[2]], sign),
             additive_terms(expr[[3]], sign_rhs)))
  }
  if (is_call_to(expr, "-", 1)) {
    return(additive_terms(expr[[2]], -sign))
  }
  if (is_call_to(expr, "+", 1)) {
    return(additive_terms(expr[[2]], sign))
  }
  ## R parses -a * b as (-a) * b; pull that sign out of the product
  parts <- product_parts(expr)
  if (length(parts$num) > 0 && is_call_to(parts$num[[1]], "-", 1)) {
    parts$num[[1]] <- parts$num[[1]][[2]]
    return(additive_terms(product_build(parts), -sign))
  }
  list(list(sign = sign, expr = expr))
}


## Decompose a product/quotient into numerator and denominator factors
product_parts <- function(expr, num = TRUE) {
  expr <- drop_parens(expr)
  if (is_call_to(expr, "*", 2) || is_call_to(expr, "/", 2)) {
    a <- product_parts(expr[[2]], num)
    b <- product_parts(expr[[3]], if (is_call_to(expr, "/")) !num else num)
    return(list(num = c(a$num, b$num), den = c(a$den, b$den)))
  }
  if (num) list(num = list(expr), den = list()) else
    list(num = list(), den = list(expr))
}


product_build <- function(parts) {
  if (length(parts$num) == 1 && length(parts$den) == 0) {
    return(parts$num[[1]])
  }
  wrap <- function(x) {
    if (is.call(x) && length(x) == 3 &&
        as.character(x[[1]]) %in% c("+", "-", "*", "/")) {
      call("(", x)
    } else {
      x
    }
  }
  multiply <- function(xs) {
    if (length(xs) == 0) {
      return(1)
    }
    Reduce(function(a, b) call("*", a, b),
           lapply(xs, function(x) if (is_call_to(x, "*")) x else wrap(x)))
  }
  num <- multiply(parts$num)
  if (length(parts$den) == 0) {
    return(num)
  }
  den <- multiply(parts$den)
  call("/", num, if (length(parts$den) > 1) call("(", den) else wrap(den))
}


factor_strings <- function(term) {
  parts <- product_parts(str2lang(term))
  list(num = vapply(parts$num, deparse_str, ""),
       den = vapply(parts$den, deparse_str, ""))
}


## Is multiset `a` contained in multiset `b`?
multiset_within <- function(a, b) {
  for (x in a) {
    i <- match(x, b)
    if (is.na(i)) {
      return(FALSE)
    }
    b <- b[-i]
  }
  TRUE
}


multiset_remove <- function(a, b) {
  for (x in b) {
    i <- match(x, a)
    if (!is.na(i)) {
      a <- a[-i]
    }
  }
  a
}


## Match unmatched inflows to an unmatched outflow they are a fraction of
resolve_splits <- function(flows, dat) {
  outs <- which(is.na(flows$to))
  ins <- which(is.na(flows$from))
  matched_out <- integer()
  resolved <- rep(TRUE, nrow(flows))
  for (i in ins) {
    for (o in outs) {
      frac <- split_fraction(flows$term[[i]], flows$term[[o]], dat)
      if (!is.null(frac)) {
        flows$from[[i]] <- flows$from[[o]]
        flows$frac[[i]] <- frac$value
        flows$term[[i]] <- flows$term[[o]]
        resolved[[i]] <- frac$resolved
        matched_out <- c(matched_out, o)
        break
      }
    }
  }
  flows <- complement_fractions(flows, resolved)
  if (length(matched_out) > 0) {
    flows <- flows[-unique(matched_out), ]
  }
  flows
}


## The fraction of outflow `term_out` that inflow `term_in` represents,
## or NULL if `term_in` is not part of `term_out`
split_fraction <- function(term_in, term_out, dat) {
  ## p * sigma * E as a fraction of sigma * E
  fi <- factor_strings(term_in)
  fo <- factor_strings(term_out)
  if (multiset_within(fo$num, fi$num) && multiset_within(fo$den, fi$den) &&
      length(fi$num) + length(fi$den) > length(fo$num) + length(fo$den)) {
    rest <- list(num = lapply(multiset_remove(fi$num, fo$num), str2lang),
                 den = lapply(multiset_remove(fi$den, fo$den), str2lang))
    return(list(value = deparse_str(product_build(rest)), resolved = TRUE))
  }
  ## n_ED <- Binomial(n_E, p), n_EA <- n_E - n_ED
  if (term_in %in% names(dat$equations) &&
      term_out %in% odin_depends(dat, term_in)) {
    binomial <- binomial_args(odin_equation_rhs(dat, term_in))
    if (!is.null(binomial) && identical(binomial$size, as.name(term_out))) {
      return(list(value = deparse_str(binomial$prob), resolved = TRUE))
    }
    return(list(value = term_in, resolved = FALSE))
  }
  NULL
}


## In a two-way split where only one fraction is known (n_ED is
## Binomial(n_E, p), n_EA is whatever is left), the other is 1 - p
complement_fractions <- function(flows, resolved) {
  for (from in unique(flows$from[!is.na(flows$frac)])) {
    i <- which(flows$from == from & !is.na(flows$frac))
    if (length(i) == 2 && sum(resolved[i]) == 1) {
      known <- i[resolved[i]]
      unknown <- i[!resolved[i]]
      flows$frac[[unknown]] <- deparse_str(
        call("-", 1, wrap_sum(str2lang(flows$frac[[known]]))))
    }
  }
  flows
}


wrap_sum <- function(expr) {
  if (is_call_to(expr, "+", 2) || is_call_to(expr, "-", 2)) {
    call("(", expr)
  } else {
    expr
  }
}


## Is a Binomial size drawn from compartment `from`: either `from`
## itself or what is left of it after other draws, e.g. S - n_SI
is_draw_from <- function(size, from) {
  terms <- additive_terms(size)
  positive <- Filter(function(x) x$sign > 0, terms)
  length(positive) == 1 && identical(positive[[1]]$expr, as.name(from))
}


binomial_args <- function(expr) {
  if (!is.call(expr) || !identical(expr[[1]], as.name("Binomial"))) {
    return(NULL)
  }
  args <- as.list(expr)[-1]
  nms <- names(args) %||% rep("", length(args))
  size <- if ("size" %in% nms) args$size else args[nms == ""][[1]]
  prob <- if ("prob" %in% nms) args$prob else args[nms == ""][[2 - ("size" %in% nms)]]
  list(size = size, prob = prob)
}


## The conventional label for a flow: the per-capita rate out of `from`.
##   ODE:      mu * E                                  -> mu
##             beta * S * I / N                        -> beta * I / N
##   discrete: n_IR <- Binomial(I, 1 - exp(-gamma * dt)) -> gamma
## Inflows, and terms that are not proportional to `from`, are left alone.
per_capita_rate <- function(term, from, dat) {
  if (is.na(from)) {
    return(term)
  }
  if (dat$time == "discrete") {
    rate <- discrete_rate(term, from, dat)
    if (!is.null(rate)) {
      return(deparse_str(rate))
    }
  }
  compartment <- as.name(from)
  parts <- product_parts(str2lang(term))
  i <- Position(function(x) identical(x, compartment), parts$num)
  if (is.na(i)) {
    return(term)
  }
  parts$num <- parts$num[-i]
  deparse_str(product_build(parts))
}


## The rate behind a discrete-time flow, following the equations that
## compute it:
##   n <- Binomial(S, 1 - exp(-r * dt))                -> r
##   n <- Binomial(S, p), p <- 1 - exp(-r * dt)        -> r
##   n_S <- Binomial(S, 1 - exp(-(a + b) * dt))
##   n_SI <- Binomial(n_S, a / (a + b))                -> a
##   n_SV <- n_S - n_SI                                -> b
## Returns NULL if the flow is not built this way.
discrete_rate <- function(name, from, dat) {
  rhs <- odin_equation_rhs(dat, name)
  if (is.null(rhs)) {
    return(NULL)
  }
  rhs <- drop_parens(rhs)
  binomial <- binomial_args(rhs)
  if (!is.null(binomial)) {
    if (is_draw_from(binomial$size, from)) {
      return(probability_to_rate(binomial$prob, dat))
    }
    if (is.name(binomial$size)) {
      total <- discrete_rate(as.character(binomial$size), from, dat)
      if (!is.null(total)) {
        return(scale_rate(total, binomial$prob))
      }
    }
    return(NULL)
  }
  if (is_call_to(rhs, "-", 2) && is.name(rhs[[2]]) && is.name(rhs[[3]])) {
    total <- discrete_rate(as.character(rhs[[2]]), from, dat)
    other <- discrete_rate(as.character(rhs[[3]]), from, dat)
    if (!is.null(total) && !is.null(other)) {
      return(subtract_rate(total, other))
    }
  }
  NULL
}


## r from a probability written as 1 - exp(-r * dt), possibly via a
## named equation; otherwise the probability as given
probability_to_rate <- function(prob, dat) {
  rate_from_probability(prob, dat) %||% prob
}


rate_from_probability <- function(prob, dat) {
  expr <- drop_parens(prob)
  if (is.name(expr)) {
    rhs <- odin_equation_rhs(dat, as.character(expr))
    return(if (is.null(rhs)) NULL else rate_from_probability(rhs, dat))
  }
  if (!(is_call_to(expr, "-", 2) && identical(expr[[2]], 1) &&
        is_call_to(drop_parens(expr[[3]]), "exp", 1))) {
    return(NULL)
  }
  terms <- additive_terms(drop_parens(expr[[3]])[[2]])
  if (length(terms) != 1 || terms[[1]]$sign > 0) {
    return(NULL)
  }
  parts <- product_parts(terms[[1]]$expr)
  i <- Position(function(x) identical(x, quote(dt)), parts$num)
  if (is.na(i)) {
    return(NULL)
  }
  parts$num <- parts$num[-i]
  drop_parens(product_build(parts))
}


## The rate of a fraction `frac` of a flow at rate `total`, cancelling
## a / (a + b) of a + b down to a
scale_rate <- function(total, frac) {
  parts <- product_parts(frac)
  total_str <- deparse_str(drop_parens(total))
  i <- Position(function(x) deparse_str(drop_parens(x)) == total_str,
                parts$den)
  if (is.na(i)) {
    return(product_build(list(num = c(list(total), parts$num),
                              den = parts$den)))
  }
  parts$den <- parts$den[-i]
  drop_parens(product_build(parts))
}


## total - other, cancelling matching terms: (a + b) - a is b
subtract_rate <- function(total, other) {
  key <- function(terms) {
    vapply(terms, function(x) paste(x$sign, deparse_str(x$expr)), "")
  }
  t <- additive_terms(total)
  o <- additive_terms(other)
  if (!multiset_within(key(o), key(t))) {
    return(call("-", total, wrap_sum(other)))
  }
  keep <- t[match(multiset_remove(key(t), key(o)), key(t))]
  if (length(keep) == 0) {
    return(0)
  }
  Reduce(function(a, b) {
    call(if (b$sign > 0) "+" else "-", a, b$expr)
  }, keep[-1], if (keep[[1]]$sign > 0) keep[[1]]$expr else
    call("-", keep[[1]]$expr))
}


##' Find the outputs of an odin model, and what each measures: a flow
##' (e.g. incidence) or a compartment (e.g. prevalence).
##'
##' Two kinds of output are found:
##'
##' * `output()` equations, in continuous-time models;
##' * variables that count a flow rather than hold people, e.g.
##'   `update(inc) <- inc + n_SI`, often with
##'   `initial(inc, zero_every = 1)`, or `deriv(cum_inc) <- beta * S * I / N`.
##'   These are never drawn as compartments.
##'
##' An output measures a flow when it is the flow's term, or a sum of
##' flows' terms, as written in the model (`beta * S * I / N`, or the
##' `n_SI` a counter adds), and measures a compartment when it is
##' otherwise in proportion to one or more compartments (`I / N`). With
##' `outputs = TRUE`, [flodin()] draws each as a dashed line from that
##' flow or compartment to a label.
##'
##' @title Find the outputs of an odin model
##'
##' @inheritParams flodin_flows
##'
##' @return A `data.frame` with one row per output and flow or
##'   compartment it measures, and columns `name`, `kind` (`"flow"`,
##'   `"compartment"`, or `"other"` for an output that is neither),
##'   `from`, `to` and `term` (the flow, as in [flodin_flows()], for
##'   `kind = "flow"`) and `compartment`.
##'
##' @export
##' @examples
##' flodin_outputs({
##'   deriv(S) <- -beta * S * I / N
##'   deriv(I) <- beta * S * I / N - gamma * I
##'   deriv(R) <- gamma * I
##'   output(incidence) <- beta * S * I / N
##'   output(prevalence) <- I / N
##'   initial(S) <- N - 1
##'   initial(I) <- 1
##'   initial(R) <- 0
##'   N <- parameter(1000)
##'   beta <- parameter(0.2)
##'   gamma <- parameter(0.1)
##' })
flodin_outputs <- function(expr, input_type = NULL) {
  call <- environment()
  dat <- odin_parse_model(rlang::enquo(expr), input_type, call)
  model_outputs(dat, model_flows(dat))
}


model_outputs <- function(dat, flows) {
  written <- attr(flows, "written") %||% flows$term
  key <- function(term) {
    f <- factor_strings(term)
    paste(c(sort(f$num), "/", sort(f$den)), collapse = "\r")
  }
  key_written <- vapply(written, key, "", USE.NAMES = FALSE)
  key_term <- vapply(flows$term, key, "", USE.NAMES = FALSE)
  ## the flows a term is, preferring the term as written where it arrives
  flows_of <- function(term) {
    k <- key(term)
    i <- which(key_written == k)
    if (length(i) == 0) which(key_term == k) else i
  }
  rows <- list()
  add <- function(name, kind, from = NA, to = NA, compartment = NA,
                  term = NA) {
    rows[[length(rows) + 1]] <<- data.frame(
      name = name, kind = kind, from = as.character(from),
      to = as.character(to), term = as.character(term),
      compartment = as.character(compartment))
  }
  add_flows <- function(name, terms) {
    i <- lapply(terms, flows_of)
    if (length(i) == 0 || any(lengths(i) == 0)) {
      return(FALSE)
    }
    i <- unique(unlist(i))
    add(name, "flow", flows$from[i], flows$to[i], term = flows$term[i])
    TRUE
  }
  for (name in names(dat$counters)) {
    if (!add_flows(name, dat$counters[[name]])) {
      add(name, "other")
    }
  }
  for (name in dat$output) {
    terms <- additive_terms(odin_equation_rhs(dat, name))
    if (all(vapply(terms, function(x) x$sign > 0, TRUE)) &&
        add_flows(name, vapply(terms, function(x) deparse_str(x$expr), ""))) {
      next
    }
    ## in proportion to the compartments in its numerator
    comps <- unique(unlist(lapply(terms, function(x) {
      num <- unlist(lapply(product_parts(x$expr)$num, all.names))
      intersect(dat$variables, num)
    })))
    if (length(comps) > 0) {
      add(name, "compartment", compartment = comps)
    } else {
      add(name, "other")
    }
  }
  if (length(rows) == 0) {
    return(data.frame(name = character(), kind = character(),
                      from = character(), to = character(),
                      term = character(), compartment = character()))
  }
  ret <- do.call(rbind, rows)
  rownames(ret) <- NULL
  ret
}


##' Find the compartments that appear in the rate of a flow between
##' other compartments: in an epidemic model, the infectious ones (I
##' appears in the force of infection `beta * I / N`).
##'
##' Each rate is followed through the model's equations, so
##' `lambda <- beta * I / N` makes I infectious wherever `lambda` is
##' used. Denominators are ignored, so normalising by a population
##' total `N <- S + E + I + R` does not make every compartment
##' infectious; neither do inflows and outflows (e.g. births in
##' proportion to the total population), nor a compartment appearing in
##' the rate of its own outflow.
##'
##' @title Find the compartments that drive flows
##'
##' @inheritParams flodin_flows
##'
##' @return A character vector of compartment names, in the order the
##'   model declares them.
##'
##' @export
##' @examples
##' flodin_infectious({
##'   deriv(S) <- -beta * S * I / N
##'   deriv(I) <- beta * S * I / N - gamma * I
##'   deriv(R) <- gamma * I
##'   initial(S) <- N - 1
##'   initial(I) <- 1
##'   initial(R) <- 0
##'   N <- parameter(1000)
##'   beta <- parameter(0.2)
##'   gamma <- parameter(0.1)
##' })
flodin_infectious <- function(expr, input_type = NULL) {
  call <- environment()
  dat <- odin_parse_model(rlang::enquo(expr), input_type, call)
  rate_compartments(dat, model_flows(dat))
}


rate_compartments <- function(dat, flows) {
  between <- flows[!is.na(flows$from) & !is.na(flows$to) &
                     flows$from != flows$to, ]
  found <- character()
  for (i in seq_len(nrow(between))) {
    used <- numerator_symbols(str2lang(between$rate[[i]]), dat)
    found <- c(found, setdiff(used, between$from[[i]]))
  }
  dat$variables[dat$variables %in% found]
}


## Compartments a rate depends on, following equations but skipping
## denominators (population totals) and the size of a Binomial draw
numerator_symbols <- function(expr, dat, seen = character()) {
  expr <- drop_parens(strip_index(expr))
  if (is.name(expr)) {
    name <- as.character(expr)
    if (name %in% dat$variables) {
      return(name)
    }
    if (name %in% seen) {
      return(character())
    }
    rhs <- odin_equation_rhs(dat, name)
    if (is.null(rhs)) {
      return(character())
    }
    return(numerator_symbols(rhs, dat, c(seen, name)))
  }
  if (!is.call(expr)) {
    return(character())
  }
  if (is_call_to(expr, "/", 2)) {
    return(numerator_symbols(expr[[2]], dat, seen))
  }
  binomial <- binomial_args(expr)
  if (!is.null(binomial)) {
    return(numerator_symbols(binomial$prob, dat, seen))
  }
  unique(unlist(lapply(as.list(expr)[-1], numerator_symbols, dat, seen)))
}


## The direction strata are linked in: "forward" if a compartment takes
## a flow from the stratum before (e.g. `n_age[i - 1]` arriving in
## ageing), "backward" if from the one after (`n[i + 1]`)
strata_direction <- function(dat) {
  backward <- FALSE
  visit <- function(expr) {
    if (!is.call(expr)) {
      return()
    }
    if (is_call_to(expr, "[") && length(expr) > 2) {
      idx <- expr[[3]]
      if (is_call_to(idx, "+") && identical(idx[[2]], quote(i))) {
        backward <<- TRUE
      }
    }
    lapply(as.list(expr)[-1], visit)
  }
  for (eq in odin_compartment_equations(dat)) {
    visit(eq$src$value[[3]])
  }
  if (backward) "backward" else "forward"
}


## Equations that change over time: those depending on `time`, or on
## an interpolated value, directly or through other equations
time_varying <- function(dat) {
  is_interpolated <- function(x) {
    is_call_to(dat$equations[[x]]$rhs$expr, "OdinInterpolateEval")
  }
  names(dat$equations)[vapply(names(dat$equations), function(x) {
    deps <- c(x, odin_depends(dat, x))
    "time" %in% deps || any(vapply(deps, is_interpolated, TRUE))
  }, TRUE)]
}


## Mark time-varying quantities in a rate, e.g. "beta * I" becomes
## "beta(t) * I"
mark_time_varying <- function(rate, vary) {
  if (is.na(rate) || length(vary) == 0) {
    return(rate)
  }
  mark <- function(expr) {
    if (is.symbol(expr) && as.character(expr) %in% vary) {
      return(call(as.character(expr), quote(t)))
    }
    if (is.call(expr)) {
      ## leave the function name alone
      expr[-1] <- lapply(as.list(expr)[-1], mark)
    }
    expr
  }
  deparse_str(mark(str2lang(rate)))
}
