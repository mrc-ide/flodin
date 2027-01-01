structure_of <- function(model) {
  eval(bquote(flodin_structure(.(model))))
}


## An SIR model with the equation for I written as given
sir_written <- function(infected_equation) {
  model <- bquote({
    deriv(S) <- -beta * S * I / N
    .(infected_equation)
    deriv(R) <- gamma * I
    initial(S) <- N - 1
    initial(I) <- 1
    initial(R) <- 0
    N <- parameter(1000)
    beta <- parameter(0.2)
    gamma <- parameter(0.1)
  })
  if ("mu" %in% all.vars(infected_equation)) {
    model[[length(model) + 1]] <- quote(mu <- parameter(0.01))
  }
  model
}


test_that("the structure holds the terms and the flows they make", {
  s <- structure_of(sir_ode)
  expect_equal(names(s),
               c("time", "compartments", "counters", "terms", "flows"))
  expect_equal(s$time, "continuous")
  expect_equal(s$compartments, c("S", "I", "R"))
  expect_equal(s$counters, list(), ignore_attr = TRUE)

  expect_equal(names(s$terms),
               c("equation", "compartment", "sign", "expr", "term",
                 "carry_over", "from", "frac", "expanded_from"))
  expect_equal(s$terms$equation, c("S", "I", "I", "R"))
  expect_equal(s$terms$compartment, c("S", "I", "I", "R"))
  expect_equal(s$terms$sign, c(-1, 1, -1, 1))
  expect_equal(s$terms$expr,
               list(quote(beta * S * I / N), quote(beta * S * I / N),
                    quote(gamma * I), quote(gamma * I)))
  expect_equal(s$terms$term,
               c("beta * S * I/N", "beta * S * I/N", "gamma * I", "gamma * I"))
  expect_false(any(s$terms$carry_over))
  expect_equal(s$terms$from, c(NA, "S", NA, "I"))
  expect_true(all(is.na(s$terms$frac)))
  expect_true(all(is.na(s$terms$expanded_from)))

  f <- eval(bquote(flodin_flows(.(sir_ode))))
  expect_equal(s$flows[names(f)], f, ignore_attr = TRUE)
  expect_equal(s$flows$depends, list("I", character()))
})


test_that("terms keep their indices, and say which equation they are in", {
  s <- structure_of(ageing_ode)
  expect_true(all(s$terms$compartment %in% s$compartments))
  ## each compartment is written as two equations, over index ranges
  expect_gt(length(unique(s$terms$equation)), length(s$compartments))
  indexed <- vapply(s$terms$expr, function(e) "[" %in% all.names(e), TRUE)
  expect_true(any(indexed))
  expect_false(any(grepl("[", s$terms$term, fixed = TRUE)))
  expect_equal(vapply(s$terms$expr, function(e) deparse_str(strip_index(e)),
                      ""),
               s$terms$term)
})


test_that("discrete-time terms mark the state carried over, and splits", {
  s <- structure_of(seadrs_discrete)
  expect_equal(s$time, "discrete")
  carried <- s$terms[s$terms$carry_over, ]
  expect_equal(carried$compartment, s$compartments)
  expect_equal(carried$term, carried$compartment)
  expect_true(all(carried$sign > 0))
  expect_true(all(is.na(carried$from)))

  ## each added term comes from where its flow does, splits included
  added <- s$terms[s$terms$sign > 0 & !s$terms$carry_over, ]
  f <- s$flows[!is.na(s$flows$to), ]
  expect_setequal(paste(added$from, added$compartment),
                  paste(f$from, f$to))
  split <- added[added$compartment %in% c("D", "A"), ]
  expect_equal(split$from, c("E", "E"))
  expect_equal(split$frac, f$frac[match(split$compartment, f$to)])
  expect_false(anyNA(split$frac))
  expect_true(all(is.na(added$frac[!(added$compartment %in% c("D", "A"))])))
})


test_that("counters have no terms and are listed", {
  s <- structure_of(seadrs_counters)
  expect_gt(length(s$counters), 0)
  expect_false(any(names(s$counters) %in% s$compartments))
  expect_false(any(names(s$counters) %in% s$terms$compartment))
})


test_that("a flow depends on the compartments in its rate", {
  s <- structure_of(seadrs_ode)
  f <- s$flows
  infection <- which(f$from %in% "S" & f$to %in% "E")
  expect_setequal(f$depends[[infection]], c("D", "A"))
  expect_equal(unique(unlist(f$depends[-infection])), NULL)
  expect_setequal(unique(unlist(f$depends)),
                  eval(bquote(flodin_infectious(.(seadrs_ode)))))
})


test_that("terms that are zero are not flows", {
  s <- structure_of(quote({
    deriv(S) <- 0
    deriv(I) <- -gamma * I + 0
    initial(S) <- 1
    initial(I) <- 1
    gamma <- parameter(0.1)
  }))
  expect_equal(s$terms$term, "gamma * I")
  expect_equal(nrow(s$flows), 1)
})


test_that("a gain and a loss in one product are multiplied out", {
  separate <- sir_written(quote(deriv(I) <- beta * S * I / N - gamma * I))
  for (eq in list(quote(deriv(I) <- I * (beta * S / N - gamma)),
                  quote(deriv(I) <- (beta * S / N - gamma) * I),
                  quote(deriv(I) <- I * (beta * S - gamma * N) / N))) {
    model <- sir_written(eq)
    expect_equal(flows_of(model), flows_of(separate))
    expect_equal(eval(bquote(flodin(.(model)))),
                 eval(bquote(flodin(.(separate)))))
    s <- structure_of(model)
    expect_equal(s$terms$sign, c(-1, 1, -1, 1))
    expect_equal(s$terms$from, c(NA, "S", NA, "I"))
    expect_equal(s$terms$expanded_from,
                 c(NA, deparse_str(eq[[3]]), deparse_str(eq[[3]]), NA))
  }
  s <- structure_of(sir_written(quote(deriv(I) <- I * (beta * S / N - gamma))))
  expect_equal(s$terms$expr[2:3], list(quote(I * beta * S / N),
                                       quote(I * gamma)))
  ## the pieces take the string of the term they pair with
  expect_equal(s$terms$term[2:3], c("beta * S * I/N", "gamma * I"))
  expect_equal(structure_of(separate)$terms$expanded_from, rep(NA_character_, 4))
})


test_that("a piece that pairs with nothing comes along with the others", {
  f <- flows_of(sir_written(quote(deriv(I) <- I * (beta * S / N - gamma - mu))))
  expect_equal(f$from, c("I", "I", "S"))
  expect_equal(f$to, c("R", NA, "I"))
  expect_equal(f$rate, c("gamma", "mu", "beta * I/N"))
})


test_that("factored array equations are multiplied out with their indices", {
  s <- structure_of(quote({
    dim(S, I, R, N0) <- n
    dim(C, foi) <- c(n, n)
    foi[, ] <- beta * C[i, j] * I[j] / N0[j]
    deriv(S[]) <- -S[i] * sum(foi[i, ]) - alpha * S[i] * I[i] / N0[i]
    deriv(I[]) <- I[i] * (alpha * S[i] / N0[i] - gamma) + S[i] * sum(foi[i, ])
    deriv(R[]) <- gamma * I[i]
    initial(S[]) <- N0[i]
    initial(I[]) <- 0
    initial(R[]) <- 0
    n <- parameter(2, type = "integer", constant = TRUE)
    N0 <- parameter()
    C <- parameter()
    alpha <- parameter(0.05)
    beta <- parameter(0.1)
    gamma <- parameter(0.25)
  }))
  t <- s$terms[s$terms$compartment == "I", ]
  expect_equal(t$expr, list(quote(I[i] * alpha * S[i] / N0[i]),
                            quote(I[i] * gamma),
                            quote(S[i] * sum(foi[i, ]))))
  expect_equal(t$sign, c(1, -1, 1))
  expect_equal(t$from, c("S", NA, "S"))
  expect_equal(s$flows$from, c("S", "S", "I"))
  expect_equal(s$flows$to, c("I", "I", "R"))
})


## Two routes of infection, the second at a reduced rate
reduced <- function(route, outflow, target = "E") {
  x <- as.name(target)
  progress <- if (target == "E") {
    list(quote(deriv(I) <- sigma * E - gamma * I), quote(initial(I) <- 0))
  }
  leave <- if (target == "E") quote(sigma * E) else quote(gamma * I)
  equations <- c(
    list(quote(deriv(S) <- -beta * S * I / N),
         bquote(deriv(V) <- .(outflow)),
         bquote(deriv(.(x)) <- beta * S * I / N + .(route) - .(leave)),
         bquote(initial(.(x)) <- 0)),
    progress,
    as.list(quote({
      initial(S) <- N * (1 - p)
      initial(V) <- N * p
      N <- parameter(1000)
      p <- parameter(0.5)
      beta <- parameter(0.5)
      gamma <- parameter(0.25)
    }))[-1])
  ## odin2 rejects equations that nothing uses
  extra <- list(eff = quote(eff <- parameter(0.8)),
                red = quote(red <- parameter(0.4)),
                beta_v = quote(beta_v <- (1 - eff) * beta),
                sigma = quote(sigma <- parameter(0.2)))
  used <- unique(unlist(lapply(equations, all.vars)))
  if ("beta_v" %in% used) {
    used <- c(used, "eff")
  }
  as.call(c(as.name("{"), equations, unname(extra[names(extra) %in% used])))
}


test_that("fractions and reduced rates are not multiplied out", {
  cases <- list(
    ## pairs as written
    list(quote((1 - eff) * beta * V * I / N),
         quote(-(1 - eff) * beta * V * I / N), "E"),
    ## doesn't pair, and has a number in the sum
    list(quote((1 - eff) * beta * V * I / N), quote(-beta_v * V * I / N),
         "E"),
    list(quote((1 - eff) * beta * V * I / N), quote(-beta_v * V * I / N),
         "I"),
    ## a difference of rates, whose pieces are both terms of V: the loss
    ## isn't proportional to E alone
    list(quote((beta - red) * V * I / N),
         quote(-beta * V * I / N + red * V * I / N), "E"),
    ## nor, into I, is it a flow back to V
    list(quote((beta - red) * V * I / N),
         quote(-beta * V * I / N + red * V * I / N), "I"))
  for (x in cases) {
    s <- structure_of(reduced(x[[1]], x[[2]], x[[3]]))
    expect_true(all(is.na(s$terms$expanded_from)))
    expect_true(deparse_str(x[[1]]) %in% s$terms$term)
  }
})


test_that("a split written with (1 - p), and a difference of compartments, are left alone", {
  s <- structure_of(quote({
    lambda <- beta * I / N
    deriv(S) <- -lambda * S
    deriv(I) <- (1 - q) * beta * S * I / N - gamma * I
    deriv(A) <- q * beta * S * I / N - gamma * A
    initial(S) <- N
    initial(I) <- 0
    initial(A) <- 0
    N <- parameter(1000)
    q <- parameter(0.4)
    beta <- parameter(0.5)
    gamma <- parameter(0.25)
  }))
  expect_true(all(is.na(s$terms$expanded_from)))

  s <- structure_of(quote({
    deriv(I) <- beta * I * (N - I - R) / N - gamma * I
    deriv(R) <- gamma * I
    initial(I) <- 0
    initial(R) <- 0
    N <- parameter(1000)
    beta <- parameter(0.5)
    gamma <- parameter(0.25)
  }))
  expect_true(all(is.na(s$terms$expanded_from)))
  expect_equal(s$terms$term[[1]], "beta * I * (N - I - R)/N")
})


test_that("grouped outflows are recorded as multiplied out", {
  s <- structure_of(quote({
    deriv(S) <- -beta * S * I / N
    deriv(E) <- beta * S * I / N - (sigma + mu) * E
    deriv(I) <- sigma * E - gamma * I
    initial(S) <- N - 1
    initial(E) <- 0
    initial(I) <- 1
    N <- parameter(1000)
    beta <- parameter()
    sigma <- parameter()
    gamma <- parameter()
    mu <- parameter()
  }))
  t <- s$terms[!is.na(s$terms$expanded_from), ]
  expect_equal(t$term, c("sigma * E", "mu * E"))
  expect_equal(t$sign, c(-1, -1))
  expect_equal(t$expanded_from, rep("(sigma + mu) * E", 2))
})


test_that("factors in both the numerator and the denominator cancel", {
  p <- cancel_factors(product_parts(quote(I * gamma * N / N / M)))
  expect_equal(deparse_str(product_build(p)), "I * gamma/M")
  p <- cancel_factors(product_parts(quote(a * b / c)))
  expect_equal(deparse_str(product_build(p)), "a * b/c")
})


test_that("a product holding an if is rebuilt with it in brackets", {
  p <- product_parts(quote((if (a > 0) b else c) * x))
  expect_equal(eval(str2lang(deparse_str(product_build(p))),
                    list(a = 1, b = 2, c = 3, x = 5)), 10)
})


test_that("a split has to account for the whole outflow", {
  ## p and 1 - p; and p and q where q is defined as 1 - p
  whole <- flodin_flows({
    deriv(S) <- -beta * S * I
    deriv(E) <- beta * S * I - sigma * E
    deriv(I) <- p * sigma * E - gamma * I
    deriv(A) <- q * sigma * E - gamma * A
    initial(S) <- 1
    initial(E) <- 0
    initial(I) <- 0
    initial(A) <- 0
    q <- 1 - p
    p <- parameter(0.6)
    beta <- parameter(0.5)
    sigma <- parameter(0.2)
    gamma <- parameter(0.25)
  })
  split <- whole[!is.na(whole$frac), ]
  expect_equal(split$from, c("E", "E"))
  expect_equal(split$to, c("I", "A"))
  expect_equal(split$frac, c("p", "q"))
  expect_false(any(whole$from %in% "E" & is.na(whole$to)))

  ## births to infected mothers are in proportion to deaths, but aren't
  ## people leaving I
  vertical <- flodin_flows({
    deriv(S) <- b * S - beta * S * I - mu * S
    deriv(I) <- beta * S * I - mu * I
    deriv(J) <- q * mu * I - mu * J
    initial(S) <- 1
    initial(I) <- 0
    initial(J) <- 0
    b <- parameter(0.05)
    q <- parameter(0.3)
    beta <- parameter(0.5)
    mu <- parameter(0.05)
  })
  expect_true(all(is.na(vertical$frac)))
  births <- vertical[vertical$term == "q * mu * I", ]
  expect_equal(births$from, NA_character_)
  expect_equal(births$to, "J")
  deaths <- vertical[vertical$term == "mu * I", ]
  expect_equal(deaths$from, "I")
  expect_equal(deaths$to, NA_character_)

  ## nor are two for every one that leaves, or fractions that fall short
  for (code in list(
    quote({
      deriv(L) <- -sigma * L
      deriv(A) <- 2 * sigma * L - mu * A
      initial(L) <- 1
      initial(A) <- 0
      sigma <- parameter(0.2)
      mu <- parameter(0.1)
    }),
    quote({
      deriv(L) <- -sigma * L
      deriv(A) <- p * sigma * L - mu * A
      deriv(B) <- r * sigma * L - mu * B
      initial(L) <- 1
      initial(A) <- 0
      initial(B) <- 0
      p <- parameter(0.2)
      r <- parameter(0.3)
      sigma <- parameter(0.2)
      mu <- parameter(0.1)
    }))) {
    f <- flodin_flows(!!code)
    expect_true(all(is.na(f$frac)))
    expect_equal(f$to[f$from %in% "L"], NA_character_)
    expect_equal(f$term[f$from %in% "L"], "sigma * L")
  }

  ## the terms say the same
  s <- flodin_structure({
    deriv(S) <- b * S - beta * S * I - mu * S
    deriv(I) <- beta * S * I - mu * I
    deriv(J) <- q * mu * I - mu * J
    initial(S) <- 1
    initial(I) <- 0
    initial(J) <- 0
    b <- parameter(0.05)
    q <- parameter(0.3)
    beta <- parameter(0.5)
    mu <- parameter(0.05)
  })
  births <- s$terms[s$terms$term == "q * mu * I", ]
  expect_equal(births$from, NA_character_)
  expect_equal(births$frac, NA_character_)
})


test_that("a discrete split is complete when the draws add up", {
  code <- quote({
    update(E) <- E - n_E
    update(I) <- I + n_EI - n_I
    update(A) <- A + n_EA - n_A
    update(R) <- R + n_ER + n_I + n_A
    n_E <- Binomial(E, 1 - exp(-sigma * dt))
    n_EI <- Binomial(n_E, p)
    n_EA <- Binomial(n_E - n_EI, r)
    n_ER <- n_E - n_EI - n_EA
    n_I <- Binomial(I, 1 - exp(-gamma * dt))
    n_A <- Binomial(A, 1 - exp(-gamma * dt))
    initial(E) <- 10
    initial(I) <- 0
    initial(A) <- 0
    initial(R) <- 0
    p <- parameter(0.5)
    r <- parameter(0.5)
    sigma <- parameter(0.2)
    gamma <- parameter(0.25)
  })
  f <- flodin_flows(!!code)
  expect_equal(f$to[f$from %in% "E"], c("I", "A", "R"))
  expect_false(anyNA(f$frac[f$from %in% "E"]))

  ## without the remainder, the draws don't account for n_E
  short <- quote({
    update(E) <- E - n_E
    update(I) <- I + n_EI - n_I
    n_E <- Binomial(E, 1 - exp(-sigma * dt))
    n_EI <- Binomial(n_E, p)
    n_I <- Binomial(I, 1 - exp(-gamma * dt))
    initial(E) <- 10
    initial(I) <- 0
    p <- parameter(0.5)
    sigma <- parameter(0.2)
    gamma <- parameter(0.25)
  })
  f <- flodin_flows(!!short)
  expect_true(all(is.na(f$frac)))
  expect_equal(f$to[f$from %in% "E"], NA_character_)
  expect_equal(f$from[f$to %in% "I"], NA_character_)
})


test_that("the test values of a term follow the model's equations", {
  dat <- odin_parse_model(rlang::quo({
    deriv(S) <- -lambda * S
    deriv(I) <- lambda * S - gamma * I
    initial(S) <- 1
    initial(I) <- 0
    lambda <- beta * I / N
    N <- S + I
    q <- 1 - p
    beta <- parameter(0.5)
    gamma <- interpolate(tt, yy, "linear")
    tt <- parameter()
    yy <- parameter()
    dim(tt, yy) <- 2
    p <- parameter(0.5)
    x <- p + q
    deriv(Z) <- x - x * Z
    initial(Z) <- 0
  }), NULL, NULL)
  value <- term_evaluator(dat, 1)
  expect_equal(value(quote(p + q)), 1)
  expect_equal(value(quote(x)), 1)
  expect_equal(value(quote(lambda * N)), value(quote(beta * I)))
  ## what can't be evaluated has a value all the same, and a different
  ## one in the next set
  expect_true(is.finite(value(quote(gamma))))
  expect_false(value(quote(p)) == term_evaluator(dat, 2)(quote(p)))
  expect_true(split_complete(c("p * gamma * I", "q * gamma * I"),
                             "gamma * I", dat))
  expect_false(split_complete("p * gamma * I", "gamma * I", dat))
  expect_false(split_complete(c("p * gamma * I", "beta * gamma * I"),
                              "gamma * I", dat))
})
