test_that("flows of a simple SIR ODE model", {
  f <- flows_of(sir_ode)
  expect_equal(f$from, c("I", "S"))
  expect_equal(f$to, c("R", "I"))
  expect_equal(f$term, c("gamma * I", "beta * S * I/N"))
  expect_equal(f$rate, c("gamma", "beta * I/N"))
  expect_equal(f$frac, c(NA_character_, NA_character_))
})


test_that("labels drop the source compartment", {
  f <- flows_of(seadrs_ode)
  rate <- function(from, to) {
    i <- which(f$from %in% from & f$to %in% to)
    unique(f$rate[i])
  }
  expect_equal(rate("S", "E"), "beta * (D + A)/N")
  expect_equal(rate("R", "S"), "omega")
  expect_equal(rate(c("S", "E", "D", "A", "R"), NA), "mu")
})


test_that("inflows keep their term as written", {
  f <- flows_of(seadrs_ode)
  births <- f[is.na(f$from), ]
  expect_equal(births$to, "S")
  expect_equal(births$rate, "mu * N")
})


test_that("outflows not proportional to a compartment are left alone", {
  f <- flodin_flows({
    deriv(S) <- -v
    deriv(V) <- v
    initial(S) <- 1
    initial(V) <- 0
    v <- parameter()
  })
  expect_equal(f$from, "S")
  expect_equal(f$to, "V")
  expect_equal(f$rate, "v")
})


test_that("ODE splits are found from common factors", {
  f <- flows_of(seadrs_ode)
  split <- f[!is.na(f$frac), ]
  expect_equal(split$from, c("E", "E"))
  expect_equal(split$to, c("A", "D"))
  expect_equal(split$rate, c("sigma", "sigma"))
  expect_equal(split$frac, c("1 - p", "p"))
  ## the shared outflow is not also listed as a separate outflow
  expect_false(any(f$from == "E" & is.na(f$to) & f$term == "sigma * E"))
})


test_that("discrete splits are found from equation dependencies", {
  f <- flows_of(seadrs_discrete)
  split <- f[!is.na(f$frac), ]
  expect_equal(split$from, c("E", "E"))
  expect_equal(split$to, c("A", "D"))
  expect_equal(split$term, c("n_E", "n_E"))
  expect_equal(split$rate, c("sigma", "sigma"))
  expect_equal(split$frac, c("1 - p", "p"))
})


test_that("discrete flows are labelled with rates, not probabilities", {
  f <- flows_of(seadrs_discrete)
  ## via a named probability, p_SE <- 1 - exp(-beta * (D + A) / 1000 * dt)
  expect_equal(f$rate[f$from == "S"], "beta * (D + A)/1000")
  ## inline
  expect_equal(f$rate[f$from == "R"], "omega")
  expect_false(anyNA(f$from))
  expect_false(anyNA(f$to))
})


test_that("arrays are treated as single compartments", {
  f <- flows_of(sir_age)
  expect_equal(f$from, c("I", "S"))
  expect_equal(f$to, c("R", "I"))
  expect_equal(f$rate, c("gamma", "beta * sum(I)/sum(S0)"))
})


test_that("models can be given as text", {
  code <- c("initial(x) <- 1",
            "initial(y) <- 0",
            "deriv(x) <- -alpha * x",
            "deriv(y) <- alpha * x",
            "alpha <- parameter()")
  f <- flodin_flows(code)
  expect_equal(f$from, "x")
  expect_equal(f$to, "y")
  expect_equal(f$rate, "alpha")
})


test_that("additive terms handle leading unary minus in products", {
  terms <- additive_terms(quote(-a * b / c + d - (e - f)))
  expect_equal(vapply(terms, function(x) x$sign, 1), c(-1, 1, -1, 1))
  expect_equal(vapply(terms, function(x) deparse_str(x$expr), ""),
               c("a * b/c", "d", "e", "f"))
})


test_that("products can be decomposed and rebuilt", {
  parts <- product_parts(quote(a * (b + c) / (d * e)))
  expect_equal(parts$num, list(quote(a), quote(b + c)))
  expect_equal(parts$den, list(quote(d), quote(e)))
  expect_equal(product_build(parts), quote(a * (b + c) / (d * e)))
  expect_equal(product_build(list(num = list(), den = list(quote(x)))),
               quote(1 / x))
})


test_that("competing discrete flows are resolved to their own rates", {
  ## n_S <- Binomial(S, 1 - exp(-(lambda + nu) * dt)), split by
  ## lambda / (lambda + nu) into infection and vaccination
  f <- flows_of(sirs_vaccine_greek)
  expect_equal(f$rate[f$from == "S" & f$to == "I"], "lambda")
  expect_equal(f$rate[f$from == "S" & f$to == "V"], "nu")
  expect_equal(f$rate[f$from == "V"], "delta")
})


test_that("probabilities not of the form 1 - exp(-r * dt) are kept", {
  f <- flodin_flows({
    update(S) <- S - n
    update(I) <- I + n
    initial(S) <- 1
    initial(I) <- 0
    n <- Binomial(S, p)
    p <- parameter()
  })
  expect_equal(f$rate, "p")
})


test_that("rates can be scaled and subtracted symbolically", {
  expect_equal(scale_rate(quote(a + b), quote(a / (a + b))), quote(a))
  expect_equal(scale_rate(quote(r), quote(p)), quote(r * p))
  expect_equal(subtract_rate(quote(a + b), quote(a)), quote(b))
  expect_equal(subtract_rate(quote(a + b - c), quote(b)), quote(a - c))
  expect_equal(subtract_rate(quote(a), quote(b)), quote(a - b))
  expect_equal(subtract_rate(quote(a), quote(a)), 0)
})


test_that("rates are read from 1 - exp(-r * dt) in any arrangement", {
  dat <- list(equations = list())
  expect_equal(probability_to_rate(quote(1 - exp(-gamma * dt)), dat),
               quote(gamma))
  expect_equal(probability_to_rate(quote(1 - exp(-dt * gamma)), dat),
               quote(gamma))
  expect_equal(probability_to_rate(quote(1 - exp(-(a + b) * dt)), dat),
               quote(a + b))
  expect_equal(probability_to_rate(quote(1 - exp(-beta * I / N * dt)), dat),
               quote(beta * I / N))
  expect_equal(probability_to_rate(quote(1 - exp(-gamma)), dat),
               quote(1 - exp(-gamma)))
})


test_that("compartments appearing in rates are found", {
  expect_equal(eval(bquote(flodin_infectious(.(sir_ode)))), "I")
  expect_equal(eval(bquote(flodin_infectious(.(seadrs_ode)))), c("D", "A"))
  ## via a named probability in a discrete-time model
  expect_equal(eval(bquote(flodin_infectious(.(seadrs_discrete)))),
               c("D", "A"))
  ## via lambda, through an intermediate contact array and sum()
  expect_equal(eval(bquote(flodin_infectious(.(seir_age_greek)))), "I")
  ## via a competing-risks split
  expect_equal(eval(bquote(flodin_infectious(.(sirs_vaccine_greek)))), "I")
})


test_that("population totals in denominators do not count", {
  inf <- flodin_infectious({
    deriv(S) <- -beta * S * I / N
    deriv(I) <- beta * S * I / N - gamma * I
    deriv(R) <- gamma * I
    initial(S) <- 999
    initial(I) <- 1
    initial(R) <- 0
    N <- S + I + R
    beta <- parameter()
    gamma <- parameter()
  })
  expect_equal(inf, "I")
})


test_that("inflows, outflows and a compartment's own outflow do not count", {
  inf <- flodin_infectious({
    deriv(S) <- mu * (S + I) - beta * S * S - mu * S
    deriv(I) <- beta * S * S - mu * I * I
    initial(S) <- 1
    initial(I) <- 0
    mu <- parameter()
    beta <- parameter()
  })
  expect_equal(inf, character())
})


test_that("flows between strata are flows from a compartment to itself", {
  f <- flows_of(ageing_discrete)
  self <- f[f$from == f$to, ]
  expect_equal(self$from, c("I", "R", "S"))
  expect_equal(self$rate, rep("alpha", 3))
  ## equations over several index ranges are not double counted
  expect_equal(nrow(f), 5)
  ## the rest of the model is unaffected
  expect_equal(f$rate[f$from == "S" & f$to == "I"], "lambda")
  expect_equal(eval(bquote(flodin_infectious(.(ageing_discrete)))), "I")
})


test_that("binomial draws from what is left of a compartment count", {
  expect_true(is_draw_from(quote(S), "S"))
  expect_true(is_draw_from(quote(S - n_SI), "S"))
  expect_false(is_draw_from(quote(S + I), "S"))
  expect_false(is_draw_from(quote(n_S), "S"))
})


test_that("outflows with grouped rates pair with their inflows (#4)", {
  separate <- flows_of(quote({
    deriv(S) <- -beta * S * I / N
    deriv(E) <- beta * S * I / N - sigma * E - mu * E
    deriv(I) <- sigma * E - gamma * I - mu * I
    deriv(R) <- gamma * I - mu * R
    initial(S) <- N - 1
    initial(E) <- 0
    initial(I) <- 1
    initial(R) <- 0
    N <- parameter(1000)
    beta <- parameter()
    sigma <- parameter()
    gamma <- parameter()
    mu <- parameter()
  }))
  grouped <- flows_of(quote({
    deriv(S) <- -beta * S * I / N
    deriv(E) <- beta * S * I / N - (sigma + mu) * E
    deriv(I) <- sigma * E - (gamma + mu) * I
    deriv(R) <- gamma * I - mu * R
    initial(S) <- N - 1
    initial(E) <- 0
    initial(I) <- 1
    initial(R) <- 0
    N <- parameter(1000)
    beta <- parameter()
    sigma <- parameter()
    gamma <- parameter()
    mu <- parameter()
  }))
  expect_equal(grouped, separate)
  expect_equal(grouped$rate[grouped$from == "E" & grouped$to %in% "I"],
               "sigma")
  expect_equal(grouped$rate[grouped$from == "E" & is.na(grouped$to)], "mu")
})


test_that("grouped rates pair however the product is ordered", {
  f <- flows_of(quote({
    deriv(S) <- -lambda * S
    deriv(I) <- lambda * S - I * (gamma + delta + mu)
    deriv(R) <- gamma * I
    initial(S) <- 100
    initial(I) <- 1
    initial(R) <- 0
    lambda <- parameter()
    gamma <- parameter()
    delta <- parameter()
    mu <- parameter()
  }))
  expect_equal(f$from, c("I", "I", "I", "S"))
  expect_equal(f$to, c("R", NA, NA, "I"))
  expect_equal(f$rate, c("gamma", "delta", "mu", "lambda"))
})


test_that("an outflow with grouped rates can feed a split", {
  f <- flows_of(quote({
    deriv(S) <- -beta * S * (D + A) / N
    deriv(E) <- beta * S * (D + A) / N - (sigma + mu) * E
    deriv(D) <- p * sigma * E - (gamma + mu) * D
    deriv(A) <- (1 - p) * sigma * E - (gamma + mu) * A
    deriv(R) <- gamma * D + gamma * A - mu * R
    initial(S) <- N
    initial(E) <- 0
    initial(D) <- 1
    initial(A) <- 0
    initial(R) <- 0
    N <- parameter()
    beta <- parameter()
    sigma <- parameter()
    p <- parameter()
    gamma <- parameter()
    mu <- parameter()
  }))
  split <- f[!is.na(f$frac), ]
  expect_equal(split$to, c("A", "D"))
  expect_equal(split$rate, c("sigma", "sigma"))
  expect_equal(split$frac, c("1 - p", "p"))
  expect_equal(f$rate[f$from %in% "E" & is.na(f$to)], "mu")
  expect_equal(f$rate[f$from %in% c("D", "A") & f$to %in% "R"],
               c("gamma", "gamma"))
})


test_that("grouped rates are kept when the term pairs as written", {
  f <- flows_of(quote({
    deriv(S) <- -(a + b) * S
    deriv(I) <- (a + b) * S - (gamma + mu) * I
    initial(S) <- 1
    initial(I) <- 0
    a <- parameter()
    b <- parameter()
    gamma <- parameter()
    mu <- parameter()
  }))
  expect_equal(f$from, c("I", "S"))
  expect_equal(f$to, c(NA, "I"))
  ## nothing pairs with gamma * I or mu * I, so the outflow stays as written
  expect_equal(f$rate, c("gamma + mu", "a + b"))
})


test_that("grouped rates pair across strata (ageing)", {
  f <- flows_of(quote({
    deriv(S[1]) <- -lambda * S[1] - (alpha + mu) * S[1]
    deriv(S[2:n_age]) <- -lambda * S[i] + alpha * S[i - 1] - (alpha + mu) * S[i]
    deriv(I[]) <- lambda * S[i] - (gamma + mu) * I[i]
    deriv(R[]) <- gamma * I[i] - mu * R[i]
    initial(S[]) <- 100
    initial(I[]) <- 1
    initial(R[]) <- 0
    lambda <- beta * sum(I) / N
    N <- parameter()
    beta <- parameter()
    gamma <- parameter()
    alpha <- parameter()
    mu <- parameter()
    n_age <- parameter()
    dim(S, I, R) <- n_age
  }))
  expect_equal(f$rate[f$from %in% "S" & f$to %in% "S"], "alpha")
  expect_equal(f$rate[f$from %in% "I" & f$to %in% "R"], "gamma")
})


test_that("rates that vary by stratum keep their index", {
  f <- flows_of(seir_age_greek)
  expect_equal(f$rate[f$from %in% "S"], "lambda[i]")
  expect_equal(f$rate[f$from %in% "E"], "sigma")
  ## in discrete time, through the Binomial's probability
  f <- flodin_flows(c(
    "update(S[]) <- S[i] - n_SI[i]", "update(I[]) <- I[i] + n_SI[i]",
    "initial(S[]) <- 100", "initial(I[]) <- 1",
    "n_SI[] <- Binomial(S[i], 1 - exp(-lambda[i] * dt))",
    "lambda[] <- beta[i] * I[i]", "beta <- parameter()",
    "dim(S, I, n_SI, lambda, beta) <- 2"), input_type = "text")
  expect_equal(f$rate, "lambda[i]")
})


test_that("split fractions and compartments in a rate are indexed too", {
  f <- flows_of(quote({
    deriv(E[]) <- -sigma * E[i]
    deriv(D[]) <- p[i] * sigma * E[i] - beta * D[i] * A[i]
    deriv(A[]) <- (1 - p[i]) * sigma * E[i] + beta * D[i] * A[i]
    initial(E[]) <- 1
    initial(D[]) <- 0
    initial(A[]) <- 0
    sigma <- parameter()
    beta <- parameter()
    p <- parameter()
    n <- parameter()
    dim(E, D, A, p) <- n
  }))
  expect_equal(f$frac[!is.na(f$frac)], c("1 - p[i]", "p[i]"))
  expect_equal(f$rate[f$from %in% "D"], "beta * A[i]")
})


test_that("two-dimensional strata index with both", {
  f <- flodin_flows(c(
    "deriv(S[, ]) <- -lambda[i, j] * S[i, j]",
    "deriv(I[, ]) <- lambda[i, j] * S[i, j]",
    "initial(S[, ]) <- 1", "initial(I[, ]) <- 0", "lambda <- parameter()",
    "a <- parameter()", "b <- parameter()", "dim(S, I, lambda) <- c(a, b)"),
    input_type = "text")
  expect_equal(f$rate, "lambda[i, j]")
})


test_that("arrays summed over or of other dimensions are not indexed", {
  f <- flodin_flows(c(
    "deriv(S[]) <- -beta * S[i] * sum(I) / N - q[1] * S[i]",
    "deriv(I[]) <- beta * S[i] * sum(I) / N",
    "deriv(R[]) <- q[1] * S[i]",
    "initial(S[]) <- 1", "initial(I[]) <- 0", "initial(R[]) <- 0",
    "N <- parameter()", "beta <- parameter()", "q <- parameter()",
    "n <- parameter()", "dim(S, I, R) <- n", "dim(q) <- 3"),
    input_type = "text")
  ## written as in the model, not as odin2 rewrites sum()
  expect_equal(f$rate[f$to %in% "I"], "beta * sum(I)/N")
  expect_equal(f$term[f$to %in% "I"], "beta * S * sum(I)/N")
  expect_equal(f$rate[f$to %in% "R"], "q")
})


test_that("a model with no flows has none, and still draws", {
  m <- c("update(X) <- X", "update(Y) <- Y", "initial(X) <- 1",
         "initial(Y) <- 1")
  f <- flodin_flows(m, input_type = "text")
  expect_equal(nrow(f), 0)
  expect_equal(names(f), c("from", "to", "term", "rate", "frac"))
  code <- flodin(m, input_type = "text")
  expect_no_match(code, "rates <- list(", fixed = TRUE)
  expect_match(code, "X <- node(", fixed = TRUE)
  skip_if_not_installed("flodia")
  expect_no_error(flodia::flodia_null(flodin_function(code)))
})


test_that("counters always leave some compartments to draw", {
  dat <- odin_parse_model(rlang::quo(!!c(
    "update(a) <- a + n", "update(b) <- b + n",
    "initial(a, zero_every = 1) <- 0", "initial(b, zero_every = 1) <- 0",
    "n <- Poisson(1)")), "text", NULL)
  expect_equal(dat$variables, c("a", "b"))
  expect_equal(dat$counters, list())
  dat <- odin_parse_model(rlang::quo(!!c(
    "update(a) <- a + n", "initial(a, zero_every = 1) <- 0",
    "n <- Poisson(1)")), "text", NULL)
  expect_equal(dat$variables, "a")
})
