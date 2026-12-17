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
