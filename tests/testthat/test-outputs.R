test_that("output() equations are not drawn as compartments", {
  code <- eval(bquote(flodin(.(sir_outputs))))
  expect_no_match(code, "incidence <- node(", fixed = TRUE)
  expect_no_match(code, "prevalence", fixed = TRUE)
  expect_setequal(flows_of(sir_outputs)$from, c("S", "I"))
})


test_that("counters of flows are not compartments", {
  f <- flows_of(seadrs_counters)
  expect_setequal(unique(c(f$from, f$to)), c("S", "E", "D", "A", "R"))
  ## the split out of E is still found, with prog counting its total
  split <- f[!is.na(f$frac), ]
  expect_equal(split$to, c("A", "D"))
  expect_equal(split$frac, c("1 - p", "p"))
  expect_false(any(is.na(f$from)))
  expect_false(any(is.na(f$to)))
})


test_that("a cumulative counter in a continuous-time model is not a compartment", {
  f <- flows_of(quote({
    deriv(S) <- -beta * S * I / N
    deriv(I) <- beta * S * I / N - gamma * I
    deriv(R) <- gamma * I
    deriv(cum_inc) <- beta * S * I / N
    initial(S) <- N - 1
    initial(I) <- 1
    initial(R) <- 0
    initial(cum_inc) <- 0
    N <- parameter(1000)
    beta <- parameter(0.2)
    gamma <- parameter(0.1)
  }))
  expect_equal(f$from, c("I", "S"))
  expect_equal(f$to, c("R", "I"))
})


test_that("of two variables adding the same term, one read is not a counter", {
  ## I only gains too, but is read by the force of infection
  f <- flows_of(quote({
    deriv(S) <- -beta * S * I / N
    deriv(I) <- beta * S * I / N
    deriv(cum) <- beta * S * I / N
    initial(S) <- N - 1
    initial(I) <- 1
    initial(cum) <- 0
    N <- parameter(1000)
    beta <- parameter(0.2)
  }))
  expect_equal(f$from, "S")
  expect_equal(f$to, "I")
  ## neither is read: the one declared later counts
  f <- flows_of(quote({
    deriv(S) <- -lambda * S
    deriv(I) <- lambda * S
    deriv(cum) <- lambda * S
    initial(S) <- 1
    initial(I) <- 0
    initial(cum) <- 0
    lambda <- parameter()
  }))
  expect_equal(f$to, "I")
})


test_that("a compartment receiving the only copy of a flow is kept", {
  f <- flows_of(quote({
    update(S[]) <- S[i] - n[i]
    update(I) <- I + sum(n)
    initial(S[]) <- 1
    initial(I) <- 0
    n[] <- Binomial(S[i], 0.1)
    n_age <- parameter()
    dim(S, n) <- n_age
  }))
  expect_true("I" %in% f$to)
})


test_that("outputs are classified by what they measure", {
  o <- eval(bquote(flodin_outputs(.(sir_outputs))))
  expect_equal(o$name, c("incidence", "prevalence", "total"))
  expect_equal(o$kind, c("flow", "compartment", "other"))
  expect_equal(o$from, c("S", NA, NA))
  expect_equal(o$to, c("I", NA, NA))
  expect_equal(o$compartment, c(NA, "I", NA))

  o <- eval(bquote(flodin_outputs(.(seadrs_counters))))
  expect_setequal(o$name, c("inc", "cases", "waned", "prog"))
  expect_true(all(o$kind == "flow"))
  expect_equal(o$to[o$name == "cases"], "D")
  ## prog counts the whole outflow from E, so both branches of the split
  expect_setequal(o$to[o$name == "prog"], c("D", "A"))
  expect_equal(o$from[o$name == "waned"], "R")
})


test_that("outputs are only drawn when asked for", {
  code <- eval(bquote(flodin(.(sir_outputs))))
  expect_no_match(code, "output_", fixed = TRUE)
  expect_no_match(code, "at <- function", fixed = TRUE)
})


test_that("outputs are drawn as labelled dashed lines", {
  expect_message(
    code <- eval(bquote(flodin(.(sir_outputs), outputs = TRUE))),
    "total")
  expect_match(code, 'incidence = "incidence"', fixed = TRUE)
  expect_match(code, "flow_S_I <- flowx(S, I, label = rates$S_I)", fixed = TRUE)
  expect_match(code, paste0(
    "output_incidence <- flowy(from = at((flow_S_I$x0 + flow_S_I$x1) / 2, ",
    "flow_S_I$y), length = -ygap / 2, arr_lty = 2, arr_width = 0)"),
    fixed = TRUE)
  expect_match(code, paste0(
    "text(output_incidence$x, output_incidence$y0 - lgap, labels$incidence, ",
    "adj = c(0.5, 1), cex = 0.8)"), fixed = TRUE)
  expect_match(code, paste0(
    "output_prevalence <- flowy(from = I, length = -ygap / 2, pos = 0.5, ",
    "arr_lty = 2, arr_width = 0)"), fixed = TRUE)
  ## room in the extent for the labels
  expect_match(code, "output_incidence$y0 - lgap - lab_h", fixed = TRUE)
  expect_no_match(code, "total", fixed = TRUE)
})


test_that("outputs hang from forks, loops and branches", {
  code <- eval(bquote(flodin(.(seadrs_counters), outputs = TRUE)))
  expect_match(code, "fork_E <- forkx(E, ", fixed = TRUE)
  ## the total of a split on the trunk, one branch on that branch
  expect_match(code, paste0(
    "output_prog <- flowy(from = at((fork_E$from$x1 + fork_E$split$x) / 2, ",
    "fork_E$split$y)"), fixed = TRUE)
  expect_match(code, paste0(
    "output_cases <- flowy(from = at(fork_E$turn1$x + (fork_E$to1$x0 - ",
    "fork_E$turn1$x) / 4, fork_E$turn1$y), length = ygap / 2"), fixed = TRUE)
  expect_match(code, "output_waned <- flowy(from = at(loop1$turn1$x", fixed = TRUE)
})


test_that("an output of a flow out of every compartment hangs from its arrow", {
  code <- flodin({
    deriv(S) <- mu * N - beta * S * I / N - mu * S
    deriv(I) <- beta * S * I / N - gamma * I - mu * I
    deriv(R) <- gamma * I - mu * R
    output(births) <- mu * N
    output(deaths) <- mu * S + mu * I + mu * R
    initial(S) <- N - 1
    initial(I) <- 1
    initial(R) <- 0
    N <- parameter(1000)
    beta <- parameter(0.2)
    gamma <- parameter(0.1)
    mu <- parameter()
  }, outputs = TRUE)
  expect_match(code, "output_deaths <- flowy(from = at(out_all$x, out_all$y)",
               fixed = TRUE)
  expect_match(code, "extent$y0 <- min(extent$y0, output_deaths$y0 - lgap - lab_h)",
               fixed = TRUE)
  ## births come in from outside the box, so its output is drawn there
  expect_match(code, "  output_births <- flowy(from = at((in_S$x0 + in_S$x1) / 2",
               fixed = TRUE)
})


test_that("code with outputs draws with flodia", {
  skip_if_not_installed("flodia")
  models <- list(sir_outputs, seadrs_counters, outputs_spread, quote({
    deriv(S) <- mu * N - beta * S * I / N - mu * S
    deriv(I) <- beta * S * I / N - gamma * I - delta * I
    deriv(R) <- gamma * I - mu * R
    output(births) <- mu * N
    output(disease_deaths) <- delta * I
    initial(S) <- N - 1
    initial(I) <- 1
    initial(R) <- 0
    N <- parameter(1000)
    beta <- parameter(0.2)
    gamma <- parameter(0.1)
    mu <- parameter()
    delta <- parameter()
  }))
  for (model in models) {
    for (group in c(TRUE, FALSE)) {
      code <- suppressMessages(
        eval(bquote(flodin(.(model), outputs = TRUE, group_outflows = .(group)))))
      z <- flodia::flodia_null(flodin_function(code))
      expect_true(all(is.finite(unlist(z[c("x0", "x1", "y0", "y1")]))))
    }
  }
})


test_that("outputs of two flows, two compartments and an import each get lines", {
  expect_equal(
    flodin_outputs(outputs_spread)[c("name", "kind", "from", "to", "compartment")],
    data.frame(name = c("immunised", "immunised", "infected", "infected",
                        "imported"),
               kind = c("flow", "flow", "compartment", "compartment", "flow"),
               from = c("S", "I", NA, NA, NA), to = c("R", "R", NA, NA, "I"),
               compartment = c(NA, NA, "E", "I", NA)))
  code <- eval(bquote(flodin(.(outputs_spread), outputs = TRUE)))
  ## one line per flow, and per compartment, named for it
  expect_match(code, "output_immunised_S_R <- flowy(", fixed = TRUE)
  expect_match(code, "output_immunised_I_R <- flowy(", fixed = TRUE)
  expect_match(code, "output_infected_E <- flowy(from = E, length = -ygap / 2",
               fixed = TRUE)
  expect_match(code, "output_infected_I <- flowy(from = I, length = -ygap / 2",
               fixed = TRUE)
  ## the output of the flow round the outside hangs a quarter of the way
  ## along it, clear of its label in the middle
  expect_match(code, "output_immunised_S_R <- flowy(from = at(loop1$turn1$x + (loop1$turn2$x - loop1$turn1$x) / 4, loop1$turn1$y), length = ygap / 2",
               fixed = TRUE)
  ## sharing I's bottom with the flow to D, I's output is labelled to
  ## the left, away from it
  expect_match(code, "text(output_infected_I$x, output_infected_I$y0 - lgap, labels$infected, adj = c(1, 1), cex = 0.8)",
               fixed = TRUE)
  ## the import comes in from the left, and so does its output
  expect_match(code, "output_imported <- flowx(from = at(in_I$x, in_I$y), length = -xgap / 3",
               fixed = TRUE)
  ## with room for its label's width
  expect_match(code, "output_imported$x0 - lgap - strwidth(labels$imported, cex = 0.8)",
               fixed = TRUE)

  code <- eval(bquote(flodin(.(outputs_spread), outputs = TRUE,
                             orientation = "vertical")))
  expect_match(code, "output_infected_I <- flowx(from = I, length = -xgap / 2",
               fixed = TRUE)
  expect_match(code, "output_imported <- flowy(from = at(in_I$x, in_I$y), length = ygap / 2",
               fixed = TRUE)
  expect_match(code, "output_imported$y1 + lgap + lab_h", fixed = TRUE)
})


test_that("an output of a compartment above the main row hangs up from it", {
  code <- flodin({
    deriv(E) <- -sigma * E
    deriv(D) <- p * sigma * E
    deriv(A) <- (1 - p) * sigma * E
    output(infectious) <- D + A
    initial(E) <- 1
    initial(D) <- 0
    initial(A) <- 0
    sigma <- parameter(0.2)
    p <- parameter(0.5)
  }, outputs = TRUE)
  expect_match(code, "forkx(E, to0 = A, to1 = D", fixed = TRUE)
  expect_match(code, "output_infectious_D <- flowy(from = D, length = ygap / 2",
               fixed = TRUE)
  expect_match(code, "output_infectious_A <- flowy(from = A, length = -ygap / 2",
               fixed = TRUE)
  skip_if_not_installed("flodia")
  expect_no_error(flodia::flodia_null(flodin_function(code)))
})


test_that("an output of a flow with nowhere to hang a line is reported", {
  m <- quote({
    update(S[1]) <- S[1] - n_SI[1] - n_ageS[1]
    update(S[2:n_age]) <- S[i] - n_SI[i] - n_ageS[i] + n_ageS[i - 1]
    update(I[]) <- I[i] + n_SI[i]
    update(aged[]) <- aged[i] + n_ageS[i]
    initial(S[]) <- 100
    initial(I[]) <- 1
    initial(aged[]) <- 0
    n_SI[] <- Binomial(S[i], 1 - exp(-beta * dt))
    n_ageS[] <- Binomial(S[i] - n_SI[i], 1 - exp(-alpha * dt))
    beta <- parameter()
    alpha <- parameter()
    n_age <- parameter()
    dim(S, I, aged, n_SI, n_ageS) <- n_age
  })
  out <- flodin_outputs(m)
  expect_equal(out[c("name", "kind", "from", "to")],
               data.frame(name = "aged", kind = "flow", from = "S", to = "S"))
  ## ageing between strata has no arrow of its own to hang from
  expect_message(code <- eval(bquote(flodin(.(m), outputs = TRUE))),
                 'Not drawing output "aged"')
  expect_no_match(code, "output_aged", fixed = TRUE)
})


test_that("a counter that adds no flow measures something else", {
  out <- flodin_outputs(c(
    "update(S) <- S - n_SI", "update(I) <- I + n_SI",
    "update(noise) <- noise + n_noise",
    "initial(S) <- 100", "initial(I) <- 1",
    "initial(noise, zero_every = 1) <- 0",
    "n_SI <- Binomial(S, 1 - exp(-beta * dt))", "n_noise <- Poisson(1)",
    "beta <- parameter()"), input_type = "text")
  expect_equal(out$name, "noise")
  expect_equal(out$kind, "other")
})
