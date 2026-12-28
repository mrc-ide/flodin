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
  models <- list(sir_outputs, seadrs_counters, quote({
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
