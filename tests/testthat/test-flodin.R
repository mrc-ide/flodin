test_that("flodin returns flodia code", {
  code <- eval(bquote(flodin(.(sir_ode), name = "sir")))
  expect_s3_class(code, "flodin_code")
  expect_type(code, "character")
  expect_match(inline_labels(code), "^sir <- function\\(\\) \\{")
  expect_match(inline_labels(code), "flowx(S, I, label = expression(beta * I/N))",
               fixed = TRUE)
  expect_match(inline_labels(code), "flowx(I, R, label = expression(gamma))", fixed = TRUE)
  expect_no_error(parse(text = code))
})


test_that("flodin code prints as plain code", {
  code <- eval(bquote(flodin(.(sir_ode))))
  expect_output(print(code), "model_flodia <- function() {", fixed = TRUE)
})


test_that("labels can be written as strings", {
  code <- eval(bquote(flodin(.(sir_ode), labels = "string")))
  expect_match(inline_labels(code), 'flowx(I, R, label = "gamma")', fixed = TRUE)
})


test_that("forks, loops and in/outflows are generated", {
  code <- eval(bquote(flodin(.(seadrs_ode), group_outflows = FALSE)))
  expect_match(inline_labels(code), paste0(
    "forkx(E, to0 = A, to1 = D, label_from = expression(sigma), ",
    "label_to0 = expression(1 - p), label_to1 = expression(p))"),
    fixed = TRUE)
  expect_match(inline_labels(code), "loop1 <- turny(R, ", fixed = TRUE)
  expect_match(inline_labels(code), "in_S <- flowy(to = S", fixed = TRUE)
  expect_match(inline_labels(code), "out_E <- flowy(from = E", fixed = TRUE)
})


test_that("node layout follows the flow of the model", {
  dat <- odin_parse_model(rlang::quo(!!seadrs_ode), NULL, environment())
  lay <- model_layout(dat$variables, model_flows(dat))
  expect_equal(lay$rank[c("S", "E", "D", "A", "R")],
               c(S = 0, E = 1, D = 2, A = 2, R = 3))
  expect_equal(lay$row[c("S", "D", "A")], c(S = 0, D = 0.5, A = -0.5))
  expect_equal(lay$edges$back, lay$edges$from == "R" & lay$edges$to == "S")
})


test_that("invalid function names are rejected", {
  expect_error(eval(bquote(flodin(.(sir_ode), name = "not valid"))),
               "syntactically valid")
})


test_that("generated code draws with flodia", {
  skip_if_not_installed("flodia")
  for (model in list(sir_ode, seadrs_ode, seadrs_discrete, sir_age,
                    seir_greek, sirs_vaccine_greek, seir_age_greek,
                    ageing_discrete, ageing_ode, outputs_spread,
                    vaccinating_some, sir_vaccine_direct, sirs_vaccine)) {
    f <- flodin_function(eval(bquote(flodin(.(model)))))
    expect_type(f, "closure")
    z <- flodia::flodia_null(f)
    expect_true(all(is.finite(c(z$x0, z$x1, z$y0, z$y1))))
    expect_lt(z$x0, z$x1)
    expect_lt(z$y0, z$y1)
  }
})


test_that("flodin_function needs code that defines a function", {
  skip_if_not_installed("flodia")
  expect_error(flodin_function("1 + 1"), "did not define a function")
})


test_that("array compartments are subscripted and boxed", {
  code <- eval(bquote(flodin(.(seir_age_greek))))
  expect_match(inline_labels(code), "label = expression(S[i])", fixed = TRUE)
  expect_match(inline_labels(code), "stratum <- function() {", fixed = TRUE)
  expect_match(inline_labels(code), "g <- group(stratum", fixed = TRUE)
  expect_match(inline_labels(code), '"i = 1, ..., n_age"', fixed = TRUE)
  ## lambda varies by stratum, so is indexed like the compartments
  expect_match(inline_labels(code), "flowx(S, E, label = expression(lambda[i]))", fixed = TRUE)
  expect_match(inline_labels(code), "flowx(E, I, label = expression(sigma))", fixed = TRUE)
})


test_that("multi-dimensional strata list each index", {
  code <- flodin({
    update(S[, ]) <- S[i, j] - n[i, j]
    update(I[, ]) <- I[i, j] + n[i, j]
    initial(S[, ]) <- 1
    initial(I[, ]) <- 0
    n[, ] <- Binomial(S[i, j], 0.1)
    n_age <- parameter()
    n_vax <- parameter()
    dim(S, I, n) <- c(n_age, n_vax)
  })
  expect_match(inline_labels(code), "label = expression(S[i, j])", fixed = TRUE)
  expect_match(inline_labels(code), '"i = 1, ..., n_age; j = 1, ..., n_vax"', fixed = TRUE)
})


test_that("models mixing scalars and arrays are not boxed", {
  code <- flodin({
    update(S[]) <- S[i] - n[i]
    update(I) <- I + sum(n)
    initial(S[]) <- 1
    initial(I) <- 0
    n[] <- Binomial(S[i], 0.1)
    n_age <- parameter()
    dim(S, n) <- n_age
  })
  expect_match(inline_labels(code), "label = expression(S[i])", fixed = TRUE)
  expect_match(inline_labels(code), 'label = "I"', fixed = TRUE)
  expect_no_match(inline_labels(code), "group(", fixed = TRUE)
})


test_that("strata labels use the dimension as declared", {
  code <- flodin({
    update(S[]) <- S[i] - n[i]
    update(I[]) <- I[i] + n[i]
    initial(S[]) <- 1
    initial(I[]) <- 0
    n[] <- Binomial(S[i], 0.1)
    dim(S, I, n) <- 5
  })
  expect_match(inline_labels(code), '"i = 1, ..., 5"', fixed = TRUE)

  code <- flodin({
    update(S[]) <- S[i] - n[i]
    update(I[]) <- I[i] + n[i]
    initial(S[]) <- 1
    initial(I[]) <- 0
    n[] <- Binomial(S[i], 0.1)
    n_group <- parameter()
    dim(S, I, n) <- n_group + 1
  })
  expect_match(inline_labels(code), '"i = 1, ..., n_group + 1"', fixed = TRUE)
})


test_that("a split is drawn as a fork", {
  code <- eval(bquote(flodin(.(seadrs_ode))))
  expect_match(inline_labels(code),
               "forkx(E, to0 = A, to1 = D, label_from = expression(sigma), label_to0 = expression(1 - p), label_to1 = expression(p))",
               fixed = TRUE)
})


test_that("two flows at their own rates: infection in line, the other off it", {
  ## S to I runs along the main row, S to V bends off below
  for (model in list(sirs_vaccine_greek, sirs_vaccine)) {
    code <- eval(bquote(flodin(.(model))))
    expect_no_match(code, "forkx(", fixed = TRUE)
    expect_match(code, "I <- node(x = 1 * (2 * r + xgap), y = 0,", fixed = TRUE)
    expect_match(code, "V <- node(x = 1 * (2 * r + xgap), y = -1 * (2 * r + ygap),",
                 fixed = TRUE)
    expect_match(inline_labels(code), "flowx(S, I, label = expression(lambda))",
                 fixed = TRUE)
    ## leaving S's bottom on the right, clear of the loop into it
    expect_match(inline_labels(code),
                 "bendy(S, V, pos_from = 0.7, label_to = expression(nu), label_to_gap = -lgap)",
                 fixed = TRUE)
    expect_match(inline_labels(code), "loop_under1 <- turny(V, mid_y = min(", fixed = TRUE)
    expect_match(inline_labels(code), "loop1 <- turny(R, mid_y = max(", fixed = TRUE)
  }
  code <- eval(bquote(flodin(.(sirs_vaccine), orientation = "vertical")))
  expect_match(inline_labels(code),
               "bendx(S, V, pos_from = 0.3, label_to = expression(nu), label_to_gap = -beside(expression(nu)))",
               fixed = TRUE)
  ## with neither infected, the one leading further along stays in line,
  ## and failing that the one declared first
  code <- flodin({
    deriv(S) <- -beta * S * I / N
    deriv(I) <- beta * S * I / N - gamma * I - mu * I
    deriv(R) <- gamma * I - omega * R
    deriv(D) <- mu * I
    deriv(W) <- omega * R
    initial(S) <- 999
    initial(I) <- 1
    initial(R) <- 0
    initial(D) <- 0
    initial(W) <- 0
    N <- parameter(1000)
    beta <- parameter(0.2)
    gamma <- parameter(0.1)
    mu <- parameter(0.01)
    omega <- parameter(0.01)
  })
  expect_match(code, "R <- node(x = 2 * (2 * r + xgap), y = 0,", fixed = TRUE)
  expect_match(code, "D <- node(x = 2 * (2 * r + xgap), y = -1 * (2 * r + ygap),",
               fixed = TRUE)
  code <- eval(bquote(flodin(.(outputs_spread))))
  expect_match(code, "R <- node(x = 3 * (2 * r + xgap), y = 0,", fixed = TRUE)
})


test_that("discrete-time models get a note on rates", {
  code <- eval(bquote(flodin(.(seadrs_discrete))))
  expect_match(inline_labels(code), "Discrete-time model: on average, a flow at rate r moves a\\nproportion 1 - exp(-r * dt) of its compartment each time step dt", fixed = TRUE)
  expect_no_match(eval(bquote(flodin(.(seadrs_discrete), time_note = FALSE))),
                  "Discrete-time model", fixed = TRUE)
  expect_no_match(eval(bquote(flodin(.(seadrs_ode)))),
                  "Discrete-time model", fixed = TRUE)
})


test_that("the note sits below boxed strata too", {
  code <- eval(bquote(flodin(.(sir_age))))
  expect_match(inline_labels(code), paste0(
    "extent <- list(x0 = g$x0, x1 = g$x1, y0 = g$y0, y1 = g$y1)\n\n",
    "  # explain how rates relate to the time step"), fixed = TRUE)
})


test_that("flows sharing a side of a compartment are spread across it", {
  code <- eval(bquote(flodin(.(seadrs_ode), group_outflows = FALSE)))
  ## births and the waning loop both enter the top of S: births on the
  ## left, labelled on the left; the loop on the right
  expect_match(inline_labels(code), "in_S <- flowy(to = S, length = -ygap, label = expression(mu * N), pos = 0.3, label_gap = -lgap)",
               fixed = TRUE)
  expect_match(inline_labels(code), "pos_from = 0.5, pos_to = 0.7)", fixed = TRUE)
  ## deaths leave from the centre, labelled on the right
  expect_match(inline_labels(code), "out_E <- flowy(from = E, length = -ygap, label = expression(mu), pos = 0.5, label_gap = lgap)",
               fixed = TRUE)
})


test_that("attachment positions are centred alone and ordered when shared", {
  attach <- data.frame(id = c("a", "b", "c", "d"),
                       node = c("S", "S", "S", "E"),
                       side = c("top", "top", "top", "top"),
                       key = c(0.99, 0.01, 0.5, 0.5))
  pos <- attachment_positions(attach)
  expect_equal(pos[c("a", "b", "c", "d")],
               list(a = 0.7, b = 0.3, c = 0.5, d = 0.5))
  expect_equal(attachment_positions(NULL), list())
  expect_equal(outer_gap(0.3), "-lgap")
  expect_equal(outer_gap(0.5), "lgap")
  expect_equal(outer_gap(0.7), "lgap")
})


test_that("an outflow from every compartment is drawn once, out of a box", {
  code <- eval(bquote(flodin(.(seir_greek))))
  expect_match(inline_labels(code), "compartments <- function() {", fixed = TRUE)
  expect_match(inline_labels(code), "g <- group(compartments, oma = rep(pad, 4))", fixed = TRUE)
  ## deaths leave from the right of the box
  expect_match(inline_labels(code), "out_all <- flowx(from = g, length = xgap, label = expression(mu))",
               fixed = TRUE)
  expect_match(inline_labels(code), "extent$x1 <- out_all$x1", fixed = TRUE)
  expect_no_match(inline_labels(code), "out_S <-", fixed = TRUE)
  ## births come from outside the box, from the left
  expect_match(inline_labels(code), paste0(
    "in_S <- flowx(to = g$S, length = g$S$x0 - g$x0 + xgap, ",
    "label = expression(mu * N), label_x = g$x0 - xgap / 2)"), fixed = TRUE)
  expect_match(inline_labels(code), "extent$x0 <- min(extent$x0, in_S$x0)", fixed = TRUE)
  expect_match(inline_labels(code), "S = S)", fixed = TRUE)
})


test_that("shared outflows are only grouped when every compartment has one", {
  expect_equal(common_outflows(c("S", "I"), flowdf(
    c("S", "I", "S"), c(NA, NA, "I"), c("mu", "mu", "beta"))), "mu")
  expect_equal(common_outflows(c("S", "I"), flowdf(
    c("S", "S"), c(NA, "I"), c("mu", "beta"))), character())
  expect_equal(common_outflows("S", flowdf("S", NA, "mu")), character())
  code <- eval(bquote(flodin(.(seadrs_discrete))))
  expect_no_match(inline_labels(code), "group(", fixed = TRUE)
})


test_that("grouping shared outflows can be turned off", {
  code <- eval(bquote(flodin(.(seir_greek), group_outflows = FALSE)))
  expect_no_match(inline_labels(code), "group(", fixed = TRUE)
  expect_match(inline_labels(code), "out_S <- flowy(from = S", fixed = TRUE)
})


test_that("stratified models with shared outflows use one box for both", {
  code <- flodin({
    deriv(S[]) <- -beta * S[i] - mu * S[i]
    deriv(I[]) <- beta * S[i] - mu * I[i]
    initial(S[]) <- 1
    initial(I[]) <- 0
    beta <- parameter()
    mu <- parameter()
    n_age <- parameter()
    dim(S, I) <- n_age
  })
  expect_match(inline_labels(code), "g <- group(stratum, oma", fixed = TRUE)
  expect_match(inline_labels(code), '"i = 1, ..., n_age"', fixed = TRUE)
  expect_match(inline_labels(code), "out_all <- flowx(from = g, length = xgap", fixed = TRUE)
  expect_equal(lengths(regmatches(code, gregexpr("group(", code, fixed = TRUE))),
               1)
})


test_that("infectious compartments are coloured", {
  code <- eval(bquote(flodin(.(seadrs_ode))))
  expect_match(code, 'palette <- list(infectious = light_palette("rdor"), other = "grey80")',
               fixed = TRUE)
  expect_match(code, "D = palette$infectious,", fixed = TRUE)
  expect_match(code, "S = palette$other,", fixed = TRUE)
  expect_match(code, "D <- node\\(.*node_col = col\\$D\\)")
  expect_match(code, "S <- node\\(.*node_col = col\\$S\\)")
})


test_that("colouring can be turned off, and is skipped with nothing to colour", {
  code <- eval(bquote(flodin(.(sir_ode), colour_infectious = FALSE)))
  expect_no_match(code, "infectious", fixed = TRUE)
  ## the colours are still set at the top, to change in one place
  expect_match(code, 'palette <- list(other = "grey80")', fixed = TRUE)
  expect_match(code, "I = palette$other", fixed = TRUE)
  code <- flodin({
    deriv(x) <- -alpha * x
    deriv(y) <- alpha * x
    initial(x) <- 1
    initial(y) <- 0
    alpha <- parameter()
  })
  expect_no_match(code, "infectious", fixed = TRUE)
})


test_that("strata linked by flows are drawn as a stack", {
  code <- eval(bquote(flodin(.(ageing_ode))))
  expect_match(inline_labels(code), "layer <- function(k) {", fixed = TRUE)
  expect_match(inline_labels(code), "layer(2)", fixed = TRUE)
  ## every compartment ages at alpha: one arrow into the next layer
  expect_match(inline_labels(code), "between_all <- flowy(from = g, length = -0.8 * d, label = expression(alpha))",
               fixed = TRUE)
  expect_no_match(inline_labels(code), "between_S", fixed = TRUE)
  ## deaths leave the right of the front stratum, past the strata behind
  expect_match(inline_labels(code), paste0(
    "out_all <- flowx(from = g, length = 2 * d + xgap, label = expression(mu), ",
    "label_x = g$x1 + 2 * d + xgap / 2)"), fixed = TRUE)
  expect_match(inline_labels(code), "y0 = g$y0 - 2 * d", fixed = TRUE)
  ## and from the middle layer into the back one
  expect_match(inline_labels(code), "flowy(from = layer1, length = -0.8 * d, label = expression(alpha))",
               fixed = TRUE)
})


test_that("stacked strata are labelled first, ..., last", {
  code <- eval(bquote(flodin(.(ageing_ode))))
  expect_match(inline_labels(code), 'g <- group(stratum, oma = c(pad + lab_h, pad, pad, pad))',
               fixed = TRUE)
  expect_match(inline_labels(code), 'text(g$x0 + lab_x, g$y0 + pad + lab_h / 2, "i = 1", adj = 0, cex = 0.8)',
               fixed = TRUE)
  expect_match(inline_labels(code), 'text(g$x0 + d + lab_x, g$y0 - d / 2, "...", adj = 0, cex = 0.8)',
               fixed = TRUE)
  expect_match(inline_labels(code), 'text(g$x0 + 2 * d + lab_x, g$y0 - 3 * d / 2, "i = n_age", adj = 0, cex = 0.8)',
               fixed = TRUE)
  expect_match(inline_labels(code), "  lab_x <- pad", fixed = TRUE)
  expect_no_match(inline_labels(code), "i = 1, ..., n_age", fixed = TRUE)
  expect_equal(strata_ends(list(S = list(quote(a), quote(b + 1)))),
               list(first = "i = 1, j = 1", last = "i = a, j = b + 1"))
})


test_that("flows between strata shared by every compartment are drawn once", {
  ## whether or not shared outflows are grouped
  code <- eval(bquote(flodin(.(ageing_ode), group_outflows = FALSE)))
  expect_match(inline_labels(code), "between_all <- flowy(from = g", fixed = TRUE)
  expect_no_match(inline_labels(code), "between_S", fixed = TRUE)
  expect_match(inline_labels(code), "out_S <- flowy(from = S", fixed = TRUE)
})


test_that("compartment-specific flows between strata get their own arrows", {
  code <- flodin({
    update(S[1]) <- S[1] - n_SI[1] - n_age[1]
    update(S[2:n]) <- S[i] - n_SI[i] - n_age[i] + n_age[i - 1]
    update(I[]) <- I[i] + n_SI[i]
    initial(S[]) <- 1
    initial(I[]) <- 0
    n_SI[] <- Binomial(S[i], 1 - exp(-beta * dt))
    n_age[] <- Binomial(S[i] - n_SI[i], 1 - exp(-alpha * dt))
    beta <- parameter()
    alpha <- parameter()
    n <- parameter()
    dim(S, I, n_SI, n_age) <- n
  }, strata_layout = "stack")
  expect_match(inline_labels(code), paste0(
    "between_S <- flowy(from = g$S, length = -(g$S$y0 - g$y0 + d / 2), ",
    "label = expression(alpha), pos = 0.5, label_gap = lgap, ",
    "label_y = (g$S$y0 + g$y0) / 2)"), fixed = TRUE)
  expect_match(inline_labels(code), "      S = S)", fixed = TRUE)
  expect_match(inline_labels(code), paste0(
    "flowy(from = list(x0 = g$S$x0 + d, x1 = g$S$x1 + d, y0 = g$y0 - d, ",
    "y1 = g$y0 - d), length = -0.8 * d"), fixed = TRUE)
  ## strata labels move clear of S's arrows
  expect_match(inline_labels(code), "lab_x <- min(between_S$x) - g$x0", fixed = TRUE)
  expect_no_match(inline_labels(code), "between_all", fixed = TRUE)
  expect_no_match(inline_labels(code), "between_I", fixed = TRUE)
})


test_that("flows between strata without a box are drawn as outflows", {
  code <- flodin({
    update(S[1]) <- S[1] - n_SI[1] - n_age[1]
    update(S[2:n]) <- S[i] - n_SI[i] - n_age[i] + n_age[i - 1]
    update(I) <- I + sum(n_SI)
    initial(S[]) <- 1
    initial(I) <- 0
    n_SI[] <- Binomial(S[i], 1 - exp(-beta * dt))
    n_age[] <- Binomial(S[i] - n_SI[i], 1 - exp(-alpha * dt))
    beta <- parameter()
    alpha <- parameter()
    n <- parameter()
    dim(S, n_SI, n_age) <- n
  })
  expect_no_match(inline_labels(code), "layer(", fixed = TRUE)
  expect_match(inline_labels(code), "out_S <- flowy(from = S", fixed = TRUE)
})


test_that("births into a compartment with others to its left come from above", {
  code <- flodin({
    deriv(S) <- -beta * S * I - mu * S
    deriv(I) <- beta * S * I + mu * N - mu * I
    initial(S) <- 1
    initial(I) <- 0
    beta <- parameter()
    mu <- parameter()
    N <- parameter()
  })
  expect_match(inline_labels(code), "in_I <- flowy(to = g$I, length = -(g$y1 - g$I$y1 + ygap)",
               fixed = TRUE)
})


only_S_ages <- quote({
  update(S[1]) <- S[1] - n_SI[1] - n_age[1]
  update(S[2:n]) <- S[i] - n_SI[i] - n_age[i] + n_age[i - 1]
  update(I[]) <- I[i] + n_SI[i]
  initial(S[]) <- 1
  initial(I[]) <- 0
  n_SI[] <- Binomial(S[i], 1 - exp(-beta * dt))
  n_age[] <- Binomial(S[i] - n_SI[i], 1 - exp(-alpha * dt))
  beta <- parameter()
  alpha <- parameter()
  n <- parameter()
  dim(S, I, n_SI, n_age) <- n
})


test_that("strata linked by some compartments only are drawn separately", {
  code <- eval(bquote(flodin(.(only_S_ages))))
  expect_match(inline_labels(code), "stratum <- function(y0 = 0) {", fixed = TRUE)
  expect_match(inline_labels(code), "S <- node(x = 0, y = y0", fixed = TRUE)
  expect_match(inline_labels(code), "I <- node(x = 1 * (2 * r + xgap), y = y0", fixed = TRUE)
  ## four boxes, one below another: 1, 2, n - 1, n
  expect_match(inline_labels(code), "g1 <- group(stratum, oma = c(pad + lab_h, pad, pad, pad))",
               fixed = TRUE)
  expect_match(inline_labels(code), "g2 <- group(stratum, args = list(y0 = -(1 * h + 1 * gap))",
               fixed = TRUE)
  expect_match(inline_labels(code), "g3 <- group(stratum, args = list(y0 = -(2 * h + 4 * gap))",
               fixed = TRUE)
  expect_match(inline_labels(code), "g4 <- group(stratum, args = list(y0 = -(3 * h + 5 * gap))",
               fixed = TRUE)
  expect_match(inline_labels(code), 'text(g3$x0 + lab_x, g3$y0 + pad + lab_h / 2, "i = n - 1"', fixed = TRUE)
  expect_match(inline_labels(code), 'text(g4$x0 + lab_x, g4$y0 + pad + lab_h / 2, "i = n"', fixed = TRUE)
  ## labels clear of S's flows
  expect_match(inline_labels(code), "lab_x <- min(g1$S$x) - g1$x0", fixed = TRUE)
  ## S drops straight into the next stratum's S
  expect_match(inline_labels(code), paste0(
    "flowy(from = g1$S, to = g2$S, label = expression(alpha), ",
    "label_y = (g1$y0 + g2$y1) / 2)"), fixed = TRUE)
  ## into and out of the gap for the strata not drawn
  expect_match(inline_labels(code), paste0(
    "flowy(from = g2$S, length = -(gap + g2$S$y0 - g2$y0), ",
    "label = expression(alpha), label_y = g2$y0 - gap / 2)"), fixed = TRUE)
  expect_match(inline_labels(code), paste0(
    "flowy(to = g3$S, length = -(gap + g3$y1 - g3$S$y1), ",
    "label = expression(alpha), label_y = g3$y1 + gap / 2)"), fixed = TRUE)
  expect_match(inline_labels(code), 'text(g1$S$x, (g2$y0 + g3$y1) / 2, "...", srt = 90)',
               fixed = TRUE)
  expect_no_match(inline_labels(code), "layer(", fixed = TRUE)
  expect_silent(flodia::flodia_null(flodin_function(code)))
})


test_that("strata shared by every compartment can be drawn separately", {
  code <- eval(bquote(flodin(.(ageing_ode), strata_layout = "side")))
  expect_match(inline_labels(code), paste0(
    "flowy(from = g1, to = g2, label = expression(alpha), ",
    "label_y = (g1$y0 + g2$y1) / 2)"), fixed = TRUE)
  expect_match(inline_labels(code), "flowy(from = g2, length = -(gap)", fixed = TRUE)
  expect_match(inline_labels(code), "flowy(to = g3, length = -gap", fixed = TRUE)
  expect_match(inline_labels(code), 'text(g1$x, (g2$y0 + g3$y1) / 2, "...", srt = 90)',
               fixed = TRUE)
  expect_match(inline_labels(code), "  lab_x <- pad", fixed = TRUE)
  ## deaths leave a box around all the strata
  expect_match(inline_labels(code), "  strata <- function() {", fixed = TRUE)
  expect_match(inline_labels(code), "  g <- group(strata)", fixed = TRUE)
  expect_match(inline_labels(code), "out_all <- flowx(from = g, length = xgap", fixed = TRUE)
  expect_silent(flodia::flodia_null(flodin_function(code)))
})


test_that("a few strata of fixed number are all drawn", {
  code <- flodin({
    deriv(S[1]) <- -beta * S[i] - nu * S[i]
    deriv(S[2:3]) <- -beta * S[i] + nu * S[i - 1] - nu * S[i]
    deriv(I[]) <- beta * S[i]
    initial(S[]) <- 1
    initial(I[]) <- 0
    beta <- parameter()
    nu <- parameter()
    dim(S, I) <- 3
  })
  expect_match(inline_labels(code), "g3 <- group(stratum, args = list(y0 = -(2 * h + 2 * gap))",
               fixed = TRUE)
  expect_match(inline_labels(code), '"i = 3"', fixed = TRUE)
  expect_no_match(inline_labels(code), '"..."', fixed = TRUE)
  expect_match(inline_labels(code), "flowy(from = g2$S, to = g3$S", fixed = TRUE)
})


test_that("flows into the stratum after run upwards", {
  code <- flodin({
    deriv(S[1]) <- -beta * S[i] + nu * S[i + 1]
    deriv(S[2]) <- -beta * S[i] - nu * S[i] + nu * S[i + 1]
    deriv(S[3]) <- -beta * S[i] - nu * S[i]
    deriv(I[]) <- beta * S[i]
    initial(S[]) <- 1
    initial(I[]) <- 0
    beta <- parameter()
    nu <- parameter()
    n <- parameter()
    dim(S, I) <- n
  })
  expect_match(inline_labels(code), "flowy(from = g2$S, to = g1$S", fixed = TRUE)
  expect_match(inline_labels(code), "flowy(to = g2$S, length = (gap + g2$S$y0 - g2$y0)",
               fixed = TRUE)
  expect_match(inline_labels(code), "flowy(from = g3$S, length = (gap + g3$y1 - g3$S$y1)",
               fixed = TRUE)
  expect_silent(flodia::flodia_null(flodin_function(code)))
  expect_equal(eval(bquote(strata_direction(odin_parse_model(
    rlang::quo(.(ageing_ode)), NULL, environment())))), "forward")
})


test_that("flows between strata go round compartments with others below", {
  code <- flodin({
    deriv(S[1]) <- -beta * S[i] - nu * S[i] - mu * S[i]
    deriv(S[2:n]) <- -beta * S[i] + nu * S[i - 1] - nu * S[i] - mu * S[i]
    deriv(I[]) <- beta * S[i]
    initial(S[]) <- 1
    initial(I[]) <- 0
    beta <- parameter()
    nu <- parameter()
    mu <- parameter()
    n <- parameter()
    dim(S, I) <- n
  }, group_outflows = FALSE)
  expect_match(inline_labels(code), paste0(
    "turnx(g1$S, mid_x = g1$x0 - xgap / 2, g2$S, label = expression(nu), ",
    "label_gap = -lgap, pos_from = 0.3, pos_to = 0.7)"), fixed = TRUE)
  expect_match(inline_labels(code), "x0 = g1$x0 - xgap", fixed = TRUE)
  expect_silent(flodia::flodia_null(flodin_function(code)))
})


test_that("unlinked strata can be set side by side", {
  code <- eval(bquote(flodin(.(sir_age), strata_layout = "side")))
  expect_match(inline_labels(code), "g2 <- group(stratum", fixed = TRUE)
  expect_match(inline_labels(code), '"i = n_age"', fixed = TRUE)
  expect_no_match(inline_labels(code), "turny(g1", fixed = TRUE)
  ## and are otherwise one box
  code <- eval(bquote(flodin(.(sir_age), strata_layout = "stack")))
  expect_match(inline_labels(code), '"i = 1, ..., n_age"', fixed = TRUE)
})


test_that("rates changing over time are labelled as functions of time", {
  code <- flodin({
    deriv(S) <- -beta * S * I
    deriv(I) <- beta * S * I - gamma * I
    deriv(R) <- gamma * I
    initial(S) <- 1
    initial(I) <- 0
    initial(R) <- 0
    beta <- beta0 * (1 + cos(time))
    g <- interpolate(tt, yy, "constant")
    gamma <- g * 2
    tt <- parameter()
    yy <- parameter()
    dim(tt, yy) <- parameter(rank = 1)
    beta0 <- parameter()
  })
  expect_match(inline_labels(code), "flowx(S, I, label = expression(beta(t) * I))",
               fixed = TRUE)
  expect_match(inline_labels(code), "flowx(I, R, label = expression(gamma(t)))", fixed = TRUE)
})


test_that("time-varying rates are found through other equations", {
  code <- flodin({
    update(S) <- S - n_SI
    update(I) <- I + n_SI - n_IR
    update(R) <- R + n_IR
    initial(S) <- 1000
    initial(I) <- 1
    initial(R) <- 0
    beta <- beta0 * (1 + 0.5 * sin(2 * 3.14159 * time / 365))
    lambda <- beta * I / 1000
    n_SI <- Binomial(S, 1 - exp(-lambda * dt))
    n_IR <- Binomial(I, 1 - exp(-gamma * dt))
    beta0 <- parameter()
    gamma <- parameter()
  })
  expect_match(inline_labels(code), "flowx(S, I, label = expression(lambda(t)))", fixed = TRUE)
  expect_match(inline_labels(code), "flowx(I, R, label = expression(gamma))", fixed = TRUE)
  ## the flows themselves are left as written
  expect_equal(mark_time_varying("sum(beta * I)", c("beta", "sum")),
               "sum(beta(t) * I)")
  expect_equal(mark_time_varying(NA_character_, "beta"), NA_character_)
})


test_that("spacing is defined once, only when the code uses it", {
  code <- eval(bquote(flodin(.(sir_ode))))
  expect_no_match(inline_labels(code), "lgap|pad|lab_h")
  code <- eval(bquote(flodin(.(seadrs_ode), group_outflows = FALSE)))
  expect_match(inline_labels(code), "ygap <- 0.25\n  lgap <- 0.05 # gap between a flow and its label\n",
               fixed = TRUE)
  expect_no_match(inline_labels(code), "pad <-", fixed = TRUE)
  code <- eval(bquote(flodin(.(ageing_ode))))
  expect_match(inline_labels(code), "  pad <- 0.05 # margin inside a box", fixed = TRUE)
  expect_match(inline_labels(code), "  lab_h <- 0.1 # room for a box's label", fixed = TRUE)
  ## no label gaps or margins written as numbers
  expect_no_match(inline_labels(code), "_gap = -?[0-9]")
  expect_no_match(inline_labels(code), "oma = c\\([0-9]")
})


test_that("the gap between compartments widens to fit long labels", {
  code <- eval(bquote(flodin(.(seadrs_ode))))
  xgap <- as.numeric(sub(".*\n  xgap <- ([0-9.]+)\n.*", "\\1", code))
  expect_gt(xgap, 0.35)
  expect_lte(xgap, 1)
  ## short labels keep the standard gap, and a gap given is kept
  expect_match(eval(bquote(flodin(.(seir_greek)))), "xgap <- 0.35",
               fixed = TRUE)
  expect_match(eval(bquote(flodin(.(seadrs_ode), xgap = 0.4))),
               "xgap <- 0.4\n", fixed = TRUE)
  expect_equal(fit_xgap("S", flows_of(sir_ode)[0, ], "expression",
                        function(x) 1), 0.35)
  expect_equal(fit_xgap(c("S", "I"), flowdf("S", "I", "beta"), "string",
                        function(x) 100 * x), 1)
})


test_that("the box leaves room for the label of a loop", {
  code <- eval(bquote(flodin(.(seadrs_ode))))
  expect_match(inline_labels(code), "loop1$y1 + 2 * lgap", fixed = TRUE)
})


test_that("grouped and separate outflow rates draw the same diagram (#4)", {
  model <- function(e, i) {
    c("deriv(S) <- -beta * S * I / N", e, i, "deriv(R) <- gamma * I - mu * R",
      "initial(S) <- N - 1", "initial(E) <- 0", "initial(I) <- 1",
      "initial(R) <- 0", "N <- parameter(1000)", "beta <- parameter()",
      "sigma <- parameter()", "gamma <- parameter()", "mu <- parameter()")
  }
  grouped <- flodin(model("deriv(E) <- beta * S * I / N - (sigma + mu) * E",
                          "deriv(I) <- sigma * E - (gamma + mu) * I"),
                    input_type = "text", xgap = 0.35)
  separate <- flodin(model("deriv(E) <- beta * S * I / N - sigma * E - mu * E",
                           "deriv(I) <- sigma * E - gamma * I - mu * I"),
                     input_type = "text", xgap = 0.35)
  expect_equal(grouped, separate)
  expect_match(inline_labels(grouped), "flowx(E, I, label = expression(sigma))", fixed = TRUE)
})


test_that("labels and colours are set in lists at the top (#1)", {
  for (model in list(sir_ode, seadrs_ode, seadrs_discrete, sir_age,
                    seir_age_greek, ageing_discrete, ageing_ode)) {
    code <- eval(bquote(flodin(.(model))))
    env <- new.env()
    vars <- eval(bquote(odin_parse_model(rlang::quo(.(model)), NULL, NULL)))$variables
    lines <- strsplit(code, "\n")[[1]]
    ## each compartment has a label and a colour
    for (v in vars) {
      expect_match(code, sprintf("\n    %s = ", v))
      expect_match(code, sprintf("label = labels$%s, node_col = col$%s", v, v),
                   fixed = TRUE)
    }
    ## each flow label used is defined, and each defined is used
    used <- unique(unlist(regmatches(code, gregexpr("rates\\$[A-Za-z0-9._]+", code))))
    used <- sub("^rates\\$", "", used)
    start <- match("  rates <- list(", lines)
    end <- start + match("  )", lines[-seq_len(start)])
    defined <- sub("^    ([^ ]+) = .*", "\\1", lines[seq(start + 1, end - 1)])
    expect_setequal(used, defined)
  }
})


test_that("code with labels and colours changed still draws", {
  skip_if_not_installed("flodia")
  code <- eval(bquote(flodin(.(seadrs_ode))))
  code <- sub('    S = "S",', '    S = "Susceptible",', code, fixed = TRUE)
  code <- sub("    S_E = expression(beta * (D + A)/N),",
              '    S_E = "infection",', code, fixed = TRUE)
  code <- sub("    D = palette$infectious,", '    D = "red",', code, fixed = TRUE)
  expect_match(code, 'S = "Susceptible"', fixed = TRUE)
  z <- flodia::flodia_null(flodin_function(code))
  expect_true(all(is.finite(unlist(z[c("x0", "x1", "y0", "y1")]))))
})


test_that("flow labels are listed in string mode too", {
  code <- eval(bquote(flodin(.(sir_ode), labels = "string")))
  expect_match(code, 'I_R = "gamma"', fixed = TRUE)
  expect_match(code, "flowx(I, R, label = rates$I_R)", fixed = TRUE)
})


test_that("strata labels are listed with the compartment labels", {
  expect_match(eval(bquote(flodin(.(seir_age_greek)))),
               '.strata = "i = 1, ..., n_age"', fixed = TRUE)
  expect_match(eval(bquote(flodin(.(ageing_ode)))),
               '.strata = c("i = 1", "i = n_age")', fixed = TRUE)
})


test_that("flow ids reused for a different label get a suffix", {
  reg <- rate_registry("expression")
  expect_equal(reg$label("a", "S_I"), "rates$S_I")
  expect_equal(reg$label("a", "S_I"), "rates$S_I")
  expect_equal(reg$label("b", "S_I"), "rates$S_I_1")
  expect_equal(reg$label(c("c", "d"), c("x", "y")), c("rates$x", "rates$y"))
  expect_match(paste(reg$code(), collapse = "\n"), "S_I_1 = expression(b)",
               fixed = TRUE)
})


test_that("compartments named like the generated code's objects are refused", {
  expect_error(
    flodin(c("deriv(S) <- -b * S", "deriv(col) <- b * S", "initial(S) <- 1",
             "initial(col) <- 0", "b <- parameter()"), input_type = "text"),
    "used by the generated")
  expect_error(
    flodin(c("deriv(S) <- -b * S", "deriv(in_S) <- b * S", "initial(S) <- 1",
             "initial(in_S) <- 0", "b <- parameter()"), input_type = "text"),
    "in_S")
})


test_that("the vertical layout runs the chain down the page (#3)", {
  code <- eval(bquote(flodin(.(seadrs_ode), orientation = "vertical")))
  expect_match(code, "E <- node(x = 0, y = -1 * (2 * r + ygap)", fixed = TRUE)
  ## splits fan out left and right
  expect_match(code, "D <- node(x = 0.5 * (2 * r + xgap), y = -2 * (2 * r + ygap)",
               fixed = TRUE)
  expect_match(code, "flowy(S, E, label = rates$S_E, label_gap = beside(rates$S_E))",
               fixed = TRUE)
  expect_match(code, "forky(E, to0 = A, to1 = D, ", fixed = TRUE)
  ## loops round the right, births in through the top of the box and
  ## deaths out of its bottom
  expect_match(code, "loop1 <- turnx(R, mid_x = max(S$x1, E$x1, D$x1, A$x1, R$x1) + 1 * xgap / 2, S",
               fixed = TRUE)
  expect_match(code, "in_S <- flowy(to = g$S, length = -(g$y1 - g$S$y1 + ygap)",
               fixed = TRUE)
  expect_match(code, "out_all <- flowy(from = g, length = -ygap", fixed = TRUE)
  expect_match(code, "beside <- function(label)", fixed = TRUE)
  expect_no_match(code, "flowx(S, E", fixed = TRUE)
})


test_that("vertically, outflows leave to the left and inflows come from the right", {
  code <- eval(bquote(flodin(.(seadrs_ode), orientation = "vertical",
                             group_outflows = FALSE)))
  expect_match(code, "out_E <- flowx(from = E, length = -xgap", fixed = TRUE)
  expect_match(code, "in_S <- flowx(to = S, length = -xgap", fixed = TRUE)
})


test_that("vertically, strata are stacked to the lower right, flowing across", {
  code <- eval(bquote(flodin(.(ageing_ode), orientation = "vertical")))
  expect_match(code, "x0 <- g$x0 + k * d", fixed = TRUE)
  expect_match(code, "between_all <- flowx(from = g, length = 0.8 * d", fixed = TRUE)
  expect_match(code, "layer1 <- list(x0 = g$x0 + d", fixed = TRUE)
  expect_match(code, "flowx(from = layer1, length = 0.8 * d", fixed = TRUE)
  expect_match(code, "extent <- list(x0 = g$x0, x1 = g$x1 + 2 * d, y0 = g$y0 - 2 * d, y1 = g$y1)",
               fixed = TRUE)
  ## strata that would be drawn side by side are stacked instead, with
  ## each compartment's flow between strata out of the right of the box,
  ## and room at the top so the first lands inside the layers behind
  code <- eval(bquote(flodin(.(vaccinating_some), orientation = "vertical")))
  expect_match(code, "layer(2)", fixed = TRUE)
  expect_no_match(code, "g2 <- group(", fixed = TRUE)
  expect_match(code, "oma = c(pad + lab_h, pad, pad + 0.15, pad)", fixed = TRUE)
  expect_match(code, "between_S <- flowx(from = g$S, length = g$x1 - g$S$x1 + d / 2",
               fixed = TRUE)
  expect_match(code, "flowx(from = list(x0 = g$x1 + d, x1 = g$x1 + d, y0 = g$S$y0 - d",
               fixed = TRUE)
})


test_that("side-by-side strata are refused vertically", {
  expect_error(
    eval(bquote(flodin(.(ageing_ode), orientation = "vertical",
                       strata_layout = "side"))),
    "not yet available")
})


test_that("every model draws vertically", {
  skip_if_not_installed("flodia")
  for (model in list(sir_ode, seadrs_ode, seadrs_discrete, sir_age,
                    seir_greek, sirs_vaccine_greek, seir_age_greek,
                    ageing_discrete, ageing_ode, sir_outputs,
                    seadrs_counters, outputs_spread, vaccinating_some,
                    sir_vaccine_direct, sirs_vaccine)) {
    for (group in c(TRUE, FALSE)) {
      code <- suppressMessages(eval(bquote(flodin(
        .(model), orientation = "vertical", outputs = TRUE,
        group_outflows = .(group)))))
      z <- flodia::flodia_null(flodin_function(code))
      expect_true(all(is.finite(unlist(z[c("x0", "x1", "y0", "y1")]))))
      expect_lt(z$x0, z$x1)
      expect_lt(z$y0, z$y1)
    }
  }
})


test_that("fields of drawn objects map across when turned", {
  expect_equal(swap_fields("(a$x0 + a$x1) / 2"), "(a$y1 + a$y0) / 2")
  expect_equal(swap_fields("b$turn$y"), "b$turn$x")
  expect_equal(swap_fields("c$y0 - lgap"), "c$x0 - lgap")
  o <- orientation(TRUE)
  expect_equal(o$pos(0.3), 0.7)
  expect_equal(o$gap(0.3), "lgap")
  expect_equal(o$dir("down"), "left")
  expect_equal(orientation(FALSE)$gap(0.3), "-lgap")
})


test_that("a flow from the main row past boxes on it goes round them", {
  ## further along the main row: over the top, beyond the import and
  ## outputs drawn there, and after them
  code <- eval(bquote(flodin(.(outputs_spread), outputs = TRUE)))
  expect_match(inline_labels(code),
               "loop1 <- turny(S, mid_y = max(S$y1, E$y1, I$y1, R$y1, D$y1, in_I$y1) + 1 * ygap / 2, R, label = expression(nu), pos_from = 0.5, pos_to = 0.5)",
               fixed = TRUE)
  expect_lt(regexpr("in_I <- ", code), regexpr("loop1 <- ", code))
  expect_lt(regexpr("output_infected_I <- ", code), regexpr("loop1 <- ", code))
  expect_no_match(code, "bendx(S, R", fixed = TRUE)
  code <- eval(bquote(flodin(.(outputs_spread), orientation = "vertical")))
  expect_match(inline_labels(code), "loop1 <- turnx(S, mid_x = ",
               fixed = TRUE)
  ## an import below the top comes in from the right
  expect_match(code, "in_I <- flowx(to = I, length = -xgap,", fixed = TRUE)
  code <- eval(bquote(flodin(.(sir_vaccine_direct))))
  expect_match(inline_labels(code),
               "loop1 <- turny(S, mid_y = max(S$y1, I$y1, R$y1) + 1 * ygap / 2, R, label = expression(nu), pos_from = 0.5, pos_to = 0.5)",
               fixed = TRUE)
  ## into a side row: under the diagram
  code <- flodin({
    deriv(S) <- -beta * S * I / N - nu * S
    deriv(I) <- beta * S * I / N - gamma * I - mu * I
    deriv(R) <- gamma * I
    deriv(D) <- mu * I + nu * S
    initial(S) <- 999
    initial(I) <- 1
    initial(R) <- 0
    initial(D) <- 0
    N <- parameter(1000)
    beta <- parameter(0.2)
    gamma <- parameter(0.1)
    mu <- parameter(0.01)
    nu <- parameter(0.01)
  })
  expect_match(inline_labels(code),
               "loop_under1 <- turny(S, mid_y = min(S$y0, I$y0, R$y0, D$y0) - 1 * ygap / 2, D, label = expression(nu), pos_from = 0.5, pos_to = 0.5, label_gap = -lgap)",
               fixed = TRUE)
})


test_that("flows between strata from only some compartments are drawn from each", {
  for (orientation in c("horizontal", "vertical")) {
    code <- eval(bquote(flodin(.(vaccinating_some), orientation = .(orientation))))
    expect_match(code, "label = rates$between_S", fixed = TRUE)
    expect_match(code, "label = rates$between_E", fixed = TRUE)
    expect_match(code, "label = rates$between_R", fixed = TRUE)
    expect_no_match(code, "between_I", fixed = TRUE)
    expect_no_match(code, "between_all", fixed = TRUE)
  }
  ## vertically, out of the right of each box into the next layer
  expect_match(code, "between_S <- flowx(from = g$S, length = g$x1 - g$S$x1",
               fixed = TRUE)
  expect_match(code, "between_R <- flowx(from = g$R, length = g$x1 - g$R$x1",
               fixed = TRUE)
})


test_that("with deaths from every compartment, imports come from outside the box", {
  m <- quote({
    deriv(S) <- mu * N - beta * S * I / N - mu * S
    deriv(I) <- beta * S * I / N + iota - gamma * I - mu * I
    deriv(R) <- gamma * I - mu * R
    initial(S) <- N - 1
    initial(I) <- 1
    initial(R) <- 0
    N <- parameter(1000)
    beta <- parameter(0.2)
    gamma <- parameter(0.1)
    mu <- parameter()
    iota <- parameter()
  })
  code <- eval(bquote(flodin(.(m))))
  expect_match(code, "out_all <- ", fixed = TRUE)
  expect_match(code, "in_I <- flowy(to = g$I, length = -(g$y1 - g$I$y1 + ygap)",
               fixed = TRUE)
  ## vertically, births come from the top and imports from the right
  code <- eval(bquote(flodin(.(m), orientation = "vertical")))
  expect_match(code, "in_S <- flowy(to = g$S, length = -(g$y1 - g$S$y1 + ygap)",
               fixed = TRUE)
  expect_match(code, "in_I <- flowx(to = g$I, length = -(g$x1 - g$I$x1 + xgap)",
               fixed = TRUE)
  skip_if_not_installed("flodia")
  expect_no_error(flodia::flodia_null(flodin_function(code)))
})


test_that("strata drawn side by side without flows between them show dots", {
  code <- eval(bquote(flodin(.(seir_age_greek), strata_layout = "side")))
  expect_match(code, 'text(g1$x, (g2$y0 + g3$y1) / 2, "...", srt = 90)',
               fixed = TRUE)
})


test_that("vertically stacked strata labels shrink to fit across a box", {
  code <- eval(bquote(flodin(.(ageing_ode), orientation = "vertical")))
  expect_match(code, "fit <- function(label) min(0.8, 0.8 * (g$x1 - g$x0 - 2 * pad) / strwidth(label, cex = 0.8))",
               fixed = TRUE)
  expect_match(code, "text(g$x0 + 2 * d + pad, g$y0 - 3 * d / 2, labels$.strata[[2]], adj = 0, cex = fit(labels$.strata[[2]]))",
               fixed = TRUE)
  ## deaths leave down the left edge, clear of the layers behind
  expect_match(code, "out_all <- flowy(from = g, length = -(2 * d + ygap), pos = d / (2 * (g$x1 - g$x0))",
               fixed = TRUE)
  expect_match(code, "extent$x0 <- min(extent$x0, out_all$x - lgap - strwidth(rates$out_all, cex = 0.8))",
               fixed = TRUE)
  ## with flows between strata from only some compartments, the whole strip
  code <- eval(bquote(flodin(.(vaccinating_some), orientation = "vertical")))
  expect_match(code, "fit <- function(label) min(0.8, 0.8 * (g$x1 - g$x0 - 2 * pad) / strwidth(label, cex = 0.8))",
               fixed = TRUE)
})
