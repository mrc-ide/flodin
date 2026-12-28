# flodin

<!-- badges: start -->
[![Project Status: Concept – Minimal or no implementation has been done yet, or the repository is only intended to be a limited example, demo, or proof-of-concept.](https://www.repostatus.org/badges/latest/concept.svg)](https://www.repostatus.org/#concept)
[![R-CMD-check](https://github.com/mrc-ide/flodin/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/mrc-ide/flodin/actions/workflows/R-CMD-check.yaml)
[![codecov](https://codecov.io/gh/mrc-ide/flodin/branch/main/graph/badge.svg)](https://app.codecov.io/gh/mrc-ide/flodin)
<!-- badges: end -->

`flodin` generates [flodia](https://github.com/mrc-ide/flodia) flow diagram code
from [odin2](https://github.com/mrc-ide/odin2) compartmental models. It reads the
flows between compartments from the model's `update()` or `deriv()` equations,
lays them out on a grid and writes the flodia code to draw them, as a starting
point for a publication-ready diagram.

## Installation

```r
remotes::install_github("mrc-ide/flodin", upgrade = FALSE)
```

## Example

```r
library(flodin)

code <- flodin({
  deriv(S) <- mu * N - beta * S * (D + A) / N + omega * R - mu * S
  deriv(E) <- beta * S * (D + A) / N - sigma * E - mu * E
  deriv(D) <- p * sigma * E - gD * D - mu * D
  deriv(A) <- (1 - p) * sigma * E - gA * A - mu * A
  deriv(R) <- gD * D + gA * A - omega * R - mu * R
  initial(S) <- N - 1
  initial(E) <- 0
  initial(D) <- 1
  initial(A) <- 0
  initial(R) <- 0
  N <- parameter()
  beta <- parameter()
  sigma <- parameter()
  p <- parameter()
  gD <- parameter()
  gA <- parameter()
  omega <- parameter()
  mu <- parameter()
}, name = "seadrs")

code                                  # print the code to paste and edit
f <- flodin_function(code)            # or use it as it is
flodia::flodia_png(f, "seadrs.png")
```

Flows are labelled with their per-capita rate, so `mu * E` is labelled `mu`.
Discrete-time models are labelled the same way: a flow drawn with probability
`1 - exp(-gamma * dt)` is labelled `gamma`, and a note under the diagram explains
the conversion (turn it off with `time_note = FALSE`). Array compartments are
subscripted (`S[i]`) and, when every compartment is stratified the same way,
boxed and labelled with the index range from the model's `dim()` statements;
strata linked by flows (e.g. ageing) are drawn as a stack when every compartment
moves between them at the same rate, and otherwise as separate boxes, one
below another, with flows between strata running down the page (choose with
`strata_layout`). Rates that change over time, through `time` or
`interpolate()`, are labelled as such, e.g. `beta(t)`.
An outflow leaving every compartment at the same rate (e.g. deaths at rate
`mu`) is drawn once, as a single arrow out of the right of a box around the
model, with births coming in from the left (turn this off with
`group_outflows = FALSE`). Compartments that appear in the rate of a flow between other
compartments (the infectious ones, e.g. I in `beta * I / N`) are coloured
differently; `flodin_infectious()` lists them. Use `flodin_flows()` to see the
flows that were found.

Use `orientation = "vertical"` to run the main chain down the page instead
of across it.

Outputs (`output()` equations, and variables that count a flow such as
`update(inc) <- inc + n_SI`) are never drawn as compartments. With
`outputs = TRUE` each is drawn as a dashed line to a label, from the flow it
measures (incidence) or the compartment (prevalence); `flodin_outputs()` lists
what each measures.

The labels and colours are set in lists at the top of the generated code, so
renaming a compartment or a flow, or recolouring one, is a one-line change:

```r
  labels <- list(
    S = "S",
    E = "E",
    ...
  )
  rates <- list(
    S_E = expression(beta * (D + A)/N),
    E_split = expression(sigma),
    ...
  )
  palette <- list(infectious = light_palette("rdor"), other = "grey80")
  col <- list(
    S = palette$other,
    D = palette$infectious,
    ...
  )
```

## License

MIT © Imperial College of Science, Technology and Medicine
