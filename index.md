# flodin

`flodin` generates [flodia](https://github.com/mrc-ide/flodia) flow
diagram code from [odin2](https://github.com/mrc-ide/odin2)
compartmental models. It reads the flows between compartments from the
model’s [`update()`](https://rdrr.io/r/stats/update.html) or
[`deriv()`](https://rdrr.io/r/stats/deriv.html) equations, lays them out
on a grid and writes the flodia code to draw them, as a starting point
for a publication-ready diagram.

## Installation

``` r

remotes::install_github("mrc-ide/flodin", upgrade = FALSE)
```

## Example

``` r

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

Flows are labelled with their per-capita rate, so `mu * E` is labelled
`mu`. Discrete-time models are labelled the same way: a flow drawn with
probability `1 - exp(-gamma * dt)` is labelled `gamma`, and a note under
the diagram explains the conversion (turn it off with
`time_note = FALSE`). Array compartments are subscripted (`S[i]`) and,
when every compartment is stratified the same way, boxed and labelled
with the index range from the model’s
[`dim()`](https://rdrr.io/r/base/dim.html) statements; strata linked by
flows (e.g. ageing) are drawn as a stack when every compartment moves
between them at the same rate, and otherwise as separate boxes, one
below another, with flows between strata running down the page (choose
with `strata_layout`). Rates that change over time, through `time` or
`interpolate()`, are labelled as such, e.g. `beta(t)`. An outflow
leaving every compartment at the same rate (e.g. deaths at rate `mu`) is
drawn once, as a single arrow out of the right of a box around the
model, with births coming in from the left (turn this off with
`group_outflows = FALSE`). Compartments that appear in the rate of a
flow between other compartments (the infectious ones, e.g. I in
`beta * I / N`) are coloured differently;
[`flodin_infectious()`](https://mrc-ide.github.io/flodin/reference/flodin_infectious.md)
lists them. Use
[`flodin_flows()`](https://mrc-ide.github.io/flodin/reference/flodin_flows.md)
to see the flows that were found.

## License

MIT © Imperial College of Science, Technology and Medicine
