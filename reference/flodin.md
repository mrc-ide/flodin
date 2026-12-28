# Generate flodia code from an odin model

Generate the code for a flodia flow diagram of an odin model.

## Usage

``` r
flodin(
  expr,
  input_type = NULL,
  name = "model_flodia",
  labels = c("expression", "string"),
  group_outflows = TRUE,
  colour_infectious = TRUE,
  time_note = TRUE,
  strata_layout = c("auto", "stack", "side"),
  r = 0.1,
  xgap = NULL,
  ygap = 0.25
)
```

## Arguments

- expr:

  An odin model, given as for
  [`odin2::odin()`](https://mrc-ide.github.io/odin2/reference/odin.html):
  an expression, a character vector of code, or a path to a file.

- input_type:

  Optionally, the type of `expr`, as for
  [`odin2::odin()`](https://mrc-ide.github.io/odin2/reference/odin.html):
  one of `"file"`, `"text"` or `"expression"`.

- name:

  The name to give the generated flodia function.

- labels:

  How to write flow labels: `"expression"` (the default) uses
  [plotmath](https://rdrr.io/r/grDevices/plotmath.html) expressions, so
  `beta` is drawn as a Greek letter; `"string"` writes them as plain
  text.

- group_outflows:

  Whether to draw an outflow that leaves every compartment at the same
  rate (e.g. deaths at rate `mu`) as a single arrow out of the right of
  a box around the whole model, rather than an arrow from each
  compartment. Flows into the model (e.g. births) then come in through
  the left of the box.

- colour_infectious:

  Whether to colour the compartments that appear in the rate of a flow
  between other compartments (the infectious ones in an epidemic model;
  see
  [`flodin_infectious()`](https://mrc-ide.github.io/flodin/reference/flodin_infectious.md))
  differently from the rest. The colours are set at the top of the
  generated code, to change as you like.

- time_note:

  For a discrete-time model, whether to add a note below the diagram
  explaining that flows are labelled with rates, each moving a
  proportion `1 - exp(-rate * dt)` of its compartment per time step.

- strata_layout:

  How to draw the strata of a stratified model whose strata are linked
  by flows (e.g. ageing): `"stack"` draws one stratum with the rest
  stacked behind it, `"side"` draws them as separate boxes, one below
  another. The default, `"auto"`, stacks them when every compartment
  moves between strata at the same rate, and draws them separately
  otherwise. `"side"` also applies to strata that are not linked, which
  are otherwise drawn as one labelled box.

- r, xgap, ygap:

  The node radius and the horizontal and vertical gaps between nodes,
  written into the generated code. By default (`xgap = NULL`) the
  horizontal gap is 0.35, widened if needed so that the widest label of
  a flow between compartments fits in it when drawn at flodia's default
  size.

## Value

A character string of class `flodin_code` holding the code for a
function that draws the diagram with flodia.

## Details

The flows are found with
[`flodin_flows()`](https://mrc-ide.github.io/flodin/reference/flodin_flows.md)
and laid out on a grid: compartments run left to right along the main
chain, splits fan out above and below it, flows back up the chain (e.g.
waning immunity) loop over the top, and inflows and outflows (e.g.
births and deaths) are short vertical arrows.

When every compartment is an array with the same dimensions, one stratum
is drawn in a box labelled with the index range. If there are flows
between strata (e.g. ageing, where `n_age[i]` leaves stratum `i` and
`n_age[i - 1]` arrives from the one before), the other strata are drawn
as a stack of layers behind it. A flow between strata that every
compartment has at the same rate (e.g. ageing) is drawn as one arrow
from the stratum's box into the next layer; one that only some
compartments have is drawn as an arrow from each of them.

Strata can instead be drawn as separate boxes, one below another, so
flows between strata run down the page, across the flows within each
stratum; see `strata_layout`. A few strata of fixed number are all
drawn; otherwise the first two and last two (`i = 1`, `i = 2`,
`i = n - 1`, `i = n`), with a gap between. Flows between strata go from
box to box when every compartment has them at the same rate, and from
compartment to compartment otherwise, straight down or round the left of
the boxes. They run downwards when stratum `i` takes from stratum
`i - 1`, and upwards when it takes from `i + 1`.

Quantities in a rate that change over time (depending on `time` or an
interpolated value, directly or through other equations) are labelled as
functions of time, e.g. `beta(t)`.

The result is R source for a flodia function, meant as a starting point:
print it, paste it into a script and adjust positions and labels from
there. Use
[`flodin_function()`](https://mrc-ide.github.io/flodin/reference/flodin_function.md)
to turn it into a function to plot straight away.

## Examples

``` r
code <- flodin({
  deriv(S) <- -beta * S * I / N
  deriv(I) <- beta * S * I / N - gamma * I
  deriv(R) <- gamma * I
  initial(S) <- N - 1
  initial(I) <- 1
  initial(R) <- 0
  N <- parameter(1000)
  beta <- parameter(0.2)
  gamma <- parameter(0.1)
}, name = "sir")
code
#> sir <- function() {
#>   r <- 0.1
#>   xgap <- 0.35
#>   ygap <- 0.25
#> 
#>   # compartments appearing in a rate (e.g. infectious ones) stand out
#>   col <- list(infectious = light_palette("rdor"), other = "grey80")
#> 
#>   # compartments
#>   S <- node(x = 0, y = 0, r = r, label = "S", node_col = col$other)
#>   I <- node(x = 1 * (2 * r + xgap), y = 0, r = r, label = "I", node_col = col$infectious)
#>   R <- node(x = 2 * (2 * r + xgap), y = 0, r = r, label = "R", node_col = col$other)
#> 
#>   # flows
#>   flowx(S, I, label = expression(beta * I/N))
#>   flowx(I, R, label = expression(gamma))
#> 
#>   extent <- list(
#>     x0 = min(S$x0, I$x0, R$x0),
#>     x1 = max(S$x1, I$x1, R$x1),
#>     y0 = min(S$y0, I$y0, R$y0),
#>     y1 = max(S$y1, I$y1, R$y1))
#> 
#>   extent
#> }
```
