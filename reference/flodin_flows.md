# Find the flows in an odin model

Find the flows between compartments of an odin model.

## Usage

``` r
flodin_flows(expr, input_type = NULL)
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

## Value

A `data.frame` with one row per flow and columns:

- `from`, `to`: the compartments the flow leaves and enters (`NA` for
  inflows and outflows respectively). A flow between strata of an array
  compartment (e.g. ageing, `n_age[i]` out and `n_age[i - 1]` in) has
  `from` equal to `to`

- `term`: the term as written in the model

- `rate`: the label for the flow: the per-capita rate, i.e. `term` with
  the `from` compartment removed (`mu * E` becomes `mu`). In
  discrete-time models a flow drawn with probability `1 - exp(-r * dt)`
  is labelled with its rate `r`, so
  `n_IR <- Binomial(I, 1 - exp(-gamma * dt))` becomes `gamma`, as it
  would be in the continuous-time version of the model

- `frac`: for a split, the fraction of the outflow going to `to`,
  otherwise `NA`

## Details

Flows are inferred from the
[`update()`](https://rdrr.io/r/stats/update.html) (discrete time) or
[`deriv()`](https://rdrr.io/r/stats/deriv.html) (continuous time)
equations by splitting each into added and subtracted terms:

- a term subtracted from one compartment and added to another is a flow
  between them;

- a term that is only subtracted is an outflow (e.g. death), and one
  that is only added is an inflow (e.g. birth);

- an outflow written with its rates grouped, `-(sigma + mu) * E`, is
  multiplied out (`-sigma * E - mu * E`) when that lets part of it pair
  with an inflow (`sigma * E`), so it is found as it would be if the
  terms had been written separately;

- an outflow that is shared between several compartments is a split,
  recognised either because each inflow is the outflow multiplied by a
  fraction (`-sigma * E` into `p * sigma * E` and
  `(1 - p) * sigma * E`), or because each inflow is computed from the
  outflow (`n_ED <- Binomial(n_E, p)`, `n_EA <- n_E - n_ED`).

Array indices are dropped, so each array is a single compartment.

## Examples

``` r
flodin_flows({
  deriv(S) <- -beta * S * I / N
  deriv(I) <- beta * S * I / N - gamma * I
  deriv(R) <- gamma * I
  initial(S) <- N - 1
  initial(I) <- 1
  initial(R) <- 0
  N <- parameter(1000)
  beta <- parameter(0.2)
  gamma <- parameter(0.1)
})
#>   from to           term       rate frac
#> 1    S  I beta * S * I/N beta * I/N <NA>
#> 2    I  R      gamma * I      gamma <NA>
```
