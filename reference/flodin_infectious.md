# Find the compartments that drive flows

Find the compartments that appear in the rate of a flow between other
compartments: in an epidemic model, the infectious ones (I appears in
the force of infection `beta * I / N`).

## Usage

``` r
flodin_infectious(expr, input_type = NULL)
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

A character vector of compartment names, in the order the model declares
them.

## Details

Each rate is followed through the model's equations, so
`lambda <- beta * I / N` makes I infectious wherever `lambda` is used.
Denominators are ignored, so normalising by a population total
`N <- S + E + I + R` does not make every compartment infectious; neither
do inflows and outflows (e.g. births in proportion to the total
population), nor a compartment appearing in the rate of its own outflow.

## Examples

``` r
flodin_infectious({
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
#> [1] "I"
```
