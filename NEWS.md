# flodin 0.0.6

* New `flodin_structure()` returns the reading of a model that `flodin_flows()`
  and `flodin()` are built on: every term of each compartment's equation as
  written (array indices included), the index-free string it is paired on, the
  flow it belongs to, and the flows with the compartments their rates depend
  on. It is for other packages that need to read a model the same way; R0din
  uses it to split a model into new infections and other transitions.
* A term holding a gain and a loss in one product, `I * (beta * S / N - gamma)`,
  is multiplied out into `I * beta * S / N` and `- I * gamma`, so the infection
  and the recovery are found as the flows they are. Before, it was drawn as an
  inflow from outside the model, with no flow from S to I or from I to R. A sum
  that scales a flow rather than holding two, such as
  `(1 - eff) * beta * V * I / N` or `(beta - red) * V * I / N`, is left as
  written.
* A term that is zero (`deriv(R) <- 0`) is no longer read as an inflow.
* An outflow is only read as split between compartments when the inflows add
  up to it, as `p * sigma * E` and `(1 - p) * sigma * E` do to `sigma * E`.
  Before, any inflow that was a multiple of an outflow was drawn as part of
  it, and the outflow removed: births to infected mothers, `q * mu * I`, were
  drawn as a flow out of I in place of the deaths `mu * I`. Now those are an
  inflow and an outflow, as written.

# flodin 0.0.5

* `flodin(orientation = "vertical")` lays the diagram out with the main chain
  running down the page: the horizontal layout turned a quarter clockwise, with
  labels set beside vertical flows. Strata are stacked behind and to the lower
  right, as across the page, with flows between strata running across into the
  layers behind; they can be stacked or boxed, but not yet drawn side by side
  vertically (#3).
* Quantities in a rate that vary by stratum keep their index in the label:
  `lambda[i] * S[i]` is labelled `lambda[i]`, not `lambda`. Any array with the
  same dimensions as the compartment is indexed like it, in rates and split
  fractions; arrays summed over are left alone.
* A reduction written in a compartment's equation, e.g. `sum(I)`, is labelled
  as written rather than as odin2's internal `OdinReduce(...)` call.
* A model with no flows between its compartments draws them unconnected,
  rather than failing.
* Strata drawn side by side with no flows between them show dots for the
  strata not drawn, as linked ones do.
* Vertically stacked strata: the labels of the layers behind are shrunk if
  need be to fit across their strips, and deaths leave down the left edge of
  the front stratum rather than through the layers behind.
* The diagram's extent takes in the width of output labels drawn to the side
  and of the discrete-time note.
* A flow from the main row past boxes on it, into a side row or further along
  the main row (e.g. vaccination straight from S to R), goes round the outside
  of the diagram like a loop, rather than through the boxes in between or
  failing (#8).
* Only a split (one rate divided by a probability) is drawn as a fork. Two
  flows out of a compartment at their own rates are drawn separately: the one
  leading to infection (or else further along the chain, or else declared
  first) carries on along the main row, and the other turns off below it.
* Flows round the outside of the diagram go round inflows, outflows and
  outputs drawn there too, and an output of such a flow hangs a quarter of
  the way along it, clear of its label.
* Two articles on the package website: a walk through flodin's features with
  an SEIR model, and a gallery of the structures flodin draws.

# flodin 0.0.4

* `flodin(outputs = TRUE)` draws the model's outputs as labelled dashed lines:
  from the flow an output measures (e.g. incidence) or the compartment
  (e.g. prevalence). `flodin_outputs()` lists the outputs and what each
  measures (#2).
* `output()` equations are no longer drawn as compartments.
* Variables that count a flow rather than hold people (e.g.
  `update(inc) <- inc + n_SI` with `initial(inc, zero_every = 1)`, or
  `deriv(cum_inc) <- beta * S * I / N`) are no longer drawn as compartments
  with an inflow from nowhere.

# flodin 0.0.3

* The generated code sets the compartment labels, flow labels and colours in
  lists at the top (`labels`, `rates`, and `col`, drawn from `palette`), so
  each can be renamed or recoloured in one place (#1).
* Compartments named like an object the generated code uses (e.g. `col`, `r`,
  `extent`) are refused with a clear error, rather than producing code that
  fails to draw.

# flodin 0.0.2

* Outflows written with their rates grouped, e.g. `-(sigma + mu) * E`, now
  pair with the matching inflow (`sigma * E`), as if the terms had been written
  separately, so the E → I flow is no longer lost (#4).

# flodin 0.0.1

* Initial version: `flodin()` generates flodia code from an odin2 model,
  `flodin_flows()` lists the flows it finds and `flodin_function()` turns the
  generated code into a function to plot.
* Flows are labelled with per-capita rates, in discrete-time models too
  (`1 - exp(-gamma * dt)` is labelled `gamma`, with a note under the diagram).
* Array compartments are subscripted and, when all share dimensions, boxed with
  their index range.
* An outflow shared by every compartment (e.g. deaths) is drawn as one arrow
  out of a box around the model; other flows sharing a side of a compartment
  are spread across it, labelled on their outer side.
* Compartments appearing in a rate (e.g. infectious ones) are coloured, and
  listed by `flodin_infectious()`.
* Flows between strata (e.g. ageing) are drawn as arrows into a stack of
  strata behind the stratum box.
