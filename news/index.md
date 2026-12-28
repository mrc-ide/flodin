# Changelog

## flodin 0.0.2

- Outflows written with their rates grouped, e.g. `-(sigma + mu) * E`,
  now pair with the matching inflow (`sigma * E`), as if the terms had
  been written separately, so the E → I flow is no longer lost
  ([\#4](https://github.com/mrc-ide/flodin/issues/4)).

## flodin 0.0.1

- Initial version:
  [`flodin()`](https://mrc-ide.github.io/flodin/reference/flodin.md)
  generates flodia code from an odin2 model,
  [`flodin_flows()`](https://mrc-ide.github.io/flodin/reference/flodin_flows.md)
  lists the flows it finds and
  [`flodin_function()`](https://mrc-ide.github.io/flodin/reference/flodin_function.md)
  turns the generated code into a function to plot.
- Flows are labelled with per-capita rates, in discrete-time models too
  (`1 - exp(-gamma * dt)` is labelled `gamma`, with a note under the
  diagram).
- Array compartments are subscripted and, when all share dimensions,
  boxed with their index range.
- An outflow shared by every compartment (e.g. deaths) is drawn as one
  arrow out of a box around the model; other flows sharing a side of a
  compartment are spread across it, labelled on their outer side.
- Compartments appearing in a rate (e.g. infectious ones) are coloured,
  and listed by
  [`flodin_infectious()`](https://mrc-ide.github.io/flodin/reference/flodin_infectious.md).
- Flows between strata (e.g. ageing) are drawn as arrows into a stack of
  strata behind the stratum box.
