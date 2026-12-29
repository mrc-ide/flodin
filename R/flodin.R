##' Generate the code for a flodia flow diagram of an odin model.
##'
##' The flows are found with [flodin_flows()] and laid out on a grid:
##' compartments run left to right along the main chain, splits (by a
##' probability) fork above and below it, a second flow out of a
##' compartment at its own rate turns off below it (infection staying
##' on the main chain), flows back up the chain (e.g. waning immunity)
##' loop over the top, and inflows and outflows (e.g. births and
##' deaths) are short vertical arrows.
##'
##' When every compartment is an array with the same dimensions, one
##' stratum is drawn in a box labelled with the index range. If there
##' are flows between strata (e.g. ageing, where `n_age[i]` leaves
##' stratum `i` and `n_age[i - 1]` arrives from the one before), the
##' other strata are drawn as a stack of layers behind it. A flow
##' between strata that every compartment has at the same rate (e.g.
##' ageing) is drawn as one arrow from the stratum's box into the next
##' layer; one that only some compartments have is drawn as an arrow from
##' each of them.
##'
##' Strata can instead be drawn as separate boxes, one below another,
##' so flows between strata run down the page, across the flows within
##' each stratum; see `strata_layout`. A few strata of fixed number are
##' all drawn; otherwise the first two and last two (`i = 1`, `i = 2`,
##' `i = n - 1`, `i = n`), with a gap between. Flows between strata go
##' from box to box when every compartment has them at the same rate,
##' and from compartment to compartment otherwise, straight down or
##' round the left of the boxes. They run downwards when stratum `i`
##' takes from stratum `i - 1`, and upwards when it takes from `i + 1`.
##'
##' With `orientation = "vertical"` the same layout is turned a quarter
##' clockwise, so the main chain runs down the page.
##'
##' Quantities in a rate that change over time (depending on `time`
##' or an interpolated value, directly or through other equations) are
##' labelled as functions of time, e.g. `beta(t)`.
##'
##' The result is R source for a flodia function, meant as a starting
##' point: print it, paste it into a script and adjust positions and
##' labels from there. Use [flodin_function()] to turn it into a
##' function to plot straight away.
##'
##' The labels and colours are set in lists at the top of the generated
##' code, so each can be changed in one place: `labels` holds the
##' compartment labels (and, for a stratified model, `.strata`, the
##' text labelling the strata), `rates` the flow labels, named by
##' `from_to` (`in_X` and `out_X` for flows into and out of the model,
##' `between_X` for flows between strata, `out_all` and `between_all`
##' for flows shared by every compartment), and `col` each
##' compartment's colour, drawn from the categories in `palette`.
##' Compartments can't be given names that the generated code uses for
##' its own objects, such as `col`, `r` or `extent`.
##'
##' @title Generate flodia code from an odin model
##'
##' @inheritParams flodin_flows
##'
##' @param name The name to give the generated flodia function.
##'
##' @param labels How to write the labels: `"expression"` (the
##'   default) uses [plotmath][grDevices::plotmath] expressions, so
##'   `beta` is drawn as a Greek letter; `"string"` writes them as
##'   plain text.
##'
##' @param group_outflows Whether to draw an outflow that leaves every
##'   compartment at the same rate (e.g. deaths at rate `mu`) as a
##'   single arrow out of the right of a box around the whole model,
##'   rather than an arrow from each compartment. Flows into the model
##'   (e.g. births) then come in through the left of the box.
##'
##' @param colour_infectious Whether to colour the compartments that
##'   appear in the rate of a flow between other compartments (the
##'   infectious ones in an epidemic model; see [flodin_infectious()])
##'   differently from the rest. The colours are set at the top of the
##'   generated code, to change as you like.
##'
##' @param strata_layout How to draw the strata of a stratified model
##'   whose strata are linked by flows (e.g. ageing): `"stack"` draws
##'   one stratum with the rest stacked behind it, `"side"` draws them
##'   as separate boxes, one below another. The default, `"auto"`,
##'   stacks them when every compartment moves between strata at the
##'   same rate, and draws them separately otherwise. `"side"` also applies to strata that are
##'   not linked, which are otherwise drawn as one labelled box.
##'
##' @param time_note For a discrete-time model, whether to add a note
##'   below the diagram explaining that flows are labelled with rates,
##'   each moving a proportion `1 - exp(-rate * dt)` of its compartment
##'   per time step.
##'
##' @param orientation Which way the main chain of compartments runs:
##'   `"horizontal"` (the default), left to right, or `"vertical"`, top
##'   to bottom. The vertical layout is the horizontal one turned a
##'   quarter clockwise: splits fan out left and right, loops go round
##'   the right, outflows leave to the left and inflows come in from
##'   the right (or, into a box around the model, through its top).
##'   Strata are stacked behind and to the lower right, as across the
##'   page, with flows between strata running across into the layers
##'   behind.
##'   `strata_layout = "side"` is not yet available vertically, and
##'   `"auto"` stacks the strata instead.
##'
##' @param outputs Whether to draw the model's outputs (see
##'   [flodin_outputs()]): each output that measures a flow (e.g.
##'   incidence) or a compartment (e.g. prevalence) is drawn as a dashed
##'   line from it to a label. Outputs that are neither, or that measure
##'   a flow between strata, are listed in a message and not drawn.
##'   Variables that only count a flow are never drawn as compartments,
##'   whatever this is set to.
##'
##' @param r,xgap,ygap The node radius and the horizontal and vertical
##'   gaps between nodes, written into the generated code. By default
##'   (`xgap = NULL`) the horizontal gap is 0.35, widened if needed so
##'   that the widest label of a flow between compartments fits in it
##'   when drawn at flodia's default size.
##'
##' @return A character string of class `flodin_code` holding the code
##'   for a function that draws the diagram with flodia.
##'
##' @export
##' @examples
##' code <- flodin({
##'   deriv(S) <- -beta * S * I / N
##'   deriv(I) <- beta * S * I / N - gamma * I
##'   deriv(R) <- gamma * I
##'   initial(S) <- N - 1
##'   initial(I) <- 1
##'   initial(R) <- 0
##'   N <- parameter(1000)
##'   beta <- parameter(0.2)
##'   gamma <- parameter(0.1)
##' }, name = "sir")
##' code
flodin <- function(expr, input_type = NULL, name = "model_flodia",
                   labels = c("expression", "string"),
                   group_outflows = TRUE, colour_infectious = TRUE,
                   time_note = TRUE,
                   strata_layout = c("auto", "stack", "side"),
                   outputs = FALSE,
                   orientation = c("horizontal", "vertical"),
                   r = 0.1, xgap = NULL, ygap = 0.25) {
  call <- environment()
  labels <- match.arg(labels)
  strata_layout <- match.arg(strata_layout)
  orientation <- match.arg(orientation)
  vertical <- orientation == "vertical"
  if (vertical && strata_layout == "side") {
    cli::cli_abort(
      c('{.code strata_layout = "side"} is not yet available with
         {.code orientation = "vertical"}',
        i = 'Use {.code strata_layout = "stack"}, or a horizontal layout'),
      arg = "strata_layout")
  }
  if (!(is.character(name) && length(name) == 1 && make.names(name) == name)) {
    cli::cli_abort("{.arg name} must be a syntactically valid R name",
                   arg = "name")
  }
  dat <- odin_parse_model(rlang::enquo(expr), input_type, call)
  check_compartment_names(dat$variables, call)
  flows <- model_flows(dat)
  dims <- odin_compartment_dims(dat)
  note <- if (time_note && dat$time == "discrete") discrete_time_note
  common <- if (group_outflows) common_outflows(dat$variables, flows)
  ## infection is kept along the main row, whether coloured or not
  flows$to_infectious <- flows$to %in% rate_compartments(dat, flows)
  infectious <- if (colour_infectious) rate_compartments(dat, flows)
  ## rates that change over time are labelled as such, e.g. beta(t)
  vary <- time_varying(dat)
  shown <- if (outputs) shown_outputs(dat, flows, labels)
  flows$rate <- vapply(flows$rate, mark_time_varying, "", vary,
                       USE.NAMES = FALSE)
  if (is.null(xgap)) {
    width_at <- function(xgap) {
      code <- flodia_code(dat$variables, flows, dims, common, infectious,
                          note, name, labels, r, xgap, ygap, strata_layout,
                          strata_direction(dat), shown, vertical)
      z <- flodia::flodia_null(flodin_function(code))
      z$x1 - z$x0
    }
    xgap <- fit_xgap(dat$variables, flows, labels, width_at)
  }
  code <- flodia_code(dat$variables, flows, dims, common, infectious, note,
                      name, labels, r, xgap, ygap, strata_layout,
                      strata_direction(dat), shown, vertical)
  if (!is.null(shown) && length(attr(code, "undrawn")) > 0) {
    shown$undrawn <- c(shown$undrawn, attr(code, "undrawn"))
  }
  if (!is.null(shown) && length(shown$undrawn) > 0) {
    cli::cli_inform(c(
      "Not drawing output{?s} {.val {unique(shown$undrawn)}}",
      i = "See {.fn flodin_outputs} for what each output measures"))
  }
  attr(code, "undrawn") <- NULL
  structure(code, class = "flodin_code")
}


##' @export
print.flodin_code <- function(x, ...) {
  cat(x, sep = "\n")
  invisible(x)
}


##' Evaluate code generated by [flodin()] to get a flodia function,
##' ready to pass to [flodia::flodia()], [flodia::flodia_png()] or
##' [flodia::flodia_pdf()].
##'
##' @title Turn generated flodia code into a function
##'
##' @param code Code from [flodin()].
##'
##' @return The flodia function.
##'
##' @export
##' @examples
##' code <- flodin({
##'   update(S) <- S - n_SI
##'   update(I) <- I + n_SI - n_IR
##'   update(R) <- R + n_IR
##'   initial(S) <- 990
##'   initial(I) <- 10
##'   initial(R) <- 0
##'   n_SI <- Binomial(S, 1 - exp(-beta * I / 1000 * dt))
##'   n_IR <- Binomial(I, 1 - exp(-gamma * dt))
##'   beta <- parameter(0.2)
##'   gamma <- parameter(0.1)
##' })
##' f <- flodin_function(code)
##' if (requireNamespace("flodia", quietly = TRUE)) {
##'   flodia::flodia(f)
##' }
flodin_function <- function(code) {
  rlang::check_installed("flodia")
  exprs <- parse(text = code, keep.source = FALSE)
  env <- new.env(parent = asNamespace("flodia"))
  for (e in exprs) {
    value <- eval(e, env)
  }
  if (!is.function(value)) {
    cli::cli_abort("{.arg code} did not define a function")
  }
  value
}


discrete_time_note <- paste0(
  "Discrete-time model: on average, a flow at rate r moves a\n",
  "proportion 1 - exp(-r * dt) of its compartment each time step dt")


## Outflow rates shared by every compartment (e.g. deaths at rate mu),
## which can be drawn once, out of a box around the whole model
common_outflows <- function(variables, flows) {
  outs <- flows[is.na(flows$to), ]
  if (length(variables) < 2 || nrow(outs) == 0) {
    return(character())
  }
  rates <- unique(outs$rate)
  rates[vapply(rates, function(r) all(variables %in% outs$from[outs$rate == r]),
               TRUE)]
}


## The outputs to draw: those measuring a flow or compartment, with the
## label each is drawn with; the others are `undrawn`
shown_outputs <- function(dat, flows, labels) {
  out <- model_outputs(dat, flows)
  drawn <- out[out$kind != "other", ]
  names <- unique(drawn$name)
  dims <- odin_compartment_dims(dat, names)
  list(outputs = drawn,
       labels = vapply(names, function(v) node_label(v, dims[[v]]), ""),
       undrawn = unique(out$name[out$kind == "other"]))
}


flodia_code <- function(variables, flows, dims, common, infectious, note,
                        name, labels, r, xgap, ygap,
                        strata_layout = "auto", direction = "forward",
                        shown = NULL, vertical = FALSE) {
  o <- orientation(vertical)
  rates <- rate_registry(labels)
  label <- rates$label
  shared <- is.na(flows$to) & flows$rate %in% common
  strata <- strata_label(dims)
  ## a box drawn only to collect shared outflows is the edge of the
  ## model, so inflows come from outside it
  inflows_outside <- is.null(strata) && length(common) > 0
  ## flows between strata of a compartment (e.g. ageing) are drawn as
  ## arrows into a stack of strata behind the box; without a box they
  ## are drawn as plain outflows
  self <- !is.na(flows$to) & !is.na(flows$from) & flows$from == flows$to
  linked <- !is.null(strata) && any(self)
  if (!linked) {
    flows$to[self] <- NA
  }
  ## a rate every compartment moves between strata at (e.g. ageing) is
  ## a property of the strata, so is drawn once, from stratum to stratum
  common_between <- if (linked) {
    common_outflows(variables, transform(flows[self, ], to = NA))
  } else {
    character()
  }
  shared_between <- self & flows$rate %in% common_between
  ## strata are stacked when what links them is shared by every
  ## compartment, and otherwise set side by side so that each
  ## compartment's own flow between strata can be drawn
  if (is.null(strata)) {
    strata_layout <- "none"
  } else if (strata_layout == "auto") {
    ## (strata can't yet be drawn side by side vertically)
    strata_layout <- if (!linked) "box" else
      if (all(shared_between[self]) || vertical) "stack" else "side"
  } else if (strata_layout == "stack" && !linked) {
    strata_layout <- "box"
  }
  stacked <- strata_layout == "stack"
  side <- strata_layout == "side"
  ## outputs of a flow shared by every compartment hang from its single
  ## arrow out of the box
  outputs <- shown$outputs
  on_shared <- character()
  if (!is.null(outputs) && nrow(outputs) > 0) {
    is_shared <- outputs$kind == "flow" & is.na(outputs$to) &
      outputs$term %in% flows$term[shared]
    on_shared <- unique(outputs$name[is_shared])
    on_shared <- on_shared[vapply(on_shared, function(n) {
      all(is_shared[outputs$name == n])
    }, TRUE)]
    outputs <- outputs[!(outputs$name %in% on_shared), ]
  }
  drawn <- flodia_body(variables, flows[!shared & !(linked & self), ], dims,
                       infectious, label, inflows_outside,
                       if (linked) flows[self & !shared_between, ], side,
                       outputs, vertical)
  body <- drawn$body

  header <- c(
    sprintf("%s <- function() {", name),
    sprintf("  r <- %s", r),
    sprintf("  xgap <- %s", xgap),
    sprintf("  ygap <- %s", ygap),
    "")
  header <- c(
    header,
    labels_code(variables, dims, strata_texts(dims, strata_layout),
                shown$labels),
    if (length(shown$labels) > 0) {
      c("  # a point on a flow, to hang an output from",
        "  at <- function(x, y) list(x0 = x, x1 = x, y0 = y, y1 = y)",
        "")
    },
    "@rates@",
    if (length(infectious) > 0) {
      c("  # colours: change a category, or a single compartment; compartments",
        "  # appearing in a rate (e.g. infectious ones) stand out",
        '  palette <- list(infectious = light_palette("rdor"), other = "grey80")')
    } else {
      c("  # colours: change a category, or a single compartment",
        '  palette <- list(other = "grey80")')
    },
    "  col <- list(",
    sprintf("    %s = palette$%s%s", variables,
            ifelse(variables %in% infectious, "infectious", "other"),
            c(rep(",", length(variables) - 1), "")),
    "  )",
    "")

  if (is.null(note)) {
    note_code <- character()
  } else {
    note_code <- c(
      "",
      "  # explain how rates relate to the time step",
      sprintf("  note <- %s", deparse(note, width.cutoff = 500L)),
      "  text(extent$x0, extent$y0 - 0.1, note, adj = c(0, 1), cex = 0.6)",
      "  extent$y0 <- extent$y0 - 0.25",
      "  extent$x1 <- max(extent$x1, extent$x0 + strwidth(note, cex = 0.6))")
  }

  if (is.null(strata) && length(common) == 0) {
    out <- c(header, indent(body), note_code, "", "  extent", "}")
    return(structure(with_spacing(out, rates$code()),
                     undrawn = drawn$undrawn))
  }

  ## Draw the model inside a box: when every compartment is stratified
  ## the same way the box is labelled with the index range, and flows
  ## out of every compartment leave the box as a single arrow
  inner <- if (is.null(strata)) "compartments" else "stratum"
  out <- c(
    header,
    if (is.null(strata)) "  # the model, to be drawn in a box" else
      if (side) "  # one stratum of the model, drawn from y0" else
        "  # one stratum of the model",
    sprintf("  %s <- function(%s) {", inner, if (side) "y0 = 0" else ""),
    indent(body, 2),
    "    extent",
    "  }",
    "")
  if (is.null(strata)) {
    out <- c(out,
             "  # box the model",
             sprintf("  g <- group(%s, oma = rep(pad, 4))", inner))
  } else if (side) {
    out <- c(out, side_strata_code(
      dims, direction, label, common_between, flows[self & !shared_between, ],
      drawn$clear_below, wrap = length(common) > 0))
  } else if (stacked) {
    ## label the front stratum with the first index and the back one
    ## with the last, leaving room at the bottom left for the label
    ## vertically, arrows from compartments run across into the layers
    ## behind, offset down by d: leave room above so that the top one
    ## lands inside them, not along their top edge
    top <- if (vertical && length(drawn$between) > 0) "pad + 0.15" else "pad"
    out <- c(out,
             "  # box the first stratum, leaving room below for its label",
             sprintf("  g <- group(%s, oma = c(pad + lab_h, pad, %s, pad))", inner, top))
  } else {
    out <- c(out,
             "  # box the stratum, leaving room above for the index label",
             sprintf("  g <- group(%s, oma = c(pad, pad, pad + lab_h, pad))", inner),
             "  text(g$x0 + pad, g$y1 - pad - lab_h / 2, labels$.strata, adj = 0)")
  }
  if (stacked && vertical) {
    out <- c(out,
             "",
             "  # the other strata, stacked behind: each layer shows as a strip",
             "  # to the right of and below the one in front",
             "  d <- 0.15",
             "  layer <- function(k) {",
             "    x0 <- g$x0 + k * d",
             "    x1 <- g$x1 + k * d",
             "    y0 <- g$y0 - k * d",
             "    y1 <- g$y1 - k * d",
             "    polygon(c(x1 - d, x1, x1, x0, x0, x1 - d),",
             "            c(y1, y1, y0, y0, y0 + d, y0 + d), col = grey(0.8 + 0.05 * k))",
             "  }",
             "  layer(1)",
             "  layer(2)",
             "",
             "  # flows between strata, across into the next layer",
             if (length(common_between) > 0) {
               lab <- label(paste(common_between, collapse = " + "), "between_all")
               c(sprintf("  between_all <- flowx(from = g, length = 0.8 * d, label = %s)",
                         lab),
                 "  layer1 <- list(x0 = g$x0 + d, x1 = g$x1 + d, y0 = g$y0 - d, y1 = g$y1 - d)",
                 sprintf("  flowx(from = layer1, length = 0.8 * d, label = %s)", lab))
             },
             if (length(drawn$between) > 0) paste0("  ", drawn$between),
             "",
             "  # label the strata at their bottom left: first, ..., last,",
             "  # smaller if need be to fit across a box",
             "  fit <- function(label) min(0.8, 0.8 * (g$x1 - g$x0 - 2 * pad) / strwidth(label, cex = 0.8))",
             "  text(g$x0 + pad, g$y0 + pad + lab_h / 2, labels$.strata[[1]], adj = 0, cex = fit(labels$.strata[[1]]))",
             "  text(g$x0 + d + pad, g$y0 - d / 2, \"...\", adj = 0, cex = 0.8)",
             "  text(g$x0 + 2 * d + pad, g$y0 - 3 * d / 2, labels$.strata[[2]], adj = 0, cex = fit(labels$.strata[[2]]))",
             "",
             "  extent <- list(x0 = g$x0, x1 = g$x1 + 2 * d, y0 = g$y0 - 2 * d, y1 = g$y1)")
  } else   if (stacked) {
    out <- c(out,
             "",
             "  # the other strata, stacked behind: each layer shows as a strip",
             "  # below and to the right of the one in front",
             "  d <- 0.15",
             "  layer <- function(k) {",
             "    x0 <- g$x0 + k * d",
             "    x1 <- g$x1 + k * d",
             "    y0 <- g$y0 - k * d",
             "    y1 <- g$y1 - k * d",
             "    polygon(c(x1 - d, x1, x1, x0, x0, x1 - d),",
             "            c(y1, y1, y0, y0, y0 + d, y0 + d), col = grey(0.8 + 0.05 * k))",
             "  }",
             "  layer(1)",
             "  layer(2)",
             "",
             "  # flows between strata, into the next layer",
             if (length(common_between) > 0) {
               lab <- label(paste(common_between, collapse = " + "), "between_all")
               c(sprintf("  between_all <- flowy(from = g, length = -0.8 * d, label = %s)",
                         lab),
                 "  layer1 <- list(x0 = g$x0 + d, x1 = g$x1 + d, y0 = g$y0 - d, y1 = g$y1 - d)",
                 sprintf("  flowy(from = layer1, length = -0.8 * d, label = %s)", lab))
             },
             if (length(drawn$between) > 0) paste0("  ", drawn$between),
             "",
             "  # label the strata at their bottom left: first, ..., last",
             if (length(drawn$between) > 0) {
               ids <- grep("^between_", sub(" <- .*", "", drawn$between),
                           value = TRUE)
               c("  # (clear of an arrow between strata near the left edge)",
                 sprintf("  lab_x <- min(%s) - g$x0",
                         paste0(ids, "$x", collapse = ", ")),
                 "  lab_x <- if (lab_x < 0.5) lab_x + 2 * lgap else pad")
             } else {
               "  lab_x <- pad"
             },
             "  text(g$x0 + lab_x, g$y0 + pad + lab_h / 2, labels$.strata[[1]], adj = 0, cex = 0.8)",
             "  text(g$x0 + d + lab_x, g$y0 - d / 2, \"...\", adj = 0, cex = 0.8)",
             "  text(g$x0 + 2 * d + lab_x, g$y0 - 3 * d / 2, labels$.strata[[2]], adj = 0, cex = 0.8)",
             "",
             "  extent <- list(x0 = g$x0, x1 = g$x1 + 2 * d, y0 = g$y0 - 2 * d, y1 = g$y1)")
  } else if (!side) {
    out <- c(out, "", "  extent <- list(x0 = g$x0, x1 = g$x1, y0 = g$y0, y1 = g$y1)")
  }
  if (length(drawn$outside) > 0) {
    out <- c(out,
             "",
             "  # flows into the model",
             paste0("  ", drawn$outside),
             vapply(c("x0", "x1", "y0", "y1"), function(e) {
               ids <- sub(" <- .*", "", drawn$outside)
               sprintf("  extent$%s <- %s(%s)", e,
                       if (e %in% c("x0", "y0")) "min" else "max",
                       paste(c(paste0("extent$", e), paste0(ids, "$", e)),
                             collapse = ", "))
             }, "", USE.NAMES = FALSE),
             paste0("  ", drawn$outside_outputs))
  }
  if (length(common) > 0) {
    out <- c(out,
             "",
             if (vertical) {
               "  # flows out of every compartment, out of the bottom of the box"
             } else {
               "  # flows out of every compartment, out of the right of the box"
             },
             if (vertical && stacked) {
               ## from the front stratum, down its left edge clear of
               ## the strata behind (offset to the right by d), labelled
               ## on the left
               lab <- label(paste(common, collapse = " + "), "out_all")
               c(sprintf("  out_all <- flowy(from = g, length = -(2 * d + ygap), pos = d / (2 * (g$x1 - g$x0)), label = %s, label_gap = -beside(%s), label_y = g$y0 - 2 * d - ygap / 2)",
                         lab, lab),
                 sprintf("  extent$x0 <- min(extent$x0, out_all$x - lgap - strwidth(%s, cex = 0.8))",
                         lab))
             } else if (vertical) {
               lab <- label(paste(common, collapse = " + "), "out_all")
               sprintf("  out_all <- flowy(from = g, length = -ygap, label = %s, label_gap = beside(%s))",
                       lab, lab)
             } else if (stacked) {
               ## from the front stratum, past the strata behind
               sprintf("  out_all <- flowx(from = g, length = 2 * d + xgap, label = %s, label_x = g$x1 + 2 * d + xgap / 2)",
                       label(paste(common, collapse = " + "), "out_all"))
             } else {
               sprintf("  out_all <- flowx(from = g, length = xgap, label = %s)",
                       label(paste(common, collapse = " + "), "out_all"))
             },
             if (vertical) "  extent$y0 <- out_all$y0" else
               "  extent$x1 <- out_all$x1")
    for (n in on_shared) {
      oc <- output_code(paste0("output_", n), "out_all$x", "out_all$y",
                        o$dir("down"), sprintf("labels$%s", n))
      out <- c(out, "", "  # an output of the flow out of every compartment",
               paste0("  ", oc$code),
               paste0("  ", extent_update(oc)))
    }
  }
  out <- c(out, note_code, "", "  extent", "}")
  structure(with_spacing(out, rates$code()), undrawn = drawn$undrawn)
}


## A dashed line, from a point (x, y) on a flow, to an output's label,
## and where it reaches to, for the diagram's extent
## The line widening the diagram's extent to take in output `o`
extent_update <- function(o) {
  sprintf("extent$%s <- %s(extent$%s, %s)", o$side, o$fn, o$side, o$extent)
}


## The code for an output's dashed line at (x, y) and its label, with
## how far it reaches: `extent` on `side` of the diagram, which is
## widened with `fn` (min or max) to take it in
output_code <- function(id, x, y, dir, label) {
  at <- sprintf("at(%s, %s)", x, y)
  switch(
    dir,
    down = list(
      code = c(
        sprintf("%s <- flowy(from = %s, length = -ygap / 2, arr_lty = 2, arr_width = 0)", id, at),
        sprintf("text(%s$x, %s$y0 - lgap, %s, adj = c(0.5, 1), cex = 0.8)", id, id, label)),
      extent = sprintf("%s$y0 - lgap - lab_h", id), side = "y0", fn = "min"),
    up = list(
      code = c(
        sprintf("%s <- flowy(from = %s, length = ygap / 2, arr_lty = 2, arr_width = 0)", id, at),
        sprintf("text(%s$x, %s$y1 + lgap, %s, adj = c(0.5, 0), cex = 0.8)", id, id, label)),
      extent = sprintf("%s$y1 + lgap + lab_h", id), side = "y1", fn = "max"),
    left = list(
      code = c(
        sprintf("%s <- flowx(from = %s, length = -xgap / 3, arr_lty = 2, arr_width = 0)", id, at),
        sprintf("text(%s$x0 - lgap, %s$y, %s, adj = c(1, 0.5), cex = 0.8)", id, id, label)),
      extent = sprintf("%s$x0 - lgap - strwidth(%s, cex = 0.8)", id, label),
      side = "x0", fn = "min"),
    right = list(
      code = c(
        sprintf("%s <- flowx(from = %s, length = xgap / 3, arr_lty = 2, arr_width = 0)", id, at),
        sprintf("text(%s$x1 + lgap, %s$y, %s, adj = c(0, 0.5), cex = 0.8)", id, id, label)),
      extent = sprintf("%s$x1 + lgap + strwidth(%s, cex = 0.8)", id, label),
      side = "x1", fn = "max"))
}


## A horizontal gap between compartments wide enough for the widest
## label on a flow between them. flodia scales a diagram to fit its
## device, so how wide a label is in diagram units depends on how wide
## the diagram is, which grows with the gap. `width_at(xgap)` gives the
## diagram's width for a gap; it grows in proportion, so the gap that
## just fits the label (assuming the default flodia_png() width of 6
## inches) is found from two widths.
fit_xgap <- function(variables, flows, labels, width_at, min = 0.35,
                     max = 1) {
  lay <- model_layout(variables, flows)
  e <- lay$edges[!lay$edges$back, ]
  rates <- unique(c(e$rate, e$frac[!is.na(e$frac)]))
  if (length(rates) == 0 || !requireNamespace("flodia", quietly = TRUE)) {
    return(min)
  }
  old <- grDevices::dev.cur()
  grDevices::pdf(NULL)
  on.exit({
    grDevices::dev.off()
    if (old > 1) grDevices::dev.set(old)
  })
  label <- max(vapply(rates, function(x) {
    lab <- if (labels == "expression") as.expression(str2lang(x)) else x
    graphics::strwidth(lab, units = "inches", cex = 0.8)
  }, 0)) / 6
  ## diagram width = a + b * xgap; need xgap >= label * width + room
  w0 <- width_at(min)
  w1 <- width_at(2 * min)
  b <- (w1 - w0) / min
  a <- w0 - b * min
  room <- 0.2
  if (label * b >= 1) {
    return(max)
  }
  xgap <- (room + label * a) / (1 - label * b)
  round(min(max(xgap, min), max), 2)
}


## Define the spacing the generated code uses, after r, xgap and ygap,
## and return the code as one string
with_spacing <- function(out, rates = character()) {
  i <- match("@rates@", out)
  if (!is.na(i)) {
    out <- append(out[-i], rates, i - 1)
  }
  uses <- function(x) any(grepl(sprintf("\\b%s\\b", x), out))
  spacing <- c(
    ## (beside() uses lgap)
    if (uses("lgap") || uses("beside")) "  lgap <- 0.05 # gap between a flow and its label",
    if (uses("pad")) "  pad <- 0.05 # margin inside a box",
    if (uses("lab_h")) "  lab_h <- 0.1 # room for a box's label",
    if (uses("beside")) c(
      "  # how far from a vertical flow to centre its label, to set it beside",
      "  beside <- function(label) lgap + strwidth(label, cex = 0.8) / 2"))
  at <- grep("^  ygap <- ", out)[[1]]
  paste(append(out, spacing, at), collapse = "\n")
}


## Strata drawn as separate boxes, one below another, so flows between
## strata run down the page, across the flows within each stratum: every
## stratum when there are only a few of a fixed number, otherwise the
## first two and the last two with a gap between. Flows shared by every
## compartment go from box to box; others from compartment to
## compartment, straight down if nothing is in the way and round the
## left of the boxes otherwise. With `wrap`, the strata are boxed
## together so shared outflows (deaths) can leave from that box as
## `g`. Ends by setting `extent`.
side_strata_code <- function(dims, direction, label, common_between, between,
                             clear_below, wrap) {
  labs <- side_strata_labels(dims)
  n <- length(labs)
  dots <- attr(labs, "dots")
  g <- paste0("g", seq_len(n))
  ## gaps (in units of `gap`) above each box: one between neighbours,
  ## three across the gap standing for the strata not drawn
  units <- cumsum(c(0, ifelse(seq_len(n - 1) == dots, 3, 1)))
  oma <- "oma = c(pad + lab_h, pad, pad, pad)"
  ret <- c(
    "  # each stratum in its own box, one below another, labelled at its",
    "  # bottom left",
    "  gap <- ygap",
    sprintf("  g1 <- group(stratum, %s)", oma),
    "  h <- g1$y1 - g1$y0",
    if (n > 1) sprintf(
      "  %s <- group(stratum, args = list(y0 = -(%s)), %s)", g[-1],
      sprintf("%s * h + %s * gap", seq_len(n - 1), units[-1]), oma),
    "")
  ## stratum labels sit clear of flows dropping out of a compartment
  ## near the left edge
  drops <- intersect(unique(between$from), clear_below)
  if (length(drops) > 0) {
    ret <- c(ret,
             sprintf("  lab_x <- min(%s) - g1$x0",
                     paste0("g1$", drops, "$x", collapse = ", ")),
             "  lab_x <- if (lab_x < 0.5) lab_x + 2 * lgap else pad")
  } else {
    ret <- c(ret, "  lab_x <- pad")
  }
  ret <- c(ret,
    sprintf("  text(%s$x0 + lab_x, %s$y0 + pad + lab_h / 2, labels$.strata[[%d]], adj = 0, cex = 0.8)",
            g, g, seq_len(n)),
    "",
    "  # flows between strata, labelled in the gap between boxes")
  fwd <- direction == "forward"
  for (k in seq_len(n - 1)) {
    a <- g[[k]]
    b <- g[[k + 1]]
    flows <- c(
      if (length(common_between) > 0) {
        list(list(v = NULL, lab = label(paste(common_between, collapse = " + "),
                                        "between_all")))
      },
      lapply(unique(between$from), function(v) {
        list(v = v, lab = label(paste(between$rate[between$from == v],
                                      collapse = " + "), paste0("between_", v)))
      }))
    for (f in flows) {
      ## the ends of the flow in the upper and lower box
      up <- if (is.null(f$v)) a else paste0(a, "$", f$v)
      lo <- if (is.null(f$v)) b else paste0(b, "$", f$v)
      ## from a compartment, the flow leaves its box below it
      edge <- if (is.null(f$v)) "" else sprintf(" + %s$y0 - %s$y0", up, a)
      if (!is.null(f$v) && !(f$v %in% clear_below)) {
        ## round the left of the boxes
        ft <- if (fwd) c(up, lo) else c(lo, up)
        ret <- c(ret, sprintf(
          "  turnx(%s, mid_x = %s$x0 - xgap / 2, %s, label = %s, label_gap = -lgap, pos_from = %s, pos_to = %s)",
          ft[[1]], a, ft[[2]], f$lab,
          ## leave low and arrive high going down (and the reverse going
          ## up), so flows into and out of a stratum don't meet
          if (fwd) 0.3 else 0.7, if (fwd) 0.7 else 0.3))
      } else if (k != dots) {
        ft <- if (fwd) c(up, lo) else c(lo, up)
        ret <- c(ret, sprintf(
          "  flowy(from = %s, to = %s, label = %s, label_y = (%s$y0 + %s$y1) / 2)",
          ft[[1]], ft[[2]], f$lab, a, b))
      } else {
        ## into and out of the gap standing for the strata not drawn
        tail <- sprintf("-(gap%s)", edge)
        head <- sprintf("-(gap + %s$y1 - %s$y1)", b, lo)
        if (is.null(f$v)) {
          head <- "-gap"
        }
        ly <- sprintf(", label_y = %s$y0 - gap / 2)", a)
        lyb <- sprintf(", label_y = %s$y1 + gap / 2)", b)
        if (fwd) {
          ret <- c(ret,
            sprintf("  flowy(from = %s, length = %s, label = %s%s", up, tail,
                    f$lab, ly),
            sprintf("  flowy(to = %s, length = %s, label = %s%s", lo, head,
                    f$lab, lyb))
        } else {
          ret <- c(ret,
            sprintf("  flowy(to = %s, length = %s, label = %s%s", up,
                    sub("^-", "", tail), f$lab, ly),
            sprintf("  flowy(from = %s, length = %s, label = %s%s", lo,
                    sub("^-", "", head), f$lab, lyb))
        }
      }
    }
  }
  if (dots > 0) {
    ## in line with the flows into and out of the gap
    xs <- c(if (length(common_between) > 0) "g1$x",
            if (length(between$from) > 0)
              paste0("g1$", unique(between$from), "$x"))
    ## or in the middle, for strata not linked by flows
    if (length(xs) == 0) {
      xs <- "g1$x"
    }
    ret <- c(ret, sprintf(
      "  text(%s, (%s$y0 + %s$y1) / 2, \"...\", srt = 90)",
      xs, g[[dots]], g[[dots + 1]]))
  }
  ## leave room for flows round the left of the boxes
  around <- length(setdiff(unique(between$from), clear_below)) > 0
  ext <- sprintf("list(x0 = g1$x0%s, x1 = g1$x1, y0 = %s$y0, y1 = g1$y1)",
                 if (around) " - xgap" else "", g[[n]])
  if (wrap) {
    c("  # the strata, to be drawn in a box",
      "  strata <- function() {",
      indent(ret, 1),
      sprintf("    %s", ext),
      "  }",
      "  g <- group(strata)",
      "",
      "  extent <- list(x0 = g$x0, x1 = g$x1, y0 = g$y0, y1 = g$y1)")
  } else {
    c(ret, "", sprintf("  extent <- %s", ext))
  }
}


## Flow labels are collected into a `rates` list at the top of the
## generated code, so that each can be renamed in one place; the code
## drawing a flow refers to its entry by id (e.g. `rates$S_I`). Ids are
## `from_to`, or `in_X` / `out_X` / `between_X` for flows into or out
## of the model or between strata; an id reused for a different label
## gets a suffix.
rate_registry <- function(labels) {
  ids <- character()
  keys <- character()
  values <- character()
  write <- function(x) {
    if (labels == "expression") sprintf("expression(%s)", x) else deparse(x)
  }
  label1 <- function(x, id) {
    value <- write(x)
    key <- paste(id, value, sep = "\r")
    i <- match(key, keys)
    if (is.na(i)) {
      new <- utils::tail(make.unique(c(ids, id), sep = "_"), 1)
      ids <<- c(ids, new)
      keys <<- c(keys, key)
      values <<- c(values, value)
      i <- length(ids)
    }
    sprintf("rates$%s", ids[[i]])
  }
  list(
    label = function(x, id) {
      unname(mapply(label1, x, id, USE.NAMES = FALSE))
    },
    write = write,
    code = function() {
      if (length(ids) == 0) {
        return(character())
      }
      c("  # flow labels, by from_to (in_X, out_X: into or out of the model)",
        "  rates <- list(",
        sprintf("    %s = %s%s", ids, values,
                c(rep(",", length(ids) - 1), "")),
        "  )",
        "")
    })
}


## Names the generated code uses for its own objects, alongside the
## nodes, which are named after the compartments
reserved_names <- c(
  "r", "xgap", "ygap", "lgap", "pad", "lab_h", "labels", "rates",
  "palette", "col", "extent", "g", "d", "h", "gap", "lab_x", "layer",
  "layer1", "stratum", "compartments", "strata", "between_all", "out_all",
  "at", "beside", "fit", "note")


check_compartment_names <- function(variables, call = NULL) {
  bad <- variables[variables %in% reserved_names |
                     grepl("^(g|loop|loop_under)[0-9]+$", variables) |
                     grepl("^(in|out|between|output|flow|fork)_", variables)]
  if (length(bad) > 0) {
    cli::cli_abort(
      c("{cli::qty(length(bad))}Compartment name{?s} {.val {bad}} {?is/are} used by the generated
         code for its own objects",
        i = "Rename {cli::qty(length(bad))}{?it/them} in the model to draw it with flodin"),
      call = call)
  }
}


## The label for a box around stratified compartments, e.g.
## "i = 1, ..., n_age", or NULL unless every compartment is an array
## with the same dimensions
strata_label <- function(dims) {
  if (any(vapply(dims, is.null, TRUE)) ||
      length(unique(lapply(dims, function(d) vapply(d, deparse_str, "")))) != 1) {
    return(NULL)
  }
  d <- dims[[1]]
  paste(sprintf("%s = 1, ..., %s", odin_index_names(length(d)),
                vapply(d, deparse_str, "")), collapse = "; ")
}


## The texts labelling the strata, as written into `labels$.strata`:
## the index range for one box, the first and last strata for a stack,
## and one per box when strata are drawn separately
strata_texts <- function(dims, strata_layout) {
  switch(strata_layout,
         box = strata_label(dims),
         stack = unlist(strata_ends(dims), use.names = FALSE),
         side = as.vector(side_strata_labels(dims)),
         NULL)
}


## The strata drawn as separate boxes: every one of a few of fixed
## number, otherwise the first two and last two, with a gap (after box
## `dots`) standing for the rest
side_strata_labels <- function(dims) {
  d <- dims[[1]]
  index <- odin_index_names(length(d))[[1]]
  if (length(d) == 1 && is.numeric(d[[1]]) && d[[1]] <= 4) {
    ret <- sprintf("%s = %d", index, seq_len(d[[1]]))
    dots <- 0
  } else {
    last <- vapply(d, deparse_str, "")[[1]]
    ret <- c(sprintf("%s = 1", index), sprintf("%s = 2", index),
             sprintf("%s = %s - 1", index, last),
             sprintf("%s = %s", index, last))
    dots <- 2
  }
  structure(ret, dots = dots)
}


## The compartment labels, set at the top of the generated code
labels_code <- function(variables, dims, strata_texts,
                        outputs = character()) {
  entries <- c(
    sprintf("%s = %s", variables,
            vapply(variables, function(v) node_label(v, dims[[v]]), "")),
    if (length(outputs) > 0) sprintf("%s = %s", names(outputs), outputs),
    if (length(strata_texts) > 0) {
      sprintf(".strata = %s", deparse_str(strata_texts))
    })
  c("  # compartment labels",
    "  labels <- list(",
    sprintf("    %s%s", entries, c(rep(",", length(entries) - 1), "")),
    "  )",
    "")
}


## The first and last strata, e.g. "i = 1" and "i = n_age"
strata_ends <- function(dims) {
  d <- vapply(dims[[1]], deparse_str, "")
  index <- odin_index_names(length(d))
  list(first = paste(sprintf("%s = 1", index), collapse = ", "),
       last = paste(sprintf("%s = %s", index, d), collapse = ", "))
}


node_label <- function(v, dims) {
  if (is.null(dims)) {
    return(deparse(v))
  }
  sprintf("expression(%s[%s])", v,
          paste(odin_index_names(length(dims)), collapse = ", "))
}


indent <- function(x, n = 1) {
  pad <- strrep("  ", n)
  ifelse(nzchar(x), paste0(pad, x), x)
}


## The statements that draw the nodes and flows, ending with the
## diagram's extent
## Returns `body`, the code for the compartments and flows ending with
## their extent, and `outside`, code for inflows to draw from outside a
## box around the model (only if `inflows_outside`)
flodia_body <- function(variables, flows, dims, infectious, label,
                        inflows_outside = FALSE, between = NULL,
                        side_by_side = FALSE, outputs = NULL,
                        vertical = FALSE) {
  o <- orientation(vertical)
  lay <- model_layout(variables, flows)
  rank <- lay$rank
  row <- lay$row
  e <- lay$edges

  ## Where each flow an output measures is drawn: a point on it, and
  ## which way to draw the output's line from there, by "from->to"
  hang <- list()
  flow_outputs <- if (is.null(outputs)) NULL else
    outputs[outputs$kind == "flow", ]
  wants <- function(from, to) {
    !is.null(flow_outputs) &&
      any(flow_outputs$from %in% from & flow_outputs$to %in% to)
  }
  named <- function(obj, from, to) {
    if (wants(from, to)) paste0(obj, " <- ") else ""
  }
  ## a horizontal flow from x = a to b at y, or a vertical one at (a, y)
  ## if b is NULL; a line up from a horizontal flow leaves a quarter of
  ## the way along, clear of the flow's label above its middle
  ## an output hangs from the middle of a flow, or a quarter of the way
  ## along (`offset`) when on the same side as the flow's label
  add_hang <- function(from, to, a, b, y, dir, where = "body",
                       offset = dir == "up", loop = FALSE) {
    x <- if (is.null(b)) a else if (offset)
      sprintf("%s + (%s - %s) / 4", a, b, a) else sprintf("(%s + %s) / 2", a, b)
    hang[[paste(from, to, sep = "->")]] <<- list(x = x, y = y, dir = dir,
                                                where = where, loop = loop)
  }

  out <- "# compartments"
  for (v in variables[order(rank)]) {
    if (vertical) {
      ## turned a quarter clockwise: down the page, splits to the sides
      x <- grid_pos(row[[v]], "xgap")
      y <- grid_pos(-rank[[v]], "ygap")
    } else {
      x <- grid_pos(rank[[v]], "xgap")
      y <- if (side_by_side) sub("^y0 \\+ 0$", "y0",
                                 paste("y0 +", grid_pos(row[[v]], "ygap"))) else
        grid_pos(row[[v]], "ygap")
    }
    out <- c(out, sprintf(
      "%s <- node(x = %s, y = %s, r = r, label = labels$%s, node_col = col$%s)",
      v, x, y, v, v))
  }

  out <- c(out, "", "# flows")
  done <- logical(nrow(e))

  ## A compartment's outflow split two ways (by a probability) into the
  ## same column, one either side of it, is drawn as a fork: a shared
  ## trunk labelled with the rate and branches labelled with the
  ## fraction going each way. (Two flows at their own rates are drawn
  ## separately.)
  for (f in unique(e$from[!e$back])) {
    k <- which(e$from == f & !e$back)
    to <- e$to[k]
    if (length(k) != 2 || rank[[to[[1]]]] != rank[[to[[2]]]] ||
        prod(row[to] - row[[f]]) >= 0 || !is_split(e, k)) {
      next
    }
    k <- k[order(row[to])]
    labs <- c(label(e$rate[[k[[1]]]], paste0(f, "_split")),
              label(e$frac[k], paste0(f, "_", e$to[k])))
    obj <- paste0("fork_", f)
    out <- c(out, sprintf(
      "%s%s(%s, to0 = %s, to1 = %s, label_from = %s, label_to0 = %s, label_to1 = %s%s)",
      named(obj, f, e$to[k]), o$fn("forkx"), f, e$to[[k[[1]]]], e$to[[k[[2]]]], labs[[1]],
      labs[[2]], labs[[3]],
      if (vertical) {
        ## the trunk and the ends of the branches run down the page
        paste0(sprintf(", label_from_gap = beside(%s)", labs[[1]]),
               sprintf(", label_to0_gap = beside(%s), label_to1_gap = beside(%s)",
                       labs[[2]], labs[[3]]))
      } else ""))
    ## the branches leave the trunk vertically and arrive horizontally
    add_hang(f, e$to[[k[[1]]]], sprintf("%s$turn0$x", obj),
             sprintf("%s$to0$x0", obj), sprintf("%s$turn0$y", obj), "down")
    add_hang(f, e$to[[k[[2]]]], sprintf("%s$turn1$x", obj),
             sprintf("%s$to1$x0", obj), sprintf("%s$turn1$y", obj), "up")
    add_hang(f, "split", sprintf("%s$from$x1", obj), sprintf("%s$split$x", obj),
             sprintf("%s$split$y", obj), "down")
    done[k] <- TRUE
  }

  ## Flows into or out of the top/bottom of a compartment: loops back
  ## up the chain, and inflows/outflows (e.g. births and deaths). These
  ## are placed once we know how many share each side.
  attach <- list()
  add_attach <- function(id, node, side, key) {
    attach[[length(attach) + 1]] <<- data.frame(
      id = id, node = node, side = side, key = key)
  }

  loops <- list()
  bends <- list()
  n_over <- 0
  n_under <- 0
  for (i in which(!done)) {
    f <- e$from[[i]]
    t <- e$to[[i]]
    lab <- label(e$rate[[i]], paste0(f, "_", t))
    ## a flow from the main row further than the next column (into a
    ## side row past boxes on the main row, or further along the main
    ## row) would run through boxes: it goes round outside instead, like
    ## a loop, but forwards
    skip <- !e$back[[i]] && row[[f]] == 0 && rank[[t]] - rank[[f]] != 1
    if (e$back[[i]] || skip) {
      ## loops back from below the main row go underneath
      under <- min(row[[f]], row[[t]]) < 0
      if (under) {
        n_under <- n_under + 1
        k <- n_under
        v <- sprintf("loop_under%d", k)
      } else {
        n_over <- n_over + 1
        k <- n_over
        v <- sprintf("loop%d", k)
      }
      side <- if (under) "bottom" else "top"
      ## loops run right to left; keep nested loops from crossing by
      ## putting outer ones further out at both ends. A flow going round
      ## forwards leaves from the right and arrives on the left, clear
      ## of anything else on those sides
      add_attach(paste0(v, "_from"), f, side, if (skip) 1 - k / 100 else k / 100)
      add_attach(paste0(v, "_to"), t, side, if (skip) k / 100 else 1 - k / 100)
      loops[[length(loops) + 1]] <- list(
        name = v, from = f, to = t, label = lab, under = under, k = k)
    } else if (row[[f]] == row[[t]] && rank[[t]] - rank[[f]] == 1) {
      obj <- paste0("flow_", f, "_", t)
      out <- c(out, sprintf("%s%s(%s, %s, label = %s%s)", named(obj, f, t),
                            o$fn("flowx"), f, t, lab,
                            if (vertical) sprintf(", label_gap = beside(%s)", lab)
                            else ""))
      add_hang(f, t, sprintf("%s$x0", obj), sprintf("%s$x1", obj),
               sprintf("%s$y", obj), if (row[[f]] > 0) "up" else "down")
    } else if (row[[f]] == 0) {
      ## off the main row into the next column: out of the side facing
      ## `t`'s row, then along into `t`. Drawn once we know where on
      ## that side it leaves: furthest along, clear of loops
      obj <- paste0("flow_", f, "_", t)
      add_attach(paste0(obj, "_from"), f, c("bottom", "top")[(row[[t]] > 0) + 1], 2)
      bends[[length(bends) + 1]] <- list(name = obj, from = f, to = t,
                                         label = lab, up = row[[t]] > 0)
    } else {
      ## up or down to `t`'s row, then along it into `t`
      obj <- paste0("flow_", f, "_", t)
      side <- sign(row[[f]] - row[[t]])
      out <- c(out, sprintf(
        "%s%s(%s, %s, label_to = %s, pos_to = %s, label_to_gap = %s)",
        named(obj, f, t), o$fn("bendy"), f, t, lab, 0.5 + 0.25 * side,
        if (vertical) sprintf("%sbeside(%s)", if (side > 0) "" else "-", lab)
        else if (side > 0) "lgap" else "-lgap"))
      add_hang(f, t, sprintf("%s$turn$x", obj), sprintf("%s$to$x0", obj),
               sprintf("%s$turn$y", obj), if (side > 0) "down" else "up")
    }
  }

  ## inflows (e.g. births) come in from above; outflows (e.g. deaths)
  ## leave away from the main row
  ins <- flows[is.na(flows$from), ]
  outs <- flows[is.na(flows$to), ]
  ## inflows into the model from outside its box come in from the left
  ## when nothing is in the way
  from_left <- function(v) inflows_outside && rank[[v]] == 0
  for (v in unique(ins$to)) {
    if (!from_left(v)) {
      add_attach(paste0("in_", v), v, "top", 0.5)
    }
  }
  for (v in unique(outs$from)) {
    add_attach(paste0("out_", v), v, if (row[[v]] > 0) "top" else "bottom",
               0.5)
  }
  ## flows between strata leave through the bottom into the next layer
  ## of a stack (through the right, as laid out horizontally the top,
  ## when vertical)
  for (v in unique(between$from)) {
    if (!side_by_side) {
      add_attach(paste0("between_", v), v, if (vertical) "top" else "bottom",
                 0.5)
    }
  }
  ## outputs of a compartment hang from its side away from the main row
  comp_outputs <- if (is.null(outputs)) NULL else
    outputs[outputs$kind == "compartment", ]
  comp_ids <- character()
  for (i in seq_len(NROW(comp_outputs))) {
    n <- comp_outputs$name[[i]]
    v <- comp_outputs$compartment[[i]]
    id <- if (sum(comp_outputs$name == n) > 1) paste0("output_", n, "_", v) else
      paste0("output_", n)
    comp_ids[[i]] <- id
    add_attach(id, v, if (row[[v]] > 0) "top" else "bottom", 0.75)
  }
  pos <- attachment_positions(do.call(rbind, attach))
  for (b in bends) {
    side <- b$up + 1
    gap <- if (vertical) sprintf("%sbeside(%s)", c("-", "")[side], b$label) else
      c("-lgap", "lgap")[side]
    out <- c(out, sprintf(
      "%s%s(%s, %s, pos_from = %s, label_to = %s, label_to_gap = %s)",
      named(b$name, b$from, b$to), o$fn("bendy"), b$from, b$to,
      o$pos(pos[[paste0(b$name, "_from")]]), b$label, gap))
    ## on the same side as its label, so off-centre
    add_hang(b$from, b$to, sprintf("%s$turn$x", b$name),
             sprintf("%s$to$x0", b$name), sprintf("%s$turn$y", b$name),
             c("down", "up")[side], offset = TRUE)
  }
  ## compartments with nothing drawn below them, so a flow to the next
  ## stratum down can drop straight out of them
  bottom <- unique(c(
    unlist(lapply(attach, function(a) a$node[a$side == "bottom"])),
    unlist(lapply(loops, function(l) if (l$under) c(l$from, l$to)))))
  clear_below <- Filter(function(v) {
    !(v %in% bottom) && !any(rank == rank[[v]] & row < row[[v]])
  }, variables)

  ## the diagram's extent beyond the compartments, by side
  ext <- list(x0 = character(), x1 = character(), y0 = character(),
              y1 = character())
  add_extent <- function(side, x) {
    ext[[side]] <<- c(ext[[side]], x)
  }
  ## as laid out horizontally, turned if vertical
  add_extent_h <- function(side, x) {
    add_extent(o$side(side), o$fields(x))
  }
  ## outputs of loops hang from their far side, a quarter of the way
  ## along, clear of their labels. The loops themselves are drawn after
  ## the other outputs, so as to go round those too
  for (l in loops) {
    add_hang(l$from, l$to, sprintf("%s$turn1$x", l$name),
             sprintf("%s$turn2$x", l$name), sprintf("%s$turn1$y", l$name),
             if (l$under) "down" else "up", offset = TRUE, loop = TRUE)
  }
  ## a vertical flow's output goes the other side from its label
  across <- function(pos) if (outer_gap(pos) == "lgap") "left" else "right"

  if (nrow(ins) + nrow(outs) > 0) {
    out <- c(out, "", "# inflows and outflows")
  }
  outside <- character()
  for (v in unique(ins$to)) {
    id <- paste0("in_", v)
    lab <- label(paste(ins$rate[ins$to == v], collapse = " + "), id)
    if (inflows_outside) {
      if (from_left(v) && vertical) {
        ## from ygap above the box, through its top edge
        outside <- c(outside, sprintf(
          "%s <- flowy(to = g$%s, length = -(g$y1 - g$%s$y1 + ygap), label = %s, label_gap = beside(%s), label_y = g$y1 + ygap / 2)",
          id, v, v, lab, lab))
        add_hang(NA, v, sprintf("%s$x0", id), sprintf("%s$x1", id),
                 sprintf("%s$y", id), "down", "outside")
      } else if (vertical) {
        ## from xgap right of the box, through its right edge
        outside <- c(outside, sprintf(
          "%s <- flowx(to = g$%s, length = -(g$x1 - g$%s$x1 + xgap), label = %s, pos = %s, label_gap = %s, label_x = g$x1 + xgap / 2)",
          id, v, v, lab, o$pos(pos[[id]]), o$gap(pos[[id]])))
        add_hang(NA, v, sprintf("%s$x", id), NULL, sprintf("%s$y", id),
                 across(pos[[id]]), "outside")
      } else if (from_left(v)) {
        ## from xgap left of the box, through its left edge
        outside <- c(outside, sprintf(
          "%s <- flowx(to = g$%s, length = g$%s$x0 - g$x0 + xgap, label = %s, label_x = g$x0 - xgap / 2)",
          id, v, v, lab))
        add_hang(NA, v, sprintf("%s$x0", id), sprintf("%s$x1", id),
                 sprintf("%s$y", id), "down", "outside")
      } else {
        ## from ygap above the box, through its top edge
        outside <- c(outside, sprintf(
          "%s <- flowy(to = g$%s, length = -(g$y1 - g$%s$y1 + ygap), label = %s, pos = %s, label_gap = %s, label_y = g$y1 + ygap / 2)",
          id, v, v, lab, pos[[id]], outer_gap(pos[[id]])))
        add_hang(NA, v, sprintf("%s$x", id), NULL, sprintf("%s$y", id),
                 across(pos[[id]]), "outside")
      }
    } else {
      out <- c(out, sprintf(
        "%s <- %s(to = %s, length = -%s, label = %s, pos = %s, label_gap = %s)",
        id, o$fn("flowy"), v, o$across, lab, o$pos(pos[[id]]),
        o$gap(pos[[id]])))
      add_extent_h("y1", sprintf("%s$y1", id))
      add_hang(NA, v, sprintf("%s$x", id), NULL, sprintf("%s$y", id),
               across(pos[[id]]))
    }
  }
  for (v in unique(outs$from)) {
    id <- paste0("out_", v)
    up <- row[[v]] > 0
    out <- c(out, sprintf(
      "%s <- %s(from = %s, length = %s%s, label = %s, pos = %s, label_gap = %s)",
      id, o$fn("flowy"), v, if (up) "" else "-", o$across,
      label(paste(outs$rate[outs$from == v], collapse = " + "), id),
      o$pos(pos[[id]]), o$gap(pos[[id]])))
    add_extent_h(if (up) "y1" else "y0",
                 sprintf("%s$%s", id, if (up) "y1" else "y0"))
    add_hang(v, NA, sprintf("%s$x", id), NULL, sprintf("%s$y", id),
             across(pos[[id]]))
  }

  ## outputs, as dashed lines from the flow or compartment they measure
  outside_outputs <- character()
  undrawn <- character()
  output_lines <- character()
  loop_output_lines <- character()
  loop_output_ext <- list()
  add_output <- function(o, where = "body", loop = FALSE) {
    if (where == "outside") {
      outside_outputs <<- c(outside_outputs, o$code, extent_update(o))
      return()
    }
    if (loop) {
      ## added to the extent once the loops are drawn round the rest
      loop_output_lines <<- c(loop_output_lines, o$code)
      loop_output_ext[[length(loop_output_ext) + 1]] <<- o
      return()
    }
    output_lines <<- c(output_lines, o$code)
    add_extent(o$side, o$extent)
  }
  ## a point given as laid out horizontally, turned if vertical
  hang_code <- function(id, h, n) {
    x <- if (vertical) o$fields(h$y) else h$x
    y <- if (vertical) o$fields(h$x) else h$y
    output_code(id, x, y, o$dir(h$dir), sprintf("labels$%s", n))
  }
  for (n in unique(flow_outputs$name)) {
    rows <- flow_outputs[flow_outputs$name == n, ]
    keys <- paste(rows$from, rows$to, sep = "->")
    ## both branches of a fork: the trunk
    if (nrow(rows) == 2 && length(unique(rows$from)) == 1 &&
        !is.null(hang[[paste(rows$from[[1]], "split", sep = "->")]]) &&
        all(keys %in% names(hang))) {
      keys <- paste(rows$from[[1]], "split", sep = "->")
    }
    keys <- unique(keys)
    if (!all(keys %in% names(hang))) {
      undrawn <- c(undrawn, n)
      next
    }
    for (k in keys) {
      h <- hang[[k]]
      id <- if (length(keys) > 1)
        paste0("output_", n, "_", gsub("->", "_", sub("^NA->|->NA$", "", k)))
        else paste0("output_", n)
      add_output(hang_code(id, h, n), h$where, h$loop)
    }
  }
  for (i in seq_len(NROW(comp_outputs))) {
    id <- comp_ids[[i]]
    v <- comp_outputs$compartment[[i]]
    up <- row[[v]] > 0
    oc <- output_code(id, "", "", o$dir(if (up) "up" else "down"),
                      sprintf("labels$%s", comp_outputs$name[[i]]))
    ## from the compartment itself, rather than a point on a flow
    oc$code[[1]] <- sprintf(
      "%s <- %s(from = %s, length = %s%s / 2, pos = %s, arr_lty = 2, arr_width = 0)",
      id, o$fn("flowy"), v, if (up) "" else "-", o$across, o$pos(pos[[id]]))
    ## sharing the side with other flows, its label reads away from them
    if (!vertical && pos[[id]] != 0.5) {
      oc$code[[2]] <- sub("adj = c(0.5,", sprintf("adj = c(%d,", as.integer(pos[[id]] < 0.5)),
                          oc$code[[2]], fixed = TRUE)
    }
    add_output(oc)
  }
  if (length(output_lines) > 0) {
    out <- c(out, "", "# outputs, as dashed lines", output_lines)
  }

  ## loops back along the chain, and flows forward past boxes, round the
  ## outside: beyond the compartments and everything drawn so far
  ## (inflows, outflows and outputs)
  drawn_ext <- ext
  beyond <- function(fn, side) {
    sprintf("%s(%s)", fn, paste(c(paste0(variables, "$", side),
                                  drawn_ext[[side]]), collapse = ", "))
  }
  if (length(loops) > 0) {
    out <- c(out, "", "# round the outside")
  }
  for (l in loops) {
    ## a label beside a vertical loop needs room for its width
    room <- if (vertical) sprintf("beside(%s)", l$label) else "lgap"
    if (l$under) {
      mid <- sprintf("%s - %d * %s / 2", beyond("min", o$side("y0")), l$k,
                     o$across)
      gap <- if (vertical) sprintf(", label_gap = -beside(%s)", l$label) else
        ", label_gap = -lgap"
      ## with room for the label beyond the loop
      add_extent_h("y0", sprintf("%s$y0 - 2 * %s", l$name, room))
    } else {
      mid <- sprintf("%s + %d * %s / 2", beyond("max", o$side("y1")), l$k,
                     o$across)
      gap <- ""
      add_extent_h("y1", sprintf("%s$y1 + 2 * %s", l$name, room))
      if (vertical) gap <- sprintf(", label_gap = beside(%s)", l$label)
    }
    out <- c(out, sprintf(
      "%s <- %s(%s, %s = %s, %s, label = %s, pos_from = %s, pos_to = %s%s)",
      l$name, o$fn("turny"), l$from, if (vertical) "mid_x" else "mid_y", mid,
      l$to, l$label, o$pos(pos[[paste0(l$name, "_from")]]),
      o$pos(pos[[paste0(l$name, "_to")]]), gap))
  }
  if (length(loop_output_lines) > 0) {
    out <- c(out, "", "# outputs of those", loop_output_lines)
  }
  for (lo in loop_output_ext) {
    add_extent(lo$side, lo$extent)
  }

  ## arrows from each compartment, down through the bottom of the box
  ## into the middle of the next stratum's strip
  between_code <- character()
  for (v in if (side_by_side) character() else unique(between$from)) {
    id <- paste0("between_", v)
    lab <- label(paste(between$rate[between$from == v], collapse = " + "), id)
    if (vertical) {
      ## out of the right of the box, into the next layer's strip
      between_code <- c(between_code, sprintf(
        "%s <- flowx(from = g$%s, length = g$x1 - g$%s$x1 + d / 2, label = %s, pos = %s, label_gap = %s, label_x = (g$%s$x1 + g$x1) / 2)",
        id, v, v, lab, o$pos(pos[[id]]), o$gap(pos[[id]]), v),
        sprintf(
          "flowx(from = list(x0 = g$x1 + d, x1 = g$x1 + d, y0 = g$%s$y0 - d, y1 = g$%s$y1 - d), length = 0.8 * d, label = %s, pos = %s, label_gap = %s)",
          v, v, lab, o$pos(pos[[id]]), o$gap(pos[[id]])))
      next
    }
    between_code <- c(between_code, sprintf(
      "%s <- flowy(from = g$%s, length = -(g$%s$y0 - g$y0 + d / 2), label = %s, pos = %s, label_gap = %s, label_y = (g$%s$y0 + g$y0) / 2)",
      id, v, v, lab, pos[[id]], outer_gap(pos[[id]]), v),
      ## and the same from the middle layer into the back one
      sprintf(
        "flowy(from = list(x0 = g$%s$x0 + d, x1 = g$%s$x1 + d, y0 = g$y0 - d, y1 = g$y0 - d), length = -0.8 * d, label = %s, pos = %s, label_gap = %s)",
        v, v, lab, pos[[id]], outer_gap(pos[[id]])))
  }

  ## pass out the compartments that flows drawn outside the box need
  targets <- c(if (length(outside) > 0) unique(ins$to), unique(between$from))
  targets <- variables[variables %in% targets]
  last <- if (length(targets) > 0) "," else ")"
  body <- c(out,
    "",
    "extent <- list(",
    sprintf("  x0 = min(%s),", paste(c(sprintf("%s$x0", variables), ext$x0),
                                     collapse = ", ")),
    sprintf("  x1 = max(%s),", paste(c(sprintf("%s$x1", variables), ext$x1),
                                     collapse = ", ")),
    sprintf("  y0 = min(%s),", paste(c(sprintf("%s$y0", variables), ext$y0),
                                     collapse = ", ")),
    sprintf("  y1 = max(%s)%s", paste(c(sprintf("%s$y1", variables), ext$y1),
                                      collapse = ", "), last))
  if (length(targets) > 0) {
    body <- c(body, sprintf("  %s = %s%s", targets, targets,
                            c(rep(",", length(targets) - 1), ")")))
  }
  list(body = body, outside = outside, between = between_code,
       clear_below = clear_below, outside_outputs = outside_outputs,
       undrawn = undrawn)
}


## Where along a compartment's top or bottom each attached flow joins:
## centred if alone, otherwise spread across the side in order of `key`
## (0 = leftmost). Returns a named list of positions by id.
attachment_positions <- function(attach) {
  if (is.null(attach)) {
    return(list())
  }
  ret <- list()
  for (g in split(attach, paste(attach$node, attach$side))) {
    g <- g[order(g$key), ]
    p <- if (nrow(g) == 1) 0.5 else seq(0.3, 0.7, length.out = nrow(g))
    ret[g$id] <- as.list(p)
  }
  ret
}


## A vertical flow joining off-centre is labelled on its outer side
outer_gap <- function(pos) {
  if (pos < 0.5) "-lgap" else "lgap"
}


## How the diagram is laid out: horizontally, the main chain running
## left to right, or vertically, running top to bottom. The vertical
## layout is the horizontal one turned a quarter clockwise, so: each
## flodia function becomes its counterpart along the other axis; a
## compartment's top becomes its right and its bottom its left (so
## loops go round the right, and outflows leave to the left), with
## positions along those sides reversed; labels of flows turned from
## vertical to horizontal change side; a point or extent given by the
## fields of drawn objects maps x0 -> y1, x1 -> y0, y0 -> x0, y1 -> x1.
orientation <- function(vertical = FALSE) {
  fns <- c(flowx = "flowy", flowy = "flowx", bendx = "bendy",
           bendy = "bendx", forkx = "forky", turny = "turnx")
  dirs <- c(down = "left", up = "right", left = "up", right = "down")
  sides <- c(y0 = "x0", y1 = "x1", x0 = "y1", x1 = "y0")
  list(
    vertical = vertical,
    fn = function(f) if (vertical) fns[[f]] else f,
    dir = function(d) if (vertical) dirs[[d]] else d,
    ## a position along a compartment's top or bottom
    pos = function(p) if (vertical) 1 - p else p,
    ## the label side of a flow joining a top or bottom at `p`
    gap = function(p) {
      if (!vertical) outer_gap(p) else if (p < 0.5) "lgap" else "-lgap"
    },
    ## the gap across the main chain
    across = if (vertical) "xgap" else "ygap",
    side = function(x) if (vertical) sides[[x]] else x,
    fields = function(x) if (vertical) swap_fields(x) else x)
}


## x0 -> y1, x1 -> y0, x -> y, y0 -> x0, y1 -> x1, y -> x in the field
## accessors of an expression
swap_fields <- function(x) {
  from <- c("x0", "x1", "x", "y0", "y1", "y")
  to <- c("Y1", "Y0", "Y", "X0", "X1", "X")
  for (i in seq_along(from)) {
    x <- gsub(sprintf("\\$%s\\b", from[[i]]), paste0("$", to[[i]]), x,
              perl = TRUE)
  }
  gsub("\\$([XY][01]?)\\b", "$\\L\\1", x, perl = TRUE)
}


grid_pos <- function(i, gap) {
  if (i == 0) {
    "0"
  } else {
    sprintf("%s * (2 * r + %s)", format(i), gap)
  }
}


min_of <- function(variables, side) {
  sprintf("min(%s)", paste0(variables, "$", side, collapse = ", "))
}


max_of <- function(variables, side) {
  sprintf("max(%s)", paste0(variables, "$", side, collapse = ", "))
}
