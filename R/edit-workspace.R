#' Edit the data interactively
#'
#' Opens data from [cyto_data()] in a Shiny gadget, to draw gates and set the
#' compensation and the channels. **Copy code** prints the code that builds
#' the edited data, to paste into the script over the old assignment: the
#' script is the record of the analysis, and the data itself is never
#' changed. Two tabs at the top each use the whole window:
#'
#' **Gating** draws, adjusts and deletes gates, defines populations and sets
#' the channels' axes. Gates are drawn on a pooled view of all samples (each
#' counting equally, see [plot_events()]) or on a single sample; the "Sample
#' matrix" shows every sample as a small panel with its percentage, so a gate
#' that fits the pool but not a sample is easy to spot.
#'
#' * Choose the parent population and the channels, then draw: click to place
#'   the corners of a polygon, drag to draw a rectangle, click to set the
#'   centre of a quadrant gate, or, on a histogram (no y channel), drag to set
#'   an interval. Drag a corner, centre or end to adjust it.
#' * **Save gate** (or Enter) adds the gate together with a population of the
#'   same name for the path to it, so it becomes part of the gating tree.
#'   Quadrant gates add four. Backspace undoes, Escape clears.
#' * Click a gate's label to show its population, edit it (drag its handles,
#'   then save; for all samples, or for the sample shown only, see
#'   [adjust_gate()]) or delete it.
#'
#' **Compensation** shows every compensated channel against every other (see
#' [plot_compensation()]) and the spillover matrix. Click a panel or a value
#' to change how much a dye spills into another detector (see
#' [adjust_spillover()]), or replace the whole matrix with a file's own or
#' none. With `controls`, the matrix can be computed from single-stain
#' controls (see [compute_spillover()]): each control is shown in its own
#' detector with its positive and negative events, and its detector can be
#' corrected before computing. Changes show at once in the grid and in the gating tab, since gates
#' apply to compensated events.
#'
#' The browser only points and reports values: R checks them, stores them
#' and draws everything, so every line, value and percentage shown comes from
#' R.
#'
#' **Copy code** prints the code that builds the data as it is now, copies it
#' to the clipboard (with the clipr package installed) and returns it. It
#' assigns to the variable `cyto_gadget()` was opened on, and starts from
#' [cyto_data()] with the samples as it was given them, followed by every
#' entry: channel settings, spillover values that differ from the matrix the
#' data started from, gates, per-sample shapes and populations. Channel
#' widths are estimated when the gadget opens on channels without a setting,
#' and written out, so the code depends on nothing but the samples. Paste it
#' over the old assignment, its first line included, and run the script from
#' there. **Cancel** prints "No changes".
#'
#' @section A script with data: A script has three parts: the inputs, the
#'   data (pasted), and the analysis:
#'
#'   ```r
#'   fcs <- read_fcs("fcs_files", keywords = "TUBE NAME")
#'
#'   # Data from cyto_gadget(workspace)
#'   workspace <-
#'     cyto_data(fcs) |>
#'     adjust_channel(CD4, w = 0.762) |>
#'     add_gate("Cells", gate_polygon(FSC_A, SSC_A, data.frame(
#'       x = c(58200, 47380, 52790, 126700),
#'       y = c(48000, 22750, 8926, 7724)
#'     ))) |>
#'     add_population("Cells", "Cells")
#'
#'   # cyto_gadget(workspace)
#'
#'   get_frequencies(workspace)
#'   ```
#'
#'   The first time, the data is `workspace <- cyto_data(fcs)`, and the first
#'   "Copy code" replaces that line like every later one. Give the samples to
#'   [cyto_data()] as a variable: the code repeats it as written, and other
#'   code (`read_fcs("x") |> cyto_data()`) comes back as `samples`, to be
#'   defined above. Verb calls typed into the assignment by hand are entries
#'   too, so the next "Copy code" prints them back; comments inside it are
#'   lost. For an alternative analysis, make a second data object
#'   (`cyto_gadget(workspace_2)` prints `workspace_2 <- ...`).
#'
#' @param x Data from [cyto_data()].
#' @param controls Optionally, single-stain controls from [read_fcs()], to
#'   compute the spillover matrix from in the compensation tab (see
#'   [compute_spillover()]). They are only used here; the samples' results
#'   never include them.
#' @param tab The tab to open: `"gating"` or `"compensation"`.
#' @param max_events Events per sample shown while drawing. Percentages in the
#'   gadget are computed on these; [get_frequencies()] always uses all events.
#' @param viewer Where to show the gadget, see [shiny::runGadget()].
#'
#' @returns The code, invisibly, as a `data_code` object (printed as code);
#'   empty after Cancel.
#' @examples
#' \dontrun{
#' fcs <- read_fcs("fcs_files")
#' workspace <- cyto_data(fcs)
#' cyto_gadget(workspace)   # prints `workspace <- cyto_data(fcs) |> ...`
#' }
#' @export
cyto_gadget <- function(x, controls = NULL, tab = c("gating", "compensation"), max_events = 20000,
                        viewer = shiny::dialogViewer("tidycyto: edit data", width = 1300, height = 850)) {
  expr <- substitute(x)
  if (!is_cyto_data(x)) {
    if (is.data.frame(x) && is_events(x$events)) {
      cli::cli_abort(c(
        "{.fn cyto_gadget} opens data from {.fn cyto_data}, not plain samples.",
        "i" = "Start with {.code workspace <- cyto_data(samples)}, then {.code cyto_gadget(workspace)}."
      ))
    }
    cli::cli_abort("{.fn cyto_gadget} needs data from {.fn cyto_data}, not {.obj_type_friendly {x}}.")
  }
  rlang::check_installed(c("shiny", "miniUI", "tidylayouts"), reason = "to edit the data interactively.")
  name <- if (is.symbol(expr)) as.character(expr) else NULL
  data <- check_samples(x)
  tab <- rlang::arg_match(tab)
  if (!is.null(controls)) {
    controls <- check_samples(controls)
  }
  workspace <- estimate_missing_channels(data_entries(data), data)
  app <- gadget_app(data, workspace, max_events, tab = tab, controls = controls)
  result <- shiny::runGadget(app$ui, app$server, viewer = viewer, stopOnCancel = FALSE)
  # The gadget prints the code itself: a visible result's autoprint is lost
  # when a gadget closes in some RStudio contexts (R Markdown chunks).
  finish_data_code(result, name = name)
}

# The code of the entries the gadget returned (NULL: cancelled), printed,
# copied to the clipboard when clipr can, and returned invisibly. `name`: the
# variable cyto_gadget() was opened on, NULL for an expression.
finish_data_code <- function(workspace, name) {
  if (is.null(workspace)) {
    code <- new_data_code()
    print(code)
    return(invisible(code))
  }
  assigned <- name %||% "workspace"
  code <- data_code(workspace, name = assigned, source = assigned)
  print(code)
  if (rlang::is_installed("clipr") && isTRUE(clipr::clipr_available())) {
    clipr::write_clip(unclass(code))
    cli::cli_alert_success("Copied {.code {assigned}} to the clipboard.")
  }
  if (is.null(name)) {
    cli::cli_inform(c("i" = "Opened on an expression, so the code assigns to {.code workspace}."))
  }
  input <- workspace$input
  if (!is.null(input) && !is.symbol(input)) {
    cli::cli_inform(c(
      "i" = "The samples were given to {.fn cyto_data} as code; define them above as a variable:",
      " " = "{.code samples <- {paste(deparse(input), collapse = ' ')}}"
    ))
  }
  invisible(code)
}

# Helpers (no Shiny) ---------------------------------------------------------------------

# Parent populations to choose from: all events, and every step of every cell
# type's path. Values are path strings ("" for all events).
# `keep`: further paths to offer, such as the population shown, which can lose
# its last population when a gate below it is deleted. Kept only while its
# gates exist.
parent_choices <- function(workspace, keep = character()) {
  pops <- workspace$populations
  paths <- character()
  for (p in unique(pops$population)) {
    s <- pops[pops$population == p, , drop = FALSE]
    s <- s[order(s$step), , drop = FALSE]
    for (i in seq_len(nrow(s))) {
      paths <- c(paths, path_label(s$gate[seq_len(i)], s$negate[seq_len(i)]))
    }
  }
  for (k in setdiff(keep, c("", paths))) {
    if (all(parse_parent(k)$gate %in% workspace$gates$gate)) paths <- c(paths, k)
  }
  paths <- unique(paths)
  stats::setNames(c("", paths), c("All events", paths))
}

parse_parent <- function(parent) {
  if (is.null(parent) || identical(parent, "")) {
    return(data.frame(gate = character(), negate = logical()))
  }
  parse_path(parent)
}

# A click on a transformed axis, in display units, back to data units. Clicked
# values are rounded to 4 significant digits: plenty for a gate, and short in
# the printed code.
display_to_data <- function(value, transform) {
  signif(transform$inverse(value), 4)
}

# A gate from the drawing state: `points` (data units) for polygons and
# quadrants, `brush` (data units: xmin, xmax, ymin, ymax) for rectangles and
# intervals. Returns NULL while the drawing is incomplete.
draft_gate <- function(type, x, y, points = NULL, brush = NULL, x_transform = NULL, y_transform = NULL,
                       names = NULL) {
  switch(type,
    polygon = if (!is.null(points) && nrow(points) >= 3) {
      rlang::inject(gate_polygon(!!x, !!y, points, x_transform = x_transform, y_transform = y_transform))
    },
    quadrant = if (!is.null(points) && nrow(points) >= 1) {
      p <- points[nrow(points), ]
      rlang::inject(gate_quadrant(!!x, !!y, center = c(p$x, p$y), names = names,
                                  x_transform = x_transform, y_transform = y_transform))
    },
    rectangle = if (!is.null(brush)) {
      rlang::inject(gate_rectangle(!!x, !!y, xmin = brush$xmin, xmax = brush$xmax, ymin = brush$ymin,
                                   ymax = brush$ymax, x_transform = x_transform, y_transform = y_transform))
    },
    interval = if (!is.null(brush)) {
      rlang::inject(gate_interval(!!x, min = brush$xmin, max = brush$xmax, x_transform = x_transform))
    }
  )
}

# Gates that can be edited on this plot: those following `parent` on the
# channels shown, one entry per quadrant set.
editable_gates <- function(workspace, parent, x, y) {
  drawn <- gates_for_plot(workspace, parse_parent(parent), x, if (identical(y, "")) NULL else y)
  drawn <- drawn[!drawn$swapped, , drop = FALSE]
  unique(drawn$gate_set)
}

# Save a drawn gate into the workspace. New gates also get a population per gate
# (named like the gate) for the path parent > gate, so they become part of the
# tree. `edit`: name of an existing gate (or quadrant set) to redraw instead.
commit_gate <- function(workspace, gate, parent, name = NULL, edit = NULL, sample = NULL) {
  steps <- parse_parent(parent)
  if (!is.null(edit)) {
    return(adjust_gate(workspace, edit, gate, sample = sample))
  }
  if (gate$type == "quadrant") {
    names <- gate$names
    workspace <- add_gate(workspace, gate = gate)
  } else {
    names <- name
    workspace <- add_gate(workspace, name, gate)
  }
  for (n in names) {
    if (!n %in% workspace$populations$population) {
      workspace <- add_population(workspace, n, c(path_steps(steps), n))
    }
  }
  workspace
}

# Path steps as strings with "!" for NOT, for add_population().
path_steps <- function(steps) {
  paste0(ifelse(steps$negate, "!", ""), steps$gate)
}

# Remove a gate (or quadrant set) and every population that uses it.
delete_gate <- function(workspace, gate) {
  members <- workspace$gates$gate[workspace$gates$gate_set == workspace$gates$gate_set[workspace$gates$gate == gate]]
  pops <- unique(workspace$populations$population[workspace$populations$gate %in% members])
  if (length(pops) > 0) {
    workspace <- remove_population(workspace, pops)
  }
  remove_gate(workspace, members)
}

# Save and delete dialogs -----------------------------------------------------------

# Gates on this plot that a drawn gate of `type` can replace: same type and
# channels, following the parent. Quadrant sets are named by their first gate.
replaceable_gates <- function(workspace, parent, x, y, type) {
  gates <- editable_gates(workspace, parent, x, y)
  types <- workspace$gates$type[match(gates, workspace$gates$gate)]
  gates[types == type]
}

# What the save dialog preselects. Drawing on a single sample with exactly one
# gate to replace is almost always a per-sample correction; otherwise a new
# gate.
save_defaults <- function(matching, view_sample) {
  if (!is.null(view_sample) && length(matching) == 1) {
    return(list(mode = "replace", replace = matching, scope = "sample"))
  }
  list(mode = "new", replace = if (length(matching) > 0) matching[1] else NULL, scope = "all")
}

# The population one step below `parent` through `gate`, and one step above.
child_population <- function(parent, gate) {
  steps <- parse_parent(parent)
  path_label(c(steps$gate, gate), c(steps$negate, FALSE))
}

parent_population <- function(parent) {
  steps <- parse_parent(parent)
  if (nrow(steps) <= 1) {
    return("")
  }
  steps <- steps[-nrow(steps), , drop = FALSE]
  path_label(steps$gate, steps$negate)
}

# Labels of the gates drawn on a plot, for the click areas over them: the
# gate, the label's lines, its position in display units ("Inf" / "-Inf" for
# a panel edge), and how the label is anchored there. The labels themselves
# are drawn by R, in the plot.
gate_label_info <- function(workspace, drawn, plot, transforms, histogram) {
  if (nrow(drawn) == 0) {
    return(list())
  }
  d <- plot$data
  x_limits <- plot$tidyplot$limits_x
  y_limits <- if (histogram) c(0, histogram_gate_top) else plot$tidyplot$limits_y
  y_tr <- if (histogram) linear_transform() else transforms$y
  pos <- gate_label_positions(workspace, drawn, transforms$x, y_tr, x_limits, y_limits)
  lapply(seq_len(nrow(pos)), function(k) {
    gate <- pos$gate[k]
    m <- d[[member_column(gate)]]
    pct <- if (is.null(m) || sum(d$.weight) == 0) 0 else 100 * sum(d$.weight[m]) / sum(d$.weight)
    x <- pos$x[k]
    y <- pos$y[k]
    list(
      gate = gate,
      name = gate,
      # As in the plot: one line on interval brackets, otherwise two.
      lines = as.list(if (pos$type[k] == "interval") paste(gate, format_percent(pct)) else c(gate, format_percent(pct))),
      x = encode_inf(to_display(x, transforms$x))[[1]],
      y = encode_inf(to_display(y, y_tr))[[1]],
      # Anchor: centred on the gate, or inside the panel corner for quadrants.
      tx = if (identical(x, Inf)) "calc(-100% - 4px)" else if (identical(x, -Inf)) "4px" else "-50%",
      ty = if (identical(y, Inf)) "4px" else if (identical(y, -Inf)) "calc(-100% - 4px)" else if (histogram) "-100%" else "-50%",
      align = if (identical(x, Inf)) "right" else if (identical(x, -Inf)) "left" else "center"
    )
  })
}

# Values to display units of an axis; infinite values (panel edges) stay.
to_display <- function(value, transform) {
  out <- value
  finite <- is.finite(value)
  out[finite] <- transform$transform(value[finite])
  out
}

# Numbers for the browser, which has no infinite numbers in JSON: "Inf" and
# "-Inf" mark the panel edges. Always a list, so it arrives as an array.
encode_inf <- function(value) {
  lapply(value, function(v) if (is.na(v)) NULL else if (is.finite(v)) v else if (v > 0) "Inf" else "-Inf")
}

# Numbers from the browser: a list or vector of numbers, "Inf" or "-Inf".
# Anything else becomes NA.
decode_coords <- function(value) {
  if (is.null(value) || length(value) == 0) {
    return(numeric())
  }
  vapply(value, function(v) {
    if (is.null(v) || length(v) != 1) return(NA_real_)
    if (is.numeric(v)) return(as.numeric(v))
    if (identical(v, "Inf")) return(Inf)
    if (identical(v, "-Inf")) return(-Inf)
    NA_real_
  }, numeric(1), USE.NAMES = FALSE)
}

# Display ranges of the plot shown, in display units.
plot_ranges <- function(plot, transforms, histogram) {
  list(
    x = transforms$x$transform(plot$tidyplot$limits_x),
    y = if (histogram) c(0, histogram_gate_top) else transforms$y$transform(plot$tidyplot$limits_y)
  )
}

# A polygon's edges are straight in the axes the gate was drawn on. When the
# axis shown differs (say, w was changed since), the browser bends the edges
# the same way, with this lookup table from display units of the plot to
# those of the gate. NULL when the two are the same.
axis_map <- function(gate_transform, plot_transform, range, n = 257) {
  if (is.null(gate_transform) || isTRUE(all.equal(transform_to_row(gate_transform, ""), transform_to_row(plot_transform, "")))) {
    return(NULL)
  }
  span <- diff(range)
  grid <- seq(range[1] - 0.25 * span, range[2] + 0.25 * span, length.out = n)
  list(from = grid, to = gate_transform$transform(plot_transform$inverse(grid)))
}

# What the browser needs to edit a gate: its shape in display units of the
# plot shown (the sample's own shape when one sample is shown), and the stored
# vertices, to keep points that were not moved exactly as they are.
#
# `swapped`: the gate was drawn with x and y the other way round from the
# plot. Everything the browser gets is in the plot's order (the gate's y on
# the plot's x), and proposal_gate() swaps it back.
edit_start <- function(workspace, gate, sample, transforms, ranges, swapped = FALSE) {
  def <- gate_definition(workspace, gate, sample %||% NA_character_)
  row <- def$row
  v <- def$vertices
  interval <- row$type == "interval"
  swapped <- isTRUE(swapped) && !interval
  # The gate's vertices and transforms in the plot's order.
  shown <- if (swapped) data.frame(x = v$y, y = v$x) else v
  tr_x <- transform_from_row(row, if (swapped) "y_" else "x_")
  tr_y <- if (interval) NULL else transform_from_row(row, if (swapped) "x_" else "y_")
  maps <- if (row$type == "polygon") {
    list(x = axis_map(tr_x, transforms$x, ranges$x), y = axis_map(tr_y, transforms$y, ranges$y))
  }
  list(
    gate = row$gate_set,
    type = row$type,
    x = to_display(shown$x, transforms$x),
    y = if (interval) NULL else to_display(shown$y, transforms$y),
    stored = shown,
    swapped = swapped,
    maps = maps
  )
}

# Checks a gate proposed by the browser and turns it into a gate in data
# units. The browser only suggests points (in display units of the plot);
# what is stored is decided here. Returns list(gate, edit), or list(error,
# level) when the proposal is not accepted.
#
# For an edit (`editing` from edit_start()), points that were not moved keep
# their stored values exactly, edges of the plot (infinite values) can't be
# moved, and the shape keeps its number of points.
proposal_gate <- function(proposal, x, y, transforms, ranges, editing = NULL) {
  fail <- function(text, level = "warning") list(error = text, level = level)
  histogram <- is.null(y)
  type <- proposal$type
  allowed <- if (histogram) "interval" else c("polygon", "rectangle", "quadrant")
  if (!is.character(type) || length(type) != 1 || !type %in% allowed) {
    return(fail("This gate type doesn't fit the plot."))
  }
  edit <- proposal$edit
  if (is.null(edit)) {
    editing <- NULL
  } else if (is.null(editing) || !identical(edit, editing$gate) || !identical(type, editing$type)) {
    return(fail("The gate being edited has changed; click its label and choose Edit again."))
  }
  px <- decode_coords(proposal$x)
  py <- if (histogram) rep(NA_real_, length(px)) else decode_coords(proposal$y)
  n <- length(px)
  if (n == 0) {
    return(fail("Draw the gate first."))
  }
  need <- switch(type, polygon = 3, rectangle = 2, quadrant = 1, interval = 2)
  if (n < need || (type != "polygon" && n != need)) {
    return(fail(if (type == "polygon") "A polygon needs at least 3 corners." else "Draw the gate first."))
  }
  if (!histogram && length(py) != n || anyNA(px) || (!histogram && anyNA(py)) ||
      (!is.null(editing) && n != length(editing$x))) {
    return(fail("The drawn points are not valid."))
  }
  # Infinite values (panel edges) only where the edited gate has them.
  edges_ok <- function(v, stored) {
    ok <- !is.infinite(v)
    if (!is.null(stored)) ok <- ok | (is.infinite(v) & v == stored)
    all(ok)
  }
  on_plot <- function(v, r) {
    span <- diff(r)
    all(!is.finite(v) | (v >= r[1] - 0.1 * span & v <= r[2] + 0.1 * span))
  }
  if (!edges_ok(px, editing$x) || !on_plot(px, ranges$x) ||
      (!histogram && (!edges_ok(py, editing$y) || !on_plot(py, ranges$y)))) {
    return(fail("The points must lie on the plot."))
  }
  to_data <- function(v, stored_display, stored, transform, r) {
    out <- v
    finite <- is.finite(v)
    out[finite] <- display_to_data(v[finite], transform)
    if (!is.null(stored)) {
      keep <- (is.infinite(v) & v == stored_display) |
        (is.finite(v) & is.finite(stored_display) & abs(v - stored_display) <= 1e-6 * diff(r))
      keep[is.na(keep)] <- FALSE
      out[keep] <- stored[keep]
    }
    out
  }
  dx <- to_data(px, editing$x, editing$stored$x, transforms$x, ranges$x)
  dy <- if (histogram) NULL else to_data(py, editing$y, editing$stored$y, transforms$y, ranges$y)
  if (!is.null(editing) && identical(dx, editing$stored$x) && (histogram || identical(dy, editing$stored$y))) {
    return(fail("Nothing changed.", "message"))
  }
  # A gate edited on swapped axes goes back to its own order.
  if (isTRUE(editing$swapped)) {
    channels <- c(x, y)
    x <- channels[2]
    y <- channels[1]
    values <- list(dx, dy)
    dx <- values[[2]]
    dy <- values[[1]]
    transforms <- list(x = transforms$y, y = transforms$x)
  }
  gate <- rlang::try_fetch(
    switch(type,
      polygon = ,
      quadrant = draft_gate(type, x, y, points = data.frame(x = dx, y = dy),
                            x_transform = transforms$x, y_transform = transforms$y),
      rectangle = draft_gate(type, x, y, brush = list(xmin = min(dx), xmax = max(dx), ymin = min(dy), ymax = max(dy)),
                             x_transform = transforms$x, y_transform = transforms$y),
      interval = draft_gate(type, x, NULL, brush = list(xmin = min(dx), xmax = max(dx)), x_transform = transforms$x)
    ),
    error = function(e) e
  )
  if (inherits(gate, "error")) {
    return(fail(paste("Gate not saved:", cli::ansi_strip(conditionMessage(gate)))))
  }
  list(gate = gate, edit = edit)
}

# Populations that use a gate (or any gate of its quadrant set).
populations_using <- function(workspace, gate) {
  members <- workspace$gates$gate[workspace$gates$gate_set == workspace$gates$gate_set[workspace$gates$gate == gate]]
  unique(workspace$populations$population[workspace$populations$gate %in% members])
}

# Saved gates in the gadget's large plot: thicker outlines (and halos) than
# in figures, where 0.3 mm suits a 40 mm panel but disappears on a
# screen-filling one.
emphasize_gates <- function(plot, linewidth = 0.9) {
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (inherits(layer$geom, "GeomPath") && is.data.frame(layer$data) && ".gx" %in% names(layer$data)) {
      # Layers are environments: change a copy, not the plot passed in.
      layer <- structure(rlang::env_clone(layer), class = class(layer))
      halo <- identical(layer$aes_params$colour, gate_halo$colour)
      layer$aes_params$linewidth <- if (halo) linewidth * gate_halo$width else linewidth
      plot$layers[[i]] <- layer
    }
  }
  plot
}

# Gadget ----------------------------------------------------------------------------------

# The browser's part of the gadget. It only helps to point: it draws and edits
# a proposed gate over the plot (dashed, in the colour of saved gates, with handles), and sends the points
# to R when the gate is saved. R checks them (proposal_gate()), stores the
# gate and draws it; the browser never changes the workspace, and every number
# shown comes from R. Positions are in display units of the plot, mapped to
# pixels with Shiny's description of the plot ('shiny:value' event).
#
# Gate labels are drawn by R; the browser lays invisible click areas over
# them, for a small menu.
gadget_js <- r"---(
(function() {
  var ns = 'http://www.w3.org/2000/svg';
  var ink = '#D55E00';  // as saved gates (gate_colour), but dashed
  var cm = null, labels = [];
  // The proposed gate: points in display units; `edit` names the gate being
  // edited (null when drawing a new one), `type` its type.
  var tc = { type: null, edit: null, pts: [], history: [], maps: null };
  var drag = null;

  function host() { return document.getElementById('main'); }
  function image() { var h = host(); return h ? h.querySelector('img') : null; }

  // The plot panel in CSS pixels of the image, and the image's place in #main.
  function geom() {
    var im = image();
    if (!cm || !im || !cm.panels || cm.panels.length !== 1) return null;
    var r = im.getBoundingClientRect(), hr = host().getBoundingClientRect();
    if (!r.width || !r.height) return null;
    var p = cm.panels[0], sx = r.width / cm.dims.width, sy = r.height / cm.dims.height;
    return { d: p.domain, left: p.range.left * sx, right: p.range.right * sx,
             top: p.range.top * sy, bottom: p.range.bottom * sy,
             ox: r.left - hr.left, oy: r.top - hr.top, w: r.width, h: r.height };
  }
  function clamp(v, a, b) { return Math.min(Math.max(v, Math.min(a, b)), Math.max(a, b)); }
  function toPx(g, x, y) {
    var d = g.d;
    var px = x === Infinity ? g.right : x === -Infinity ? g.left :
      g.left + (x - d.left) / (d.right - d.left) * (g.right - g.left);
    var py = y === Infinity ? g.top : y === -Infinity ? g.bottom :
      g.bottom + (y - d.bottom) / (d.top - d.bottom) * (g.top - g.bottom);
    return { x: clamp(px, g.left, g.right), y: clamp(py, g.top, g.bottom) };
  }
  function toUnits(g, px, py) {
    var d = g.d;
    px = clamp(px, g.left, g.right);
    py = clamp(py, g.top, g.bottom);
    return { x: d.left + (px - g.left) / (g.right - g.left) * (d.right - d.left),
             y: d.bottom + (py - g.bottom) / (g.top - g.bottom) * (d.top - d.bottom) };
  }
  function num(v) {
    if (v === 'Inf') return Infinity;
    if (v === '-Inf') return -Infinity;
    return (v === null || v === undefined) ? NaN : Number(v);
  }
  function enc(v) { return v === Infinity ? 'Inf' : v === -Infinity ? '-Inf' : v; }
  function fin(v) { return isFinite(v); }
  // The gate type: the edited gate's, or the one chosen. (Read each time:
  // R changes the choices between 2D plots and histograms.)
  function type() { return tc.edit !== null ? tc.type : $('#type').val(); }

  // Piecewise linear lookup (axis maps from R), extended linearly at the ends.
  function interp(xs, ys, v) {
    var n = xs.length, lo = 0, hi = n - 1;
    if (v <= xs[0]) { hi = 1; } else if (v >= xs[n - 1]) { lo = n - 2; } else {
      while (hi - lo > 1) { var m = (lo + hi) >> 1; if (xs[m] <= v) lo = m; else hi = m; }
    }
    return ys[lo] + (v - xs[lo]) * (ys[hi] - ys[lo]) / (xs[hi] - xs[lo]);
  }
  // An edge, straight in the axes the gate was drawn on (see axis_map()).
  function edge(a, b) {
    var m = tc.maps || {};
    if (!m.x && !m.y) return [a, b];
    function f(map, v, back) { return map ? (back ? interp(map.to, map.from, v) : interp(map.from, map.to, v)) : v; }
    var ga = { x: f(m.x, a.x), y: f(m.y, a.y) }, gb = { x: f(m.x, b.x), y: f(m.y, b.y) }, out = [];
    for (var i = 0; i <= 32; i++) {
      var t = i / 32;
      out.push({ x: f(m.x, ga.x + t * (gb.x - ga.x), true), y: f(m.y, ga.y + t * (gb.y - ga.y), true) });
    }
    return out;
  }

  // The proposed gate as lines, a filled area and handles, in display units.
  function shape() {
    var pts = tc.pts, t = type(), s = { paths: [], fill: null, band: null, handles: [] };
    if (!pts.length) return s;
    if (t === 'polygon') {
      var k = pts.length, ring = [pts[0]];
      for (var i = 0; i < (k >= 3 ? k : k - 1); i++) ring = ring.concat(edge(pts[i], pts[(i + 1) % k]).slice(1));
      s.paths.push(ring);
      if (k >= 3) s.fill = ring;
      pts.forEach(function(p) { s.handles.push({ at: p, set: function(u) { p.x = u.x; p.y = u.y; } }); });
    } else if (t === 'rectangle' && pts.length === 2) {
      var corners = [[0, 0], [1, 0], [1, 1], [0, 1]];
      var box = corners.map(function(c) { return { x: pts[c[0]].x, y: pts[c[1]].y }; });
      box.push(box[0]);
      s.paths.push(box);
      s.fill = box;
      corners.forEach(function(c) {
        var i = c[0], j = c[1];
        if (!fin(pts[i].x) && !fin(pts[j].y)) return;
        s.handles.push({ at: { x: pts[i].x, y: pts[j].y }, set: function(u) {
          if (fin(pts[i].x)) pts[i].x = u.x;
          if (fin(pts[j].y)) pts[j].y = u.y;
        } });
      });
    } else if (t === 'quadrant') {
      var q = pts[0];
      s.paths.push([{ x: q.x, y: -Infinity }, { x: q.x, y: Infinity }]);
      s.paths.push([{ x: -Infinity, y: q.y }, { x: Infinity, y: q.y }]);
      s.handles.push({ at: q, set: function(u) { q.x = u.x; q.y = u.y; } });
    } else if (t === 'interval' && pts.length === 2) {
      // The bracket R draws above the histogram (y in % of max).
      s.paths.push([{ x: pts[0].x, y: 108 }, { x: pts[1].x, y: 108 }]);
      s.band = [pts[0].x, pts[1].x];
      pts.forEach(function(p) {
        if (!fin(p.x)) return;
        s.paths.push([{ x: p.x, y: 104 }, { x: p.x, y: 112 }]);
        s.handles.push({ at: { x: p.x, y: 108 }, set: function(u) { p.x = u.x; } });
      });
    }
    return s;
  }

  function el(name, attrs) {
    var e = document.createElementNS(ns, name);
    for (var k in attrs) e.setAttribute(k, attrs[k]);
    return e;
  }
  function remember() { tc.history.push(tc.pts.map(function(p) { return { x: p.x, y: p.y }; })); }

  function render() {
    var h = host(), g = geom();
    if (!h) return;
    var svg = h.querySelector('svg.tc-overlay');
    if (!svg) {
      svg = el('svg', { 'class': 'tc-overlay' });
      h.style.position = 'relative';
      h.appendChild(svg);
    }
    while (svg.firstChild) svg.removeChild(svg.firstChild);
    if (!g) return;
    svg.style.cssText = 'position:absolute;pointer-events:none;z-index:25;left:' + g.ox + 'px;top:' + g.oy +
      'px;width:' + g.w + 'px;height:' + g.h + 'px;';
    var s = shape();
    function points(ring) {
      return ring.map(function(p) { var q = toPx(g, p.x, p.y); return q.x + ',' + q.y; }).join(' ');
    }
    if (s.band) {
      var a = toPx(g, s.band[0], 0).x, b = toPx(g, s.band[1], 0).x;
      svg.appendChild(el('rect', { x: Math.min(a, b), y: g.top, width: Math.abs(b - a), height: g.bottom - g.top,
                                   fill: 'rgba(213, 94, 0, 0.08)' }));
    }
    if (s.fill) svg.appendChild(el('polygon', { points: points(s.fill), fill: 'rgba(213, 94, 0, 0.08)', stroke: 'none' }));
    // A white halo under every line first (as R draws saved gates, see
    // gate_halo), then the dashed lines, so dark plot areas don't swallow them.
    s.paths.forEach(function(ring) {
      svg.appendChild(el('polyline', { points: points(ring), fill: 'none', stroke: 'white', 'stroke-opacity': 0.7,
                                       'stroke-width': 4.5, 'stroke-linejoin': 'round', 'stroke-linecap': 'round' }));
    });
    s.paths.forEach(function(ring) {
      svg.appendChild(el('polyline', { points: points(ring), fill: 'none', stroke: ink, 'stroke-width': 1.5,
                                       'stroke-dasharray': '5 3' }));
    });
    s.handles.forEach(function(hd) {
      var q = toPx(g, hd.at.x, hd.at.y);
      var c = el('circle', { cx: q.x, cy: q.y, r: 5, fill: 'white', stroke: ink, 'stroke-width': 1.5 });
      c.style.pointerEvents = 'all';
      c.style.cursor = 'move';
      c.addEventListener('mousedown', function(e) {
        if (e.button !== 0) return;
        e.preventDefault();
        e.stopPropagation();
        if (document.activeElement && document.activeElement !== document.body) document.activeElement.blur();
        remember();
        drag = { set: hd.set };
      });
      svg.appendChild(c);
    });
  }

  function mouse(e) {
    var g = geom(), im = image();
    if (!g || !im) return null;
    var r = im.getBoundingClientRect();
    return { g: g, px: e.clientX - r.left, py: e.clientY - r.top };
  }

  // Drawing: polygon corners are placed on press and can be dragged before
  // letting go; rectangles and intervals are dragged out; a quadrant's centre
  // follows the mouse. While editing, only the handles move the gate.
  $(document).on('mousedown', '#main img', function(e) {
    if (e.button !== 0) return;
    e.preventDefault();
    // Drawing takes the keyboard back from a dropdown (gate type, channels),
    // so Enter, Backspace and Escape act on the drawing.
    if (document.activeElement && document.activeElement !== document.body) document.activeElement.blur();
    var m = mouse(e);
    if (!m) return;
    var u = toUnits(m.g, m.px, m.py), t = type();
    if (t === 'quadrant') {
      remember();
      tc.pts = [u];
      drag = { set: function(v) { tc.pts[0].x = v.x; tc.pts[0].y = v.y; } };
    } else if (tc.edit !== null) {
      return;
    } else if (t === 'polygon') {
      remember();
      var p = { x: u.x, y: u.y };
      tc.pts.push(p);
      drag = { set: function(v) { p.x = v.x; p.y = v.y; } };
    } else if (t === 'rectangle' || t === 'interval') {
      remember();
      tc.pts = [{ x: u.x, y: u.y }, { x: u.x, y: u.y }];
      drag = { start: m, tiny: true, set: function(v) { tc.pts[1].x = v.x; tc.pts[1].y = v.y; } };
    }
    render();
  });
  $(document).on('mousemove', function(e) {
    if (!drag) return;
    var m = mouse(e);
    if (!m) return;
    if (drag.start && Math.abs(m.px - drag.start.px) + Math.abs(m.py - drag.start.py) > 4) drag.tiny = false;
    drag.set(toUnits(m.g, m.px, m.py));
    render();
  });
  $(document).on('mouseup', function() {
    // A click without dragging draws no rectangle or interval.
    if (drag && drag.start && drag.tiny) { tc.pts = tc.history.pop() || []; render(); }
    drag = null;
  });

  function reset() { tc.edit = null; tc.type = null; tc.pts = []; tc.history = []; tc.maps = null; drag = null; render(); }
  function undo() { if (tc.history.length) { tc.pts = tc.history.pop(); render(); } }
  function propose() {
    var t = type();
    Shiny.setInputValue('proposal', {
      type: t, edit: tc.edit,
      x: tc.pts.map(function(p) { return enc(p.x); }),
      y: t === 'interval' ? [] : tc.pts.map(function(p) { return enc(p.y); })
    }, { priority: 'event' });
  }
  $(document).on('click', '#save', propose);
  $(document).on('click', '#undo', undo);
  $(document).on('click', '#clear', reset);
  // Another type starts a new drawing; the edited gate's own type (set by R
  // when editing starts) keeps it.
  $(document).on('change', '#type', function() {
    var v = $('#type').val();
    if (!(tc.edit !== null && v === tc.type)) reset();
  });

  // Keys: Enter confirms an open dialog and Escape closes it. Otherwise Enter
  // saves, Backspace undoes and Escape clears, unless you are typing or
  // choosing in a field. Caught before miniUI, whose title bar would take
  // Escape as Cancel and close the gadget.
  window.addEventListener('keydown', function(e) {
    if ($('.modal:visible').length) {
      if (e.key === 'Enter' && e.target.tagName !== 'TEXTAREA') {
        e.preventDefault();
        e.stopPropagation();
        // Text fields reach R only after a pause in typing; send them now.
        $('.modal input[type=text]').each(function() { if (this.id) Shiny.setInputValue(this.id, this.value); });
        $('.modal .tc-confirm:visible').click();
      } else if (e.key === 'Escape') {
        e.preventDefault();
        e.stopPropagation();
        $('.modal').modal('hide');
      }
      return;
    }
    var actions = { Enter: propose, Backspace: undo, Escape: reset };
    if (!actions[e.key]) return;
    // Drawing keys belong to the gating tab; Escape must still not reach miniUI.
    if ($('#tc-tab-gating').is(':hidden')) { if (e.key === 'Escape') e.stopPropagation(); return; }
    var t = $(e.target);
    if (t.is('textarea, select, button, [contenteditable], input:not([type=radio]):not([type=checkbox])') ||
        t.closest('.selectize-control').length) return;
    e.preventDefault();
    e.stopPropagation();
    actions[e.key]();
  }, true);
  // Escape in a field (say, an open dropdown) reaches the field, but not
  // miniUI's handler on the document.
  $(function() {
    document.body.addEventListener('keydown', function(e) { if (e.key === 'Escape') e.stopPropagation(); });
  });
  // A dialog's first name field takes the focus, ready for typing (not a
  // dropdown, which would open).
  $(document).on('shown.bs.modal', '.modal', function() {
    $(this).find('input[type=text]:visible').filter(function() {
      return !$(this).closest('.selectize-control').length;
    }).first().focus().select();
  });

  Shiny.addCustomMessageHandler('tc_draw', function(msg) {
    if (msg.action !== 'edit') { reset(); return; }
    var xs = msg.x || [], ys = msg.y || [];
    tc.type = msg.type;
    tc.edit = msg.gate;
    tc.maps = msg.maps || null;
    tc.history = [];
    tc.pts = xs.map(function(x, i) { return { x: num(x), y: ys.length ? num(ys[i]) : NaN }; });
    render();
  });

  // Click areas over R's gate labels, with a menu.
  function closeMenu() { $('.tc-menu').remove(); }
  function drawLabels() {
    var h = host();
    if (!h) return;
    $(h).find('.tc-hot').remove();
    closeMenu();
    var g = geom();
    if (!g) return;
    labels.forEach(function(l) {
      var q = toPx(g, num(l.x), num(l.y));
      var area = $('<div class="tc-hot" title="Click for options"></div>');
      (l.lines || []).forEach(function(line, i) {
        if (i) area.append('<br>');
        area.append($('<span></span>').text(line));
      });
      area.css({ left: (g.ox + q.x) + 'px', top: (g.oy + q.y) + 'px',
                 transform: 'translate(' + l.tx + ', ' + l.ty + ')', 'text-align': l.align });
      area.on('mousedown mouseup dblclick', function(e) { e.stopPropagation(); });
      area.on('click', function(e) { e.stopPropagation(); openMenu(l, e); });
      $(h).append(area);
    });
  }
  function openMenu(l, e) {
    closeMenu();
    var menu = $('<div class="tc-menu"></div>');
    menu.append($('<div class="tc-menu-title"></div>').text(l.name));
    [['show', 'Show this population'], ['edit', 'Edit'], ['delete', 'Delete\u2026']].forEach(function(a) {
      $('<div class="tc-menu-item"></div>').text(a[1]).on('click', function(ev) {
        ev.stopPropagation();
        Shiny.setInputValue('label_action', { gate: l.gate, action: a[0] }, { priority: 'event' });
        closeMenu();
      }).appendTo(menu);
    });
    menu.on('mousedown mouseup click dblclick', function(ev) { ev.stopPropagation(); });
    // Placed in the window, next to the mouse; near an edge it opens to the
    // left or upwards, so it is never cut off.
    $(document.body).append(menu);
    var w = menu.outerWidth(), ht = menu.outerHeight(), pad = 6;
    var left = e.clientX + pad, top = e.clientY + pad;
    if (left + w > window.innerWidth - pad) left = Math.max(pad, e.clientX - w - pad);
    if (top + ht > window.innerHeight - pad) top = Math.max(pad, e.clientY - ht - pad);
    menu.css({ position: 'fixed', left: left + 'px', top: top + 'px' });
  }
  $(document).on('click', function(e) {
    if (!$(e.target).closest('.tc-menu, .tc-hot').length) closeMenu();
  });
  Shiny.addCustomMessageHandler('tc_labels', function(msg) { labels = msg.labels || []; drawLabels(); });

  // Tabs: shown and hidden in the browser; R hears of it through input$tab.
  // Plots of a tab that becomes visible are drawn then (Shiny suspends hidden
  // outputs), and the gating overlay is laid out again.
  function showTab(name) {
    $('.tc-tab').removeClass('active');
    $('.tc-tab[data-tab=' + name + ']').addClass('active');
    $('.tc-tab-body').hide();
    $('#tc-tab-' + name).show().trigger('shown');
    Shiny.setInputValue('tab', name);
    setTimeout(function() { $(window).trigger('resize'); }, 50);
  }
  $(document).on('click', '.tc-tab', function() { showTab($(this).data('tab')); });
  $(document).on('shiny:connected', function() {
    Shiny.setInputValue('tab', $('.tc-tab.active').data('tab') || 'gating');
  });

  // Compensation: a click on a cell of the N x N grid or of the spillover
  // table chooses a pair of detectors. The grid image is exactly the layout,
  // a square of n x n panels: column = the dye's detector (x), row = the
  // detector it spills into (y). R checks the pair.
  var grid = { n: 0, detectors: [] };
  Shiny.addCustomMessageHandler('tc_comp_grid', function(msg) { grid = msg; markPair(); });
  var pair = null;
  function markPair() {
    var img = $('#comp_grid img');
    $('#comp_grid .tc-pair').remove();
    if (!pair || !grid.n || !img.length) return;
    var i = grid.detectors.indexOf(pair.to), j = grid.detectors.indexOf(pair.from);
    if (i < 0 || j < 0) return;
    var box = $('#comp_grid').css('position', 'relative')[0].getBoundingClientRect();
    var r = img[0].getBoundingClientRect(), w = r.width / grid.n, h = r.height / grid.n;
    $('#comp_grid').append($('<div class="tc-pair"></div>').css({
      left: (r.left - box.left + j * w) + 'px', top: (r.top - box.top + i * h) + 'px',
      width: w + 'px', height: h + 'px' }));
  }
  Shiny.addCustomMessageHandler('tc_comp_pair', function(msg) { pair = msg.from ? msg : null; markPair(); });
  $(document).on('click', '#comp_grid img', function(e) {
    if (!grid.n) return;
    var r = this.getBoundingClientRect();
    var j = Math.floor((e.clientX - r.left) / r.width * grid.n);
    var i = Math.floor((e.clientY - r.top) / r.height * grid.n);
    if (i === j || i < 0 || j < 0 || i >= grid.n || j >= grid.n) return;
    Shiny.setInputValue('comp_pair', { from: grid.detectors[j], to: grid.detectors[i] }, { priority: 'event' });
  });
  $(document).on('click', '.tc-spill td[data-from]', function() {
    Shiny.setInputValue('comp_pair', { from: $(this).data('from'), to: $(this).data('to') }, { priority: 'event' });
  });
  $(document).on('shiny:value', function(e) {
    if (e.name === 'comp_grid') setTimeout(function() { $('#comp_grid img').one('load', markPair); markPair(); }, 0);
  });

  // Axis cogs: open the adjustment below the channel; ghosted for axes
  // without one (linear, or no y channel).
  $(document).on('click', '.tc-cog', function() {
    if (this.disabled) return;
    $('#' + $(this).data('panel')).toggle();
    $(this).toggleClass('active');
  });
  Shiny.addCustomMessageHandler('tc_adjustable', function(msg) {
    var b = $('#' + msg.axis + '_adjust_btn');
    b.prop('disabled', !msg.adjustable)
     .attr('title', msg.adjustable ? 'Adjust the axis' : 'Nothing to adjust on this axis');
    if (!msg.adjustable) { $('#' + msg.axis + '_adjuster').hide(); b.removeClass('active'); }
  });

  function redraw() { render(); drawLabels(); markPair(); }
  $(document).on('shiny:value', function(e) {
    if (e.name === 'main') { cm = e.value.coordmap; setTimeout(redraw, 50); }
  });
  $(window).on('resize', function() { setTimeout(redraw, 50); });
})();
)---"

# Styles of the click areas over the gate labels, their menu, and the plot.
gadget_css <- "
  .tc-hot { position: absolute; z-index: 20; cursor: pointer; white-space: nowrap; color: transparent;
    font-family: Helvetica, Arial, sans-serif; font-size: 11px; line-height: 0.95; padding: 2px 3px;
    border-radius: 2px; user-select: none; }
  .tc-hot:hover { box-shadow: 0 0 0 1.5px #1a5fb4; }
  .tc-menu { position: absolute; z-index: 30; background: white; border: 1px solid #ccc;
    border-radius: 4px; box-shadow: 0 2px 8px rgba(0, 0, 0, 0.2); font-size: 13px; min-width: 170px; }
  .tc-menu-title { padding: 5px 10px; font-weight: bold; border-bottom: 1px solid #eee; }
  .tc-menu-item { padding: 5px 10px; cursor: pointer; }
  .tc-menu-item:hover { background: #e8f0fb; }
  #main img { cursor: crosshair; }
  .tc-tab-body { height: 100%; }
  .selectize-dropdown .selectize-dropdown-emptyoptionlabel { text-align: left; }
  .tc-inline { display: flex; align-items: flex-start; gap: 4px; }
  .tc-inline > label { margin: 0; width: 14px; line-height: 34px; font-weight: bold; flex: none; }
  .tc-inline .form-group, .tc-inline .shiny-input-container { margin-bottom: 8px; }
  .tc-tool { height: 34px; width: 34px; padding: 0; flex: none; }
  .tc-tool.active { background: #e6e6e6; box-shadow: inset 0 2px 4px rgba(0, 0, 0, 0.15); }
  .tc-tool[disabled] { opacity: 0.35; }
  .tc-adjust { margin: -2px 0 8px 18px; }
  .gadget-title h1 { pointer-events: none; }
  .tc-tabs { display: inline-flex; pointer-events: auto; border: 1px solid #ccc; border-radius: 4px;
    overflow: hidden; vertical-align: middle; margin-top: 6px; }
  .tc-tab { border: 0; background: white; padding: 2px 14px; font-size: 13px; line-height: 20px; color: #333; }
  .tc-tab + .tc-tab { border-left: 1px solid #ccc; }
  .tc-tab.active { background: #337ab7; color: white; }
  #comp_grid img { cursor: pointer; max-width: 100%; max-height: 100%; width: auto; height: auto; }
  #ctrl_grid img { max-width: 100%; max-height: 100%; width: auto; height: auto; }
  .tc-pair { position: absolute; pointer-events: none; box-shadow: inset 0 0 0 2px #D55E00; }
  .tc-spill { font-size: 11px; border-collapse: collapse; }
  .tc-spill th, .tc-spill td { padding: 2px 4px; text-align: right; border: 1px solid #eee; white-space: nowrap; }
  .tc-spill th { background: #f7f7f7; font-weight: normal; }
  .tc-spill td[data-from] { cursor: pointer; }
  .tc-spill td[data-from]:hover { background: #e8f0fb; }
  .tc-spill td.selected { box-shadow: inset 0 0 0 2px #D55E00; }
  .tc-spill td.diag { color: #bbb; }
"

# Gate types that fit a plot: 2D gates, or intervals on histograms.
gate_type_choices <- function(histogram) {
  if (histogram) c("Interval" = "interval") else c("Polygon" = "polygon", "Rectangle" = "rectangle", "Quadrant" = "quadrant")
}

# The value of the Sample dropdown that shows every sample as a panel.
matrix_view <- "_matrix_"

# A select with its label in front and an optional button behind it, on one
# line, the button as tall as the select.
inline_select <- function(id, label, select, button = NULL) {
  shiny::div(
    class = "tc-inline",
    if (!is.null(label)) shiny::tags$label(`for` = id, label),
    shiny::div(style = "flex: 1; min-width: 0;", select),
    button
  )
}

# The cog behind a channel: opens the axis adjustment below it. R enables it
# only for axes that have one (message "tc_adjustable"); for linear axes it
# stays ghosted.
axis_button <- function(axis) {
  shiny::tags$button(
    type = "button", id = paste0(axis, "_adjust_btn"), class = "btn btn-default tc-tool tc-cog",
    `data-panel` = paste0(axis, "_adjuster"), title = "Adjust the axis", disabled = NA,
    shiny::icon("gear")
  )
}

axis_adjuster <- function(axis) {
  shiny::div(
    id = paste0(axis, "_adjuster"), class = "tc-adjust", style = "display: none;",
    shiny::uiOutput(paste0(axis, "_axis"))
  )
}

# A select input whose empty-value choices ("All samples", "All events",
# "(histogram)") stay selectable: selectize hides them by default.
select_with_empty <- function(id, label, choices, selected = NULL) {
  # An empty value shows the placeholder, so it carries the choice's label.
  empty_label <- names(choices)[match("", choices)]
  shiny::selectizeInput(id, label, choices = choices, selected = selected,
                        options = list(allowEmptyOption = TRUE, placeholder = empty_label))
}

gadget_app <- function(data, workspace, max_events, tab = "gating", controls = NULL) {
  channels <- vctrs::vec_data(data$events)[[1]]$channels$name
  samples <- sample_names(data)
  meta_columns <- setdiff(names(data), c("events", "filepath"))
  split_choices <- meta_columns[vapply(meta_columns, function(col) {
    v <- data[[col]]
    (is.character(v) || is.factor(v)) && length(unique(v)) <= 48
  }, logical(1))]
  default_x <- if ("FSC_A" %in% channels) "FSC_A" else channels[1]
  default_y <- if ("SSC_A" %in% channels) "SSC_A" else channels[2]
  heading <- function(text) shiny::h5(text, style = "margin-top: 0; font-weight: bold;")
  # A plain button, not a Shiny input: the browser handles it.
  browser_button <- function(id, label, class, style = "") {
    shiny::tags$button(id = id, type = "button", class = paste("btn", class), style = paste("width: 100%;", style), label)
  }

  ui <- miniUI::miniPage(
    shiny::tags$head(
      shiny::tags$script(shiny::HTML(gadget_js)),
      shiny::tags$style(shiny::HTML(gadget_css)),
      # Compact controls, so the columns fit without scrolling.
      shiny::tags$style(shiny::HTML(
        ".form-group { margin-bottom: 8px; } .control-label { margin-bottom: 2px; }
         hr { margin: 8px 0; } .help-block { margin: 0 0 4px 0; }
         .checkbox { margin-top: 0; } .shiny-input-container { margin-bottom: 6px; }
         details > summary { list-style: none; }
         details > summary::-webkit-details-marker { display: none; }
         details > summary::before { content: '\\25B8\\00a0'; }
         details[open] > summary::before { content: '\\25BE\\00a0'; }"
      ))
    ),
    # Two tabs in the title bar, each with the whole window: switched in the
    # browser (gadget_js), which also tells R through input$tab.
    miniUI::gadgetTitleBar(
      shiny::div(
        class = "tc-tabs",
        shiny::tags$button(type = "button", class = paste("tc-tab", if (tab == "gating") "active"),
                           `data-tab` = "gating", "Gating"),
        shiny::tags$button(type = "button", class = paste("tc-tab", if (tab == "compensation") "active"),
                           `data-tab` = "compensation", "Compensation")
      ),
      right = miniUI::miniTitleBarButton("done", "Copy code", primary = TRUE)
    ),
    miniUI::miniContentPanel(
      shiny::div(
      id = "tc-tab-gating", class = "tc-tab-body",
      style = if (tab == "gating") "" else "display: none;",
      shiny::fillRow(
        flex = c(1, 3, 1),
        # Left: what to look at (population and channels)
        shiny::div(
          style = "padding-right: 14px; overflow-y: auto; height: 100%; font-size: 90%;",
          heading("Population"),
          inline_select(
            "parent", NULL, select_with_empty("parent", NULL, choices = parent_choices(workspace)),
            shiny::actionButton("parent_up", "\u2191", class = "tc-tool", title = "Go up one level")
          ),
          shiny::hr(),
          # Channels, each with a cog for its axis adjustment (biexponential
          # axes only), which opens below it.
          inline_select("x", "x", shiny::selectInput("x", NULL, choices = channels, selected = default_x),
                        axis_button("x")),
          axis_adjuster("x"),
          inline_select("y", "y", select_with_empty("y", NULL, choices = c("(histogram)" = "", channels),
                                                    selected = default_y),
                        axis_button("y")),
          axis_adjuster("y"),
          shiny::hr(),
          # How the population is displayed.
          shiny::selectInput("style", "Display", choices = event_styles)
        ),
        # Middle: plot or sample grid
        shiny::div(
          style = "padding: 0 8px; overflow-y: auto; height: 100%;",
          shiny::fluidRow(
            shiny::column(4, select_with_empty(
              "view", "Sample",
              choices = c("All samples, pooled" = "", stats::setNames(matrix_view, "Sample matrix"), samples)
            )),
            shiny::column(4, shiny::conditionalPanel(
              sprintf("input.view === '%s'", matrix_view),
              shiny::selectInput("split", "Split by", choices = c("sample", setdiff(split_choices, "sample")))
            ))
          ),
          shiny::conditionalPanel(
            sprintf("input.view !== '%s'", matrix_view),
            # Drawing happens in the browser (gadget_js), so the plot itself
            # takes no clicks. Fill the window below the top bar; the panel
            # itself is square.
            shiny::plotOutput("main", height = "calc(100vh - 150px)")
          ),
          shiny::conditionalPanel(
            sprintf("input.view === '%s'", matrix_view),
            # Clicking a panel selects its sample: only when split by sample.
            shiny::conditionalPanel("input.split === 'sample'", shiny::helpText("Click to select a sample")),
            shiny::plotOutput("panels", height = "calc(100vh - 170px)", click = "panels_click")
          )
        ),
        # Right: what to do with it (workspace)
        shiny::div(
          style = "padding-left: 14px; overflow-y: auto; height: 100%; font-size: 90%;",
          heading("Gate"),
          shiny::selectInput("type", NULL, choices = gate_type_choices(histogram = FALSE)),
          # Undo, Clear and Save are handled in the browser (gadget_js).
          shiny::fluidRow(
            shiny::column(6, browser_button("undo", "Undo", "btn-default btn-sm", "padding: 4px 2px;")),
            shiny::column(6, browser_button("clear", "Clear", "btn-default btn-sm", "padding: 4px 2px;"))
          ),
          shiny::br(),
          browser_button("save", "Save gate\u2026", "btn-primary")
        )
      )
      ),
      shiny::div(
        id = "tc-tab-compensation", class = "tc-tab-body",
        style = if (tab == "compensation") "" else "display: none;",
        compensation_ui(samples, if (is.null(controls)) NULL else sample_names(controls))
      )
    )
  )

  server <- function(input, output, session) {
    state <- shiny::reactiveValues(
      workspace = workspace,
      # The gate being edited (edit_start()), and the checked gate waiting in
      # the save dialog (proposal_gate()).
      editing = NULL,
      pending = NULL,
      deleting = NULL,
      keep = character(),
      message = NULL
    )
    histogram <- shiny::reactive(identical(input$y, ""))

    # Messages appear briefly; the last one is kept for tests.
    notify <- function(text, type = c("message", "warning", "error")) {
      state$message <- text
      shiny::showNotification(text, type = match.arg(type), duration = 4)
    }

    compensation_server(input, output, session, state, data, samples, notify, max_events, controls = controls)

    # The sample shown, or NULL when all samples are pooled.
    # The sample shown, or NULL when all samples are pooled (or shown as the
    # sample matrix).
    view_sample <- shiny::reactive({
      if (is.null(input$view) || input$view %in% c("", matrix_view)) NULL else input$view
    })

    view_data <- shiny::reactive({
      if (is.null(view_sample())) data else data[samples == view_sample(), ]
    })

    events_plot <- function(d, ...) {
      shiny::req(input$x)
      # A message in place of the plot, not an error that ends the gadget.
      shiny::validate(shiny::need(
        !identical(input$x, input$y),
        "x and y are the same channel. Choose another y, or (histogram)."
      ))
      y <- if (histogram()) NULL else rlang::sym(input$y)
      rlang::inject(plot_events(
        new_cyto_tbl(d, state$workspace), !!rlang::sym(input$x), !!y,
        population = if (identical(input$parent, "")) NULL else input$parent,
        max_events = max_events,
        style = input$style %||% event_styles[1], ...
      ))
    }

    # Plots depend on the workspace, view and channels, not on drawing, which
    # happens in the browser.
    main_plot <- shiny::reactive(events_plot(view_data()))

    # Axis transforms and ranges of the plot shown, in which the browser's
    # points come.
    transforms <- shiny::reactive({
      p <- main_plot()
      list(x = p$tidyplot$transform_x, y = p$tidyplot$transform_y %||% linear_transform())
    })
    ranges <- shiny::reactive(plot_ranges(main_plot(), transforms(), histogram()))

    # Click areas over the gate labels (drawn by R in the plot).
    label_info <- shiny::reactive({
      p <- main_plot()
      steps <- parse_parent(input$parent)
      drawn <- gates_for_plot(state$workspace, steps, input$x, if (histogram()) NULL else input$y)
      gate_label_info(state$workspace, drawn, p, transforms(), histogram())
    })
    shiny::observe({
      session$sendCustomMessage("tc_labels", list(labels = label_info()))
    })

    clear_drawing <- function() {
      state$editing <- NULL
      session$sendCustomMessage("tc_draw", list(action = "clear"))
    }

    # A new plot (population, channels, sample or axis settings) starts a new
    # drawing. Other changes, such as the display style, keep it.
    last_view <- NULL
    shiny::observe({
      ch <- state$workspace$channels
      key <- list(input$parent, input$x, input$y, input$view, ch[ch$channel %in% c(input$x, input$y), ])
      if (!identical(key, last_view)) {
        last_view <<- key
        shiny::isolate(clear_drawing())
      }
    })

    # Gate types depend on the plot.
    shiny::observeEvent(histogram(), {
      choices <- gate_type_choices(histogram())
      shiny::updateSelectInput(session, "type", choices = choices, selected = choices[1])
    })

    # Gates on this plot: those that can be replaced, edited or deleted.
    on_plot <- shiny::reactive(editable_gates(state$workspace, input$parent, input$x, input$y))

    output$main <- shiny::renderPlot({
      p <- theme_cyto(main_plot(), fontsize = 11) |> tidyplots::adjust_size(NA, NA)
      emphasize_gates(p) + ggplot2::theme(aspect.ratio = 1)
    })

    output$panels <- shiny::renderPlot({
      shiny::req(identical(input$view, matrix_view))
      p <- events_plot(data, gate_names = FALSE)
      # A roughly square grid makes the panels as large as possible.
      n_panels <- length(unique(data[[input$split]]))
      p <- rlang::inject(tidyplots::split_plot(p, by = !!rlang::sym(input$split), ncol = ceiling(sqrt(n_panels))))
      tidyplots::adjust_size(p, NA, NA) + ggplot2::theme(aspect.ratio = 1)
    })

    # A click on a sample's panel switches to drawing on that sample.
    shiny::observeEvent(input$panels_click, {
      value <- input$panels_click$panelvar1
      if (identical(input$split, "sample") && !is.null(value) && value %in% samples) {
        shiny::updateSelectInput(session, "view", selected = value)
      }
    })

    # A gate proposed by the browser (Save gate or Enter): checked here, then
    # the save dialog.
    shiny::observeEvent(input$proposal, {
      result <- proposal_gate(
        input$proposal, input$x, if (histogram()) NULL else input$y,
        transforms(), ranges(), editing = state$editing
      )
      if (!is.null(result$error)) {
        notify(result$error, result$level)
        return()
      }
      state$pending <- result
      show_save_dialog(result)
    })

    # Save: a dialog decides between a new gate and replacing one, with the
    # likely choice preselected (see save_defaults()).
    # An edited gate is preselected for replacing (for the sample shown, if
    # one is).
    show_save_dialog <- function(proposal) {
      gate <- proposal$gate
      matching <- replaceable_gates(state$workspace, input$parent, input$x, input$y, gate$type)
      # An edited gate is always offered, also one drawn on swapped axes.
      if (!is.null(proposal$edit)) matching <- union(proposal$edit, matching)
      defaults <- if (!is.null(proposal$edit) && proposal$edit %in% matching) {
        list(mode = "replace", replace = proposal$edit, scope = if (is.null(view_sample())) "all" else "sample")
      } else {
        save_defaults(matching, view_sample())
      }
      names_ui <- if (gate$type == "quadrant") {
        default_names <- gate$names
        shiny::tagList(lapply(seq_along(quadrant_positions), function(i) {
          shiny::textInput(paste0("save_q", i), c("Upper right", "Upper left", "Lower left", "Lower right")[i],
                           value = default_names[i])
        }))
      } else {
        shiny::textInput("save_name", "Name", placeholder = "e.g. Live")
      }
      scope_choices <- c("All samples" = "all")
      if (!is.null(view_sample())) {
        scope_choices <- c(scope_choices, stats::setNames("sample", paste("Only", view_sample())))
      }
      shiny::showModal(shiny::modalDialog(
        title = "Save gate",
        shiny::radioButtons(
          "save_mode", NULL,
          choices = c("New gate" = "new", "Replace a gate" = "replace")[c(TRUE, length(matching) > 0)],
          selected = defaults$mode, inline = TRUE
        ),
        shiny::conditionalPanel("input.save_mode == 'new'", names_ui),
        if (length(matching) > 0) {
          shiny::conditionalPanel(
            "input.save_mode == 'replace'",
            shiny::selectInput("save_replace", "Gate", choices = matching, selected = defaults$replace),
            shiny::radioButtons("save_scope", "For", choices = scope_choices, selected = defaults$scope)
          )
        },
        footer = shiny::tagList(
          shiny::modalButton("Cancel"),
          shiny::actionButton("save_confirm", "Save", class = "btn-primary tc-confirm")
        ),
        easyClose = TRUE,
        size = "s"
      ))
    }

    shiny::observeEvent(input$save_confirm, {
      gate <- state$pending$gate
      if (is.null(gate)) {
        shiny::removeModal()
        return()
      }
      replace <- identical(input$save_mode, "replace")
      if (!replace) {
        if (gate$type == "quadrant") {
          gate$names <- vapply(1:4, function(i) trimws(input[[paste0("save_q", i)]] %||% ""), character(1))
        } else if (trimws(input$save_name %||% "") == "") {
          notify("Give the new gate a name.", "warning")
          return()
        }
      }
      sample <- if (replace && identical(input$save_scope, "sample")) view_sample() else NULL
      result <- rlang::try_fetch(
        commit_gate(
          state$workspace, gate, input$parent,
          name = if (replace) NULL else trimws(input$save_name %||% ""),
          edit = if (replace) input$save_replace else NULL,
          sample = sample
        ),
        error = function(e) e
      )
      if (inherits(result, "error")) {
        notify(cli::ansi_strip(conditionMessage(result)), "error")
        return()
      }
      shiny::removeModal()
      state$workspace <- result
      state$pending <- NULL
      shiny::updateSelectInput(session, "parent", choices = parent_choices(result, state$keep), selected = input$parent)
      notify(if (replace) {
        paste0("Replaced ", input$save_replace, if (is.null(sample)) "." else paste0(" for ", sample, "."))
      } else {
        paste0("Saved gate ", if (gate$type == "quadrant") paste(gate$names, collapse = ", ") else trimws(input$save_name), ".")
      })
      clear_drawing()
    })

    # Delete (from a gate's label): a dialog confirming which gate goes, with
    # the populations that go with it. A quadrant gate goes as a set of four.
    show_delete_dialog <- function(gate) {
      set <- state$workspace$gates$gate_set[state$workspace$gates$gate == gate]
      if (length(set) != 1) {
        return()
      }
      members <- state$workspace$gates$gate[state$workspace$gates$gate_set == set]
      pops <- populations_using(state$workspace, set)
      state$deleting <- set
      shiny::showModal(shiny::modalDialog(
        title = "Delete gate",
        shiny::p(if (length(members) > 1) {
          paste0("Delete the quadrant gates ", paste(members, collapse = ", "), "?")
        } else {
          paste0("Delete the gate ", set, "?")
        }),
        shiny::helpText(if (length(pops) == 0) {
          "No population uses it."
        } else {
          paste0("Also removes the population", if (length(pops) > 1) "s" else "", ": ", paste(pops, collapse = ", "), ".")
        }),
        footer = shiny::tagList(
          shiny::modalButton("Cancel"),
          shiny::actionButton("delete_confirm", "Delete", class = "btn-danger tc-confirm")
        ),
        easyClose = TRUE,
        size = "s"
      ))
    }

    # Actions from a gate label's menu.
    shiny::observeEvent(input$label_action, {
      act <- input$label_action
      gate <- act$gate
      set <- state$workspace$gates$gate_set[state$workspace$gates$gate == gate]
      if (identical(act$action, "delete")) {
        show_delete_dialog(gate)
        return()
      }
      if (identical(act$action, "edit")) {
        drawn <- gates_for_plot(state$workspace, parse_parent(input$parent), input$x,
                                if (histogram()) NULL else input$y)
        shown <- drawn[drawn$gate_set %in% set, , drop = FALSE]
        if (length(set) != 1 || nrow(shown) == 0) {
          notify(paste0(gate, " isn't drawn on this plot."), "warning")
          return()
        }
        info <- edit_start(state$workspace, set, view_sample(), transforms(), ranges(),
                           swapped = shown$swapped[1])
        state$editing <- info
        shiny::updateSelectInput(session, "type", selected = info$type)
        session$sendCustomMessage("tc_draw", list(
          action = "edit", gate = info$gate, type = info$type,
          x = encode_inf(info$x), y = if (is.null(info$y)) list() else encode_inf(info$y),
          maps = info$maps
        ))
        return()
      }
      target <- child_population(input$parent, gate)
      if (!target %in% parent_choices(state$workspace, state$keep)) {
        notify(paste0(gate, " is not part of a population yet, so it can't be shown."), "warning")
        return()
      }
      shiny::updateSelectInput(session, "parent", selected = target)
    })

    shiny::observeEvent(input$parent_up, {
      shiny::updateSelectInput(session, "parent", selected = parent_population(input$parent))
    })

    shiny::observeEvent(input$delete_confirm, {
      deleted <- state$deleting
      shiny::removeModal()
      if (is.null(deleted) || !deleted %in% state$workspace$gates$gate_set) {
        return()
      }
      state$deleting <- NULL
      state$workspace <- delete_gate(state$workspace, deleted)
      # The population shown stays, even if no population passes through it now.
      state$keep <- union(state$keep, input$parent)
      shiny::updateSelectInput(session, "parent", choices = parent_choices(state$workspace, state$keep),
                               selected = input$parent)
      clear_drawing()
      notify(paste0("Deleted ", deleted, " and the populations using it."))
    })

    # Axes: the channel settings of the workspace, shared with plot_events(). The
    # scale follows the channel type (linear for scatter and time,
    # biexponential otherwise). Biexponential axes have a slider for w; the
    # axis range (decades) is set in R, see adjust_channel().
    for (axis in c("x", "y")) local({
      axis <- axis
      ctrl <- function(name) paste0(axis, "_", name)
      channel <- shiny::reactive(input[[axis]])
      settings <- shiny::reactive({
        ch <- channel()
        shiny::req(ch, ch != "")
        channel_settings(state$workspace, ch)
      })

      # Only biexponential axes have something to adjust: the width of the
      # linear region. The expander shows for them alone; its content is
      # rendered even while collapsed, so it opens ready.
      shiny::observe({
        ch <- channel()
        adjustable <- !is.null(ch) && !identical(ch, "") &&
          identical(channel_settings(state$workspace, ch)$type, "logicle")
        session$sendCustomMessage("tc_adjustable", list(axis = axis, adjustable = adjustable))
      })
      shiny::observe(shiny::outputOptions(output, paste0(axis, "_axis"), suspendWhenHidden = FALSE))
      output[[paste0(axis, "_axis")]] <- shiny::renderUI({
        s <- settings()
        shiny::req(identical(s$type, "logicle"))
        shiny::div(
          style = "display: flex; align-items: flex-end; gap: 6px;",
          # min-width: 0 lets the slider shrink, so the button keeps its place.
          shiny::div(
            style = "flex: 1; min-width: 0;",
            shiny::sliderInput(ctrl("w"), "Width parameter", min = 0, max = 2.2,
                               value = round(s$par, 2), step = 0.05, ticks = FALSE)
          ),
          shiny::actionButton(ctrl("reset"), "\u21BA", class = "btn-sm",
                              style = "padding: 2px 8px; margin-bottom: 18px; flex: none;",
                              title = "Reset to the estimate from the data")
        )
      })

      # `transform` is a function building the transform, so invalid values
      # give a message instead of an error that would end the session.
      apply_settings <- function(transform = NULL, decades = NULL) {
        ch <- channel()
        result <- rlang::try_fetch(
          adjust_channel(
            state$workspace, !!ch,
            transform = if (is.null(transform)) NULL else transform(),
            decades = decades
          ),
          error = function(e) e
        )
        if (inherits(result, "error")) {
          notify(paste("Axis not changed:", cli::ansi_strip(conditionMessage(result))), "error")
          return()
        }
        # A new axis also starts a new drawing (see the observer above).
        if (!identical(result$channels, state$workspace$channels)) {
          state$workspace <- result
        }
      }

      # The plot redraws once the slider is let go, not while dragging.
      w_value <- shiny::debounce(shiny::reactive(input[[ctrl("w")]]), 500)
      shiny::observeEvent(w_value(), ignoreInit = TRUE, {
        s <- settings()
        w <- w_value()
        if (s$type != "logicle" || is.null(w) || isTRUE(all.equal(w, round(s$par, 2)))) {
          return()
        }
        apply_settings(transform = function() transform_logicle(t = s$t, w = w))
      })

      shiny::observeEvent(input[[ctrl("reset")]], ignoreInit = TRUE, {
        s <- settings()
        apply_settings(transform = function() default_channel_transform("logicle", s$t, compensate(data, state$workspace), channel(), max_events))
      })
    })

    shiny::observeEvent(input$done, shiny::stopApp(state$workspace))
    shiny::observeEvent(input$cancel, shiny::stopApp(NULL))
  }

  list(ui = ui, server = server)
}

# Settings of a channel for the axis controls: transform type, its parameter
# (w or cofactor) with a label, top of scale and decades.
channel_settings <- function(workspace, channel) {
  row <- workspace$channels[workspace$channels$channel == channel, , drop = FALSE]
  if (nrow(row) != 1) {
    row <- channel_transform(workspace, channel)$workspace$channels
    row <- row[row$channel == channel, , drop = FALSE]
  }
  type <- row$transform
  list(
    type = type,
    par = switch(type, logicle = row$w, arcsinh = row$cofactor, NA_real_),
    label = switch(type, logicle = "w (linear width)", arcsinh = "Cofactor", ""),
    t = if (is.na(row$t)) 262144 else row$t,
    decades = c(row$decades_neg, row$decades_pos),
    transform = transform_from_row(row, "")
  )
}

# A transform of `type` with its default parameter: logicle with w estimated
# from the pooled events of the channel, arcsinh with cofactor 150.
default_channel_transform <- function(type, t, data, channel, max_events) {
  switch(type,
    logicle = {
      values <- collect_events(data, channel, max_events)[[channel]]
      transform_logicle(t = t, w = estimate_logicle(values, t = t))
    },
    arcsinh = transform_arcsinh(150, t = t),
    linear = linear_transform(t = t)
  )
}
