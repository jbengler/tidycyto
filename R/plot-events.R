#' Plot events
#'
#' `plot_events()` draws a classic flow cytometry plot of one or two channels.
#' With `x` and `y` it is a pseudocolor plot: events are
#' binned on the display scale and coloured by local density, drawn as a single
#' raster image per panel so that plots of millions of events stay small and
#' fast. With `x` only it is a histogram scaled to the mode (% of max).
#'
#' The panel's strip names the sample, or says how many samples are pooled
#' ("All samples (n = 12)"); `split_plot()` replaces it with the strips of the
#' samples or groups shown. Metadata columns used for `split_plot()` or
#' `color` show how many samples each value merges ("control (n = 5)").
#'
#' All samples in `data` are pooled into one panel, and every sample counts
#' equally: each event is weighted by 1 / (events of its sample). Gate labels
#' are then the mean of the samples' percentages. Split the plot with
#' `split_plot()`, for example `split_plot(by = sample)` for one panel per
#' sample or `split_plot(by = condition)` for one pooled panel per condition;
#' every panel pools its own samples in the same way.
#'
#' The result is a tidyplot, so it is adjusted with the tidyplots verbs:
#' `adjust_size()`, `adjust_font()`, `adjust_x_axis()` (also to change the
#' transform or the limits, see [decades()]), `adjust_x_axis_title()`,
#' `split_plot()`, `save_plot()` and so on. Every metadata column of `data` is
#' available for `split_plot()`.
#'
#' @param data A tibble of samples from [read_fcs()], usually filtered to the
#'   samples you want to show.
#' @param x,y Channels to plot, as names or strings (see [get_channels()]). Omit
#'   `y` for a histogram.
#' @param workspace A workspace from [new_workspace()]. Its gates are drawn, and its
#'   channel transforms are used for the axes. `NULL` uses the workspace attached
#'   to `data` with [set_workspace()], if any.
#' @param population The population to plot: a population name or a path of gates
#'   such as `"Cells > Live"` (see [get_frequencies()]). `NULL` plots all
#'   events. Several populations are stacked, with their name in a
#'   `population` column for `color` or `split_plot()`; gates are then not
#'   drawn.
#' @param color A column to colour by, such as a condition, `sample` or
#'   `population`: one histogram curve per colour, scaled to its own mode, or,
#'   with `style = "contour"`, one set of contours per colour. Each colour's
#'   samples count equally. Gate labels are left out, as one percentage per
#'   panel would not match the colours. Adjust colours with `adjust_colors()`.
#' @param gates Which gates to draw: `TRUE` draws every gate that follows
#'   `population` in the gating tree and uses the plotted channels; `FALSE`
#'   draws none; gate names draw only these. Gates are orange-red lines on a
#'   semi-transparent white halo, so they stand out on dark and light parts
#'   of the plot alike.
#' @param labels Whether to label gates with the percentage of the plotted
#'   events inside them (percent of parent). Labels follow the panels: after
#'   `split_plot(by = group)` they show the mean percentage of each group's
#'   samples.
#' @param gate_names Whether to write the gate name with the percentage (above
#'   it).
#' @param x_transform,y_transform Axis transform: `"auto"` (the channel's
#'   transform in `workspace`, see [adjust_channel()], otherwise that of a drawn
#'   gate, otherwise logicle with `w` estimated from the data for fluorescence
#'   and linear for scatter and time),
#'   `"logicle"`, `"arcsinh"`, `"linear"`, or a transform object from
#'   [transform_logicle()] or [transform_arcsinh()].
#' @param x_decades,y_decades Trim a biexponential axis to `c(neg, pos)`
#'   decades: the axis runs from `-10^neg` to `10^pos`, see [decades()].
#'   `neg = 0` starts the axis at zero; `NA` keeps the default end. `NULL`
#'   uses the channel's range in the workspace (see [adjust_channel()]), or the
#'   full range.
#' @param max_events Maximum number of events per sample, see [get_events()].
#' @param bins Number of bins per axis.
#' @param smooth Standard deviation of the Gaussian smoothing of the density,
#'   in bins.
#' @param style How two-channel plots show the events:
#'   * `"viridis"` (default) and `"magma"`: pseudocolor density in
#'     perceptually uniform colours that also work for colour-vision
#'     deficiency and in greyscale.
#'   * `"greys"`: pseudocolor density from light grey to near-black.
#'   * `"contour"`: probability contours, each line enclosing a further 5% of
#'     the events, with the events outside the outermost line as dots. With
#'     `color`, contours per group.
#'   * `"flowjo"`: pseudocolor density in the familiar FlowJo colours.
#' @param colors Custom colours of the density gradient, from low to high
#'   density, instead of those of `style`.
#'
#' @returns A tidyplot.
#' @examples
#' \dontrun{
#' samples <- read_fcs("path/to/fcs_files")
#' plot_events(samples, FSC_A, SSC_A)
#' plot_events(samples, CD4, Foxp3, y_decades = c(2, 5))
#' plot_events(samples, CD25)
#'
#' # Histogram overlays
#' plot_events(samples, CD25, population = "Tregs", color = group)
#' plot_events(samples, CD25, population = c("Tregs", "Tconv"),
#'            color = population)
#'
#' plot_events(samples, CD4, Foxp3) |> split_plot(by = sample)
#' plot_events(samples, CD4, Foxp3) |>
#'   split_plot(by = group) |>
#'   adjust_size(30, 30)
#'
#' # Gates following "Cells > Live" on CD4 vs Foxp3, with percentages
#' plot_events(samples, CD4, Foxp3, population = "Cells > Live")
#' }
#' @export
plot_events <- function(data, x, y = NULL, workspace = NULL, population = NULL, color = NULL,
                       gates = TRUE, labels = TRUE, gate_names = TRUE, x_transform = "auto",
                       y_transform = "auto", x_decades = NULL, y_decades = NULL, max_events = Inf,
                       bins = 256, smooth = 1, style = "viridis", colors = NULL) {
  data <- check_samples(data)
  style <- rlang::arg_match(style, event_styles)
  x_key <- rlang::as_name(rlang::enquo(x))
  y_quo <- rlang::enquo(y)
  y_key <- if (rlang::quo_is_null(y_quo)) NULL else rlang::as_name(y_quo)
  color_quo <- rlang::enquo(color)
  color_key <- if (rlang::quo_is_null(color_quo)) NULL else rlang::as_name(color_quo)
  if (identical(x_key, y_key)) {
    cli::cli_abort(c(
      "{.arg x} and {.arg y} must be different channels, not {.field {x_key}} twice.",
      "i" = "For a histogram of {.field {x_key}}, leave out {.arg y}."
    ))
  }
  workspace <- resolve_workspace(data, workspace, required = !is.null(population))
  data <- compensate(data, workspace)
  if (!(isTRUE(gates) || isFALSE(gates) || is.character(gates))) {
    cli::cli_abort("{.arg gates} must be {.code TRUE}, {.code FALSE} or gate names.")
  }
  if (!is.null(color_key) && !is.null(y_key) && style != "contour") {
    cli::cli_abort(c(
      "{.arg color} in two-channel plots needs {.code style = \"contour\"}: coloured densities would mix.",
      "i" = "Or compare groups side by side with {.fn split_plot}."
    ))
  }
  if (!is.null(population) && (!is.character(population) || anyNA(population) || anyDuplicated(population))) {
    cli::cli_abort("{.arg population} must be a character vector of different populations.")
  }

  x_info <- channel_info(data, x_key)
  y_info <- if (is.null(y_key)) NULL else channel_info(data, y_key)
  pops <- if (is.null(population)) list() else lapply(population, resolve_population, workspace = workspace)
  title <- pooled_title(data)
  # Group columns state how many samples they merge, in split_plot() strips
  # and colour legends: "control (n = 5)".
  data <- with_sample_counts(data)

  # Gates follow one parent population; with several populations, none.
  drawn <- NULL
  if (!is.null(workspace) && length(pops) <= 1) {
    parent <- if (length(pops) == 0) data.frame(gate = character(), negate = logical()) else pops[[1]]$steps
    drawn <- gates_for_plot(workspace, parent, x_info$name, y_info$name, gates)
  }
  has_gates <- !is.null(drawn) && nrow(drawn) > 0
  if (has_gates) {
    check_gate_channels(data, workspace, drawn$gate)
  }

  collect <- function(p) {
    ev <- collect_events(
      data, c(x_key, y_key), max_events,
      masks = if (is.null(p)) NULL else population_masks(data, workspace, p$label),
      extra = if (has_gates) gate_membership(data, workspace, drawn),
      weights = TRUE
    )
    if (!is.null(p)) {
      ev$population <- rep(p$label, nrow(ev))
    }
    ev
  }
  ev <- if (length(pops) == 0) collect(NULL) else vctrs::vec_rbind(!!!lapply(pops, collect))
  # The pooled samples are named in a facet strip, not a title: split_plot()
  # replaces it with the strips of the samples or groups shown.
  ev$.pooled <- rep(title, nrow(ev))
  if (length(pops) > 1) {
    ev$population <- factor(ev$population, levels = vapply(pops, `[[`, character(1), "label"))
  }

  if (!is.null(color_key)) {
    if (!color_key %in% names(ev)) {
      cli::cli_abort(c(
        "Can't find column {.field {color_key}} to colour by.",
        "i" = "Use a column of {.arg data}, or {.field population} with populations."
      ))
    }
    # Curves need groups: colour by a discrete variable.
    if (!is.character(ev[[color_key]]) && !is.factor(ev[[color_key]])) {
      ev[[color_key]] <- factor(ev[[color_key]])
    }
    # One percentage per panel wouldn't match several curves.
    labels <- FALSE
  }

  x_tr <- pick_transform(x_transform, x_info, ev[[x_info$name]], workspace, drawn %||% workspace_empty_drawn(), "x")
  x_limits <- axis_limits(x_tr, x_decades %||% channel_decades(workspace, x_info$name))

  if (is.null(y_key)) {
    plot <- if (is.null(color_key)) {
      rlang::inject(tidyplots::tidyplot(ev, x = !!rlang::sym(x_info$name)))
    } else {
      rlang::inject(tidyplots::tidyplot(ev, x = !!rlang::sym(x_info$name), color = !!rlang::sym(color_key)))
    }
    plot <- plot |>
      add_mode_histogram(bins = bins, smooth = smooth, weight = ".weight", colored = !is.null(color_key)) |>
      tidyplots::adjust_y_axis(limits = c(0, if (has_gates) histogram_gate_top else 105)) |>
      tidyplots::adjust_y_axis_title("% of max")
  } else {
    y_tr <- pick_transform(y_transform, y_info, ev[[y_info$name]], workspace, drawn %||% workspace_empty_drawn(), "y")
    y_limits <- axis_limits(y_tr, y_decades %||% channel_decades(workspace, y_info$name))
    plot <- if (is.null(color_key)) {
      rlang::inject(tidyplots::tidyplot(ev, x = !!rlang::sym(x_info$name), y = !!rlang::sym(y_info$name)))
    } else {
      rlang::inject(tidyplots::tidyplot(
        ev, x = !!rlang::sym(x_info$name), y = !!rlang::sym(y_info$name), color = !!rlang::sym(color_key)
      ))
    }
    plot <- if (style == "contour") {
      add_probability_contours(plot, weight = ".weight", colored = !is.null(color_key))
    } else {
      add_density_raster(plot, bins = bins, smooth = smooth, colors = colors %||% style_colors(style), weight = ".weight")
    }
    plot <- plot |>
      tidyplots::adjust_y_axis(transform = axis_transform(y_tr, "y"), limits = y_limits) |>
      tidyplots::adjust_y_axis_title(y_info$label)
    plot <- add_minor_ticks(plot, "y", y_tr)
  }

  plot <- plot |>
    tidyplots::adjust_x_axis(transform = axis_transform(x_tr, "x"), limits = x_limits) |>
    tidyplots::adjust_x_axis_title(x_info$label)
  plot <- add_minor_ticks(plot, "x", x_tr)

  if (is.null(y_key)) {
    # tidyplots' adjust_y_axis() leaves a y computed by a stat alone, so the
    # histogram's y scale is set directly.
    plot <- suppressMessages(
      plot + ggplot2::scale_y_continuous(breaks = c(0, 50, 100), expand = c(0, 0))
    )
  }

  if (has_gates) {
    plot <- add_gate_layers(
      plot, data, workspace, drawn,
      x_tr = x_tr,
      y_tr = if (is.null(y_key)) linear_transform() else y_tr,
      x_limits = x_limits,
      y_limits = if (is.null(y_key)) c(0, histogram_gate_top) else y_limits,
      labels = labels,
      gate_names = gate_names
    )
  }

  # Titles are set with the title verbs (labs), not adjust_x_axis(title = ),
  # which would put them in the scale and block later adjust_x_axis_title().
  plot <- plot + ggplot2::facet_wrap(ggplot2::vars(.data$.pooled))
  theme_cyto(plot)
}

# Strip of an unsplit plot: the sample, or how many samples are pooled.
pooled_title <- function(data) {
  if (nrow(data) == 1) {
    return(sample_names(data)[1] %|% "1 sample")
  }
  sprintf("All samples (n = %d)", nrow(data))
}

`%|%` <- function(x, y) if (is.na(x)) y else x

# Metadata columns whose values each cover several samples become factors
# labelled with the number of samples: "control (n = 5)". Columns with one
# value per sample (sample names, file paths) are left alone.
with_sample_counts <- function(data) {
  columns <- setdiff(names(data), c("events", "sample", "filepath"))
  for (col in columns) {
    v <- data[[col]]
    if (!is.atomic(v) || anyNA(v)) {
      next
    }
    key <- as.character(v)
    counts <- table(key)
    if (all(counts == 1)) {
      next
    }
    levels <- if (is.factor(v)) levels(v) else as.character(sort(unique(v)))
    levels <- levels[levels %in% names(counts)]
    data[[col]] <- factor(key, levels = levels, labels = paste0(levels, " (n = ", counts[levels], ")"))
  }
  data
}

workspace_empty_drawn <- function() {
  g <- empty_gates()
  g$swapped <- logical()
  g
}

# Minor ticks on biexponential axes. Set with guides(), which survives
# adjust_x_axis() rebuilding the scale.
add_minor_ticks <- function(plot, axis, transform) {
  if (identical(transform$params$type, "linear")) {
    return(plot)
  }
  guide <- ggplot2::guide_axis(minor.ticks = TRUE)
  plot + if (axis == "x") ggplot2::guides(x = guide) else ggplot2::guides(y = guide)
}

resolve_transform <- function(transform, info, values, call = rlang::caller_env()) {
  if (is.list(transform) && !is.null(transform$params)) {
    return(transform)
  }
  if (!is.character(transform) || length(transform) != 1) {
    cli::cli_abort(
      "Transform must be {.val auto}, {.val logicle}, {.val arcsinh}, {.val linear} or a transform object.",
      call = call
    )
  }
  t <- if (is.finite(info$range) && info$range > 0) info$range else 262144
  if (transform == "auto") {
    transform <- if (info$type == "fluorescence") "logicle" else "linear"
  }
  switch(transform,
    logicle = transform_logicle(t = t, w = estimate_logicle(values, t = t)),
    arcsinh = transform_arcsinh(t = t),
    linear = linear_transform(t = t),
    cli::cli_abort(
      "Unknown transform {.val {transform}}; use {.val auto}, {.val logicle}, {.val arcsinh} or {.val linear}.",
      call = call
    )
  )
}

# Default display range of a transform, optionally trimmed to decades
# c(neg, pos); NA keeps the default end.
axis_limits <- function(transform, decades = NULL, call = rlang::caller_env()) {
  p <- transform$params
  limits <- switch(p$type,
    logicle = c(transform$inverse(0), p$t),
    arcsinh = c(-10 * p$cofactor, p$t),
    linear = c(0, p$t)
  )
  if (is.null(decades)) {
    return(limits)
  }
  if (p$type == "linear") {
    cli::cli_abort("Decades only apply to logicle and arcsinh axes, not to linear ones.", call = call)
  }
  ok <- is.numeric(decades) && length(decades) == 2 &&
    all(is.na(decades) | (decades >= 0 & decades == round(decades))) &&
    !isTRUE(decades[2] == 0)
  if (!ok) {
    cli::cli_abort(
      c(
        "Decades must be {.code c(neg, pos)}: two whole numbers of at least 0, or {.code NA}.",
        "i" = "For example {.code c(2, 5)} shows {.code -10^2} to {.code 10^5}."
      ),
      call = call
    )
  }
  if (!is.na(decades[1])) {
    limits[1] <- if (decades[1] == 0) 0 else -10^decades[1]
  }
  if (!is.na(decades[2])) {
    limits[2] <- 10^decades[2]
  }
  limits
}

# Styles of two-channel plots, in the order they are offered.
event_styles <- c("viridis", "magma", "greys", "contour", "flowjo")

style_colors <- function(style) {
  scheme <- function(name) {
    as.character(unclass(get(paste0("colors_continuous_", name), envir = asNamespace("tidyplots"))))
  }
  switch(style,
    viridis = scheme("viridis"),
    magma = scheme("magma"),
    flowjo = colors_pseudocolor,
    greys = c("#D4D4D4", "#1A1A1A")
  )
}
