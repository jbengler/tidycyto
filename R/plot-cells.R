#' Plot cells
#'
#' `plot_cells()` draws a classic flow cytometry plot of one or two channels.
#' With `x` and `y` it is a pseudocolor plot: events are
#' binned on the display scale and coloured by local density, drawn as a single
#' raster image per panel so that plots of millions of events stay small and
#' fast. With `x` only it is a histogram scaled to the mode (% of max).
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
#' @param gating A gating from [new_gating()]. Its gates are drawn, and its
#'   channel transforms are used for the axes. `NULL` uses the gating attached
#'   to `data` with [set_gating()], if any.
#' @param population The population to plot: a cell type or a path of gates
#'   such as `"Cells > Live"` (see [get_frequencies()]). `NULL` plots all
#'   events. Several populations are stacked, with their name in a
#'   `population` column for `color` or `split_plot()`; gates are then not
#'   drawn.
#' @param color For histograms: a column to colour curves by, such as a
#'   condition, `sample` or `population`. Every colour gets its own curve,
#'   scaled to its own mode, with its samples counting equally. Gate labels
#'   are left out, as one percentage per panel would not match the curves.
#'   Adjust colours with `adjust_colors()`.
#' @param gates Which gates to draw: `TRUE` draws every gate that follows
#'   `population` in the gating tree and uses the plotted channels; `FALSE`
#'   draws none; gate names draw only these.
#' @param labels Whether to label gates with the percentage of the plotted
#'   events inside them (percent of parent). Labels follow the panels: after
#'   `split_plot(by = group)` they show the mean percentage of each group's
#'   samples.
#' @param gate_names Whether to write the gate name with the percentage (above
#'   it).
#' @param x_transform,y_transform Axis transform: `"auto"` (the transform of
#'   a drawn gate, otherwise the channel transform of `gating`, otherwise
#'   logicle with `w` estimated from the data for fluorescence and linear for
#'   scatter and time),
#'   `"logicle"`, `"arcsinh"`, `"linear"`, or a transform object from
#'   [transform_logicle()] or [transform_arcsinh()].
#' @param x_decades,y_decades Trim a biexponential axis to `c(neg, pos)`
#'   decades: the axis runs from `-10^neg` to `10^pos`, see [decades()].
#'   `neg = 0` starts the axis at zero; `NA` keeps the default end. `NULL`
#'   shows the full range.
#' @param max_events Maximum number of events per sample, see [get_cells()].
#' @param bins Number of bins per axis.
#' @param smooth Standard deviation of the Gaussian smoothing of the density,
#'   in bins.
#' @param colors Colours of the density gradient, from low to high density.
#'
#' @returns A tidyplot.
#' @examples
#' \dontrun{
#' samples <- read_fcs("path/to/fcs_files")
#' plot_cells(samples, FSC_A, SSC_A)
#' plot_cells(samples, CD4, Foxp3, y_decades = c(2, 5))
#' plot_cells(samples, CD25)
#'
#' # Histogram overlays
#' plot_cells(samples, CD25, population = "Tregs", color = group)
#' plot_cells(samples, CD25, population = c("Tregs", "Tconv"),
#'            color = population)
#'
#' plot_cells(samples, CD4, Foxp3) |> split_plot(by = sample)
#' plot_cells(samples, CD4, Foxp3) |>
#'   split_plot(by = group) |>
#'   adjust_size(30, 30)
#'
#' # Gates following "Cells > Live" on CD4 vs Foxp3, with percentages
#' plot_cells(samples, CD4, Foxp3, population = "Cells > Live")
#' }
#' @export
plot_cells <- function(data, x, y = NULL, gating = NULL, population = NULL, color = NULL,
                       gates = TRUE, labels = TRUE, gate_names = TRUE, x_transform = "auto",
                       y_transform = "auto", x_decades = NULL, y_decades = NULL, max_events = Inf,
                       bins = 256, smooth = 1, colors = colors_pseudocolor) {
  data <- check_samples(data)
  x_key <- rlang::as_name(rlang::enquo(x))
  y_quo <- rlang::enquo(y)
  y_key <- if (rlang::quo_is_null(y_quo)) NULL else rlang::as_name(y_quo)
  color_quo <- rlang::enquo(color)
  color_key <- if (rlang::quo_is_null(color_quo)) NULL else rlang::as_name(color_quo)
  gating <- resolve_gating(data, gating, required = !is.null(population))
  if (!(isTRUE(gates) || isFALSE(gates) || is.character(gates))) {
    cli::cli_abort("{.arg gates} must be {.code TRUE}, {.code FALSE} or gate names.")
  }
  if (!is.null(color_key) && !is.null(y_key)) {
    cli::cli_abort(c(
      "{.arg color} is only supported for histograms so far.",
      "i" = "Use {.fn split_plot} to compare groups in two-channel plots."
    ))
  }
  if (!is.null(population) && (!is.character(population) || anyNA(population) || anyDuplicated(population))) {
    cli::cli_abort("{.arg population} must be a character vector of different populations.")
  }

  x_info <- channel_info(data, x_key)
  y_info <- if (is.null(y_key)) NULL else channel_info(data, y_key)
  pops <- if (is.null(population)) list() else lapply(population, resolve_population, gating = gating)

  # Gates follow one parent population; with several populations, none.
  drawn <- NULL
  if (!is.null(gating) && length(pops) <= 1) {
    parent <- if (length(pops) == 0) data.frame(gate = character(), negate = logical()) else pops[[1]]$steps
    drawn <- gates_for_plot(gating, parent, x_info$name, y_info$name, gates)
  }
  has_gates <- !is.null(drawn) && nrow(drawn) > 0
  if (has_gates) {
    check_gate_channels(data, gating, drawn$gate)
  }

  collect <- function(p) {
    ev <- collect_events(
      data, c(x_key, y_key), max_events,
      masks = if (is.null(p)) NULL else population_masks(data, gating, p$label),
      extra = if (has_gates) gate_membership(data, gating, drawn),
      weights = TRUE
    )
    if (!is.null(p)) {
      ev$population <- rep(p$label, nrow(ev))
    }
    ev
  }
  ev <- if (length(pops) == 0) collect(NULL) else vctrs::vec_rbind(!!!lapply(pops, collect))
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

  x_tr <- pick_transform(x_transform, x_info, ev[[x_info$name]], gating, drawn %||% gating_empty_drawn(), "x")
  x_limits <- axis_limits(x_tr, x_decades)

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
    y_tr <- pick_transform(y_transform, y_info, ev[[y_info$name]], gating, drawn %||% gating_empty_drawn(), "y")
    y_limits <- axis_limits(y_tr, y_decades)
    plot <- rlang::inject(
      tidyplots::tidyplot(ev, x = !!rlang::sym(x_info$name), y = !!rlang::sym(y_info$name))
    ) |>
      add_density_raster(bins = bins, smooth = smooth, colors = colors, weight = ".weight") |>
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
      plot, data, gating, drawn,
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
  theme_cyto(plot)
}

gating_empty_drawn <- function() {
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
