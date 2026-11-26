#' Plot cells
#'
#' `plot_cells()` draws a classic flow cytometry plot of one or two channels,
#' one panel per sample. With `x` and `y` it is a pseudocolor plot: events are
#' binned on the display scale and coloured by local density, drawn as a single
#' raster image per panel so that plots of millions of events stay small and
#' fast. With `x` only it is a histogram scaled to the mode (% of max).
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
#'   channel transforms are used for the axes.
#' @param population The population to plot: a cell type or a path of gates
#'   such as `"Cells > Live"` (see [get_frequencies()]). `NULL` plots all
#'   events.
#' @param gates Which gates to draw: `TRUE` draws every gate that follows
#'   `population` in the gating tree and uses the plotted channels; `FALSE`
#'   draws none; gate names draw only these.
#' @param labels Whether to label gates with the percentage of the plotted
#'   events inside them (percent of parent). Labels follow the panels: after
#'   `split_plot(by = group)` they show the pooled percentage of each group.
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
#' plot_cells(samples, CD4, Foxp3) |>
#'   split_plot(by = group) |>
#'   adjust_size(30, 30)
#'
#' # Gates following "Cells > Live" on CD4 vs Foxp3, with percentages
#' plot_cells(samples, CD4, Foxp3, gating = gating, population = "Cells > Live")
#' }
#' @export
plot_cells <- function(data, x, y = NULL, gating = NULL, population = NULL, gates = TRUE,
                       labels = TRUE, x_transform = "auto", y_transform = "auto",
                       x_decades = NULL, y_decades = NULL, max_events = Inf, bins = 256,
                       smooth = 1, colors = colors_pseudocolor) {
  data <- check_samples(data)
  x_key <- rlang::as_name(rlang::enquo(x))
  y_quo <- rlang::enquo(y)
  y_key <- if (rlang::quo_is_null(y_quo)) NULL else rlang::as_name(y_quo)
  if (!is.null(gating)) {
    gating <- check_gating(gating)
  }
  if (!(isTRUE(gates) || isFALSE(gates) || is.character(gates))) {
    cli::cli_abort("{.arg gates} must be {.code TRUE}, {.code FALSE} or gate names.")
  }

  x_info <- channel_info(data, x_key)
  y_info <- if (is.null(y_key)) NULL else channel_info(data, y_key)
  parent <- if (is.null(population)) {
    data.frame(gate = character(), negate = logical())
  } else {
    if (is.null(gating)) cli::cli_abort("{.arg population} needs a {.arg gating}.")
    resolve_population(gating, population)$steps
  }
  drawn <- if (is.null(gating)) NULL else gates_for_plot(gating, parent, x_info$name, y_info$name, gates)
  has_gates <- !is.null(drawn) && nrow(drawn) > 0

  ev <- collect_events(
    data, c(x_key, y_key), max_events,
    masks = population_masks(data, gating, population),
    extra = if (has_gates) gate_membership(data, gating, drawn)
  )
  x_tr <- pick_transform(x_transform, x_info, ev[[x_info$name]], gating, drawn %||% gating_empty_drawn(), "x")
  x_limits <- axis_limits(x_tr, x_decades)

  if (is.null(y_key)) {
    plot <- rlang::inject(tidyplots::tidyplot(ev, x = !!rlang::sym(x_info$name))) |>
      add_mode_histogram(bins = bins, smooth = smooth) |>
      tidyplots::adjust_y_axis(limits = c(0, if (has_gates) histogram_gate_top else 105)) |>
      tidyplots::adjust_y_axis_title("% of max")
  } else {
    y_tr <- pick_transform(y_transform, y_info, ev[[y_info$name]], gating, drawn %||% gating_empty_drawn(), "y")
    y_limits <- axis_limits(y_tr, y_decades)
    plot <- rlang::inject(
      tidyplots::tidyplot(ev, x = !!rlang::sym(x_info$name), y = !!rlang::sym(y_info$name))
    ) |>
      add_density_raster(bins = bins, smooth = smooth, colors = colors) |>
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
      labels = labels
    )
  }

  # Titles are set with the title verbs (labs), not adjust_x_axis(title = ),
  # which would put them in the scale and block later adjust_x_axis_title().
  # Room for decade labels at the edges of neighbouring panels.
  plot <- plot + ggplot2::theme(panel.spacing.x = grid::unit(7, "mm"))
  if (nrow(data) > 1 && "sample" %in% names(data)) {
    plot <- tidyplots::split_plot(plot, by = .data$sample)
  }
  plot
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
