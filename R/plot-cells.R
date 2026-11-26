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
#' @param x_transform,y_transform Axis transform: `"auto"` (logicle with `w`
#'   estimated from the data for fluorescence, linear for scatter and time),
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
#' }
#' @export
plot_cells <- function(data, x, y = NULL, x_transform = "auto", y_transform = "auto",
                       x_decades = NULL, y_decades = NULL, max_events = Inf, bins = 256,
                       smooth = 1, colors = colors_pseudocolor) {
  data <- check_samples(data)
  x_key <- rlang::as_name(rlang::enquo(x))
  y_quo <- rlang::enquo(y)
  y_key <- if (rlang::quo_is_null(y_quo)) NULL else rlang::as_name(y_quo)

  ev <- collect_events(data, c(x_key, y_key), max_events)
  x_info <- channel_info(data, x_key)
  x_tr <- resolve_transform(x_transform, x_info, ev[[x_info$name]])
  x_limits <- axis_limits(x_tr, x_decades)

  if (is.null(y_key)) {
    plot <- rlang::inject(tidyplots::tidyplot(ev, x = !!rlang::sym(x_info$name))) |>
      add_mode_histogram(bins = bins, smooth = smooth) |>
      tidyplots::adjust_y_axis(limits = c(0, 105)) |>
      tidyplots::adjust_y_axis_title("% of max")
  } else {
    y_info <- channel_info(data, y_key)
    y_tr <- resolve_transform(y_transform, y_info, ev[[y_info$name]])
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

  # Titles are set with the title verbs (labs), not adjust_x_axis(title = ),
  # which would put them in the scale and block later adjust_x_axis_title().
  # Room for decade labels at the edges of neighbouring panels.
  plot <- plot + ggplot2::theme(panel.spacing.x = grid::unit(7, "mm"))
  if (nrow(data) > 1 && "sample" %in% names(data)) {
    plot <- tidyplots::split_plot(plot, by = .data$sample)
  }
  plot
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
