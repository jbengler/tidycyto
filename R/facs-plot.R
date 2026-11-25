#' FACS plots
#'
#' `facs_plot()` draws a classic flow cytometry plot of one or two channels,
#' one panel per sample. With `x` and `y` it is a pseudocolor plot: events are
#' binned on the display scale and coloured by local density, drawn as a single
#' raster image per panel so that plots of millions of events stay small and
#' fast. With `x` only it is a histogram scaled to the mode (% of max).
#'
#' The result is a plain ggplot object: add layers, scales and themes with `+`,
#' facet by experimental group with [ggplot2::facet_wrap()], or combine plots
#' with tidylayouts. Every metadata column of `data` is available in the plot
#' data.
#'
#' @param data A tibble of samples from [read_fcs()], usually filtered to the
#'   samples you want to show.
#' @param x,y Channels to plot, as names or strings (see [channels()]). Omit
#'   `y` for a histogram.
#' @param x_transform,y_transform Axis transform: `"auto"` (logicle with `w`
#'   estimated from the data for fluorescence, linear for scatter and time),
#'   `"logicle"`, `"arcsinh"`, `"linear"`, or a transform object from
#'   [logicle_transform()] or [arcsinh_transform()].
#' @param max_events Maximum number of events per sample, see [cell_events()].
#' @param bins Number of bins per axis.
#' @param smooth Standard deviation of the Gaussian smoothing of the density,
#'   in bins.
#' @param colors Colours of the density gradient, from low to high density.
#' @param width,height Panel size in mm. `NA` lets the panel fill the
#'   available space.
#' @param fontsize Font size in points.
#'
#' @returns A ggplot object.
#' @examples
#' \dontrun{
#' samples <- read_fcs("path/to/fcs_files")
#' facs_plot(samples, FSC_A, SSC_A)
#' facs_plot(samples, CD4, Foxp3)
#' facs_plot(samples, CD25)
#' }
#' @export
facs_plot <- function(data, x, y = NULL, x_transform = "auto", y_transform = "auto",
                      max_events = Inf, bins = 256, smooth = 1, colors = facs_colors(),
                      width = 40, height = 40, fontsize = 7) {
  data <- check_samples(data)
  x_key <- rlang::as_name(rlang::enquo(x))
  y_quo <- rlang::enquo(y)
  y_key <- if (rlang::quo_is_null(y_quo)) NULL else rlang::as_name(y_quo)

  ev <- collect_events(data, c(x_key, y_key), max_events)
  x_info <- channel_info(data, x_key)
  x_tr <- resolve_transform(x_transform, x_info, ev[[x_info$name]])

  if (is.null(y_key)) {
    plot <- ggplot2::ggplot(ev, ggplot2::aes(x = .data[[x_info$name]])) +
      stat_facs_histogram(bins = bins, smooth = smooth) +
      ggplot2::scale_y_continuous(
        name = "% of max", limits = c(0, 105), breaks = c(0, 50, 100), expand = c(0, 0)
      )
  } else {
    y_info <- channel_info(data, y_key)
    y_tr <- resolve_transform(y_transform, y_info, ev[[y_info$name]])
    plot <- ggplot2::ggplot(ev, ggplot2::aes(x = .data[[x_info$name]], y = .data[[y_info$name]])) +
      stat_facs_density(bins = bins, smooth = smooth) +
      ggplot2::scale_fill_gradientn(colours = colors, na.value = NA, guide = "none") +
      facs_scale("y", y_tr, NULL, y_info$label)
  }

  plot <- plot + facs_scale("x", x_tr, NULL, x_info$label)
  if (nrow(data) > 1 && "sample" %in% names(data)) {
    plot <- plot + ggplot2::facet_wrap(ggplot2::vars(.data$sample))
  }
  plot + theme_facs(fontsize) + facs_panel_size(width, height)
}

#' Default FACS colours
#'
#' The density gradient of pseudocolor plots, from low (blue) to high (red)
#' density, as in FlowJo.
#'
#' @returns A character vector of colours.
#' @export
facs_colors <- function() {
  c("#1F1FD1", "#1C8CF0", "#19D3C5", "#6BE33A", "#F0E21C", "#F7921B", "#E3221B")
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
    logicle = logicle_transform(t = t, w = estimate_logicle(values, t = t)),
    arcsinh = {
      tr <- arcsinh_transform()
      tr$params$t <- t
      tr
    },
    linear = {
      tr <- linear_transform()
      tr$params$t <- t
      tr
    },
    cli::cli_abort(
      "Unknown transform {.val {transform}}; use {.val auto}, {.val logicle}, {.val arcsinh} or {.val linear}.",
      call = call
    )
  )
}

#' FACS plot theme
#'
#' A compact theme for FACS plots matching the tidyplots style: thin lines, a
#' closed panel border, no grid.
#'
#' @param fontsize Font size in points.
#' @returns A ggplot2 theme.
#' @export
theme_facs <- function(fontsize = 7) {
  line <- 0.25
  ggplot2::theme_classic(base_size = fontsize) +
    ggplot2::theme(
      text = ggplot2::element_text(size = fontsize),
      axis.text = ggplot2::element_text(size = fontsize, colour = "black"),
      axis.title = ggplot2::element_text(size = fontsize),
      strip.text = ggplot2::element_text(size = fontsize),
      axis.line = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, colour = "black", linewidth = line),
      axis.ticks = ggplot2::element_line(linewidth = line, colour = "black"),
      axis.minor.ticks.length = ggplot2::rel(0.5),
      strip.background = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(colour = NA)
    )
}

facs_panel_size <- function(width, height) {
  size <- function(v) if (is.null(v) || is.na(v)) NULL else grid::unit(c(v, v), "mm")
  ggplot2::theme(panel.widths = size(width), panel.heights = size(height))
}

# Stats ----------------------------------------------------------------------------------

#' Density and histogram layers for FACS plots
#'
#' The layers behind [facs_plot()]. `stat_facs_density()` bins events on the
#' display scale and colours occupied bins by smoothed density (raster).
#' `stat_facs_histogram()` draws a histogram scaled to the mode.
#'
#' @param mapping,data,geom,position,na.rm,show.legend,inherit.aes,... See
#'   [ggplot2::layer()].
#' @param bins Number of bins per axis.
#' @param smooth Standard deviation of the Gaussian smoothing, in bins.
#' @returns A ggplot2 layer.
#' @export
stat_facs_density <- function(mapping = NULL, data = NULL, geom = "raster", position = "identity",
                              ..., bins = 256, smooth = 1, na.rm = TRUE, show.legend = NA,
                              inherit.aes = TRUE) {
  ggplot2::layer(
    stat = StatFacsDensity, data = data, mapping = mapping, geom = geom, position = position,
    show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(bins = bins, smooth = smooth, na.rm = na.rm, ...)
  )
}

#' @rdname stat_facs_density
#' @export
stat_facs_histogram <- function(mapping = NULL, data = NULL, geom = "area", position = "identity",
                                ..., bins = 256, smooth = 1, na.rm = TRUE, show.legend = NA,
                                inherit.aes = TRUE) {
  dots <- list(...)
  params <- utils::modifyList(
    list(fill = "grey80", colour = "black", linewidth = 0.25),
    dots
  )
  ggplot2::layer(
    stat = StatFacsHistogram, data = data, mapping = mapping, geom = geom, position = position,
    show.legend = show.legend, inherit.aes = inherit.aes,
    params = c(list(bins = bins, smooth = smooth, na.rm = na.rm), params)
  )
}

bin_index <- function(v, range, bins) {
  i <- floor((v - range[1]) / diff(range) * bins) + 1
  pmin(pmax(i, 1), bins)
}

smoothing_kernel <- function(bins, sd) {
  if (sd <= 0) {
    return(diag(bins))
  }
  k <- stats::dnorm(outer(seq_len(bins), seq_len(bins), `-`), sd = sd)
  k[abs(outer(seq_len(bins), seq_len(bins), `-`)) > 4 * sd] <- 0
  k
}

#' @rdname stat_facs_density
#' @format NULL
#' @usage NULL
#' @export
StatFacsDensity <- ggplot2::ggproto("StatFacsDensity", ggplot2::Stat,
  required_aes = c("x", "y"),
  default_aes = ggplot2::aes(fill = ggplot2::after_stat(density)),
  compute_group = function(data, scales, bins = 256, smooth = 1) {
    xr <- scales$x$dimension()
    yr <- scales$y$dimension()
    ok <- is.finite(data$x) & is.finite(data$y)
    ix <- bin_index(data$x[ok], xr, bins)
    iy <- bin_index(data$y[ok], yr, bins)
    counts <- matrix(tabulate(ix + (iy - 1L) * bins, bins * bins), bins, bins)
    k <- smoothing_kernel(bins, smooth)
    dens <- k %*% counts %*% t(k)
    dens <- log1p(dens) / log1p(max(dens, 1e-12))
    dens[counts == 0] <- NA
    dx <- diff(xr) / bins
    dy <- diff(yr) / bins
    data.frame(
      x = rep(xr[1] + (seq_len(bins) - 0.5) * dx, times = bins),
      y = rep(yr[1] + (seq_len(bins) - 0.5) * dy, each = bins),
      count = as.vector(counts),
      density = as.vector(dens)
    )
  }
)

#' @rdname stat_facs_density
#' @format NULL
#' @usage NULL
#' @export
StatFacsHistogram <- ggplot2::ggproto("StatFacsHistogram", ggplot2::Stat,
  required_aes = "x",
  compute_group = function(data, scales, bins = 256, smooth = 1) {
    xr <- scales$x$dimension()
    x <- data$x[is.finite(data$x)]
    counts <- tabulate(bin_index(x, xr, bins), bins)
    if (smooth > 0) {
      counts <- as.vector(smoothing_kernel(bins, smooth) %*% counts)
    }
    dx <- diff(xr) / bins
    data.frame(
      x = xr[1] + (seq_len(bins) - 0.5) * dx,
      y = 100 * counts / max(counts, 1e-12),
      count = counts
    )
  }
)
