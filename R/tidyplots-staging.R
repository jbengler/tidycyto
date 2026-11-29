# Staging area for tidyplots ---------------------------------------------------------
#
# Everything in this file is generic plotting code that will move to tidyplots
# once the tidycyto API is settled. Each object is marked with
#   # TIDYPLOTS: move to tidyplots (<target file>)
# Nothing here may depend on tidycyto's data model (FCS files, events, gates).
#
# Open changes needed in tidyplots itself:
# - adjust_colors() should recolour a continuous fill that comes from a layer
#   (the density raster); today it assumes the plot-level `.single_color` fill.
# - adjust_x_axis()/adjust_y_axis() don't set `guide_axis(minor.ticks = TRUE)`;
#   plot_events() adds it with guides(), which survives axis rebuilds.
# - adjust_y_axis() does nothing when y is computed by a stat (histograms), as
#   is_continuous() only looks at mapped data; plot_events() sets that scale
#   with ggplot2 directly.
# - adjust_font() should also set theme(geom = element_geom(fontsize =
#   fontsize)), so text layers that use from_theme(fontsize), such as
#   tidycyto's gate labels, follow it; theme_cyto() does this already.
# - A title given to adjust_x_axis(title = ) lives in the scale and overrides
#   a later adjust_x_axis_title(); plot_events() uses the title verbs only.

# Biexponential transforms ------------------------------------------------------------

# TIDYPLOTS: move to tidyplots (R/transforms.R)
#' Logicle and arcsinh transforms
#'
#' Biexponential transforms for fluorescence data: linear around zero, so
#' compensated negative values are displayed, and logarithmic for large values.
#' The transform objects carry their own decade breaks, minor ticks and labels,
#' so they work with any tidyplots axis verb:
#' `adjust_x_axis(transform = transform_logicle(w = 1))`.
#'
#' * `transform_logicle()` is the logicle transform of Parks, Roederer and
#'   Moore (2006), as implemented in FlowJo and FACSDiva ("biexponential").
#' * `transform_arcsinh()` is `asinh(x / cofactor)`, common in mass and
#'   spectral cytometry.
#' * `transform_linear()` leaves values as they are (scatter and time
#'   channels); `t` is the top of its scale.
#'
#' @param t Top of scale: the largest data value, usually the channel range
#'   (for example 262144 for BD instruments).
#' @param w Width of the linear region around zero, in decades. Larger values
#'   compress the negative and low events into a wider linear region. See
#'   [estimate_logicle()].
#' @param m Total width of the display in decades.
#' @param a Additional negative decades.
#' @param cofactor Value divided by before `asinh()`; the scale is roughly
#'   linear below the cofactor.
#'
#' @returns A transformation object (see [scales::new_transform()]) with
#'   the parameters in `$params`.
#' @references Parks DR, Roederer M, Moore WA (2006). A new "Logicle" display
#'   method avoids deceptive effects of logarithmic scaling for low signals and
#'   compensated data. *Cytometry A* 69(6):541-551.
#'
#'   Moore WA, Parks DR (2012). Update for the logicle data scale including
#'   operational code implementations. *Cytometry A* 81(4):273-277.
#' @examples
#' tr <- transform_logicle(w = 0.5)
#' tr$transform(c(-100, 0, 100, 1e4, 262144))
#' @export
transform_logicle <- function(t = 262144, w = 0.5, m = 4.5, a = 0) {
  logicle_params(t, w, m, a)
  build_transform(list(type = "logicle", t = t, w = w, m = m, a = a))
}

# TIDYPLOTS: move to tidyplots (R/transforms.R)
#' @rdname transform_logicle
#' @export
transform_arcsinh <- function(cofactor = 150, t = 262144) {
  check_positive(cofactor)
  check_positive(t)
  build_transform(list(type = "arcsinh", cofactor = cofactor, t = t))
}

# TIDYPLOTS: move to tidyplots (R/transforms.R)
# A transform object from its parameters. `label_gap` is the minimum distance
# between decade labels as a fraction of the axis: horizontal labels are wider
# than they are tall, so x axes need more room (see axis_transform()).
build_transform <- function(params, label_gap = 0.08) {
  if (params$type == "linear") {
    tr <- scales::new_transform(
      name = "linear",
      transform = identity,
      inverse = identity,
      breaks = scales::breaks_extended(n = 4),
      format = linear_labels
    )
    tr$params <- params
    return(tr)
  }
  if (params$type == "logicle") {
    p <- logicle_params(params$t, params$w, params$m, params$a)
    forward <- function(x) logicle_forward(x, p)
    inverse <- function(x) logicle_inverse(x, p)
  } else {
    cofactor <- params$cofactor
    forward <- function(x) asinh(x / cofactor)
    inverse <- function(x) sinh(x) * cofactor
  }
  tr <- scales::new_transform(
    name = params$type,
    transform = forward,
    inverse = inverse,
    breaks = function(limits) decade_breaks(limits, forward, label_gap),
    minor_breaks = function(b, limits, n) {
      forward(decade_minor_breaks(inverse(limits), forward, label_gap))
    },
    format = decade_labels
  )
  tr$params <- params
  tr
}

# The same transform with label spacing for the x or y axis.
axis_transform <- function(transform, axis) {
  build_transform(transform$params, label_gap = if (axis == "x") 0.1 else 0.06)
}

linear_transform <- function(t = 262144) {
  build_transform(list(type = "linear", t = t))
}

#' @rdname transform_logicle
#' @export
transform_linear <- function(t = 262144) {
  check_positive(t)
  linear_transform(t)
}

# TIDYPLOTS: move to tidyplots (R/transforms.R)
#' Estimate logicle parameters
#'
#' Estimates the width of the linear region `w` from the negative events of a
#' channel, following Parks et al. (2006): the 5th percentile of the negative
#' values sets how much room the negative spread needs.
#'
#' @param x Numeric vector of compensated values of one channel.
#' @inheritParams transform_logicle
#' @returns The estimated `w`.
#' @examples
#' x <- c(rnorm(1000, 0, 50), rlnorm(1000, 8, 1))
#' estimate_logicle(x)
#' @export
estimate_logicle <- function(x, t = 262144, m = 4.5) {
  neg <- x[is.finite(x) & x < 0]
  if (length(neg) < 10) {
    return(0.5)
  }
  r <- stats::quantile(neg, 0.05, names = FALSE)
  w <- (m - log10(t / abs(r))) / 2
  round(min(max(w, 0), m / 2 - 0.1), 3)
}

# TIDYPLOTS: move to tidyplots (R/transforms.R)
logicle_params <- function(t, w, m, a, call = rlang::caller_env()) {
  check_positive(t, call = call)
  check_positive(m, call = call)
  if (!is.numeric(w) || length(w) != 1 || is.na(w) || w < 0 || 2 * w > m) {
    cli::cli_abort("{.arg w} must be a single number between 0 and {.code m / 2}.", call = call)
  }
  if (!is.numeric(a) || length(a) != 1 || is.na(a) || a < 0) {
    cli::cli_abort("{.arg a} must be a single number of at least 0.", call = call)
  }
  w_ <- w / (m + a)
  x2 <- a / (m + a)
  x1 <- x2 + w_
  x0 <- x2 + 2 * w_
  b <- (m + a) * log(10)
  d <- if (w_ == 0) {
    b
  } else {
    stats::uniroot(
      function(d) 2 * (log(d) - log(b)) + w_ * (d + b),
      lower = 1e-12, upper = b, tol = 1e-14
    )$root
  }
  c_a <- exp(x0 * (b + d))
  mf_a <- exp(b * x1) - c_a / exp(d * x1)
  a_ <- t / ((exp(b) - mf_a) - c_a / exp(d))
  p <- list(t = t, a = a_, b = b, c = c_a * a_, d = d, f = -mf_a * a_, x1 = x1)

  # Lookup grid on the positive branch for starting values of the inverse.
  grid <- seq(x1, 1.2, length.out = 2048)
  p$grid <- grid
  p$grid_values <- logicle_branch(grid, p)
  p
}

logicle_branch <- function(x, p) {
  p$a * exp(p$b * x) - p$c * exp(-p$d * x) + p$f
}

# Display position (0..1 for values between the bottom of scale and t) -> value.
logicle_inverse <- function(x, p) {
  neg <- !is.na(x) & x < p$x1
  xx <- ifelse(neg, 2 * p$x1 - x, x)
  v <- logicle_branch(xx, p)
  ifelse(neg, -v, v)
}

# Value -> display position, solving the biexponential with Newton steps.
logicle_forward <- function(v, p) {
  out <- rep(NA_real_, length(v))
  ok <- is.finite(v)
  y <- abs(v[ok])
  x <- stats::approx(p$grid_values, p$grid, y, rule = 2)$y
  high <- y > max(p$grid_values)
  x[high] <- log((y[high] - p$f) / p$a) / p$b
  for (iter in 1:50) {
    fx <- logicle_branch(x, p) - y
    dfx <- p$a * p$b * exp(p$b * x) + p$c * p$d * exp(-p$d * x)
    step <- fx / dfx
    x <- x - step
    if (all(abs(step) < 1e-12)) break
  }
  x <- ifelse(v[ok] < 0, 2 * p$x1 - x, x)
  out[ok] <- x
  out[!ok & !is.na(v)] <- ifelse(v[!ok & !is.na(v)] > 0, Inf, -Inf)
  out
}

# TIDYPLOTS: move to tidyplots (R/transforms.R)
# Major breaks at 0 and +-10^k inside `limits`, dropping decades that would be
# crowded near zero: closer than `gap` (a fraction of the axis) to 0 or each
# other.
decade_breaks <- function(limits, forward, gap = 0.08) {
  limits <- range(limits, na.rm = TRUE)
  top <- floor(log10(max(abs(limits), 10)))
  decades <- 10^(seq_len(top))
  candidates <- sort(c(-rev(decades), 0, decades))
  candidates <- candidates[candidates >= limits[1] & candidates <= limits[2]]
  pos <- forward(candidates)
  span <- diff(range(forward(limits)))
  keep <- logical(length(candidates))
  zero <- which(candidates == 0)
  keep[zero] <- TRUE
  last <- if (length(zero)) pos[zero] else -Inf
  for (i in which(candidates > 0)) {
    if (pos[i] - last >= gap * span) {
      keep[i] <- TRUE
      last <- pos[i]
    }
  }
  last <- if (length(zero)) pos[zero] else Inf
  for (i in rev(which(candidates < 0))) {
    if (last - pos[i] >= gap * span) {
      keep[i] <- TRUE
      last <- pos[i]
    }
  }
  candidates[keep]
}

# TIDYPLOTS: move to tidyplots (R/transforms.R)
# Minor ticks at 2..9 x 10^k, only in decades whose lower bound is a labelled
# major break, so the crowded linear region around zero stays clean.
decade_minor_breaks <- function(limits, forward, gap = 0.08) {
  limits <- range(limits, na.rm = TRUE)
  major <- decade_breaks(limits, forward, gap)
  major <- major[major != 0]
  minor <- sort(unlist(lapply(major, function(b) b * 2:9)))
  minor[minor >= limits[1] & minor <= limits[2]]
}

# TIDYPLOTS: move to tidyplots (R/transforms.R)
decade_labels <- function(x) {
  labels <- lapply(x, function(v) {
    if (is.na(v)) {
      return("")
    }
    if (abs(v) < 1e-6) {
      return(quote(0))
    }
    k <- round(log10(abs(v)))
    if (abs(abs(v) - 10^k) > 1e-6 * abs(v)) {
      return(format(v, big.mark = ",", scientific = FALSE, trim = TRUE))
    }
    if (v > 0) bquote(10^.(k)) else bquote(-10^.(k))
  })
  as.expression(labels)
}

# TIDYPLOTS: move to tidyplots (R/transforms.R)
# Scatter values are large; label them in thousands (50K, 100K, ...).
linear_labels <- function(x) {
  vapply(x, function(v) {
    if (is.na(v)) {
      ""
    } else if (abs(v) >= 1000) {
      paste0(format(v / 1000, trim = TRUE, scientific = FALSE), "K")
    } else {
      format(v, trim = TRUE, scientific = FALSE)
    }
  }, character(1))
}

# TIDYPLOTS: move to tidyplots (R/transforms.R)
#' Axis limits in decades
#'
#' Limits for a biexponential axis, from `-10^neg` to `10^pos`, to trim white
#' space: `adjust_x_axis(limits = decades(2, 5))`. Only the limits change, not
#' the transform, so events (and gates) stay where they are.
#'
#' @param neg Negative decades: the axis starts at `-10^neg`. `0` starts it
#'   at zero.
#' @param pos Positive decades: the axis ends at `10^pos`.
#' @returns A numeric vector of length 2.
#' @examples
#' decades(2, 5)
#' decades(0, 4)
#' @export
decades <- function(neg, pos) {
  check_decade(neg)
  check_decade(pos)
  if (pos == 0) {
    cli::cli_abort("{.arg pos} must be at least 1.")
  }
  c(if (neg == 0) 0 else -10^neg, 10^pos)
}

check_decade <- function(x, arg = rlang::caller_arg(x), call = rlang::caller_env()) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < 0 || x != round(x)) {
    cli::cli_abort("{.arg {arg}} must be a single whole number of at least 0.", call = call)
  }
}

# Density raster ----------------------------------------------------------------------

# TIDYPLOTS: move to tidyplots (R/colors.R)
#' Pseudocolor colours
#'
#' The default density gradient of [plot_events()], from low (blue) to high
#' (red) density, as in FlowJo.
#'
#' @format A character vector of colours.
#' @export
colors_pseudocolor <- c("#1F1FD1", "#1C8CF0", "#19D3C5", "#6BE33A", "#F0E21C", "#F7921B", "#E3221B")

# TIDYPLOTS: move to tidyplots (R/add-density.R) as an exported add_*() verb
# Pseudocolor layer: events binned on the display scale, occupied bins coloured
# by smoothed density, drawn as one raster per panel. `weight`: optional name
# of a column of event weights, e.g. to let every sample count equally.
add_density_raster <- function(plot, bins = 256, smooth = 1, colors = colors_pseudocolor, weight = NULL) {
  mapping <- ggplot2::aes(fill = ggplot2::after_stat(density))
  if (!is.null(weight)) {
    mapping$weight <- rlang::quo(.data[[!!weight]])
  }
  layer <- ggplot2::layer(
    stat = StatDensityRaster, geom = "raster", position = "identity",
    mapping = mapping,
    inherit.aes = TRUE, show.legend = FALSE,
    params = list(bins = bins, smooth = smooth, na.rm = TRUE)
  )
  suppressMessages(
    plot + layer + ggplot2::scale_fill_gradientn(colours = colors, na.value = NA, guide = "none")
  )
}

# TIDYPLOTS: move to tidyplots (R/add-density.R) as an exported add_*() verb
# Histogram scaled to the mode (% of max), binned on the display scale.
# `weight`: optional name of a column of event weights. `colored = TRUE`
# keeps the plot's colour mapping: one curve per colour, each scaled to its
# own mode, as outlined overlays with a light fill.
add_mode_histogram <- function(plot, bins = 256, smooth = 1, weight = NULL, colored = FALSE) {
  mapping <- if (colored) ggplot2::aes() else ggplot2::aes(colour = NULL, fill = NULL)
  if (!is.null(weight)) {
    mapping$weight <- rlang::quo(.data[[!!weight]])
  }
  style <- if (colored) {
    list(alpha = 0.15, linewidth = 0.4)
  } else {
    list(fill = "grey80", colour = "black", linewidth = 0.25)
  }
  plot + ggplot2::layer(
    stat = StatModeHistogram, geom = "area", position = "identity",
    mapping = mapping,
    inherit.aes = TRUE, show.legend = if (colored) NA else FALSE,
    params = c(list(bins = bins, smooth = smooth, na.rm = TRUE), style)
  )
}

# Bins span the transform's display range when the scale has one, so binning
# doesn't depend on outliers or on zoom limits set with coord_cartesian().
binning_range <- function(scale) {
  tr <- scale$get_transformation()
  if (!is.null(tr$params$t)) {
    lim <- switch(tr$params$type,
      logicle = c(tr$inverse(0), tr$params$t),
      arcsinh = c(-10 * tr$params$cofactor, tr$params$t),
      c(0, tr$params$t)
    )
    return(tr$transform(lim))
  }
  scale$dimension()
}

# Sum of weights per bin; `index` in 1..n.
weighted_tabulate <- function(index, weight, n) {
  out <- numeric(n)
  if (length(index) == 0) {
    return(out)
  }
  sums <- rowsum(weight, index, reorder = FALSE)
  out[as.integer(rownames(sums))] <- sums[, 1]
  out
}

bin_index <- function(v, range, bins) {
  i <- floor((v - range[1]) / diff(range) * bins) + 1
  pmin(pmax(i, 1), bins)
}

smoothing_kernel <- function(bins, sd) {
  if (sd <= 0) {
    return(diag(bins))
  }
  dist <- outer(seq_len(bins), seq_len(bins), `-`)
  k <- stats::dnorm(dist, sd = sd)
  k[abs(dist) > 4 * sd] <- 0
  k
}

# TIDYPLOTS: move to tidyplots (R/add-density.R)
# TIDYPLOTS: move to tidyplots (R/add-density.R)
# Weighted, smoothed 2D density on the display scale, shared by the density
# raster and the contours. `cell` is the bin of each finite event in `ok`.
density_grid <- function(data, scales, bins, smooth) {
  xr <- binning_range(scales$x)
  yr <- binning_range(scales$y)
  ok <- is.finite(data$x) & is.finite(data$y)
  ix <- bin_index(data$x[ok], xr, bins)
  iy <- bin_index(data$y[ok], yr, bins)
  cell <- ix + (iy - 1L) * bins
  counts <- matrix(tabulate(cell, bins * bins), bins, bins)
  w <- if (is.null(data$weight)) rep(1, sum(ok)) else data$weight[ok]
  weighted <- matrix(weighted_tabulate(cell, w, bins * bins), bins, bins)
  # Weights only matter relative to each other: rescale to events.
  if (sum(weighted) > 0) weighted <- weighted * sum(counts) / sum(weighted)
  k <- smoothing_kernel(bins, smooth)
  list(
    xr = xr, yr = yr, ok = ok, cell = cell, counts = counts,
    dens = k %*% weighted %*% t(k),
    xc = xr[1] + (seq_len(bins) - 0.5) * diff(xr) / bins,
    yc = yr[1] + (seq_len(bins) - 0.5) * diff(yr) / bins
  )
}

# TIDYPLOTS: move to tidyplots (R/add-density.R)
# Density thresholds of probability contours: the line for probability p
# encloses the densest region holding a share p of the events, so the lines
# split the events into equal shares (FlowJo's "probability" contours).
probability_levels <- function(dens, step = 0.05) {
  v <- sort(as.vector(dens), decreasing = TRUE)
  total <- sum(v)
  if (total <= 0) {
    return(numeric())
  }
  mass <- cumsum(v) / total
  probs <- seq(1 - step, step, by = -step)
  unique(vapply(probs, function(p) v[which(mass >= p - 1e-12)[1]], numeric(1)))
}

StatDensityRaster <- ggplot2::ggproto("StatDensityRaster", ggplot2::Stat,
  required_aes = c("x", "y"),
  default_aes = ggplot2::aes(weight = 1),
  dropped_aes = "weight",
  compute_group = function(data, scales, bins = 256, smooth = 1) {
    grid <- density_grid(data, scales, bins, smooth)
    xr <- grid$xr
    yr <- grid$yr
    counts <- grid$counts
    dens <- grid$dens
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

# TIDYPLOTS: move to tidyplots (R/add-density.R)
StatModeHistogram <- ggplot2::ggproto("StatModeHistogram", ggplot2::Stat,
  required_aes = "x",
  default_aes = ggplot2::aes(weight = 1),
  dropped_aes = "weight",
  compute_group = function(data, scales, bins = 256, smooth = 1) {
    xr <- binning_range(scales$x)
    ok <- is.finite(data$x)
    index <- bin_index(data$x[ok], xr, bins)
    counts <- tabulate(index, bins)
    w <- if (is.null(data$weight)) rep(1, sum(ok)) else data$weight[ok]
    heights <- weighted_tabulate(index, w, bins)
    if (smooth > 0) {
      heights <- as.vector(smoothing_kernel(bins, smooth) %*% heights)
    }
    dx <- diff(xr) / bins
    data.frame(
      x = xr[1] + (seq_len(bins) - 0.5) * dx,
      y = 100 * heights / max(heights, 1e-12),
      count = counts
    )
  }
)

# TIDYPLOTS: move to tidyplots (R/add-density.R) as an exported add_*() verb
# Probability contours with outlier dots: lines at equal shares (`step`) of the
# events, and the events outside the outermost line as dots, so rare events
# stay visible. `colored = TRUE` keeps the plot's colour mapping: contours per
# group. `weight`: optional name of a column of event weights.
add_probability_contours <- function(plot, bins = 128, smooth = 2, step = 0.05, weight = NULL,
                                     colored = FALSE, ink = "black") {
  mapping <- if (colored) ggplot2::aes() else ggplot2::aes(colour = NULL, fill = NULL)
  if (!is.null(weight)) {
    mapping$weight <- rlang::quo(.data[[!!weight]])
  }
  line_style <- if (colored) list(linewidth = 0.3) else list(colour = ink, linewidth = 0.3)
  # Tiny solid dots without outline: ggplot's default stroke would make them
  # several times larger and bury the contours.
  dot_style <- if (colored) {
    list(size = 0.2, stroke = 0, shape = 16, alpha = 0.35)
  } else {
    list(colour = "grey65", size = 0.2, stroke = 0, shape = 16)
  }
  plot +
    ggplot2::layer(
      stat = StatContourOutliers, geom = "point", position = "identity",
      mapping = mapping, inherit.aes = TRUE, show.legend = FALSE,
      params = c(list(bins = bins, smooth = smooth, step = step, na.rm = TRUE), dot_style)
    ) +
    ggplot2::layer(
      stat = StatProbabilityContour, geom = "path", position = "identity",
      mapping = mapping, inherit.aes = TRUE, show.legend = if (colored) NA else FALSE,
      params = c(list(bins = bins, smooth = smooth, step = step, na.rm = TRUE), line_style)
    )
}

# TIDYPLOTS: move to tidyplots (R/add-density.R)
StatProbabilityContour <- ggplot2::ggproto("StatProbabilityContour", ggplot2::Stat,
  required_aes = c("x", "y"),
  default_aes = ggplot2::aes(weight = 1),
  dropped_aes = "weight",
  compute_group = function(data, scales, bins = 128, smooth = 2, step = 0.05) {
    grid <- density_grid(data, scales, bins, smooth)
    levels <- probability_levels(grid$dens, step)
    if (length(levels) == 0) {
      return(data.frame(x = numeric(), y = numeric(), group = integer()))
    }
    # isolines() wants z with rows along y.
    lines <- isoband::isolines(grid$xc, grid$yc, t(grid$dens), levels = levels)
    parts <- lapply(seq_along(lines), function(k) {
      l <- lines[[k]]
      if (length(l$x) == 0) {
        return(NULL)
      }
      data.frame(x = l$x, y = l$y, piece = k * 10000L + l$id)
    })
    out <- do.call(rbind, parts)
    if (is.null(out)) {
      return(data.frame(x = numeric(), y = numeric(), group = integer()))
    }
    # One path per line piece, within the plot group (colour).
    out$group <- data$group[1] * 1e6 + match(out$piece, unique(out$piece))
    out$piece <- NULL
    out
  }
)

# TIDYPLOTS: move to tidyplots (R/add-density.R)
StatContourOutliers <- ggplot2::ggproto("StatContourOutliers", ggplot2::Stat,
  required_aes = c("x", "y"),
  default_aes = ggplot2::aes(weight = 1),
  dropped_aes = "weight",
  compute_group = function(data, scales, bins = 128, smooth = 2, step = 0.05) {
    grid <- density_grid(data, scales, bins, smooth)
    levels <- probability_levels(grid$dens, step)
    if (length(levels) == 0) {
      return(data.frame(x = numeric(), y = numeric()))
    }
    # Events in bins below the outermost line.
    outside <- grid$dens[grid$cell] < min(levels)
    data.frame(x = data$x[grid$ok][outside], y = data$y[grid$ok][outside])
  }
)
