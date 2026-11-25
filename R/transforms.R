# Display transforms -----------------------------------------------------------------
#
# Events are stored on the linear scale. Biexponential display is a property of
# the plot scale, so transforms are `scales` transformation objects with their
# parameters attached (`$params`), which gates will reuse later.

#' Logicle and arcsinh transforms
#'
#' Biexponential transforms for fluorescence data: linear around zero, so
#' compensated negative values are displayed, and logarithmic for large values.
#'
#' * `logicle_transform()` is the logicle transform of Parks, Roederer and
#'   Moore (2006), as implemented in FlowJo and FACSDiva ("biexponential").
#' * `arcsinh_transform()` is `asinh(x / cofactor)`, common in mass and
#'   spectral cytometry.
#'
#' Use them with [scale_x_logicle()] and friends, or pass them to the
#' `x_transform` and `y_transform` arguments of [facs_plot()].
#'
#' @param t Top of scale: the largest data value, usually the channel range
#'   (for example 262144 for BD instruments).
#' @param w Width of the linear region around zero, in decades. Larger values
#'   compress the negative and low events into a wider linear region. If
#'   `NULL`, estimated from data with [estimate_logicle()].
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
#' tr <- logicle_transform(w = 0.5)
#' tr$transform(c(-100, 0, 100, 1e4, 262144))
#' @export
logicle_transform <- function(t = 262144, w = 0.5, m = 4.5, a = 0) {
  p <- logicle_params(t, w, m, a)
  tr <- scales::new_transform(
    name = "logicle",
    transform = function(x) logicle_forward(x, p),
    inverse = function(x) logicle_inverse(x, p),
    breaks = function(x) facs_breaks(x, function(v) logicle_forward(v, p)),
    minor_breaks = scales::regular_minor_breaks(),
    format = facs_labels
  )
  tr$params <- list(type = "logicle", t = t, w = w, m = m, a = a)
  tr
}

#' @rdname logicle_transform
#' @export
arcsinh_transform <- function(cofactor = 150) {
  check_positive(cofactor)
  tr <- scales::new_transform(
    name = "arcsinh",
    transform = function(x) asinh(x / cofactor),
    inverse = function(x) sinh(x) * cofactor,
    breaks = function(x) facs_breaks(x, function(v) asinh(v / cofactor)),
    format = facs_labels
  )
  tr$params <- list(type = "arcsinh", cofactor = cofactor)
  tr
}

linear_transform <- function() {
  tr <- scales::transform_identity()
  tr$params <- list(type = "linear")
  tr
}

check_positive <- function(x, arg = rlang::caller_arg(x), call = rlang::caller_env()) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x <= 0) {
    cli::cli_abort("{.arg {arg}} must be a single positive number.", call = call)
  }
}

#' Estimate logicle parameters
#'
#' Estimates the width of the linear region `w` from the negative events of a
#' channel, following Parks et al. (2006): the 5th percentile of the negative
#' values sets how much room the negative spread needs.
#'
#' @param x Numeric vector of compensated values of one channel.
#' @inheritParams logicle_transform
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
  min(max(w, 0), m / 2 - 0.1)
}

# Logicle internals -----------------------------------------------------------------------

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

# Breaks and labels -------------------------------------------------------------------

# Major breaks at 0 and +-10^k inside `limits`, dropping decades that would be
# crowded near zero (closer than 6% of the display to 0 or each other).
facs_breaks <- function(limits, forward) {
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
    if (pos[i] - last >= 0.06 * span) {
      keep[i] <- TRUE
      last <- pos[i]
    }
  }
  last <- if (length(zero)) pos[zero] else Inf
  for (i in rev(which(candidates < 0))) {
    if (last - pos[i] >= 0.06 * span) {
      keep[i] <- TRUE
      last <- pos[i]
    }
  }
  candidates[keep]
}

# Minor ticks at 2..9 x 10^k, only in decades whose lower bound is a labelled
# major break, so the crowded linear region around zero stays clean.
facs_minor_breaks <- function(forward) {
  function(limits) {
    limits <- range(limits, na.rm = TRUE)
    major <- facs_breaks(limits, forward)
    major <- major[major != 0]
    minor <- unlist(lapply(major, function(b) b * 2:9))
    minor <- sort(minor)
    minor[minor >= limits[1] & minor <= limits[2]]
  }
}

facs_labels <- function(x) {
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

# Scales -------------------------------------------------------------------------------------

#' Biexponential position scales
#'
#' Position scales for FACS plots. `scale_*_logicle()` and `scale_*_arcsinh()`
#' display compensated fluorescence on a biexponential scale with decade
#' labels and minor ticks. `scale_*_facs_linear()` is the matching linear scale
#' for scatter and time channels. Events outside the limits are piled up on
#' the axis, as in FlowJo.
#'
#' [facs_plot()] adds these scales for you; add one yourself to change its
#' parameters (ggplot2 will message that it replaces the existing scale).
#'
#' @inheritParams logicle_transform
#' @param limits Axis limits on the linear data scale. Defaults to the full
#'   display range: from the bottom of the logicle scale (or `-10 * cofactor`
#'   for arcsinh, or 0 for linear) to `t`.
#' @param name Axis title.
#' @param ... Passed on to [ggplot2::scale_x_continuous()].
#' @returns A ggplot2 scale.
#' @examples
#' \dontrun{
#' facs_plot(samples, CD4, Foxp3) + scale_y_logicle(w = 1)
#' }
#' @export
scale_x_logicle <- function(t = 262144, w = 0.5, m = 4.5, a = 0, limits = NULL, name = ggplot2::waiver(), ...) {
  facs_scale("x", logicle_transform(t, w, m, a), limits, name, ...)
}

#' @rdname scale_x_logicle
#' @export
scale_y_logicle <- function(t = 262144, w = 0.5, m = 4.5, a = 0, limits = NULL, name = ggplot2::waiver(), ...) {
  facs_scale("y", logicle_transform(t, w, m, a), limits, name, ...)
}

#' @rdname scale_x_logicle
#' @export
scale_x_arcsinh <- function(cofactor = 150, t = 262144, limits = NULL, name = ggplot2::waiver(), ...) {
  facs_scale("x", arcsinh_transform(cofactor), limits %||% c(-10 * cofactor, t), name, ...)
}

#' @rdname scale_x_logicle
#' @export
scale_y_arcsinh <- function(cofactor = 150, t = 262144, limits = NULL, name = ggplot2::waiver(), ...) {
  facs_scale("y", arcsinh_transform(cofactor), limits %||% c(-10 * cofactor, t), name, ...)
}

#' @rdname scale_x_logicle
#' @export
scale_x_facs_linear <- function(t = 262144, limits = NULL, name = ggplot2::waiver(), ...) {
  facs_scale("x", linear_transform(), limits %||% c(0, t), name, ...)
}

#' @rdname scale_x_logicle
#' @export
scale_y_facs_linear <- function(t = 262144, limits = NULL, name = ggplot2::waiver(), ...) {
  facs_scale("y", linear_transform(), limits %||% c(0, t), name, ...)
}

default_limits <- function(transform) {
  p <- transform$params
  switch(p$type,
    logicle = c(transform$inverse(0), p$t),
    arcsinh = c(-10 * p$cofactor, p$t),
    linear = c(0, p$t %||% 262144)
  )
}

facs_scale <- function(aes, transform, limits, name, ...) {
  limits <- limits %||% default_limits(transform)
  linear <- identical(transform$params$type, "linear")
  scale_fun <- if (aes == "x") ggplot2::scale_x_continuous else ggplot2::scale_y_continuous
  scale <- scale_fun(
    name = name,
    transform = transform,
    limits = limits,
    breaks = if (linear) linear_breaks else transform$breaks,
    minor_breaks = if (linear) NULL else facs_minor_breaks(transform$transform),
    labels = if (linear) linear_labels else facs_labels,
    expand = c(0, 0),
    oob = scales::oob_squish_any,
    guide = ggplot2::guide_axis(minor.ticks = !linear),
    ...
  )
  scale$facs_transform <- transform
  scale
}

linear_breaks <- function(limits) {
  scales::breaks_extended(n = 4)(limits)
}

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
