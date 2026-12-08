# Gate constructors -------------------------------------------------------------------
#
# A gate is geometry only: a region in one or two channels, in linear data
# units, plus the axis transforms it was drawn in. It knows nothing about the
# hierarchy; populations are paths through gates (see add_population()).
# Constructors return a `tidycyto_gate`, which add_gate() turns into rows of
# the workspace tables.

#' Gates
#'
#' Gates describe a region in one or two channels. They are added to the data
#' with [add_gate()] and combined into populations with [add_population()].
#'
#' * `gate_polygon()`: any polygon, the most common gate.
#' * `gate_rectangle()`: a rectangle; bounds may be infinite, so
#'   `gate_rectangle(CD4, CD8, xmin = 1000)` keeps everything right of 1000.
#' * `gate_interval()`: a range of one channel, as on a histogram.
#' * `gate_quadrant()`: four gates around a centre point, one per quadrant.
#'
#' Coordinates are given in linear data units, as in [get_events()]. A gate is
#' evaluated in the display space it was drawn in: a polygon is straight-edged
#' on the axis transforms given here, or, if `NULL`, on the channel transforms
#' of the data it is added to.
#'
#' Which events are inside:
#'
#' * polygon: by the even-odd rule, in the gate's display space; the edge from
#'   the last corner back to the first closes it.
#' * rectangle: `xmin <= x < xmax` and `ymin <= y < ymax`.
#' * interval: `min <= x < max`.
#' * quadrant: right of the centre if `x >= center[1]`, above it if
#'   `y >= center[2]`.
#'
#' @param x,y Channels, as names or strings (see [get_channels()]).
#' @param vertices Polygon corners: a data frame or matrix with two columns
#'   (x and y), one row per corner, at least three.
#' @param xmin,xmax,ymin,ymax Rectangle bounds. Infinite bounds are allowed.
#' @param min,max Interval bounds. Infinite bounds are allowed.
#' @param center Quadrant centre, `c(x, y)`.
#' @param names Names of the four quadrant gates, in the order upper right,
#'   upper left, lower left, lower right. Defaults to names built from the
#'   channels, such as `"CD4+CD8+"`.
#' @param x_transform,y_transform Transforms the gate was drawn in, from
#'   [transform_logicle()] or [transform_arcsinh()], or `"linear"`. `NULL`
#'   uses the channel transform of the data.
#'
#' @returns A gate object.
#' @examples
#' gate_polygon(CD4, Foxp3, data.frame(
#'   x = c(5000, 60000, 60000, 5000),
#'   y = c(800, 800, 8000, 8000)
#' ))
#' gate_rectangle(FSC_A, SSC_A, xmin = 50000, xmax = 250000, ymax = 100000)
#' gate_interval(CD25, min = 2000)
#' gate_quadrant(CD4, CD8, center = c(3000, 2000))
#' @name gates
NULL

#' @rdname gates
#' @export
gate_polygon <- function(x, y, vertices, x_transform = NULL, y_transform = NULL) {
  vertices <- check_vertices(vertices)
  new_gate(
    type = "polygon",
    x = rlang::as_string(rlang::ensym(x)),
    y = rlang::as_string(rlang::ensym(y)),
    vertices = vertices,
    x_transform = check_gate_transform(x_transform),
    y_transform = check_gate_transform(y_transform)
  )
}

#' @rdname gates
#' @export
gate_rectangle <- function(x, y, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
                           x_transform = NULL, y_transform = NULL) {
  check_bounds(xmin, xmax, "xmin", "xmax")
  check_bounds(ymin, ymax, "ymin", "ymax")
  new_gate(
    type = "rectangle",
    x = rlang::as_string(rlang::ensym(x)),
    y = rlang::as_string(rlang::ensym(y)),
    vertices = data.frame(x = c(xmin, xmax), y = c(ymin, ymax)),
    x_transform = check_gate_transform(x_transform),
    y_transform = check_gate_transform(y_transform)
  )
}

#' @rdname gates
#' @export
gate_interval <- function(x, min = -Inf, max = Inf, x_transform = NULL) {
  check_bounds(min, max, "min", "max")
  new_gate(
    type = "interval",
    x = rlang::as_string(rlang::ensym(x)),
    y = NA_character_,
    vertices = data.frame(x = c(min, max), y = c(NA_real_, NA_real_)),
    x_transform = check_gate_transform(x_transform),
    y_transform = NULL
  )
}

#' @rdname gates
#' @export
gate_quadrant <- function(x, y, center, names = NULL, x_transform = NULL, y_transform = NULL) {
  x <- rlang::as_string(rlang::ensym(x))
  y <- rlang::as_string(rlang::ensym(y))
  if (!is.numeric(center) || length(center) != 2 || anyNA(center) || !all(is.finite(center))) {
    cli::cli_abort("{.arg center} must be two finite numbers, {.code c(x, y)}.")
  }
  names <- names %||% paste0(x, c("+", "-", "-", "+"), y, c("+", "+", "-", "-"))
  if (!is.character(names) || length(names) != 4 || anyNA(names) || anyDuplicated(names)) {
    cli::cli_abort("{.arg names} must be four different names: upper right, upper left, lower left, lower right.")
  }
  new_gate(
    type = "quadrant",
    x = x,
    y = y,
    vertices = data.frame(x = center[1], y = center[2]),
    x_transform = check_gate_transform(x_transform),
    y_transform = check_gate_transform(y_transform),
    names = names
  )
}

# Quadrant positions, in the order of `names` in gate_quadrant().
quadrant_positions <- c("x+y+", "x-y+", "x-y-", "x+y-")

new_gate <- function(type, x, y, vertices, x_transform, y_transform, names = NULL) {
  structure(
    list(
      type = type, x = x, y = y, vertices = vertices,
      x_transform = x_transform, y_transform = y_transform, names = names
    ),
    class = "tidycyto_gate"
  )
}

is_gate <- function(x) inherits(x, "tidycyto_gate")

#' @export
format.tidycyto_gate <- function(x, ...) {
  times <- if (cli::is_utf8_output()) " \u00d7 " else " x "
  channels <- if (is.na(x$y)) x$x else paste0(x$x, times, x$y)
  detail <- switch(x$type,
    polygon = paste(nrow(x$vertices), "vertices"),
    rectangle = sprintf(
      "x %s..%s, y %s..%s",
      format_bound(x$vertices$x[1]), format_bound(x$vertices$x[2]),
      format_bound(x$vertices$y[1]), format_bound(x$vertices$y[2])
    ),
    interval = sprintf("%s..%s", format_bound(x$vertices$x[1]), format_bound(x$vertices$x[2])),
    quadrant = sprintf(
      "centre (%s, %s): %s", format_bound(x$vertices$x), format_bound(x$vertices$y),
      paste(x$names, collapse = ", ")
    )
  )
  sprintf("<%s gate> %s, %s", x$type, channels, detail)
}

#' @export
print.tidycyto_gate <- function(x, ...) {
  cat(format(x), "\n", sep = "")
  invisible(x)
}

format_bound <- function(v) {
  ifelse(is.infinite(v), ifelse(v > 0, "Inf", "-Inf"), format(signif(v, 4), big.mark = ",", scientific = FALSE, trim = TRUE))
}

check_vertices <- function(vertices, call = rlang::caller_env()) {
  if (is.matrix(vertices)) {
    vertices <- as.data.frame(vertices)
  }
  if (!is.data.frame(vertices) || ncol(vertices) != 2 || nrow(vertices) < 3) {
    cli::cli_abort(
      "{.arg vertices} must be a data frame or matrix with two columns (x, y) and at least three rows.",
      call = call
    )
  }
  v <- data.frame(x = as.numeric(vertices[[1]]), y = as.numeric(vertices[[2]]))
  if (anyNA(v) || !all(is.finite(as.matrix(v)))) {
    cli::cli_abort("{.arg vertices} must be finite numbers.", call = call)
  }
  v
}

check_bounds <- function(lo, hi, lo_arg, hi_arg, call = rlang::caller_env()) {
  ok <- function(v) is.numeric(v) && length(v) == 1 && !is.na(v)
  if (!ok(lo) || !ok(hi)) {
    cli::cli_abort("{.arg {lo_arg}} and {.arg {hi_arg}} must be single numbers.", call = call)
  }
  if (lo >= hi) {
    cli::cli_abort("{.arg {lo_arg}} must be smaller than {.arg {hi_arg}}.", call = call)
  }
}

check_gate_transform <- function(transform, arg = rlang::caller_arg(transform), call = rlang::caller_env()) {
  if (is.null(transform)) {
    return(NULL)
  }
  if (identical(transform, "linear")) {
    return(linear_transform())
  }
  if (is.list(transform) && !is.null(transform$params)) {
    return(transform)
  }
  cli::cli_abort(
    "{.arg {arg}} must be a transform from {.fn transform_logicle} or {.fn transform_arcsinh}, {.val linear}, or {.code NULL}.",
    call = call
  )
}
