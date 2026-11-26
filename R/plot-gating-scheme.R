#' Plot a gating scheme
#'
#' Draws the gating scheme of one sample as a figure, for the methods section
#' or the supplement. Every panel shows a population with the gates that
#' follow it, labelled with their percentages; the panel title names the
#' population shown.
#'
#' * With `population = NULL`, the whole gating tree: one row per level of the
#'   tree, so every cell type of the gating can be traced back to all events.
#' * With a population, only its path: one row of panels from all events to
#'   this population, showing only the gates on the path.
#'
#' Gates that share a parent population and channels, such as the four
#' quadrants of a quadrant gate, are drawn in one panel.
#'
#' @param data A tibble of samples from [read_fcs()].
#' @param gating A gating from [new_gating()].
#' @param population `NULL` for the whole tree, or a cell type or path (see
#'   [get_frequencies()]) for one path.
#' @param sample The sample to show: a value of `data$sample` or a row
#'   number. Defaults to the first sample.
#' @param width,height Panel size in mm.
#' @param ... Passed on to [plot_cells()], for example `max_events` or
#'   `colors`.
#'
#' @returns A tidylayouts layout: print it to view it, save it with
#'   `tidylayouts::save_layout()`, or combine it with other plots. Requires
#'   the tidylayouts package.
#' @examples
#' \dontrun{
#' plot_gating_scheme(samples, gating)
#' plot_gating_scheme(samples, gating, population = "Tregs", sample = "donor_3")
#' }
#' @export
plot_gating_scheme <- function(data, gating, population = NULL, sample = NULL,
                               width = 30, height = 30, ...) {
  rlang::check_installed("tidylayouts", reason = "to arrange the gating scheme.")
  data <- check_samples(data)
  gating <- check_gating(gating)
  data <- pick_sample(data, sample)

  panels <- if (is.null(population)) {
    tree_panels(gating)
  } else {
    path_panels(gating, resolve_population(gating, population)$steps)
  }
  if (length(panels) == 0) {
    cli::cli_abort(c("The gating has no cell types to draw.", "i" = "Add them with {.fn add_population}."))
  }

  plots <- lapply(panels, function(p) {
    plot <- rlang::inject(plot_cells(
      data,
      x = !!p$x,
      y = !!p$y,
      gating = gating,
      population = p$population,
      gates = p$gates,
      ...
    ))
    plot |>
      tidyplots::adjust_title(p$title) |>
      tidyplots::adjust_size(width, height)
  })

  depths <- vapply(panels, `[[`, integer(1), "depth")
  layout <- NULL
  for (d in sort(unique(depths))) {
    row <- plots[depths == d]
    layout <- if (is.null(layout)) {
      do.call(tidylayouts::new_row, row)
    } else {
      do.call(tidylayouts::new_row, c(list(layout), row))
    }
  }
  layout
}

pick_sample <- function(data, sample, call = rlang::caller_env()) {
  if (is.null(sample)) {
    return(data[1, ])
  }
  i <- if (is.character(sample)) match(sample, sample_names(data)) else sample
  if (length(i) != 1 || is.na(i) || i < 1 || i > nrow(data)) {
    cli::cli_abort("Can't find sample {.val {sample}}.", call = call)
  }
  data[i, ]
}

# One panel per parent population and pair of channels. Each panel: the
# parent (path string or NULL), its title, the channels, the gates to draw and
# its depth in the tree (for the layout).
tree_panels <- function(gating) {
  pops <- gating$populations
  panels <- list()
  for (p in unique(pops$population)) {
    s <- pops[pops$population == p, , drop = FALSE]
    s <- s[order(s$step), , drop = FALSE]
    steps <- data.frame(gate = s$gate, negate = s$negate, stringsAsFactors = FALSE)
    for (i in seq_len(nrow(steps))) {
      panels <- add_panel(panels, gating, steps[seq_len(i - 1), , drop = FALSE], steps$gate[i], depth = i)
    }
  }
  unname(panels)
}

path_panels <- function(gating, steps) {
  panels <- list()
  for (i in seq_len(nrow(steps))) {
    panels <- add_panel(panels, gating, steps[seq_len(i - 1), , drop = FALSE], steps$gate[i], depth = 1L)
  }
  unname(panels)
}

add_panel <- function(panels, gating, parent, gate, depth) {
  row <- gating$gates[gating$gates$gate == gate, , drop = FALSE]
  channels <- if (is.na(row$y)) row$x else sort(c(row$x, row$y))
  parent_label <- if (nrow(parent) == 0) NULL else path_label(parent$gate, parent$negate)
  key <- paste(c(parent_label %||% "", channels), collapse = "|")
  members <- gating$gates$gate[gating$gates$gate_set == row$gate_set]
  if (!is.null(panels[[key]])) {
    panels[[key]]$gates <- union(panels[[key]]$gates, members)
    return(panels)
  }
  panels[[key]] <- list(
    population = parent_label,
    title = if (nrow(parent) == 0) "All events" else path_label(parent$gate[nrow(parent)], parent$negate[nrow(parent)]),
    x = rlang::sym(row$x),
    y = if (is.na(row$y)) NULL else rlang::sym(row$y),
    gates = members,
    depth = as.integer(depth)
  )
  panels
}
