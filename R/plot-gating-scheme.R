#' Plot a gating scheme
#'
#' Draws the gating scheme as a figure, for the methods section or to compare
#' samples and conditions. Every panel shows a population with the gates that
#' follow it, labelled with their percentages; the panel title names the
#' population shown. All samples in `data` are pooled, each counting equally
#' (see [plot_events()]); filter `data` to show one sample.
#'
#' * With `population = NULL`, the whole gating tree: one row per level of the
#'   tree, so every population of the workspace can be traced back to all events.
#' * With a population, only its path: one panel per step, from all events to
#'   this population, showing only the gates on the path.
#'
#' With `rows`, every panel becomes a column split into rows by a metadata
#' column, for example one row per condition or per sample. All panels of a
#' column share the same axes, so rows can be compared directly.
#'
#' Gates that share a parent population and channels, such as the four
#' quadrants of a quadrant gate, are drawn in one panel.
#'
#' @param data A tibble of samples from [read_fcs()].
#' @param workspace A workspace from [new_workspace()]. `NULL` uses the workspace attached
#'   to `data` with [set_workspace()].
#' @param population `NULL` for the whole tree, or a population name or path (see
#'   [get_frequencies()]) for one path.
#' @param rows A column of `data` to split rows by, such as `condition` or
#'   `sample`. With `rows`, the tree is laid out as one row of columns.
#' @param steps Gate names: show only the panels with these gates, for example
#'   to leave out scatter and live/dead gates.
#' @param ncol Panels per row. `NULL` (default) puts a path in one row and
#'   each level of the tree in one row; a number wraps all panels into one
#'   grid of `ncol` columns, read row by row, level after level. Not with
#'   `rows`, where the panels are the columns.
#' @param width,height Panel size in mm. Below about 40 mm, gate names of
#'   quadrant gates may not fit; pass `gate_names = FALSE` then.
#' @param ... Passed on to [plot_events()], for example `gate_names`,
#'   `max_events` or `colors`.
#'
#' @returns A tidylayouts layout: print it to view it, save it with
#'   `tidylayouts::save_layout()`, or combine it with other plots. Requires
#'   the tidylayouts package.
#' @examples
#' \dontrun{
#' plot_gating_scheme(samples)
#' plot_gating_scheme(samples, population = "Tregs", ncol = 3)
#' plot_gating_scheme(samples, population = "Tregs", rows = condition)
#' plot_gating_scheme(samples, population = "Tregs",
#'                    steps = c("CD3+", "CD4+Foxp3+"), rows = sample)
#' samples |>
#'   dplyr::filter(sample == "donor_3") |>
#'   plot_gating_scheme()
#' }
#' @export
plot_gating_scheme <- function(data, population = NULL, rows = NULL, steps = NULL, ncol = NULL,
                               workspace = NULL, width = 40, height = 40, ...) {
  rlang::check_installed("tidylayouts", reason = "to arrange the gating scheme.")
  data <- check_samples(data)
  workspace <- resolve_workspace(data, workspace)
  rows <- rlang::enquo(rows)
  split <- !rlang::quo_is_null(rows)
  if (split) {
    rows_name <- rlang::as_name(rows)
    if (!rows_name %in% names(data)) {
      cli::cli_abort("Can't find column {.field {rows_name}} in {.arg data}.")
    }
  }
  if (!is.null(ncol)) {
    if (!rlang::is_scalar_integerish(ncol) || is.na(ncol) || ncol < 1) {
      cli::cli_abort("{.arg ncol} must be a whole number of at least 1, not {.obj_type_friendly {ncol}}.")
    }
    if (split) {
      cli::cli_abort(c(
        "{.arg ncol} doesn't work with {.arg rows}.",
        "i" = "With {.arg rows}, every panel is a column, split into rows by {.field {rows_name}}."
      ))
    }
  }

  panels <- if (is.null(population)) {
    tree_panels(workspace)
  } else {
    path_panels(workspace, resolve_population(workspace, population)$steps)
  }
  if (length(panels) == 0) {
    cli::cli_abort(c("The workspace has no populations to draw.", "i" = "Add them with {.fn add_population}."))
  }
  if (!is.null(steps)) {
    shown <- unique(unlist(lapply(panels, `[[`, "gates")))
    missing <- setdiff(steps, shown)
    if (length(missing) > 0) {
      cli::cli_abort(c(
        "{cli::qty(missing)}Gate{?s} {.val {missing}} {?is/are} not part of this gating scheme.",
        "i" = "Gates in it: {.val {shown}}."
      ))
    }
    panels <- Filter(function(p) any(p$gates %in% steps), panels)
  }

  plots <- lapply(seq_along(panels), function(k) {
    p <- panels[[k]]
    plot <- rlang::inject(plot_events(
      data,
      x = !!p$x,
      y = !!p$y,
      workspace = workspace,
      population = p$population,
      gates = p$gates,
      ...
    ))
    if (!split) {
      # The panel title names the population; no strip about pooling.
      plot <- plot + ggplot2::facet_null()
    }
    if (split) {
      plot <- rlang::inject(tidyplots::split_plot(plot, rows = !!rows))
      if (k > 1) {
        # Row labels only on the first column.
        plot <- plot + ggplot2::theme(strip.text.y = ggplot2::element_blank())
      }
    }
    plot |>
      tidyplots::adjust_title(p$title) |>
      tidyplots::adjust_size(width, height)
  })

  if (split) {
    return(do.call(tidylayouts::new_row, plots))
  }
  if (!is.null(ncol)) {
    # Panels are in tree order, level by level.
    return(do.call(tidylayouts::new_grid, c(plots, list(ncol = min(ncol, length(plots))))))
  }
  depths <- vapply(panels, `[[`, integer(1), "depth")
  layout <- NULL
  for (d in sort(unique(depths))) {
    row <- plots[depths == d]
    layout <- do.call(tidylayouts::new_row, c(if (!is.null(layout)) list(layout), row))
  }
  layout
}

# One panel per parent population and pair of channels. Each panel: the
# parent (path string or NULL), its title, the channels, the gates to draw and
# its depth in the tree (for the layout).
tree_panels <- function(workspace) {
  pops <- workspace$populations
  panels <- list()
  for (p in unique(pops$population)) {
    s <- pops[pops$population == p, , drop = FALSE]
    s <- s[order(s$step), , drop = FALSE]
    steps <- data.frame(gate = s$gate, negate = s$negate, stringsAsFactors = FALSE)
    for (i in seq_len(nrow(steps))) {
      panels <- add_panel(panels, workspace, steps[seq_len(i - 1), , drop = FALSE], steps$gate[i], depth = i)
    }
  }
  unname(panels)
}

path_panels <- function(workspace, steps) {
  panels <- list()
  for (i in seq_len(nrow(steps))) {
    panels <- add_panel(panels, workspace, steps[seq_len(i - 1), , drop = FALSE], steps$gate[i], depth = 1L)
  }
  unname(panels)
}

add_panel <- function(panels, workspace, parent, gate, depth) {
  row <- workspace$gates[workspace$gates$gate == gate, , drop = FALSE]
  channels <- if (is.na(row$y)) row$x else sort(c(row$x, row$y))
  parent_label <- if (nrow(parent) == 0) NULL else path_label(parent$gate, parent$negate)
  key <- paste(c(parent_label %||% "", channels), collapse = "|")
  members <- workspace$gates$gate[workspace$gates$gate_set == row$gate_set]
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
