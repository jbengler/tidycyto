#' Plot every channel against every other (N x N)
#'
#' The usual way to judge a compensation: every compensated channel plotted
#' against every other, so over- or under-compensation shows as populations
#' that slant away from the axes. Rows are the y channel, columns the x
#' channel, and the diagonal shows each channel's histogram. Events are
#' compensated as everywhere else, with the data's spillover matrix (see
#' [adjust_compensation()]); all samples in `data` are pooled, each counting
#' equally, so filter `data` to look at one sample.
#'
#' The figure is reproducible from the data, so it can go
#' into an analysis script or a supplement to document the compensation.
#'
#' @param data Data from [cyto_data()], or plain samples from [read_fcs()]
#'   (each compensated with its file's own matrix).
#' @param channels Channels to show, as a character vector of names (see
#'   [get_channels()]). `NULL` shows all fluorescence channels.
#' @param size Panel size in mm.
#' @param max_events Events per sample in each panel.
#' @param ... Passed on to [plot_events()], for example `style` or `colors`.
#'
#' @returns A tidylayouts layout: print it to view it, save it with
#'   `tidylayouts::save_layout()`. Requires the tidylayouts package.
#' @examples
#' \dontrun{
#' plot_compensation(workspace)
#' plot_compensation(workspace, channels = c("CD4", "CD8", "Foxp3"), size = 40)
#' workspace |> dplyr::filter(sample == "donor_3") |> plot_compensation()
#' }
#' @export
plot_compensation <- function(data, channels = NULL, size = 30, max_events = 5000, ...) {
  rlang::check_installed("tidylayouts", reason = "to arrange the plots.")
  data <- check_samples(data)
  workspace <- resolve_workspace(data, required = FALSE)
  info <- vctrs::vec_data(data$events)[[1]]$channels
  if (is.null(channels)) {
    channels <- info$name[info$type == "fluorescence"]
  }
  if (!is.character(channels) || anyNA(channels)) {
    cli::cli_abort("{.arg channels} must be a character vector of channel names.")
  }
  idx <- vapply(channels, function(k) channel_index(info, k), integer(1))
  if (anyNA(idx)) {
    cli::cli_abort(c("Can't find channel{?s} {.val {channels[is.na(idx)]}}.", "i" = "Available: {.val {info$name}}."))
  }
  if (length(idx) < 2) {
    cli::cli_abort("{.fn plot_compensation} needs at least two channels.")
  }
  keys <- info$name[idx]
  # Marker and detector, on two lines so they fit small panels: compensation
  # is per detector, gates are per marker.
  labels <- ifelse(is.na(info$marker[idx]), info$detector[idx], paste0(info$name[idx], "\n", info$detector[idx]))

  plots <- list()
  for (i in seq_along(keys)) {
    for (j in seq_along(keys)) {
      x <- rlang::sym(keys[j])
      plot <- if (i == j) {
        rlang::inject(plot_events(data, !!x, gates = FALSE, max_events = max_events, ...))
      } else {
        y <- rlang::sym(keys[i])
        rlang::inject(plot_events(data, !!x, !!y, gates = FALSE, max_events = max_events, ...)) |>
          tidyplots::adjust_y_axis_title(labels[i])
      }
      plots[[length(plots) + 1]] <- (plot + ggplot2::facet_null()) |>
        tidyplots::adjust_x_axis_title(labels[j]) |>
        tidyplots::adjust_size(size, size)
    }
  }
  do.call(tidylayouts::new_grid, c(plots, list(ncol = length(keys))))
}
