#' FACS plot theme
#'
#' A tidyplots theme with a closed box around each panel, as in FlowJo.
#' [plot_events()] uses it by default; switch to the open axes of tidyplots
#' with `theme_tidyplot()`, or back with `theme_cyto()`. `fontsize` also sets
#' the size of the gate labels.
#'
#' @param plot A tidyplot, usually from [plot_events()].
#' @param fontsize Font size in points.
#' @returns The plot with the theme applied.
#' @examples
#' \dontrun{
#' plot_events(samples, CD4, Foxp3) |> theme_tidyplot()
#' plot_events(samples, CD4, Foxp3) |> theme_cyto(fontsize = 6)
#' }
#' @export
theme_cyto <- function(plot, fontsize = 7) {
  if (!inherits(plot, "tidyplot")) {
    cli::cli_abort("{.arg plot} must be a tidyplot, for example from {.fn plot_events}.")
  }
  ink <- plot$tidyplot$ink %||% "#000000"
  tidyplots::theme_tidyplot(plot, fontsize = fontsize) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, colour = ink, linewidth = 0.25),
      # Room for decade labels at the edges of neighbouring panels.
      panel.spacing.x = grid::unit(7, "mm"),
      # Gate labels take their size from here (element_geom() takes points).
      geom = ggplot2::element_geom(fontsize = fontsize)
    )
}
