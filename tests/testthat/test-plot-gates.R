built <- function(p) suppressWarnings(ggplot2::ggplot_build(p))

layer_classes <- function(p) vapply(p$layers, function(l) class(l$stat)[1], character(1))

label_data <- function(p) {
  b <- built(p)
  i <- which(layer_classes(p) == "StatGateFraction")
  vctrs::vec_rbind(!!!lapply(i, function(k) b$data[[k]]))
}

test_that("gates_for_plot finds the gates that follow a population", {
  g <- cluster_entries()
  none <- data.frame(gate = character(), negate = logical())
  top <- gates_for_plot(g, none, "FSC_A", "SSC_A")
  expect_equal(top$gate, "Cells")
  cells <- data.frame(gate = "Cells", negate = FALSE)
  q <- gates_for_plot(g, cells, "CD4", "CD8")
  expect_setequal(q$gate, c("CD4+CD8+", "CD4-CD8+", "CD4-CD8-", "CD4+CD8-"))
  expect_false(any(q$swapped))
  expect_true(all(gates_for_plot(g, cells, "CD8", "CD4")$swapped))
  expect_equal(gates_for_plot(g, cells, "CD4", NULL)$gate, "CD4+")
  expect_equal(nrow(gates_for_plot(g, cells, "CD4", "CD8", FALSE)), 0)
  # Empty results keep the `swapped` column, also for entries without gates.
  expect_true("swapped" %in% names(gates_for_plot(g, cells, "CD4", "CD8", FALSE)))
  empty <- gates_for_plot(new_entries(), none, "CD4", "CD8")
  expect_equal(nrow(empty), 0)
  expect_true("swapped" %in% names(empty))
  expect_equal(nrow(gates_for_plot(g, none, "CD4", "CD8")), 0)
  sel <- gates_for_plot(g, cells, "CD4", "CD8", "CD4-CD8-")
  expect_equal(nrow(sel), 4)
})

test_that("plot_events draws gates with frequency labels", {
  s <- cluster_samples()
  g <- cluster_entries()
  p <- plot_events(attach_entries(s, g), CD4, CD8, population = "Cells")
  expect_s3_class(p, "tidyplot")
  expect_true("StatGateFraction" %in% layer_classes(p))
  labs <- label_data(p)
  # Four quadrants: 300, 200, 400 and 0 of 900 cells; samples pooled.
  expect_setequal(unique(labs$label), c("CD4+CD8-\n33.3", "CD4-CD8+\n22.2", "CD4-CD8-\n44.4", "CD4+CD8+\n0.0"))
  expect_equal(nrow(labs), 4)
  expect_equal(nrow(label_data(split_plot(p, by = sample))), 8)
  expect_true(all(is.infinite(labs$x)))

  unnamed <- plot_events(attach_entries(s, g), CD4, CD8, population = "Cells", gate_names = FALSE)
  expect_setequal(unique(label_data(unnamed)$label), c("33.3", "22.2", "44.4", "0.0"))

  no_labels <- plot_events(attach_entries(s, g), CD4, CD8, population = "Cells", labels = FALSE)
  expect_false("StatGateFraction" %in% layer_classes(no_labels))
  no_gates <- plot_events(attach_entries(s, g), CD4, CD8, population = "Cells", gates = FALSE)
  expect_equal(length(no_gates$layers), 1)
  expect_no_error(ggplot2::ggplotGrob(p))
})

test_that("labels follow the panels", {
  s <- cluster_samples()
  s$group <- c("a", "a")
  p <- plot_events(attach_entries(s, cluster_entries()), FSC_A, SSC_A) |>
    tidyplots::split_plot(by = group)
  labs <- label_data(p)
  expect_equal(nrow(labs), 1)
  expect_equal(labs$label, "Cells\n90.0")
})

test_that("plot_events plots the events of a population", {
  s <- cluster_samples()
  p <- plot_events(attach_entries(s[1, ], cluster_entries()), CD4, CD8, population = "CD8 T")
  expect_equal(nrow(p$data), 200)
  expect_error(plot_events(s, CD4, CD8, population = "CD8 T"), "cyto_data")
  expect_error(plot_events(attach_entries(s, cluster_entries()), CD4, CD8, gates = 1), "gates")
})

test_that("axes use gate and channel transforms", {
  s <- cluster_samples()
  g <- new_entries() |>
    add_gate("P", gate_polygon(CD4, CD8, data.frame(x = c(1, 100, 100), y = c(1, 1, 100)),
                               x_transform = transform_logicle(w = 1.2))) |>
    add_population("P", "P")
  p <- plot_events(attach_entries(s[1, ], g), CD4, CD8)
  tr <- built(p)$layout$panel_scales_x[[1]]$get_transformation()
  expect_equal(tr$params$w, 1.2)
  # CD8 has no gate transform of its own here, so the channel default is used.
  ty <- built(p)$layout$panel_scales_y[[1]]$get_transformation()
  expect_equal(ty$params$w, g$channels$w[g$channels$channel == "CD8"])
  # Explicit transforms win.
  p2 <- plot_events(attach_entries(s[1, ], g), CD4, CD8, x_transform = "arcsinh")
  expect_equal(built(p2)$layout$panel_scales_x[[1]]$get_transformation()$params$type, "arcsinh")
})

test_that("histograms draw interval gates above the curve", {
  s <- cluster_samples()
  p <- plot_events(attach_entries(s[1, ], cluster_entries()), CD4, population = "Cells")
  labs <- label_data(p)
  expect_equal(labs$label, "CD4+ 33.3")
  expect_gt(labs$y, 100)
  expect_equal(built(p)$layout$panel_params[[1]]$y$get_labels(), c("0", "50", "100"))
})

test_that("polygon outlines are densified in the gate's space", {
  row <- tibble::as_tibble(c(
    list(type = "polygon", swapped = FALSE),
    transform_to_row(transform_logicle(), "x_"),
    transform_to_row(transform_logicle(), "y_")
  ))
  v <- data.frame(x = c(100, 1e5, 100), y = c(100, 100, 1e5))
  o <- gate_outline(row, v, c(-100, 262144), c(-100, 262144), "a")
  expect_equal(nrow(o), 3 * 31 + 1)
  tr <- transform_logicle()
  # Points on the hypotenuse lie on a straight line in logicle space.
  hyp <- o[32:62, ]
  sx <- tr$transform(hyp$.gx)
  sy <- tr$transform(hyp$.gy)
  expect_equal(sx + sy, rep(sx[1] + sy[1], nrow(hyp)), tolerance = 1e-8)
})

test_that("per-sample adjustments are drawn in their own panel", {
  s <- cluster_samples()
  g <- cluster_entries() |>
    adjust_gate("Cells", gate_rectangle(FSC_A, SSC_A, xmin = 2e5), sample = "s2")
  p <- plot_events(attach_entries(s, g), FSC_A, SSC_A) |> split_plot(by = sample)
  outlines <- built(p)$data[[which(layer_classes(p) == "StatIdentity")[1]]]
  expect_equal(length(unique(outlines$PANEL)), 2)
  labs <- label_data(p)
  expect_setequal(labs$label, c("Cells\n90.0", "Cells\n0.0"))
})

test_that("plot_gating_scheme arranges the tree, a path, rows and steps", {
  skip_if_not_installed("tidylayouts")
  s <- cluster_samples()
  s$condition <- c("ctrl", "treated")
  g <- cluster_entries()
  panels <- tree_panels(g)
  expect_equal(length(panels), 3)
  expect_equal(vapply(panels, `[[`, character(1), "title"), c("All events", "Cells", "Cells"))
  expect_equal(vapply(panels, `[[`, integer(1), "depth"), c(1L, 2L, 2L))
  path <- path_panels(g, resolve_population(g, "CD4 T")$steps)
  expect_equal(length(path), 2)

  expect_s3_class(plot_gating_scheme(attach_entries(s, g)), "tidylayout")
  expect_s3_class(plot_gating_scheme(attach_entries(s[2, ], g), population = "CD8 T"), "tidylayout")
  by_condition <- plot_gating_scheme(attach_entries(s, g), population = "CD4 T", rows = condition)
  expect_s3_class(by_condition, "tidylayout")
  expect_s3_class(plot_gating_scheme(attach_entries(s, g), population = "CD4 T", steps = "CD4+CD8-", rows = sample), "tidylayout")

  expect_error(plot_gating_scheme(attach_entries(s, g), rows = nope), "Can't find column")
  expect_error(plot_gating_scheme(attach_entries(s, g), steps = "Nope"), "not part of")
  expect_error(plot_gating_scheme(attach_entries(s, new_entries())), "no populations")
})

test_that("plot_gating_scheme wraps panels into ncol columns", {
  skip_if_not_installed("tidylayouts")
  s <- cluster_samples()
  s$condition <- c("ctrl", "treated")
  g <- cluster_entries()

  path <- unclass(plot_gating_scheme(attach_entries(s, g), population = "CD4 T", ncol = 1))
  expect_equal(path$type, "grid")
  expect_equal(path$ncol, 1)
  expect_length(path$children, 2)
  # More columns than panels: as many columns as panels.
  expect_equal(unclass(plot_gating_scheme(attach_entries(s, g), population = "CD4 T", ncol = 5))$ncol, 2)
  expect_equal(unclass(plot_gating_scheme(attach_entries(s, g), population = "CD4 T"))$type, "row")

  # The tree: all panels in one grid, level after level.
  tree <- unclass(plot_gating_scheme(attach_entries(s, g), ncol = 2))
  expect_equal(tree$type, "grid")
  expect_equal(tree$ncol, 2)
  expect_equal(vapply(tree$children, `[[`, character(1), "type"), c("plot", "plot", "plot", "spacer"))

  expect_error(plot_gating_scheme(attach_entries(s, g), ncol = 0), "whole number")
  expect_error(plot_gating_scheme(attach_entries(s, g), ncol = 1.5), "whole number")
  expect_error(plot_gating_scheme(attach_entries(s, g), population = "CD4 T", rows = condition, ncol = 2), "doesn't work with")
})

test_that("theme_cyto draws a box around the panel", {
  s <- cluster_samples()
  p <- plot_events(s[1, ], CD4, CD8)
  expect_s3_class(p$theme$panel.border, "ggplot2::element_rect")
  expect_s3_class(p$theme$axis.line, "ggplot2::element_blank")
  open <- tidyplots::theme_tidyplot(p)
  expect_s3_class(open$theme$panel.border, "ggplot2::element_blank")
  expect_s3_class(theme_cyto(open)$theme$panel.border, "ggplot2::element_rect")
  expect_error(theme_cyto(ggplot2::ggplot()), "tidyplot")
  expect_no_error(ggplot2::ggplotGrob(p))
})

test_that("histograms overlay curves by colour", {
  s <- cluster_samples()
  s$condition <- c("ctrl", "treated")
  g <- cluster_entries()

  p <- plot_events(attach_entries(s, g), CD4, population = "Cells", color = condition)
  d <- built(p)$data[[1]]
  expect_equal(length(unique(d$group)), 2)
  # Each curve is scaled to its own mode.
  expect_equal(as.vector(tapply(d$y, d$group, max)), c(100, 100))
  expect_false("StatGateFraction" %in% layer_classes(p))
  expect_no_error(ggplot2::ggplotGrob(p))
  expect_no_error(ggplot2::ggplotGrob(tidyplots::adjust_colors(p, c("grey50", "black"))))

  numeric_color <- plot_events(s, CD4, color = n_events)
  expect_true(is.factor(numeric_color$data$n_events))

  expect_error(plot_events(s, CD4, CD8, color = condition), "style = \"contour\"")
  expect_error(plot_events(s, CD4, color = nope), "Can't find column")
})

test_that("several populations are stacked with a population column", {
  s <- cluster_samples()
  g <- cluster_entries()
  p <- plot_events(attach_entries(s, g), CD8, population = c("CD4 T", "CD8 T"), color = population)
  expect_equal(levels(p$data$population), c("CD4 T", "CD8 T"))
  expect_equal(as.vector(table(p$data$population)), c(600, 400))
  # Weights are per sample and population: each sums to 1.
  sums <- tapply(p$data$.weight, list(p$data$sample, p$data$population), sum)
  expect_equal(as.vector(sums), rep(1, 4))
  # Gates follow one parent, so none with several populations.
  two_d <- plot_events(attach_entries(s, g), CD4, CD8, population = c("CD4 T", "CD8 T"))
  expect_equal(length(two_d$layers), 1)
  expect_error(plot_events(attach_entries(s, g), CD4, population = c("CD4 T", "CD4 T")), "different populations")
  expect_error(plot_events(s, CD4, population = "CD4 T"), "cyto_data")
})

test_that("gate labels follow the font size of theme_cyto()", {
  s <- cluster_samples()
  p <- plot_events(attach_entries(s, cluster_entries()), CD4, CD8, population = "Cells")
  size <- function(p) label_data(p)$size[1]
  expect_equal(size(p), 7 / ggplot2::.pt)
  expect_equal(size(theme_cyto(p, fontsize = 11)), 11 / ggplot2::.pt)
})

test_that("plots use the data's channel settings before gate transforms", {
  s <- cluster_samples()
  g <- new_entries() |>
    add_gate("P", gate_polygon(CD4, CD8, data.frame(x = c(1, 100, 100), y = c(1, 1, 100)),
                               x_transform = transform_logicle(w = 1.2))) |>
    add_population("P", "P") |>
    adjust_channel(CD4, transform = transform_logicle(w = 0.3), decades = c(2, 4))
  p <- plot_events(attach_entries(s[1, ], g), CD4, CD8)
  expect_equal(built(p)$layout$panel_scales_x[[1]]$get_transformation()$params$w, 0.3)
  expect_equal(p$tidyplot$limits_x, c(-100, 1e4))
  # The gate still counts events in its own space.
  expect_equal(g$gates$x_w, 1.2)
})
