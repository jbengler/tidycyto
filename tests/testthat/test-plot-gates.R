built <- function(p) suppressWarnings(ggplot2::ggplot_build(p))

layer_classes <- function(p) vapply(p$layers, function(l) class(l$stat)[1], character(1))

label_data <- function(p) {
  b <- built(p)
  i <- which(layer_classes(p) == "StatGateFraction")
  vctrs::vec_rbind(!!!lapply(i, function(k) b$data[[k]]))
}

test_that("gates_for_plot finds the gates that follow a population", {
  g <- cluster_gating()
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
  expect_equal(nrow(gates_for_plot(g, none, "CD4", "CD8")), 0)
  sel <- gates_for_plot(g, cells, "CD4", "CD8", "CD4-CD8-")
  expect_equal(nrow(sel), 4)
})

test_that("plot_cells draws gates with frequency labels", {
  s <- cluster_samples()
  g <- cluster_gating()
  p <- plot_cells(s, CD4, CD8, gating = g, population = "Cells")
  expect_s3_class(p, "tidyplot")
  expect_true("StatGateFraction" %in% layer_classes(p))
  labs <- label_data(p)
  # Two samples, four quadrants: 300, 200, 400 and 0 of 900 cells.
  expect_setequal(unique(labs$label), c("33.3", "22.2", "44.4", "0.0"))
  expect_equal(nrow(labs), 8)
  expect_true(all(is.infinite(labs$x)))

  no_labels <- plot_cells(s, CD4, CD8, gating = g, population = "Cells", labels = FALSE)
  expect_false("StatGateFraction" %in% layer_classes(no_labels))
  no_gates <- plot_cells(s, CD4, CD8, gating = g, population = "Cells", gates = FALSE)
  expect_equal(length(no_gates$layers), 1)
  expect_no_error(ggplot2::ggplotGrob(p))
})

test_that("labels follow the panels", {
  s <- cluster_samples()
  s$group <- c("a", "a")
  p <- plot_cells(s, FSC_A, SSC_A, gating = cluster_gating()) |>
    tidyplots::split_plot(by = group)
  labs <- label_data(p)
  expect_equal(nrow(labs), 1)
  expect_equal(labs$label, "90.0")
})

test_that("plot_cells plots the events of a population", {
  s <- cluster_samples()
  p <- plot_cells(s[1, ], CD4, CD8, gating = cluster_gating(), population = "CD8 T")
  expect_equal(nrow(p$data), 200)
  expect_error(plot_cells(s, CD4, CD8, population = "CD8 T"), "needs a")
  expect_error(plot_cells(s, CD4, CD8, gating = cluster_gating(), gates = 1), "gates")
})

test_that("axes use gate and gating transforms", {
  s <- cluster_samples()
  g <- new_gating() |>
    add_gate("P", gate_polygon(CD4, CD8, data.frame(x = c(1, 100, 100), y = c(1, 1, 100)),
                               x_transform = transform_logicle(w = 1.2))) |>
    add_population("P", "P")
  p <- plot_cells(s[1, ], CD4, CD8, gating = g)
  tr <- built(p)$layout$panel_scales_x[[1]]$get_transformation()
  expect_equal(tr$params$w, 1.2)
  # CD8 has no gate transform of its own here, so the channel default is used.
  ty <- built(p)$layout$panel_scales_y[[1]]$get_transformation()
  expect_equal(ty$params$w, g$channels$w[g$channels$channel == "CD8"])
  # Explicit transforms win.
  p2 <- plot_cells(s[1, ], CD4, CD8, gating = g, x_transform = "arcsinh")
  expect_equal(built(p2)$layout$panel_scales_x[[1]]$get_transformation()$params$type, "arcsinh")
})

test_that("histograms draw interval gates above the curve", {
  s <- cluster_samples()
  p <- plot_cells(s[1, ], CD4, gating = cluster_gating(), population = "Cells")
  labs <- label_data(p)
  expect_equal(labs$label, "33.3")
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
  g <- cluster_gating() |>
    adjust_gate("Cells", gate_rectangle(FSC_A, SSC_A, xmin = 2e5), sample = "s2")
  p <- plot_cells(s, FSC_A, SSC_A, gating = g)
  outlines <- built(p)$data[[which(layer_classes(p) == "StatIdentity")[1]]]
  expect_equal(length(unique(outlines$PANEL)), 2)
  labs <- label_data(p)
  expect_setequal(labs$label, c("90.0", "0.0"))
})

test_that("plot_gating_scheme arranges the tree or a path", {
  skip_if_not_installed("tidylayouts")
  s <- cluster_samples()
  g <- cluster_gating()
  panels <- tree_panels(g)
  expect_equal(length(panels), 3)
  expect_equal(vapply(panels, `[[`, character(1), "title"), c("All events", "Cells", "Cells"))
  expect_equal(vapply(panels, `[[`, integer(1), "depth"), c(1L, 2L, 2L))
  path <- path_panels(g, resolve_population(g, "CD4 T")$steps)
  expect_equal(length(path), 2)

  layout <- plot_gating_scheme(s, g)
  expect_s3_class(layout, "tidylayout")
  expect_s3_class(plot_gating_scheme(s, g, population = "CD8 T", sample = "s2"), "tidylayout")
  expect_error(plot_gating_scheme(s, g, sample = "nope"), "Can't find sample")
  expect_error(plot_gating_scheme(s, new_gating()), "no cell types")
})
