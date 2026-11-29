test_that("parent choices list every step of the tree", {
  g <- cluster_gating()
  ch <- parent_choices(g)
  expect_equal(unname(ch[1]), "")
  expect_equal(names(ch)[1], "All events")
  expect_setequal(unname(ch[-1]), c("Cells", "Cells > CD4+CD8-", "Cells > CD4-CD8+", "Cells > !CD4+"))
  expect_equal(nrow(parse_parent("")), 0)
  expect_equal(parse_parent("Cells > !CD4+")$negate, c(FALSE, TRUE))
})

test_that("clicks are converted back to data units and rounded", {
  tr <- transform_logicle(w = 0.8)
  expect_equal(display_to_data(tr$transform(12345.678), tr), 12350)
  expect_equal(display_to_data(5e4, linear_transform()), 5e4)
})

test_that("draft_gate builds gates only when the drawing is complete", {
  pts <- data.frame(x = c(1, 2, 3), y = c(1, 3, 1))
  expect_null(draft_gate("polygon", "CD4", "CD8", points = pts[1:2, ]))
  expect_equal(draft_gate("polygon", "CD4", "CD8", points = pts)$type, "polygon")
  q <- draft_gate("quadrant", "CD4", "CD8", points = pts)
  expect_equal(c(q$vertices$x, q$vertices$y), c(3, 1))
  expect_null(draft_gate("rectangle", "CD4", "CD8"))
  r <- draft_gate("rectangle", "CD4", "CD8", brush = list(xmin = 1, xmax = 2, ymin = 3, ymax = 4))
  expect_equal(r$vertices$y, c(3, 4))
  i <- draft_gate("interval", "CD4", NULL, brush = list(xmin = 1, xmax = 2))
  expect_equal(i$vertices$x, c(1, 2))
})

test_that("commit_gate adds gates with a cell type, edits and deletes", {
  g <- cluster_gating()
  new <- commit_gate(g, gate_interval(CD8, min = 500), "Cells", name = "CD8+")
  expect_true("CD8+" %in% new$gates$gate)
  expect_equal(new$populations$gate[new$populations$population == "CD8+"], c("Cells", "CD8+"))
  expect_true("CD8+" %in% editable_gates(new, "Cells", "CD8", ""))

  q <- commit_gate(g, gate_quadrant(CD8, CD4, center = c(1, 1)), "Cells")
  expect_true(all(c("CD8+CD4+", "CD8-CD4-") %in% q$populations$population))

  edited <- commit_gate(new, gate_interval(CD8, min = 900), "Cells", edit = "CD8+", sample = "s1")
  expect_equal(edited$vertices$x[edited$vertices$gate == "CD8+" & edited$vertices$sample %in% "s1"], c(900, Inf))

  gone <- delete_gate(q, "CD8-CD4+")
  expect_false(any(grepl("^CD8.CD4", gone$gates$gate)))
  expect_false(any(grepl("^CD8.CD4", gone$populations$population)))
})

test_that("save dialog helpers pick sensible defaults", {
  g <- cluster_gating()
  expect_equal(replaceable_gates(g, "Cells", "CD4", "CD8", "quadrant"), "CD4+CD8+")
  expect_equal(replaceable_gates(g, "Cells", "CD4", "CD8", "polygon"), character())
  expect_equal(replaceable_gates(g, "Cells", "CD4", "", "interval"), "CD4+")
  # One sample shown and one gate to replace: a per-sample correction.
  expect_equal(save_defaults("CD4+", "s1"), list(mode = "replace", replace = "CD4+", scope = "sample"))
  # Pooled view: a new gate, with replacing still offered.
  expect_equal(save_defaults("CD4+", NULL)$mode, "new")
  expect_equal(save_defaults(character(), "s1")$mode, "new")
  expect_setequal(populations_using(g, "CD4-CD8+"), c("CD4 T", "CD8 T"))
  expect_equal(populations_using(g, "CD4+"), "Not CD4")
})

test_that("gate outlines are thicker in the gadget", {
  s <- cluster_samples()
  p <- plot_cells(s, FSC_A, SSC_A, gating = cluster_gating())
  path <- function(p) Filter(function(l) inherits(l$geom, "GeomPath") && ".gx" %in% names(l$data), p$layers)[[1]]
  expect_equal(path(p)$aes_params$linewidth, 0.3)
  expect_equal(path(emphasize_gates(p))$aes_params$linewidth, 0.9)
  # In the colour of the drawing overlay.
  expect_equal(path(p)$aes_params$colour, "black")
  expect_equal(path(emphasize_gates(p))$aes_params$colour, gate_colour)
})

test_that("the gadget server draws, saves, replaces and deletes gates", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_gating(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "Cells", x = "CD4", y = "CD8", type = "rectangle", view = "", split = "sample")
    tr <- transforms()
    brush <- function(xmin) list(
      xmin = tr$x$transform(xmin), xmax = tr$x$transform(50000),
      ymin = tr$y$transform(-100), ymax = tr$y$transform(100)
    )
    session$setInputs(brush = brush(2000))
    expect_false(is.null(draft()))
    # A new gate needs a name.
    session$setInputs(save = 1)
    session$setInputs(save_mode = "new", save_name = "", save_confirm = 1)
    expect_false("CD4 box" %in% state$gating$gates$gate)
    session$setInputs(save_name = "CD4 box", save_confirm = 2)
    expect_true("CD4 box" %in% state$gating$gates$gate)
    expect_equal(get_frequencies(s, "CD4 box", gating = state$gating)$count, c(300L, 300L))
    expect_equal(on_plot(), c("CD4+CD8+", "CD4 box"))

    # Drawing on one sample and replacing the gate only for it.
    session$setInputs(view = "s2")
    expect_equal(view_sample(), "s2")
    session$setInputs(brush = brush(20000))
    session$setInputs(save = 2)
    session$setInputs(save_mode = "replace", save_replace = "CD4 box", save_scope = "sample", save_confirm = 3)
    expect_equal(get_frequencies(s, "CD4 box", gating = state$gating)$count, c(300L, 0L))

    # Polygon clicks are collected and undone, without redrawing the plot.
    session$setInputs(view = "", type = "polygon")
    plot_before <- main_plot()
    session$setInputs(click = list(x = tr$x$transform(10), y = tr$y$transform(5000), coords_css = list(x = 10, y = 20)))
    session$setInputs(click = list(x = tr$x$transform(20), y = tr$y$transform(5000), coords_css = list(x = 30, y = 20)))
    expect_equal(nrow(state$points), 2)
    expect_equal(length(state$css), 2)
    expect_identical(main_plot(), plot_before)
    session$setInputs(undo = 1)
    expect_equal(nrow(state$points), 1)

    # Deleting removes the gate and its cell type.
    session$setInputs(delete = 1)
    session$setInputs(delete_gate = "CD4 box", delete_confirm = 1)
    expect_false("CD4 box" %in% state$gating$gates$gate)
    expect_false("CD4 box" %in% state$gating$populations$population)
  })
})

test_that("new quadrant gates are named in the save dialog", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, new_gating(s), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "", x = "CD4", y = "CD8", type = "quadrant", view = "", split = "sample")
    tr <- transforms()
    session$setInputs(click = list(x = tr$x$transform(1000), y = tr$y$transform(1000)))
    session$setInputs(save = 1)
    session$setInputs(save_mode = "new", save_q1 = "DP", save_q2 = "CD8 SP", save_q3 = "DN", save_q4 = "CD4 SP",
                      save_confirm = 1)
    expect_equal(state$gating$gates$gate, c("DP", "CD8 SP", "DN", "CD4 SP"))
    expect_equal(get_frequencies(s, "CD4 SP", gating = state$gating)$count, c(300L, 300L))
  })
})

test_that("the gadget works from scratch, without any gates", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  expect_equal(editable_gates(new_gating(), "", "FSC_A", "SSC_A"), character())
  app <- gadget_app(s, new_gating(s), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "", x = "FSC_A", y = "SSC_A", type = "rectangle", view = "", split = "sample")
    # Plots render without gates.
    expect_s3_class(main_plot(), "tidyplot")
    expect_no_error(output$main)
    # Sample panels are off by default and only drawn on request.
    expect_error(output$panels, class = "shiny.silent.error")
    session$setInputs(show_panels = TRUE)
    expect_no_error(output$panels)
    session$setInputs(brush = list(xmin = 5e4, xmax = 2e5, ymin = 1e4, ymax = 9e4))
    session$setInputs(save = 1)
    session$setInputs(save_mode = "new", save_name = "Cells", save_confirm = 1)
    expect_equal(state$gating$gates$gate, "Cells")
    expect_equal(state$gating$populations$population, "Cells")
    expect_equal(get_frequencies(s, "Cells", gating = state$gating)$count, c(900L, 900L))
    expect_true("Cells" %in% parent_choices(state$gating))
    expect_equal(on_plot(), "Cells")
    # Nothing to delete on another plot.
    session$setInputs(x = "CD4", y = "CD8")
    session$setInputs(delete = 1)
    expect_match(state$message, "no gate on this plot")
  })
})

test_that("the axes column changes the channel settings of the gating", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, new_gating(s), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "", x = "CD4", y = "CD8", type = "polygon", view = "", split = "sample")
    expect_match(as.character(output$x_axis$html), "Biexponential")
    # The w slider applies once it has been still for a moment.
    session$setInputs(x_w = 1.2)
    session$elapse(600)
    expect_equal(state$gating$channels$w[state$gating$channels$channel == "CD4"], 1.2)
    expect_equal(transforms()$x$params$w, 1.2)
    # Reset restores the estimated w and leaves a range set in R alone.
    state$gating <- adjust_channel(state$gating, CD4, decades = c(2, 4))
    session$setInputs(x_reset = 1)
    expect_equal(state$gating$channels$w[state$gating$channels$channel == "CD4"],
                 estimate_logicle(get_cells(s, CD4)$CD4))
    expect_equal(channel_decades(state$gating, "CD4"), c(2, 4))
    # Scatter channels are linear and have no adjustments.
    session$setInputs(x = "FSC_A", y = "SSC_A")
    expect_match(as.character(output$x_axis$html), "Linear")
  })
})

test_that("clicking a sample panel switches to drawing on it", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_gating(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "", x = "FSC_A", y = "SSC_A", type = "polygon",
                      view = "", split = "sample", show_panels = TRUE)
    # updateSelectInput() only sends a message; check that no error occurs.
    expect_no_error(session$setInputs(panels_click = list(panelvar1 = "s2")))
  })
})

test_that("the Display dropdown switches the plot style", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_gating(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "Cells", x = "CD4", y = "CD8", type = "polygon",
                      view = "", split = "sample", style = "contour")
    classes <- vapply(main_plot()$layers, function(l) class(l$stat)[1], character(1))
    expect_true("StatProbabilityContour" %in% classes)
    expect_no_error(output$main)
    session$setInputs(style = "flowjo")
    expect_equal(class(main_plot()$layers[[1]]$stat)[1], "StatDensityRaster")
  })
})

test_that("population navigation goes down to a gate and back up", {
  expect_equal(child_population("", "Cells"), "Cells")
  expect_equal(child_population("Cells > !CD4+", "CD8+"), "Cells > !CD4+ > CD8+")
  expect_equal(parent_population("Cells > !CD4+ > CD8+"), "Cells > !CD4+")
  expect_equal(parent_population("Cells"), "")
  expect_equal(parent_population(""), "")
})

test_that("gate labels are HTML: positions, percentages and quadrant corners", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_gating(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "Cells", x = "CD4", y = "CD8", type = "polygon", view = "", split = "sample")
    # The plot itself carries no labels; they come as HTML.
    stats <- vapply(main_plot()$layers, function(l) class(l$stat)[1], character(1))
    expect_false("StatGateFraction" %in% stats)
    info <- label_info()
    expect_setequal(vapply(info, `[[`, "", "gate"), c("CD4+CD8+", "CD4-CD8+", "CD4-CD8-", "CD4+CD8-"))
    dp <- Filter(function(l) l$gate == "CD4+CD8+", info)[[1]]
    expect_equal(c(dp$xedge, dp$yedge), c("right", "top"))
    expect_equal(dp$align, "right")
    pct <- as.numeric(vapply(info, `[[`, "", "pct"))
    expect_equal(sum(pct), 100, tolerance = 0.5)

    # Histogram labels sit above the interval.
    session$setInputs(y = "")
    h <- label_info()
    expect_equal(vapply(h, `[[`, "", "gate"), "CD4+")
    expect_null(h[[1]]$xedge)
    expect_equal(h[[1]]$ty, "-100%")
  })
})

test_that("a gate label's menu shows its population or deletes it", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_gating(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "Cells", x = "CD4", y = "CD8", type = "polygon", view = "", split = "sample")
    # A gate that is a cell type step: updateSelectInput() only sends a message.
    expect_no_error(session$setInputs(label_action = list(gate = "CD4-CD8+", action = "show")))
    # A gate no cell type uses below this parent cannot be shown.
    session$setInputs(label_action = list(gate = "CD4+CD8+", action = "show"))
    expect_match(state$message, "not part of a cell type")
    expect_no_error(session$setInputs(label_action = list(gate = "CD4+CD8+", action = "delete")))
    session$setInputs(delete_gate = "CD4+CD8+", delete_confirm = 1)
    expect_false("CD4+CD8+" %in% state$gating$gates$gate)
    expect_no_error(session$setInputs(parent_up = 1))
  })
})

test_that("deleting a gate keeps the population shown", {
  g <- cluster_gating()
  # A kept path stays a choice while its gates exist.
  gone <- delete_gate(g, "CD4-CD8+")
  expect_false("Cells > CD4-CD8+" %in% parent_choices(gone))
  expect_true("Cells > CD4+" %in% parent_choices(gone, keep = "Cells > CD4+"))
  expect_false("Cells > CD4-CD8+" %in% parent_choices(gone, keep = "Cells > CD4-CD8+"))

  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_gating(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "Cells > CD4-CD8+", x = "FSC_A", y = "SSC_A", type = "rectangle",
                      view = "", split = "sample")
    session$setInputs(brush = list(xmin = 5e4, xmax = 2e5, ymin = 1e4, ymax = 9e4))
    session$setInputs(save = 1)
    session$setInputs(save_mode = "new", save_name = "Big", save_confirm = 1)
    expect_true("Big" %in% state$gating$gates$gate)
    session$setInputs(delete = 1)
    session$setInputs(delete_gate = "Big", delete_confirm = 1)
    expect_false("Big" %in% state$gating$gates$gate)
    expect_equal(state$keep, "Cells > CD4-CD8+")
    # The other gates are untouched.
    expect_setequal(state$gating$gates$gate, cluster_gating()$gates$gate)
  })
})
