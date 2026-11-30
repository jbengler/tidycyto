test_that("parent choices list every step of the tree", {
  g <- cluster_workspace()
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

test_that("commit_gate adds gates with a population, edits and deletes", {
  g <- cluster_workspace()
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
  g <- cluster_workspace()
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

test_that("gates are orange-red on a white halo, thicker in the gadget", {
  s <- cluster_samples()
  p <- plot_events(s, FSC_A, SSC_A, workspace = cluster_workspace())
  paths <- function(p) Filter(function(l) inherits(l$geom, "GeomPath") && ".gx" %in% names(l$data), p$layers)
  # The halo first (under the line), then the line.
  halo <- paths(p)[[1]]$aes_params
  line <- paths(p)[[2]]$aes_params
  expect_equal(c(halo$colour, line$colour), c("white", gate_colour))
  expect_equal(c(halo$linewidth, line$linewidth), c(0.9, 0.3))
  e <- paths(emphasize_gates(p))
  expect_equal(c(e[[1]]$aes_params$linewidth, e[[2]]$aes_params$linewidth), c(2.7, 0.9))
  # The plot passed in is unchanged.
  expect_equal(paths(p)[[2]]$aes_params$linewidth, 0.3)
})

# A gate as the browser proposes it: points in display units of the plot.
propose <- function(type, x, y = NULL, edit = NULL) {
  list(type = type, edit = edit, x = as.list(x), y = as.list(y))
}

test_that("the gadget server saves, replaces and deletes proposed gates", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_workspace(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "Cells", x = "CD4", y = "CD8", type = "rectangle", view = "", split = "sample")
    tr <- transforms()
    box <- function(xmin) propose("rectangle", tr$x$transform(c(xmin, 50000)), tr$y$transform(c(-100, 100)))
    session$setInputs(proposal = box(2000))
    expect_s3_class(state$pending$gate, "tidycyto_gate")
    # A new gate needs a name.
    session$setInputs(save_mode = "new", save_name = "", save_confirm = 1)
    expect_false("CD4 box" %in% state$workspace$gates$gate)
    session$setInputs(save_name = "CD4 box", save_confirm = 2)
    expect_true("CD4 box" %in% state$workspace$gates$gate)
    expect_equal(get_frequencies(s, "CD4 box", workspace = state$workspace)$count, c(300L, 300L))
    expect_equal(on_plot(), c("CD4+CD8+", "CD4 box"))

    # Drawing on one sample and replacing the gate only for it.
    session$setInputs(view = "s2")
    expect_equal(view_sample(), "s2")
    session$setInputs(proposal = box(20000))
    session$setInputs(save_mode = "replace", save_replace = "CD4 box", save_scope = "sample", save_confirm = 3)
    expect_equal(get_frequencies(s, "CD4 box", workspace = state$workspace)$count, c(300L, 0L))

    # Deleting removes the gate and its population.
    session$setInputs(label_action = list(gate = "CD4 box", action = "delete"))
    expect_equal(state$deleting, "CD4 box")
    session$setInputs(delete_confirm = 1)
    expect_false("CD4 box" %in% state$workspace$gates$gate)
    expect_false("CD4 box" %in% state$workspace$populations$population)
  })
})

test_that("R checks every proposed gate", {
  tr <- list(x = transform_logicle(w = 0.8), y = transform_logicle(w = 0.8))
  ranges <- list(x = c(0, 4.5), y = c(0, 4.5))
  check <- function(p, ...) proposal_gate(p, "CD4", "CD8", tr, ranges, ...)
  expect_equal(check(propose("polygon", c(1, 2), c(1, 2)))$error, "A polygon needs at least 3 corners.")
  expect_equal(check(propose("polygon", numeric(), numeric()))$error, "Draw the gate first.")
  expect_equal(check(propose("interval", c(1, 2)))$error, "This gate type doesn't fit the plot.")
  expect_equal(check(propose("rectangle", c(1, 2), c(1, 3, 4)))$error, "The drawn points are not valid.")
  expect_equal(check(propose("rectangle", list(1, "x"), c(1, 2)))$error, "The drawn points are not valid.")
  expect_equal(check(propose("rectangle", c(1, 20), c(1, 2)))$error, "The points must lie on the plot.")
  # Panel edges only where an edited gate has them.
  expect_equal(check(propose("rectangle", list(1, "Inf"), c(1, 2)))$error, "The points must lie on the plot.")
  expect_match(check(propose("rectangle", c(1, 1), c(1, 2)))$error, "Gate not saved")
  expect_equal(check(propose("rectangle", c(1, 2), c(1, 2)), edit = NULL)$gate$type, "rectangle")
  expect_match(check(propose("rectangle", c(1, 2), c(1, 2), edit = "R"))$error, "has changed")
  # Rectangles and intervals are sorted, values rounded in data units.
  g <- check(propose("rectangle", c(2, 1), c(1, 2)))$gate
  expect_equal(g$vertices$x, signif(tr$x$inverse(c(1, 2)), 4))
  i <- proposal_gate(propose("interval", c(3, 1)), "CD4", NULL, tr, ranges)$gate
  expect_equal(i$vertices$x, signif(tr$x$inverse(c(1, 3)), 4))
})

test_that("edits keep unmoved points and panel edges exactly", {
  g <- add_gate(cluster_workspace(), "R", gate_rectangle(CD4, CD8, xmin = 1234.567, xmax = Inf, ymin = -50, ymax = 300))
  tr <- list(x = transform_logicle(w = 0.8), y = transform_logicle(w = 0.8))
  ranges <- list(x = c(0, 4.5), y = c(0, 4.5))
  info <- edit_start(g, "R", NULL, tr, ranges)
  expect_equal(info$type, "rectangle")
  expect_equal(info$x[2], Inf)
  expect_equal(encode_inf(info$x)[[2]], "Inf")
  # Sent back unchanged (as JSON would): nothing to save.
  same <- propose("rectangle", encode_inf(info$x), encode_inf(info$y), edit = "R")
  expect_equal(proposal_gate(same, "CD4", "CD8", tr, ranges, editing = info)$error, "Nothing changed.")
  # One corner moved: the other values stay exactly as stored.
  moved <- propose("rectangle", encode_inf(info$x), list(info$y[1], tr$y$transform(1000)), edit = "R")
  res <- proposal_gate(moved, "CD4", "CD8", tr, ranges, editing = info)
  expect_equal(res$edit, "R")
  expect_equal(res$gate$vertices$x, c(1234.567, Inf))
  expect_equal(res$gate$vertices$y, c(-50, 1000))
  # The edited gate keeps its number of points.
  fewer <- propose("rectangle", list(1), list(1), edit = "R")
  expect_equal(proposal_gate(fewer, "CD4", "CD8", tr, ranges, editing = info)$error, "Draw the gate first.")
})

test_that("polygons drawn on other axis settings get axis maps for the browser", {
  g <- add_gate(cluster_workspace(), "P", gate_polygon(CD4, CD8, data.frame(x = c(100, 5000, 5000), y = c(100, 100, 5000)),
                                                     x_transform = transform_logicle(w = 0.5),
                                                     y_transform = transform_logicle(w = 0.8)))
  tr <- list(x = transform_logicle(w = 0.8), y = transform_logicle(w = 0.8))
  info <- edit_start(g, "P", NULL, tr, list(x = c(0, 4.5), y = c(0, 4.5)))
  expect_null(info$maps$y)
  m <- info$maps$x
  expect_equal(length(m$from), 257)
  expect_equal(m$to, transform_logicle(w = 0.5)$transform(tr$x$inverse(m$from)))
  # Rectangles have straight edges on any axis: no maps.
  expect_null(axis_map(NULL, tr$x, c(0, 4.5)))
})

test_that("new quadrant gates are named in the save dialog", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, new_workspace(s), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "", x = "CD4", y = "CD8", type = "quadrant", view = "", split = "sample")
    tr <- transforms()
    session$setInputs(proposal = propose("quadrant", tr$x$transform(1000), tr$y$transform(1000)))
    session$setInputs(save_mode = "new", save_q1 = "DP", save_q2 = "CD8 SP", save_q3 = "DN", save_q4 = "CD4 SP",
                      save_confirm = 1)
    expect_equal(state$workspace$gates$gate, c("DP", "CD8 SP", "DN", "CD4 SP"))
    expect_equal(get_frequencies(s, "CD4 SP", workspace = state$workspace)$count, c(300L, 300L))
  })
})

test_that("the gadget works from scratch, without any gates", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  expect_equal(editable_gates(new_workspace(), "", "FSC_A", "SSC_A"), character())
  app <- gadget_app(s, new_workspace(s), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "", x = "FSC_A", y = "SSC_A", type = "rectangle", view = "", split = "sample")
    # Plots render without gates.
    expect_s3_class(main_plot(), "tidyplot")
    expect_no_error(output$main)
    # The sample matrix is only drawn when chosen as the sample.
    expect_error(output$panels, class = "shiny.silent.error")
    session$setInputs(view = matrix_view)
    expect_no_error(output$panels)
    expect_null(view_sample())
    session$setInputs(view = "")
    # Saving with nothing drawn only gives a message.
    session$setInputs(proposal = propose("rectangle", numeric(), numeric()))
    expect_equal(state$message, "Draw the gate first.")
    session$setInputs(proposal = propose("rectangle", c(5e4, 2e5), c(1e4, 9e4)))
    session$setInputs(save_mode = "new", save_name = "Cells", save_confirm = 1)
    expect_equal(state$workspace$gates$gate, "Cells")
    expect_equal(state$workspace$populations$population, "Cells")
    expect_equal(get_frequencies(s, "Cells", workspace = state$workspace)$count, c(900L, 900L))
    expect_true("Cells" %in% parent_choices(state$workspace))
    expect_equal(on_plot(), "Cells")
  })
})

test_that("the axes column changes the channel settings of the workspace", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, new_workspace(s), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "", x = "CD4", y = "CD8", type = "polygon", view = "", split = "sample")
    expect_match(as.character(output$x_axis$html), "Width parameter")
    # The w slider applies once it has been still for a moment.
    session$setInputs(x_w = 1.2)
    session$elapse(600)
    expect_equal(state$workspace$channels$w[state$workspace$channels$channel == "CD4"], 1.2)
    expect_equal(transforms()$x$params$w, 1.2)
    # Reset restores the estimated w and leaves a range set in R alone.
    state$workspace <- adjust_channel(state$workspace, CD4, decades = c(2, 4))
    session$setInputs(x_reset = 1)
    expect_equal(state$workspace$channels$w[state$workspace$channels$channel == "CD4"],
                 estimate_logicle(get_events(s, CD4)$CD4))
    expect_equal(channel_decades(state$workspace, "CD4"), c(2, 4))
    # Scatter channels are linear and have no adjustments.
    session$setInputs(x = "FSC_A", y = "SSC_A")
    expect_error(output$x_axis, class = "shiny.silent.error")
  })
})

test_that("clicking a sample panel switches to drawing on it", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_workspace(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "", x = "FSC_A", y = "SSC_A", type = "polygon",
                      view = matrix_view, split = "sample")
    # updateSelectInput() only sends a message; check that no error occurs.
    expect_no_error(session$setInputs(panels_click = list(panelvar1 = "s2")))
  })
})

test_that("the Display dropdown switches the plot style", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_workspace(), max_events = 1000)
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

test_that("gate labels are drawn by R, with click areas from the browser", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_workspace(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "Cells", x = "CD4", y = "CD8", type = "polygon", view = "", split = "sample")
    # The numbers are in the plot.
    stats <- vapply(main_plot()$layers, function(l) class(l$stat)[1], character(1))
    expect_true("StatGateFraction" %in% stats)
    info <- label_info()
    expect_setequal(vapply(info, `[[`, "", "gate"), c("CD4+CD8+", "CD4-CD8+", "CD4-CD8-", "CD4+CD8-"))
    dp <- Filter(function(l) l$gate == "CD4+CD8+", info)[[1]]
    expect_equal(c(dp$x, dp$y), c("Inf", "Inf"))
    expect_equal(dp$align, "right")
    expect_equal(dp$lines[[1]], "CD4+CD8+")
    pct <- as.numeric(vapply(info, function(l) l$lines[[2]], ""))
    expect_equal(sum(pct), 100, tolerance = 0.5)

    # Histogram labels sit above the interval, on one line.
    session$setInputs(y = "")
    h <- label_info()
    expect_equal(vapply(h, `[[`, "", "gate"), "CD4+")
    expect_true(is.numeric(h[[1]]$x))
    expect_equal(h[[1]]$ty, "-100%")
    expect_length(h[[1]]$lines, 1)
  })
})

test_that("a gate label's menu shows its population or deletes it", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_workspace(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "Cells", x = "CD4", y = "CD8", type = "polygon", view = "", split = "sample")
    # A gate that is a population step: updateSelectInput() only sends a message.
    expect_no_error(session$setInputs(label_action = list(gate = "CD4-CD8+", action = "show")))
    # A gate no population uses below this parent cannot be shown.
    session$setInputs(label_action = list(gate = "CD4+CD8+", action = "show"))
    expect_match(state$message, "not part of a population")
    # Deleting a quadrant from any of its labels removes the set of four.
    session$setInputs(label_action = list(gate = "CD4-CD8-", action = "delete"))
    expect_equal(state$deleting, "CD4+CD8+")
    session$setInputs(delete_confirm = 1)
    expect_false(any(c("CD4+CD8+", "CD4-CD8-") %in% state$workspace$gates$gate))
    expect_no_error(session$setInputs(parent_up = 1))
  })
})

test_that("Edit in a label's menu replaces the gate with the moved points", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_workspace(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "Cells", x = "CD4", y = "CD8", type = "polygon", view = "s2", split = "sample")
    session$setInputs(label_action = list(gate = "CD4-CD8-", action = "edit"))
    info <- state$editing
    expect_equal(info$gate, "CD4+CD8+")
    expect_equal(info$type, "quadrant")
    # Unchanged: nothing to save.
    same <- propose("quadrant", encode_inf(info$x), encode_inf(info$y), edit = info$gate)
    session$setInputs(proposal = same)
    expect_equal(state$message, "Nothing changed.")
    # Moved: replacing the set, for the sample shown, is preselected.
    moved <- propose("quadrant", info$x + 0.5, info$y, edit = info$gate)
    session$setInputs(proposal = moved)
    expect_equal(state$pending$edit, "CD4+CD8+")
    session$setInputs(save_mode = "replace", save_replace = "CD4+CD8+", save_scope = "sample", save_confirm = 1)
    v <- state$workspace$vertices
    expect_equal(nrow(v[v$gate == "CD4+CD8+" & v$sample %in% "s2", ]), 1)
    expect_null(state$editing)
  })
})

test_that("deleting a gate keeps the population shown", {
  g <- cluster_workspace()
  # A kept path stays a choice while its gates exist.
  gone <- delete_gate(g, "CD4-CD8+")
  expect_false("Cells > CD4-CD8+" %in% parent_choices(gone))
  expect_true("Cells > CD4+" %in% parent_choices(gone, keep = "Cells > CD4+"))
  expect_false("Cells > CD4-CD8+" %in% parent_choices(gone, keep = "Cells > CD4-CD8+"))

  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_workspace(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "Cells > CD4-CD8+", x = "FSC_A", y = "SSC_A", type = "rectangle",
                      view = "", split = "sample")
    session$setInputs(proposal = propose("rectangle", c(5e4, 2e5), c(1e4, 9e4)))
    session$setInputs(save_mode = "new", save_name = "Big", save_confirm = 1)
    expect_true("Big" %in% state$workspace$gates$gate)
    session$setInputs(label_action = list(gate = "Big", action = "delete"))
    session$setInputs(delete_confirm = 1)
    expect_false("Big" %in% state$workspace$gates$gate)
    expect_equal(state$keep, "Cells > CD4-CD8+")
    # The other gates are untouched.
    expect_setequal(state$workspace$gates$gate, cluster_workspace()$gates$gate)
  })
})

test_that("the same channel on x and y gives a message, not a crash", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_workspace(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "Cells", x = "CD4", y = "CD4", type = "polygon", view = "", split = "sample")
    expect_error(output$main, "same channel")
    # The gadget keeps going.
    session$setInputs(y = "CD8")
    expect_no_error(output$main)
  })
})

test_that("a gate drawn with x and y swapped is deleted from its label", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_workspace(), max_events = 1000)
  shiny::testServer(app$server, {
    # The quadrant gate is on CD4 x CD8; here it is shown on CD8 x CD4.
    session$setInputs(parent = "Cells", x = "CD8", y = "CD4", type = "polygon", view = "", split = "sample")
    expect_true("CD4+CD8+" %in% vapply(label_info(), `[[`, "", "gate"))
    session$setInputs(label_action = list(gate = "CD4+CD8-", action = "delete"))
    expect_equal(state$deleting, "CD4+CD8+")
    session$setInputs(delete_confirm = 1)
    expect_false("CD4+CD8-" %in% state$workspace$gates$gate)
  })
})

test_that("gates drawn with x and y swapped are edited in the plot's order and saved in their own", {
  g <- add_gate(cluster_workspace(), "P", gate_polygon(CD4, CD8, data.frame(x = c(100, 5000, 5000), y = c(100, 100, 5000)),
                                                        x_transform = transform_logicle(w = 0.3),
                                                        y_transform = transform_logicle(w = 0.6)))
  # Shown on CD8 (x) against CD4 (y).
  tr <- list(x = transform_logicle(w = 0.8), y = transform_logicle(w = 0.8))
  ranges <- list(x = c(0, 4.5), y = c(0, 4.5))
  info <- edit_start(g, "P", NULL, tr, ranges, swapped = TRUE)
  expect_true(info$swapped)
  expect_equal(info$stored$x, c(100, 100, 5000))    # CD8 values on the plot's x
  expect_equal(info$x, tr$x$transform(c(100, 100, 5000)))
  # The plot's x edges bend as the gate's CD8 axis (w = 0.6), its y edges as
  # its CD4 axis (w = 0.3).
  expect_equal(info$maps$x$to, transform_logicle(w = 0.6)$transform(tr$x$inverse(info$maps$x$from)))
  expect_equal(info$maps$y$to, transform_logicle(w = 0.3)$transform(tr$y$inverse(info$maps$y$from)))

  same <- propose("polygon", encode_inf(info$x), encode_inf(info$y), edit = "P")
  expect_equal(proposal_gate(same, "CD8", "CD4", tr, ranges, editing = info)$error, "Nothing changed.")
  # Move the third corner up in CD4 (the plot's y).
  moved <- propose("polygon", info$x, c(info$y[1:2], tr$y$transform(8000)), edit = "P")
  res <- proposal_gate(moved, "CD8", "CD4", tr, ranges, editing = info)
  expect_equal(c(res$gate$x, res$gate$y), c("CD4", "CD8"))
  expect_equal(res$gate$vertices$x, c(100, 5000, 8000))
  expect_equal(res$gate$vertices$y, c(100, 100, 5000))
  expect_no_error(adjust_gate(g, "P", res$gate))
})

test_that("Edit in the label menu works on swapped axes", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  s <- cluster_samples()
  app <- gadget_app(s, cluster_workspace(), max_events = 1000)
  shiny::testServer(app$server, {
    session$setInputs(parent = "Cells", x = "CD8", y = "CD4", type = "polygon", view = "", split = "sample")
    session$setInputs(label_action = list(gate = "CD4+CD8-", action = "edit"))
    info <- state$editing
    expect_true(info$swapped)
    # The centre, CD4 = CD8 = 1000, moved to CD8 = 2000 (the plot's x).
    moved <- propose("quadrant", transforms()$x$transform(2000), info$y, edit = info$gate)
    session$setInputs(proposal = moved)
    expect_equal(state$pending$edit, "CD4+CD8+")
    session$setInputs(save_mode = "replace", save_replace = "CD4+CD8+", save_scope = "all", save_confirm = 1)
    v <- state$workspace$vertices
    centre <- v[v$gate == "CD4+CD8+" & is.na(v$sample), ]
    expect_equal(c(centre$x, centre$y), c(1000, 2000))
  })
})
