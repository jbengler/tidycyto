test_that("spillover matrices are checked and kept as a sparse long table by detector", {
  m <- matrix(c(1, 0.2, 0.05, 1), 2, byrow = TRUE, dimnames = list(NULL, c("FL1-A", "FL2-A")))
  t <- spillover_table(m)
  # Only the values off the diagonal that are not 0.
  expect_equal(t$from, c("FL1-A", "FL2-A"))
  expect_equal(t$to, c("FL2-A", "FL1-A"))
  expect_equal(t$value, c(0.2, 0.05))
  expect_equal(spillover_matrix(list(spillover = t)), check_spillover(m))
  expect_null(spillover_matrix(list(spillover = empty_spillover())))
  # An identity matrix is no compensation.
  expect_equal(nrow(spillover_table(check_spillover(matrix(c(1, 0, 0, 1), 2, dimnames = list(NULL, c("a", "b")))))), 0)

  # Three detectors, one value: the matrix covers the detectors it names.
  m3 <- diag(3)
  dimnames(m3) <- rep(list(c("A", "B", "C")), 2)
  m3["A", "C"] <- 0.1
  t3 <- spillover_table(m3)
  expect_equal(nrow(t3), 1)
  expect_equal(spillover_matrix(list(spillover = t3)), matrix(c(1, 0.1, 0, 1), 2, byrow = TRUE, dimnames = list(c("A", "C"), c("A", "C"))))
  expect_equal(spillover_value(spillover_matrix(list(spillover = t3)), "A", "C"), 0.1)
  expect_equal(spillover_value(spillover_matrix(list(spillover = t3)), "A", "B"), 0)
  expect_equal(spillover_value(NULL, "B", "B"), 1)
  expect_equal(spilling_detectors(m3), c("A", "C"))
  expect_error(check_spillover(unname(m)), "detector names")
  bad <- m
  bad[1, 1] <- 2
  expect_error(check_spillover(bad), "diagonal")
  expect_error(check_spillover(matrix(1, 2, 2, dimnames = list(NULL, c("a", "b")))), "singular")
})

test_that("cyto_data starts from the files' matrix, or asks when they differ", {
  s <- spill_samples()
  d <- cyto_data(s)
  expect_equal(get_spillover(d)["FL1-A", "FL2-A"], 0.2)
  expect_match(format(data_entries(d)), "compensated \\(1 spillover value, 2 detectors\\)")
  expect_equal(data_entries(d)$start, "files")
  expect_null(get_spillover(cyto_data(s, spillover = "none")))
  m <- get_spillover(d)
  m["FL1-A", "FL2-A"] <- 0.1
  from_matrix <- data_entries(cyto_data(s, spillover = m))
  expect_equal(from_matrix$start, "none")
  expect_equal(from_matrix$spillover$value, 0.1)

  differ <- spill_samples(c(0.2, 0.3))
  expect_error(cyto_data(differ), "2 different spillover matrices")
  expect_equal(get_spillover(cyto_data(differ, spillover = "s2"))["FL1-A", "FL2-A"], 0.3)
  expect_equal(data_entries(cyto_data(differ, spillover = "s2"))$start, "s2")
  expect_error(cyto_data(s, spillover = 1), "must be")
  # Verbs need data: no silent start on plain samples.
  expect_error(add_gate(s, "x", gate_interval(CD4, min = 1)), "cyto_data")
})

test_that("every sample is compensated with the data's matrix", {
  s <- spill_samples(c(0.2, 0.3))
  s <- attach_entries(s, new_entries(s, spillover = "s1"))
  cd8 <- get_events(s, CD8)
  # Sample 1 is compensated exactly; sample 2 keeps 0.1 of its CD4 signal in CD8.
  cd4_events <- 101:400
  expect_equal(cd8$CD8[cd8$sample == "s1"][cd4_events], cluster_matrix()[cd4_events, 4], tolerance = 1e-4)
  expect_equal(cd8$CD8[cd8$sample == "s2"][cd4_events],
               cluster_matrix()[cd4_events, 4] + 0.1 * cluster_matrix()[cd4_events, 3], tolerance = 1e-4)
})

test_that("compensation changes which events fall into gates", {
  s <- spill_samples()
  entries <- new_entries(s) |>
    add_gate("CD8+", gate_interval(CD8, min = 1000)) |>
    add_population("CD8 T", "CD8+")
  s <- attach_entries(s, entries)
  expect_equal(get_frequencies(s, "CD8 T")$count, c(200L, 200L))
  # Without compensation, the CD4+ events (spilling 0.2 x 1e4 into CD8) count too.
  off <- adjust_compensation(s, "none")
  expect_equal(get_frequencies(off, "CD8 T")$count, c(500L, 500L))
})

test_that("compensation is changed with verbs, by detector or channel name", {
  s <- spill_samples()
  s <- attach_entries(s, new_entries(s))
  s2 <- adjust_spillover(s, CD4, CD8, 0.25)
  expect_equal(get_spillover(s2)["FL1-A", "FL2-A"], 0.25)
  w <- adjust_spillover(data_entries(s), "FL2-A", "FL1-A", 0.01)
  expect_equal(get_spillover(w)["FL2-A", "FL1-A"], 0.01)
  expect_error(adjust_spillover(w, "FL1-A", "FL1-A", 0.5), "diagonal")
  expect_error(adjust_spillover(w, "FL1-A", "FL2-A", NA), "finite")
  expect_error(adjust_spillover(s, CD4, nope, 0.1), "Can't find")
  # 0 removes a value; values can be set without a matrix.
  zero <- adjust_spillover(w, "FL2-A", "FL1-A", 0)
  expect_equal(nrow(zero$spillover), 1)
  none <- adjust_spillover(zero, "FL1-A", "FL2-A", 0)
  expect_null(get_spillover(none))
  expect_equal(get_spillover(adjust_spillover(none, "FL1-A", "FL2-A", 0.2)), get_spillover(data_entries(s)))
  expect_error(adjust_spillover(w, "FL2-A", "FL1-A", 5), "singular")
  # Detectors are checked against the samples when the entries are used.
  expect_error(get_events(attach_entries(s, adjust_spillover(w, "X", "Y", 0.1)), CD4), "doesn't have")

  expect_null(get_spillover(adjust_compensation(w, "none")))
  m <- get_spillover(w)
  expect_equal(get_spillover(adjust_compensation(new_entries(), m)), m)
  expect_error(adjust_compensation(w, "s1"), "needs the samples")
  expect_equal(get_spillover(adjust_compensation(s, "s1"))["FL1-A", "FL2-A"], 0.2)
  # A matrix for detectors the samples don't have stops when it is used.
  other <- m
  dimnames(other) <- list(c("X", "Y"), c("X", "Y"))
  expect_error(adjust_compensation(s, other), "doesn't have")
  expect_error(get_events(attach_entries(s, adjust_compensation(w, other)), CD4), "doesn't have")
})

test_that("a spillover table changed by hand is checked", {
  s <- spill_samples()
  w <- adjust_spillover(new_entries(s), "FL1-A", "FL2-A", 1 / 3)
  expect_equal(names(w$spillover), c("from", "to", "value"))
  expect_equal(nrow(w$spillover), 1)
  expect_identical(validate_entries(w), w)
  twice <- w
  twice$spillover <- rbind(w$spillover, w$spillover)
  expect_error(validate_entries(twice), "pair of detectors twice")
  diagonal <- w
  diagonal$spillover <- rbind(w$spillover, tibble::tibble(from = "FL1-A", to = "FL1-A", value = 1))
  expect_error(validate_entries(diagonal), "diagonal")
  expect_error(check_data(attach_entries(s, diagonal)), "diagonal")
})

test_that("plot_compensation draws every channel against every other", {
  skip_if_not_installed("tidylayouts")
  s <- spill_samples()
  s <- attach_entries(s, new_entries(s))
  l <- plot_compensation(s, max_events = 200)
  expect_s3_class(l, "tidylayout")
  expect_no_error(tidylayouts::save_layout(l, tempfile(fileext = ".png")))
  expect_error(plot_compensation(s, channels = "CD4"), "at least two")
  expect_error(plot_compensation(s, channels = c("CD4", "nope")), "Can't find")
})

test_that("the compensation tab edits values and replaces the matrix", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  skip_if_not_installed("tidylayouts")
  s <- spill_samples(c(0.2, 0.3))
  entries <- new_entries(s, spillover = "s1")
  app <- gadget_app(s, entries, max_events = 500, tab = "compensation")
  shiny::testServer(app$server, {
    session$setInputs(tab = "compensation", comp_view = "", comp_channels = c("FL1-A", "FL2-A"),
                      parent = "", x = "FSC_A", y = "SSC_A", type = "polygon", view = "", split = "sample")
    expect_equal(output$comp_summary, "One matrix for all samples, 1 spillover value.")
    expect_no_error(output$comp_grid)
    expect_match(as.character(output$comp_table$html), "20.0")

    # A pair from the grid or table; invalid pairs are ignored.
    session$setInputs(comp_pair = list(from = "FL1-A", to = "FL1-A"))
    expect_match(as.character(output$comp_pair_ui$html), "Click a panel")
    session$setInputs(comp_pair = list(from = "FL1-A", to = "FL2-A"))
    expect_match(as.character(output$comp_pair_ui$html), "FL1-A.*spilling into.*FL2-A")

    # A typed value (in %) applies after a pause in typing.
    session$setInputs(comp_value = 25)
    session$elapse(700)
    expect_equal(get_spillover(state$entries)["FL1-A", "FL2-A"], 0.25)
    # The value shown, unchanged, writes nothing (no rounding noise).
    session$setInputs(comp_value = 25)
    session$elapse(700)
    expect_identical(get_spillover(state$entries)["FL1-A", "FL2-A"], 0.25)

    # Replace with a file's matrix, or none.
    # Each sets where the printed code starts (cyto_data(spillover = )).
    session$setInputs(comp_source = "s2", comp_use = 1)
    expect_equal(get_spillover(state$entries)["FL1-A", "FL2-A"], 0.3)
    expect_equal(state$entries$start, "s2")
    expect_match(code_text(data_code(state$entries)), "spillover = \"s2\"", fixed = TRUE)
    session$setInputs(comp_source = "none", comp_use = 2)
    expect_null(get_spillover(state$entries))
    expect_equal(state$entries$start, "none")
    expect_equal(output$comp_summary, "Not compensated: no spillover values.")
    # Without a matrix, the grid and table still show every fluorescence
    # channel, and the first value can be typed.
    expect_no_error(output$comp_grid)
    expect_match(as.character(output$comp_table$html), "0.0")
    session$setInputs(comp_value = 12)
    session$elapse(700)
    expect_equal(state$entries$spillover$value, 0.12)
    session$setInputs(comp_value = 0)
    session$elapse(700)
    expect_equal(nrow(state$entries$spillover), 0)
  })
})

test_that("png_size reads a PNG's dimensions from its header", {
  file <- tempfile(fileext = ".png")
  grDevices::png(file, width = 123, height = 45)
  grid::grid.rect()
  grDevices::dev.off()
  expect_equal(png_size(file), c(123, 45))
})
