# Two samples whose FL1 spills into FL2 (by 0.2, or `spill12`), stored in the files.
spill_samples <- function(spill12 = c(0.2, 0.2), env = parent.frame()) {
  dir <- withr_local_dir(env)
  for (i in seq_along(spill12)) {
    spill <- diag(2)
    spill[1, 2] <- spill12[i]
    dimnames(spill) <- list(c("FL1-A", "FL2-A"), c("FL1-A", "FL2-A"))
    m <- cluster_matrix()
    m[, 3:4] <- m[, 3:4] %*% spill
    write_test_fcs(file.path(dir, paste0("s", i, ".fcs")), m, markers = c(NA, NA, "CD4", "CD8", NA), spill = spill)
  }
  read_fcs(dir)
}

test_that("spillover matrices are checked and kept as a long table by detector", {
  m <- matrix(c(1, 0.2, 0.05, 1), 2, byrow = TRUE, dimnames = list(NULL, c("FL1-A", "FL2-A")))
  t <- spillover_table(m)
  expect_equal(t$from, c("FL1-A", "FL1-A", "FL2-A", "FL2-A"))
  expect_equal(t$value, c(1, 0.2, 0.05, 1))
  expect_equal(spillover_matrix(list(spillover = t)), check_spillover(m))
  expect_null(spillover_matrix(list(spillover = empty_spillover())))
  expect_error(check_spillover(unname(m)), "detector names")
  bad <- m
  bad[1, 1] <- 2
  expect_error(check_spillover(bad), "diagonal")
  expect_error(check_spillover(matrix(1, 2, 2, dimnames = list(NULL, c("a", "b")))), "singular")
})

test_that("a new workspace copies the files' matrix, or asks when they differ", {
  s <- spill_samples()
  w <- new_workspace(s)
  expect_equal(get_spillover(w)["FL1-A", "FL2-A"], 0.2)
  expect_match(format(w), "compensated \\(2 detectors\\)")
  expect_match(format(new_workspace(s, spillover = "none")), "not compensated")

  differ <- spill_samples(c(0.2, 0.3))
  expect_error(new_workspace(differ), "2 different spillover matrices")
  expect_equal(get_spillover(new_workspace(differ, spillover = "s2"))["FL1-A", "FL2-A"], 0.3)
  # Verbs on samples without a workspace start one the same way.
  expect_error(add_gate(differ, "x", gate_interval(CD4, min = 1)), "different spillover")
})

test_that("every sample is compensated with the workspace's matrix", {
  s <- spill_samples(c(0.2, 0.3))
  s <- set_workspace(s, new_workspace(s, spillover = "s1"))
  cd8 <- get_events(s, CD8)
  # Sample 1 is compensated exactly; sample 2 keeps 0.1 of its CD4 signal in CD8.
  cd4_events <- 101:400
  expect_equal(cd8$CD8[cd8$sample == "s1"][cd4_events], cluster_matrix()[cd4_events, 4], tolerance = 1e-4)
  expect_equal(cd8$CD8[cd8$sample == "s2"][cd4_events],
               cluster_matrix()[cd4_events, 4] + 0.1 * cluster_matrix()[cd4_events, 3], tolerance = 1e-4)
})

test_that("compensation changes which events fall into gates", {
  s <- spill_samples()
  ws <- new_workspace(s) |>
    add_gate("CD8+", gate_interval(CD8, min = 1000)) |>
    add_population("CD8 T", "CD8+")
  s <- set_workspace(s, ws)
  expect_equal(get_frequencies(s, "CD8 T")$count, c(200L, 200L))
  # Without compensation, the CD4+ events (spilling 0.2 x 1e4 into CD8) count too.
  off <- adjust_compensation(s, "none")
  expect_equal(get_frequencies(off, "CD8 T")$count, c(500L, 500L))
})

test_that("compensation is changed with verbs, by detector or channel name", {
  s <- spill_samples()
  s <- set_workspace(s, new_workspace(s))
  s2 <- adjust_spillover(s, CD4, CD8, 0.25)
  expect_equal(get_spillover(s2)["FL1-A", "FL2-A"], 0.25)
  w <- adjust_spillover(get_workspace(s), "FL2-A", "FL1-A", 0.01)
  expect_equal(get_spillover(w)["FL2-A", "FL1-A"], 0.01)
  expect_error(adjust_spillover(w, CD4, CD8, 0.1), "no detectors")
  expect_error(adjust_spillover(w, "FL1-A", "FL1-A", 0.5), "diagonal")
  expect_error(adjust_spillover(w, "FL1-A", "FL2-A", NA), "finite")

  expect_null(get_spillover(adjust_compensation(w, "none")))
  m <- get_spillover(w)
  expect_equal(get_spillover(adjust_compensation(new_workspace(), m)), m)
  expect_error(adjust_compensation(w, "s1"), "needs samples")
  expect_equal(get_spillover(adjust_compensation(s, "s1"))["FL1-A", "FL2-A"], 0.2)
  # A matrix for detectors the samples don't have stops when it is used.
  other <- m
  dimnames(other) <- list(c("X", "Y"), c("X", "Y"))
  expect_error(adjust_compensation(s, other), "doesn't have")
  expect_error(get_events(set_workspace(s, adjust_compensation(w, other)), CD4), "doesn't have")
})

test_that("the spillover table is saved with the workspace and checked when read", {
  s <- spill_samples()
  w <- adjust_spillover(new_workspace(s), "FL1-A", "FL2-A", 1 / 3)
  dir <- withr_local_dir()
  write_workspace(w, dir)
  expect_identical(read_workspace(dir), w)
  sp <- utils::read.csv(file.path(dir, "spillover.csv"))
  expect_equal(names(sp), c("from", "to", "value"))
  utils::write.csv(sp[-2, ], file.path(dir, "spillover.csv"), row.names = FALSE)
  expect_error(read_workspace(dir), "incomplete spillover table")
  sp$value[1] <- 2
  utils::write.csv(sp, file.path(dir, "spillover.csv"), row.names = FALSE)
  expect_error(read_workspace(dir), "diagonal")
})

test_that("plot_compensation draws every channel against every other", {
  skip_if_not_installed("tidylayouts")
  s <- spill_samples()
  s <- set_workspace(s, new_workspace(s))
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
  ws <- new_workspace(s, spillover = "s1")
  app <- gadget_app(s, ws, max_events = 500, tab = "compensation")
  shiny::testServer(app$server, {
    session$setInputs(tab = "compensation", comp_view = "", comp_channels = c("FL1-A", "FL2-A"),
                      parent = "", x = "FSC_A", y = "SSC_A", type = "polygon", view = "", split = "sample")
    expect_equal(output$comp_summary, "One matrix for all samples, 2 detectors.")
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
    expect_equal(get_spillover(state$workspace)["FL1-A", "FL2-A"], 0.25)
    # The value shown, unchanged, writes nothing (no rounding noise).
    session$setInputs(comp_value = 25)
    session$elapse(700)
    expect_identical(get_spillover(state$workspace)["FL1-A", "FL2-A"], 0.25)

    # Replace with a file's matrix, or none.
    session$setInputs(comp_source = "s2", comp_use = 1)
    expect_equal(get_spillover(state$workspace)["FL1-A", "FL2-A"], 0.3)
    session$setInputs(comp_source = "none", comp_use = 2)
    expect_null(get_spillover(state$workspace))
    expect_match(as.character(output$comp_pair_ui$html), "Click a panel")
    expect_equal(output$comp_summary, "Not compensated.")
  })
})

test_that("png_size reads a PNG's dimensions from its header", {
  file <- tempfile(fileext = ".png")
  grDevices::png(file, width = 123, height = 45)
  grid::grid.rect()
  grDevices::dev.off()
  expect_equal(png_size(file), c(123, 45))
})
