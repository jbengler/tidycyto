# Known spillover between three detectors (row: dye's detector).
true_spill <- function() {
  m <- matrix(c(1, 0.15, 0.02,
                0.05, 1, 0.10,
                0, 0.03, 1), 3, byrow = TRUE)
  dimnames(m) <- list(c("FL1-A", "FL2-A", "FL3-A"), c("FL1-A", "FL2-A", "FL3-A"))
  m
}

# Single-stain controls: half the events bright in one dye, all with some
# background; recorded uncompensated (true signal %*% spillover).
write_controls <- function(dir, names, stains, n = 2000, file_spill = NULL) {
  set.seed(3)
  for (k in seq_along(names)) {
    x <- matrix(stats::rnorm(n * 3, 0, 50), n, 3)
    if (!is.na(stains[k])) {
      bright <- seq_len(n) > n / 2
      x[bright, stains[k]] <- x[bright, stains[k]] + 2e4 * exp(stats::rnorm(sum(bright), 0, 0.2))
    }
    raw <- x %*% true_spill()
    m <- cbind("FSC-A" = 1e5 + seq_len(n), "SSC-A" = 5e4, raw, "Time" = seq_len(n))
    colnames(m)[3:5] <- colnames(true_spill())
    write_test_fcs(file.path(dir, paste0(names[k], ".fcs")), m, spill = file_spill)
  }
  read_fcs(dir)
}

test_that("a known spillover is recovered from single-stain controls", {
  dir <- withr_local_dir()
  controls <- write_controls(dir, c("FL1 Stained Control", "FL2 Stained Control", "FL3 Stained Control",
                                    "Unstained Control"), c(1, 2, 3, NA))
  m <- compute_spillover(controls)
  expect_lt(max(abs(unclass(m) - true_spill())), 0.005)
  used <- attr(m, "controls")
  expect_equal(used$detector, c("FL1-A", "FL2-A", "FL3-A"))
  expect_true(all(used$separation > 50))
  # The result is a valid matrix for the entries.
  expect_equal(get_spillover(adjust_compensation(new_entries(), m))["FL1-A", "FL2-A"], m["FL1-A", "FL2-A"])
})

test_that("primary detectors come from names, brightness, or primary =", {
  dir <- withr_local_dir()
  # No detector in the names: the brightest detector; internal negatives.
  controls <- write_controls(dir, c("tube_a", "tube_b", "tube_c"), c(2, 3, 1))
  m <- compute_spillover(controls)
  expect_equal(attr(m, "controls")$detector, c("FL2-A", "FL3-A", "FL1-A"))
  expect_lt(max(abs(unclass(m) - true_spill())), 0.005)
  # Given explicitly (a channel name works too).
  m2 <- compute_spillover(controls, primary = c(tube_a = "FL2_A"), negative = "internal")
  expect_equal(attr(m2, "controls")$detector[1], "FL2-A")
  # Wrong assignments are caught.
  expect_error(compute_spillover(controls, primary = c(tube_a = "FL3-A")), "more than one control")
  expect_error(compute_spillover(controls, primary = c(tube_a = "FSC-A")), "not a fluorescence detector")
  expect_error(compute_spillover(controls, primary = c(nope = "FL1-A")), "unknown control")
  expect_error(compute_spillover(controls, negative = "nope"), "unstained control")
  expect_error(compute_spillover(controls, positive = 0.9), "fraction")
})

test_that("unclear controls and missing controls are reported", {
  dir <- withr_local_dir()
  # A "control" without stain: no positive population in its detector.
  controls <- write_controls(dir, c("FL1 Stained Control", "FL2 Stained Control"), c(1, NA))
  expect_error(compute_spillover(controls), "no clear positive population")

  dir2 <- withr_local_dir()
  two <- write_controls(dir2, c("FL1 Stained Control", "FL2 Stained Control"), c(1, 2), file_spill = true_spill())
  expect_warning(m <- compute_spillover(two), "No control for detector")
  expect_equal(colnames(m), c("FL1-A", "FL2-A"))
})

test_that("controls can be restricted to a population, such as a scatter gate", {
  dir <- withr_local_dir()
  controls <- write_controls(dir, c("FL1 Stained Control", "FL2 Stained Control", "FL3 Stained Control"), 1:3)
  entries <- new_entries() |>
    add_gate("Beads", gate_rectangle(FSC_A, SSC_A, xmin = 1e5 + 500)) |>
    add_population("Beads", "Beads")
  m <- compute_spillover(controls, population = "Beads", data = attach_entries(controls, entries))
  expect_lt(max(abs(unclass(m) - true_spill())), 0.005)
  expect_true(all(attr(m, "controls")$positive < 2000 * 0.05))
})

test_that("the compensation tab computes the matrix from controls", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("miniUI")
  skip_if_not_installed("tidylayouts")
  dir <- withr_local_dir()
  controls <- write_controls(dir, c("FL1 Stained Control", "FL2 Stained Control", "FL3 Stained Control",
                                    "Unstained Control"), c(1, 2, 3, NA))
  samples <- controls
  app <- gadget_app(samples, new_entries(samples, spillover = "none"), max_events = 500,
                    tab = "compensation", controls = controls)
  shiny::testServer(app$server, {
    session$setInputs(tab = "compensation", comp_show = "controls", ctrl_negative = "auto", ctrl_positive = 5,
                      parent = "", x = "FSC_A", y = "SSC_A", type = "polygon", view = "", split = "sample")
    expect_equal(output$ctrl_summary, "3 stained controls, unstained: Unstained Control.")
    expect_no_error(output$ctrl_grid)
    expect_match(as.character(output$ctrl_table$html), "FL2 Stained Control")

    # A wrong detector is reported, and computing refuses.
    session$setInputs(ctrl_pick = "FL1 Stained Control", ctrl_detector = "FL2-A")
    expect_match(output$ctrl_summary, "more than one control")
    session$setInputs(ctrl_compute = 1)
    expect_match(state$message, "Not computed")
    expect_null(get_spillover(state$entries))

    # Back to automatic: computed and used.
    session$setInputs(ctrl_detector = "")
    session$setInputs(ctrl_compute = 2)
    expect_lt(max(abs(get_spillover(state$entries) - true_spill())), 0.005)
    expect_match(state$message, "Computed from 3 controls")

    # Internal negatives: the unstained control then counts as a stained one
    # and collides with a real control, which is reported.
    session$setInputs(ctrl_negative = "internal")
    expect_match(output$ctrl_summary, "Unstained Control")
  })
})
