test_that("read_fcs returns a cytometry tibble without workspace", {
  s <- cluster_samples()
  expect_s3_class(s, "cyto_tbl")
  expect_s3_class(s, "tbl_df")
  expect_null(get_workspace(s))
  header <- tbl_sum(s)
  expect_equal(names(header), c("A cytometry tibble", "Workspace"))
  expect_match(header[["Workspace"]], "none")
})

test_that("set_workspace attaches, replaces and detaches a workspace", {
  s <- cluster_samples()
  g <- cluster_workspace()
  a <- set_workspace(s, g)
  expect_identical(get_workspace(a), g)
  expect_match(tbl_sum(a)[["Workspace"]], "6 gates, 3 populations \\(CD4 T, CD8 T, Not CD4\\)")
  g2 <- remove_population(g, "Not CD4")
  expect_identical(get_workspace(set_workspace(a, g2)), g2)
  expect_null(get_workspace(set_workspace(a, NULL)))
  expect_error(set_workspace(s, 42), "must be a workspace")
  # A string is the folder of a saved workspace.
  expect_error(set_workspace(s, "nope"), "Can't find folder")
  dir <- file.path(tempdir(), "ws_set")
  write_workspace(cluster_workspace(), dir)
  expect_identical(get_workspace(set_workspace(s, dir)), cluster_workspace())
  expect_output(print(a), "Workspace: +6 gates")
})

test_that("dplyr verbs keep the workspace", {
  skip_if_not_installed("dplyr")
  s <- cluster_samples() |> set_workspace(cluster_workspace())
  s$condition <- c("ctrl", "treated")
  g <- get_workspace(s)
  keep <- function(x) {
    expect_s3_class(x, "cyto_tbl")
    expect_identical(get_workspace(x), g)
  }
  keep(dplyr::filter(s, condition == "ctrl"))
  keep(dplyr::mutate(s, n = n_events * 2))
  keep(dplyr::arrange(s, dplyr::desc(sample)))
  keep(dplyr::slice(s, 2))
  keep(dplyr::left_join(s, tibble::tibble(condition = "ctrl", dose = 1), by = "condition"))
  keep(dplyr::select(s, sample, events))
  keep(dplyr::rename(s, cond = condition))
  keep(s[1, ])
  keep(s[s$condition == "treated", ])

  # Without an events column it is a plain tibble.
  plain <- dplyr::select(s, sample, condition)
  expect_false(inherits(plain, "cyto_tbl"))
  expect_s3_class(plain, "tbl_df")
})

test_that("bind_rows keeps a common workspace and refuses different ones", {
  skip_if_not_installed("dplyr")
  s <- cluster_samples()
  g <- cluster_workspace()
  a <- set_workspace(s, g)
  both <- dplyr::bind_rows(a[1, ], a[2, ])
  expect_s3_class(both, "cyto_tbl")
  expect_identical(get_workspace(both), g)
  expect_equal(nrow(both), 2)
  expect_identical(get_workspace(dplyr::bind_rows(a[1, ], s[2, ])), g)
  other <- set_workspace(s, remove_population(g, "Not CD4"))
  expect_error(dplyr::bind_rows(a, other), "different workspaces")
  expect_identical(get_workspace(vctrs::vec_rbind(a, a)), g)
})

test_that("functions use the attached workspace, explicit workspace wins", {
  s <- cluster_samples() |> set_workspace(cluster_workspace())
  f <- get_frequencies(s, "CD4 T")
  expect_equal(f$count, c(300L, 300L))
  expect_equal(get_mfi(s, CD4, populations = "CD4 T")$count, c(300L, 300L))
  expect_equal(nrow(get_events(s, CD4, population = "CD8 T")), 400)
  p <- plot_events(s, CD4, CD8, population = "Cells")
  expect_true(any(vapply(p$layers, function(l) inherits(l$stat, "StatGateFraction"), logical(1))))

  other <- cluster_workspace() |>
    adjust_gate("CD4+", gate_interval(CD4, min = 1e6))
  expect_equal(get_frequencies(s, "Cells > CD4+", workspace = other)$count, c(0L, 0L))
  expect_equal(get_frequencies(s, "Cells > CD4+")$count, c(300L, 300L))

  expect_message(out <- check_workspace(s), "fits the data")
  expect_identical(out, s)
  skip_if_not_installed("tidylayouts")
  expect_s3_class(plot_gating_scheme(s, "CD4 T"), "tidylayout")
})

test_that("a lost workspace gives an error, not a silent fallback", {
  s <- cluster_samples()
  expect_error(get_frequencies(s), "No workspace to use")
  expect_error(get_mfi(s, CD4), "No workspace to use")
  expect_error(plot_events(s, CD4, population = "CD4 T"), "No workspace to use")
  expect_error(plot_gating_scheme(s), "No workspace to use")
  # Plots without a population don't need a workspace.
  expect_s3_class(plot_events(s, CD4, CD8), "tidyplot")
})

test_that("workspace verbs update the workspace attached to samples", {
  s <- cluster_samples()
  expect_message(
    a <- add_gate(s, "Cells", gate_rectangle(FSC_A, SSC_A, xmin = 5e4)),
    "starting a new one"
  )
  expect_s3_class(a, "cyto_tbl")
  expect_equal(get_workspace(a)$gates$gate, "Cells")
  # Channel transforms were set up from the samples.
  expect_setequal(get_workspace(a)$channels$channel, c("FSC_A", "SSC_A", "CD4", "CD8", "Time"))

  b <- a |>
    add_gate(gate = gate_quadrant(CD4, CD8, center = c(1000, 1000))) |>
    add_population("CD4 T", "Cells > CD4+CD8-") |>
    adjust_gate("Cells", gate_rectangle(FSC_A, SSC_A, xmin = 6e4), sample = "s1")
  expect_equal(get_frequencies(b, "CD4 T")$count, c(300L, 300L))
  expect_true("s1" %in% get_workspace(b)$vertices$sample)
  c2 <- b |> remove_population("CD4 T") |> remove_gate("Cells")
  expect_false("Cells" %in% get_workspace(c2)$gates$gate)

  # Same result as building the workspace on its own.
  g <- new_workspace(s) |>
    add_gate("Cells", gate_rectangle(FSC_A, SSC_A, xmin = 5e4))
  expect_identical(get_workspace(a), g)

  expect_error(add_gate(mtcars, "x", gate_interval(CD4, min = 1)), "must be a workspace")
  expect_error(remove_gate(set_workspace(s, new_workspace()), "nope"), "Can't find gate")
})

test_that("write_workspace writes the workspace attached to samples", {
  s <- cluster_samples() |> set_workspace(cluster_workspace())
  dir <- withr_local_dir()
  expect_identical(write_workspace(s, dir), s)
  expect_identical(read_workspace(dir), cluster_workspace())
  expect_error(write_workspace(cluster_samples(), dir), "No workspace to use")
})
