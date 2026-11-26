test_that("read_fcs returns a cytometry tibble without gating", {
  s <- cluster_samples()
  expect_s3_class(s, "cyto_tbl")
  expect_s3_class(s, "tbl_df")
  expect_null(get_gating(s))
  header <- tbl_sum(s)
  expect_equal(names(header), c("A cytometry tibble", "Gating"))
  expect_match(header[["Gating"]], "none")
})

test_that("set_gating attaches, replaces and detaches a gating", {
  s <- cluster_samples()
  g <- cluster_gating()
  a <- set_gating(s, g)
  expect_identical(get_gating(a), g)
  expect_match(tbl_sum(a)[["Gating"]], "6 gates, 3 cell types \\(CD4 T, CD8 T, Not CD4\\)")
  g2 <- remove_population(g, "Not CD4")
  expect_identical(get_gating(set_gating(a, g2)), g2)
  expect_null(get_gating(set_gating(a, NULL)))
  expect_error(set_gating(s, "nope"), "must be a gating")
  expect_output(print(a), "Gating: +6 gates")
})

test_that("dplyr verbs keep the gating", {
  skip_if_not_installed("dplyr")
  s <- cluster_samples() |> set_gating(cluster_gating())
  s$condition <- c("ctrl", "treated")
  g <- get_gating(s)
  keep <- function(x) {
    expect_s3_class(x, "cyto_tbl")
    expect_identical(get_gating(x), g)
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

test_that("bind_rows keeps a common gating and refuses different ones", {
  skip_if_not_installed("dplyr")
  s <- cluster_samples()
  g <- cluster_gating()
  a <- set_gating(s, g)
  both <- dplyr::bind_rows(a[1, ], a[2, ])
  expect_s3_class(both, "cyto_tbl")
  expect_identical(get_gating(both), g)
  expect_equal(nrow(both), 2)
  expect_identical(get_gating(dplyr::bind_rows(a[1, ], s[2, ])), g)
  other <- set_gating(s, remove_population(g, "Not CD4"))
  expect_error(dplyr::bind_rows(a, other), "different gatings")
  expect_identical(get_gating(vctrs::vec_rbind(a, a)), g)
})

test_that("functions use the attached gating, explicit gating wins", {
  s <- cluster_samples() |> set_gating(cluster_gating())
  f <- get_frequencies(s, "CD4 T")
  expect_equal(f$count, c(300L, 300L))
  expect_equal(get_mfi(s, CD4, populations = "CD4 T")$count, c(300L, 300L))
  expect_equal(nrow(get_cells(s, CD4, population = "CD8 T")), 400)
  p <- plot_cells(s, CD4, CD8, population = "Cells")
  expect_true(any(vapply(p$layers, function(l) inherits(l$stat, "StatGateFraction"), logical(1))))

  other <- cluster_gating() |>
    adjust_gate("CD4+", gate_interval(CD4, min = 1e6))
  expect_equal(get_frequencies(s, "Cells > CD4+", gating = other)$count, c(0L, 0L))
  expect_equal(get_frequencies(s, "Cells > CD4+")$count, c(300L, 300L))

  expect_message(out <- check_gating(s), "fits the data")
  expect_identical(out, s)
  skip_if_not_installed("tidylayouts")
  expect_s3_class(plot_gating_scheme(s, "CD4 T"), "tidylayout")
})

test_that("a lost gating gives an error, not a silent fallback", {
  s <- cluster_samples()
  expect_error(get_frequencies(s), "No gating to use")
  expect_error(get_mfi(s, CD4), "No gating to use")
  expect_error(plot_cells(s, CD4, population = "CD4 T"), "No gating to use")
  expect_error(plot_gating_scheme(s), "No gating to use")
  # Plots without a population don't need a gating.
  expect_s3_class(plot_cells(s, CD4, CD8), "tidyplot")
})

test_that("gating verbs update the gating attached to samples", {
  s <- cluster_samples()
  expect_message(
    a <- add_gate(s, "Cells", gate_rectangle(FSC_A, SSC_A, xmin = 5e4)),
    "starting a new one"
  )
  expect_s3_class(a, "cyto_tbl")
  expect_equal(get_gating(a)$gates$gate, "Cells")
  # Channel transforms were set up from the samples.
  expect_setequal(get_gating(a)$channels$channel, c("FSC_A", "SSC_A", "CD4", "CD8", "Time"))

  b <- a |>
    add_gate(gate = gate_quadrant(CD4, CD8, center = c(1000, 1000))) |>
    add_population("CD4 T", "Cells > CD4+CD8-") |>
    adjust_gate("Cells", gate_rectangle(FSC_A, SSC_A, xmin = 6e4), sample = "s1")
  expect_equal(get_frequencies(b, "CD4 T")$count, c(300L, 300L))
  expect_true("s1" %in% get_gating(b)$vertices$sample)
  c2 <- b |> remove_population("CD4 T") |> remove_gate("Cells")
  expect_false("Cells" %in% get_gating(c2)$gates$gate)

  # Same result as building the gating on its own.
  g <- new_gating(s) |>
    add_gate("Cells", gate_rectangle(FSC_A, SSC_A, xmin = 5e4))
  expect_identical(get_gating(a), g)

  expect_error(add_gate(mtcars, "x", gate_interval(CD4, min = 1)), "must be a gating")
  expect_error(remove_gate(set_gating(s, new_gating()), "nope"), "Can't find gate")
})

test_that("write_gating writes the gating attached to samples", {
  s <- cluster_samples() |> set_gating(cluster_gating())
  dir <- withr_local_dir()
  expect_identical(write_gating(s, dir), s)
  expect_identical(read_gating(dir), cluster_gating())
  expect_error(write_gating(cluster_samples(), dir), "No gating to use")
})
