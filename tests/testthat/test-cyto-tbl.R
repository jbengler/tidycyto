test_that("read_fcs returns plain samples", {
  s <- cluster_samples()
  expect_s3_class(s, "cyto_tbl")
  expect_s3_class(s, "tbl_df")
  expect_null(data_entries(s))
  expect_equal(names(tbl_sum(s)), "Cytometry samples")
})

test_that("cyto_data makes samples data and records its input", {
  fcs <- cluster_samples()
  d <- cyto_data(fcs)
  expect_s3_class(d, "cyto_tbl")
  w <- data_entries(d)
  expect_identical(w$input, quote(fcs))
  expect_equal(w$start, "files")
  expect_equal(nrow(w$gates), 0)
  # Nothing is estimated: no channel settings.
  expect_equal(nrow(w$channels), 0)
  expect_identical(data_entries(fcs |> cyto_data())$input, quote(fcs))
  expect_identical(data_entries(cyto_data(fcs[1, ]))$input, quote(fcs[1, ]))
  expect_error(cyto_data(d), "data already")
  expect_error(cyto_data(mtcars), "read_fcs")

  a <- attach_entries(fcs, cluster_entries())
  expect_equal(names(tbl_sum(a)), c("Cytometry data", "Gates", "Compensation"))
  expect_match(tbl_sum(a)[["Gates"]], "6 gates, 3 populations")
  expect_match(tbl_sum(a)[["Compensation"]], "not compensated")
  # Printing shows the gating tree after the samples.
  expect_output(print(a), "Gates: +6 gates")
  expect_output(print(a), "CD4 T")
})

test_that("dplyr verbs keep the entries", {
  skip_if_not_installed("dplyr")
  s <- cluster_samples() |> attach_entries(cluster_entries())
  s$condition <- c("ctrl", "treated")
  g <- data_entries(s)
  keep <- function(x) {
    expect_s3_class(x, "cyto_tbl")
    expect_identical(data_entries(x), g)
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

test_that("bind_rows keeps common entries and refuses different ones", {
  skip_if_not_installed("dplyr")
  s <- cluster_samples()
  g <- cluster_entries()
  a <- attach_entries(s, g)
  both <- dplyr::bind_rows(a[1, ], a[2, ])
  expect_s3_class(both, "cyto_tbl")
  expect_identical(data_entries(both), g)
  expect_equal(nrow(both), 2)
  expect_identical(data_entries(dplyr::bind_rows(a[1, ], s[2, ])), g)
  other <- attach_entries(s, remove_population(g, "Not CD4"))
  expect_error(dplyr::bind_rows(a, other), "different entries")
  expect_identical(data_entries(vctrs::vec_rbind(a, a)), g)
})

test_that("functions use the data's entries", {
  s <- cluster_samples() |> attach_entries(cluster_entries())
  f <- get_frequencies(s, "CD4 T")
  expect_equal(f$count, c(300L, 300L))
  expect_equal(get_mfi(s, CD4, populations = "CD4 T")$count, c(300L, 300L))
  expect_equal(nrow(get_events(s, CD4, population = "CD8 T")), 400)
  p <- plot_events(s, CD4, CD8, population = "Cells")
  expect_true(any(vapply(p$layers, function(l) inherits(l$stat, "StatGateFraction"), logical(1))))

  # An alternative is a second data object.
  other <- s |> adjust_gate("CD4+", gate_interval(CD4, min = 1e6))
  expect_equal(get_frequencies(other, "Cells > CD4+")$count, c(0L, 0L))
  expect_equal(get_frequencies(s, "Cells > CD4+")$count, c(300L, 300L))

  expect_message(out <- check_data(s), "fit the samples")
  expect_identical(out, s)
  skip_if_not_installed("tidylayouts")
  expect_s3_class(plot_gating_scheme(s, "CD4 T"), "tidylayout")
})

test_that("plain samples give an error where gates are needed, not a silent fallback", {
  s <- cluster_samples()
  expect_error(get_frequencies(s), "cyto_data")
  expect_error(get_mfi(s, CD4), "cyto_data")
  expect_error(plot_events(s, CD4, population = "CD4 T"), "cyto_data")
  expect_error(plot_gating_scheme(s), "cyto_data")
  # Quick looks without a population work on plain samples.
  expect_s3_class(plot_events(s, CD4, CD8), "tidyplot")
})

test_that("verbs update the data's entries", {
  s <- cluster_samples()
  expect_error(add_gate(s, "Cells", gate_rectangle(FSC_A, SSC_A, xmin = 5e4)), "cyto_data")
  a <- cyto_data(s) |> add_gate("Cells", gate_rectangle(FSC_A, SSC_A, xmin = 5e4))
  expect_s3_class(a, "cyto_tbl")
  expect_equal(data_entries(a)$gates$gate, "Cells")
  # Channels get their default transforms, nothing estimated.
  expect_setequal(data_entries(a)$channels$channel, c("FSC_A", "SSC_A"))

  b <- a |>
    add_gate(gate = gate_quadrant(CD4, CD8, center = c(1000, 1000))) |>
    add_population("CD4 T", "Cells > CD4+CD8-") |>
    adjust_gate("Cells", gate_rectangle(FSC_A, SSC_A, xmin = 6e4), sample = "s1")
  expect_equal(get_frequencies(b, "CD4 T")$count, c(300L, 300L))
  expect_true("s1" %in% data_entries(b)$vertices$sample)
  c2 <- b |> remove_population("CD4 T") |> remove_gate("Cells")
  expect_false("Cells" %in% data_entries(c2)$gates$gate)
  # The recorded input stays.
  expect_identical(data_entries(c2)$input, quote(s))

  expect_error(add_gate(mtcars, "x", gate_interval(CD4, min = 1)), "cyto_data")
  expect_error(remove_gate(cyto_data(s), "nope"), "Can't find gate")
})
