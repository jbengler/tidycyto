test_that("point_in_polygon handles convex and concave polygons", {
  sq <- point_in_polygon(c(0.5, 1.5, -0.1, 0.5), c(0.5, 0.5, 0.5, 1.1), c(0, 1, 1, 0), c(0, 0, 1, 1))
  expect_equal(sq, c(TRUE, FALSE, FALSE, FALSE))
  # A "U" shape: the notch at (1.5, 2) is outside.
  ux <- c(0, 3, 3, 2, 2, 1, 1, 0)
  uy <- c(0, 0, 3, 3, 1, 1, 3, 3)
  expect_equal(point_in_polygon(c(0.5, 1.5, 2.5, 1.5), c(2, 2, 2, 0.5), ux, uy), c(TRUE, FALSE, TRUE, TRUE))
})

test_that("frequencies match the known clusters", {
  s <- cluster_samples()
  f <- get_frequencies(attach_entries(s, cluster_entries()))
  expect_equal(nrow(f), 6)
  s1 <- f[f$sample == "s1", ]
  expect_equal(s1$population, c("CD4 T", "CD8 T", "Not CD4"))
  expect_equal(s1$count, c(300L, 200L, 600L))
  expect_equal(s1$parent, rep("Cells", 3))
  expect_equal(s1$parent_count, rep(900L, 3))
  expect_equal(s1$total_count, rep(1000L, 3))
  expect_equal(s1$percent_of_parent, 100 * c(300, 200, 600) / 900)
  expect_equal(s1$percent_of_total, c(30, 20, 60))
  expect_true(all(c("n_events", "filepath") %in% names(f)))
})

test_that("paths, intermediate steps and references", {
  s <- cluster_samples()
  g <- cluster_entries()
  f <- get_frequencies(attach_entries(s[1, ], g), c("Cells", "Cells > CD4+", "CD4+CD8-"))
  expect_equal(f$population, c("Cells", "Cells > CD4+", "CD4+CD8-"))
  expect_equal(f$count, c(900L, 300L, 300L))
  expect_equal(f$parent, c("All events", "Cells", "All events"))

  r <- get_frequencies(attach_entries(s[1, ], g), c("CD4 T", "CD4+CD8-"), of = "Cells")
  expect_equal(r$reference, c("Cells", "Cells"))
  expect_equal(r$reference_count, c(900L, 900L))
  expect_equal(r$percent_of_reference, c(100 * 300 / 900, NA))

  expect_error(get_frequencies(attach_entries(s, g), "Nope"), "Can't find population")
  expect_error(get_frequencies(attach_entries(s, new_entries())), "no populations")
})

test_that("per-sample gate adjustments apply to their sample only", {
  s <- cluster_samples()
  g <- cluster_entries() |>
    adjust_gate("CD4+", gate_interval(CD4, min = 20000), sample = "s2")
  f <- get_frequencies(attach_entries(s, g), "Cells > CD4+")
  expect_equal(f$count, c(300L, 0L))
})

test_that("polygons are straight in the display space they were drawn in", {
  s <- cluster_samples()
  # Triangle with corners at (100, 100), (1e5, 100), (100, 1e5). The CD4+
  # cluster sits at (1e4, 10), below the triangle; test a point inside the
  # linear triangle but outside the logicle one instead.
  m <- cbind("FSC-A" = 1e5, "SSC-A" = 5e4, "FL1-A" = 3e4, "FL2-A" = 3e4, "Time" = 1)
  m <- m[rep(1, 10), , drop = FALSE]
  dir <- withr_local_dir()
  write_test_fcs(file.path(dir, "p.fcs"), m, markers = c(NA, NA, "CD4", "CD8", NA))
  p <- read_fcs(dir)
  tri <- data.frame(x = c(100, 1e5, 100), y = c(100, 100, 1e5))
  g_lin <- new_entries() |>
    add_gate("T", gate_polygon(CD4, CD8, tri, x_transform = "linear", y_transform = "linear")) |>
    add_population("T", "T")
  g_log <- new_entries() |>
    add_gate("T", gate_polygon(CD4, CD8, tri, x_transform = transform_logicle(w = 0.5), y_transform = transform_logicle(w = 0.5))) |>
    add_population("T", "T")
  expect_equal(get_frequencies(attach_entries(p, g_lin))$count, 10L)
  expect_equal(get_frequencies(attach_entries(p, g_log))$count, 0L)
})

test_that("MFI summarises markers per population", {
  s <- cluster_samples()
  mfi <- get_mfi(attach_entries(s[1, ], cluster_entries()), CD4, CD8, populations = c("CD4 T", "CD8 T"))
  expect_equal(nrow(mfi), 4)
  expect_equal(mfi$marker, c("CD4", "CD8", "CD4", "CD8"))
  expect_equal(mfi$value, c(1e4, 10, 10, 1e4), tolerance = 1e-3)
  expect_equal(mfi$count, c(300L, 300L, 200L, 200L))
  expect_equal(unique(mfi$statistic), "median")
  expect_equal(get_mfi(attach_entries(s[1, ], cluster_entries()), CD4, populations = "CD4 T", statistic = "mean")$value, 1e4, tolerance = 1e-2)

  empty <- cluster_entries() |> adjust_gate("CD4+", gate_interval(CD4, min = 1e6))
  expect_true(is.na(get_mfi(attach_entries(s[1, ], empty), CD4, populations = "Cells > CD4+")$value))
  all <- get_mfi(attach_entries(s[1, ], cluster_entries()), populations = "CD4 T")
  expect_equal(all$marker, get_channels(s[1, ])$name)
  expect_equal(all$value[all$marker == "CD4"], mfi$value[mfi$marker == "CD4" & mfi$population == "CD4 T"])
})

test_that("get_events returns the events of a population", {
  s <- cluster_samples()
  g <- cluster_entries()
  ev <- get_events(attach_entries(s, g), CD4, CD8, population = "CD8 T")
  expect_equal(nrow(ev), 400)
  expect_true(all(ev$CD8 > 1000))
  expect_equal(nrow(get_events(attach_entries(s, g), CD4, population = "CD8 T", max_events = 50)), 100)
  expect_error(get_events(s, CD4, population = "CD8 T"), "cyto_data")
})

test_that("gate masks are cached", {
  s <- cluster_samples()
  clear_cache()
  get_frequencies(attach_entries(s, cluster_entries()))
  n <- sum(startsWith(names(the$cache), "gate#"))
  expect_gt(n, 0)
  get_frequencies(attach_entries(s, cluster_entries()))
  expect_equal(sum(startsWith(names(the$cache), "gate#")), n)
})

test_that("gates on unknown channels give an informative error", {
  s <- cluster_samples()
  g <- new_entries() |> add_gate("X", gate_interval(Foxp3, min = 1)) |> add_population("X", "X")
  expect_error(get_frequencies(attach_entries(s, g)), "don't have")
  expect_error(get_events(attach_entries(s, g), CD4, population = "X"), "don't have")
})

test_that("check_data reports problems between gates and samples", {
  s <- cluster_samples()
  g <- cluster_entries()
  d <- attach_entries(s, g)
  expect_message(out <- check_data(d), "fit the samples")
  expect_identical(out, d)
  renamed <- adjust_gate(d, "CD4+", gate_interval(CD4, min = 2000), sample = c("s1", "old_name"))
  expect_warning(expect_message(check_data(renamed)), "old_name")
  wrong <- add_gate(d, "X", gate_interval(Foxp3, min = 1))
  expect_error(check_data(wrong), "Foxp3")
  expect_error(check_data(mtcars), "read_fcs")
  expect_error(check_data(s), "cyto_data")
})
