# 1000 events with known populations:
#   100 debris (FSC 1e3), 900 cells (FSC 1e5), of which
#   300 CD4+CD8- (1e4, 10), 200 CD4-CD8+ (10, 1e4), 400 CD4-CD8- (10, 10).
cluster_matrix <- function(shift = 0) {
  n <- c(debris = 100, cd4 = 300, cd8 = 200, dn = 400)
  type <- rep(names(n), n)
  jitter <- (seq_along(type) %% 7) - 3
  cbind(
    "FSC-A" = ifelse(type == "debris", 1e3, 1e5) + jitter,
    "SSC-A" = 5e4 + jitter,
    "FL1-A" = ifelse(type == "cd4", 1e4, 10) + jitter + shift,
    "FL2-A" = ifelse(type == "cd8", 1e4, 10) + jitter,
    "Time" = seq_along(type)
  )
}

cluster_samples <- function(env = parent.frame()) {
  dir <- withr_local_dir(env)
  markers <- c(NA, NA, "CD4", "CD8", NA)
  write_test_fcs(file.path(dir, "s1.fcs"), cluster_matrix(), markers = markers)
  write_test_fcs(file.path(dir, "s2.fcs"), cluster_matrix(), markers = markers)
  read_fcs(dir)
}

cluster_gating <- function() {
  new_gating() |>
    add_gate("Cells", gate_rectangle(FSC_A, SSC_A, xmin = 5e4)) |>
    add_gate(gate = gate_quadrant(CD4, CD8, center = c(1000, 1000))) |>
    add_gate("CD4+", gate_interval(CD4, min = 1000)) |>
    add_population("CD4 T", "Cells > CD4+CD8-") |>
    add_population("CD8 T", "Cells > CD4-CD8+") |>
    add_population("Not CD4", "Cells > !CD4+")
}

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
  f <- get_frequencies(s, cluster_gating())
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
  g <- cluster_gating()
  f <- get_frequencies(s[1, ], g, c("Cells", "Cells > CD4+", "CD4+CD8-"))
  expect_equal(f$population, c("Cells", "Cells > CD4+", "CD4+CD8-"))
  expect_equal(f$count, c(900L, 300L, 300L))
  expect_equal(f$parent, c("All events", "Cells", "All events"))

  r <- get_frequencies(s[1, ], g, c("CD4 T", "CD4+CD8-"), of = "Cells")
  expect_equal(r$reference, c("Cells", "Cells"))
  expect_equal(r$reference_count, c(900L, 900L))
  expect_equal(r$percent_of_reference, c(100 * 300 / 900, NA))

  expect_error(get_frequencies(s, g, "Nope"), "Can't find population")
  expect_error(get_frequencies(s, new_gating()), "no cell types")
})

test_that("per-sample gate adjustments apply to their sample only", {
  s <- cluster_samples()
  g <- cluster_gating() |>
    adjust_gate("CD4+", gate_interval(CD4, min = 20000), sample = "s2")
  f <- get_frequencies(s, g, "Cells > CD4+")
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
  g_lin <- new_gating() |>
    add_gate("T", gate_polygon(CD4, CD8, tri, x_transform = "linear", y_transform = "linear")) |>
    add_population("T", "T")
  g_log <- new_gating() |>
    add_gate("T", gate_polygon(CD4, CD8, tri, x_transform = transform_logicle(w = 0.5), y_transform = transform_logicle(w = 0.5))) |>
    add_population("T", "T")
  expect_equal(get_frequencies(p, g_lin)$count, 10L)
  expect_equal(get_frequencies(p, g_log)$count, 0L)
})

test_that("MFI summarises markers per population", {
  s <- cluster_samples()
  mfi <- get_mfi(s[1, ], cluster_gating(), CD4, CD8, populations = c("CD4 T", "CD8 T"))
  expect_equal(nrow(mfi), 4)
  expect_equal(mfi$marker, c("CD4", "CD8", "CD4", "CD8"))
  expect_equal(mfi$value, c(1e4, 10, 10, 1e4), tolerance = 1e-3)
  expect_equal(mfi$count, c(300L, 300L, 200L, 200L))
  expect_equal(unique(mfi$statistic), "median")
  expect_equal(get_mfi(s[1, ], cluster_gating(), CD4, populations = "CD4 T", statistic = "mean")$value, 1e4, tolerance = 1e-2)

  empty <- cluster_gating() |> adjust_gate("CD4+", gate_interval(CD4, min = 1e6))
  expect_true(is.na(get_mfi(s[1, ], empty, CD4, populations = "Cells > CD4+")$value))
  expect_error(get_mfi(s, cluster_gating()), "at least one marker")
})

test_that("get_cells returns the events of a population", {
  s <- cluster_samples()
  g <- cluster_gating()
  ev <- get_cells(s, CD4, CD8, gating = g, population = "CD8 T")
  expect_equal(nrow(ev), 400)
  expect_true(all(ev$CD8 > 1000))
  expect_equal(nrow(get_cells(s, CD4, gating = g, population = "CD8 T", max_events = 50)), 100)
  expect_error(get_cells(s, CD4, population = "CD8 T"), "needs a")
})

test_that("gate masks are cached", {
  s <- cluster_samples()
  clear_cache()
  get_frequencies(s, cluster_gating())
  n <- sum(startsWith(names(the$cache), "gate#"))
  expect_gt(n, 0)
  get_frequencies(s, cluster_gating())
  expect_equal(sum(startsWith(names(the$cache), "gate#")), n)
})

test_that("gates on unknown channels give an informative error", {
  s <- cluster_samples()
  g <- new_gating() |> add_gate("X", gate_interval(Foxp3, min = 1)) |> add_population("X", "X")
  expect_error(get_frequencies(s, g), "doesn't have")
})
