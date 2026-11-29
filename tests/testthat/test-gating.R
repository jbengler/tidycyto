square <- data.frame(x = c(0, 100, 100, 0), y = c(0, 0, 100, 100))

example_gating <- function() {
  new_gating() |>
    add_gate("Cells", gate_polygon(FSC_A, SSC_A, square)) |>
    add_gate("CD3+", gate_interval(CD3, min = 1000)) |>
    add_gate(gate = gate_quadrant(CD4, Foxp3, center = c(5000, 800))) |>
    add_population("Tregs", "Cells > CD3+ > CD4+Foxp3+") |>
    add_population("Tconv", c("Cells", "CD3+", "CD4+Foxp3-")) |>
    add_population("Not CD3", "Cells > !CD3+")
}

test_that("gate constructors validate input", {
  g <- gate_polygon(CD4, "Foxp3", square)
  expect_equal(g$x, "CD4")
  expect_equal(g$y, "Foxp3")
  expect_equal(nrow(g$vertices), 4)
  expect_equal(gate_polygon(CD4, CD8, as.matrix(square))$vertices, g$vertices)
  expect_error(gate_polygon(CD4, CD8, square[1:2, ]), "at least three")
  expect_error(gate_polygon(CD4, CD8, data.frame(x = c(1, NA, 3), y = 1:3)), "finite")

  r <- gate_rectangle(FSC_A, SSC_A, xmin = 5e4)
  expect_equal(r$vertices$x, c(5e4, Inf))
  expect_error(gate_rectangle(FSC_A, SSC_A, xmin = 10, xmax = 5), "smaller")

  i <- gate_interval(CD25, min = 2000)
  expect_true(is.na(i$y))
  expect_equal(i$vertices$x, c(2000, Inf))

  q <- gate_quadrant(CD4, CD8, center = c(3000, 2000))
  expect_equal(q$names, c("CD4+CD8+", "CD4-CD8+", "CD4-CD8-", "CD4+CD8-"))
  expect_error(gate_quadrant(CD4, CD8, center = 3000), "two finite")
  expect_error(gate_quadrant(CD4, CD8, center = c(1, 2), names = c("a", "a", "b", "c")), "four different")

  expect_error(gate_interval(CD4, x_transform = "log"), "transform")
  expect_equal(gate_interval(CD4, x_transform = "linear")$x_transform$params$type, "linear")
  expect_match(format(q), "quadrant gate")
})

test_that("gates and populations build tidy tables", {
  g <- example_gating()
  expect_true(is_gating(g))
  expect_equal(g$gates$gate, c("Cells", "CD3+", "CD4+Foxp3+", "CD4-Foxp3+", "CD4-Foxp3-", "CD4+Foxp3-"))
  expect_equal(unique(g$gates$gate_set[g$gates$type == "quadrant"]), "CD4+Foxp3+")
  expect_equal(g$gates$quadrant[3:6], c("x+y+", "x-y+", "x-y-", "x+y-"))
  expect_equal(nrow(g$vertices), 4 + 2 + 4)
  for (tab in list(g$gates, g$vertices, g$populations, g$channels)) {
    expect_s3_class(tab, "tbl_df")
    expect_false(any(vapply(tab, is.list, logical(1))))
  }

  p <- g$populations[g$populations$population == "Not CD3", ]
  expect_equal(p$gate, c("Cells", "CD3+"))
  expect_equal(p$negate, c(FALSE, TRUE))
  expect_equal(g$populations$gate[g$populations$population == "Tconv"], c("Cells", "CD3+", "CD4+Foxp3-"))
})

test_that("channel transforms come from the gating or defaults", {
  g <- example_gating()
  expect_equal(g$channels$transform[g$channels$channel == "FSC_A"], "linear")
  expect_equal(g$channels$transform[g$channels$channel == "CD4"], "logicle")
  expect_equal(g$gates$x_transform[g$gates$gate == "Cells"], "linear")
  expect_equal(g$gates$y_transform[g$gates$gate == "CD3+"], NA_character_)

  w1 <- new_gating() |> add_gate("A", gate_interval(CD4, min = 1, x_transform = transform_logicle(w = 1)))
  expect_equal(w1$gates$x_w, 1)
  expect_equal(w1$channels$w, 1)
  w2 <- add_gate(w1, "B", gate_interval(CD4, min = 2))
  expect_equal(w2$gates$x_w[2], 1)

  tr <- transform_from_row(w1$gates[1, ], "x_")
  expect_equal(tr$params$w, 1)
  expect_equal(tr$transform(1000), transform_logicle(w = 1)$transform(1000))
})

test_that("new_gating estimates channel transforms from samples", {
  dir <- withr_local_dir()
  write_test_fcs(file.path(dir, "a.fcs"), test_matrix(), markers = c(NA, NA, "CD4", "CD8", NA))
  g <- new_gating(read_fcs(dir))
  expect_equal(g$channels$channel, c("FSC_A", "SSC_A", "CD4", "CD8", "Time"))
  expect_equal(g$channels$transform, c("linear", "linear", "logicle", "logicle", "linear"))
  expect_true(g$channels$w[3] > 0)
  expect_equal(g$channels$w[3], round(g$channels$w[3], 3))
})

test_that("adding, adjusting and removing gates and populations", {
  g <- example_gating()
  expect_error(add_gate(g, "Cells", gate_interval(CD4, min = 1)), "already exist")
  expect_error(add_gate(g, "a > b", gate_interval(CD4, min = 1)), "can't contain")
  expect_error(add_gate(g, gate = gate_interval(CD4, min = 1)), "single, non-empty")
  expect_error(add_population(g, "Tregs", "Cells"), "already exists")
  expect_error(add_population(g, "X", "Cells > Nope"), "Can't find gate")
  expect_error(add_population(g, "X", "Cells > CD3+ > CD3+"), "twice")

  a <- adjust_gate(g, "CD3+", gate_interval(CD3, min = 2000), sample = c("s1", "s2"))
  v <- a$vertices[a$vertices$gate == "CD3+", ]
  expect_equal(nrow(v), 6)
  expect_equal(v$x[v$sample %in% "s1"], c(2000, Inf))
  expect_equal(v$x[is.na(v$sample)], c(1000, Inf))

  a2 <- adjust_gate(a, "CD3+", gate_interval(CD3, min = 3000), sample = "s1")
  expect_equal(a2$vertices$x[a2$vertices$gate == "CD3+" & a2$vertices$sample %in% "s1"], c(3000, Inf))
  expect_equal(nrow(a2$vertices[a2$vertices$gate == "CD3+", ]), 6)

  d <- adjust_gate(g, "CD3+", gate_interval(CD3, min = 1500))
  expect_equal(d$vertices$x[d$vertices$gate == "CD3+"], c(1500, Inf))

  q <- adjust_gate(g, "CD4-Foxp3-", gate_quadrant(CD4, Foxp3, center = c(6000, 900)), sample = "s1")
  qv <- q$vertices[q$vertices$sample %in% "s1", ]
  expect_equal(sort(qv$gate), sort(g$gates$gate[3:6]))
  expect_true(all(qv$x == 6000))

  expect_error(adjust_gate(g, "CD3+", gate_interval(CD4, min = 1)), "same channels")
  expect_error(adjust_gate(g, "Nope", gate_interval(CD4, min = 1)), "Can't find gate")

  expect_error(remove_gate(g, "CD3+"), "used by")
  r <- g |> remove_population(c("Tregs", "Tconv", "Not CD3")) |> remove_gate("CD3+")
  expect_false("CD3+" %in% r$gates$gate)
  expect_false("CD3+" %in% r$vertices$gate)
  expect_error(remove_population(g, "Nope"), "Can't find population")
})

test_that("gating prints as a tree", {
  out <- cli::ansi_strip(capture.output(print(example_gating())))
  expect_match(out[1], "6 gates, 3 cell types")
  expect_true(any(grepl("CD4+Foxp3+  [Tregs]", out, fixed = TRUE)))
  expect_true(any(grepl("!CD3+  [Not CD3]", out, fixed = TRUE)))
  expect_true(any(grepl("Gates:", out, fixed = TRUE)))
  expect_match(format(new_gating()), "0 gates")
})

test_that("write_gating and read_gating round-trip exactly", {
  g <- example_gating() |>
    add_gate("Odd", gate_polygon(CD8, CD25, data.frame(x = c(pi, 1 / 3, 1e5 / 7), y = c(-1 / 7, 2, 3)))) |>
    adjust_gate("CD3+", gate_interval(CD3, min = 1234.5678), sample = "sample, with comma")
  dir <- withr_local_dir()
  write_gating(g, dir)
  expect_setequal(list.files(dir), c("gates.csv", "vertices.csv", "populations.csv", "channels.csv"))
  expect_identical(read_gating(dir), g)

  empty_dir <- file.path(dir, "empty")
  write_gating(new_gating(), empty_dir)
  expect_identical(read_gating(empty_dir), new_gating())

  unlink(file.path(dir, "gates.csv"))
  expect_error(read_gating(dir), "gates.csv")
  expect_error(read_gating(file.path(dir, "nope")), "Can't find folder")
})

test_that("format_exact writes every double so that R reads it back exactly", {
  set.seed(2)
  x <- c(runif(5000) * 10^runif(5000, -8, 8), 0, -0.1, 1 / 3, Inf, -Inf, NA)
  expect_identical(as.numeric(format_exact(x)), x)
  expect_equal(format_exact(c(1000, 0.5)), c("1000", "0.5"))
})

test_that("validate_gating catches inconsistent tables", {
  g <- example_gating()
  bad <- g
  bad$populations$gate[1] <- "Nope"
  expect_error(validate_gating(bad), "unknown gates")
  bad <- g
  bad$vertices <- bad$vertices[bad$vertices$gate != "Cells", ]
  expect_error(validate_gating(bad), "without default vertices")
})

test_that("adjust_channel sets transforms and decades for the experiment", {
  g <- example_gating()
  a <- adjust_channel(g, CD4, transform = transform_logicle(w = 1.5), decades = c(2, 5))
  row <- a$channels[a$channels$channel == "CD4", ]
  expect_equal(row$w, 1.5)
  expect_equal(c(row$decades_neg, row$decades_pos), c(2, 5))
  expect_equal(channel_decades(a, "CD4"), c(2, 5))
  # Gates keep the transform they were drawn in.
  expect_identical(a$gates, g$gates)
  # NULL keeps, c(NA, NA) resets.
  b <- adjust_channel(a, CD4, decades = c(NA, NA))
  expect_null(channel_decades(b, "CD4"))
  expect_equal(b$channels$w[b$channels$channel == "CD4"], 1.5)
  expect_equal(adjust_channel(a, "CD4", transform = "linear")$channels$transform[a$channels$channel == "CD4"], "linear")
  # Unknown channels are added.
  expect_true("CD25" %in% adjust_channel(g, CD25, decades = c(1, 4))$channels$channel)
  expect_error(adjust_channel(g, CD4, decades = c(-1, 5)), "whole numbers")
  expect_error(adjust_channel(g, CD4, transform = "log"), "transform")
})

test_that("channel decades round-trip, and older gatings without them still read", {
  g <- example_gating() |> adjust_channel(CD4, decades = c(3, NA))
  dir <- withr_local_dir()
  write_gating(g, dir)
  expect_identical(read_gating(dir), g)
  ch <- utils::read.csv(file.path(dir, "channels.csv"), check.names = FALSE)
  utils::write.csv(ch[setdiff(names(ch), c("decades_neg", "decades_pos"))], file.path(dir, "channels.csv"), row.names = FALSE)
  old <- read_gating(dir)
  expect_true(all(is.na(old$channels$decades_neg)))
})

test_that("gatings from older versions are upgraded when used", {
  g <- example_gating()
  old <- g
  old$channels$decades_neg <- NULL
  old$channels$decades_pos <- NULL
  expect_identical(check_gating_arg(old), g)
  s <- cluster_samples()
  expect_no_error(plot_cells(s, CD4, CD8, gating = old))
  expect_true("decades_neg" %in% names(get_gating(set_gating(s, g))$channels))
})

test_that("gating verbs work on gatings from older versions", {
  old <- example_gating()
  old$channels$decades_neg <- NULL
  old$channels$decades_pos <- NULL
  a <- adjust_channel(old, CD4, decades = c(2, 5))
  expect_equal(channel_decades(a, "CD4"), c(2, 5))
})
