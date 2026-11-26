test_samples <- function(env = parent.frame()) {
  dir <- withr_local_dir(env)
  write_test_fcs(file.path(dir, "a.fcs"), test_matrix(), markers = c(NA, NA, "CD4", "CD8", NA),
                 extra = list("GROUP" = "ctrl"))
  write_test_fcs(file.path(dir, "b.fcs"), test_matrix(), markers = c(NA, NA, "CD4", "CD8", NA),
                 extra = list("GROUP" = "treated"))
  read_fcs(dir, keywords = "GROUP")
}

built <- function(p) suppressWarnings(ggplot2::ggplot_build(p))
x_tr <- function(p) built(p)$layout$panel_scales_x[[1]]$get_transformation()
y_tr <- function(p) built(p)$layout$panel_scales_y[[1]]$get_transformation()

test_that("plot_cells returns a tidyplot with density raster and biexponential axes", {
  s <- test_samples()
  p <- plot_cells(s, CD4, CD8)
  expect_s3_class(p, "tidyplot")
  b <- built(p)
  d <- b$data[[1]]
  expect_equal(nrow(d), 2 * 256^2)
  expect_equal(sum(d$count), 2 * 1000)
  expect_false(all(is.na(d$fill)))
  expect_equal(length(unique(stats::na.omit(d$fill))) > 1, TRUE)
  expect_equal(x_tr(p)$params$type, "logicle")
  expect_equal(nrow(b$layout$layout), 2)
  expect_no_error(ggplot2::ggplotGrob(p))

  h <- plot_cells(s[1, ], FSC_A)
  expect_equal(max(built(h)$data[[1]]$y), 100)
  expect_equal(x_tr(h)$params$type, "linear")

  a <- plot_cells(s, CD4, CD8, x_transform = "arcsinh", y_transform = transform_logicle(w = 1))
  expect_equal(x_tr(a)$params$type, "arcsinh")
  expect_equal(y_tr(a)$params$w, 1)
  expect_error(plot_cells(s, CD4, CD8, x_transform = "log"), "Unknown transform")
})

test_that("decades trim the limits, not the transform", {
  s <- test_samples()
  p <- plot_cells(s, CD4, CD8, y_decades = c(2, 4))
  expect_equal(p$tidyplot$limits_y, c(-100, 1e4))
  expect_equal(y_tr(p)$params, y_tr(plot_cells(s, CD4, CD8))$params)
  expect_equal(plot_cells(s, CD4, CD8, x_decades = c(0, NA))$tidyplot$limits_x[1], 0)
  expect_error(plot_cells(s, CD4, CD8, y_decades = c(-2, 5)), "whole numbers")
  expect_error(plot_cells(s, CD4, CD8, y_decades = 5), "c\\(neg, pos\\)")
  expect_error(plot_cells(s, FSC_A, CD8, x_decades = c(2, 5)), "linear")
})

test_that("tidyplots verbs keep the biexponential axes", {
  s <- test_samples()
  p <- plot_cells(s, CD4, CD8) |>
    adjust_x_axis_title("CD4 (A)") |>
    adjust_y_axis(limits = decades(1, 5)) |>
    adjust_size(25, 20) |>
    adjust_font(9) |>
    split_plot(by = group)
  expect_s3_class(p, "tidyplot")
  expect_equal(x_tr(p)$params$type, "logicle")
  expect_equal(y_tr(p)$params$type, "logicle")
  expect_equal(ggplot2::get_labs(p)$x, "CD4 (A)")
  expect_equal(p$tidyplot$limits_y, c(-10, 1e5))
  expect_equal(nrow(built(p)$layout$layout), 2)
  expect_no_error(ggplot2::ggplotGrob(p))
})

test_that("plot_cells renders the demo files", {
  skip_if_no_demo()
  s <- read_fcs(demo_dir())
  expect_no_error(ggplot2::ggplotGrob(plot_cells(s[1:2, ], CD4, Foxp3, y_decades = c(2, 5))))
})
