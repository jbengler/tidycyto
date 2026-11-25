test_that("facs_plot builds 2D and histogram plots", {
  dir <- withr_local_dir()
  write_test_fcs(file.path(dir, "a.fcs"), test_matrix(), markers = c(NA, NA, "CD4", "CD8", NA))
  write_test_fcs(file.path(dir, "b.fcs"), test_matrix(), markers = c(NA, NA, "CD4", "CD8", NA))
  s <- read_fcs(dir)

  p <- facs_plot(s, CD4, CD8)
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  d <- b$data[[1]]
  expect_equal(nrow(d), 2 * 256^2)
  expect_equal(sum(d$count), 2 * 1000)
  expect_equal(b$layout$panel_scales_x[[1]]$facs_transform$params$type, "logicle")

  h <- ggplot2::ggplot_build(facs_plot(s[1, ], FSC_A))
  expect_equal(max(h$data[[1]]$y), 100)
  expect_equal(h$layout$panel_scales_x[[1]]$facs_transform$params$type, "linear")

  a <- ggplot2::ggplot_build(facs_plot(s, CD4, CD8, x_transform = "arcsinh", y_transform = logicle_transform(w = 1)))
  expect_equal(a$layout$panel_scales_x[[1]]$facs_transform$params$type, "arcsinh")
  expect_equal(a$layout$panel_scales_y[[1]]$facs_transform$params$w, 1)

  expect_error(facs_plot(s, CD4, CD8, x_transform = "log"), "Unknown transform")
  expect_no_error(ggplot2::ggplotGrob(p))
})

test_that("facs_plot renders the demo files", {
  skip_if_no_demo()
  s <- read_fcs(demo_dir())
  expect_no_error(ggplot2::ggplotGrob(facs_plot(s[1:2, ], CD4, Foxp3)))
})
