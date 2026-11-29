test_that("float data round-trips, both byte orders", {
  m <- test_matrix()
  for (endian in c("little", "big")) {
    path <- withr_local_file()
    write_test_fcs(path, m, markers = c(NA, NA, "CD4", "CD8", NA), endian = endian, spill = NULL)
    s <- read_fcs(path)
    expect_equal(s$n_events, nrow(m))
    expect_equal(s$cytometer, "TestCytometer")
    expect_equal(s$date, as.Date("2017-11-10"))
    ev <- get_events(s)
    expect_equal(unname(as.matrix(ev[c("FSC_A", "SSC_A", "CD4", "CD8", "Time")])), unname(m), tolerance = 1e-6)
  }
})

test_that("double and integer data are read", {
  m <- test_matrix()
  path <- withr_local_file()
  write_test_fcs(path, m, datatype = "D")
  expect_equal(unname(as.matrix(get_events(read_fcs(path))[c("FSC_A", "Time")])), unname(m[, c(1, 5)]))

  mi <- round(abs(m)) %% 65536
  write_test_fcs(path, mi, datatype = "I", bits = 16L, endian = "big")
  clear_cache()
  ev <- get_events(read_fcs(path), FSC_A, Time)
  expect_equal(ev$FSC_A, mi[, 1])
  expect_equal(ev$Time, mi[, 5])
})

test_that("channels are addressed by marker, detector or clean name", {
  path <- withr_local_file()
  write_test_fcs(path, test_matrix(), markers = c(NA, NA, "CD4", "CD8", NA))
  s <- read_fcs(path)
  ch <- get_channels(s)
  expect_equal(ch$name, c("FSC_A", "SSC_A", "CD4", "CD8", "Time"))
  expect_equal(ch$type, c("scatter", "scatter", "fluorescence", "fluorescence", "time"))
  a <- get_events(s, CD4)$CD4
  expect_equal(get_events(s, "FL1-A")$CD4, a)
  expect_equal(get_events(s, fl1_a)$CD4, a)
  expect_error(get_events(s, CD99), "Can't find channel")
})

test_that("the file's spillover matrix is read and used without a workspace", {
  m <- test_matrix()
  spill <- diag(2)
  spill[1, 2] <- 0.2
  dimnames(spill) <- list(c("FL1-A", "FL2-A"), c("FL1-A", "FL2-A"))
  raw <- m
  raw[, 3:4] <- m[, 3:4] %*% spill
  path <- withr_local_file()
  write_test_fcs(path, raw, spill = spill)
  s <- read_fcs(path)
  expect_equal(get_file_spillover(s), spill)
  # No workspace: the file's matrix.
  expect_equal(get_events(s, FL2_A)$FL2_A, m[, 4], tolerance = 1e-4)
  expect_equal(get_channels(s)$compensated, c(FALSE, FALSE, TRUE, TRUE, FALSE))
  # A workspace decides: here, no compensation.
  off <- set_workspace(s, new_workspace(s, spillover = "none"))
  expect_null(get_spillover(off))
  expect_equal(get_events(off, FL2_A)$FL2_A, raw[, 4], tolerance = 1e-4)
  expect_false(any(get_channels(off)$compensated))
})

test_that("keywords become columns and directories are expanded", {
  dir <- withr_local_dir()
  write_test_fcs(file.path(dir, "a.fcs"), test_matrix(), extra = list("TUBE NAME" = "tube a"))
  write_test_fcs(file.path(dir, "b.fcs"), test_matrix(), extra = list("TUBE NAME" = "tube b"))
  s <- read_fcs(dir, keywords = "TUBE NAME")
  expect_equal(s$sample, c("a", "b"))
  expect_equal(s$tube_name, c("tube a", "tube b"))
  expect_true(is_events(s$events))
  expect_match(format(s$events), "1,000 . 5")
  expect_equal(nrow(get_events(s, CD4 = FSC_A, max_events = 100)), 200)
})

test_that("bad input gives informative errors", {
  expect_error(read_fcs("does-not-exist.fcs"), "Can't find")
  path <- withr_local_file()
  writeLines("not an fcs file at all, just some text that is long enough", path)
  expect_error(read_fcs(path), "not an FCS file")
  expect_error(get_channels(mtcars), "read_fcs")
})

test_that("demo files are read", {
  skip_if_no_demo()
  s <- read_fcs(demo_dir())
  expect_equal(nrow(s), 12)
  expect_true(all(c("CD4", "Foxp3", "CD25") %in% get_channels(s)$name))
})
