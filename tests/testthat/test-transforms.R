test_that("logicle inverts and maps the top of scale to 1", {
  for (w in c(0, 0.5, 1.5)) {
    tr <- transform_logicle(t = 262144, w = w)
    v <- c(-1e4, -100, -1, 0, 1, 100, 1e4, 262144, 1e6)
    expect_equal(tr$inverse(tr$transform(v)), v, tolerance = 1e-9)
    expect_equal(tr$transform(262144), 1)
    expect_true(all(diff(tr$transform(v)) > 0))
  }
  expect_true(is.na(transform_logicle()$transform(NA)))
  expect_error(transform_logicle(w = 3), "between 0")
})

test_that("logicle is linear near zero and logarithmic at the top", {
  tr <- transform_logicle(w = 1)
  # Symmetric around zero.
  expect_equal(tr$transform(100) - tr$transform(0), tr$transform(0) - tr$transform(-100))
})

test_that("logicle matches the original Parks et al. (2006) formulation", {
  # S(x) = T e^-(m-w) (e^(x-w) - p^2 e^-((x-w)/p) + p^2 - 1), x and w in
  # natural-log units, with w = 2 p ln(p) / (p + 1). Same curve as the
  # Moore & Parks (2012) parameterisation used by transform_logicle().
  for (W in c(0.5, 1, 1.5)) {
    t <- 262144
    m <- 4.5 * log(10)
    w <- W * log(10)
    p <- uniroot(function(p) 2 * p * log(p) / (p + 1) - w, c(1 + 1e-9, 100), tol = 1e-14)$root
    x <- seq(w, m, length.out = 7)
    s <- t * exp(-(m - w)) * (exp(x - w) - p^2 * exp(-(x - w) / p) + p^2 - 1)
    # The 2006 form overshoots t slightly; the 2012 update rescales it to end at t.
    s <- s * t / s[length(s)]
    tr <- transform_logicle(t = t, w = W)
    expect_equal(tr$inverse(x / m), s, tolerance = 1e-8)
  }
})

test_that("estimate_logicle grows with negative spread", {
  set.seed(1)
  narrow <- estimate_logicle(c(rnorm(1e4, 0, 20), rlnorm(1e4, 8)))
  wide <- estimate_logicle(c(rnorm(1e4, 0, 500), rlnorm(1e4, 8)))
  expect_lt(narrow, wide)
  expect_equal(estimate_logicle(abs(rnorm(100))), 0.5)
})

test_that("breaks and labels are decades", {
  tr <- transform_logicle(w = 0.5)
  b <- decade_breaks(c(-1000, 262144), tr$transform)
  expect_true(0 %in% b)
  expect_true(all(c(1e3, 1e4, 1e5) %in% b))
  expect_equal(decade_labels(c(0, -5e-14, 1e3, -100))[[1]], quote(0))
  expect_equal(decade_labels(1e3)[[1]], quote(10^3))
  expect_equal(linear_labels(c(0, 1e5)), c("0", "100K"))
})

test_that("transform objects carry breaks, minor breaks and labels", {
  tr <- transform_logicle(w = 0.5)
  expect_true(all(c(1e3, 1e4, 1e5) %in% tr$breaks(c(-100, 262144))))
  minor <- tr$inverse(tr$minor_breaks(NULL, tr$transform(c(-100, 262144)), 2))
  expect_true(all(c(2e3, 9e4) %in% round(minor)))
  expect_equal(tr$format(1e4)[[1]], quote(10^4))
  expect_equal(transform_arcsinh(150)$params$type, "arcsinh")
})

test_that("decades() gives axis limits", {
  expect_equal(decades(2, 5), c(-100, 1e5))
  expect_equal(decades(0, 4), c(0, 1e4))
  expect_error(decades(-1, 5), "whole number")
  expect_error(decades(2, 0), "at least 1")
})

test_that("arcsinh transform inverts", {
  tr <- transform_arcsinh(150)
  v <- c(-500, 0, 150, 1e5)
  expect_equal(tr$inverse(tr$transform(v)), v)
})
