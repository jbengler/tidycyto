test_that("data without entries is one line", {
  code <- expect_round_trip(new_workspace())
  expect_equal(unclass(code), "rebuilt <- cyto_data(samples, spillover = \"none\")")
})

test_that("channels round-trip, printing only what differs from the default", {
  w <- new_workspace() |>
    adjust_channel(CD4, w = 0.733) |>
    adjust_channel(CD8, transform = transform_logicle(t = 1e5, w = 1, m = 4)) |>
    adjust_channel(CD25, transform = transform_arcsinh(cofactor = 5)) |>
    adjust_channel(Foxp3, transform = "linear", decades = c(NA, 5)) |>
    adjust_channel(Ctla4, decades = c(2, 5)) |>
    adjust_channel(FSC_A, transform = "linear") |>
    adjust_channel(SSC_A, transform = transform_linear(t = 1048576))
  code <- expect_round_trip(w)
  expect_true("  adjust_channel(CD4, w = 0.733) |>" %in% code)
  expect_true(grepl("adjust_channel(CD8, transform = transform_logicle(t = 100000, w = 1, m = 4))", code_text(code), fixed = TRUE))
  expect_true(grepl("transform_arcsinh(cofactor = 5)", code_text(code), fixed = TRUE))
  expect_true(grepl("adjust_channel(Foxp3, transform = \"linear\", decades = c(NA, 5))", code_text(code), fixed = TRUE))
  expect_true(grepl("adjust_channel(Ctla4, w = 0.5, decades = c(2, 5))", code_text(code), fixed = TRUE))
  expect_true(grepl("transform_linear(t = 1048576)", code_text(code), fixed = TRUE))
  # Scatter at its default prints nothing.
  expect_false(any(grepl("FSC_A", code)))
})

test_that("spillover values round-trip exactly", {
  w <- new_workspace() |>
    adjust_spillover("FITC-A", "PE-A", 1 / 3) |>
    adjust_spillover("PE-A", "FITC-A", 0.0231)
  code <- expect_round_trip(w)
  expect_true("  adjust_spillover(from = \"PE-A\", to = \"FITC-A\", value = 0.0231)" %in% code)
})

test_that("every gate type round-trips", {
  w <- new_workspace() |>
    add_gate("Cells", gate_polygon(FSC_A, SSC_A, data.frame(
      x = c(58200, 47380.5, 52790, 126700, 186800, 240900, 254800, 224100, 165800, 120700, 96070, 1 / 3),
      y = c(48000, 22750, 8926, 7724, 12530, 16740, 35370, 52210, 73240, 73850, 69040, -70.87)
    ))) |>
    add_gate("Lymphs", gate_rectangle(FSC_A, SSC_A, xmin = 5e4, ymax = 1e5)) |>
    add_gate("All", gate_rectangle(FSC_A, SSC_A)) |>
    add_gate("CD4+", gate_interval(CD4, min = 1000)) |>
    add_gate("CD4 dim", gate_interval(CD4, min = -Inf, max = 1000)) |>
    add_gate(gate = gate_quadrant(CD4, CD8, center = c(1000, 2000))) |>
    add_gate(c("dp", "sp4", "dn", "sp8"), gate_quadrant(CD25, Foxp3, center = c(500, 800)))
  code <- expect_round_trip(w)
  expect_true(grepl("gate_rectangle(FSC_A, SSC_A, xmin = 50000, ymax = 100000)", code_text(code), fixed = TRUE))
  expect_true(grepl("add_gate(\"All\", gate_rectangle(FSC_A, SSC_A))", code_text(code), fixed = TRUE))
  expect_true(grepl("gate_interval(CD4, max = 1000)", code_text(code), fixed = TRUE))
  expect_true(grepl("add_gate(c(\"CD4+CD8+\", \"CD4-CD8+\", \"CD4-CD8-\", \"CD4+CD8-\"), gate_quadrant(CD4, CD8, center = c(1000, 2000)))", code_text(code), fixed = TRUE))
  expect_true(grepl("add_gate(c(\"dp\", \"sp4\", \"dn\", \"sp8\")", code_text(code), fixed = TRUE))
  # Long vectors wrap.
  expect_true(all(nchar(paste0(code, " |>")) <= 80))
})

test_that("per-sample shapes round-trip, samples with one shape in one call", {
  tri <- function(k) data.frame(x = c(1, 2, 3) * k, y = c(1, 3, 1) * k)
  w <- new_workspace() |>
    add_gate("T", gate_polygon(CD4, CD8, tri(100))) |>
    add_gate(gate = gate_quadrant(CD4, CD8, center = c(1000, 2000))) |>
    add_gate("Live", gate_interval(dead, max = 500)) |>
    adjust_gate("T", gate_polygon(CD4, CD8, tri(200)), sample = c("s1", "s3")) |>
    adjust_gate("T", gate_polygon(CD4, CD8, tri(300)), sample = "s2") |>
    adjust_gate("CD4-CD8+", gate_quadrant(CD4, CD8, center = c(900, 1900)), sample = "s2") |>
    adjust_gate("Live", gate_interval(dead, max = 400), sample = "s1")
  code <- expect_round_trip(w)
  expect_true(grepl("sample = c(\"s1\", \"s3\"))", code_text(code), fixed = TRUE))
  expect_equal(sum(grepl("adjust_gate(\"T\"", code, fixed = TRUE)), 2)
  expect_true(grepl("adjust_gate(\"CD4+CD8+\", gate_quadrant(CD4, CD8, center = c(900, 1900)), sample = \"s2\")", code_text(code), fixed = TRUE))
})

test_that("a gate's transform is printed only where it differs from its channel's", {
  w <- new_workspace() |>
    adjust_channel(CD4, w = 0.7) |>
    add_gate("CD4+", gate_interval(CD4, min = 1000)) |>
    # Drawn on a logicle FSC_A; FSC_A itself stays at its linear default.
    add_gate("Big", gate_interval(FSC_A, min = 1e5, x_transform = transform_logicle(w = 1))) |>
    adjust_channel(FSC_A, transform = "linear") |>
    # The channel changes after the gate was drawn.
    add_gate("CD4 high", gate_interval(CD4, min = 5000)) |>
    adjust_channel(CD4, w = 1.2)
  code <- expect_round_trip(w)
  expect_true(grepl("add_gate(\"CD4+\", gate_interval(CD4, min = 1000, x_transform = transform_logicle(w = 0.7)))", code_text(code), fixed = TRUE))
  expect_true(grepl("x_transform = transform_logicle(w = 1)", code_text(code), fixed = TRUE))
  # FSC_A is printed although linear: the gate would otherwise add it as logicle.
  expect_true(grepl("adjust_channel(FSC_A, transform = \"linear\")", code_text(code), fixed = TRUE))
  # A gate matching its channel prints no transform.
  w2 <- new_workspace() |> adjust_channel(CD4, w = 0.7) |> add_gate("CD4+", gate_interval(CD4, min = 1000))
  expect_false(grepl("x_transform", code_text(data_code(w2))))
})

test_that("populations round-trip, negated steps included", {
  w <- cluster_workspace()
  code <- expect_round_trip(w)
  expect_true("  add_population(\"Not CD4\", \"Cells > !CD4+\")" %in% code)
})

test_that("odd channel and gate names are quoted", {
  w <- new_workspace() |>
    adjust_channel("PE-Cy7-A", w = 0.6) |>
    add_gate("Gate \"A\"", gate_interval(`PE-Cy7-A`, min = 1)) |>
    add_population("Pop A", "Gate \"A\"")
  code <- expect_round_trip(w)
  expect_true(grepl("adjust_channel(`PE-Cy7-A`, w = 0.6)", code_text(code), fixed = TRUE))
  expect_true(grepl("add_gate(\"Gate \\\"A\\\"\"", code_text(code), fixed = TRUE))
})

test_that("numbers print short and exact", {
  for (x in c(0, 1, -1, 0.733, 1 / 3, 58200, -70.87, 1e-7, 2.5e-5, 1e20, 262144, 0.1 + 0.2, pi)) {
    expect_identical(as.numeric(code_number(x)), x)
  }
  expect_equal(code_number(0.733), "0.733")
  expect_equal(code_number(58200), "58200")
  expect_equal(code_number(-Inf), "-Inf")
  expect_equal(code_number(NA_real_), "NA")
})

test_that("spillover prints as differences from the starting matrix", {
  start <- new_workspace() |> adjust_spillover("FL1-A", "FL2-A", 0.2) |> adjust_spillover("FL2-A", "FL1-A", 0.01)
  w <- start
  w$start <- "files"
  w$start_spillover <- start$spillover
  # Unchanged: only the start.
  code <- expect_round_trip(w)
  expect_equal(unclass(code), "rebuilt <- cyto_data(samples)")
  # A changed value, a removed one and a new one.
  w2 <- w |>
    adjust_spillover("FL1-A", "FL2-A", 0.25) |>
    adjust_spillover("FL2-A", "FL1-A", 0) |>
    adjust_spillover("FL3-A", "FL1-A", 0.05)
  code <- expect_round_trip(w2)
  expect_equal(unclass(code), c(
    "rebuilt <-",
    "  cyto_data(samples) |>",
    "  adjust_spillover(from = \"FL1-A\", to = \"FL2-A\", value = 0.25) |>",
    "  adjust_spillover(from = \"FL3-A\", to = \"FL1-A\", value = 0.05) |>",
    "  adjust_spillover(from = \"FL2-A\", to = \"FL1-A\", value = 0)"
  ))
  # Another start is named.
  w3 <- w
  w3$start <- "donor_3"
  expect_match(code_text(expect_round_trip(w3)), "cyto_data(samples, spillover = \"donor_3\")", fixed = TRUE)
})

test_that("the code has a header and prints as code", {
  w <- cluster_workspace()
  w$input <- quote(fcs)
  code <- data_code(w, name = "my_workspace", source = "my_workspace")
  expect_s3_class(code, "data_code")
  expect_equal(code[1], "# Data from cyto_gadget(my_workspace)")
  expect_equal(code[2], "my_workspace <-")
  expect_equal(code[3], "  cyto_data(fcs, spillover = \"none\") |>")
  expect_output(print(code), "my_workspace <-")
  expect_output(print(new_data_code()), "No changes")
  # Samples given as code come back as `samples`.
  w$input <- quote(read_fcs("x"))
  expect_equal(data_code(w)[2], "  cyto_data(samples, spillover = \"none\") |>")
})

test_that("the code of real data runs on the samples", {
  fcs <- spill_samples()
  d <- cyto_data(fcs) |>
    adjust_spillover(CD4, CD8, 0.25) |>
    add_gate("CD4+", gate_interval(CD4, min = 1000)) |>
    add_population("CD4 T", "CD4+")
  code <- data_code(data_entries(d), name = "rebuilt")
  expect_equal(code[2], "  cyto_data(fcs) |>")
  env <- new.env(parent = asNamespace("tidycyto"))
  env$fcs <- fcs
  eval(parse(text = code), env)
  expect_identical(get_frequencies(env$rebuilt), get_frequencies(d))
  expect_identical(get_spillover(env$rebuilt), get_spillover(d))
})

test_that("the gadget's result is printed as code, or 'No changes'", {
  local_mocked_bindings(is_installed = function(...) FALSE, .package = "rlang")
  expect_output(out <- finish_data_code(NULL, name = "workspace"), "No changes")
  expect_length(out, 0)

  w <- cluster_workspace()
  w$input <- quote(fcs)
  expect_output(
    expect_no_message(out <- finish_data_code(w, name = "my_workspace")),
    "my_workspace <-", fixed = TRUE
  )
  expect_equal(out[1], "# Data from cyto_gadget(my_workspace)")

  # Opened on an expression: assigned to `workspace`, and said so.
  expect_output(
    expect_message(out <- finish_data_code(w, name = NULL), "assigns to"),
    "workspace <-", fixed = TRUE
  )
  # Samples given as code: asked to define them as a variable.
  w$input <- quote(read_fcs("x"))
  expect_output(expect_message(finish_data_code(w, name = "ws"), "samples <- read_fcs", fixed = TRUE))
})

test_that("the code is copied to the clipboard when clipr can", {
  skip_if_not_installed("clipr")
  copied <- NULL
  local_mocked_bindings(clipr_available = function(...) TRUE, write_clip = function(x, ...) copied <<- x, .package = "clipr")
  w <- cluster_workspace()
  w$input <- quote(fcs)
  expect_output(expect_message(finish_data_code(w, name = "ws"), "Copied"))
  expect_equal(copied[2], "ws <-")
})

test_that("cyto_gadget needs data", {
  expect_error(cyto_gadget(cluster_samples()), "cyto_data")
  expect_error(cyto_gadget(mtcars), "cyto_data")
})
