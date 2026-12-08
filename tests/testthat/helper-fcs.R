# Write a minimal FCS 3.1 file for tests. `data` is an events x channels
# matrix with detector names as column names.
write_test_fcs <- function(path, data, markers = NULL, datatype = "F", endian = "little",
                           bits = 16L, spill = NULL, extra = list(), version = "FCS3.1") {
  n_par <- ncol(data)
  kw <- list(
    "$BYTEORD" = if (endian == "little") "1,2,3,4" else "4,3,2,1",
    "$DATATYPE" = datatype,
    "$MODE" = "L",
    "$NEXTDATA" = "0",
    "$PAR" = as.character(n_par),
    "$TOT" = as.character(nrow(data)),
    "$CYT" = "TestCytometer",
    "$DATE" = "10-NOV-2017"
  )
  size <- switch(datatype, F = 4L, D = 8L, I = bits %/% 8L)
  for (j in seq_len(n_par)) {
    kw[[paste0("$P", j, "N")]] <- colnames(data)[j]
    kw[[paste0("$P", j, "B")]] <- as.character(size * 8L)
    kw[[paste0("$P", j, "R")]] <- if (datatype == "I") as.character(2^bits) else "262144"
    kw[[paste0("$P", j, "E")]] <- "0,0"
    if (!is.null(markers) && !is.na(markers[j])) {
      kw[[paste0("$P", j, "S")]] <- markers[j]
    }
  }
  if (!is.null(spill)) {
    kw[["$SPILLOVER"]] <- paste(c(ncol(spill), colnames(spill), format(t(spill), scientific = FALSE, trim = TRUE)), collapse = ",")
  }
  kw <- c(kw, extra)

  con <- rawConnection(raw(0), "wb")
  values <- as.vector(t(data))
  if (datatype == "I") {
    writeBin(as.integer(values), con, size = size, endian = endian)
  } else {
    writeBin(as.double(values), con, size = size, endian = endian)
  }
  data_raw <- rawConnectionValue(con)
  close(con)

  # TEXT size depends on the data offsets written into it; iterate to a fixed point.
  build_text <- function(begin, end) {
    k <- c(kw, list("$BEGINDATA" = sprintf("%-12d", begin), "$ENDDATA" = sprintf("%-12d", end),
                    "$BEGINANALYSIS" = "0", "$ENDANALYSIS" = "0", "$BEGINSTEXT" = "0", "$ENDSTEXT" = "0"))
    esc <- function(x) gsub("/", "//", x, fixed = TRUE)
    paste0("/", paste0(esc(names(k)), "/", esc(unlist(k)), "/", collapse = ""))
  }
  text_begin <- 58
  text <- build_text(0, 0)
  data_begin <- text_begin + nchar(text, "bytes")
  text <- build_text(data_begin, data_begin + length(data_raw) - 1)
  data_begin <- text_begin + nchar(text, "bytes")
  data_end <- data_begin + length(data_raw) - 1
  text <- build_text(data_begin, data_end)
  stopifnot(text_begin + nchar(text, "bytes") == data_begin)

  header <- sprintf(
    "%-6s    %8d%8d%8d%8d%8d%8d", version,
    text_begin, data_begin - 1, data_begin, data_end, 0, 0
  )
  con <- file(path, "wb")
  writeBin(charToRaw(header), con)
  writeBin(charToRaw(text), con)
  writeBin(data_raw, con)
  close(con)
  invisible(path)
}

test_matrix <- function(n = 1000) {
  set.seed(1)
  m <- cbind(
    "FSC-A" = runif(n, 0, 2e5),
    "SSC-A" = runif(n, 0, 1e5),
    "FL1-A" = c(rnorm(n / 2, 0, 80), rlnorm(n / 2, 8, 0.5)),
    "FL2-A" = rlnorm(n, 7, 1),
    "Time" = seq_len(n)
  )
  m
}

demo_dir <- function() {
  testthat::test_path("..", "..", "demo_files")
}

skip_if_no_demo <- function() {
  if (!dir.exists(demo_dir()) || length(list.files(demo_dir(), "\\.fcs$")) == 0) {
    testthat::skip("demo_files not available")
  }
}

withr_local_file <- function(env = parent.frame()) {
  path <- tempfile(fileext = ".fcs")
  do.call(on.exit, list(substitute(unlink(path), list(path = path)), add = TRUE), envir = env)
  path
}

withr_local_dir <- function(env = parent.frame()) {
  path <- tempfile()
  dir.create(path)
  do.call(on.exit, list(substitute(unlink(path, recursive = TRUE), list(path = path)), add = TRUE), envir = env)
  path
}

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

cluster_workspace <- function() {
  new_workspace() |>
    add_gate("Cells", gate_rectangle(FSC_A, SSC_A, xmin = 5e4)) |>
    add_gate(gate = gate_quadrant(CD4, CD8, center = c(1000, 1000))) |>
    add_gate("CD4+", gate_interval(CD4, min = 1000)) |>
    add_population("CD4 T", "Cells > CD4+CD8-") |>
    add_population("CD8 T", "Cells > CD4-CD8+") |>
    add_population("Not CD4", "Cells > !CD4+")
}

# Two samples whose FL1 spills into FL2 (by 0.2, or `spill12`), stored in the files.
spill_samples <- function(spill12 = c(0.2, 0.2), env = parent.frame()) {
  dir <- withr_local_dir(env)
  for (i in seq_along(spill12)) {
    spill <- diag(2)
    spill[1, 2] <- spill12[i]
    dimnames(spill) <- list(c("FL1-A", "FL2-A"), c("FL1-A", "FL2-A"))
    m <- cluster_matrix()
    m[, 3:4] <- m[, 3:4] %*% spill
    write_test_fcs(file.path(dir, paste0("s", i, ".fcs")), m, markers = c(NA, NA, "CD4", "CD8", NA), spill = spill)
  }
  read_fcs(dir)
}
