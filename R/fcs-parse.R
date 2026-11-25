# Low-level FCS parsing -----------------------------------------------------------
#
# An FCS file has a fixed 58-byte HEADER, a TEXT segment of delimited
# keyword/value pairs, and a DATA segment of events. Only list mode ($MODE L)
# with one data set per file is supported, which is what every current
# cytometer writes. Supported versions: FCS 3.0, 3.1 and 3.2.

fcs_open <- function(path, call = rlang::caller_env()) {
  size <- file.size(path)
  if (is.na(size) || size < 58) {
    cli::cli_abort("{.file {path}} is not an FCS file (too small).", call = call)
  }
  con <- file(path, "rb")
  on.exit(close(con))
  header <- rawToChar(readBin(con, "raw", 58))
  version <- substr(header, 1, 6)
  if (!grepl("^FCS[0-9]\\.[0-9]$", version)) {
    cli::cli_abort("{.file {path}} is not an FCS file.", call = call)
  }
  if (!version %in% c("FCS3.0", "FCS3.1", "FCS3.2")) {
    cli::cli_abort(
      c(
        "{.file {path}} is {version}; only FCS 3.0, 3.1 and 3.2 are supported.",
        "i" = "Re-export the file from the acquisition software as FCS 3.x."
      ),
      call = call
    )
  }
  offset <- function(from) {
    value <- trimws(substr(header, from, from + 7))
    if (value == "") 0 else as.numeric(value)
  }
  text_begin <- offset(11)
  text_end <- offset(19)
  data_begin <- offset(27)
  data_end <- offset(35)

  seek(con, text_begin)
  text_raw <- readBin(con, "raw", text_end - text_begin + 1)
  keywords <- fcs_parse_text(text_raw, path, call)

  # Supplemental TEXT segment (FCS 3.x), e.g. for large spillover matrices.
  stext_begin <- fcs_num(fcs_kw(keywords, "$BEGINSTEXT"), 0)
  stext_end <- fcs_num(fcs_kw(keywords, "$ENDSTEXT"), 0)
  if (stext_begin > 0 && stext_end > stext_begin) {
    seek(con, stext_begin)
    extra <- fcs_parse_text(readBin(con, "raw", stext_end - stext_begin + 1), path, call)
    extra <- extra[setdiff(names(extra), names(keywords))]
    keywords <- c(keywords, extra)
  }

  # Offsets beyond 99,999,999 bytes don't fit the header and live in TEXT.
  if (data_begin == 0 || data_end == 0) {
    data_begin <- fcs_num(fcs_kw(keywords, "$BEGINDATA"), 0)
    data_end <- fcs_num(fcs_kw(keywords, "$ENDDATA"), 0)
  }

  list(path = path, version = version, keywords = keywords, data_begin = data_begin, data_end = data_end)
}

# Keywords as a named character vector, names upper-cased (keywords are
# case-insensitive in FCS 3.x). A delimiter inside a value is escaped by
# doubling it.
fcs_parse_text <- function(raw, path, call) {
  if (length(raw) < 2) {
    cli::cli_abort("{.file {path}} has an empty TEXT segment.", call = call)
  }
  # Embedded NULs can't be represented in a character string.
  raw[raw == as.raw(0)] <- as.raw(32)
  delim <- rawToChar(raw[1])
  text <- rawToChar(raw[-1])
  Encoding(text) <- "latin1"
  text <- enc2utf8(text)
  # Protect escaped (doubled) delimiters before splitting.
  placeholder <- "\u0001"
  text <- gsub(paste0(delim, delim), placeholder, text, fixed = TRUE)
  text <- sub(paste0("\\Q", delim, "\\E$"), "", text, perl = TRUE)
  parts <- strsplit(text, delim, fixed = TRUE)[[1]]
  parts <- gsub(placeholder, delim, parts, fixed = TRUE)
  if (length(parts) %% 2 == 1) {
    parts <- parts[-length(parts)]
  }
  keys <- toupper(trimws(parts[c(TRUE, FALSE)]))
  values <- trimws(parts[c(FALSE, TRUE)])
  stats::setNames(values, keys)[!duplicated(keys)]
}

fcs_num <- function(x, default = NA_real_) {
  if (is.null(x) || is.na(x) || trimws(x) == "") {
    return(default)
  }
  suppressWarnings(as.numeric(x))
}

fcs_kw <- function(keywords, key, default = NA_character_) {
  value <- unname(keywords[key])
  if (is.na(value) || value == "") default else value
}

# Everything needed to read and describe the DATA segment of one file.
fcs_layout <- function(fcs, call = rlang::caller_env()) {
  kw <- fcs$keywords
  path <- fcs$path
  mode <- fcs_kw(kw, "$MODE", "L")
  if (mode != "L") {
    cli::cli_abort("{.file {path}} uses data mode {.val {mode}}; only list mode is supported.", call = call)
  }
  nextdata <- fcs_num(fcs_kw(kw, "$NEXTDATA"), 0)
  if (!is.na(nextdata) && nextdata > 0) {
    cli::cli_warn("{.file {path}} contains several data sets; only the first is read.", call = call)
  }
  datatype <- fcs_kw(kw, "$DATATYPE")
  if (!datatype %in% c("F", "D", "I")) {
    cli::cli_abort("{.file {path}} has data type {.val {datatype}}; only F, D and I are supported.", call = call)
  }
  n_par <- as.integer(fcs_num(fcs_kw(kw, "$PAR")))
  n_events <- fcs_num(fcs_kw(kw, "$TOT"))
  par <- function(i, key) vapply(i, function(j) fcs_kw(kw, paste0("$P", j, key)), character(1))
  i <- seq_len(n_par)

  bits <- as.integer(par(i, "B"))
  byteord <- fcs_kw(kw, "$BYTEORD", "1,2,3,4")
  endian <- if (startsWith(byteord, "1")) "little" else "big"
  if (datatype == "I") {
    if (length(unique(bits)) != 1 || !bits[1] %in% c(8L, 16L, 32L)) {
      cli::cli_abort(
        "{.file {path}} stores integers with {.val {unique(bits)}} bits per channel; only uniform 8, 16 or 32 bits are supported.",
        call = call
      )
    }
  }
  size <- switch(datatype, F = 4L, D = 8L, I = bits[1] %/% 8L)
  expected <- n_events * n_par * size
  available <- fcs$data_end - fcs$data_begin + 1
  if (is.na(n_events) || available < expected) {
    cli::cli_abort(
      "{.file {path}} is truncated: DATA holds {available} bytes, {expected} expected.",
      call = call
    )
  }

  ampl <- par(i, "E")
  ampl <- lapply(strsplit(ifelse(is.na(ampl), "0,0", ampl), ","), function(v) as.numeric(v[1:2]))
  ampl <- do.call(rbind, ampl)

  detector <- par(i, "N")
  marker <- par(i, "S")
  range <- as.numeric(par(i, "R"))

  list(
    datatype = datatype, size = size, endian = endian, bits = bits,
    n_events = n_events, n_par = n_par, data_begin = fcs$data_begin,
    detector = detector, marker = marker, range = range, ampl = ampl
  )
}

# Events x channels matrix of uncompensated values.
fcs_read_data <- function(path, layout) {
  con <- file(path, "rb")
  on.exit(close(con))
  seek(con, layout$data_begin)
  n <- layout$n_events * layout$n_par
  values <- switch(layout$datatype,
    F = readBin(con, "double", n, size = 4, endian = layout$endian),
    D = readBin(con, "double", n, size = 8, endian = layout$endian),
    I = fcs_read_int(con, n, layout)
  )
  m <- matrix(values, ncol = layout$n_par, byrow = TRUE)
  colnames(m) <- layout$detector

  if (layout$datatype == "I") {
    for (j in seq_len(layout$n_par)) {
      m[, j] <- fcs_int_scale(m[, j], layout$range[j], layout$ampl[j, ], layout$bits[j])
    }
  }
  m
}

fcs_read_int <- function(con, n, layout) {
  size <- layout$size
  if (size == 4L) {
    v <- as.double(readBin(con, "integer", n, size = 4, endian = layout$endian))
    v[v < 0] <- v[v < 0] + 2^32
    v
  } else {
    as.double(readBin(con, "integer", n, size = size, signed = FALSE, endian = layout$endian))
  }
}

# Unused high bits are masked by the range; log-amplified channels ($PnE
# f1,f2 with f1 > 0) are converted to linear values.
fcs_int_scale <- function(v, range, ampl, bits) {
  if (!is.na(range) && range > 0 && range < 2^bits) {
    v <- v %% 2^ceiling(log2(range))
  }
  f1 <- ampl[1]
  f2 <- ampl[2]
  if (!is.na(f1) && f1 > 0) {
    if (is.na(f2) || f2 == 0) f2 <- 1
    v <- f2 * 10^(f1 * v / range)
  }
  v
}

# Spillover matrix from $SPILLOVER (FCS 3.1+) or the older SPILL / SPILLOVER
# keywords: "n,name1,...,namen,v11,v12,...". Returns NULL if absent.
fcs_spillover <- function(keywords, call = rlang::caller_env()) {
  key <- intersect(c("$SPILLOVER", "SPILL", "SPILLOVER"), names(keywords))
  if (length(key) == 0) {
    return(NULL)
  }
  parts <- trimws(strsplit(fcs_kw(keywords, key[1]), ",", fixed = TRUE)[[1]])
  n <- suppressWarnings(as.integer(parts[1]))
  if (is.na(n) || n < 1 || length(parts) != 1 + n + n * n) {
    return(NULL)
  }
  names <- parts[seq_len(n) + 1]
  values <- as.numeric(parts[-seq_len(n + 1)])
  matrix(values, n, n, byrow = TRUE, dimnames = list(names, names))
}

fcs_date <- function(x) {
  if (is.na(x)) {
    return(as.Date(NA))
  }
  # FCS dates are dd-mmm-yyyy, with English month abbreviations.
  m <- regmatches(x, regexec("^(\\d{1,2})-([A-Za-z]{3})-(\\d{4})$", x))[[1]]
  if (length(m) == 4) {
    month <- match(toupper(m[3]), toupper(month.abb))
    if (!is.na(month)) {
      return(as.Date(sprintf("%s-%02d-%02d", m[4], month, as.integer(m[2]))))
    }
  }
  tryCatch(as.Date(x), error = function(e) as.Date(NA))
}
