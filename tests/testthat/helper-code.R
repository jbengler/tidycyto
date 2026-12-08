# Round trips of entries through the code cyto_gadget() prints.

# The entries with rows that carry no meaning put in order: channels by
# name, without rows that only repeat a channel's default; vertices by gate,
# sample and vertex; spillover by pair. The input expression is left out
# (the stand-in cyto_data() below doesn't record it).
canonical_workspace <- function(w) {
  ch <- w$channels
  default <- vapply(seq_len(nrow(ch)), function(i) is_default_channel_row(ch[i, ]), logical(1))
  ch <- ch[!default, , drop = FALSE]
  w$channels <- ch[order(ch$channel), , drop = FALSE]
  v <- w$vertices
  w$vertices <- v[order(match(v$gate, w$gates$gate), !is.na(v$sample), v$sample, v$vertex), , drop = FALSE]
  sp <- w$spillover
  w$spillover <- sp[order(sp$from, sp$to), , drop = FALSE]
  w$input <- NULL
  w
}

# The code as one line with single spaces, to look for calls that wrap.
code_text <- function(code) {
  gsub("\\s+", " ", paste(code, collapse = " "))
}

# Print entries as code, run the code, and check that it builds the same
# entries. The code starts from cyto_data(samples), which here is a stand-in
# giving empty entries with the starting matrix of `w`, so entries on any
# channels can be tested without samples.
expect_round_trip <- function(w) {
  code <- data_code(w, name = "rebuilt")
  env <- new.env(parent = asNamespace("tidycyto"))
  env$samples <- NULL
  env$cyto_data <- function(samples, spillover = "files") {
    start <- new_workspace()
    start$start <- spillover
    start$start_spillover <- w$start_spillover
    start$spillover <- w$start_spillover
    start
  }
  eval(parse(text = code), env)
  expect_identical(canonical_workspace(env$rebuilt), canonical_workspace(w))
  invisible(code)
}

# Samples with entries attached, as cyto_data() and the verbs make them.
attach_ws <- function(data, workspace) {
  new_cyto_tbl(data, workspace)
}
