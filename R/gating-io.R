#' Write and read gatings
#'
#' A gating is saved as a folder of four CSV files, one per table:
#' `gates.csv`, `vertices.csv`, `populations.csv` and `channels.csv`. The files
#' are readable, diffable in git and editable in a spreadsheet. Numbers are
#' written with full precision, so a gating read back is identical.
#'
#' Keep alternative analyses in separate folders and swap them by reading a
#' different folder. A gating is also an ordinary R object, so [saveRDS()]
#' works as well.
#'
#' @param x A gating from [new_gating()], or a tibble of samples with an
#'   attached gating (see [set_gating()]).
#' @param dir Folder to write to or read from. `write_gating()` creates it if
#'   needed and overwrites existing gating files in it.
#' @returns `write_gating()` returns `x`, invisibly. `read_gating()`
#'   returns a gating.
#' @examples
#' g <- new_gating() |>
#'   add_gate("CD4+", gate_interval(CD4, min = 3000)) |>
#'   add_population("CD4 T cells", "CD4+")
#' dir <- file.path(tempdir(), "gating")
#' write_gating(g, dir)
#' identical(read_gating(dir), g)
#' @export
write_gating <- function(x, dir) {
  gating <- if (is_gating(x)) x else resolve_gating(check_samples(x), NULL)
  if (!is.character(dir) || length(dir) != 1 || is.na(dir)) {
    cli::cli_abort("{.arg dir} must be a single folder path.")
  }
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  for (table in gating_tables) {
    write_table(gating[[table]], file.path(dir, paste0(table, ".csv")))
  }
  invisible(x)
}

#' @rdname write_gating
#' @export
read_gating <- function(dir) {
  if (!is.character(dir) || length(dir) != 1 || is.na(dir) || !dir.exists(dir)) {
    cli::cli_abort("Can't find folder {.file {dir}}.")
  }
  files <- file.path(dir, paste0(gating_tables, ".csv"))
  missing <- basename(files[!file.exists(files)])
  if (length(missing) > 0) {
    cli::cli_abort("{cli::qty(missing)}{.file {dir}} has no file{?s} {.file {missing}}.")
  }
  templates <- list(
    gates = empty_gates(),
    vertices = empty_vertices(),
    populations = empty_populations(),
    channels = empty_channels()
  )
  tables <- lapply(gating_tables, function(table) read_table(file.path(dir, paste0(table, ".csv")), templates[[table]]))
  names(tables) <- gating_tables
  gating <- new_gating_object(tables$gates, tables$vertices, tables$populations, tables$channels)
  validate_gating(gating, source = dir)
}

gating_tables <- c("gates", "vertices", "populations", "channels")

write_table <- function(df, file) {
  out <- as.data.frame(df)
  quote <- which(vapply(out, is.character, logical(1)))
  for (col in names(out)) {
    if (is.double(out[[col]])) {
      out[[col]] <- format_exact(out[[col]])
    }
  }
  utils::write.csv(out, file, row.names = FALSE, na = "NA", quote = quote, fileEncoding = "UTF-8")
}

# Shortest decimal representation that R reads back as the same double. R's
# number parser can be one unit in the last place off, so each candidate is
# checked with it; the rare value no decimal string round-trips is written in
# hexadecimal notation ("0x1.8p+3"), which R reads exactly.
format_exact <- function(x) {
  vapply(x, function(v) {
    if (is.na(v)) {
      return(NA_character_)
    }
    for (digits in 15:17) {
      txt <- sprintf("%.*g", digits, v)
      if (identical(as.numeric(txt), v)) {
        return(txt)
      }
    }
    sprintf("%a", v)
  }, character(1), USE.NAMES = FALSE)
}

read_table <- function(file, template, call = rlang::caller_env()) {
  classes <- vapply(template, function(col) class(col)[1], character(1))
  header <- names(utils::read.csv(file, nrows = 1, check.names = FALSE, fileEncoding = "UTF-8"))
  # Columns added in later versions are filled in for older files.
  optional <- c("decades_neg", "decades_pos")
  missing <- setdiff(names(template), c(header, optional))
  if (length(missing) > 0) {
    cli::cli_abort("{.file {file}} lacks column{?s} {.field {missing}}.", call = call)
  }
  df <- utils::read.csv(
    file,
    colClasses = classes[header],
    na.strings = "NA",
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8"
  )
  for (col in setdiff(names(template), names(df))) {
    df[[col]] <- rep(NA_real_, nrow(df))
  }
  tibble::as_tibble(df[names(template)])
}

# Consistency of the four tables, for gatings read from disk or edited by hand.
validate_gating <- function(gating, source = NULL, call = rlang::caller_env()) {
  where <- if (is.null(source)) "The gating" else paste0("The gating in {.file ", source, "}")
  problem <- function(msg) cli::cli_abort(paste(where, msg), call = call)
  g <- gating$gates
  if (anyDuplicated(g$gate)) {
    problem("has duplicated gate names.")
  }
  if (!all(g$type %in% c("polygon", "rectangle", "interval", "quadrant"))) {
    problem("has unknown gate types.")
  }
  if (!all(gating$vertices$gate %in% g$gate)) {
    problem("has vertices of unknown gates.")
  }
  if (!all(g$gate %in% gating$vertices$gate[is.na(gating$vertices$sample)])) {
    problem("has gates without default vertices.")
  }
  if (!all(gating$populations$gate %in% g$gate)) {
    problem("has populations that use unknown gates.")
  }
  gating
}
