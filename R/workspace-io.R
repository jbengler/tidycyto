#' Write and read workspaces
#'
#' A workspace is saved as a folder of five CSV files, one per table:
#' `gates.csv`, `vertices.csv`, `populations.csv`, `channels.csv` and
#' `spillover.csv`. The files are readable, diffable in git and editable in a
#' spreadsheet; [workspace_format] specifies every column. Numbers are written
#' with full precision, so a workspace read back is identical.
#'
#' The saved workspace is the record of an analysis: [edit_workspace()] and the
#' verbs change the workspace in R, and nothing is saved until you write it.
#' Keep versions in separate folders (`"workspace_v1"`, `"workspace_v2"`) or
#' under git, and attach one with `set_workspace(samples, "workspace_v2")`.
#'
#' @param x A workspace from [new_workspace()], or a tibble of samples with an
#'   attached workspace (see [set_workspace()]).
#' @param dir Folder to write to or read from. `write_workspace()` creates it if
#'   needed and overwrites existing workspace files in it.
#' @returns `write_workspace()` returns `x`, invisibly. `read_workspace()`
#'   returns a workspace.
#' @examples
#' g <- new_workspace() |>
#'   add_gate("CD4+", gate_interval(CD4, min = 3000)) |>
#'   add_population("CD4 T cells", "CD4+")
#' dir <- file.path(tempdir(), "workspace")
#' write_workspace(g, dir)
#' identical(read_workspace(dir), g)
#' @export
write_workspace <- function(x, dir) {
  workspace <- if (is_workspace(x)) x else resolve_workspace(check_samples(x), NULL)
  if (!is.character(dir) || length(dir) != 1 || is.na(dir)) {
    cli::cli_abort("{.arg dir} must be a single folder path.")
  }
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  for (table in workspace_tables) {
    write_table(workspace[[table]], file.path(dir, paste0(table, ".csv")))
  }
  invisible(x)
}

#' @rdname write_workspace
#' @export
read_workspace <- function(dir) {
  if (!is.character(dir) || length(dir) != 1 || is.na(dir) || !dir.exists(dir)) {
    cli::cli_abort("Can't find folder {.file {dir}}.")
  }
  files <- file.path(dir, paste0(workspace_tables, ".csv"))
  missing <- basename(files[!file.exists(files)])
  if (length(missing) > 0) {
    cli::cli_abort("{cli::qty(missing)}{.file {dir}} has no file{?s} {.file {missing}}.")
  }
  templates <- list(
    gates = empty_gates(),
    vertices = empty_vertices(),
    populations = empty_populations(),
    channels = empty_channels(),
    spillover = empty_spillover()
  )
  tables <- lapply(workspace_tables, function(table) read_table(file.path(dir, paste0(table, ".csv")), templates[[table]]))
  names(tables) <- workspace_tables
  workspace <- new_workspace_object(tables$gates, tables$vertices, tables$populations, tables$channels,
                                    tables$spillover)
  validate_workspace(workspace, source = dir)
}

workspace_tables <- c("gates", "vertices", "populations", "channels", "spillover")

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
  missing <- setdiff(names(template), header)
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
  tibble::as_tibble(df[names(template)])
}

# Consistency of the four tables, for workspaces read from disk or edited by hand.
validate_workspace <- function(workspace, source = NULL, call = rlang::caller_env()) {
  where <- if (is.null(source)) "The workspace" else paste0("The workspace in {.file ", source, "}")
  problem <- function(msg) cli::cli_abort(paste(where, msg), call = call)
  g <- workspace$gates
  if (anyDuplicated(g$gate)) {
    problem("has duplicated gate names.")
  }
  if (!all(g$type %in% c("polygon", "rectangle", "interval", "quadrant"))) {
    problem("has unknown gate types.")
  }
  if (!all(workspace$vertices$gate %in% g$gate)) {
    problem("has vertices of unknown gates.")
  }
  if (!all(g$gate %in% workspace$vertices$gate[is.na(workspace$vertices$sample)])) {
    problem("has gates without default vertices.")
  }
  if (!all(workspace$populations$gate %in% g$gate)) {
    problem("has populations that use unknown gates.")
  }
  validate_spillover_table(workspace$spillover, problem)
  workspace
}
