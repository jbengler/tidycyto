#' Read FCS files
#'
#' `read_fcs()` reads the metadata of flow cytometry standard (FCS) files and
#' returns a tibble with one row per sample. The single-cell data stay on disk:
#' the `events` column holds lazy references that are read when needed, for
#' example by [plot_cells()] or [get_cells()].
#'
#' Because the result is a tibble, sample metadata are added with dplyr, for
#' example by parsing `sample` with `tidyr::separate_wider_delim()` or joining
#' a sample sheet with `dplyr::left_join()`. Use [get_channels()] to see the
#' channels and markers of each sample.
#'
#' If a file contains a spillover matrix (keyword `$SPILLOVER`, `SPILL` or
#' `SPILLOVER`), events are compensated with it. Use [adjust_compensation()] to
#' use a different matrix or to turn compensation off.
#'
#' FCS 3.0, 3.1 and 3.2 files in list mode are supported, with float, double
#' or integer data. Spectral data must be unmixed before export.
#'
#' @param paths A character vector of paths to FCS files or to directories
#'   containing them.
#' @param keywords Additional FCS keywords to add as character columns, for
#'   example `c("TUBE NAME", "EXPERIMENT NAME")`. Matched case-insensitively;
#'   column names are made syntactic (`TUBE NAME` becomes `tube_name`).
#'
#' @returns A cytometry tibble (see [set_workspace()]) with one row per file and
#'   the columns:
#'   * `sample`: file name without extension.
#'   * `events`: the single-cell data, a lazy events vector (see [is_events()]).
#'   * `n_events`, `n_channels`: number of events and channels.
#'   * `cytometer`, `date`: instrument (`$CYT`) and acquisition date (`$DATE`).
#'   * any columns requested with `keywords`.
#'   * `filepath`: path of the file.
#'
#' @examples
#' \dontrun{
#' samples <- read_fcs("path/to/fcs_files")
#' samples
#' get_channels(samples)
#' }
#'
#' @export
read_fcs <- function(paths, keywords = NULL) {
  paths <- expand_fcs_paths(paths)
  if (!is.null(keywords) && !is.character(keywords)) {
    cli::cli_abort("{.arg keywords} must be a character vector or {.code NULL}.")
  }
  rows <- lapply(paths, read_fcs_one, keywords = keywords)
  new_cyto_tbl(vctrs::vec_rbind(!!!rows))
}

read_fcs_one <- function(path, keywords, call = rlang::caller_env()) {
  fcs <- fcs_open(path, call = call)
  layout <- fcs_layout(fcs, call = call)
  info <- file.info(path)
  spill <- fcs_spillover(fcs$keywords, call = call)
  if (!is.null(spill) && !all(colnames(spill) %in% layout$detector)) {
    cli::cli_warn(
      "Spillover matrix of {.file {path}} names unknown channels; events are not compensated.",
      call = call
    )
    spill <- NULL
  }
  element <- list(
    path = normalizePath(path),
    mtime = as.numeric(info$mtime),
    size = info$size,
    version = fcs$version,
    layout = layout,
    channels = channel_table(layout),
    keywords = fcs$keywords,
    spill = spill,
    comp = spill
  )

  row <- tibble::tibble(
    sample = sub("\\.fcs$", "", basename(path), ignore.case = TRUE),
    events = new_events(list(element)),
    n_events = as.integer(layout$n_events),
    n_channels = layout$n_par,
    cytometer = fcs_kw(fcs$keywords, "$CYT"),
    date = fcs_date(fcs_kw(fcs$keywords, "$DATE"))
  )
  for (k in keywords) {
    row[[keyword_column(k)]] <- fcs_kw(fcs$keywords, toupper(k))
  }
  row$filepath <- path
  row
}

keyword_column <- function(k) {
  tolower(clean_name(sub("^\\$", "", k)))
}

expand_fcs_paths <- function(paths, call = rlang::caller_env()) {
  if (!is.character(paths) || length(paths) == 0 || anyNA(paths)) {
    cli::cli_abort(
      "{.arg paths} must be a character vector of file or directory paths, not {.obj_type_friendly {paths}}.",
      call = call
    )
  }
  missing <- paths[!file.exists(paths)]
  if (length(missing) > 0) {
    cli::cli_abort("Can't find {cli::qty(missing)}file{?s} {.file {missing}}.", call = call)
  }
  expanded <- lapply(paths, function(p) {
    if (!dir.exists(p)) {
      return(p)
    }
    found <- sort(list.files(p, pattern = "\\.fcs$", ignore.case = TRUE, full.names = TRUE))
    if (length(found) == 0) {
      cli::cli_warn("Directory {.file {p}} contains no FCS files.", call = call)
    }
    found
  })
  paths <- unlist(expanded)
  if (length(paths) == 0) {
    cli::cli_abort("No FCS files found.", call = call)
  }
  paths
}

check_samples <- function(data, arg = rlang::caller_arg(data), call = rlang::caller_env()) {
  if (!is.data.frame(data) || !is_events(data$events)) {
    cli::cli_abort(
      c(
        "{.arg {arg}} must be a tibble of samples with an {.field events} column.",
        "i" = "Create one with {.fn read_fcs}."
      ),
      call = call
    )
  }
  if (nrow(data) == 0) {
    cli::cli_abort("{.arg {arg}} has no samples.", call = call)
  }
  data
}

#' Channels of samples
#'
#' Lists the channels of each sample. Channels are addressed by `name` in
#' tidycyto functions such as [plot_cells()]: the marker (`$PnS`) if there is
#' one, otherwise the detector (`$PnN`), made syntactic (`FSC-A` becomes
#' `FSC_A`). Markers and detector names are accepted too.
#'
#' @param data A tibble of samples from [read_fcs()].
#' @returns A tibble with one row per sample and channel and the columns
#'   `sample`, `index`, `name`, `marker`, `detector`, `type` (`"scatter"`,
#'   `"fluorescence"` or `"time"`), `range` and `compensated`.
#' @examples
#' \dontrun{
#' read_fcs("path/to/fcs_files") |> get_channels()
#' }
#' @export
get_channels <- function(data) {
  data <- check_samples(data)
  recs <- vctrs::vec_data(data$events)
  rows <- lapply(seq_along(recs), function(i) {
    e <- recs[[i]]
    ch <- e$channels
    tibble::tibble(
      sample = data$sample[[i]] %||% as.character(i),
      index = ch$index,
      name = ch$name,
      marker = ch$marker,
      detector = ch$detector,
      type = ch$type,
      range = ch$range,
      compensated = ch$detector %in% colnames(e$comp)
    )
  })
  vctrs::vec_rbind(!!!rows)
}

#' Adjust compensation
#'
#' By default, events are compensated with the spillover matrix stored in the
#' FCS file. `adjust_compensation()` replaces it with another matrix, restores
#' the matrix from the file, or turns compensation off. [get_spillover()]
#' returns the matrix currently in use.
#'
#' @param data A tibble of samples from [read_fcs()].
#' @param spillover One of:
#'   * a square spillover matrix with detector names as column names
#'     (row `i`, column `j` is the spill of the dye of detector `i` into
#'     detector `j`), used for all samples.
#'   * `"file"` to use the matrix stored in each file.
#'   * `FALSE` or `NULL` to turn compensation off.
#' @returns `data` with updated compensation.
#' @examples
#' \dontrun{
#' samples |> adjust_compensation(FALSE)
#' samples |> adjust_compensation(my_matrix)
#' }
#' @export
adjust_compensation <- function(data, spillover = "file") {
  data <- check_samples(data)
  recs <- vctrs::vec_data(data$events)
  env <- rlang::current_env()
  if (is.matrix(spillover)) {
    check_spillover(spillover)
  } else if (!(is.null(spillover) || isFALSE(spillover) || identical(spillover, "file"))) {
    cli::cli_abort("{.arg spillover} must be a matrix, {.val file}, {.code FALSE} or {.code NULL}.")
  }
  recs <- lapply(recs, function(e) {
    e$comp <- if (is.matrix(spillover)) {
      missing <- setdiff(colnames(spillover), e$layout$detector)
      if (length(missing) > 0) {
        cli::cli_abort(
          "{cli::qty(missing)}Spillover matrix names detector{?s} {.val {missing}} that {.file {basename(e$path)}} doesn't have.",
          call = env
        )
      }
      spillover
    } else if (identical(spillover, "file")) {
      e$spill
    } else {
      NULL
    }
    e
  })
  data$events <- new_events(recs)
  data
}

check_spillover <- function(m, call = rlang::caller_env()) {
  if (!is.numeric(m) || nrow(m) != ncol(m) || is.null(colnames(m))) {
    cli::cli_abort("{.arg spillover} must be a square numeric matrix with detector names as column names.", call = call)
  }
  if (anyNA(m)) {
    cli::cli_abort("{.arg spillover} must not contain missing values.", call = call)
  }
  if (abs(det(m)) < 1e-12) {
    cli::cli_abort("{.arg spillover} is singular and can't be inverted.", call = call)
  }
  invisible(m)
}

#' Get the spillover matrix
#'
#' @param data A tibble of samples from [read_fcs()].
#' @param sample Which sample: a row number or a value of `data$sample`.
#' @returns The spillover matrix used to compensate the sample, or `NULL` if
#'   its events are not compensated.
#' @seealso [adjust_compensation()]
#' @export
get_spillover <- function(data, sample = 1) {
  data <- check_samples(data)
  i <- if (is.character(sample)) match(sample, data$sample) else sample
  if (length(i) != 1 || is.na(i) || i < 1 || i > nrow(data)) {
    cli::cli_abort("Can't find sample {.val {sample}}.")
  }
  vctrs::vec_data(data$events)[[i]]$comp
}

#' Get single-cell data
#'
#' Reads the events of all samples into one wide tibble with one row per
#' event: the sample metadata columns, followed by one column per requested
#' channel. Values are compensated and on the linear scale.
#'
#' @param data A tibble of samples from [read_fcs()].
#' @param ... Channels to return, as names or strings (see [get_channels()]). If
#'   empty, all channels.
#' @param population Return only the events of `population`: a cell type or a
#'   path of gates (see [get_frequencies()]).
#' @param workspace A workspace from [new_workspace()]. `NULL` uses the workspace attached
#'   to `data` with [set_workspace()].
#' @param max_events Maximum number of events per sample (within `population`,
#'   if given). Larger samples are thinned to evenly spaced events, which is
#'   deterministic and keeps events from the whole acquisition.
#' @returns A tibble.
#' @examples
#' \dontrun{
#' samples |> get_cells(CD4, CD8, max_events = 10000)
#' samples |> get_cells(CD25, Ctla4, workspace = workspace, population = "Tregs")
#' }
#' @export
get_cells <- function(data, ..., population = NULL, max_events = Inf, workspace = NULL) {
  data <- check_samples(data)
  keys <- vapply(rlang::ensyms(...), rlang::as_string, character(1))
  if (!is.null(population)) {
    workspace <- resolve_workspace(data, workspace)
  }
  masks <- population_masks(data, workspace, population)
  collect_events(data, keys, max_events, masks = masks)
}

# Per-sample event masks of a population, or NULL for all events.
population_masks <- function(data, workspace, population, call = rlang::caller_env()) {
  if (is.null(population)) {
    return(NULL)
  }
  if (is.null(workspace)) {
    cli::cli_abort("{.arg population} needs a {.arg workspace}.", call = call)
  }
  workspace <- check_workspace_arg(workspace, call = call)
  p <- resolve_population(workspace, population, call = call)
  check_gate_channels(data, workspace, p$steps$gate, call = call)
  samples <- sample_names(data)
  lapply(seq_along(vctrs::vec_data(data$events)), function(i) {
    path_mask(vctrs::vec_data(data$events)[[i]], samples[i], workspace, p$steps, call = call)
  })
}

# Wide tibble of metadata + channel columns; channel columns are named by the
# channel name in the first sample, so samples with different detectors for
# the same marker line up.
# `extra`: optional function(i) returning a named list of full-length vectors
# for sample i, added as columns (used for gate membership in plots).
# `weights`: add a `.weight` column of 1 / (events of the sample), so every
# sample counts equally when samples are pooled.
collect_events <- function(data, keys, max_events = Inf, masks = NULL, extra = NULL,
                           weights = FALSE, call = rlang::caller_env()) {
  recs <- vctrs::vec_data(data$events)
  if (length(keys) == 0) {
    keys <- recs[[1]]$channels$name
  }
  idx <- resolve_channels(data$events, keys, call = call)
  names_out <- recs[[1]]$channels$name[idx[[1]]]
  meta <- data[setdiff(names(data), "events")]
  parts <- lapply(seq_along(recs), function(i) {
    m <- event_matrix(recs[[i]])
    rows <- if (is.null(masks)) seq_len(nrow(m)) else which(masks[[i]])
    rows <- rows[thin_rows(length(rows), max_events)]
    values <- m[rows, idx[[i]], drop = FALSE]
    colnames(values) <- names_out
    out <- meta[rep(i, length(rows)), , drop = FALSE]
    more <- if (is.null(extra)) list() else lapply(extra(i), function(v) v[rows])
    if (weights) {
      more$.weight <- rep(1 / max(length(rows), 1), length(rows))
    }
    tibble::as_tibble(c(out, as.data.frame(values), more))
  })
  vctrs::vec_rbind(!!!parts)
}

# Channel description (label, type, range) of keys in the first sample.
channel_info <- function(data, key) {
  e <- vctrs::vec_data(data$events)[[1]]
  i <- channel_index(e$channels, key)
  ranges <- vapply(vctrs::vec_data(data$events), function(r) {
    j <- channel_index(r$channels, key)
    r$channels$range[j]
  }, numeric(1))
  ch <- e$channels[i, ]
  list(name = ch$name, label = ch$label, type = ch$type, range = max(ranges, na.rm = TRUE))
}
