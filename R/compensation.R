# Compensation --------------------------------------------------------------------------
#
# A workspace holds one spillover matrix, applied to every sample, as a sparse
# long table keyed by detector (`from` -> `to`, row i, column j: the spill of
# the dye of detector i into detector j): only the values that are not 0 off
# the diagonal; missing pairs are 0, the diagonal is 1. Events are compensated
# with `raw %*% solve(spillover)` over the detectors the table names, whenever
# they are read. Without a workspace, each file's own matrix is used, the
# default before anything is decided (like the estimated transforms).

empty_spillover <- function() {
  tibble::tibble(from = character(), to = character(), value = numeric())
}

# A spillover matrix as the workspace table (the values that are not 0 off
# the diagonal, row by row), and back: the matrix over the detectors the table
# names, or NULL for an empty table (no compensation).
spillover_table <- function(m) {
  if (is.null(m)) {
    return(empty_spillover())
  }
  det <- colnames(m)
  sp <- tibble::tibble(
    from = rep(det, each = length(det)),
    to = rep(det, times = length(det)),
    value = as.vector(t(m))
  )
  sp[sp$from != sp$to & sp$value != 0, , drop = FALSE]
}

spillover_matrix <- function(workspace) {
  sp <- workspace$spillover
  if (is.null(sp) || nrow(sp) == 0) {
    return(NULL)
  }
  det <- unique(c(sp$from, sp$to))
  m <- diag(length(det))
  dimnames(m) <- list(det, det)
  m[cbind(match(sp$from, det), match(sp$to, det))] <- sp$value
  m
}

# Detectors of a matrix with spillover from or into another detector.
spilling_detectors <- function(m) {
  if (is.null(m)) {
    return(character())
  }
  off <- m != 0
  diag(off) <- FALSE
  colnames(m)[rowSums(off) > 0 | colSums(off) > 0]
}

# Spillover of `from` into `to` in a matrix from spillover_matrix(): 0 for
# detectors it doesn't name.
spillover_value <- function(m, from, to) {
  if (from == to) {
    return(1)
  }
  if (is.null(m) || !all(c(from, to) %in% colnames(m))) {
    return(0)
  }
  m[from, to]
}

check_spillover <- function(m, arg = "spillover", call = rlang::caller_env()) {
  if (!is.matrix(m) || !is.numeric(m) || nrow(m) != ncol(m) || is.null(colnames(m))) {
    cli::cli_abort("{.arg {arg}} must be a square numeric matrix with detector names as column names.", call = call)
  }
  if (!is.null(rownames(m)) && !identical(rownames(m), colnames(m))) {
    cli::cli_abort("{.arg {arg}} must have the same detectors, in the same order, as rows and columns.", call = call)
  }
  if (anyDuplicated(colnames(m))) {
    cli::cli_abort("{.arg {arg}} names a detector twice.", call = call)
  }
  if (anyNA(m)) {
    cli::cli_abort("{.arg {arg}} must not contain missing values.", call = call)
  }
  if (any(abs(diag(m) - 1) > 1e-9)) {
    cli::cli_abort("{.arg {arg}} must have 1 on the diagonal: each dye's own detector.", call = call)
  }
  if (abs(det(m)) < 1e-12) {
    cli::cli_abort("{.arg {arg}} is singular and can't be inverted.", call = call)
  }
  dimnames(m) <- list(colnames(m), colnames(m))
  m
}

# The table of a workspace: pairs of two different detectors, each once, with
# finite values, forming an invertible matrix.
validate_spillover_table <- function(sp, problem) {
  if (nrow(sp) == 0) {
    return(invisible())
  }
  if (any(sp$from == sp$to)) {
    problem("has spillover values on the diagonal, which is always 1: leave them out.")
  }
  if (anyDuplicated(paste(sp$from, sp$to, sep = "\r"))) {
    problem("names a pair of detectors twice in its spillover table.")
  }
  if (!all(is.finite(sp$value))) {
    problem("has missing or infinite spillover values.")
  }
  m <- spillover_matrix(list(spillover = sp))
  rlang::try_fetch(check_spillover(m), error = function(e) problem(paste("has an invalid spillover matrix:", cli::ansi_strip(conditionMessage(e)))))
  invisible()
}

# The file matrices of the samples, and the one new data starts with:
# `spillover` NULL takes the files' matrix if they agree (stops if they
# differ), "none" none, a sample name that sample's file matrix, a matrix itself.
start_spillover <- function(samples, spillover = NULL, call = rlang::caller_env()) {
  if (is.matrix(spillover)) {
    return(check_spillover(spillover, call = call))
  }
  if (identical(spillover, "none")) {
    return(NULL)
  }
  if (is.character(spillover)) {
    return(get_file_spillover(samples, spillover))
  }
  if (!is.null(spillover)) {
    cli::cli_abort("{.arg spillover} must be a matrix, {.val none}, a sample name, or {.code NULL}.", call = call)
  }
  files <- lapply(vctrs::vec_data(samples$events), function(e) e$spill)
  keys <- vapply(files, rlang::hash, character(1))
  if (length(unique(keys)) > 1) {
    groups <- split(sample_names(samples), match(keys, unique(keys)))
    shown <- vapply(groups, function(g) paste(utils::head(g, 3), collapse = ", "), character(1))
    cli::cli_abort(
      c(
        "The files hold {length(groups)} different spillover matrices, and the data has one.",
        stats::setNames(paste0("Matrix ", seq_along(groups), ": ", shown, ifelse(lengths(groups) > 3, ", ...", "")), rep("*", length(groups))),
        "i" = "Choose one: {.code cyto_data(samples, spillover = \"<sample>\")}, or {.code spillover = \"none\"}."
      ),
      call = call
    )
  }
  files[[1]]
}

# Samples with their events compensated as the workspace says. Without a
# workspace, each file's own matrix stays in use.
compensate <- function(data, workspace, call = rlang::caller_env()) {
  if (is.null(workspace)) {
    return(data)
  }
  m <- spillover_matrix(workspace)
  recs <- lapply(vctrs::vec_data(data$events), function(e) {
    if (!is.null(m)) {
      missing <- setdiff(colnames(m), e$layout$detector)
      if (length(missing) > 0) {
        cli::cli_abort(
          c(
            "{cli::qty(missing)}The workspace's spillover matrix names detector{?s} {.val {missing}} that {.file {basename(e$path)}} doesn't have.",
            "i" = "Compensation is per detector; see {.fn get_spillover} and {.fn adjust_compensation}."
          ),
          call = call
        )
      }
    }
    e$comp <- m
    e
  })
  data$events <- new_events(recs)
  data
}

#' Compensation of the data
#'
#' The data holds one spillover matrix, and every sample is compensated with
#' it whenever events are read: in [plot_events()], [get_frequencies()],
#' [get_mfi()], [get_events()] and [cyto_gadget()]. [cyto_data()] starts from
#' the matrix stored in the FCS files, unless told otherwise. Plain samples
#' from [read_fcs()] are compensated with each file's own matrix.
#'
#' The matrix is keyed by detector (`"FITC-A"`, `"PE-A"`), as in the FCS
#' `$SPILLOVER` keyword: row `i`, column `j` is the fraction of the signal of
#' the dye of detector `i` that spills into detector `j`, so the diagonal is 1.
#' Only the values that matter are kept: those that are not 0, off the
#' diagonal. Every other pair is 0. Events are compensated as
#' `raw %*% solve(spillover)`, over the detectors with spillover values.
#' Gates apply to compensated events, so changing the compensation changes
#' which events fall into existing gates.
#'
#' * `adjust_compensation()` replaces the matrix, as `cyto_data(spillover =
#'   )` does.
#' * `adjust_spillover()` changes single values; a value of 0 removes one.
#' * `get_spillover()` returns the data's matrix, `get_file_spillover()` the
#'   matrix stored in a sample's FCS file.
#'
#' The code [cyto_gadget()] prints records the matrix it started from in
#' [cyto_data()] (`spillover = "none"`, unless the files'), and every value
#' that differs from it as an `adjust_spillover()` call. To compute a matrix
#' from single-stain controls, see [compute_spillover()]; to judge it,
#' [plot_compensation()]; to edit it interactively, the compensation tab of
#' [cyto_gadget()].
#'
#' @param x Data from [cyto_data()].
#' @param spillover One of:
#'   * `"files"`: the matrix stored in the FCS files (they must agree);
#'   * a sample name, for the matrix stored in that sample's FCS file;
#'   * `"none"`: no compensation;
#'   * a square spillover matrix with detector names as column names.
#' @param from,to Detectors, or channel names (`CD4`): the dye's own
#'   detector and the one it spills into.
#' @param value The new spillover value, as a fraction (0.12 for 12%); 0 for
#'   no spillover.
#' @param data A tibble of samples from [read_fcs()].
#' @param sample A row number or a value of `data$sample`.
#' @returns `adjust_compensation()` and `adjust_spillover()` return `x`
#'   updated. `get_spillover()` returns the matrix over the detectors with
#'   spillover values, `get_file_spillover()` the matrix stored in the file;
#'   both `NULL` without compensation.
#' @examples
#' \dontrun{
#' get_spillover(workspace)
#' workspace <- workspace |> adjust_spillover(CD4, CD8, 0.12)
#' workspace <- workspace |> adjust_compensation("donor_3")
#' workspace <- workspace |> adjust_compensation("none")
#' }
#' @export
adjust_compensation <- function(x, spillover) {
  samples <- if (is_workspace(x)) NULL else check_samples(x)
  if (is.null(samples) && rlang::is_string(spillover) && spillover != "none") {
    cli::cli_abort("{.val {spillover}} needs the samples, to read the matrix from their files.")
  }
  if (!is.null(samples) && is.matrix(spillover)) {
    compensate(samples, list(spillover = spillover_table(check_spillover(spillover))))
  }
  update_workspace(x, function(workspace) {
    set_spillover_start(workspace, samples, spillover)
  })
}

#' @rdname adjust_compensation
#' @export
adjust_spillover <- function(x, from, to, value) {
  from <- rlang::as_string(rlang::ensym(from))
  to <- rlang::as_string(rlang::ensym(to))
  if (!is_workspace(x)) {
    channels <- vctrs::vec_data(check_samples(x)$events)[[1]]$channels
    detector <- function(key) {
      i <- channel_index(channels, key)
      if (is.na(i)) {
        cli::cli_abort(c("Can't find channel or detector {.val {key}}.", "i" = "Detectors: {.val {channels$detector}}."), call = rlang::caller_env(2))
      }
      channels$detector[i]
    }
    from <- detector(from)
    to <- detector(to)
  }
  if (!is.numeric(value) || length(value) != 1 || !is.finite(value)) {
    cli::cli_abort("{.arg value} must be a single finite number.")
  }
  if (from == to) {
    cli::cli_abort("The diagonal of a spillover matrix is always 1; choose two different detectors.")
  }
  update_workspace(x, function(workspace) {
    workspace <- check_workspace_arg(workspace)
    sp <- workspace$spillover
    sp <- sp[!(sp$from == from & sp$to == to), , drop = FALSE]
    if (value != 0) {
      sp <- vctrs::vec_rbind(sp, tibble::tibble(from = from, to = to, value = value))
    }
    m <- spillover_matrix(list(spillover = sp))
    if (!is.null(m)) {
      check_spillover(m, arg = "value")
    }
    workspace$spillover <- sp
    workspace
  })
}

#' @rdname adjust_compensation
#' @export
get_spillover <- function(x) {
  workspace <- if (is_workspace(x)) x else resolve_workspace(check_samples(x))
  spillover_matrix(workspace)
}

#' @rdname adjust_compensation
#' @export
get_file_spillover <- function(data, sample = 1) {
  data <- check_samples(data)
  i <- if (is.character(sample)) match(sample, sample_names(data)) else sample
  if (length(i) != 1 || is.na(i) || i < 1 || i > nrow(data)) {
    cli::cli_abort("Can't find sample {.val {sample}}.")
  }
  vctrs::vec_data(data$events)[[i]]$spill
}
