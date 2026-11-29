# Compensation --------------------------------------------------------------------------
#
# A workspace holds one spillover matrix, applied to every sample, as a long
# table keyed by detector (`from` -> `to`, row i, column j: the spill of the dye
# of detector i into detector j). Events are compensated with
# `raw %*% solve(spillover)` whenever they are read. Without a workspace, each
# file's own matrix is used, the default before anything is decided (like the
# estimated transforms).

empty_spillover <- function() {
  tibble::tibble(from = character(), to = character(), value = numeric())
}

# A spillover matrix as the workspace table, and back. An empty table means no
# compensation.
spillover_table <- function(m) {
  if (is.null(m)) {
    return(empty_spillover())
  }
  det <- colnames(m)
  tibble::tibble(
    from = rep(det, each = length(det)),
    to = rep(det, times = length(det)),
    value = as.vector(t(m))
  )
}

spillover_matrix <- function(workspace) {
  sp <- workspace$spillover
  if (is.null(sp) || nrow(sp) == 0) {
    return(NULL)
  }
  det <- unique(c(sp$from, sp$to))
  m <- matrix(NA_real_, length(det), length(det), dimnames = list(det, det))
  m[cbind(match(sp$from, det), match(sp$to, det))] <- sp$value
  m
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

# The table of a workspace: complete (every pair once), and a valid matrix.
validate_spillover_table <- function(sp, problem) {
  if (nrow(sp) == 0) {
    return(invisible())
  }
  det <- unique(c(sp$from, sp$to))
  if (anyDuplicated(paste(sp$from, sp$to, sep = "\r")) || nrow(sp) != length(det)^2) {
    problem("has an incomplete spillover table: it needs one row for every pair of its detectors.")
  }
  m <- spillover_matrix(list(spillover = sp))
  rlang::try_fetch(check_spillover(m), error = function(e) problem(paste("has an invalid spillover matrix:", cli::ansi_strip(conditionMessage(e)))))
  invisible()
}

# The file matrices of the samples, and the one a new workspace starts with:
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
        "The files hold {length(groups)} different spillover matrices, and a workspace has one.",
        stats::setNames(paste0("Matrix ", seq_along(groups), ": ", shown, ifelse(lengths(groups) > 3, ", ...", "")), rep("*", length(groups))),
        "i" = "Choose one: {.code new_workspace(samples, spillover = \"<sample>\")}, or pass a matrix."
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

#' Compensation of a workspace
#'
#' A workspace holds one spillover matrix, and every sample is compensated
#' with it whenever events are read: in [plot_events()], [get_frequencies()],
#' [get_mfi()], [get_events()] and [edit_workspace()]. A new workspace started
#' from samples copies the matrix stored in their FCS files (see
#' [new_workspace()]). Without a workspace, each file's own matrix is used.
#'
#' The matrix is keyed by detector (`"FITC-A"`, `"PE-A"`), as in the FCS
#' `$SPILLOVER` keyword: row `i`, column `j` is the fraction of the signal of
#' the dye of detector `i` that spills into detector `j`, so the diagonal is 1.
#' Events are compensated as `raw %*% solve(spillover)`. Gates apply to
#' compensated events, so changing the compensation changes which events
#' fall into existing gates.
#'
#' * `adjust_compensation()` replaces the matrix.
#' * `adjust_spillover()` changes single values.
#' * `get_spillover()` returns the workspace's matrix, `get_file_spillover()`
#'   the matrix stored in a sample's FCS file.
#'
#' The matrix is saved with the workspace as `spillover.csv` (see
#' [workspace_format]). To compute it from single-stain controls, see
#' [compute_spillover()]; to judge it, [plot_compensation()]; to edit it
#' interactively, the compensation tab of [edit_workspace()].
#'
#' @param x A workspace, or a tibble of samples: then the attached workspace
#'   is changed (see [add_gate()]).
#' @param spillover One of:
#'   * a square spillover matrix with detector names as column names;
#'   * a sample name, for the matrix stored in that sample's FCS file (only
#'     when `x` is samples);
#'   * `"none"`: no compensation.
#' @param from,to Detectors: the dye's own detector and the one it spills
#'   into. When `x` is samples, channel names (`CD4`) work too.
#' @param value The new spillover value.
#' @param data A tibble of samples from [read_fcs()].
#' @param sample A row number or a value of `data$sample`.
#' @returns `adjust_compensation()` and `adjust_spillover()` return `x`
#'   updated. `get_spillover()` and `get_file_spillover()` return a matrix, or
#'   `NULL` without compensation.
#' @examples
#' \dontrun{
#' get_spillover(samples)
#' samples <- samples |> adjust_spillover(CD4, CD8, 0.12)
#' samples <- samples |> adjust_compensation("donor_3")
#' samples <- samples |> adjust_compensation("none")
#' }
#' @export
adjust_compensation <- function(x, spillover) {
  if (is.character(spillover) && !identical(spillover, "none")) {
    if (is_workspace(x)) {
      cli::cli_abort("A sample name in {.arg spillover} needs samples as {.arg x}, to read the matrix from their files.")
    }
    spillover <- get_file_spillover(check_samples(x), spillover)
  } else if (identical(spillover, "none")) {
    spillover <- NULL
  } else {
    spillover <- check_spillover(spillover)
  }
  if (!is_workspace(x) && !is.null(spillover)) {
    compensate(x, list(spillover = spillover_table(spillover)))
  }
  update_workspace(x, function(workspace) {
    workspace <- check_workspace_arg(workspace)
    workspace$spillover <- spillover_table(spillover)
    workspace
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
      if (is.na(i)) key else channels$detector[i]
    }
    from <- detector(from)
    to <- detector(to)
  }
  if (!is.numeric(value) || length(value) != 1 || !is.finite(value)) {
    cli::cli_abort("{.arg value} must be a single finite number.")
  }
  update_workspace(x, function(workspace) {
    workspace <- check_workspace_arg(workspace)
    m <- spillover_matrix(workspace)
    if (is.null(m)) {
      cli::cli_abort("The workspace has no spillover matrix; set one with {.fn adjust_compensation}.")
    }
    unknown <- setdiff(c(from, to), colnames(m))
    if (length(unknown) > 0) {
      cli::cli_abort(c("{cli::qty(unknown)}The spillover matrix has no detector{?s} {.val {unknown}}.", "i" = "Detectors: {.val {colnames(m)}}."))
    }
    if (from == to) {
      cli::cli_abort("The diagonal of a spillover matrix is always 1; choose two different detectors.")
    }
    m[from, to] <- value
    workspace$spillover <- spillover_table(check_spillover(m, arg = "value"))
    workspace
  })
}

#' @rdname adjust_compensation
#' @export
get_spillover <- function(x) {
  workspace <- if (is_workspace(x)) x else resolve_workspace(check_samples(x), NULL)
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
