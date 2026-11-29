# Cytometry tibbles -------------------------------------------------------------------
#
# read_fcs() returns a `cyto_tbl`: a tibble of samples that can carry a workspace
# as an attribute, like sf carries geometry. dplyr verbs keep the workspace
# (dplyr_reconstruct() copies attributes); bind_rows() keeps it only if all
# inputs carry the same workspace. A tibble that loses its `events` column is no
# longer a cyto_tbl. Operations outside dplyr (base merge(), grouping) may drop
# the workspace; functions then fail with "no workspace" rather than silently
# working without one.

new_cyto_tbl <- function(x, workspace = NULL) {
  x <- tibble::new_tibble(x, class = "cyto_tbl")
  attr(x, "workspace") <- workspace
  x
}

#' Attach a workspace to samples
#'
#' A tibble of samples from [read_fcs()] can carry a workspace, so the whole
#' analysis lives in one object: [plot_events()], [get_frequencies()],
#' [get_mfi()], [get_events()] and [plot_gating_scheme()] use the attached
#' workspace unless a `workspace` is passed explicitly. The workspace stays attached
#' through dplyr verbs such as `filter()`, `mutate()`, `arrange()` and joins,
#' and the tibble's header shows it.
#'
#' * `set_workspace()` attaches a workspace, replacing any attached one; `NULL`
#'   detaches it. A folder path reads the workspace saved there with
#'   [read_workspace()]. Swapping workspaces is how alternative analyses are
#'   compared.
#' * `get_workspace()` returns the attached workspace, for example to save it with
#'   [write_workspace()] or to add gates to it.
#'
#' `bind_rows()` keeps the workspace only if all tibbles carry the same one, and
#' fails otherwise. `group_by()` drops it; reattach it with `set_workspace()`.
#'
#' @param data A tibble of samples from [read_fcs()].
#' @param workspace A workspace from [new_workspace()], the folder of a saved
#'   workspace (see [write_workspace()]), or `NULL`.
#' @returns `set_workspace()` returns `data` with the workspace attached.
#'   `get_workspace()` returns the workspace, or `NULL` if none is attached.
#' @examples
#' \dontrun{
#' samples <- read_fcs("fcs_files") |> set_workspace("workspace_v1")
#' get_frequencies(samples)
#'
#' # Gate verbs change the attached workspace directly
#' samples <- samples |> add_gate("CD25+", gate_interval(CD25, min = 2000))
#' }
#' @export
set_workspace <- function(data, workspace) {
  data <- check_samples(data)
  if (is.character(workspace)) {
    workspace <- read_workspace(workspace)
  } else if (!is.null(workspace)) {
    workspace <- check_workspace_arg(workspace)
  }
  new_cyto_tbl(data, workspace)
}

#' @rdname set_workspace
#' @export
get_workspace <- function(data) {
  data <- check_samples(data)
  workspace <- attr(data, "workspace", exact = TRUE)
  workspace
}

# The workspace to use: explicit, else attached, else NULL (or an error if
# required).
resolve_workspace <- function(data, workspace, required = TRUE, call = rlang::caller_env()) {
  workspace <- workspace %||% attr(data, "workspace", exact = TRUE)
  if (is.null(workspace)) {
    if (required) {
      cli::cli_abort(
        c(
          "No workspace to use.",
          "i" = "Attach one with {.code set_workspace(data, workspace)} or pass {.arg workspace}."
        ),
        call = call
      )
    }
    return(NULL)
  }
  check_workspace_arg(workspace, call = call)
}

#' @importFrom pillar tbl_sum
#' @export
tbl_sum.cyto_tbl <- function(x, ...) {
  workspace <- attr(x, "workspace", exact = TRUE)
  times <- if (cli::is_utf8_output()) " \u00d7 " else " x "
  c(
    "A cytometry tibble" = paste0(format(nrow(x), big.mark = ","), times, ncol(x)),
    "Workspace" = if (is.null(workspace)) "none (attach one with `set_workspace()`)" else workspace_summary(workspace)
  )
}

workspace_summary <- function(workspace) {
  pops <- unique(workspace$populations$population)
  n_gates <- nrow(workspace$gates)
  shown <- if (length(pops) > 4) c(pops[1:4], "...") else pops
  paste0(
    n_gates, " gate", if (n_gates == 1) "" else "s", ", ",
    length(pops), " population", if (length(pops) == 1) "" else "s",
    if (length(pops) > 0) paste0(" (", paste(shown, collapse = ", "), ")") else ""
  )
}

# dplyr -------------------------------------------------------------------------------

# A data frame derived from `template`: a cyto_tbl with its workspace while it
# has an events column, otherwise a plain tibble.
cyto_restore <- function(data, template) {
  if (!"events" %in% names(data) || !is_events(data$events)) {
    attr(data, "workspace") <- NULL
    return(tibble::as_tibble(data))
  }
  new_cyto_tbl(data, attr(template, "workspace", exact = TRUE))
}

#' @exportS3Method dplyr::dplyr_reconstruct
dplyr_reconstruct.cyto_tbl <- function(data, template) {
  cyto_restore(data, template)
}

# `select()` and base subsetting go through `[`.
#' @export
`[.cyto_tbl` <- function(x, ...) {
  out <- NextMethod()
  if (is.data.frame(out)) cyto_restore(out, x) else out
}

# vctrs (bind_rows) -------------------------------------------------------------------

common_workspace <- function(x, y, x_arg = "", y_arg = "") {
  gx <- attr(x, "workspace", exact = TRUE)
  gy <- attr(y, "workspace", exact = TRUE)
  if (is.null(gx) || is.null(gy) || identical(gx, gy)) {
    return(gx %||% gy)
  }
  cli::cli_abort(
    c(
      "Can't combine samples with different workspaces.",
      "i" = "Attach the same workspace to both with {.fn set_workspace}, or detach with {.code set_workspace(data, NULL)}."
    ),
    call = NULL
  )
}

#' @exportS3Method vctrs::vec_ptype2
vec_ptype2.cyto_tbl.cyto_tbl <- function(x, y, ...) {
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), common_workspace(x, y))
}

#' @exportS3Method vctrs::vec_ptype2
vec_ptype2.cyto_tbl.tbl_df <- function(x, y, ...) {
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), attr(x, "workspace", exact = TRUE))
}

#' @exportS3Method vctrs::vec_ptype2
vec_ptype2.tbl_df.cyto_tbl <- function(x, y, ...) {
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), attr(y, "workspace", exact = TRUE))
}

#' @exportS3Method vctrs::vec_ptype2
vec_ptype2.cyto_tbl.data.frame <- function(x, y, ...) {
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), attr(x, "workspace", exact = TRUE))
}

#' @exportS3Method vctrs::vec_ptype2
vec_ptype2.data.frame.cyto_tbl <- function(x, y, ...) {
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), attr(y, "workspace", exact = TRUE))
}

#' @exportS3Method vctrs::vec_cast
vec_cast.cyto_tbl.cyto_tbl <- function(x, to, ...) {
  new_cyto_tbl(vctrs::tib_cast(x, to, ...), attr(to, "workspace", exact = TRUE))
}

#' @exportS3Method vctrs::vec_cast
vec_cast.cyto_tbl.tbl_df <- function(x, to, ...) {
  new_cyto_tbl(vctrs::tib_cast(x, to, ...), attr(to, "workspace", exact = TRUE))
}

#' @exportS3Method vctrs::vec_cast
vec_cast.cyto_tbl.data.frame <- function(x, to, ...) {
  new_cyto_tbl(vctrs::tib_cast(x, to, ...), attr(to, "workspace", exact = TRUE))
}

#' @exportS3Method vctrs::vec_cast
vec_cast.tbl_df.cyto_tbl <- function(x, to, ...) {
  vctrs::tib_cast(x, to, ...)
}

#' @exportS3Method vctrs::vec_cast
vec_cast.data.frame.cyto_tbl <- function(x, to, ...) {
  vctrs::df_cast(x, to, ...)
}
