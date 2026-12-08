# Cytometry tibbles -------------------------------------------------------------------
#
# read_fcs() returns a `cyto_tbl`: a tibble of samples. cyto_data() makes it
# data, by attaching the entries (gates, populations, channel settings,
# compensation; see workspace.R) as an attribute, like sf carries geometry.
# dplyr verbs keep the entries (dplyr_reconstruct() copies attributes);
# bind_rows() keeps them only if all inputs carry the same entries. A tibble
# that loses its `events` column is no longer a cyto_tbl. Operations outside
# dplyr (base merge(), grouping) may drop the entries; functions then fail
# rather than silently working without them.

new_cyto_tbl <- function(x, workspace = NULL) {
  x <- tibble::new_tibble(x, class = "cyto_tbl")
  attr(x, "workspace") <- workspace
  x
}

# The entries of data from cyto_data(), or NULL for plain samples.
data_entries <- function(data) {
  attr(data, "workspace", exact = TRUE)
}

is_cyto_data <- function(x) {
  is.data.frame(x) && is_events(x$events) && !is.null(data_entries(x))
}

#' Start an analysis: data from samples
#'
#' `cyto_data()` turns a tibble of samples from [read_fcs()] into the data of
#' an analysis: the samples together with everything decided by hand, the
#' compensation, the channel settings, the gates and the populations. The
#' verbs ([adjust_spillover()], [adjust_channel()], [add_gate()],
#' [adjust_gate()], [add_population()], ...) add these entries, and
#' [cyto_gadget()] prints the code that builds the data, to paste into the
#' script:
#'
#' ```r
#' fcs <- read_fcs("fcs_files", keywords = "TUBE NAME")
#'
#' # Data from cyto_gadget(workspace)
#' workspace <-
#'   cyto_data(fcs) |>
#'   adjust_channel(CD4, w = 0.762) |>
#'   add_gate("Cells", gate_polygon(FSC_A, SSC_A, data.frame(
#'     x = c(58200, 47380, 52790, 126700),
#'     y = c(48000, 22750, 8926, 7724)
#'   ))) |>
#'   add_population("Cells", "Cells")
#'
#' # cyto_gadget(workspace)
#'
#' get_frequencies(workspace)
#' ```
#'
#' The data object is what FlowJo calls a workspace (samples plus gates), so
#' `workspace` is a good name for the variable. It is still a tibble of
#' samples: dplyr verbs such as `filter()`, `mutate()` and joins keep the
#' entries, and the tibble's header shows them. `bind_rows()` keeps them
#' only if all tibbles carry the same entries. To compare alternative
#' analyses, make a second data object (`workspace_2 <- cyto_data(fcs) |>
#' ...`).
#'
#' `cyto_data()` adds nothing but the compensation: no channel widths are
#' estimated, so the same code gives the same data, also after a sample is
#' added. [cyto_gadget()] estimates the widths of channels without a setting
#' when it opens, and its code records them.
#'
#' @param samples A tibble of samples from [read_fcs()], without entries.
#'   The code [cyto_gadget()] prints repeats it as it was given here; give it
#'   as a variable (`cyto_data(fcs)`).
#' @param spillover The compensation to start from: `"files"` takes the
#'   matrix stored in the FCS files (`$SPILLOVER`), and stops if the files
#'   hold different ones; a sample name takes that sample's matrix; `"none"`
#'   starts uncompensated; a matrix starts with that matrix. Change single
#'   values with [adjust_spillover()].
#' @returns The samples as data, a tibble of class `cyto_tbl` with entries.
#' @seealso [cyto_gadget()], [adjust_compensation()], [add_gate()]
#' @examples
#' \dontrun{
#' fcs <- read_fcs("fcs_files")
#' workspace <- cyto_data(fcs)
#' workspace <- cyto_data(fcs, spillover = "none")
#' }
#' @export
cyto_data <- function(samples, spillover = "files") {
  input <- substitute(samples)
  if (is_cyto_data(samples)) {
    cli::cli_abort(c(
      "{.arg samples} is data already.",
      "i" = "Start from the samples {.fn read_fcs} returns."
    ))
  }
  samples <- check_samples(samples)
  workspace <- new_workspace()
  workspace$input <- input
  workspace <- set_spillover_start(workspace, samples, spillover)
  new_cyto_tbl(samples, workspace)
}

# Set the compensation entries start from, and the spillover to it: "files",
# "none", a sample name or a matrix (which starts from "none", so all its
# values are entries of their own).
set_spillover_start <- function(workspace, samples, spillover, call = rlang::caller_env()) {
  if (is.matrix(spillover)) {
    workspace$start <- "none"
    workspace$start_spillover <- empty_spillover()
    workspace$spillover <- spillover_table(check_spillover(spillover, call = call))
    return(workspace)
  }
  if (!rlang::is_string(spillover)) {
    cli::cli_abort("{.arg spillover} must be {.val files}, {.val none}, a sample name, or a matrix.", call = call)
  }
  m <- if (spillover == "files") start_spillover(samples, NULL, call = call) else start_spillover(samples, spillover, call = call)
  workspace$start <- spillover
  workspace$start_spillover <- spillover_table(m)
  workspace$spillover <- workspace$start_spillover
  workspace
}

# The entries to use: those of the data, else NULL (or an error if required).
resolve_workspace <- function(data, required = TRUE, call = rlang::caller_env()) {
  workspace <- data_entries(data)
  if (is.null(workspace) && required) {
    cli::cli_abort(
      c(
        "{.arg data} has no gates: these are plain samples.",
        "i" = "Make them data first: {.code workspace <- cyto_data(samples)}."
      ),
      call = call
    )
  }
  workspace
}

#' @importFrom pillar tbl_sum
#' @export
tbl_sum.cyto_tbl <- function(x, ...) {
  workspace <- data_entries(x)
  times <- if (cli::is_utf8_output()) " \u00d7 " else " x "
  size <- paste0(format(nrow(x), big.mark = ","), times, ncol(x))
  if (is.null(workspace)) {
    return(c("Cytometry samples" = size))
  }
  c(
    "Cytometry data" = size,
    "Gates" = workspace_summary(workspace),
    "Compensation" = compensation_summary(workspace)
  )
}

#' @export
print.cyto_tbl <- function(x, ...) {
  NextMethod()
  workspace <- data_entries(x)
  if (!is.null(workspace) && nrow(workspace$populations) > 0) {
    cat("\n")
    print(gating_tree(workspace))
  }
  invisible(x)
}

workspace_summary <- function(workspace) {
  pops <- unique(workspace$populations$population)
  n_gates <- nrow(workspace$gates)
  n_over <- length(unique(stats::na.omit(workspace$vertices$sample)))
  paste0(
    n_gates, " gate", if (n_gates == 1) "" else "s", ", ",
    length(pops), " population", if (length(pops) == 1) "" else "s",
    if (n_over > 0) sprintf(", adjusted for %d sample%s", n_over, if (n_over == 1) "" else "s") else ""
  )
}

# dplyr -------------------------------------------------------------------------------

# A data frame derived from `template`: a cyto_tbl with its entries while it
# has an events column, otherwise a plain tibble.
cyto_restore <- function(data, template) {
  if (!"events" %in% names(data) || !is_events(data$events)) {
    attr(data, "workspace") <- NULL
    return(tibble::as_tibble(data))
  }
  new_cyto_tbl(data, data_entries(template))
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
      "Can't combine data with different entries.",
      "i" = "Combine the samples from {.fn read_fcs} first, then make them data with {.fn cyto_data}."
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
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), data_entries(x))
}

#' @exportS3Method vctrs::vec_ptype2
vec_ptype2.tbl_df.cyto_tbl <- function(x, y, ...) {
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), data_entries(y))
}

#' @exportS3Method vctrs::vec_ptype2
vec_ptype2.cyto_tbl.data.frame <- function(x, y, ...) {
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), data_entries(x))
}

#' @exportS3Method vctrs::vec_ptype2
vec_ptype2.data.frame.cyto_tbl <- function(x, y, ...) {
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), data_entries(y))
}

#' @exportS3Method vctrs::vec_cast
vec_cast.cyto_tbl.cyto_tbl <- function(x, to, ...) {
  new_cyto_tbl(vctrs::tib_cast(x, to, ...), data_entries(to))
}

#' @exportS3Method vctrs::vec_cast
vec_cast.cyto_tbl.tbl_df <- function(x, to, ...) {
  new_cyto_tbl(vctrs::tib_cast(x, to, ...), data_entries(to))
}

#' @exportS3Method vctrs::vec_cast
vec_cast.cyto_tbl.data.frame <- function(x, to, ...) {
  new_cyto_tbl(vctrs::tib_cast(x, to, ...), data_entries(to))
}

#' @exportS3Method vctrs::vec_cast
vec_cast.tbl_df.cyto_tbl <- function(x, to, ...) {
  vctrs::tib_cast(x, to, ...)
}

#' @exportS3Method vctrs::vec_cast
vec_cast.data.frame.cyto_tbl <- function(x, to, ...) {
  vctrs::df_cast(x, to, ...)
}
