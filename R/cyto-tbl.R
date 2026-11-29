# Cytometry tibbles -------------------------------------------------------------------
#
# read_fcs() returns a `cyto_tbl`: a tibble of samples that can carry a gating
# as an attribute, like sf carries geometry. dplyr verbs keep the gating
# (dplyr_reconstruct() copies attributes); bind_rows() keeps it only if all
# inputs carry the same gating. A tibble that loses its `events` column is no
# longer a cyto_tbl. Operations outside dplyr (base merge(), grouping) may drop
# the gating; functions then fail with "no gating" rather than silently
# working without one.

new_cyto_tbl <- function(x, gating = NULL) {
  x <- tibble::new_tibble(x, class = "cyto_tbl")
  attr(x, "gating") <- gating
  x
}

#' Attach a gating to samples
#'
#' A tibble of samples from [read_fcs()] can carry a gating, so the whole
#' analysis lives in one object: [plot_cells()], [get_frequencies()],
#' [get_mfi()], [get_cells()] and [plot_gating_scheme()] use the attached
#' gating unless a `gating` is passed explicitly. The gating stays attached
#' through dplyr verbs such as `filter()`, `mutate()`, `arrange()` and joins,
#' and the tibble's header shows it.
#'
#' * `set_gating()` attaches a gating, replacing any attached one; `NULL`
#'   detaches it. Swapping gatings is how alternative analyses are compared.
#' * `get_gating()` returns the attached gating, for example to save it with
#'   [write_gating()] or to add gates to it.
#'
#' `bind_rows()` keeps the gating only if all tibbles carry the same one, and
#' fails otherwise. `group_by()` drops it; reattach it with `set_gating()`.
#'
#' @param data A tibble of samples from [read_fcs()].
#' @param gating A gating from [new_gating()], or `NULL`.
#' @returns `set_gating()` returns `data` with the gating attached.
#'   `get_gating()` returns the gating, or `NULL` if none is attached.
#' @examples
#' \dontrun{
#' samples <- read_fcs("fcs_files") |> set_gating(gating)
#' get_frequencies(samples)
#'
#' # Add a gate to the attached gating
#' samples <- samples |>
#'   set_gating(get_gating(samples) |> add_gate("CD25+", gate_interval(CD25, min = 2000)))
#' }
#' @export
set_gating <- function(data, gating) {
  data <- check_samples(data)
  if (!is.null(gating)) {
    gating <- check_gating_arg(gating)
  }
  new_cyto_tbl(data, gating)
}

#' @rdname set_gating
#' @export
get_gating <- function(data) {
  data <- check_samples(data)
  gating <- attr(data, "gating", exact = TRUE)
  if (is.null(gating)) NULL else upgrade_gating(gating)
}

# The gating to use: explicit, else attached, else NULL (or an error if
# required).
resolve_gating <- function(data, gating, required = TRUE, call = rlang::caller_env()) {
  gating <- gating %||% attr(data, "gating", exact = TRUE)
  if (is.null(gating)) {
    if (required) {
      cli::cli_abort(
        c(
          "No gating to use.",
          "i" = "Attach one with {.code set_gating(data, gating)} or pass {.arg gating}."
        ),
        call = call
      )
    }
    return(NULL)
  }
  check_gating_arg(gating, call = call)
}

#' @importFrom pillar tbl_sum
#' @export
tbl_sum.cyto_tbl <- function(x, ...) {
  gating <- attr(x, "gating", exact = TRUE)
  times <- if (cli::is_utf8_output()) " \u00d7 " else " x "
  c(
    "A cytometry tibble" = paste0(format(nrow(x), big.mark = ","), times, ncol(x)),
    "Gating" = if (is.null(gating)) "none (attach one with `set_gating()`)" else gating_summary(gating)
  )
}

gating_summary <- function(gating) {
  pops <- unique(gating$populations$population)
  n_gates <- nrow(gating$gates)
  shown <- if (length(pops) > 4) c(pops[1:4], "...") else pops
  paste0(
    n_gates, " gate", if (n_gates == 1) "" else "s", ", ",
    length(pops), " cell type", if (length(pops) == 1) "" else "s",
    if (length(pops) > 0) paste0(" (", paste(shown, collapse = ", "), ")") else ""
  )
}

# dplyr -------------------------------------------------------------------------------

# A data frame derived from `template`: a cyto_tbl with its gating while it
# has an events column, otherwise a plain tibble.
cyto_restore <- function(data, template) {
  if (!"events" %in% names(data) || !is_events(data$events)) {
    attr(data, "gating") <- NULL
    return(tibble::as_tibble(data))
  }
  new_cyto_tbl(data, attr(template, "gating", exact = TRUE))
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

common_gating <- function(x, y, x_arg = "", y_arg = "") {
  gx <- attr(x, "gating", exact = TRUE)
  gy <- attr(y, "gating", exact = TRUE)
  if (is.null(gx) || is.null(gy) || identical(gx, gy)) {
    return(gx %||% gy)
  }
  cli::cli_abort(
    c(
      "Can't combine samples with different gatings.",
      "i" = "Attach the same gating to both with {.fn set_gating}, or detach with {.code set_gating(data, NULL)}."
    ),
    call = NULL
  )
}

#' @exportS3Method vctrs::vec_ptype2
vec_ptype2.cyto_tbl.cyto_tbl <- function(x, y, ...) {
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), common_gating(x, y))
}

#' @exportS3Method vctrs::vec_ptype2
vec_ptype2.cyto_tbl.tbl_df <- function(x, y, ...) {
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), attr(x, "gating", exact = TRUE))
}

#' @exportS3Method vctrs::vec_ptype2
vec_ptype2.tbl_df.cyto_tbl <- function(x, y, ...) {
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), attr(y, "gating", exact = TRUE))
}

#' @exportS3Method vctrs::vec_ptype2
vec_ptype2.cyto_tbl.data.frame <- function(x, y, ...) {
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), attr(x, "gating", exact = TRUE))
}

#' @exportS3Method vctrs::vec_ptype2
vec_ptype2.data.frame.cyto_tbl <- function(x, y, ...) {
  new_cyto_tbl(vctrs::tib_ptype2(x, y, ...), attr(y, "gating", exact = TRUE))
}

#' @exportS3Method vctrs::vec_cast
vec_cast.cyto_tbl.cyto_tbl <- function(x, to, ...) {
  new_cyto_tbl(vctrs::tib_cast(x, to, ...), attr(to, "gating", exact = TRUE))
}

#' @exportS3Method vctrs::vec_cast
vec_cast.cyto_tbl.tbl_df <- function(x, to, ...) {
  new_cyto_tbl(vctrs::tib_cast(x, to, ...), attr(to, "gating", exact = TRUE))
}

#' @exportS3Method vctrs::vec_cast
vec_cast.cyto_tbl.data.frame <- function(x, to, ...) {
  new_cyto_tbl(vctrs::tib_cast(x, to, ...), attr(to, "gating", exact = TRUE))
}

#' @exportS3Method vctrs::vec_cast
vec_cast.tbl_df.cyto_tbl <- function(x, to, ...) {
  vctrs::tib_cast(x, to, ...)
}

#' @exportS3Method vctrs::vec_cast
vec_cast.data.frame.cyto_tbl <- function(x, to, ...) {
  vctrs::df_cast(x, to, ...)
}
