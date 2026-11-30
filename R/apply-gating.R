# Applying gates ---------------------------------------------------------------------
#
# Gate membership is a logical vector over all events of a sample. Each gate is
# evaluated on all events (not only those of its parent), and a population is
# the AND over the steps of its path, with NOT steps negated. This gives the
# same result as gating step by step, and lets every gate mask be cached on its
# own: workspaces that share gates, and populations that share path steps, reuse
# the same masks.

# Definition of one gate for one sample: the gate row and the vertices that
# apply (the per-sample adjustment if there is one, otherwise the default).
gate_definition <- function(workspace, gate, sample) {
  row <- workspace$gates[workspace$gates$gate == gate, , drop = FALSE]
  v <- workspace$vertices[workspace$vertices$gate == gate, , drop = FALSE]
  own <- if (is.na(sample)) v[0, ] else v[v$sample %in% sample, , drop = FALSE]
  v <- if (nrow(own) > 0) own else v[is.na(v$sample), , drop = FALSE]
  v <- v[order(v$vertex), , drop = FALSE]
  list(row = row, vertices = data.frame(x = v$x, y = v$y))
}

# Membership of the events of one events element in one gate.
gate_mask <- function(e, sample, workspace, gate, call = rlang::caller_env()) {
  def <- gate_definition(workspace, gate, sample)
  key <- paste0("gate#", rlang::hash(list(event_key(e), as.list(def$row[setdiff(names(def$row), c("gate", "gate_set"))]), def$vertices)))
  hit <- the$cache[[key]]
  if (!is.null(hit)) {
    return(hit)
  }
  m <- event_matrix(e)
  row <- def$row
  values <- function(channel) {
    j <- channel_index(e$channels, channel)
    if (is.na(j)) {
      cli::cli_abort(
        c(
          "Gate {.val {gate}} uses channel {.val {channel}}, which {.file {basename(e$path)}} doesn't have.",
          "i" = "Available: {.val {e$channels$name}}."
        ),
        call = call
      )
    }
    m[, j]
  }
  x <- values(row$x)
  v <- def$vertices
  mask <- switch(row$type,
    interval = x >= v$x[1] & x < v$x[2],
    rectangle = {
      y <- values(row$y)
      x >= v$x[1] & x < v$x[2] & y >= v$y[1] & y < v$y[2]
    },
    quadrant = {
      y <- values(row$y)
      right <- x >= v$x[1]
      top <- y >= v$y[1]
      switch(row$quadrant,
        "x+y+" = right & top,
        "x-y+" = !right & top,
        "x-y-" = !right & !top,
        "x+y-" = right & !top
      )
    },
    polygon = {
      y <- values(row$y)
      # Straight edges in the display space the gate was drawn in.
      tx <- transform_from_row(row, "x_")
      ty <- transform_from_row(row, "y_")
      point_in_polygon(tx$transform(x), ty$transform(y), tx$transform(v$x), ty$transform(v$y))
    }
  )
  mask[is.na(mask)] <- FALSE
  cache_store(key, mask)
  mask
}

# Even-odd rule (ray casting), vectorised over points.
point_in_polygon <- function(px, py, vx, vy) {
  inside <- logical(length(px))
  n <- length(vx)
  j <- n
  for (i in seq_len(n)) {
    crosses <- (vy[i] > py) != (vy[j] > py)
    hit <- crosses & (px < (vx[j] - vx[i]) * (py - vy[i]) / (vy[j] - vy[i]) + vx[i])
    hit[is.na(hit)] <- FALSE
    inside <- xor(inside, hit)
    j <- i
  }
  inside
}

# Membership in a path (data frame of gate, negate); an empty path is all events.
path_mask <- function(e, sample, workspace, steps, call = rlang::caller_env()) {
  mask <- rep(TRUE, e$layout$n_events)
  for (i in seq_len(nrow(steps))) {
    g <- gate_mask(e, sample, workspace, steps$gate[i], call = call)
    mask <- mask & if (steps$negate[i]) !g else g
  }
  mask
}

# Populations ----------------------------------------------------------------------------

# A population reference: the name of a population, or a path ("Cells > Live").
# Returns the label used in results, the path string and the steps.
resolve_population <- function(workspace, population, call = rlang::caller_env()) {
  if (!is.character(population) || length(population) != 1 || is.na(population)) {
    cli::cli_abort("A population must be a single string: a population name or a path.", call = call)
  }
  pops <- workspace$populations
  if (population %in% pops$population) {
    s <- pops[pops$population == population, , drop = FALSE]
    s <- s[order(s$step), , drop = FALSE]
    steps <- data.frame(gate = s$gate, negate = s$negate, stringsAsFactors = FALSE)
    label <- population
  } else {
    steps <- rlang::try_fetch(parse_path(population), error = function(e) NULL)
    if (is.null(steps) || !all(steps$gate %in% workspace$gates$gate)) {
      cli::cli_abort(
        c(
          "Can't find population {.val {population}}.",
          "i" = "Use a population name ({.val {unique(pops$population)}}) or a path of gates such as {.val Cells > Live}."
        ),
        call = call
      )
    }
    label <- path_label(steps$gate, steps$negate)
  }
  list(label = label, path = path_label(steps$gate, steps$negate), steps = steps)
}

resolve_populations <- function(workspace, populations, call = rlang::caller_env()) {
  populations <- populations %||% unique(workspace$populations$population)
  if (length(populations) == 0) {
    cli::cli_abort(
      c("The workspace has no populations.", "i" = "Add them with {.fn add_population}, or name paths in {.arg populations}."),
      call = call
    )
  }
  lapply(populations, resolve_population, workspace = workspace, call = call)
}

sample_names <- function(data) {
  if ("sample" %in% names(data)) as.character(data$sample) else rep(NA_character_, nrow(data))
}

# Frequencies ----------------------------------------------------------------------------

#' Get population frequencies
#'
#' Counts the events of each population in each sample and returns a long
#' tibble, one row per sample and population, ready for tidyplots.
#'
#' @param data A tibble of samples from [read_fcs()].
#' @param workspace A workspace from [new_workspace()]. `NULL` uses the workspace attached
#'   to `data` with [set_workspace()].
#' @param populations Populations (see [add_population()]) or paths of gates
#'   such as `"Cells > Live > CD3+"`. `NULL` returns all populations of the
#'   workspace.
#' @param of A population to also report frequencies of, for example `"Cells >
#'   Live"` for "% of live cells". It must be a step on the path of each
#'   population, otherwise the frequency is `NA`.
#'
#' @returns A tibble with the sample metadata and the columns:
#'   * `population`: name of the population, or the path if not named.
#'   * `path`: the path through gates.
#'   * `parent`: the path of the parent population (`"All events"` for the
#'     first step).
#'   * `count`, `parent_count`, `total_count`: events in the population, its
#'     parent and the sample.
#'   * `percent_of_parent`, `percent_of_total`: frequencies in percent.
#'   * with `of`: `reference`, `reference_count` and `percent_of_reference`.
#'
#' @examples
#' \dontrun{
#' samples <- set_workspace(samples, workspace)
#' get_frequencies(samples)
#' get_frequencies(samples, "Tregs", of = "Cells > Live")
#' get_frequencies(samples, workspace = alternative_workspace)
#' }
#' @export
get_frequencies <- function(data, populations = NULL, of = NULL, workspace = NULL) {
  data <- check_samples(data)
  workspace <- resolve_workspace(data, workspace)
  data <- compensate(data, workspace)
  pops <- resolve_populations(workspace, populations)
  ref <- if (is.null(of)) NULL else resolve_population(workspace, of)
  check_gate_channels(data, workspace, c(population_gates(pops), ref$steps$gate))
  recs <- vctrs::vec_data(data$events)
  samples <- sample_names(data)
  meta <- data[setdiff(names(data), "events")]

  rows <- lapply(seq_along(recs), function(i) {
    e <- recs[[i]]
    total <- e$layout$n_events
    ref_count <- if (is.null(ref)) NA_real_ else sum(path_mask(e, samples[i], workspace, ref$steps))
    lapply(pops, function(p) {
      n <- nrow(p$steps)
      parent <- p$steps[seq_len(n - 1), , drop = FALSE]
      count <- sum(path_mask(e, samples[i], workspace, p$steps))
      parent_count <- if (n > 1) sum(path_mask(e, samples[i], workspace, parent)) else total
      out <- tibble::tibble(
        population = p$label,
        path = p$path,
        parent = if (n > 1) path_label(parent$gate, parent$negate) else "All events",
        count = as.integer(count),
        parent_count = as.integer(parent_count),
        total_count = as.integer(total),
        percent_of_parent = 100 * count / parent_count,
        percent_of_total = 100 * count / total
      )
      if (!is.null(ref)) {
        on_path <- is_prefix(ref$steps, p$steps)
        out$reference <- ref$label
        out$reference_count <- as.integer(ref_count)
        out$percent_of_reference <- if (on_path) 100 * count / ref_count else NA_real_
      }
      tibble::as_tibble(c(meta[i, , drop = FALSE], out))
    })
  })
  vctrs::vec_rbind(!!!unlist(rows, recursive = FALSE))
}

is_prefix <- function(prefix, steps) {
  n <- nrow(prefix)
  n <= nrow(steps) &&
    identical(prefix$gate, steps$gate[seq_len(n)]) &&
    identical(prefix$negate, steps$negate[seq_len(n)])
}

# MFI ---------------------------------------------------------------------------------

#' Get median fluorescence intensities
#'
#' Summarises markers within each population and sample and returns a long
#' tibble, one row per sample, population and marker, ready for tidyplots.
#' Values are compensated and on the linear scale.
#'
#' @inheritParams get_frequencies
#' @param ... Markers (channels) to summarise, as names or strings (see
#'   [get_channels()]). Leave empty for all channels.
#' @param statistic `"median"` (the usual MFI) or `"mean"`.
#'
#' @returns A tibble with the sample metadata and the columns `population`,
#'   `path`, `marker`, `statistic`, `value` and `count` (events the value is
#'   based on; `value` is `NA` if there are none).
#' @examples
#' \dontrun{
#' get_mfi(samples, CD25, Ctla4, populations = c("Tregs", "Tconv"))
#'
#' # all channels
#' get_mfi(samples, populations = "Tregs")
#' }
#' @export
get_mfi <- function(data, ..., populations = NULL, statistic = c("median", "mean"), workspace = NULL) {
  data <- check_samples(data)
  workspace <- resolve_workspace(data, workspace)
  data <- compensate(data, workspace)
  statistic <- rlang::arg_match(statistic)
  markers <- vapply(rlang::ensyms(...), rlang::as_string, character(1))
  if (length(markers) == 0) {
    markers <- vctrs::vec_data(data$events)[[1]]$channels$name
  }
  pops <- resolve_populations(workspace, populations)
  check_gate_channels(data, workspace, population_gates(pops))
  idx <- resolve_channels(data$events, markers)
  names_out <- vctrs::vec_data(data$events)[[1]]$channels$name[idx[[1]]]
  recs <- vctrs::vec_data(data$events)
  samples <- sample_names(data)
  meta <- data[setdiff(names(data), "events")]
  summarise <- switch(statistic, median = stats::median, mean = mean)

  rows <- lapply(seq_along(recs), function(i) {
    e <- recs[[i]]
    m <- event_matrix(e)
    lapply(pops, function(p) {
      mask <- path_mask(e, samples[i], workspace, p$steps)
      count <- sum(mask)
      values <- vapply(idx[[i]], function(j) if (count > 0) summarise(m[mask, j]) else NA_real_, numeric(1), USE.NAMES = FALSE)
      values <- unname(values)
      out <- tibble::tibble(
        population = p$label,
        path = p$path,
        marker = names_out,
        statistic = statistic,
        value = values,
        count = as.integer(count)
      )
      tibble::as_tibble(c(meta[rep(i, nrow(out)), , drop = FALSE], out))
    })
  })
  vctrs::vec_rbind(!!!unlist(rows, recursive = FALSE))
}

# Checks ----------------------------------------------------------------------------------

#' Check that a workspace fits the data
#'
#' A workspace is kept separate from the data, so nothing ties the two together
#' until gates are evaluated. `check_workspace()` checks them up front:
#'
#' * every channel used by a gate exists in every sample (an error otherwise);
#' * gates adjusted for single samples (see [adjust_gate()]) name samples that
#'   exist in `data`. Adjustments for missing samples are not an error, as
#'   `data` may be a subset, but they are reported: after renaming files, an
#'   adjustment silently stops applying.
#'
#' Analysis functions check channels themselves before reading events; call
#' `check_workspace()` on the full data set after reading files or building a
#' workspace.
#'
#' @param data A tibble of samples from [read_fcs()].
#' @param workspace A workspace from [new_workspace()]. `NULL` uses the workspace attached
#'   to `data` with [set_workspace()].
#' @returns `data`, invisibly, so it can be used in a pipe.
#' @examples
#' \dontrun{
#' samples <- samples |> set_workspace(read_workspace("workspace")) |> check_workspace()
#' }
#' @export
check_workspace <- function(data, workspace = NULL) {
  data <- check_samples(data)
  workspace <- resolve_workspace(data, workspace)
  validate_workspace(workspace)
  compensate(data, workspace)
  check_gate_channels(data, workspace, workspace$gates$gate)

  adjusted <- unique(stats::na.omit(workspace$vertices$sample))
  unknown <- setdiff(adjusted, sample_names(data))
  if (length(unknown) > 0) {
    gates <- unique(workspace$vertices$gate[workspace$vertices$sample %in% unknown])
    cli::cli_warn(c(
      "{cli::qty(unknown)}Gate{?s} {.val {gates}} {?is/are} adjusted for {length(unknown)} sample{?s} not in {.arg data}: {.val {unknown}}.",
      "i" = "These adjustments don't apply. Fine if {.arg data} is a subset; otherwise check the {.field sample} column."
    ))
  }
  cli::cli_inform(c(
    "v" = "Workspace fits the data: {nrow(workspace$gates)} gate{?s} on {length(unique(c(workspace$gates$x, stats::na.omit(workspace$gates$y))))} channel{?s} in {nrow(data)} sample{?s}."
  ))
  invisible(data)
}

# Every channel used by `gates` must exist in every sample. Checked before any
# events are read, so a workspace for another panel fails early and completely.
check_gate_channels <- function(data, workspace, gates, call = rlang::caller_env()) {
  rows <- workspace$gates[workspace$gates$gate %in% gates, , drop = FALSE]
  if (nrow(rows) == 0) {
    return(invisible())
  }
  channels <- unique(c(rows$x, stats::na.omit(rows$y)))
  recs <- vctrs::vec_data(data$events)
  problems <- character()
  for (i in seq_along(recs)) {
    found <- vapply(channels, function(ch) !is.na(channel_index(recs[[i]]$channels, ch)), logical(1))
    if (!all(found)) {
      problems <- c(problems, sprintf(
        "%s: %s", basename(recs[[i]]$path), paste(channels[!found], collapse = ", ")
      ))
    }
  }
  if (length(problems) > 0) {
    cli::cli_abort(
      c(
        "The workspace uses channels that some samples don't have.",
        stats::setNames(problems, rep("x", length(problems))),
        "i" = "See the channels of the samples with {.fn get_channels}."
      ),
      call = call
    )
  }
  invisible()
}

# Gates used by populations, for the early channel check.
population_gates <- function(pops) {
  unique(unlist(lapply(pops, function(p) p$steps$gate)))
}
