# Entries --------------------------------------------------------------------------------
#
# What is decided by hand in an analysis (the "entries") is kept as a set of
# plain tibbles without list-columns, attached to the samples by cyto_data()
# (see cyto-tbl.R). Internally this set is called a workspace; the API has no
# function or argument of that name.
# * gates:       one row per gate (geometry type, channels, the transforms it
#                was drawn in).
# * vertices:    one row per vertex; `sample` is NA for the default shape and
#                a sample name for per-sample adjustments.
# * populations: one row per step of a named population's path through gates;
#                `negate` marks NOT steps.
# * channels:    default transform per channel, for new gates and plots.
# * spillover:   the spillover matrix, one row per pair of detectors whose
#                spillover is not 0 (see compensation.R); empty for none.
# Two fields record how the data object was made, for the code cyto_gadget()
# prints (see workspace-code.R):
# * input:       the expression cyto_data() was given its samples as.
# * start:       the compensation it started with: "files", "none" or a
#                sample name, and `start_spillover`, that matrix's table.

# Entries without samples: empty, or started from samples (their files'
# spillover matrix, and transforms estimated from their events). Internal:
# users start with cyto_data().
new_workspace <- function(samples = NULL, max_events = 10000, spillover = NULL) {
  workspace <- new_workspace_object(
    gates = empty_gates(),
    vertices = empty_vertices(),
    populations = empty_populations(),
    channels = empty_channels(),
    spillover = empty_spillover()
  )
  if (is.null(samples)) {
    if (!is.null(spillover) && !identical(spillover, "none")) {
      workspace$spillover <- spillover_table(check_spillover(spillover))
    }
    return(workspace)
  }
  samples <- check_samples(samples)
  workspace$spillover <- spillover_table(start_spillover(samples, spillover))
  workspace$channels <- channels_from_samples(compensate(samples, workspace), max_events)
  workspace
}

new_workspace_object <- function(gates, vertices, populations, channels, spillover,
                                 input = NULL, start = "none", start_spillover = empty_spillover()) {
  structure(
    list(gates = gates, vertices = vertices, populations = populations, channels = channels,
         spillover = spillover, input = input, start = start, start_spillover = start_spillover),
    class = "tidycyto_workspace"
  )
}

is_workspace <- function(x) {
  inherits(x, "tidycyto_workspace")
}

check_workspace_arg <- function(workspace, arg = rlang::caller_arg(workspace), call = rlang::caller_env()) {
  if (!is_workspace(workspace)) {
    cli::cli_abort("{.arg {arg}} must be data from {.fn cyto_data}.", call = call)
  }
  workspace
}

# Channels without a setting get a transform estimated from the samples: the
# gadget's start on new data (see cyto_gadget()). Settings that exist stay.
estimate_missing_channels <- function(workspace, samples, max_events = 10000) {
  info <- vctrs::vec_data(samples$events)[[1]]$channels
  if (all(info$name %in% workspace$channels$channel)) {
    return(workspace)
  }
  estimated <- channels_from_samples(compensate(samples, workspace), max_events)
  new <- estimated[!estimated$channel %in% workspace$channels$channel, , drop = FALSE]
  workspace$channels <- vctrs::vec_rbind(workspace$channels, new)
  workspace
}

# Table schemas -------------------------------------------------------------------------

transform_columns <- function(prefix) {
  stats::setNames(
    list(character(), numeric(), numeric(), numeric(), numeric(), numeric()),
    paste0(prefix, c("transform", "t", "w", "m", "a", "cofactor"))
  )
}

empty_gates <- function() {
  tibble::as_tibble(c(
    list(gate = character(), gate_set = character(), type = character(), quadrant = character(),
         x = character(), y = character()),
    transform_columns("x_"),
    transform_columns("y_")
  ))
}

empty_vertices <- function() {
  tibble::tibble(gate = character(), sample = character(), vertex = integer(), x = numeric(), y = numeric())
}

empty_populations <- function() {
  tibble::tibble(population = character(), step = integer(), gate = character(), negate = logical())
}

empty_channels <- function() {
  tibble::as_tibble(c(
    list(channel = character()),
    transform_columns(""),
    list(decades_neg = numeric(), decades_pos = numeric())
  ))
}

# One row of the channels table: the channel's transform and its axis range in
# decades (NA: the default end of the transform's display range).
channel_row <- function(channel, transform, decades = c(NA_real_, NA_real_)) {
  tibble::as_tibble(c(
    list(channel = channel),
    transform_to_row(transform, ""),
    list(decades_neg = as.numeric(decades[1]), decades_pos = as.numeric(decades[2]))
  ))
}

# A transform as one row of columns with a prefix, and back.
transform_to_row <- function(transform, prefix) {
  p <- transform$params
  num <- function(v) if (is.null(v)) NA_real_ else as.numeric(v)
  stats::setNames(
    list(p$type, num(p$t), num(p$w), num(p$m), num(p$a), num(p$cofactor)),
    paste0(prefix, c("transform", "t", "w", "m", "a", "cofactor"))
  )
}

transform_from_row <- function(row, prefix) {
  get <- function(field) row[[paste0(prefix, field)]]
  type <- get("transform")
  if (is.na(type)) {
    return(NULL)
  }
  params <- switch(type,
    logicle = list(type = "logicle", t = get("t"), w = get("w"), m = get("m"), a = get("a")),
    arcsinh = list(type = "arcsinh", cofactor = get("cofactor"), t = get("t")),
    linear = list(type = "linear", t = get("t"))
  )
  build_transform(params)
}

# Channel transforms --------------------------------------------------------------------

channels_from_samples <- function(samples, max_events) {
  info <- vctrs::vec_data(samples$events)[[1]]$channels
  keys <- info$name
  ev <- collect_events(samples, keys, max_events)
  rows <- lapply(seq_along(keys), function(i) {
    ch <- channel_info(samples, keys[i])
    tr <- resolve_transform("auto", ch, ev[[ch$name]])
    channel_row(ch$name, tr)
  })
  vctrs::vec_rbind(empty_channels(), !!!rows)
}

# Transform of a channel: from the workspace, or a default that is added to it.
channel_transform <- function(workspace, channel) {
  row <- workspace$channels[workspace$channels$channel == channel, , drop = FALSE]
  if (nrow(row) == 1) {
    return(list(workspace = workspace, transform = transform_from_row(row, "")))
  }
  type <- channel_type(channel)
  transform <- if (type == "fluorescence") transform_logicle() else linear_transform()
  workspace$channels <- vctrs::vec_rbind(workspace$channels, channel_row(channel, transform))
  list(workspace = workspace, transform = transform)
}

# Adding and removing gates -------------------------------------------------------------

#' Add, adjust and remove gates
#'
#' * `add_gate()` adds a gate. Quadrant gates add four gates.
#' * `adjust_gate()` changes the shape of a gate, for all samples or, with
#'   `sample`, only for some. Per-sample shapes cover samples that need a
#'   nudged gate, for example after a shift between batches.
#' * `remove_gate()` removes a gate that no population uses.
#'
#' @param x Data from [cyto_data()].
#' @param name Gate name. For quadrant gates, `NULL` (names from
#'   [gate_quadrant()]) or four names. For `adjust_gate()` on a quadrant gate,
#'   the name of any of its four gates; all four move together.
#' @param gate A gate from [gate_polygon()], [gate_rectangle()],
#'   [gate_interval()] or [gate_quadrant()]. For `adjust_gate()`, a gate of
#'   the same type and channels.
#' @param sample Sample names (values of the `sample` column of
#'   [read_fcs()]) to adjust the gate for. `NULL` changes the default shape.
#' @returns `x`, updated.
#' @examples
#' \dontrun{
#' workspace <-
#'   cyto_data(fcs) |>
#'   add_gate("CD4+", gate_interval(CD4, min = 3000)) |>
#'   adjust_gate("CD4+", gate_interval(CD4, min = 4000), sample = "donor_7")
#' }
#' @export
add_gate <- function(x, name = NULL, gate) {
  update_workspace(x, function(workspace) {
    workspace <- check_workspace_arg(workspace)
    if (!is_gate(gate)) {
      cli::cli_abort("{.arg gate} must be a gate, for example from {.fn gate_polygon}.")
    }
    names <- gate_names(gate, name)
    existing <- intersect(names, workspace$gates$gate)
    if (length(existing) > 0) {
      cli::cli_abort(
        c(
          "{cli::qty(existing)}Gate{?s} {.val {existing}} already exist{?s/}.",
          "i" = "Use {.fn adjust_gate} to change a gate, or {.fn remove_gate} first."
        )
      )
    }

    res <- resolve_gate_transforms(workspace, gate)
    workspace <- res$workspace
    gate <- res$gate

    rows <- lapply(seq_along(names), function(i) {
      tibble::as_tibble(c(
        list(
          gate = names[i],
          gate_set = names[1],
          type = gate$type,
          quadrant = if (gate$type == "quadrant") quadrant_positions[i] else NA_character_,
          x = gate$x,
          y = gate$y
        ),
        transform_to_row(gate$x_transform, "x_"),
        if (is.null(gate$y_transform)) {
          stats::setNames(as.list(rep(NA, 6)), names(transform_columns("y_")))
        } else {
          transform_to_row(gate$y_transform, "y_")
        }
      ))
    })
    workspace$gates <- vctrs::vec_rbind(empty_gates(), workspace$gates, !!!rows)
    workspace$vertices <- vctrs::vec_rbind(
      workspace$vertices,
      !!!lapply(names, function(n) vertex_rows(n, NA_character_, gate$vertices))
    )
    workspace
  })
}

gate_names <- function(gate, name, call = rlang::caller_env()) {
  if (gate$type == "quadrant") {
    name <- name %||% gate$names
    if (!is.character(name) || length(name) != 4 || anyNA(name) || anyDuplicated(name)) {
      cli::cli_abort("A quadrant gate needs four different names, or {.code NULL} for the defaults.", call = call)
    }
    return(name)
  }
  if (!is.character(name) || length(name) != 1 || is.na(name) || name == "") {
    cli::cli_abort("{.arg name} must be a single, non-empty string.", call = call)
  }
  if (grepl(">", name, fixed = TRUE) || startsWith(name, "!")) {
    cli::cli_abort("Gate names can't contain {.val >} or start with {.val !}; they are used in population paths.", call = call)
  }
  name
}

# Transforms a gate was drawn in: its own, or the channel defaults. A channel
# the workspace doesn't know yet gets the gate's transform as its default.
resolve_gate_transforms <- function(workspace, gate) {
  for (axis in c("x", "y")) {
    channel <- gate[[axis]]
    field <- paste0(axis, "_transform")
    if (is.na(channel)) {
      next
    }
    known <- channel %in% workspace$channels$channel
    if (is.null(gate[[field]])) {
      res <- channel_transform(workspace, channel)
      workspace <- res$workspace
      gate[[field]] <- res$transform
    } else if (!known) {
      workspace$channels <- vctrs::vec_rbind(workspace$channels, channel_row(channel, gate[[field]]))
    }
  }
  list(workspace = workspace, gate = gate)
}

vertex_rows <- function(gate, sample, vertices) {
  tibble::tibble(
    gate = gate,
    sample = sample,
    vertex = seq_len(nrow(vertices)),
    x = vertices$x,
    y = vertices$y
  )
}

#' @rdname add_gate
#' @export
adjust_gate <- function(x, name, gate, sample = NULL) {
  update_workspace(x, function(workspace) {
    workspace <- check_workspace_arg(workspace)
    row <- workspace$gates[workspace$gates$gate == name, , drop = FALSE]
    if (nrow(row) == 0) {
      cli::cli_abort("Can't find gate {.val {name}}.")
    }
    if (!is_gate(gate) || gate$type != row$type || gate$x != row$x || !identical(gate$y, row$y)) {
      cli::cli_abort(
        "{.arg gate} must be a {row$type} gate on the same channels as {.val {name}}."
      )
    }
    if (!is.null(sample) && (!is.character(sample) || anyNA(sample) || length(sample) == 0)) {
      cli::cli_abort("{.arg sample} must be a character vector of sample names, or {.code NULL}.")
    }
    members <- workspace$gates$gate[workspace$gates$gate_set == row$gate_set]
    targets <- sample %||% NA_character_
    v <- workspace$vertices
    # `%in%` matches NA to NA, so this also covers the default shape.
    drop <- v$gate %in% members & v$sample %in% targets
    rows <- list()
    for (m in members) {
      for (s in targets) {
        rows <- c(rows, list(vertex_rows(m, s, gate$vertices)))
      }
    }
    workspace$vertices <- vctrs::vec_rbind(v[!drop, ], !!!rows)
    workspace
  })
}

#' @rdname add_gate
#' @export
remove_gate <- function(x, name) {
  update_workspace(x, function(workspace) {
    workspace <- check_workspace_arg(workspace)
    missing <- setdiff(name, workspace$gates$gate)
    if (length(missing) > 0) {
      cli::cli_abort("{cli::qty(missing)}Can't find gate{?s} {.val {missing}}.")
    }
    used <- workspace$populations[workspace$populations$gate %in% name, , drop = FALSE]
    if (nrow(used) > 0) {
      cli::cli_abort(
        c(
          "{cli::qty(unique(used$gate))}Gate{?s} {.val {unique(used$gate)}} {?is/are} used by {.val {unique(used$population)}}.",
          "i" = "Remove these populations first with {.fn remove_population}."
        )
      )
    }
    workspace$gates <- workspace$gates[!workspace$gates$gate %in% name, ]
    workspace$vertices <- workspace$vertices[!workspace$vertices$gate %in% name, ]
    workspace
  })
}

# Populations -------------------------------------------------------------------------

#' Add and remove populations
#'
#' A population is a path through gates, read from left to right: each gate is
#' applied to the events of the previous step. `"Cells > Live > CD3+ > CD4+ >
#' Foxp3+"` defines regulatory T cells. A leading `!` negates a gate:
#' `"Cells > Live > CD3+ > CD4+ > !Foxp3+"` are conventional CD4 T cells.
#'
#' Every step of a path is a population too, named by its path (`"Cells >
#' Live > CD3+"`), so the frequency of each population within its parent is
#' always defined. Populations that share the first steps of their paths form
#' the gating tree.
#'
#' @inheritParams add_gate
#' @param name Name of the population, for example `"Tregs"`.
#' @param path The path, as a single string with steps separated by `>`, or as
#'   a character vector of gate names.
#' @returns `x`, updated.
#' @examples
#' \dontrun{
#' workspace <-
#'   cyto_data(fcs) |>
#'   add_gate("CD4+", gate_interval(CD4, min = 3000)) |>
#'   add_gate("Foxp3+", gate_interval(Foxp3, min = 800)) |>
#'   add_population("Tregs", "CD4+ > Foxp3+") |>
#'   add_population("Tconv", "CD4+ > !Foxp3+")
#' }
#' @export
add_population <- function(x, name, path) {
  update_workspace(x, function(workspace) {
    workspace <- check_workspace_arg(workspace)
    if (!is.character(name) || length(name) != 1 || is.na(name) || name == "") {
      cli::cli_abort("{.arg name} must be a single, non-empty string.")
    }
    if (name %in% workspace$populations$population) {
      cli::cli_abort(
        c("Population {.val {name}} already exists.", "i" = "Remove it first with {.fn remove_population}.")
      )
    }
    steps <- parse_path(path)
    missing <- setdiff(steps$gate, workspace$gates$gate)
    if (length(missing) > 0) {
      cli::cli_abort(
        c(
          "{cli::qty(missing)}Can't find gate{?s} {.val {missing}}.",
          "i" = "Add gates with {.fn add_gate} before using them in a path."
        )
      )
    }
    rows <- tibble::tibble(population = name, step = seq_len(nrow(steps)), gate = steps$gate, negate = steps$negate)
    workspace$populations <- vctrs::vec_rbind(workspace$populations, rows)
    workspace
  })
}

#' @rdname add_population
#' @export
remove_population <- function(x, name) {
  update_workspace(x, function(workspace) {
    workspace <- check_workspace_arg(workspace)
    missing <- setdiff(name, workspace$populations$population)
    if (length(missing) > 0) {
      cli::cli_abort("{cli::qty(missing)}Can't find population{?s} {.val {missing}}.")
    }
    workspace$populations <- workspace$populations[!workspace$populations$population %in% name, ]
    workspace
  })
}

parse_path <- function(path, call = rlang::caller_env()) {
  if (!is.character(path) || length(path) == 0 || anyNA(path)) {
    cli::cli_abort("{.arg path} must be a string like {.val Cells > Live > CD3+}, or a character vector of gate names.", call = call)
  }
  if (length(path) == 1) {
    path <- strsplit(path, ">", fixed = TRUE)[[1]]
  }
  path <- trimws(path)
  if (any(path == "" | path == "!")) {
    cli::cli_abort("{.arg path} has an empty step.", call = call)
  }
  negate <- startsWith(path, "!")
  gate <- trimws(sub("^!", "", path))
  if (anyDuplicated(gate)) {
    cli::cli_abort("{.arg path} uses gate {.val {gate[duplicated(gate)]}} twice.", call = call)
  }
  data.frame(gate = gate, negate = negate, stringsAsFactors = FALSE)
}

# Path strings ("Cells > Live > !Foxp3+") from populations rows of one population.
path_label <- function(gate, negate) {
  paste0(ifelse(negate, "!", ""), gate, collapse = " > ")
}

# Printing ------------------------------------------------------------------------------

compensation_summary <- function(workspace) {
  m <- spillover_matrix(workspace)
  if (is.null(m)) {
    return("not compensated")
  }
  n <- nrow(workspace$spillover)
  sprintf("compensated (%d spillover value%s, %d detectors)", n, if (n == 1) "" else "s", ncol(m))
}

#' @export
format.tidycyto_workspace <- function(x, ...) {
  n_gates <- nrow(x$gates)
  n_pops <- length(unique(x$populations$population))
  n_over <- length(unique(stats::na.omit(x$vertices$sample)))
  c(
    sprintf(
      "<entries> %d gate%s, %d population%s, %d channel%s%s, %s",
      n_gates, if (n_gates == 1) "" else "s",
      n_pops, if (n_pops == 1) "" else "s",
      nrow(x$channels), if (nrow(x$channels) == 1) "" else "s",
      if (n_over > 0) sprintf(", adjusted for %d sample%s", n_over, if (n_over == 1) "" else "s") else "",
      compensation_summary(x)
    )
  )
}

#' @export
print.tidycyto_workspace <- function(x, ...) {
  cat(format(x), "\n", sep = "")
  if (nrow(x$populations) > 0) {
    cat("\n")
    print(gating_tree(x))
  }
  if (nrow(x$gates) > 0) {
    cat("\nGates:\n")
    times <- if (cli::is_utf8_output()) " \u00d7 " else " x "
    channels <- ifelse(is.na(x$gates$y), x$gates$x, paste0(x$gates$x, times, x$gates$y))
    n_adj <- vapply(x$gates$gate, function(g) {
      length(unique(stats::na.omit(x$vertices$sample[x$vertices$gate == g])))
    }, integer(1))
    adj <- ifelse(n_adj > 0, sprintf(" (adjusted for %d sample%s)", n_adj, ifelse(n_adj == 1, "", "s")), "")
    width <- max(nchar(x$gates$gate))
    lines <- sprintf("  %-*s  %-9s %s%s", width, x$gates$gate, x$gates$type, channels, adj)
    cat(lines, sep = "\n")
  }
  invisible(x)
}

# Tree of all populations: nodes are path prefixes, labelled by their last
# step and by the populations that end there.
gating_tree <- function(workspace) {
  pops <- workspace$populations
  pops <- pops[order(match(pops$population, unique(pops$population)), pops$step), ]
  ids <- character()
  labels <- character()
  parents <- character()
  for (p in unique(pops$population)) {
    steps <- pops[pops$population == p, ]
    for (i in seq_len(nrow(steps))) {
      id <- path_label(steps$gate[seq_len(i)], steps$negate[seq_len(i)])
      if (!id %in% ids) {
        ids <- c(ids, id)
        labels <- c(labels, path_label(steps$gate[i], steps$negate[i]))
        parents <- c(parents, if (i == 1) "All events" else path_label(steps$gate[seq_len(i - 1)], steps$negate[seq_len(i - 1)]))
      }
    }
  }
  ends <- vapply(unique(pops$population), function(p) {
    s <- pops[pops$population == p, ]
    path_label(s$gate, s$negate)
  }, character(1))
  names_at <- vapply(ids, function(id) paste(names(ends)[ends == id], collapse = ", "), character(1))
  labels <- ifelse(names_at == "", labels, paste0(labels, "  [", names_at, "]"))
  nodes <- data.frame(
    id = c("All events", ids),
    label = c("All events", labels),
    stringsAsFactors = FALSE
  )
  nodes$children <- lapply(nodes$id, function(id) ids[parents == id])
  cli::tree(nodes[c("id", "children", "label")], root = "All events")
}


# Verbs take data from cyto_data(), whose entries `f` updates, or (internally,
# in the gadget and tests) the entries themselves.
update_workspace <- function(x, f, call = rlang::caller_env()) {
  # Errors raised inside `f` should name the verb, not `f(x)`.
  verb_call <- rlang::frame_call(call)
  run <- function(workspace) {
    tryCatch(f(workspace), rlang_error = function(e) {
      if (is.call(e$call) && identical(e$call[[1]], quote(f))) {
        e$call <- verb_call
      }
      stop(e)
    })
  }
  if (is_workspace(x)) {
    return(run(x))
  }
  if (is_cyto_data(x)) {
    return(new_cyto_tbl(check_samples(x), run(data_entries(x))))
  }
  if (is.data.frame(x) && is_events(x$events)) {
    cli::cli_abort(
      c(
        "{.arg x} must be data from {.fn cyto_data}, not plain samples.",
        "i" = "Start with {.code workspace <- cyto_data(samples)}."
      ),
      call = call
    )
  }
  cli::cli_abort("{.arg x} must be data from {.fn cyto_data}.", call = call)
}


# Channel settings ------------------------------------------------------------------------

#' Adjust a channel's axis
#'
#' Every channel has one transform and one axis range for the whole
#' experiment, kept in the data: [plot_events()], [plot_gating_scheme()] and
#' [cyto_gadget()] all use them, so a channel looks the same in every plot.
#'
#' Changing a channel's transform changes how it is displayed, not which
#' events are inside a gate: every gate keeps the transform it was drawn in,
#' and its outline is drawn correctly on any axis.
#'
#' @inheritParams add_gate
#' @param channel The channel, as a name or string (see [get_channels()]).
#' @param transform A transform from [transform_logicle()] or
#'   [transform_arcsinh()], or `"linear"`. `NULL` keeps the current one.
#' @param w Shorthand for a logicle transform with this width of the linear
#'   region around zero (see [transform_logicle()]): the other parameters of
#'   a logicle transform stay, any other transform becomes logicle with
#'   default parameters. Not together with `transform`.
#' @param decades The axis range `c(neg, pos)` in decades, from `-10^neg` to
#'   `10^pos`, as in [decades()]; `NA` keeps the default end of the transform's
#'   display range, so `c(NA, NA)` resets it. `NULL` keeps the current range.
#' @returns `x`, updated.
#' @examples
#' \dontrun{
#' workspace <- cyto_data(fcs) |> adjust_channel(CD4, w = 0.8)
#' workspace <- workspace |>
#'   adjust_channel(CD4, transform = transform_logicle(w = 1), decades = c(2, 5))
#' }
#' @export
adjust_channel <- function(x, channel, transform = NULL, w = NULL, decades = NULL) {
  channel <- rlang::as_string(rlang::ensym(channel))
  if (!is.null(w)) {
    if (!is.null(transform)) {
      cli::cli_abort("Give {.arg transform} or {.arg w}, not both.")
    }
    if (!is.numeric(w) || length(w) != 1 || !is.finite(w)) {
      cli::cli_abort("{.arg w} must be a single number.")
    }
  }
  update_workspace(x, function(workspace) {
    if (!is.null(transform)) {
      transform <- check_gate_transform(transform)
    }
    if (!is.null(decades)) {
      check_decades_arg(decades)
    }
    i <- which(workspace$channels$channel == channel)
    if (length(i) == 0) {
      workspace <- channel_transform(workspace, channel)$workspace
      i <- which(workspace$channels$channel == channel)
    }
    row <- workspace$channels[i, , drop = FALSE]
    current <- transform_from_row(row, "")
    if (!is.null(w)) {
      p <- current$params
      transform <- if (identical(p$type, "logicle")) {
        transform_logicle(t = p$t, w = w, m = p$m, a = p$a)
      } else {
        transform_logicle(w = w)
      }
    }
    new <- channel_row(
      channel,
      transform %||% current,
      decades %||% c(row$decades_neg, row$decades_pos)
    )
    workspace$channels[i, ] <- new
    workspace
  })
}

check_decades_arg <- function(decades, call = rlang::caller_env()) {
  ok <- is.numeric(decades) || all(is.na(decades))
  ok <- ok && length(decades) == 2 &&
    all(is.na(decades) | (decades >= 0 & decades == round(decades))) &&
    !isTRUE(decades[2] == 0)
  if (!ok) {
    cli::cli_abort(
      c(
        "{.arg decades} must be {.code c(neg, pos)}: two whole numbers of at least 0, or {.code NA}.",
        "i" = "For example {.code c(2, 5)} shows {.code -10^2} to {.code 10^5}."
      ),
      call = call
    )
  }
}

# Axis range of a channel in decades, or NULL if the workspace sets none.
channel_decades <- function(workspace, channel) {
  if (is.null(workspace)) {
    return(NULL)
  }
  row <- workspace$channels[workspace$channels$channel == channel, , drop = FALSE]
  if (nrow(row) != 1 || (is.na(row$decades_neg) && is.na(row$decades_pos))) {
    return(NULL)
  }
  c(row$decades_neg, row$decades_pos)
}

# Consistency of the tables, for workspaces whose tables were changed by hand.
validate_workspace <- function(workspace, call = rlang::caller_env()) {
  problem <- function(msg) cli::cli_abort(paste("The data", msg), call = call)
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
