# Data as code ---------------------------------------------------------------------------
#
# The data is recorded in the script: data_code() turns data from cyto_data()
# into the code that builds it, `name <- cyto_data(input) |> ...`, which
# cyto_gadget() prints for the user to paste. The code depends on nothing but
# the samples: every estimated value (channel widths) is written out, and the
# spillover is written as the matrix it started from (the files', unless
# `spillover =` says otherwise) and the values that differ from it.
#
# Only what differs from a default is printed, so the code stays short:
#
# * channels: every row except the plain default of its type (scatter and
#   time linear up to 262144, fluorescence logicle with default parameters),
#   with no axis range; a logicle width as `w =`;
# * spillover: values that differ from the starting matrix, a removed one as
#   `value = 0`;
# * gates: their transforms only where they differ from what `add_gate()`
#   would take from the channel when the code runs; per-sample shapes as
#   `adjust_gate(sample =)` right after their gate, samples with the same
#   shape in one call;
# * populations: one `add_population()` per named population.
#
# Running the code gives the same entries up to the order of rows that carry
# no meaning (see the round-trip tests).

#' @noRd
data_code <- function(workspace, name = "workspace", source = NULL) {
  workspace <- check_workspace_arg(workspace)
  steps <- c(
    channel_steps(workspace),
    spillover_steps(workspace),
    gate_steps(workspace),
    population_steps(workspace)
  )
  steps <- c(start_call(workspace), steps)
  steps <- paste0("  ", gsub("\n", "\n  ", steps))
  steps[-length(steps)] <- paste0(steps[-length(steps)], " |>")
  lines <- c(paste0(name, " <-"), unlist(strsplit(steps, "\n", fixed = TRUE)))
  if (length(lines) == 2) {
    lines <- paste0(name, " <- ", trimws(lines[2]))
  }
  if (!is.null(source)) {
    lines <- c(paste0("# Data from cyto_gadget(", source, ")"), lines)
  }
  new_data_code(lines)
}

# The samples as cyto_data() was given them: a variable comes back as
# written; anything else as `samples`, which the user is asked to define.
input_name <- function(workspace) {
  input <- workspace$input
  if (is.symbol(input)) rlang::as_string(input) else "samples"
}

start_call <- function(workspace) {
  args <- code_symbol(input_name(workspace))
  if (!identical(workspace$start, "files")) {
    args <- c(args, paste0("spillover = ", code_string(workspace$start)))
  }
  paste0("cyto_data(", paste(args, collapse = ", "), ")")
}

new_data_code <- function(lines = character()) {
  structure(lines, class = "data_code")
}

#' @export
print.data_code <- function(x, ...) {
  if (length(x) == 0) {
    cat("No changes\n")
  } else {
    cat(x, sep = "\n")
  }
  invisible(x)
}

#' @export
format.data_code <- function(x, ...) {
  unclass(x)
}

# Channels -------------------------------------------------------------------------------

# The transform a channel gets without a row in the workspace, as
# channel_transform() adds it.
default_channel_row <- function(channel) {
  transform <- if (channel_type(channel) == "fluorescence") transform_logicle() else linear_transform()
  channel_row(channel, transform)
}

is_default_channel_row <- function(row) {
  default <- default_channel_row(row$channel)
  identical(as.list(row[names(default)]), as.list(default))
}

# Channels printed: those that differ from their default, and those a gate
# with its own transform would otherwise add with that transform.
printed_channels <- function(workspace) {
  ch <- workspace$channels
  keep <- !vapply(seq_len(nrow(ch)), function(i) is_default_channel_row(ch[i, ]), logical(1))
  for (i in which(!keep)) {
    if (any(gate_transform_differs(workspace, ch$channel[i]))) {
      keep[i] <- TRUE
    }
  }
  ch[keep, , drop = FALSE]
}

channel_steps <- function(workspace) {
  ch <- printed_channels(workspace)
  vapply(seq_len(nrow(ch)), function(i) {
    row <- ch[i, ]
    tr <- transform_from_row(row, "")
    p <- tr$params
    args <- if (p$type == "logicle" && p$t == 262144 && p$m == 4.5 && p$a == 0) {
      paste0("w = ", code_number(p$w))
    } else {
      paste0("transform = ", code_transform(tr))
    }
    if (!is.na(row$decades_neg) || !is.na(row$decades_pos)) {
      args <- c(args, paste0("decades = c(", code_number(row$decades_neg), ", ", code_number(row$decades_pos), ")"))
    }
    paste0("adjust_channel(", code_symbol(row$channel), ", ", paste(args, collapse = ", "), ")")
  }, character(1))
}

# Spillover ------------------------------------------------------------------------------

# Values that differ from the starting matrix, in the table's order; then
# values of the start that were removed, as 0.
spillover_steps <- function(workspace) {
  sp <- workspace$spillover
  start <- workspace$start_spillover
  key <- function(t) paste(t$from, t$to, sep = "\r")
  at <- match(key(sp), key(start))
  changed <- is.na(at) | sp$value != start$value[at]
  removed <- start[!key(start) %in% key(sp), , drop = FALSE]
  removed$value <- rep(0, nrow(removed))
  rows <- vctrs::vec_rbind(sp[changed, , drop = FALSE], removed)
  vapply(seq_len(nrow(rows)), function(i) {
    paste0(
      "adjust_spillover(from = ", code_string(rows$from[i]), ", to = ", code_string(rows$to[i]),
      ", value = ", code_number(rows$value[i]), ")"
    )
  }, character(1))
}

# Gates ----------------------------------------------------------------------------------

# The transform a channel has when the printed code adds gates: its row, or
# the default a missing row gets.
replay_channel_transform <- function(workspace, channel) {
  row <- workspace$channels[workspace$channels$channel == channel, , drop = FALSE]
  if (nrow(row) == 1) transform_from_row(row, "") else transform_from_row(default_channel_row(channel), "")
}

same_transform <- function(a, b) {
  identical(transform_to_row(a, ""), transform_to_row(b, ""))
}

# For each gate on `channel`: does its transform differ from the channel's?
gate_transform_differs <- function(workspace, channel) {
  g <- workspace$gates
  out <- logical()
  for (axis in c("x", "y")) {
    rows <- which(g[[axis]] %in% channel)
    for (i in rows) {
      out <- c(out, !same_transform(transform_from_row(g[i, ], paste0(axis, "_")), replay_channel_transform(workspace, channel)))
    }
  }
  out
}

gate_steps <- function(workspace) {
  g <- workspace$gates
  v <- workspace$vertices
  steps <- character()
  for (set in unique(g$gate_set)) {
    members <- g[g$gate_set == set, , drop = FALSE]
    if (members$type[1] == "quadrant") {
      members <- members[match(quadrant_positions, members$quadrant), , drop = FALSE]
    }
    first <- members[1, ]
    shape <- function(sample) {
      rows <- v[v$gate == first$gate & v$sample %in% sample, , drop = FALSE]
      rows[order(rows$vertex), c("x", "y"), drop = FALSE]
    }
    name <- if (first$type == "quadrant") code_vector(members$gate, code_string, indent = 9) else code_string(first$gate)
    steps <- c(steps, code_call("add_gate", c(name, code_gate(workspace, first, shape(NA_character_)))))

    # Per-sample shapes, samples with the same shape in one call.
    samples <- unique(stats::na.omit(v$sample[v$gate == first$gate]))
    shapes <- lapply(samples, shape)
    done <- logical(length(samples))
    for (i in seq_along(samples)) {
      if (done[i]) next
      same <- vapply(shapes, function(s) identical(unname(as.list(s)), unname(as.list(shapes[[i]]))), logical(1)) & !done
      done <- done | same
      steps <- c(steps, code_call("adjust_gate", c(
        code_string(first$gate), code_gate(workspace, first, shapes[[i]]),
        paste0("sample = ", code_vector(samples[same], code_string, indent = 23))
      )))
    }
  }
  steps
}

# The gate_*() call of a gate row with the given vertices.
code_gate <- function(workspace, row, vertices) {
  transforms <- character()
  for (axis in c("x", "y")) {
    channel <- row[[axis]]
    if (is.na(channel)) next
    tr <- transform_from_row(row, paste0(axis, "_"))
    if (!same_transform(tr, replay_channel_transform(workspace, channel))) {
      transforms <- c(transforms, paste0(axis, "_transform = ", code_transform(tr)))
    }
  }
  bound <- function(arg, value, default) {
    if (identical(value, default)) NULL else paste0(arg, " = ", code_number(value))
  }
  switch(row$type,
    polygon = {
      body <- paste0(
        "gate_polygon(", code_symbol(row$x), ", ", code_symbol(row$y), ", data.frame(\n",
        "  x = ", code_vector(vertices$x, code_number, indent = 8), ",\n",
        "  y = ", code_vector(vertices$y, code_number, indent = 8), "\n)"
      )
      paste0(body, if (length(transforms) > 0) paste0(", ", paste(transforms, collapse = ", ")), ")")
    },
    rectangle = paste0(
      "gate_rectangle(", paste(c(
        code_symbol(row$x), code_symbol(row$y),
        bound("xmin", vertices$x[1], -Inf), bound("xmax", vertices$x[2], Inf),
        bound("ymin", vertices$y[1], -Inf), bound("ymax", vertices$y[2], Inf),
        transforms
      ), collapse = ", "), ")"
    ),
    interval = paste0(
      "gate_interval(", paste(c(
        code_symbol(row$x),
        bound("min", vertices$x[1], -Inf), bound("max", vertices$x[2], Inf),
        transforms
      ), collapse = ", "), ")"
    ),
    quadrant = paste0(
      "gate_quadrant(", paste(c(
        code_symbol(row$x), code_symbol(row$y),
        paste0("center = c(", code_number(vertices$x[1]), ", ", code_number(vertices$y[1]), ")"),
        transforms
      ), collapse = ", "), ")"
    )
  )
}

# Populations ----------------------------------------------------------------------------

population_steps <- function(workspace) {
  p <- workspace$populations
  vapply(unique(p$population), function(name) {
    steps <- p[p$population == name, , drop = FALSE]
    steps <- steps[order(steps$step), , drop = FALSE]
    paste0("add_population(", code_string(name), ", ", code_string(path_label(steps$gate, steps$negate)), ")")
  }, character(1), USE.NAMES = FALSE)
}

# Formatting -----------------------------------------------------------------------------

code_string <- function(x) {
  encodeString(x, quote = "\"")
}

code_symbol <- function(x) {
  if (identical(make.names(x), x)) x else paste0("`", gsub("`", "\\\\`", x), "`")
}

# The shortest decimal that reads back as exactly `x`, else a hexadecimal
# constant.
code_number <- function(x) {
  if (is.na(x)) {
    return("NA")
  }
  if (is.infinite(x)) {
    return(if (x > 0) "Inf" else "-Inf")
  }
  scientific <- x != 0 && (abs(x) < 1e-4 || abs(x) >= 1e15)
  for (digits in 1:17) {
    txt <- if (scientific) {
      sprintf("%.*e", digits - 1, x)
    } else {
      format(x, digits = digits, scientific = FALSE, trim = TRUE)
    }
    if (identical(as.numeric(txt), x)) {
      return(txt)
    }
  }
  # R reads some 17-digit decimals one bit off; a hexadecimal constant is
  # always exact. Only full-precision values get here: values rounded where
  # they are made (clicks, widths, computed spillover) read back as decimals.
  sprintf("%a", x)
}

code_transform <- function(transform) {
  p <- transform$params
  args <- function(values, defaults) {
    keep <- !mapply(identical, values, defaults)
    paste(paste0(names(values)[keep], " = ", vapply(values[keep], code_number, character(1))), collapse = ", ")
  }
  switch(p$type,
    linear = if (p$t == 262144) "\"linear\"" else paste0("transform_linear(t = ", code_number(p$t), ")"),
    logicle = paste0("transform_logicle(", args(
      list(t = p$t, w = p$w, m = p$m, a = p$a), list(t = 262144, w = 0.5, m = 4.5, a = 0)
    ), ")"),
    arcsinh = paste0("transform_arcsinh(", args(
      list(cofactor = p$cofactor, t = p$t), list(cofactor = 150, t = 262144)
    ), ")")
  )
}

# A call with its arguments on one line if that line fits (at the step's
# indent of 2 and with " |>"), otherwise one argument per line, aligned after the opening
# parenthesis. Arguments may span lines themselves (polygons).
code_call <- function(fun, args, width = 75) {
  one_line <- paste0(fun, "(", paste(args, collapse = ", "), ")")
  if (nchar(strsplit(one_line, "\n", fixed = TRUE)[[1]][1]) <= width) {
    return(one_line)
  }
  indent <- strrep(" ", nchar(fun) + 1)
  paste0(fun, "(", paste(args, collapse = paste0(",\n", indent)), ")")
}

# `c(...)` of formatted values, a single value bare; long vectors wrap,
# continuing at `indent` spaces after the opening line.
code_vector <- function(x, format, indent = 2, width = 76) {
  items <- vapply(x, format, character(1), USE.NAMES = FALSE)
  if (length(items) == 1) {
    return(items)
  }
  lines <- character()
  current <- "c("
  for (i in seq_along(items)) {
    item <- paste0(items[i], if (i < length(items)) "," else ")")
    if (nchar(current) + nchar(item) + 1 > width - indent && current != "c(") {
      lines <- c(lines, current)
      current <- item
    } else {
      current <- if (current == "c(") paste0(current, item) else paste(current, item)
    }
  }
  lines <- c(lines, current)
  paste(lines, collapse = paste0("\n", strrep(" ", indent)))
}
