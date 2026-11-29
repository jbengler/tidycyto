# Gates in plots ---------------------------------------------------------------------
#
# plot_events() draws the gates that follow the plotted population in the
# gating tree and use the plotted channels. Outlines are drawn per sample, so
# per-sample adjustments show in their own panel. Frequency labels are
# computed when the plot is built, from a membership column per gate in the
# plot data: they always match the panels, also after split_plot() pools
# samples into groups.

# Gates to draw on a plot of `parent` (steps) with channels x and y. A gate
# qualifies if it is the next step after `parent` in some population's path; on
# the top level, gates of sets no population uses qualify too. Quadrant gates come as
# whole sets. Returns rows of workspace$gates plus `swapped` (drawn with x and y
# exchanged).
gates_for_plot <- function(workspace, parent, x, y, selection = TRUE) {
  if (isFALSE(selection) || nrow(workspace$gates) == 0) {
    # Same columns as the full result, so callers can rely on `swapped`.
    none <- workspace$gates[0, ]
    none$swapped <- logical()
    return(none)
  }
  pops <- workspace$populations
  next_gates <- character()
  for (p in unique(pops$population)) {
    s <- pops[pops$population == p, , drop = FALSE]
    s <- s[order(s$step), , drop = FALSE]
    steps <- data.frame(gate = s$gate, negate = s$negate, stringsAsFactors = FALSE)
    if (nrow(steps) > nrow(parent) && is_prefix(parent, steps)) {
      next_gates <- c(next_gates, steps$gate[nrow(parent) + 1])
    }
  }
  if (nrow(parent) == 0) {
    # Gates of sets that no population uses at all have no parent yet.
    used_sets <- workspace$gates$gate_set[workspace$gates$gate %in% pops$gate]
    next_gates <- c(next_gates, workspace$gates$gate[!workspace$gates$gate_set %in% used_sets])
  }
  g <- workspace$gates
  sets <- unique(g$gate_set[g$gate %in% next_gates])
  g <- g[g$gate_set %in% sets, , drop = FALSE]
  if (is.character(selection)) {
    g <- g[g$gate %in% selection | g$gate_set %in% g$gate_set[g$gate %in% selection], , drop = FALSE]
  }
  if (is.null(y)) {
    g <- g[g$type == "interval" & g$x == x, , drop = FALSE]
    g$swapped <- rep(FALSE, nrow(g))
    return(g)
  }
  g <- g[g$type != "interval", , drop = FALSE]
  straight <- g$x == x & g$y %in% y
  swapped <- g$x %in% y & g$y == x
  g <- g[straight | swapped, , drop = FALSE]
  g$swapped <- (g$x %in% y & g$y == x) & !(g$x == x & g$y %in% y)
  g
}

# Transform of a plot axis: explicit, or the workspace's channel setting (one per
# channel for the whole experiment), or that of a drawn gate, or estimated
# from the data. Gate outlines are drawn correctly on any of these.
pick_transform <- function(spec, info, values, workspace, drawn, axis) {
  if (!identical(spec, "auto") || is.null(workspace)) {
    return(resolve_transform(spec, info, values))
  }
  channel <- info$name
  ch <- workspace$channels[workspace$channels$channel == channel, , drop = FALSE]
  if (nrow(ch) == 1) {
    return(transform_from_row(ch, ""))
  }
  for (i in seq_len(nrow(drawn))) {
    row <- drawn[i, ]
    # The gate's own axis that lies on this plot axis.
    prefix <- if (xor(axis == "y", row$swapped)) "y_" else "x_"
    if (isTRUE(row[[substr(prefix, 1, 1)]] == channel)) {
      return(transform_from_row(row, prefix))
    }
  }
  resolve_transform("auto", info, values)
}

# Top of the y axis of histograms with interval gates: room for the bracket.
histogram_gate_top <- 125

member_column <- function(gate) paste0(".gate_", gate)

# Membership columns of the drawn gates, full length per sample, for
# collect_events(extra = ).
gate_membership <- function(data, workspace, drawn) {
  if (nrow(drawn) == 0) {
    return(NULL)
  }
  samples <- sample_names(data)
  recs <- vctrs::vec_data(data$events)
  function(i) {
    cols <- lapply(drawn$gate, function(g) gate_mask(recs[[i]], samples[i], workspace, g))
    stats::setNames(cols, member_column(drawn$gate))
  }
}

# Outlines -------------------------------------------------------------------------------

# Outline of one gate shape in plot data units: columns .gx, .gy, .group.
gate_outline <- function(row, vertices, x_limits, y_limits, id) {
  tx <- transform_from_row(row, "x_")
  ty <- if (row$type == "interval") NULL else transform_from_row(row, "y_")
  # Limits along the gate's own x and y channels.
  lx <- if (row$swapped) y_limits else x_limits
  ly <- if (row$swapped) x_limits else y_limits
  clamp <- function(v, lim) pmin(pmax(v, lim[1]), lim[2])

  out <- switch(row$type,
    polygon = densify(vertices$x, vertices$y, tx, ty, id),
    rectangle = {
      x <- clamp(vertices$x, lx)
      y <- clamp(vertices$y, ly)
      densify(x[c(1, 2, 2, 1)], y[c(1, 1, 2, 2)], tx, ty, id)
    },
    quadrant = rbind(
      data.frame(.gx = vertices$x[1], .gy = ly, .group = paste0(id, "_v")),
      data.frame(.gx = lx, .gy = vertices$y[1], .group = paste0(id, "_h"))
    ),
    interval = {
      x <- clamp(vertices$x, lx)
      # A bracket above the histogram (y in % of max; the axis then runs to
      # histogram_gate_top).
      rbind(
        data.frame(.gx = x, .gy = c(108, 108), .group = paste0(id, "_bar")),
        data.frame(.gx = x[1], .gy = c(104, 112), .group = paste0(id, "_lo")),
        data.frame(.gx = x[2], .gy = c(104, 112), .group = paste0(id, "_hi"))
      )
    }
  )
  if (row$swapped) {
    out[c(".gx", ".gy")] <- out[c(".gy", ".gx")]
  }
  out
}

# A closed polygon with points added along each edge in the gate's own display
# space, so the outline is right on any axis transform.
densify <- function(x, y, tx, ty, id, n = 32) {
  sx <- tx$transform(x)
  sy <- ty$transform(y)
  k <- length(sx)
  t <- seq(0, 1, length.out = n)[-n]
  px <- unlist(lapply(seq_len(k), function(i) sx[i] + t * (sx[i %% k + 1] - sx[i])))
  py <- unlist(lapply(seq_len(k), function(i) sy[i] + t * (sy[i %% k + 1] - sy[i])))
  px <- c(px, px[1])
  py <- c(py, py[1])
  data.frame(.gx = tx$inverse(px), .gy = ty$inverse(py), .group = id)
}

gate_outlines <- function(data, workspace, drawn, x_limits, y_limits) {
  samples <- sample_names(data)
  meta <- data[setdiff(names(data), "events")]
  adjusted <- any(workspace$vertices$gate %in% drawn$gate & workspace$vertices$sample %in% samples)
  per_sample <- if (adjusted) seq_len(nrow(data)) else NA
  parts <- list()
  for (i in per_sample) {
    for (k in seq_len(nrow(drawn))) {
      row <- drawn[k, ]
      if (row$type == "quadrant" && row$gate != row$gate_set) next
      def <- gate_definition(workspace, row$gate, if (is.na(i)) NA_character_ else samples[i])
      shape <- gate_outline(row, def$vertices, x_limits, y_limits, id = paste(row$gate, i))
      if (!is.na(i)) {
        shape <- tibble::as_tibble(c(meta[rep(i, nrow(shape)), , drop = FALSE], shape))
      }
      parts <- c(parts, list(shape))
    }
  }
  vctrs::vec_rbind(!!!parts)
}

# Labels -------------------------------------------------------------------------------

# Label position of each drawn gate in plot data units (or +-Inf for panel
# edges), from the default shape.
gate_label_positions <- function(workspace, drawn, x_tr, y_tr, x_limits, y_limits) {
  rows <- lapply(seq_len(nrow(drawn)), function(k) {
    row <- drawn[k, ]
    v <- gate_definition(workspace, row$gate, NA_character_)$vertices
    if (row$type == "quadrant") {
      sx <- if (substr(row$quadrant, 2, 2) == "+") 1 else -1
      sy <- if (substr(row$quadrant, 4, 4) == "+") 1 else -1
      if (row$swapped) {
        tmp <- sx
        sx <- sy
        sy <- tmp
      }
      return(data.frame(
        gate = row$gate, type = row$type, x = sx * Inf, y = sy * Inf,
        hjust = if (sx > 0) 1.05 else -0.05, vjust = if (sy > 0) 1.3 else -0.3
      ))
    }
    shape <- gate_outline(row, v, x_limits, y_limits, id = row$gate)
    if (row$type == "interval") {
      x <- x_tr$inverse(mean(x_tr$transform(range(shape$.gx))))
      return(data.frame(gate = row$gate, type = row$type, x = x, y = 114, hjust = 0.5, vjust = 0))
    }
    data.frame(
      gate = row$gate,
      type = row$type,
      x = x_tr$inverse(mean(x_tr$transform(shape$.gx))),
      y = y_tr$inverse(mean(y_tr$transform(shape$.gy))),
      hjust = 0.5, vjust = 0.5
    )
  })
  vctrs::vec_rbind(!!!rows)
}

# Gates are orange-red lines on a semi-transparent white halo: one colour
# can't contrast with every part of a density plot (dark violet to bright
# yellow), but the halo separates the line from dark areas and vanishes on
# light ones. The same in figures and in edit_workspace().
gate_colour <- "#D55E00"
gate_halo <- list(colour = "white", alpha = 0.7, width = 3)

gate_path_layers <- function(outlines, linewidth = 0.3) {
  path <- function(...) {
    ggplot2::geom_path(
      data = outlines,
      mapping = ggplot2::aes(x = .data$.gx, y = .data$.gy, group = .data$.group),
      inherit.aes = FALSE, lineend = "round", linejoin = "round", ...
    )
  }
  list(
    path(colour = gate_halo$colour, alpha = gate_halo$alpha, linewidth = linewidth * gate_halo$width),
    path(colour = gate_colour, linewidth = linewidth)
  )
}

add_gate_layers <- function(plot, data, workspace, drawn, x_tr, y_tr, x_limits, y_limits, labels,
                            gate_names = TRUE) {
  if (nrow(drawn) == 0) {
    return(plot)
  }
  outlines <- gate_outlines(data, workspace, drawn, x_limits, y_limits)
  plot <- plot + gate_path_layers(outlines)
  if (isFALSE(labels)) {
    return(plot)
  }
  pos <- gate_label_positions(workspace, drawn, x_tr, y_tr, x_limits, y_limits)
  for (k in seq_len(nrow(pos))) {
    plot <- plot + ggplot2::layer(
      stat = StatGateFraction, geom = "label", position = "identity",
      mapping = ggplot2::aes(member = .data[[member_column(pos$gate[k])]], weight = .data$.weight),
      inherit.aes = FALSE, show.legend = FALSE,
      params = list(
        label_x = pos$x[k], label_y = pos$y[k], hjust = pos$hjust[k], vjust = pos$vjust[k],
        name = if (isTRUE(gate_names)) pos$gate[k] else NULL,
        # Interval brackets have room for one line; elsewhere the name goes on
        # top, which is half as wide.
        sep = if (pos$type[k] == "interval") " " else "\n",
        # Size comes from the theme (`from_theme(fontsize)`), set by theme_cyto().
        colour = "black", lineheight = 0.9, na.rm = TRUE,
        # Semi-transparent white box, so labels stay readable on the density.
        fill = grDevices::adjustcolor("white", alpha.f = 0.7),
        border.colour = NA, label.r = grid::unit(0, "pt"),
        label.padding = grid::unit(1, "pt")
      )
    )
  }
  plot
}

# Percentage of the panel's events inside a gate, as a text label. With
# per-sample weights of 1 / events, this is the mean of the samples'
# percentages.
StatGateFraction <- ggplot2::ggproto("StatGateFraction", ggplot2::Stat,
  required_aes = "member",
  default_aes = ggplot2::aes(weight = 1),
  dropped_aes = "weight",
  compute_panel = function(data, scales, label_x, label_y, hjust = 0.5, vjust = 0.5, name = NULL,
                           sep = "\n") {
    w <- if (is.null(data$weight)) rep(1, nrow(data)) else data$weight
    value <- if (nrow(data) == 0 || sum(w) == 0) 0 else 100 * sum(w * data$member) / sum(w)
    label <- format_percent(value)
    if (!is.null(name)) {
      label <- paste0(name, sep, label)
    }
    to_panel <- function(v, scale) {
      if (is.null(scale) || !is.finite(v)) v else scale$get_transformation()$transform(v)
    }
    data.frame(
      x = to_panel(label_x, scales$x),
      y = to_panel(label_y, scales$y),
      label = label,
      hjust = hjust,
      vjust = vjust
    )
  }
)

format_percent <- function(value) {
  ifelse(value > 0 & value < 0.1, "<0.1", sprintf("%.1f", value))
}
