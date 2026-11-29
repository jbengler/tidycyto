#' Draw gates interactively
#'
#' Opens a Shiny gadget to draw and adjust gates on the samples. Gates are
#' drawn on a pooled view of all samples (each counting equally, see
#' [plot_cells()]) or on a single sample, and every sample is shown as a small
#' panel with its percentage, so a gate that fits the pool but not a sample is
#' easy to spot.
#'
#' * Choose the parent population and the channels, then draw: click to place
#'   the corners of a polygon, drag to draw a rectangle, click to set the
#'   centre of a quadrant gate, or, on a histogram (no y channel), drag to set
#'   an interval.
#' * **Save gate** adds the gate together with a cell type of the same name
#'   for the path to it, so it becomes part of the gating tree. Quadrant gates
#'   add four.
#' * To change a gate, select it under **Gate** and draw it again: for all
#'   samples, or under **Apply to** for one sample only (see [adjust_gate()]).
#'
#' **Done** returns the samples with the updated gating attached; **Cancel**
#' returns them unchanged. Save the gating with [write_gating()] to keep it.
#'
#' @param data A tibble of samples from [read_fcs()]. Gates are added to its
#'   attached gating (see [set_gating()]), or to a new one.
#' @param max_events Events per sample shown while drawing. Percentages in the
#'   gadget are computed on these; [get_frequencies()] always uses all events.
#' @param viewer Where to show the gadget, see [shiny::runGadget()].
#'
#' @returns `data` with the updated gating attached.
#' @examples
#' \dontrun{
#' samples <- read_fcs("fcs_files") |> draw_gates()
#' get_frequencies(samples)
#' write_gating(samples, "gating")
#' }
#' @export
draw_gates <- function(data, max_events = 20000,
                       viewer = shiny::dialogViewer("tidycyto: draw gates", width = 1300, height = 850)) {
  rlang::check_installed(c("shiny", "miniUI"), reason = "to draw gates interactively.")
  data <- check_samples(data)
  gating <- attr(data, "gating", exact = TRUE) %||% new_gating(data)
  app <- gadget_app(data, gating, max_events)
  shiny::runGadget(app$ui, app$server, viewer = viewer, stopOnCancel = FALSE)
}

# Helpers (no Shiny) ---------------------------------------------------------------------

# Parent populations to choose from: all events, and every step of every cell
# type's path. Values are path strings ("" for all events).
# `keep`: further paths to offer, such as the population shown, which can lose
# its last cell type when a gate below it is deleted. Kept only while its
# gates exist.
parent_choices <- function(gating, keep = character()) {
  pops <- gating$populations
  paths <- character()
  for (p in unique(pops$population)) {
    s <- pops[pops$population == p, , drop = FALSE]
    s <- s[order(s$step), , drop = FALSE]
    for (i in seq_len(nrow(s))) {
      paths <- c(paths, path_label(s$gate[seq_len(i)], s$negate[seq_len(i)]))
    }
  }
  for (k in setdiff(keep, c("", paths))) {
    if (all(parse_parent(k)$gate %in% gating$gates$gate)) paths <- c(paths, k)
  }
  paths <- unique(paths)
  stats::setNames(c("", paths), c("All events", paths))
}

parse_parent <- function(parent) {
  if (is.null(parent) || identical(parent, "")) {
    return(data.frame(gate = character(), negate = logical()))
  }
  parse_path(parent)
}

# A click on a transformed axis, in display units, back to data units. Clicked
# values are rounded to 4 significant digits: plenty for a gate, and short in
# the saved CSV files.
display_to_data <- function(value, transform) {
  signif(transform$inverse(value), 4)
}

# A gate from the drawing state: `points` (data units) for polygons and
# quadrants, `brush` (data units: xmin, xmax, ymin, ymax) for rectangles and
# intervals. Returns NULL while the drawing is incomplete.
draft_gate <- function(type, x, y, points = NULL, brush = NULL, x_transform = NULL, y_transform = NULL,
                       names = NULL) {
  switch(type,
    polygon = if (!is.null(points) && nrow(points) >= 3) {
      rlang::inject(gate_polygon(!!x, !!y, points, x_transform = x_transform, y_transform = y_transform))
    },
    quadrant = if (!is.null(points) && nrow(points) >= 1) {
      p <- points[nrow(points), ]
      rlang::inject(gate_quadrant(!!x, !!y, center = c(p$x, p$y), names = names,
                                  x_transform = x_transform, y_transform = y_transform))
    },
    rectangle = if (!is.null(brush)) {
      rlang::inject(gate_rectangle(!!x, !!y, xmin = brush$xmin, xmax = brush$xmax, ymin = brush$ymin,
                                   ymax = brush$ymax, x_transform = x_transform, y_transform = y_transform))
    },
    interval = if (!is.null(brush)) {
      rlang::inject(gate_interval(!!x, min = brush$xmin, max = brush$xmax, x_transform = x_transform))
    }
  )
}

# Gates that can be edited on this plot: those following `parent` on the
# channels shown, one entry per quadrant set.
editable_gates <- function(gating, parent, x, y) {
  drawn <- gates_for_plot(gating, parse_parent(parent), x, if (identical(y, "")) NULL else y)
  drawn <- drawn[!drawn$swapped, , drop = FALSE]
  unique(drawn$gate_set)
}

# Save a drawn gate into the gating. New gates also get a cell type per gate
# (named like the gate) for the path parent > gate, so they become part of the
# tree. `edit`: name of an existing gate (or quadrant set) to redraw instead.
commit_gate <- function(gating, gate, parent, name = NULL, edit = NULL, sample = NULL) {
  steps <- parse_parent(parent)
  if (!is.null(edit)) {
    return(adjust_gate(gating, edit, gate, sample = sample))
  }
  if (gate$type == "quadrant") {
    names <- gate$names
    gating <- add_gate(gating, gate = gate)
  } else {
    names <- name
    gating <- add_gate(gating, name, gate)
  }
  for (n in names) {
    if (!n %in% gating$populations$population) {
      gating <- add_population(gating, n, c(path_steps(steps), n))
    }
  }
  gating
}

# Path steps as strings with "!" for NOT, for add_population().
path_steps <- function(steps) {
  paste0(ifelse(steps$negate, "!", ""), steps$gate)
}

# Remove a gate (or quadrant set) and every cell type that uses it.
delete_gate <- function(gating, gate) {
  members <- gating$gates$gate[gating$gates$gate_set == gating$gates$gate_set[gating$gates$gate == gate]]
  pops <- unique(gating$populations$population[gating$populations$gate %in% members])
  if (length(pops) > 0) {
    gating <- remove_population(gating, pops)
  }
  remove_gate(gating, members)
}

# Save and delete dialogs -----------------------------------------------------------

# Gates on this plot that a drawn gate of `type` can replace: same type and
# channels, following the parent. Quadrant sets are named by their first gate.
replaceable_gates <- function(gating, parent, x, y, type) {
  gates <- editable_gates(gating, parent, x, y)
  types <- gating$gates$type[match(gates, gating$gates$gate)]
  gates[types == type]
}

# What the save dialog preselects. Drawing on a single sample with exactly one
# gate to replace is almost always a per-sample correction; otherwise a new
# gate.
save_defaults <- function(matching, view_sample) {
  if (!is.null(view_sample) && length(matching) == 1) {
    return(list(mode = "replace", replace = matching, scope = "sample"))
  }
  list(mode = "new", replace = if (length(matching) > 0) matching[1] else NULL, scope = "all")
}

# The population one step below `parent` through `gate`, and one step above.
child_population <- function(parent, gate) {
  steps <- parse_parent(parent)
  path_label(c(steps$gate, gate), c(steps$negate, FALSE))
}

parent_population <- function(parent) {
  steps <- parse_parent(parent)
  if (nrow(steps) <= 1) {
    return("")
  }
  steps <- steps[-nrow(steps), , drop = FALSE]
  path_label(steps$gate, steps$negate)
}

# Labels of the gates drawn on a plot, for the HTML layer: the gate, its
# name and percentage, its position in display units (or a panel edge), and
# how the label is anchored there.
gate_label_info <- function(gating, drawn, plot, transforms, histogram) {
  if (nrow(drawn) == 0) {
    return(list())
  }
  d <- plot$data
  x_limits <- plot$tidyplot$limits_x
  y_limits <- if (histogram) c(0, histogram_gate_top) else plot$tidyplot$limits_y
  y_tr <- if (histogram) linear_transform() else transforms$y
  pos <- gate_label_positions(gating, drawn, transforms$x, y_tr, x_limits, y_limits)
  lapply(seq_len(nrow(pos)), function(k) {
    gate <- pos$gate[k]
    m <- d[[member_column(gate)]]
    pct <- if (is.null(m) || sum(d$.weight) == 0) 0 else 100 * sum(d$.weight[m]) / sum(d$.weight)
    x_edge <- if (is.infinite(pos$x[k])) (if (pos$x[k] > 0) "right" else "left") else NULL
    y_edge <- if (is.infinite(pos$y[k])) (if (pos$y[k] > 0) "top" else "bottom") else NULL
    list(
      gate = gate,
      name = gate,
      pct = format_percent(pct),
      x = if (is.null(x_edge)) transforms$x$transform(pos$x[k]) else 0,
      y = if (is.null(y_edge)) y_tr$transform(pos$y[k]) else 0,
      xedge = x_edge,
      yedge = y_edge,
      # Anchor: centred on the gate, or inside the panel corner for quadrants.
      tx = if (identical(x_edge, "right")) "calc(-100% - 4px)" else if (identical(x_edge, "left")) "4px" else "-50%",
      ty = if (identical(y_edge, "top")) "4px" else if (identical(y_edge, "bottom")) "calc(-100% - 4px)" else if (histogram) "-100%" else "-50%",
      align = if (identical(x_edge, "right")) "right" else if (identical(x_edge, "left")) "left" else "center"
    )
  })
}

# Cell types that use a gate (or any gate of its quadrant set).
populations_using <- function(gating, gate) {
  members <- gating$gates$gate[gating$gates$gate_set == gating$gates$gate_set[gating$gates$gate == gate]]
  unique(gating$populations$population[gating$populations$gate %in% members])
}

# Saved gates in the gadget's large plot: thicker outlines than in figures,
# where 0.3 mm suits a 40 mm panel but disappears on a screen-filling one, and
# in the colour of the drawing overlay.
gate_colour <- "#D55E00"
emphasize_gates <- function(plot, linewidth = 0.9, colour = gate_colour) {
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    if (inherits(layer$geom, "GeomPath") && is.data.frame(layer$data) && ".gx" %in% names(layer$data)) {
      # Layers are environments: change a copy, not the plot passed in.
      layer <- structure(rlang::env_clone(layer), class = class(layer))
      layer$aes_params$linewidth <- linewidth
      layer$aes_params$colour <- colour
      plot$layers[[i]] <- layer
    }
  }
  plot
}

# Gadget ----------------------------------------------------------------------------------

# The drawing overlay. Corner points are drawn in the browser the moment you
# click, before R answers; R then sends the confirmed points.
overlay_js <- "
(function() {
  var ns = 'http://www.w3.org/2000/svg';
  var colour = '#D55E00';
  var tc = { pts: [] };

  function svgLayer() {
    var host = document.getElementById('main');
    if (!host) return null;
    var svg = host.querySelector('svg.tc-overlay');
    if (!svg) {
      svg = document.createElementNS(ns, 'svg');
      svg.setAttribute('class', 'tc-overlay');
      svg.style.cssText = 'position:absolute;left:0;top:0;width:100%;height:100%;pointer-events:none;z-index:10;';
      host.style.position = 'relative';
      host.appendChild(svg);
    }
    return svg;
  }
  function el(name, attrs) {
    var e = document.createElementNS(ns, name);
    for (var k in attrs) e.setAttribute(k, attrs[k]);
    return e;
  }
  function mode() { return $('input[name=type]:checked').val(); }

  function draw() {
    var svg = svgLayer();
    if (!svg) return;
    while (svg.firstChild) svg.removeChild(svg.firstChild);
    var pts = tc.pts, m = mode();
    if (m === 'quadrant' && pts.length > 0) {
      var p = pts[pts.length - 1];
      svg.appendChild(el('line', { x1: p.x, y1: 0, x2: p.x, y2: '100%', stroke: colour, 'stroke-width': 1.5 }));
      svg.appendChild(el('line', { x1: 0, y1: p.y, x2: '100%', y2: p.y, stroke: colour, 'stroke-width': 1.5 }));
      return;
    }
    if (m === 'polygon') {
      if (pts.length > 1) {
        var closed = pts.length >= 3;
        svg.appendChild(el(closed ? 'polygon' : 'polyline', {
          points: pts.map(function(p) { return p.x + ',' + p.y; }).join(' '),
          fill: closed ? 'rgba(213, 94, 0, 0.08)' : 'none', stroke: colour, 'stroke-width': 1.5 }));
      }
      pts.forEach(function(p) { svg.appendChild(el('circle', { cx: p.x, cy: p.y, r: 3.5, fill: colour })); });
    }
  }

  // Draw a corner immediately; R confirms it (or drops clicks outside the panel).
  $(document).on('click', '#main img', function(e) {
    var m = mode();
    if (m !== 'polygon' && m !== 'quadrant') return;
    var r = e.target.getBoundingClientRect();
    var p = { x: e.clientX - r.left, y: e.clientY - r.top };
    if (m === 'quadrant') tc.pts = [p]; else tc.pts.push(p);
    draw();
  });

  Shiny.addCustomMessageHandler('tc_overlay', function(msg) {
    var pts = msg.points || [];
    // Answers to clicks confirm points; corners clicked since then, which R
    // hasn't seen yet, are kept. Undo, Clear and Save replace the points.
    if (msg.confirm && tc.pts.length > pts.length) pts = pts.concat(tc.pts.slice(pts.length));
    tc.pts = pts;
    draw();
  });
  $(document).on('change', 'input[name=type]', draw);
})();
"

# Gate labels as HTML links over the plot: hover shows a hand, a click opens a
# small menu. Positions come in display units; Shiny's description of the
# plot (sent with every plot, in the 'shiny:value' event) maps them to pixels.
labels_js <- "
(function() {
  var cm = null, labels = [];

  function toCss(img, xd, yd, xedge, yedge) {
    var p = cm.panels[0], d = p.domain, r = p.range;
    var sx = img.getBoundingClientRect().width / cm.dims.width;
    var sy = img.getBoundingClientRect().height / cm.dims.height;
    var px = xedge === 'right' ? r.right : xedge === 'left' ? r.left :
      r.left + (xd - d.left) / (d.right - d.left) * (r.right - r.left);
    var py = yedge === 'top' ? r.top : yedge === 'bottom' ? r.bottom :
      r.bottom + (yd - d.bottom) / (d.top - d.bottom) * (r.top - r.bottom);
    return { x: px * sx, y: py * sy };
  }

  function closeMenu() { $('.tc-menu').remove(); }

  function draw() {
    var host = document.getElementById('main');
    if (!host) return;
    $(host).find('.tc-label').remove();
    closeMenu();
    var img = host.querySelector('img');
    if (!cm || !img || !cm.panels || cm.panels.length !== 1) return;
    host.style.position = 'relative';
    labels.forEach(function(l) {
      var pos = toCss(img, l.x, l.y, l.xedge, l.yedge);
      var el = $('<div class=\"tc-label\" title=\"Click for options\"></div>');
      el.append($('<span class=\"tc-name\"></span>').text(l.name));
      el.append($('<br>'));
      el.append($('<span></span>').text(l.pct));
      el.css({ left: pos.x + 'px', top: pos.y + 'px', transform: 'translate(' + l.tx + ', ' + l.ty + ')',
               'text-align': l.align });
      el.data('gate', l.gate).data('name', l.name);
      // Handled on the label itself: Shiny listens on the plot's container,
      // so stopping the event later, at the document, would be too late.
      el.on('mousedown mouseup dblclick', function(e) { e.stopPropagation(); });
      el.on('click', function(e) { e.stopPropagation(); openMenu(el, e); });
      $(host).append(el);
    });
  }

  function openMenu(label, e) {
    closeMenu();
    var host = $('#main');
    var gate = label.data('gate');
    var menu = $('<div class=\"tc-menu\"></div>');
    menu.append($('<div class=\"tc-menu-title\"></div>').text(label.data('name')));
    [['show', 'Show this population'], ['delete', 'Delete\\u2026']].forEach(function(a) {
      $('<div class=\"tc-menu-item\"></div>').text(a[1]).on('click', function(ev) {
        ev.stopPropagation();
        Shiny.setInputValue('label_action', { gate: gate, action: a[0] }, { priority: 'event' });
        closeMenu();
      }).appendTo(menu);
    });
    var hostBox = host[0].getBoundingClientRect();
    menu.css({ left: (e.clientX - hostBox.left + 6) + 'px', top: (e.clientY - hostBox.top + 6) + 'px' });
    // Clicks in the menu must not reach the plot either.
    menu.on('mousedown mouseup click dblclick', function(ev) { ev.stopPropagation(); });
    host.append(menu);
  }
  $(document).on('click', function(e) {
    if (!$(e.target).closest('.tc-menu, .tc-label').length) closeMenu();
  });

  $(document).on('shiny:value', function(e) {
    if (e.name === 'main') { cm = e.value.coordmap; setTimeout(draw, 0); }
  });
  $(window).on('resize', function() { setTimeout(draw, 50); });
  Shiny.addCustomMessageHandler('tc_labels', function(msg) { labels = msg.labels || []; draw(); });
})();
"

# Styles of the HTML gate labels and their menu.
labels_css <- "
  .tc-label { position: absolute; z-index: 20; cursor: pointer; white-space: nowrap;
    font-size: 12px; line-height: 1.15; padding: 1px 4px; border-radius: 3px;
    color: #1a5fb4; background: rgba(255, 255, 255, 0.75); }
  .tc-label:hover { background: #ffffff; box-shadow: 0 0 0 1.5px #1a5fb4; }
  .tc-label .tc-name { text-decoration: underline; text-decoration-color: rgba(26, 95, 180, 0.5); }
  .tc-menu { position: absolute; z-index: 30; background: white; border: 1px solid #ccc;
    border-radius: 4px; box-shadow: 0 2px 8px rgba(0, 0, 0, 0.2); font-size: 13px; min-width: 170px; }
  .tc-menu-title { padding: 5px 10px; font-weight: bold; border-bottom: 1px solid #eee; }
  .tc-menu-item { padding: 5px 10px; cursor: pointer; }
  .tc-menu-item:hover { background: #e8f0fb; }
"

# A section that is collapsed until its summary line is clicked.
collapsible <- function(title, ...) {
  shiny::tags$details(
    style = "margin-top: 10px;",
    shiny::tags$summary(title, style = "cursor: pointer; font-weight: bold;"),
    shiny::div(style = "padding-top: 6px;", ...)
  )
}

# A select input whose empty-value choices ("All samples", "All events",
# "(histogram)") stay selectable: selectize hides them by default.
select_with_empty <- function(id, label, choices, selected = NULL) {
  # An empty value shows the placeholder, so it carries the choice's label.
  empty_label <- names(choices)[match("", choices)]
  shiny::selectizeInput(id, label, choices = choices, selected = selected,
                        options = list(allowEmptyOption = TRUE, placeholder = empty_label))
}

gadget_app <- function(data, gating, max_events) {
  gating <- upgrade_gating(gating)
  channels <- vctrs::vec_data(data$events)[[1]]$channels$name
  samples <- sample_names(data)
  meta_columns <- setdiff(names(data), c("events", "filepath"))
  split_choices <- meta_columns[vapply(meta_columns, function(col) {
    v <- data[[col]]
    (is.character(v) || is.factor(v)) && length(unique(v)) <= 48
  }, logical(1))]
  default_x <- if ("FSC_A" %in% channels) "FSC_A" else channels[1]
  default_y <- if ("SSC_A" %in% channels) "SSC_A" else channels[2]
  heading <- function(text) shiny::h5(text, style = "margin-top: 0; font-weight: bold;")
  small_button <- function(id, label) {
    shiny::actionButton(id, label, width = "100%", class = "btn-sm", style = "padding: 4px 2px;")
  }

  ui <- miniUI::miniPage(
    shiny::tags$head(
      shiny::tags$script(shiny::HTML(overlay_js)),
      shiny::tags$script(shiny::HTML(labels_js)),
      shiny::tags$style(shiny::HTML(labels_css)),
      # Enter confirms the open dialog; with no dialog open, Enter opens Save
      # gate, Backspace undoes the last point and Escape clears the drawing.
      # The dialog's first text field takes the focus, ready for a name.
      shiny::tags$script(shiny::HTML(
        "$(document).on('keydown', '.modal', function(e) {
           if (e.key === 'Enter' && e.target.tagName !== 'TEXTAREA') {
             e.preventDefault();
             // Text fields reach R only after a pause in typing; send them now,
             // so a name typed just before Enter is not lost.
             $('.modal input[type=text]').each(function() {
               if (this.id) Shiny.setInputValue(this.id, this.value);
             });
             $('.modal .tc-confirm:visible').click();
           }
         });
         $(document).on('keydown', function(e) {
           var buttons = { Enter: '#save', Backspace: '#undo', Escape: '#clear' };
           if (!buttons[e.key] || $('.modal:visible').length) return;
           // Not while typing or choosing in a field.
           var t = $(e.target);
           if (t.is('textarea, select, button, [contenteditable], input:not([type=radio]):not([type=checkbox])') ||
               t.closest('.selectize-control').length) return;
           e.preventDefault();
           $(buttons[e.key]).click();
         });
         $(document).on('shown.bs.modal', '.modal', function() {
           $(this).find('input[type=text]:visible').first().focus().select();
         });"
      )),
      # Compact controls, so the columns fit without scrolling.
      shiny::tags$style(shiny::HTML(
        ".form-group { margin-bottom: 8px; } .control-label { margin-bottom: 2px; }
         hr { margin: 8px 0; } .help-block { margin: 0 0 4px 0; }
         .checkbox { margin-top: 0; } .shiny-input-container { margin-bottom: 6px; }
         details > summary { list-style: none; }
         details > summary::-webkit-details-marker { display: none; }
         details > summary::before { content: '\\25B8\\00a0'; }
         details[open] > summary::before { content: '\\25BE\\00a0'; }"
      ))
    ),
    miniUI::gadgetTitleBar("Draw gates"),
    miniUI::miniContentPanel(
      shiny::fillRow(
        flex = c(1, 3, 1),
        # Left: what to look at (population and channels)
        shiny::div(
          style = "padding-right: 14px; overflow-y: auto; height: 100%; font-size: 90%;",
          heading("Show"),
          shiny::div(
            style = "display: flex; align-items: flex-end; gap: 4px;",
            shiny::div(style = "flex: 1; min-width: 0;",
                       select_with_empty("parent", "Population", choices = parent_choices(gating))),
            shiny::actionButton("parent_up", "\u2191", class = "btn-sm",
                                style = "margin-bottom: 8px; flex: none;", title = "Go up one level")
          ),
          shiny::selectInput("x", "x", choices = channels, selected = default_x),
          select_with_empty("y", "y", choices = c("(histogram)" = "", channels), selected = default_y),
          # Adjustments, needed less often: collapsed until opened.
          collapsible(
            "Adjust axes",
            shiny::uiOutput("x_axis"),
            shiny::conditionalPanel("input.y != ''", shiny::hr(), shiny::uiOutput("y_axis"))
          ),
          collapsible("Compensation", shiny::helpText("Coming later."))
        ),
        # Middle: plot or sample grid
        shiny::div(
          style = "padding: 0 8px; overflow-y: auto; height: 100%;",
          shiny::fluidRow(
            shiny::column(4, select_with_empty("view", "Draw on", choices = c("All samples, pooled" = "", samples))),
            shiny::column(3, shiny::selectInput("style", "Display", choices = cell_styles)),
            shiny::column(2, shiny::checkboxInput("show_panels", "Every sample", value = FALSE),
                          style = "margin-top: 25px;"),
            shiny::column(3, shiny::conditionalPanel(
              "input.show_panels",
              shiny::selectInput("split", "Panels by", choices = c("sample", setdiff(split_choices, "sample")))
            ))
          ),
          shiny::conditionalPanel(
            "!input.show_panels",
            shiny::plotOutput(
              # Fill the window below the top bar; the panel itself is square.
              "main", height = "calc(100vh - 150px)", click = "click",
              brush = shiny::brushOpts("brush", resetOnNew = TRUE, delay = 300, delayType = "debounce")
            )
          ),
          shiny::conditionalPanel(
            "input.show_panels",
            shiny::helpText("Click a sample to draw on it."),
            shiny::plotOutput("panels", height = "calc(100vh - 170px)", click = "panels_click")
          )
        ),
        # Right: what to do with it (gating)
        shiny::div(
          style = "padding-left: 14px; overflow-y: auto; height: 100%; font-size: 90%;",
          heading("Gating"),
          shiny::radioButtons("type", "Type", choices = c("polygon", "rectangle", "quadrant"), inline = TRUE),
          shiny::fluidRow(
            shiny::column(6, small_button("undo", "Undo")),
            shiny::column(6, small_button("clear", "Clear"))
          ),
          shiny::br(),
          shiny::actionButton("save", "Save gate\u2026", class = "btn-primary", width = "100%"),
          shiny::br(), shiny::br(),
          shiny::actionButton("delete", "Delete gate\u2026", width = "100%"),
          shiny::hr(),
          shiny::verbatimTextOutput("status")
        )
      )
    )
  )

  server <- function(input, output, session) {
    state <- shiny::reactiveValues(
      gating = gating,
      points = data.frame(x = numeric(), y = numeric()),
      css = list(),
      brush = NULL,
      keep = character(),
      message = "Choose a parent population and channels, then draw."
    )
    histogram <- shiny::reactive(identical(input$y, ""))

    # The sample shown, or NULL when all samples are pooled.
    view_sample <- shiny::reactive(if (identical(input$view, "")) NULL else input$view)

    view_data <- shiny::reactive({
      if (identical(input$view, "")) data else data[samples == input$view, ]
    })

    cells_plot <- function(d, ...) {
      shiny::req(input$x)
      y <- if (histogram()) NULL else rlang::sym(input$y)
      rlang::inject(plot_cells(
        d, !!rlang::sym(input$x), !!y,
        population = if (identical(input$parent, "")) NULL else input$parent,
        gating = state$gating, max_events = max_events,
        style = input$style %||% cell_styles[1], ...
      ))
    }

    # Plots depend on the gating, view and channels, not on drawing: clicks
    # never redraw them.
    # In the large plot, labels are HTML links (see labels_js), not drawn.
    main_plot <- shiny::reactive(cells_plot(view_data(), labels = FALSE))

    # Gate labels for the HTML layer: positions in display units, names and
    # percentages of the plotted events (each sample counting equally).
    label_info <- shiny::reactive({
      p <- main_plot()
      steps <- parse_parent(input$parent)
      drawn <- gates_for_plot(state$gating, steps, input$x, if (histogram()) NULL else input$y)
      gate_label_info(state$gating, drawn, p, transforms(), histogram())
    })
    shiny::observe({
      session$sendCustomMessage("tc_labels", list(labels = label_info()))
    })

    # Axis transforms of the shown plot, to turn clicks into data units.
    transforms <- shiny::reactive({
      p <- main_plot()
      list(x = p$tidyplot$transform_x, y = p$tidyplot$transform_y %||% linear_transform())
    })

    draft <- shiny::reactive({
      tr <- transforms()
      type <- input$type
      if (is.null(type) || (histogram() && type != "interval")) {
        return(NULL)
      }
      # A drawn gate keeps the transforms of the axes it was drawn on.
      draft_gate(
        type, input$x, if (histogram()) NULL else input$y,
        points = state$points, brush = state$brush,
        x_transform = tr$x, y_transform = if (histogram()) NULL else tr$y
      )
    })

    send_overlay <- function(confirm = FALSE) {
      session$sendCustomMessage("tc_overlay", list(confirm = confirm, points = state$css))
    }

    reset_drawing <- function() {
      state$points <- data.frame(x = numeric(), y = numeric())
      state$css <- list()
      state$brush <- NULL
      send_overlay()
    }

    # Gate types depend on the plot.
    shiny::observeEvent(histogram(), {
      choices <- if (histogram()) "interval" else c("polygon", "rectangle", "quadrant")
      shiny::updateRadioButtons(session, "type", choices = choices, selected = choices[1], inline = TRUE)
      reset_drawing()
    })

    # Gates on this plot: those that can be replaced or deleted.
    on_plot <- shiny::reactive(editable_gates(state$gating, input$parent, input$x, input$y))
    shiny::observeEvent(list(input$parent, input$x, input$y, input$type, input$view), reset_drawing())
    shiny::observeEvent(input$clear, reset_drawing())
    shiny::observeEvent(input$undo, {
      if (nrow(state$points) > 0) {
        state$points <- state$points[-nrow(state$points), , drop = FALSE]
        state$css <- state$css[-length(state$css)]
        send_overlay()
      }
    })

    output$main <- shiny::renderPlot({
      p <- theme_cyto(main_plot(), fontsize = 11) |> tidyplots::adjust_size(NA, NA)
      emphasize_gates(p) + ggplot2::theme(aspect.ratio = 1)
    })

    output$panels <- shiny::renderPlot({
      shiny::req(isTRUE(input$show_panels))
      p <- cells_plot(data, gate_names = FALSE)
      # A roughly square grid makes the panels as large as possible.
      n_panels <- length(unique(data[[input$split]]))
      p <- rlang::inject(tidyplots::split_plot(p, by = !!rlang::sym(input$split), ncol = ceiling(sqrt(n_panels))))
      tidyplots::adjust_size(p, NA, NA) + ggplot2::theme(aspect.ratio = 1)
    })

    # A click on a sample's panel switches to drawing on that sample.
    shiny::observeEvent(input$panels_click, {
      value <- input$panels_click$panelvar1
      if (identical(input$split, "sample") && !is.null(value) && value %in% samples) {
        shiny::updateSelectInput(session, "view", selected = value)
        shiny::updateCheckboxInput(session, "show_panels", value = FALSE)
      }
    })

    shiny::observeEvent(input$click, {
      if (!input$type %in% c("polygon", "quadrant")) {
        return()
      }
      tr <- transforms()
      point <- data.frame(
        x = display_to_data(input$click$x, tr$x),
        y = display_to_data(input$click$y, tr$y)
      )
      css <- input$click$coords_css
      if (input$type == "quadrant") {
        state$points <- point
        state$css <- if (is.null(css)) list() else list(css)
      } else {
        state$points <- rbind(state$points, point)
        if (!is.null(css)) state$css <- c(state$css, list(css))
      }
      send_overlay(confirm = TRUE)
    })

    # Click and brush are both active; brushes only count for rectangles and
    # intervals.
    shiny::observeEvent(input$brush, {
      b <- input$brush
      if (is.null(b) || !input$type %in% c("rectangle", "interval")) {
        return()
      }
      tr <- transforms()
      state$brush <- list(
        xmin = display_to_data(b$xmin, tr$x), xmax = display_to_data(b$xmax, tr$x),
        ymin = if (histogram()) -Inf else display_to_data(b$ymin, tr$y),
        ymax = if (histogram()) Inf else display_to_data(b$ymax, tr$y)
      )
      send_overlay()
    })

    # Save: a dialog decides between a new gate and replacing one, with the
    # likely choice preselected (see save_defaults()).
    shiny::observeEvent(input$save, {
      gate <- draft()
      if (is.null(gate)) {
        state$message <- "Draw the gate first."
        return()
      }
      matching <- replaceable_gates(state$gating, input$parent, input$x, input$y, gate$type)
      defaults <- save_defaults(matching, view_sample())
      names_ui <- if (gate$type == "quadrant") {
        default_names <- gate$names
        shiny::tagList(lapply(seq_along(quadrant_positions), function(i) {
          shiny::textInput(paste0("save_q", i), c("Upper right", "Upper left", "Lower left", "Lower right")[i],
                           value = default_names[i])
        }))
      } else {
        shiny::textInput("save_name", "Name", placeholder = "e.g. Live")
      }
      scope_choices <- c("All samples" = "all")
      if (!is.null(view_sample())) {
        scope_choices <- c(scope_choices, stats::setNames("sample", paste("Only", view_sample())))
      }
      shiny::showModal(shiny::modalDialog(
        title = "Save gate",
        shiny::radioButtons(
          "save_mode", NULL,
          choices = c("New gate" = "new", "Replace a gate" = "replace")[c(TRUE, length(matching) > 0)],
          selected = defaults$mode, inline = TRUE
        ),
        shiny::conditionalPanel("input.save_mode == 'new'", names_ui),
        if (length(matching) > 0) {
          shiny::conditionalPanel(
            "input.save_mode == 'replace'",
            shiny::selectInput("save_replace", "Gate", choices = matching, selected = defaults$replace),
            shiny::radioButtons("save_scope", "For", choices = scope_choices, selected = defaults$scope)
          )
        },
        footer = shiny::tagList(
          shiny::modalButton("Cancel"),
          shiny::actionButton("save_confirm", "Save", class = "btn-primary tc-confirm")
        ),
        easyClose = TRUE,
        size = "s"
      ))
    })

    shiny::observeEvent(input$save_confirm, {
      gate <- draft()
      if (is.null(gate)) {
        shiny::removeModal()
        return()
      }
      replace <- identical(input$save_mode, "replace")
      if (!replace) {
        if (gate$type == "quadrant") {
          gate$names <- vapply(1:4, function(i) trimws(input[[paste0("save_q", i)]] %||% ""), character(1))
        } else if (trimws(input$save_name %||% "") == "") {
          shiny::showNotification("Give the new gate a name.", type = "warning")
          return()
        }
      }
      sample <- if (replace && identical(input$save_scope, "sample")) view_sample() else NULL
      result <- rlang::try_fetch(
        commit_gate(
          state$gating, gate, input$parent,
          name = if (replace) NULL else trimws(input$save_name %||% ""),
          edit = if (replace) input$save_replace else NULL,
          sample = sample
        ),
        error = function(e) e
      )
      if (inherits(result, "error")) {
        shiny::showNotification(cli::ansi_strip(conditionMessage(result)), type = "error")
        return()
      }
      shiny::removeModal()
      state$gating <- result
      shiny::updateSelectInput(session, "parent", choices = parent_choices(result, state$keep), selected = input$parent)
      state$message <- if (replace) {
        paste0("Replaced ", input$save_replace, if (is.null(sample)) "." else paste0(" for ", sample, "."))
      } else {
        paste0("Saved gate ", if (gate$type == "quadrant") paste(gate$names, collapse = ", ") else trimws(input$save_name), ".")
      }
      reset_drawing()
    })

    # Delete: a dialog to pick a gate on this plot, listing the cell types
    # that go with it.
    show_delete_dialog <- function(selected = NULL) {
      gates <- on_plot()
      if (length(gates) == 0) {
        state$message <- "There is no gate on this plot to delete."
        return()
      }
      shiny::showModal(shiny::modalDialog(
        title = "Delete gate",
        shiny::selectInput("delete_gate", "Gate", choices = gates, selected = selected),
        shiny::uiOutput("delete_info"),
        footer = shiny::tagList(
          shiny::modalButton("Cancel"),
          shiny::actionButton("delete_confirm", "Delete", class = "btn-danger tc-confirm")
        ),
        easyClose = TRUE,
        size = "s"
      ))
    }
    shiny::observeEvent(input$delete, show_delete_dialog())

    # Actions from a gate label's menu.
    shiny::observeEvent(input$label_action, {
      act <- input$label_action
      gate <- act$gate
      if (identical(act$action, "delete")) {
        set <- state$gating$gates$gate_set[state$gating$gates$gate == gate]
        show_delete_dialog(selected = if (length(set) == 1 && set %in% on_plot()) set else gate)
        return()
      }
      target <- child_population(input$parent, gate)
      if (!target %in% parent_choices(state$gating, state$keep)) {
        state$message <- paste0(gate, " is not part of a cell type yet, so it can't be shown as a population.")
        return()
      }
      shiny::updateSelectInput(session, "parent", selected = target)
    })

    shiny::observeEvent(input$parent_up, {
      shiny::updateSelectInput(session, "parent", selected = parent_population(input$parent))
    })

    output$delete_info <- shiny::renderUI({
      shiny::req(input$delete_gate)
      pops <- populations_using(state$gating, input$delete_gate)
      shiny::helpText(if (length(pops) == 0) {
        "No cell type uses it."
      } else {
        paste("Also removes the cell type", if (length(pops) > 1) "s" else "", ": ", paste(pops, collapse = ", "), ".", sep = "")
      })
    })

    shiny::observeEvent(input$delete_confirm, {
      deleted <- input$delete_gate
      shiny::removeModal()
      state$gating <- delete_gate(state$gating, deleted)
      # The population shown stays, even if no cell type passes through it now.
      state$keep <- union(state$keep, input$parent)
      shiny::updateSelectInput(session, "parent", choices = parent_choices(state$gating, state$keep),
                               selected = input$parent)
      state$message <- paste0("Deleted ", deleted, " and the cell types using it.")
    })

    # Axes: the channel settings of the gating, shared with plot_cells(). The
    # scale follows the channel type (linear for scatter and time,
    # biexponential otherwise). Biexponential axes have a slider for w; the
    # axis range (decades) is set in R, see adjust_channel().
    for (axis in c("x", "y")) local({
      axis <- axis
      ctrl <- function(name) paste0(axis, "_", name)
      channel <- shiny::reactive(input[[axis]])
      settings <- shiny::reactive({
        ch <- channel()
        shiny::req(ch, ch != "")
        channel_settings(state$gating, ch)
      })

      # Rendered even while "Adjust axes" is collapsed, so it opens ready.
      shiny::observe(shiny::outputOptions(output, paste0(axis, "_axis"), suspendWhenHidden = FALSE))
      output[[paste0(axis, "_axis")]] <- shiny::renderUI({
        s <- settings()
        title <- shiny::tags$b(paste0(axis, " axis: ", channel()))
        switch(s$type,
          linear = shiny::tagList(title, shiny::helpText("Linear (scatter and time channels).")),
          arcsinh = shiny::tagList(title, shiny::helpText(sprintf("arcsinh, cofactor %s (set with adjust_channel()).", s$par))),
          shiny::tagList(
            title, shiny::helpText("Biexponential."),
            shiny::div(
              style = "display: flex; align-items: flex-end; gap: 6px;",
              # min-width: 0 lets the slider shrink, so the button keeps its place.
              shiny::div(
                style = "flex: 1; min-width: 0;",
                shiny::sliderInput(ctrl("w"), "w (width of the linear region)", min = 0, max = 2.2,
                                   value = round(s$par, 2), step = 0.05, ticks = FALSE)
              ),
              shiny::actionButton(ctrl("reset"), "\u21BA", class = "btn-sm",
                                  style = "padding: 2px 8px; margin-bottom: 18px; flex: none;",
                                  title = "Reset w to the estimate from the data")
            )
          )
        )
      })

      # `transform` is a function building the transform, so invalid values
      # give a message instead of an error that would end the session.
      apply_settings <- function(transform = NULL, decades = NULL) {
        ch <- channel()
        result <- rlang::try_fetch(
          adjust_channel(
            state$gating, !!ch,
            transform = if (is.null(transform)) NULL else transform(),
            decades = decades
          ),
          error = function(e) e
        )
        if (inherits(result, "error")) {
          state$message <- paste("Axis not changed:", cli::ansi_strip(conditionMessage(result)))
          return()
        }
        if (!identical(result$channels, state$gating$channels)) {
          state$gating <- result
          reset_drawing()
        }
      }

      # The plot redraws once the slider is let go, not while dragging.
      w_value <- shiny::debounce(shiny::reactive(input[[ctrl("w")]]), 500)
      shiny::observeEvent(w_value(), ignoreInit = TRUE, {
        s <- settings()
        w <- w_value()
        if (s$type != "logicle" || is.null(w) || isTRUE(all.equal(w, round(s$par, 2)))) {
          return()
        }
        apply_settings(transform = function() transform_logicle(t = s$t, w = w))
      })

      shiny::observeEvent(input[[ctrl("reset")]], ignoreInit = TRUE, {
        s <- settings()
        apply_settings(transform = function() default_channel_transform("logicle", s$t, data, channel(), max_events))
      })
    })

    output$status <- shiny::renderText({
      hint <- switch(input$type %||% "",
        polygon = sprintf(
          "Polygon: %d point%s. Click to add corners, then Save.",
          nrow(state$points), if (nrow(state$points) == 1) "" else "s"
        ),
        rectangle = "Rectangle: drag on the plot, then Save.",
        quadrant = "Quadrant: click to set the centre, then Save.",
        interval = "Interval: drag along the x axis, then Save.",
        ""
      )
      paste(c(state$message, hint, "", gating_summary(state$gating)), collapse = "\n")
    })

    shiny::observeEvent(input$done, shiny::stopApp(set_gating(data, state$gating)))
    shiny::observeEvent(input$cancel, {
      cli::cli_inform(c("i" = "Cancelled: the gating is unchanged."))
      shiny::stopApp(data)
    })
  }

  list(ui = ui, server = server)
}

# Settings of a channel for the axis controls: transform type, its parameter
# (w or cofactor) with a label, top of scale and decades.
channel_settings <- function(gating, channel) {
  row <- gating$channels[gating$channels$channel == channel, , drop = FALSE]
  if (nrow(row) != 1) {
    row <- channel_transform(gating, channel)$gating$channels
    row <- row[row$channel == channel, , drop = FALSE]
  }
  type <- row$transform
  list(
    type = type,
    par = switch(type, logicle = row$w, arcsinh = row$cofactor, NA_real_),
    label = switch(type, logicle = "w (linear width)", arcsinh = "Cofactor", ""),
    t = if (is.na(row$t)) 262144 else row$t,
    decades = c(row$decades_neg, row$decades_pos),
    transform = transform_from_row(row, "")
  )
}

# A transform of `type` with its default parameter: logicle with w estimated
# from the pooled events of the channel, arcsinh with cofactor 150.
default_channel_transform <- function(type, t, data, channel, max_events) {
  switch(type,
    logicle = {
      values <- collect_events(data, channel, max_events)[[channel]]
      transform_logicle(t = t, w = estimate_logicle(values, t = t))
    },
    arcsinh = transform_arcsinh(150, t = t),
    linear = linear_transform(t = t)
  )
}
