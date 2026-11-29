# Compensation tab of edit_workspace() ----------------------------------------------------
#
# Left: where the matrix comes from (a file's matrix, or none) and what to
# show. Middle: the N x N grid of plot_compensation(), as an image that is
# exactly the layout, so a click maps to a panel. Right: the selected pair
# with its value, and the whole matrix as a table. The browser only reports
# clicks and typed values; R checks them with the verbs, stores the matrix and
# draws everything.
#
# With single-stain controls, the left column can compute the matrix from
# them, and the middle shows either the samples' grid or the controls: one
# histogram per control with its positive and negative events marked, and
# the right column each control's detector (changeable) and separation.

compensation_ui <- function(samples, controls = NULL) {
  heading <- function(text) shiny::h5(text, style = "margin-top: 0; font-weight: bold;")
  shiny::fillRow(
    flex = c(1, 3, 1.4),
    shiny::div(
      style = "padding-right: 14px; overflow-y: auto; height: 100%; font-size: 90%;",
      heading("Matrix"),
      shiny::textOutput("comp_summary"),
      shiny::br(),
      shiny::selectInput(
        "comp_source", "Replace it with",
        choices = stats::setNames(c("", "none", samples), c("Choose\u2026", "No compensation", paste("Matrix of", samples)))
      ),
      shiny::actionButton("comp_use", "Use it", class = "btn-sm", width = "100%"),
      if (!is.null(controls)) {
        shiny::tagList(
          shiny::hr(),
          heading("Controls"),
          shiny::textOutput("ctrl_summary"),
          shiny::br(),
          shiny::selectInput(
            "ctrl_negative", "Negative events",
            choices = stats::setNames(c("auto", "internal", controls),
                                      c("Automatic", "Each control's dimmest", paste("Unstained:", controls)))
          ),
          shiny::numericInput("ctrl_positive", "Positive events (% brightest)", value = 5, min = 1, max = 40, step = 1),
          shiny::actionButton("ctrl_compute", "Compute from controls", class = "btn-primary btn-sm", width = "100%")
        )
      },
      shiny::hr(),
      heading("Show"),
      if (!is.null(controls)) {
        shiny::radioButtons("comp_show", NULL, choices = c("Samples" = "grid", "Controls" = "controls"), inline = TRUE)
      },
      shiny::conditionalPanel(
        "input.comp_show !== 'controls'",
        select_with_empty("comp_view", "Draw on", choices = c("All samples, pooled" = "", samples)),
        shiny::uiOutput("comp_channels_ui")
      )
    ),
    shiny::div(
      style = "padding: 0 8px; overflow: auto; height: 100%;",
      shiny::conditionalPanel(
        "input.comp_show !== 'controls'",
        shiny::helpText("Click a panel to change how much the column's dye spills into the row's detector."),
        shiny::imageOutput("comp_grid", height = "calc(100vh - 130px)")
      ),
      shiny::conditionalPanel(
        "input.comp_show === 'controls'",
        shiny::helpText("Each control in its own detector, uncompensated: positive events right of the red line, internal negatives left of the dashed one."),
        shiny::imageOutput("ctrl_grid", height = "calc(100vh - 130px)")
      )
    ),
    shiny::div(
      style = "padding-left: 14px; overflow-y: auto; height: 100%; font-size: 90%;",
      shiny::conditionalPanel(
        "input.comp_show !== 'controls'",
        heading("Spillover"),
        shiny::uiOutput("comp_pair_ui"),
        shiny::uiOutput("comp_table")
      ),
      shiny::conditionalPanel(
        "input.comp_show === 'controls'",
        heading("Controls"),
        shiny::uiOutput("ctrl_pick_ui"),
        shiny::uiOutput("ctrl_table")
      )
    )
  )
}

compensation_server <- function(input, output, session, state, data, samples, notify, max_events,
                                controls = NULL) {
  info <- vctrs::vec_data(data$events)[[1]]$channels
  # "CD4 (PE-Cy7-A)": gates speak markers, compensation speaks detectors.
  label <- function(det) {
    i <- match(det, info$detector)
    ifelse(is.na(i) | is.na(info$marker[i]), det, paste0(info$name[i], " (", det, ")"))
  }
  short <- function(det) {
    i <- match(det, info$detector)
    ifelse(is.na(i), det, info$name[i])
  }
  spill <- shiny::reactive(spillover_matrix(state$workspace))

  output$comp_summary <- shiny::renderText({
    m <- spill()
    if (is.null(m)) "Not compensated." else sprintf("One matrix for all samples, %d detectors.", ncol(m))
  })

  # Replace the matrix: a file's own, or none.
  shiny::observeEvent(input$comp_use, {
    src <- input$comp_source
    if (is.null(src) || identical(src, "")) {
      notify("Choose a file's matrix or no compensation first.", "warning")
      return()
    }
    m <- if (identical(src, "none")) NULL else get_file_spillover(data, src)
    state$workspace <- adjust_compensation(state$workspace, m %||% "none")
    notify(if (is.null(m)) "Compensation turned off." else paste0("Now compensated with the matrix of ", src, "."))
  })

  output$comp_channels_ui <- shiny::renderUI({
    m <- spill()
    if (is.null(m)) {
      return(shiny::helpText("Without a matrix there is nothing to compensate."))
    }
    det <- colnames(m)
    selected <- intersect(shiny::isolate(input$comp_channels), det)
    if (length(selected) < 2) selected <- utils::head(det, 5)
    shiny::checkboxGroupInput("comp_channels", "Channels", choices = stats::setNames(det, label(det)), selected = selected)
  })

  # The grid as an image of exactly the layout's size, so clicks map to panels.
  grid <- shiny::reactive({
    m <- spill()
    shiny::validate(shiny::need(!is.null(m), "Not compensated: choose a matrix on the left."))
    det <- intersect(input$comp_channels, colnames(m))
    shiny::validate(shiny::need(length(det) >= 2, "Choose at least two channels on the left."))
    d <- if (is.null(input$comp_view) || identical(input$comp_view, "")) data else data[samples == input$comp_view, ]
    width <- session$clientData$output_comp_grid_width %||% 900
    height <- session$clientData$output_comp_grid_height %||% 700
    n <- length(det)
    # Panel size in mm from the space available (96 CSS pixels per inch),
    # minus room for axis labels; a grid that is still too large is scaled
    # down in the browser.
    size <- max(18, min(45, min(width, height) * 25.4 / 96 / n - 20))
    layout <- plot_compensation(d, channels = short(det), workspace = state$workspace, size = size,
                                max_events = min(max_events, 3000))
    list(file = layout_png(layout), detectors = det)
  })

  output$comp_grid <- shiny::renderImage({
    g <- grid()
    session$sendCustomMessage("tc_comp_grid", list(n = length(g$detectors), detectors = as.list(g$detectors)))
    png_image(g$file, "Every compensated channel against every other")
  }, deleteFile = TRUE)

  # The pair being edited: the dye's detector (`from`) and the detector it
  # spills into (`to`).
  pair <- shiny::reactiveVal(NULL)
  shiny::observeEvent(input$comp_pair, {
    p <- input$comp_pair
    m <- spill()
    if (is.null(m) || !is.character(p$from) || !is.character(p$to) || p$from == p$to ||
        !all(c(p$from, p$to) %in% colnames(m))) {
      return()
    }
    pair(list(from = p$from, to = p$to))
  })
  shiny::observe({
    p <- pair()
    session$sendCustomMessage("tc_comp_pair", if (is.null(p)) list() else p)
  })
  shown_value <- function(m, p) round(100 * m[p$from, p$to], 4)

  output$comp_pair_ui <- shiny::renderUI({
    p <- pair()
    m <- shiny::isolate(spill())
    if (is.null(p) || is.null(m) || !all(c(p$from, p$to) %in% colnames(m))) {
      return(shiny::helpText("Click a panel of the grid, or a value below, to change it."))
    }
    shiny::tagList(
      shiny::p(shiny::tags$b(label(p$from)), "spilling into", shiny::tags$b(label(p$to))),
      shiny::numericInput("comp_value", "Spillover (%)", value = shown_value(m, p), step = 0.1)
    )
  })
  # A matrix replaced from the left updates the value shown.
  shiny::observeEvent(spill(), {
    p <- pair()
    m <- spill()
    if (is.null(p) || is.null(m) || !all(c(p$from, p$to) %in% colnames(m))) {
      pair(NULL)
      return()
    }
    if (!identical(input$comp_value, shown_value(m, p))) {
      shiny::updateNumericInput(session, "comp_value", value = shown_value(m, p))
    }
  }, ignoreInit = TRUE, ignoreNULL = FALSE)

  # Typed values apply once typing pauses, checked by adjust_spillover().
  value <- shiny::debounce(shiny::reactive(input$comp_value), 600)
  shiny::observeEvent(value(), {
    p <- pair()
    m <- spill()
    v <- value()
    if (is.null(p) || is.null(m) || !is.numeric(v) || length(v) != 1 || is.na(v) ||
        abs(v - shown_value(m, p)) < 1e-9) {
      return()
    }
    result <- rlang::try_fetch(
      rlang::inject(adjust_spillover(state$workspace, !!p$from, !!p$to, v / 100)),
      error = function(e) e
    )
    if (inherits(result, "error")) {
      notify(paste("Not changed:", cli::ansi_strip(conditionMessage(result))), "error")
      return()
    }
    state$workspace <- result
  })

  output$comp_table <- shiny::renderUI({
    m <- spill()
    if (is.null(m)) {
      return(NULL)
    }
    p <- pair()
    det <- colnames(m)
    header <- shiny::tags$tr(shiny::tags$th(""), lapply(det, function(d) shiny::tags$th(title = label(d), short(d))))
    rows <- lapply(det, function(f) {
      shiny::tags$tr(
        shiny::tags$th(title = label(f), short(f)),
        lapply(det, function(t) {
          if (f == t) {
            return(shiny::tags$td(class = "diag", "100"))
          }
          selected <- !is.null(p) && identical(p$from, f) && identical(p$to, t)
          shiny::tags$td(`data-from` = f, `data-to` = t, class = if (selected) "selected",
                         title = paste(label(f), "into", label(t)), formatC(100 * m[f, t], format = "f", digits = 1))
        })
      )
    })
    shiny::tagList(
      shiny::br(),
      shiny::helpText("Rows: the dye's detector; columns: the detector it spills into (%)."),
      shiny::tags$table(class = "tc-spill", header, rows)
    )
  })

  if (!is.null(controls)) {
    controls_server(input, output, session, state, data, controls, notify, label, short)
  }
}

# The controls part of the compensation tab.
controls_server <- function(input, output, session, state, data, controls, notify, label, short) {
  ctrl_names <- sample_names(controls)
  ctrl_info <- vctrs::vec_data(controls$events)[[1]]$channels
  fluor <- ctrl_info$detector[ctrl_info$type == "fluorescence"]
  # Detectors set by hand, per control (the rest is found automatically).
  primary <- shiny::reactiveVal(stats::setNames(character(), character()))

  negative <- shiny::reactive({
    v <- input$ctrl_negative %||% "auto"
    if (identical(v, "auto")) NULL else v
  })
  positive <- shiny::reactive({
    v <- input$ctrl_positive
    if (!is.numeric(v) || length(v) != 1 || is.na(v)) 5 else v
  })

  # What compute_spillover() would use, or the error that stops it.
  analysis <- shiny::reactive({
    rlang::try_fetch(
      analyse_controls(controls, primary = if (length(primary()) > 0) primary(), negative = negative(),
                       positive = positive() / 100),
      error = function(e) e
    )
  })

  output$ctrl_summary <- shiny::renderText({
    a <- analysis()
    if (inherits(a, "error")) {
      return(cli::ansi_strip(conditionMessage(a)))
    }
    n_bad <- sum(!is.na(a$controls$problem))
    paste0(
      nrow(a$controls), " stained control", if (nrow(a$controls) == 1) "" else "s",
      if (is.null(a$unstained)) ", internal negatives" else paste0(", unstained: ", a$unstained),
      if (n_bad > 0) paste0("; ", n_bad, " unclear") else "", "."
    )
  })

  # One histogram per stained control, in its primary detector, without
  # compensation, with the positive and (internal) negative cut-offs.
  ctrl_layout <- shiny::reactive({
    a <- analysis()
    shiny::validate(shiny::need(!inherits(a, "error"), "The controls can't be analysed; see the message on the left."))
    raw <- state$workspace
    raw$spillover <- empty_spillover()
    plots <- lapply(seq_len(nrow(a$controls)), function(k) {
      row <- a$controls[k, ]
      ch <- rlang::sym(ctrl_info$name[match(row$detector, ctrl_info$detector)])
      d <- controls[ctrl_names == row$sample, ]
      p <- rlang::inject(plot_events(d, !!ch, workspace = raw, gates = FALSE, max_events = 20000)) +
        ggplot2::facet_null() +
        ggplot2::geom_vline(xintercept = row$cut_positive, colour = gate_colour, linewidth = 0.5)
      if (!is.na(row$cut_negative)) {
        p <- p + ggplot2::geom_vline(xintercept = row$cut_negative, colour = gate_colour, linewidth = 0.5,
                                     linetype = "dashed")
      }
      title <- paste0(row$sample, "\n", if (is.na(row$problem)) sprintf("separation %.0f SD", row$separation) else "unclear")
      p |>
        tidyplots::adjust_title(title) |>
        tidyplots::adjust_x_axis_title(label(row$detector)) |>
        tidyplots::adjust_size(35, 25)
    })
    do.call(tidylayouts::new_grid, c(plots, list(ncol = min(4, length(plots)))))
  })
  output$ctrl_grid <- shiny::renderImage({
    png_image(layout_png(ctrl_layout()), "Single-stain controls")
  }, deleteFile = TRUE)

  # The detector of one control, chosen on the right.
  # Rebuilt only when the stained controls change (the negative), not with
  # every analysis, so a detector being set isn't reset.
  stained <- shiny::reactive({
    neg <- negative()
    unstained <- if (identical(neg, "internal")) {
      NULL
    } else if (!is.null(neg)) {
      neg
    } else {
      found <- ctrl_names[grepl("unstain", control_text(controls), ignore.case = TRUE)]
      if (length(found) == 1) found else NULL
    }
    setdiff(ctrl_names, unstained)
  })
  output$ctrl_pick_ui <- shiny::renderUI({
    choices <- stained()
    pick <- shiny::isolate(input$ctrl_pick)
    if (is.null(pick) || !pick %in% choices) pick <- choices[1]
    shiny::tagList(
      shiny::selectInput("ctrl_pick", "Control", choices = choices, selected = pick),
      shiny::selectInput("ctrl_detector", "Its detector",
                         choices = stats::setNames(c("", fluor), c("Automatic", label(fluor))),
                         selected = shiny::isolate(primary())[pick] %|% "")
    )
  })
  shiny::observeEvent(input$ctrl_pick, {
    shiny::updateSelectInput(session, "ctrl_detector", selected = primary()[input$ctrl_pick] %|% "")
  })
  shiny::observeEvent(input$ctrl_detector, {
    pick <- input$ctrl_pick
    if (is.null(pick) || !pick %in% ctrl_names) return()
    p <- primary()
    if (identical(input$ctrl_detector, "")) {
      p <- p[names(p) != pick]
    } else if (!identical(unname(p[pick]), input$ctrl_detector)) {
      p[pick] <- input$ctrl_detector
    } else {
      return()
    }
    primary(p)
  }, ignoreInit = TRUE)

  output$ctrl_table <- shiny::renderUI({
    a <- analysis()
    if (inherits(a, "error")) {
      return(shiny::helpText(cli::ansi_strip(conditionMessage(a))))
    }
    rows <- lapply(seq_len(nrow(a$controls)), function(k) {
      r <- a$controls[k, ]
      shiny::tags$tr(
        style = if (!is.na(r$problem)) "color: #b00020;",
        shiny::tags$td(style = "text-align: left; white-space: normal;", r$sample),
        shiny::tags$td(style = "text-align: left;", short(r$detector), if (r$sample %in% names(primary())) " (set)"),
        shiny::tags$td(if (is.na(r$problem)) sprintf("%.0f", r$separation) else "unclear")
      )
    })
    shiny::tagList(
      shiny::br(),
      shiny::tags$table(
        class = "tc-spill",
        shiny::tags$tr(shiny::tags$th("Control"), shiny::tags$th("Detector"), shiny::tags$th("SD apart")),
        rows
      ),
      if (length(a$uncovered) > 0) {
        shiny::helpText(paste0("No control for ", paste(a$uncovered, collapse = ", "), ": left uncompensated."))
      }
    )
  })

  # Compute and use the matrix; the samples' grid then shows the result.
  shiny::observeEvent(input$ctrl_compute, {
    warned <- character()
    m <- rlang::try_fetch(
      withCallingHandlers(
        compute_spillover(controls, primary = if (length(primary()) > 0) primary(), negative = negative(),
                          positive = positive() / 100),
        warning = function(w) {
          warned <<- c(warned, cli::ansi_strip(conditionMessage(w)))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) e
    )
    if (inherits(m, "error")) {
      notify(paste("Not computed:", cli::ansi_strip(conditionMessage(m))), "error")
      return()
    }
    missing <- setdiff(colnames(m), vctrs::vec_data(data$events)[[1]]$channels$detector)
    if (length(missing) > 0) {
      notify(paste("Not used: the samples have no detector", paste(missing, collapse = ", ")), "error")
      return()
    }
    state$workspace <- adjust_compensation(state$workspace, m)
    shiny::updateRadioButtons(session, "comp_show", selected = "grid")
    notify(paste0(
      "Computed from ", nrow(attr(m, "controls")), " controls; judge it in the grid.",
      if (length(warned) > 0) paste0(" ", paste(warned, collapse = " ")) else ""
    ), if (length(warned) > 0) "warning" else "message")
  })
}

# A layout as a PNG of exactly its size (so clicks map to panels), and the
# image for renderImage() at that size.
layout_png <- function(layout) {
  file <- tempfile(fileext = ".png")
  tidylayouts::save_layout(layout, file, dpi = 144)
  file
}

png_image <- function(file, alt) {
  dims <- png_size(file)
  copy <- tempfile(fileext = ".png")
  file.copy(file, copy)
  list(src = copy, width = round(dims[1] * 96 / 144), height = round(dims[2] * 96 / 144),
       contentType = "image/png", alt = alt)
}

# Width and height in pixels of a PNG file, from its header.
png_size <- function(file) {
  header <- readBin(file, "raw", 24)
  int <- function(bytes) sum(as.integer(bytes) * 256^(3:0))
  c(int(header[17:20]), int(header[21:24]))
}
