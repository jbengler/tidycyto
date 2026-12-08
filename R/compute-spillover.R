#' Compute a spillover matrix from single-stain controls
#'
#' Computes a spillover matrix from single-stained controls (cells or beads),
#' to use with [adjust_compensation()]. Every control is stained with one
#' fluorochrome; its spill into another detector is the rise in that
#' detector, relative to the rise in its own (primary) detector, between its
#' negative and positive events:
#'
#' `spill[i, j] = (median_pos[j] - median_neg[j]) / (median_pos[i] - median_neg[i])`
#'
#' where `i` is the control's primary detector, using uncompensated events.
#' This is the classic method (as in flowCore's `spillover()`).
#'
#' * **Primary detector** of each control: named in `primary`, otherwise
#'   found in the control's name or Diva tube name ("FITC Stained Control"
#'   names `FITC-A`; the longest match wins, so "PE-Cy7" beats "PE"),
#'   otherwise the detector in which the control is brightest compared with
#'   the other controls.
#' * **Positive events**: the brightest `positive` fraction in the primary
#'   detector.
#' * **Negative events**: an unstained control (named in `negative`, or found
#'   by a name containing "unstained"), otherwise each control's own dimmest
#'   quarter in its primary detector (an internal negative).
#'
#' Controls must be recorded with the same settings as the samples, be at
#' least as bright, and use the same fluorochrome lots (tandem dyes differ
#' between lots). A control without a clear positive population is reported.
#' Judge the result with [plot_compensation()].
#'
#' @param controls A tibble of single-stain controls from [read_fcs()], one
#'   row per control, optionally with an unstained control.
#' @param primary Named character vector: control (sample name) = its primary
#'   detector (or channel name), for controls the automatic choice gets wrong.
#' @param negative `NULL` (automatic), the sample name of an unstained
#'   control, or `"internal"` to use each control's own dimmest events.
#' @param positive Fraction of the brightest events (in the primary detector)
#'   taken as positive.
#' @param population Optionally, a population to restrict all controls to,
#'   such as a scatter gate on beads or lymphocytes: from the gates of
#'   `data`, or, without `data`, of `controls` (made data with
#'   [cyto_data()]).
#' @param data Data from [cyto_data()] with the gates `population` uses.
#'
#' @returns A spillover matrix with detector names, for
#'   [adjust_compensation()], rounded to four significant digits. Its attribute `"controls"` describes what was
#'   used: per control the primary detector, the numbers of positive and
#'   negative events, and the separation between them (in standard
#'   deviations of the negative population; at least 5 are required).
#' @examples
#' \dontrun{
#' controls <- read_fcs("controls")
#' m <- compute_spillover(controls)
#' attr(m, "controls")
#' workspace <- workspace |> adjust_compensation(m)
#' plot_compensation(samples)
#' }
#' @export
compute_spillover <- function(controls, primary = NULL, negative = NULL, positive = 0.05,
                              population = NULL, data = NULL) {
  workspace <- if (is.null(data)) NULL else resolve_workspace(check_samples(data))
  a <- analyse_controls(controls, primary, negative, positive, population, workspace)
  bad <- a$controls[!is.na(a$controls$problem), , drop = FALSE]
  if (nrow(bad) > 0) {
    cli::cli_abort(c(
      "Control {.val {bad$sample[1]}} has no clear positive population in {.val {bad$detector[1]}}.",
      "i" = bad$problem[1],
      "i" = "Check its primary detector (see {.arg primary}) or the control itself."
    ))
  }
  if (length(a$uncovered) > 0) {
    cli::cli_warn(c(
      "{cli::qty(a$uncovered)}No control for detector{?s} {.val {a$uncovered}}, which the files compensate.",
      "i" = "The computed matrix leaves {cli::qty(a$uncovered)}{?it/them} uncompensated."
    ))
  }
  # Four significant digits: far more than the method's precision, and short
  # to print.
  m <- check_spillover(signif(a$matrix, 4))
  attr(m, "controls") <- a$controls[c("sample", "detector", "positive", "negative", "separation")]
  m
}

# What compute_spillover() does, without stopping at unclear controls: each
# control's primary detector, its positive and negative events (with the
# cut-offs, for plots), its separation and any problem, and the matrix from
# the controls without problems. Used by compute_spillover() and the
# compensation tab of cyto_gadget().
analyse_controls <- function(controls, primary = NULL, negative = NULL, positive = 0.05,
                             population = NULL, workspace = NULL, call = rlang::caller_env()) {
  controls <- check_samples(controls, call = call)
  if (!is.numeric(positive) || length(positive) != 1 || positive <= 0 || positive >= 0.5) {
    cli::cli_abort("{.arg positive} must be a fraction between 0 and 0.5.", call = call)
  }
  names <- sample_names(controls)
  recs <- vctrs::vec_data(controls$events)
  info <- recs[[1]]$channels
  fluor <- info$detector[info$type == "fluorescence"]
  if (length(fluor) == 0) {
    cli::cli_abort("The controls have no fluorescence detectors.", call = call)
  }
  for (e in recs[-1]) {
    if (!setequal(e$channels$detector, info$detector)) {
      cli::cli_abort("All controls must have the same detectors; {.file {basename(e$path)}} differs.", call = call)
    }
  }

  # Uncompensated events of every control, restricted to `population`.
  raw <- compensate(controls, list(spillover = empty_spillover()))
  masks <- if (is.null(population)) {
    NULL
  } else {
    population_masks(raw, workspace %||% resolve_workspace(controls, call = call), population, call = call)
  }
  events <- lapply(seq_along(recs), function(i) {
    m <- event_matrix(vctrs::vec_data(raw$events)[[i]])[, fluor, drop = FALSE]
    if (!is.null(masks)) m <- m[masks[[i]], , drop = FALSE]
    if (nrow(m) < 20) {
      cli::cli_abort("Control {.val {names[i]}} has too few events ({nrow(m)}) to compute spillover.", call = call)
    }
    m
  })
  names(events) <- names

  # The unstained control, if any.
  unstained <- if (identical(negative, "internal")) {
    NULL
  } else if (!is.null(negative)) {
    if (!is.character(negative) || length(negative) != 1 || !negative %in% names) {
      cli::cli_abort("{.arg negative} must be the sample name of an unstained control, {.val internal}, or {.code NULL}.", call = call)
    }
    negative
  } else {
    found <- names[grepl("unstain", control_text(controls), ignore.case = TRUE)]
    if (length(found) > 1) {
      cli::cli_abort(c("Several controls look unstained: {.val {found}}.", "i" = "Name one in {.arg negative}."), call = call)
    }
    if (length(found) == 1) found else NULL
  }
  stained <- setdiff(names, unstained)

  # The primary detector of every stained control.
  prim <- primary_detectors(controls, stained, events, fluor, info, primary, unstained, call = call)

  duplicated_det <- unique(prim[duplicated(prim)])
  if (length(duplicated_det) > 0) {
    both <- names(prim)[prim %in% duplicated_det]
    cli::cli_abort(c(
      "{cli::qty(duplicated_det)}Detector{?s} {.val {duplicated_det}} {?has/have} more than one control: {.val {both}}.",
      "i" = "Set the right detectors in {.arg primary}, or leave out extra controls."
    ), call = call)
  }
  det <- fluor[fluor %in% prim]

  # Spill of each control into every detector of the matrix.
  stats <- list()
  m <- diag(length(det))
  dimnames(m) <- list(det, det)
  for (s in stained) {
    p <- prim[[s]]
    ev <- events[[s]]
    cut_pos <- stats::quantile(ev[, p], 1 - positive, names = FALSE)
    pos <- ev[ev[, p] >= cut_pos, det, drop = FALSE]
    neg <- if (is.null(unstained)) {
      ev[ev[, p] <= stats::quantile(ev[, p], 0.25, names = FALSE), det, drop = FALSE]
    } else {
      events[[unstained]][, det, drop = FALSE]
    }
    med_pos <- apply(pos, 2, stats::median)
    med_neg <- apply(neg, 2, stats::median)
    rise <- med_pos[[p]] - med_neg[[p]]
    # Width of the negative population: of the unstained control, or, for an
    # internal negative, from the control's lower tail (its 5% to 25%
    # quantiles, assuming normal negatives), since the dimmest quarter alone
    # is cut off and looks too narrow.
    spread <- if (is.null(unstained)) {
      diff(stats::quantile(ev[, p], c(0.05, 0.25), names = FALSE)) / diff(stats::qnorm(c(0.05, 0.25)))
    } else {
      stats::mad(neg[, p])
    }
    separation <- rise / max(spread, 1e-9)
    problem <- NA_character_
    if (!is.finite(separation) || rise <= 0 || separation < 5) {
      problem <- sprintf("Positive and negative events are %.1f SD apart; at least 5 are needed.", separation)
    } else {
      m[p, ] <- (med_pos - med_neg) / rise
      m[p, p] <- 1
    }
    stats[[s]] <- tibble::tibble(
      sample = s, detector = p, positive = nrow(pos), negative = nrow(neg),
      separation = separation, cut_positive = cut_pos,
      cut_negative = if (is.null(unstained)) stats::quantile(ev[, p], 0.25, names = FALSE) else NA_real_,
      problem = problem
    )
  }

  # Detectors the controls' own matrix compensates, but without a control.
  file <- recs[[1]]$spill
  list(
    matrix = m,
    controls = vctrs::vec_rbind(!!!unname(stats)),
    uncovered = setdiff(intersect(colnames(file), fluor), det),
    unstained = unstained
  )
}

# Text to find detector names and "unstained" in: the sample name and, if
# the file has one, the Diva tube name.
control_text <- function(controls) {
  tube <- vapply(vctrs::vec_data(controls$events), function(e) {
    t <- fcs_kw(e$keywords, "TUBE NAME")
    if (is.na(t)) "" else t
  }, character(1))
  paste(sample_names(controls), tube)
}

# Primary detector per stained control: given, named, or brightest.
primary_detectors <- function(controls, stained, events, fluor, info, primary, unstained,
                              call = rlang::caller_env()) {
  prim <- stats::setNames(rep(NA_character_, length(stained)), stained)
  if (!is.null(primary)) {
    if (!is.character(primary) || is.null(names(primary)) || any(names(primary) == "")) {
      cli::cli_abort("{.arg primary} must be a named character vector: control = detector.", call = call)
    }
    unknown <- setdiff(names(primary), stained)
    if (length(unknown) > 0) {
      cli::cli_abort("{cli::qty(unknown)}{.arg primary} names unknown control{?s} {.val {unknown}}.", call = call)
    }
    for (s in names(primary)) {
      i <- channel_index(info, primary[[s]])
      d <- if (is.na(i)) primary[[s]] else info$detector[i]
      if (!d %in% fluor) {
        cli::cli_abort("{.arg primary}: {.val {primary[[s]]}} is not a fluorescence detector of the controls.", call = call)
      }
      prim[[s]] <- d
    }
  }
  # Detector names in the control's name ("FITC Stained Control" -> FITC-A);
  # the longest match wins.
  text <- stats::setNames(control_text(controls), sample_names(controls))
  base <- sub("-[AHW]$", "", fluor)
  for (s in names(prim)[is.na(prim)]) {
    hit <- which(vapply(base, function(b) grepl(b, text[[s]], fixed = TRUE), logical(1)))
    if (length(hit) > 0) {
      prim[[s]] <- fluor[hit[which.max(nchar(base[hit]))]]
    }
  }
  # Otherwise the detector in which the control stands out most from the
  # other controls (or the unstained one).
  rest <- names(prim)[is.na(prim)]
  if (length(rest) > 0) {
    bright <- vapply(events, function(m) apply(m, 2, stats::quantile, probs = 0.98, names = FALSE),
                     numeric(length(fluor)))
    bright <- matrix(bright, nrow = length(fluor), dimnames = list(fluor, names(events)))
    reference <- if (!is.null(unstained)) bright[, unstained] else apply(bright, 1, stats::median)
    scale <- pmax(abs(reference), 1)
    for (s in rest) {
      prim[[s]] <- fluor[which.max((bright[, s] - reference) / scale)]
    }
  }
  prim
}
