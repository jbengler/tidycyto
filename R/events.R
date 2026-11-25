# Lazy event vectors -----------------------------------------------------------------
#
# An `events` vector is the events column of the sample tibble returned by
# read_fcs(). Each element is a reference to the DATA segment of one FCS file
# plus everything needed to read and describe it: layout, channels and the
# active compensation. No events are read until they are needed; values are
# then cached for the session.

new_events <- function(x = list()) {
  vctrs::new_vctr(x, class = "tidycyto_events")
}

#' Test if an object is an events vector
#'
#' Events vectors are the `events` column of [read_fcs()]. Each element is a
#' lazy reference to the single-cell data of one FCS file. Values are only read
#' when needed, for example by [facs_plot()] or [cell_events()], and then
#' cached for the session.
#'
#' @param x An object.
#' @returns `TRUE` if `x` is an events vector, otherwise `FALSE`.
#' @export
is_events <- function(x) {
  inherits(x, "tidycyto_events")
}

#' @export
format.tidycyto_events <- function(x, ...) {
  vapply(vctrs::vec_data(x), function(e) {
    paste0(format(e$layout$n_events, big.mark = ",", scientific = FALSE), if (cli::is_utf8_output()) " \u00d7 " else " x ", e$layout$n_par)
  }, character(1))
}

#' @exportS3Method vctrs::vec_ptype_abbr
vec_ptype_abbr.tidycyto_events <- function(x, ...) "events"

#' @exportS3Method vctrs::vec_ptype_full
vec_ptype_full.tidycyto_events <- function(x, ...) "events"

#' @exportS3Method vctrs::vec_proxy_order
vec_proxy_order.tidycyto_events <- function(x, ...) {
  cli::cli_abort("Events can't be sorted.", call = NULL)
}

# Channels -------------------------------------------------------------------------

# One row per channel. `name` is how users address a channel: the marker if
# there is one, otherwise the detector, made syntactic (FSC-A -> FSC_A).
channel_table <- function(layout) {
  detector <- layout$detector
  marker <- layout$marker
  marker[!is.na(marker) & (trimws(marker) == "" | marker == detector)] <- NA
  label <- ifelse(is.na(marker), detector, marker)
  name <- clean_name(label)
  dup <- duplicated(name) | duplicated(name, fromLast = TRUE)
  name[dup] <- paste(name[dup], clean_name(detector[dup]), sep = "_")
  data.frame(
    index = seq_along(detector),
    name = name,
    marker = marker,
    detector = detector,
    label = label,
    type = channel_type(detector),
    range = layout$range,
    stringsAsFactors = FALSE
  )
}

clean_name <- function(x) {
  x <- gsub("[^A-Za-z0-9.]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  x[grepl("^[0-9.]", x)] <- paste0("X", x[grepl("^[0-9.]", x)])
  x
}

channel_type <- function(detector) {
  ifelse(
    grepl("^(FSC|SSC)", detector, ignore.case = TRUE), "scatter",
    ifelse(grepl("^time$", detector, ignore.case = TRUE), "time", "fluorescence")
  )
}

# Index of the channel `key` in a channel table: matched against name, marker
# and detector, then case-insensitively against name and cleaned detector.
channel_index <- function(channels, key) {
  candidates <- list(
    channels$name, channels$marker, channels$detector,
    tolower(channels$name), tolower(clean_name(channels$detector))
  )
  keys <- c(key, key, key, tolower(key), tolower(clean_name(key)))
  for (k in seq_along(candidates)) {
    hit <- which(candidates[[k]] == keys[k])
    if (length(hit) >= 1) {
      return(hit[1])
    }
  }
  NA_integer_
}

resolve_channels <- function(events, keys, call = rlang::caller_env()) {
  recs <- vctrs::vec_data(events)
  out <- lapply(recs, function(e) {
    idx <- vapply(keys, function(k) channel_index(e$channels, k), integer(1))
    if (anyNA(idx)) {
      missing <- keys[is.na(idx)]
      cli::cli_abort(
        c(
          "{cli::qty(missing)}Can't find channel{?s} {.val {missing}} in {.file {basename(e$path)}}.",
          "i" = "Available: {.val {e$channels$name}}."
        ),
        call = call
      )
    }
    idx
  })
  out
}

# Reading events ---------------------------------------------------------------------

the <- new.env(parent = emptyenv())
the$cache <- list()

cache_limit <- function() {
  getOption("tidycyto.cache_mb", 2000) * 1024^2
}

#' Clear the event cache
#'
#' Event values read from FCS files are cached for the session so that
#' repeated plots and analyses don't re-read the files. The cache holds at most
#' `getOption("tidycyto.cache_mb", 2000)` megabytes; the oldest entries are
#' dropped first. `clear_event_cache()` empties it, for example after an FCS
#' file was replaced on disk with the same modification time.
#'
#' @returns `NULL`, invisibly.
#' @export
clear_event_cache <- function() {
  the$cache <- list()
  invisible(NULL)
}

event_key <- function(e) {
  paste(e$path, e$mtime, e$size, rlang::hash(e$comp), sep = "#")
}

# Compensated events x channels matrix of one events element.
event_matrix <- function(e) {
  key <- event_key(e)
  hit <- the$cache[[key]]
  if (!is.null(hit)) {
    return(hit)
  }
  m <- fcs_read_data(e$path, e$layout)
  if (!is.null(e$comp)) {
    cols <- match(colnames(e$comp), colnames(m))
    m[, cols] <- m[, cols, drop = FALSE] %*% solve(e$comp)
  }
  cache_store(key, m)
  m
}

cache_store <- function(key, m) {
  limit <- cache_limit()
  bytes <- as.numeric(utils::object.size(m))
  if (bytes > limit) {
    return(invisible())
  }
  sizes <- vapply(the$cache, function(x) as.numeric(utils::object.size(x)), numeric(1))
  while (length(the$cache) > 0 && sum(sizes) + bytes > limit) {
    the$cache[[1]] <- NULL
    sizes <- sizes[-1]
  }
  the$cache[[key]] <- m
  invisible()
}

# Evenly spaced rows: deterministic, and spread over the whole acquisition.
thin_rows <- function(n, max_events) {
  if (is.infinite(max_events) || n <= max_events) {
    return(seq_len(n))
  }
  unique(round(seq(1, n, length.out = max_events)))
}
