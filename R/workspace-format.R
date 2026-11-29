#' The workspace format
#'
#' A saved workspace is a folder of five CSV files, one per table of the
#' workspace, written by [write_workspace()] and read by [read_workspace()].
#' It is the complete record of what was decided by hand in an analysis:
#' together with the FCS files, it reproduces every plot, frequency and MFI.
#' The files are plain tables, so they can be read, compared and checked
#' without tidycyto; this page specifies what they mean.
#'
#' Numbers are written with full precision (so a workspace read back is
#' identical), missing values as `NA`, and infinite values as `Inf` or
#' `-Inf`. Data values (vertices, bounds) are in linear units of the
#' compensated events, as in [get_events()].
#'
#' @section `channels.csv`: One row per channel: how it is displayed, the same
#'   in every plot.
#'
#'   * `channel`: the channel name (see [get_channels()]).
#'   * `transform`: `"logicle"`, `"arcsinh"` or `"linear"`.
#'   * `t`, `w`, `m`, `a`: logicle parameters (see [transform_logicle()]);
#'     `t` is also the top of scale of the other transforms.
#'   * `cofactor`: arcsinh cofactor (see [transform_arcsinh()]).
#'   * `decades_neg`, `decades_pos`: the axis range in decades, from
#'     `-10^decades_neg` to `10^decades_pos`; `NA` for the transform's
#'     default (see [adjust_channel()]).
#'
#'   Display settings only: they don't change which events are in a gate.
#'
#' @section `gates.csv`: One row per gate.
#'
#'   * `gate`: the gate's name, unique.
#'   * `gate_set`: gates added together share it: the four gates of a quadrant
#'     gate (named after the first); otherwise the gate's own name.
#'   * `type`: `"polygon"`, `"rectangle"`, `"interval"` or `"quadrant"`.
#'   * `quadrant`: for quadrant gates, which quadrant: `"x+y+"` (upper
#'     right), `"x-y+"` (upper left), `"x-y-"` (lower left) or `"x+y-"`
#'     (lower right); otherwise `NA`.
#'   * `x`, `y`: the channels; `y` is `NA` for intervals.
#'   * `x_transform`, `x_t`, `x_w`, `x_m`, `x_a`, `x_cofactor`, and the same
#'     with `y_`: the transforms the gate was drawn in, as in `channels.csv`.
#'     Polygons are straight-edged in this display space, so it decides which
#'     events are inside; it stays with the gate when a channel's display is
#'     changed later.
#'
#' @section `vertices.csv`: The shapes of the gates, one row per vertex.
#'
#'   * `gate`: the gate.
#'   * `sample`: `NA` for the gate's shape for all samples; a sample name
#'     (the `sample` column of [read_fcs()]) for that sample's own shape
#'     (see [adjust_gate()]). A sample uses its own shape where it has one.
#'   * `vertex`: the order of the vertices, from 1.
#'   * `x`, `y`: the vertex in data units.
#'
#'   By type:
#'
#'   * polygon: three or more corners, in order; the edge from the last back
#'     to the first closes it. Events are inside by the even-odd rule, in the
#'     gate's display space.
#'   * rectangle: two vertices, `(xmin, ymin)` and `(xmax, ymax)`. Events are
#'     inside if `xmin <= x < xmax` and `ymin <= y < ymax`.
#'   * interval: two vertices, `x` = `min` and `max`, `y` = `NA`. Events are
#'     inside if `min <= x < max`.
#'   * quadrant: one vertex, the centre, the same for all four gates of the
#'     set. An event is right of it if `x >= centre`, above if `y >= centre`.
#'
#'   Bounds may be infinite (`-Inf`, `Inf`) for open rectangles and intervals.
#'
#' @section `populations.csv`: One row per step of a population's path
#'   through gates (see [add_population()]).
#'
#'   * `population`: the population's name.
#'   * `step`: the position of the step in the path, from 1.
#'   * `gate`: the gate of this step.
#'   * `negate`: `TRUE` for a NOT step (`!gate`): the events outside the gate.
#'
#'   A population's events are those inside all of its gates (outside the
#'   negated ones), which is the same as gating step by step. Every step of a
#'   path is a population too, named by its path (`"Cells > Live"`).
#'
#' @section `spillover.csv`: The spillover matrix every sample is
#'   compensated with (see [adjust_compensation()]), one row per pair of
#'   detectors, diagonal included; empty for no compensation.
#'
#'   * `from`: a detector (the FCS `$PnN`, for example `"FITC-A"`): the dye
#'     whose primary signal is in this detector.
#'   * `to`: the detector it spills into.
#'   * `value`: the fraction of the dye's signal in `from` that appears in
#'     `to`; 1 where `from` equals `to`.
#'
#'   As a matrix `S` with rows `from` and columns `to`, events are compensated
#'   as `raw %*% solve(S)`, over the detectors of the matrix; other detectors
#'   are left as they are. The table must be complete (every pair of its
#'   detectors once), have 1 on the diagonal, and be invertible.
#'
#' @seealso [write_workspace()], [new_workspace()]
#' @name workspace_format
NULL
