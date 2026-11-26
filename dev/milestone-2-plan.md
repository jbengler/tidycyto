# Milestone 2: gating

Goal: gate populations, get frequencies and MFIs as long tibbles, and show
gates in FACS plots and gating-scheme figures. Plots become tidyplots.

## Decisions so far

- `plot_cells()` returns a real tidyplot; general adjustments use the tidyplots
  verbs (`adjust_size()`, `adjust_x_axis()`, `split_plot()`, `save_plot()`, ...).
- The generic plotting pieces (logicle/arcsinh transforms, density raster
  layer) will move to tidyplots. **Until everything is settled they are written
  in tidycyto**, in files marked for the move (see 2a).
- Gate drawing stays in tidycyto and is internal: an argument of
  `plot_cells()`, not an exported layer.
- A standalone **gating object** holds all gates (geometry) and all cell types
  (paths through gates). It is saved, loaded and swapped as an alternative
  analysis, and passed explicitly: `plot_cells(..., gating = g)`,
  `get_frequencies(samples, gating = g)`.
- Cell types are gate paths with NOT (`CD4+ > !Foxp3+`); OR comes later.
- Quadrant gates create four named gates.
- `plot_gating_scheme()` draws the full tree (methods overview) or one path.

## 2a. Plots on tidyplots

- `DESCRIPTION`: `Depends: tidyplots`, so `library(tidycyto)` brings the verbs.
  Requires the tidyplots version that keeps an axis transform across
  `adjust_x_axis()` calls (in the local source, not in the installed version).
- New file `R/tidyplots-staging.R` for everything that moves to tidyplots
  later. Each object gets a marker comment:
  `# TIDYPLOTS: move to tidyplots (<target file>)`. Content:
  - `transform_logicle()`, `transform_arcsinh()`, `estimate_logicle()`, with
    decade breaks, labels and minor breaks carried by the transform object, so
    any `adjust_x_axis()` call keeps them.
  - The density raster layer (today `stat_cell_density()`), as an
    `add_density_raster()`-style function, binning over the transform's
    display range so binning doesn't depend on outliers.
  - `decades(neg, pos)` helper for `adjust_x_axis(limits = decades(2, 5))`.
- `plot_cells()` builds the plot with `tidyplot()`, the density layer and
  `adjust_x_axis(transform = , limits = )`. Keeps `x_decades` / `y_decades`.
- Remove what duplicates tidyplots: `adjust_panel_size()`,
  `adjust_fontsize()`, `adjust_axis_titles()`, `adjust_transform()`,
  `adjust_decades()`, `split_cells()`, `theme_cyto()`, the `scale_*`
  functions, and the `tidycyto_plot` spec.
- Density colours: tidyplots' `adjust_colors()` fails on a continuous fill
  from a layer. Until tidyplots handles it, colours are set with
  `plot_cells(colors = )`. Note it in the staging file as a tidyplots change.
- Minor ticks: check they survive `adjust_x_axis()`; otherwise note the needed
  tidyplots change.

## 2b. Gating object

The gating object is a set of plain tidy tibbles without list-columns, printed
as a tree. Everything can be inspected, filtered and joined with dplyr, and
written to and read from CSV.

**`gates`** (one row per gate): `gate`, `type` (`polygon`, `rectangle`,
`interval`, `quadrant`), `x`, `y` (channel names; `y` is `NA` for intervals),
`x_transform`, `y_transform` plus their parameters (`x_w`, `x_t`, `x_m`,
`x_a`, `x_cofactor`, same for `y`): the transforms the gate was drawn in.
`sample` is `NA` for the default gate, otherwise the row is a per-sample
override of the same gate.

**`vertices`** (one row per vertex): `gate`, `sample`, `vertex` (order),
`x`, `y` in linear data units. Rectangles, intervals and quadrant centres are
stored as vertices too, so all geometry lives in one table.

**`populations`** (one row per step): `population`, `step` (order), `gate`,
`negate` (`TRUE` for NOT). Example: `Tregs` has steps `Cells`, `Live`,
`CD3+`, `CD4+`, `Foxp3+`; `Tconv` has the same steps with `negate = TRUE` on
`Foxp3+`.

**`channels`** (one row per channel): `channel`, `transform` and parameters,
the defaults for plots and new gates, so axes are fixed for the whole
experiment.

Constructors and verbs (names to confirm):

- `gate_polygon(x, y, vertices)`, `gate_rectangle(x, y, xmin, xmax, ymin,
  ymax)`, `gate_interval(x, min, max)`, `gate_quadrant(x, y, center, names =
  c("Q1", "Q2", "Q3", "Q4"))`.
- `new_gating(samples)`: empty gating with channel transforms estimated from
  the samples (fixes the per-plot `w` estimate of milestone 1).
- `add_gate(gating, name, gate)`, `add_population(gating, name, path)`,
  `adjust_gate(gating, name, gate, sample = )` for per-sample overrides,
  `remove_gate()`, `remove_population()`.
- Validation: unknown gates in paths, channels missing in samples, duplicate
  names.
- `write_gating(gating, dir)` / `read_gating(dir)`: one CSV per table
  (`gates.csv`, `vertices.csv`, `populations.csv`, `channels.csv`), written
  with full numeric precision. Readable, diffable in git, editable in a
  spreadsheet, no new dependency. `saveRDS()` works as well, as for any R
  object.
- Intermediate steps of a path are populations too, named by their path
  (`Cells > Live > CD3+`), so frequency of parent is always defined.

## 2c. Applying gates

- Gate membership per sample and gate: own vectorised point-in-polygon (ray
  casting) in the gate's transformed space; rectangles and intervals as
  range checks. Logical vectors, cached by hash of (file, compensation, gate).
  Shared gates between gating objects are computed once.
- Population membership: AND over the path, NOT negates.
- Results, all long tibbles with the sample metadata:
  - `get_frequencies(samples, gating, populations = NULL)`: `population`,
    `parent`, `count`, `parent_count`, `freq_of_parent`, `freq_of_total`.
  - `get_mfi(samples, gating, ..., populations = NULL, statistic =
    "median")`: `population`, `marker`, `value`, `count`.
  - `get_cells(samples, ..., gating = , population = )`: events of one
    population.

## 2d. Gates in plots

- `plot_cells(samples, x, y, population = NULL, gating = NULL, gates = TRUE,
  labels = TRUE)`:
  - Plots the events of `population`.
  - Finds the gates that follow `population` in some path and use `x` and
    `y`; `gates` can be `TRUE`, `FALSE` or a selection of gate names.
  - Axes use the gates' transforms, otherwise the gating's channel defaults.
  - Draws gate outlines (edges densified in the gate's own transform space, so
    they stay correct on any axis) and frequency-of-parent labels per sample,
    matching facets and `split_plot()`.
- `plot_gating_scheme(samples, gating, population = NULL, sample = NULL)`:
  - `population = NULL`: full tree, one panel per gate step, arranged by depth.
  - `population = "Tregs"`: one path as a row.
  - `sample`: the sample shown (default: the first).

## 2e. Gadget

- `draw_gates(samples, gating = new_gating(samples))` opens a Shiny gadget
  (`shiny`, `miniUI` in Suggests):
  - Sidebar: population tree, channel selectors for x and y, sample selector.
  - Plot rendered server-side with `plot_cells()` (raster, fast).
  - Modes: polygon (click vertices, double-click to close), rectangle,
    interval, quadrant. Clicks are converted with the axis transforms.
  - Name the gate, choose the path(s) to extend, adjust per sample.
  - "Done" returns the updated gating object.

## 2f. Tests

- Synthetic FCS files with known clusters, so frequencies and MFIs are exact.
- Point-in-polygon edge cases (vertices, edges, concave polygons, negative
  values on logicle axes).
- NOT paths, quadrants, per-sample overrides.
- `write_gating()` / `read_gating()` round trip, exact to full precision.
- Smoke tests on the demo files.

## Order of work

1. 2a: plots on tidyplots (small, unblocks everything else).
2. 2b + 2c: gating object, applying gates, frequencies and MFIs. Gates written
   by hand in code at first.
3. 2d: gates in `plot_cells()`, `plot_gating_scheme()`.
4. 2e: gadget.
5. Move the staging file to tidyplots once the API is settled.

## Open questions

- `plot_gating_scheme()` return type: tidylayouts layout (adds a dependency)
  or a list of tidyplots.
- Theme: tidyplots' open axes, or a closed FACS-style box.
- How a gate placed on two different parents gets different shapes: per-path
  override, or simply two gates.
