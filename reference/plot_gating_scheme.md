# Plot a gating scheme

Draws the gating scheme as a figure, for the methods section or to
compare samples and conditions. Every panel shows a population with the
gates that follow it, labelled with their percentages; the panel title
names the population shown. All samples in `data` are pooled, each
counting equally (see
[`plot_events()`](https://jbengler.github.io/tidycyto/reference/plot_events.md));
filter `data` to show one sample.

## Usage

``` r
plot_gating_scheme(
  data,
  population = NULL,
  rows = NULL,
  steps = NULL,
  ncol = NULL,
  width = 40,
  height = 40,
  ...
)
```

## Arguments

- data:

  Data from
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md).

- population:

  `NULL` for the whole tree, or a population name or path (see
  [`get_frequencies()`](https://jbengler.github.io/tidycyto/reference/get_frequencies.md))
  for one path.

- rows:

  A column of `data` to split rows by, such as `condition` or `sample`.
  With `rows`, the tree is laid out as one row of columns.

- steps:

  Gate names: show only the panels with these gates, for example to
  leave out scatter and live/dead gates.

- ncol:

  Panels per row. `NULL` (default) puts a path in one row and each level
  of the tree in one row; a number wraps all panels into one grid of
  `ncol` columns, read row by row, level after level. Not with `rows`,
  where the panels are the columns.

- width, height:

  Panel size in mm. Below about 40 mm, gate names of quadrant gates may
  not fit; pass `gate_names = FALSE` then.

- ...:

  Passed on to
  [`plot_events()`](https://jbengler.github.io/tidycyto/reference/plot_events.md),
  for example `gate_names`, `max_events` or `colors`.

## Value

A tidylayouts layout: print it to view it, save it with
[`tidylayouts::save_layout()`](https://jbengler.github.io/tidylayouts/reference/save_layout.html),
or combine it with other plots. Requires the tidylayouts package.

## Details

- With `population = NULL`, the whole gating tree: one row per level of
  the tree, so every population can be traced back to all events.

- With a population, only its path: one panel per step, from all events
  to this population, showing only the gates on the path.

With `rows`, every panel becomes a column split into rows by a metadata
column, for example one row per condition or per sample. All panels of a
column share the same axes, so rows can be compared directly.

Gates that share a parent population and channels, such as the four
quadrants of a quadrant gate, are drawn in one panel.

## Examples

``` r
if (FALSE) { # \dontrun{
plot_gating_scheme(workspace)
plot_gating_scheme(workspace, population = "Tregs", ncol = 3)
plot_gating_scheme(workspace, population = "Tregs", rows = condition)
plot_gating_scheme(workspace, population = "Tregs",
                   steps = c("CD3+", "CD4+Foxp3+"), rows = sample)
workspace |>
  dplyr::filter(sample == "donor_3") |>
  plot_gating_scheme()
} # }
```
