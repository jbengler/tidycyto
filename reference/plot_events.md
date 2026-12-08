# Plot events

`plot_events()` draws a classic flow cytometry plot of one or two
channels. With `x` and `y` it is a pseudocolor plot: events are binned
on the display scale and coloured by local density, drawn as a single
raster image per panel so that plots of millions of events stay small
and fast. With `x` only it is a histogram scaled to the mode (% of max).

## Usage

``` r
plot_events(
  data,
  x,
  y = NULL,
  population = NULL,
  color = NULL,
  gates = TRUE,
  labels = TRUE,
  gate_names = TRUE,
  x_transform = "auto",
  y_transform = "auto",
  x_decades = NULL,
  y_decades = NULL,
  max_events = Inf,
  bins = 256,
  smooth = 1,
  style = "viridis",
  colors = NULL
)
```

## Arguments

- data:

  Data from
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md),
  usually filtered to the samples you want to show: its gates are drawn,
  and its channel settings used for the axes. Plain samples from
  [`read_fcs()`](https://jbengler.github.io/tidycyto/reference/read_fcs.md)
  work too, for a quick look: each is compensated with its file's own
  matrix, axes are estimated from the events, and there are no gates.

- x, y:

  Channels to plot, as names or strings (see
  [`get_channels()`](https://jbengler.github.io/tidycyto/reference/get_channels.md)).
  Omit `y` for a histogram.

- population:

  The population to plot: a population name or a path of gates such as
  `"Cells > Live"` (see
  [`get_frequencies()`](https://jbengler.github.io/tidycyto/reference/get_frequencies.md)).
  `NULL` plots all events. Several populations are stacked, with their
  name in a `population` column for `color` or
  [`split_plot()`](https://jbengler.github.io/tidyplots/reference/split_plot.html);
  gates are then not drawn.

- color:

  A column to colour by, such as a condition, `sample` or `population`:
  one histogram curve per colour, scaled to its own mode, or, with
  `style = "contour"`, one set of contours per colour. Each colour's
  samples count equally. Gate labels are left out, as one percentage per
  panel would not match the colours. Adjust colours with
  [`adjust_colors()`](https://jbengler.github.io/tidyplots/reference/adjust_colors.html).

- gates:

  Which gates to draw: `TRUE` draws every gate that follows `population`
  in the gating tree and uses the plotted channels; `FALSE` draws none;
  gate names draw only these. Gates are orange-red lines on a
  semi-transparent white halo, so they stand out on dark and light parts
  of the plot alike.

- labels:

  Whether to label gates with the percentage of the plotted events
  inside them (percent of parent). Labels follow the panels: after
  `split_plot(by = group)` they show the mean percentage of each group's
  samples.

- gate_names:

  Whether to write the gate name with the percentage (above it).

- x_transform, y_transform:

  Axis transform: `"auto"` (the channel's transform in the data, see
  [`adjust_channel()`](https://jbengler.github.io/tidycyto/reference/adjust_channel.md),
  otherwise that of a drawn gate, otherwise logicle with `w` estimated
  from the data for fluorescence and linear for scatter and time),
  `"logicle"`, `"arcsinh"`, `"linear"`, or a transform object from
  [`transform_logicle()`](https://jbengler.github.io/tidycyto/reference/transform_logicle.md)
  or
  [`transform_arcsinh()`](https://jbengler.github.io/tidycyto/reference/transform_logicle.md).

- x_decades, y_decades:

  Trim a biexponential axis to `c(neg, pos)` decades: the axis runs from
  `-10^neg` to `10^pos`, see
  [`decades()`](https://jbengler.github.io/tidycyto/reference/decades.md).
  `neg = 0` starts the axis at zero; `NA` keeps the default end. `NULL`
  uses the channel's range in the data (see
  [`adjust_channel()`](https://jbengler.github.io/tidycyto/reference/adjust_channel.md)),
  or the full range.

- max_events:

  Maximum number of events per sample, see
  [`get_events()`](https://jbengler.github.io/tidycyto/reference/get_events.md).

- bins:

  Number of bins per axis.

- smooth:

  Standard deviation of the Gaussian smoothing of the density, in bins.

- style:

  How two-channel plots show the events:

  - `"viridis"` (default) and `"magma"`: pseudocolor density in
    perceptually uniform colours that also work for colour-vision
    deficiency and in greyscale.

  - `"greys"`: pseudocolor density from light grey to near-black.

  - `"contour"`: probability contours, each line enclosing a further 5%
    of the events, with the events outside the outermost line as dots.
    With `color`, contours per group.

  - `"flowjo"`: pseudocolor density in the familiar FlowJo colours.

- colors:

  Custom colours of the density gradient, from low to high density,
  instead of those of `style`.

## Value

A tidyplot.

## Details

The panel's strip names the sample, or says how many samples are pooled
("All samples (n = 12)");
[`split_plot()`](https://jbengler.github.io/tidyplots/reference/split_plot.html)
replaces it with the strips of the samples or groups shown. Metadata
columns used for
[`split_plot()`](https://jbengler.github.io/tidyplots/reference/split_plot.html)
or `color` show how many samples each value merges ("control (n = 5)").

All samples in `data` are pooled into one panel, and every sample counts
equally: each event is weighted by 1 / (events of its sample). Gate
labels are then the mean of the samples' percentages. Split the plot
with
[`split_plot()`](https://jbengler.github.io/tidyplots/reference/split_plot.html),
for example `split_plot(by = sample)` for one panel per sample or
`split_plot(by = condition)` for one pooled panel per condition; every
panel pools its own samples in the same way.

The result is a tidyplot, so it is adjusted with the tidyplots verbs:
[`adjust_size()`](https://jbengler.github.io/tidyplots/reference/adjust_size.html),
[`adjust_font()`](https://jbengler.github.io/tidyplots/reference/adjust_font.html),
[`adjust_x_axis()`](https://jbengler.github.io/tidyplots/reference/adjust_x_axis.html)
(also to change the transform or the limits, see
[`decades()`](https://jbengler.github.io/tidycyto/reference/decades.md)),
[`adjust_x_axis_title()`](https://jbengler.github.io/tidyplots/reference/adjust_title.html),
[`split_plot()`](https://jbengler.github.io/tidyplots/reference/split_plot.html),
[`save_plot()`](https://jbengler.github.io/tidyplots/reference/save_plot.html)
and so on. Every metadata column of `data` is available for
[`split_plot()`](https://jbengler.github.io/tidyplots/reference/split_plot.html).

## Examples

``` r
if (FALSE) { # \dontrun{
samples <- read_fcs("path/to/fcs_files")
plot_events(samples, FSC_A, SSC_A)
plot_events(samples, CD4, Foxp3, y_decades = c(2, 5))
plot_events(samples, CD25)

# Histogram overlays
plot_events(samples, CD25, population = "Tregs", color = group)
plot_events(samples, CD25, population = c("Tregs", "Tconv"),
           color = population)

plot_events(samples, CD4, Foxp3) |> split_plot(by = sample)
plot_events(samples, CD4, Foxp3) |>
  split_plot(by = group) |>
  adjust_size(30, 30)

# Gates following "Cells > Live" on CD4 vs Foxp3, with percentages
plot_events(samples, CD4, Foxp3, population = "Cells > Live")
} # }
```
