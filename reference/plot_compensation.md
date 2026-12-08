# Plot every channel against every other (N x N)

The usual way to judge a compensation: every compensated channel plotted
against every other, so over- or under-compensation shows as populations
that slant away from the axes. Rows are the y channel, columns the x
channel, and the diagonal shows each channel's histogram. Events are
compensated as everywhere else, with the data's spillover matrix (see
[`adjust_compensation()`](https://jbengler.github.io/tidycyto/reference/adjust_compensation.md));
all samples in `data` are pooled, each counting equally, so filter
`data` to look at one sample.

## Usage

``` r
plot_compensation(data, channels = NULL, size = 30, max_events = 5000, ...)
```

## Arguments

- data:

  Data from
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md),
  or plain samples from
  [`read_fcs()`](https://jbengler.github.io/tidycyto/reference/read_fcs.md)
  (each compensated with its file's own matrix).

- channels:

  Channels to show, as a character vector of names (see
  [`get_channels()`](https://jbengler.github.io/tidycyto/reference/get_channels.md)).
  `NULL` shows all fluorescence channels.

- size:

  Panel size in mm.

- max_events:

  Events per sample in each panel.

- ...:

  Passed on to
  [`plot_events()`](https://jbengler.github.io/tidycyto/reference/plot_events.md),
  for example `style` or `colors`.

## Value

A tidylayouts layout: print it to view it, save it with
[`tidylayouts::save_layout()`](https://jbengler.github.io/tidylayouts/reference/save_layout.html).
Requires the tidylayouts package.

## Details

The figure is reproducible from the data, so it can go into an analysis
script or a supplement to document the compensation.

## Examples

``` r
if (FALSE) { # \dontrun{
plot_compensation(workspace)
plot_compensation(workspace, channels = c("CD4", "CD8", "Foxp3"), size = 40)
workspace |> dplyr::filter(sample == "donor_3") |> plot_compensation()
} # }
```
