# Adjust a channel's axis

Every channel has one transform and one axis range for the whole
experiment, kept in the data:
[`plot_events()`](https://jbengler.github.io/tidycyto/reference/plot_events.md),
[`plot_gating_scheme()`](https://jbengler.github.io/tidycyto/reference/plot_gating_scheme.md)
and
[`cyto_gadget()`](https://jbengler.github.io/tidycyto/reference/cyto_gadget.md)
all use them, so a channel looks the same in every plot.

## Usage

``` r
adjust_channel(x, channel, transform = NULL, w = NULL, decades = NULL)
```

## Arguments

- x:

  Data from
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md).

- channel:

  The channel, as a name or string (see
  [`get_channels()`](https://jbengler.github.io/tidycyto/reference/get_channels.md)).

- transform:

  A transform from
  [`transform_logicle()`](https://jbengler.github.io/tidycyto/reference/transform_logicle.md)
  or
  [`transform_arcsinh()`](https://jbengler.github.io/tidycyto/reference/transform_logicle.md),
  or `"linear"`. `NULL` keeps the current one.

- w:

  Shorthand for a logicle transform with this width of the linear region
  around zero (see
  [`transform_logicle()`](https://jbengler.github.io/tidycyto/reference/transform_logicle.md)):
  the other parameters of a logicle transform stay, any other transform
  becomes logicle with default parameters. Not together with
  `transform`.

- decades:

  The axis range `c(neg, pos)` in decades, from `-10^neg` to `10^pos`,
  as in
  [`decades()`](https://jbengler.github.io/tidycyto/reference/decades.md);
  `NA` keeps the default end of the transform's display range, so
  `c(NA, NA)` resets it. `NULL` keeps the current range.

## Value

`x`, updated.

## Details

Changing a channel's transform changes how it is displayed, not which
events are inside a gate: every gate keeps the transform it was drawn
in, and its outline is drawn correctly on any axis.

## Examples

``` r
if (FALSE) { # \dontrun{
workspace <- cyto_data(fcs) |> adjust_channel(CD4, w = 0.8)
workspace <- workspace |>
  adjust_channel(CD4, transform = transform_logicle(w = 1), decades = c(2, 5))
} # }
```
