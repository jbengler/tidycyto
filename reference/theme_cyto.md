# FACS plot theme

A tidyplots theme with a closed box around each panel, as in FlowJo.
[`plot_events()`](https://jbengler.github.io/tidycyto/reference/plot_events.md)
uses it by default; switch to the open axes of tidyplots with
[`theme_tidyplot()`](https://jbengler.github.io/tidyplots/reference/theme_tidyplot.html),
or back with `theme_cyto()`. `fontsize` also sets the size of the gate
labels.

## Usage

``` r
theme_cyto(plot, fontsize = 7)
```

## Arguments

- plot:

  A tidyplot, usually from
  [`plot_events()`](https://jbengler.github.io/tidycyto/reference/plot_events.md).

- fontsize:

  Font size in points.

## Value

The plot with the theme applied.

## Examples

``` r
if (FALSE) { # \dontrun{
plot_events(samples, CD4, Foxp3) |> theme_tidyplot()
plot_events(samples, CD4, Foxp3) |> theme_cyto(fontsize = 6)
} # }
```
