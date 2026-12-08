# Get median fluorescence intensities

Summarises markers within each population and sample and returns a long
tibble, one row per sample, population and marker, ready for tidyplots.
Values are compensated and on the linear scale.

## Usage

``` r
get_mfi(data, ..., populations = NULL, statistic = c("median", "mean"))
```

## Arguments

- data:

  Data from
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md).

- ...:

  Markers (channels) to summarise, as names or strings (see
  [`get_channels()`](https://jbengler.github.io/tidycyto/reference/get_channels.md)).
  Leave empty for all channels.

- populations:

  Populations (see
  [`add_population()`](https://jbengler.github.io/tidycyto/reference/add_population.md))
  or paths of gates such as `"Cells > Live > CD3+"`. `NULL` returns all
  populations of the data.

- statistic:

  `"median"` (the usual MFI) or `"mean"`.

## Value

A tibble with the sample metadata and the columns `population`, `path`,
`marker`, `statistic`, `value` and `count` (events the value is based
on; `value` is `NA` if there are none).

## Examples

``` r
if (FALSE) { # \dontrun{
get_mfi(workspace, CD25, Ctla4, populations = c("Tregs", "Tconv"))

# all channels
get_mfi(workspace, populations = "Tregs")
} # }
```
