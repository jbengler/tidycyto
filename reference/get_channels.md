# Channels of samples

Lists the channels of each sample. Channels are addressed by `name` in
tidycyto functions such as
[`plot_events()`](https://jbengler.github.io/tidycyto/reference/plot_events.md):
the marker (`$PnS`) if there is one, otherwise the detector (`$PnN`),
made syntactic (`FSC-A` becomes `FSC_A`). Markers and detector names are
accepted too.

## Usage

``` r
get_channels(data)
```

## Arguments

- data:

  A tibble of samples from
  [`read_fcs()`](https://jbengler.github.io/tidycyto/reference/read_fcs.md).

## Value

A tibble with one row per sample and channel and the columns `sample`,
`index`, `name`, `marker`, `detector`, `type` (`"scatter"`,
`"fluorescence"` or `"time"`), `range` and `compensated` (whether the
detector has spillover from or into another detector: in the data's
matrix, or for plain samples in the file's).

## Examples

``` r
if (FALSE) { # \dontrun{
read_fcs("path/to/fcs_files") |> get_channels()
} # }
```
