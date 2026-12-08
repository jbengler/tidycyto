# Get event data

Reads the events of all samples into one wide tibble with one row per
event: the sample metadata columns, followed by one column per requested
channel. Values are compensated (see
[`adjust_compensation()`](https://jbengler.github.io/tidycyto/reference/adjust_compensation.md))
and on the linear scale.

## Usage

``` r
get_events(data, ..., population = NULL, max_events = Inf)
```

## Arguments

- data:

  Data from
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md),
  or plain samples from
  [`read_fcs()`](https://jbengler.github.io/tidycyto/reference/read_fcs.md)
  (each compensated with its file's own matrix; no `population`).

- ...:

  Channels to return, as names or strings (see
  [`get_channels()`](https://jbengler.github.io/tidycyto/reference/get_channels.md)).
  If empty, all channels.

- population:

  Return only the events of `population`: a population name or a path of
  gates (see
  [`get_frequencies()`](https://jbengler.github.io/tidycyto/reference/get_frequencies.md)).

- max_events:

  Maximum number of events per sample (within `population`, if given).
  Larger samples are thinned to evenly spaced events, which is
  deterministic and keeps events from the whole acquisition.

## Value

A tibble.

## Examples

``` r
if (FALSE) { # \dontrun{
fcs |> get_events(CD4, CD8, max_events = 10000)
workspace |> get_events(CD25, Ctla4, population = "Tregs")
} # }
```
