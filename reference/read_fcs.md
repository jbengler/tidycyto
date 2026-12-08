# Read FCS files

`read_fcs()` reads the metadata of flow cytometry standard (FCS) files
and returns a tibble with one row per sample. The event data stay on
disk: the `events` column holds lazy references that are read when
needed, for example by
[`plot_events()`](https://jbengler.github.io/tidycyto/reference/plot_events.md)
or
[`get_events()`](https://jbengler.github.io/tidycyto/reference/get_events.md).

## Usage

``` r
read_fcs(paths, keywords = NULL)
```

## Arguments

- paths:

  A character vector of paths to FCS files or to directories containing
  them.

- keywords:

  Additional FCS keywords to add as character columns, for example
  `c("TUBE NAME", "EXPERIMENT NAME")`. Matched case-insensitively;
  column names are made syntactic (`TUBE NAME` becomes `tube_name`).

## Value

A cytometry tibble (see
[`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md))
with one row per file and the columns:

- `sample`: file name without extension.

- `events`: the event data, a lazy events vector (see
  [`is_events()`](https://jbengler.github.io/tidycyto/reference/is_events.md)).

- `n_events`, `n_channels`: number of events and channels.

- `cytometer`, `date`: instrument (`$CYT`) and acquisition date
  (`$DATE`).

- any columns requested with `keywords`.

- `filepath`: path of the file.

## Details

Because the result is a tibble, sample metadata are added with dplyr,
for example by parsing `sample` with
[`tidyr::separate_wider_delim()`](https://tidyr.tidyverse.org/reference/separate_wider_delim.html)
or joining a sample sheet with
[`dplyr::left_join()`](https://dplyr.tidyverse.org/reference/mutate-joins.html).
Use
[`get_channels()`](https://jbengler.github.io/tidycyto/reference/get_channels.md)
to see the channels and markers of each sample.

A spillover matrix stored in a file (keyword `$SPILLOVER`, `SPILL` or
`SPILLOVER`) is read with it. Plain samples are compensated with each
file's own matrix.
[`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md)
makes them the data of an analysis, which starts from the files' matrix
and holds one for all samples (see
[`adjust_compensation()`](https://jbengler.github.io/tidycyto/reference/adjust_compensation.md)).

FCS 3.0, 3.1 and 3.2 files in list mode are supported, with float,
double or integer data. Spectral data must be unmixed before export.

## Examples

``` r
if (FALSE) { # \dontrun{
samples <- read_fcs("path/to/fcs_files")
samples
get_channels(samples)
} # }
```
