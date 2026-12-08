# Get population frequencies

Counts the events of each population in each sample and returns a long
tibble, one row per sample and population, ready for tidyplots.

## Usage

``` r
get_frequencies(data, populations = NULL, of = NULL)
```

## Arguments

- data:

  Data from
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md).

- populations:

  Populations (see
  [`add_population()`](https://jbengler.github.io/tidycyto/reference/add_population.md))
  or paths of gates such as `"Cells > Live > CD3+"`. `NULL` returns all
  populations of the data.

- of:

  A population to also report frequencies of, for example
  `"Cells > Live"` for "% of live cells". It must be a step on the path
  of each population, otherwise the frequency is `NA`.

## Value

A tibble with the sample metadata and the columns:

- `population`: name of the population, or the path if not named.

- `path`: the path through gates.

- `parent`: the path of the parent population (`"All events"` for the
  first step).

- `count`, `parent_count`, `total_count`: events in the population, its
  parent and the sample.

- `percent_of_parent`, `percent_of_total`: frequencies in percent.

- with `of`: `reference`, `reference_count` and `percent_of_reference`.

## Examples

``` r
if (FALSE) { # \dontrun{
get_frequencies(workspace)
get_frequencies(workspace, "Tregs", of = "Cells > Live")
} # }
```
