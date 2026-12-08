# Add and remove populations

A population is a path through gates, read from left to right: each gate
is applied to the events of the previous step.
`"Cells > Live > CD3+ > CD4+ > Foxp3+"` defines regulatory T cells. A
leading `!` negates a gate: `"Cells > Live > CD3+ > CD4+ > !Foxp3+"` are
conventional CD4 T cells.

## Usage

``` r
add_population(x, name, path)

remove_population(x, name)
```

## Arguments

- x:

  Data from
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md).

- name:

  Name of the population, for example `"Tregs"`.

- path:

  The path, as a single string with steps separated by `>`, or as a
  character vector of gate names.

## Value

`x`, updated.

## Details

Every step of a path is a population too, named by its path
(`"Cells > Live > CD3+"`), so the frequency of each population within
its parent is always defined. Populations that share the first steps of
their paths form the gating tree.

## Examples

``` r
if (FALSE) { # \dontrun{
workspace <-
  cyto_data(fcs) |>
  add_gate("CD4+", gate_interval(CD4, min = 3000)) |>
  add_gate("Foxp3+", gate_interval(Foxp3, min = 800)) |>
  add_population("Tregs", "CD4+ > Foxp3+") |>
  add_population("Tconv", "CD4+ > !Foxp3+")
} # }
```
