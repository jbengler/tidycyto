# Add, adjust and remove gates

- `add_gate()` adds a gate. Quadrant gates add four gates.

- `adjust_gate()` changes the shape of a gate, for all samples or, with
  `sample`, only for some. Per-sample shapes cover samples that need a
  nudged gate, for example after a shift between batches.

- `remove_gate()` removes a gate that no population uses.

## Usage

``` r
add_gate(x, name = NULL, gate)

adjust_gate(x, name, gate, sample = NULL)

remove_gate(x, name)
```

## Arguments

- x:

  Data from
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md).

- name:

  Gate name. For quadrant gates, `NULL` (names from
  [`gate_quadrant()`](https://jbengler.github.io/tidycyto/reference/gates.md))
  or four names. For `adjust_gate()` on a quadrant gate, the name of any
  of its four gates; all four move together.

- gate:

  A gate from
  [`gate_polygon()`](https://jbengler.github.io/tidycyto/reference/gates.md),
  [`gate_rectangle()`](https://jbengler.github.io/tidycyto/reference/gates.md),
  [`gate_interval()`](https://jbengler.github.io/tidycyto/reference/gates.md)
  or
  [`gate_quadrant()`](https://jbengler.github.io/tidycyto/reference/gates.md).
  For `adjust_gate()`, a gate of the same type and channels.

- sample:

  Sample names (values of the `sample` column of
  [`read_fcs()`](https://jbengler.github.io/tidycyto/reference/read_fcs.md))
  to adjust the gate for. `NULL` changes the default shape.

## Value

`x`, updated.

## Examples

``` r
if (FALSE) { # \dontrun{
workspace <-
  cyto_data(fcs) |>
  add_gate("CD4+", gate_interval(CD4, min = 3000)) |>
  adjust_gate("CD4+", gate_interval(CD4, min = 4000), sample = "donor_7")
} # }
```
