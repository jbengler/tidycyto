# Check that the gates fit the samples

Gates name channels and samples, which nothing ties to the samples until
gates are evaluated. `check_data()` checks them up front:

## Usage

``` r
check_data(data)
```

## Arguments

- data:

  Data from
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md).

## Value

`data`, invisibly, so it can be used in a pipe.

## Details

- every channel used by a gate exists in every sample (an error
  otherwise);

- gates adjusted for single samples (see
  [`adjust_gate()`](https://jbengler.github.io/tidycyto/reference/add_gate.md))
  name samples that exist in `data`. Adjustments for missing samples are
  not an error, as `data` may be a subset, but they are reported: after
  renaming files, an adjustment silently stops applying.

Analysis functions check channels themselves before reading events; call
`check_data()` on the full data after reading new files.

## Examples

``` r
if (FALSE) { # \dontrun{
workspace <- cyto_data(fcs) |> add_gate(...) |> check_data()
} # }
```
