# Compensation of the data

The data holds one spillover matrix, and every sample is compensated
with it whenever events are read: in
[`plot_events()`](https://jbengler.github.io/tidycyto/reference/plot_events.md),
[`get_frequencies()`](https://jbengler.github.io/tidycyto/reference/get_frequencies.md),
[`get_mfi()`](https://jbengler.github.io/tidycyto/reference/get_mfi.md),
[`get_events()`](https://jbengler.github.io/tidycyto/reference/get_events.md)
and
[`cyto_gadget()`](https://jbengler.github.io/tidycyto/reference/cyto_gadget.md).
[`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md)
starts from the matrix stored in the FCS files, unless told otherwise.
Plain samples from
[`read_fcs()`](https://jbengler.github.io/tidycyto/reference/read_fcs.md)
are compensated with each file's own matrix.

## Usage

``` r
adjust_compensation(x, spillover)

adjust_spillover(x, from, to, value)

get_spillover(x)

get_file_spillover(data, sample = 1)
```

## Arguments

- x:

  Data from
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md).

- spillover:

  One of:

  - `"files"`: the matrix stored in the FCS files (they must agree);

  - a sample name, for the matrix stored in that sample's FCS file;

  - `"none"`: no compensation;

  - a square spillover matrix with detector names as column names.

- from, to:

  Detectors, or channel names (`CD4`): the dye's own detector and the
  one it spills into.

- value:

  The new spillover value, as a fraction (0.12 for 12%); 0 for no
  spillover.

- data:

  A tibble of samples from
  [`read_fcs()`](https://jbengler.github.io/tidycyto/reference/read_fcs.md).

- sample:

  A row number or a value of `data$sample`.

## Value

`adjust_compensation()` and `adjust_spillover()` return `x` updated.
`get_spillover()` returns the matrix over the detectors with spillover
values, `get_file_spillover()` the matrix stored in the file; both
`NULL` without compensation.

## Details

The matrix is keyed by detector (`"FITC-A"`, `"PE-A"`), as in the FCS
`$SPILLOVER` keyword: row `i`, column `j` is the fraction of the signal
of the dye of detector `i` that spills into detector `j`, so the
diagonal is 1. Only the values that matter are kept: those that are not
0, off the diagonal. Every other pair is 0. Events are compensated as
`raw %*% solve(spillover)`, over the detectors with spillover values.
Gates apply to compensated events, so changing the compensation changes
which events fall into existing gates.

- `adjust_compensation()` replaces the matrix, as
  `cyto_data(spillover = )` does.

- `adjust_spillover()` changes single values; a value of 0 removes one.

- `get_spillover()` returns the data's matrix, `get_file_spillover()`
  the matrix stored in a sample's FCS file.

The code
[`cyto_gadget()`](https://jbengler.github.io/tidycyto/reference/cyto_gadget.md)
prints records the matrix it started from in
[`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md)
(`spillover = "none"`, unless the files'), and every value that differs
from it as an `adjust_spillover()` call. To compute a matrix from
single-stain controls, see
[`compute_spillover()`](https://jbengler.github.io/tidycyto/reference/compute_spillover.md);
to judge it,
[`plot_compensation()`](https://jbengler.github.io/tidycyto/reference/plot_compensation.md);
to edit it interactively, the compensation tab of
[`cyto_gadget()`](https://jbengler.github.io/tidycyto/reference/cyto_gadget.md).

## Examples

``` r
if (FALSE) { # \dontrun{
get_spillover(workspace)
workspace <- workspace |> adjust_spillover(CD4, CD8, 0.12)
workspace <- workspace |> adjust_compensation("donor_3")
workspace <- workspace |> adjust_compensation("none")
} # }
```
