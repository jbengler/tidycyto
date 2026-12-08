# Compute a spillover matrix from single-stain controls

Computes a spillover matrix from single-stained controls (cells or
beads), to use with
[`adjust_compensation()`](https://jbengler.github.io/tidycyto/reference/adjust_compensation.md).
Every control is stained with one fluorochrome; its spill into another
detector is the rise in that detector, relative to the rise in its own
(primary) detector, between its negative and positive events:

## Usage

``` r
compute_spillover(
  controls,
  primary = NULL,
  negative = NULL,
  positive = 0.05,
  population = NULL,
  data = NULL
)
```

## Arguments

- controls:

  A tibble of single-stain controls from
  [`read_fcs()`](https://jbengler.github.io/tidycyto/reference/read_fcs.md),
  one row per control, optionally with an unstained control.

- primary:

  Named character vector: control (sample name) = its primary detector
  (or channel name), for controls the automatic choice gets wrong.

- negative:

  `NULL` (automatic), the sample name of an unstained control, or
  `"internal"` to use each control's own dimmest events.

- positive:

  Fraction of the brightest events (in the primary detector) taken as
  positive.

- population:

  Optionally, a population to restrict all controls to, such as a
  scatter gate on beads or lymphocytes: from the gates of `data`, or,
  without `data`, of `controls` (made data with
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md)).

- data:

  Data from
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md)
  with the gates `population` uses.

## Value

A spillover matrix with detector names, for
[`adjust_compensation()`](https://jbengler.github.io/tidycyto/reference/adjust_compensation.md),
rounded to four significant digits. Its attribute `"controls"` describes
what was used: per control the primary detector, the numbers of positive
and negative events, and the separation between them (in standard
deviations of the negative population; at least 5 are required).

## Details

`spill[i, j] = (median_pos[j] - median_neg[j]) / (median_pos[i] - median_neg[i])`

where `i` is the control's primary detector, using uncompensated events.
This is the classic method (as in flowCore's `spillover()`).

- **Primary detector** of each control: named in `primary`, otherwise
  found in the control's name or Diva tube name ("FITC Stained Control"
  names `FITC-A`; the longest match wins, so "PE-Cy7" beats "PE"),
  otherwise the detector in which the control is brightest compared with
  the other controls.

- **Positive events**: the brightest `positive` fraction in the primary
  detector.

- **Negative events**: an unstained control (named in `negative`, or
  found by a name containing "unstained"), otherwise each control's own
  dimmest quarter in its primary detector (an internal negative).

Controls must be recorded with the same settings as the samples, be at
least as bright, and use the same fluorochrome lots (tandem dyes differ
between lots). A control without a clear positive population is
reported. Judge the result with
[`plot_compensation()`](https://jbengler.github.io/tidycyto/reference/plot_compensation.md).

## Examples

``` r
if (FALSE) { # \dontrun{
controls <- read_fcs("controls")
m <- compute_spillover(controls)
attr(m, "controls")
workspace <- workspace |> adjust_compensation(m)
plot_compensation(samples)
} # }
```
