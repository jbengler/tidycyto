# Logicle and arcsinh transforms

Biexponential transforms for fluorescence data: linear around zero, so
compensated negative values are displayed, and logarithmic for large
values. The transform objects carry their own decade breaks, minor ticks
and labels, so they work with any tidyplots axis verb:
`adjust_x_axis(transform = transform_logicle(w = 1))`.

## Usage

``` r
transform_logicle(t = 262144, w = 0.5, m = 4.5, a = 0)

transform_arcsinh(cofactor = 150, t = 262144)

transform_linear(t = 262144)
```

## Arguments

- t:

  Top of scale: the largest data value, usually the channel range (for
  example 262144 for BD instruments).

- w:

  Width of the linear region around zero, in decades. Larger values
  compress the negative and low events into a wider linear region. See
  [`estimate_logicle()`](https://jbengler.github.io/tidycyto/reference/estimate_logicle.md).

- m:

  Total width of the display in decades.

- a:

  Additional negative decades.

- cofactor:

  Value divided by before
  [`asinh()`](https://rdrr.io/r/base/Hyperbolic.html); the scale is
  roughly linear below the cofactor.

## Value

A transformation object (see
[`scales::new_transform()`](https://scales.r-lib.org/reference/new_transform.html))
with the parameters in `$params`.

## Details

- `transform_logicle()` is the logicle transform of Parks, Roederer and
  Moore (2006), as implemented in FlowJo and FACSDiva ("biexponential").

- `transform_arcsinh()` is `asinh(x / cofactor)`, common in mass and
  spectral cytometry.

- `transform_linear()` leaves values as they are (scatter and time
  channels); `t` is the top of its scale.

## References

Parks DR, Roederer M, Moore WA (2006). A new "Logicle" display method
avoids deceptive effects of logarithmic scaling for low signals and
compensated data. *Cytometry A* 69(6):541-551.

Moore WA, Parks DR (2012). Update for the logicle data scale including
operational code implementations. *Cytometry A* 81(4):273-277.

## Examples

``` r
tr <- transform_logicle(w = 0.5)
tr$transform(c(-100, 0, 100, 1e4, 262144))
#> [1] 0.009041135 0.111111111 0.213181088 0.683832657 1.000000000
```
