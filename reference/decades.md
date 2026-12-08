# Axis limits in decades

Limits for a biexponential axis, from `-10^neg` to `10^pos`, to trim
white space: `adjust_x_axis(limits = decades(2, 5))`. Only the limits
change, not the transform, so events (and gates) stay where they are.

## Usage

``` r
decades(neg, pos)
```

## Arguments

- neg:

  Negative decades: the axis starts at `-10^neg`. `0` starts it at zero.

- pos:

  Positive decades: the axis ends at `10^pos`.

## Value

A numeric vector of length 2.

## Examples

``` r
decades(2, 5)
#> [1]   -100 100000
decades(0, 4)
#> [1]     0 10000
```
