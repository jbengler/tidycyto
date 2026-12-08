# Estimate logicle parameters

Estimates the width of the linear region `w` from the negative events of
a channel, following Parks et al. (2006): the 5th percentile of the
negative values sets how much room the negative spread needs.

## Usage

``` r
estimate_logicle(x, t = 262144, m = 4.5)
```

## Arguments

- x:

  Numeric vector of compensated values of one channel.

- t:

  Top of scale: the largest data value, usually the channel range (for
  example 262144 for BD instruments).

- m:

  Total width of the display in decades.

## Value

The estimated `w`.

## Examples

``` r
x <- c(rnorm(1000, 0, 50), rlnorm(1000, 8, 1))
estimate_logicle(x)
#> [1] 0.534
```
