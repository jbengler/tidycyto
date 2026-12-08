# Test if an object is an events vector

Events vectors are the `events` column of
[`read_fcs()`](https://jbengler.github.io/tidycyto/reference/read_fcs.md).
Each element is a lazy reference to the event data of one FCS file.
Values are only read when needed, for example by
[`plot_events()`](https://jbengler.github.io/tidycyto/reference/plot_events.md)
or
[`get_events()`](https://jbengler.github.io/tidycyto/reference/get_events.md),
and then cached for the session.

## Usage

``` r
is_events(x)
```

## Arguments

- x:

  An object.

## Value

`TRUE` if `x` is an events vector, otherwise `FALSE`.
