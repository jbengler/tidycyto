# Gates

Gates describe a region in one or two channels. They are added to the
data with
[`add_gate()`](https://jbengler.github.io/tidycyto/reference/add_gate.md)
and combined into populations with
[`add_population()`](https://jbengler.github.io/tidycyto/reference/add_population.md).

## Usage

``` r
gate_polygon(x, y, vertices, x_transform = NULL, y_transform = NULL)

gate_rectangle(
  x,
  y,
  xmin = -Inf,
  xmax = Inf,
  ymin = -Inf,
  ymax = Inf,
  x_transform = NULL,
  y_transform = NULL
)

gate_interval(x, min = -Inf, max = Inf, x_transform = NULL)

gate_quadrant(
  x,
  y,
  center,
  names = NULL,
  x_transform = NULL,
  y_transform = NULL
)
```

## Arguments

- x, y:

  Channels, as names or strings (see
  [`get_channels()`](https://jbengler.github.io/tidycyto/reference/get_channels.md)).

- vertices:

  Polygon corners: a data frame or matrix with two columns (x and y),
  one row per corner, at least three.

- x_transform, y_transform:

  Transforms the gate was drawn in, from
  [`transform_logicle()`](https://jbengler.github.io/tidycyto/reference/transform_logicle.md)
  or
  [`transform_arcsinh()`](https://jbengler.github.io/tidycyto/reference/transform_logicle.md),
  or `"linear"`. `NULL` uses the channel transform of the data.

- xmin, xmax, ymin, ymax:

  Rectangle bounds. Infinite bounds are allowed.

- min, max:

  Interval bounds. Infinite bounds are allowed.

- center:

  Quadrant centre, `c(x, y)`.

- names:

  Names of the four quadrant gates, in the order upper right, upper
  left, lower left, lower right. Defaults to names built from the
  channels, such as `"CD4+CD8+"`.

## Value

A gate object.

## Details

- `gate_polygon()`: any polygon, the most common gate.

- `gate_rectangle()`: a rectangle; bounds may be infinite, so
  `gate_rectangle(CD4, CD8, xmin = 1000)` keeps everything right of
  1000.

- `gate_interval()`: a range of one channel, as on a histogram.

- `gate_quadrant()`: four gates around a centre point, one per quadrant.

Coordinates are given in linear data units, as in
[`get_events()`](https://jbengler.github.io/tidycyto/reference/get_events.md).
A gate is evaluated in the display space it was drawn in: a polygon is
straight-edged on the axis transforms given here, or, if `NULL`, on the
channel transforms of the data it is added to.

Which events are inside:

- polygon: by the even-odd rule, in the gate's display space; the edge
  from the last corner back to the first closes it.

- rectangle: `xmin <= x < xmax` and `ymin <= y < ymax`.

- interval: `min <= x < max`.

- quadrant: right of the centre if `x >= center[1]`, above it if
  `y >= center[2]`.

## Examples

``` r
gate_polygon(CD4, Foxp3, data.frame(
  x = c(5000, 60000, 60000, 5000),
  y = c(800, 800, 8000, 8000)
))
#> <polygon gate> CD4 × Foxp3, 4 vertices
gate_rectangle(FSC_A, SSC_A, xmin = 50000, xmax = 250000, ymax = 100000)
#> <rectangle gate> FSC_A × SSC_A, x 50,000..250,000, y -Inf..100,000
gate_interval(CD25, min = 2000)
#> <interval gate> CD25, 2,000..Inf
gate_quadrant(CD4, CD8, center = c(3000, 2000))
#> <quadrant gate> CD4 × CD8, centre (3,000, 2,000): CD4+CD8+, CD4-CD8+, CD4-CD8-, CD4+CD8-
```
