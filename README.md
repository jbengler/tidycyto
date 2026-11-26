
<!-- README.md is generated from README.Rmd. Please edit that file -->

# tidycyto

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

The goal of tidycyto is to make flow cytometry analysis tidy. It is a
sibling of [tidyplots](https://github.com/jbengler/tidyplots) and
[tidymontage](https://github.com/jbengler/tidymontage): FCS files are
read into a tibble with one row per sample, experimental metadata are
added with dplyr, and FACS plots on biexponential scales are tidyplots,
adjusted with the tidyplots verbs and ready to be combined with other
plots in [tidylayouts](https://github.com/jbengler/tidylayouts).

## Installation

You can install the development version of tidycyto from
[GitHub](https://github.com/jbengler/tidycyto) with:

``` r
# install.packages("pak")
pak::pak("jbengler/tidycyto")
```

tidycyto is experimental: functions and arguments may still change.

### What works today, and what is next

tidycyto currently reads FCS files, compensates them and draws FACS
plots. Next up is **gating**: polygon, rectangle, interval and quadrant
gates drawn interactively in a Shiny gadget, combined into gating
schemes that define cell types, with frequencies and MFIs returned as
long tibbles ready for tidyplots.

## Getting started

The examples below use 12 FCS files from a Foxp3 regulatory T cell panel
(lymph node cells, BD LSRII) in `demo_files/`. They are not part of the
package, so run the examples from a local checkout that has the folder.

``` r
library(tidycyto)
library(dplyr)

samples <- read_fcs("demo_files", keywords = "TUBE NAME")
samples
#> # A tibble: 12 x 8
#>    sample                         events n_events n_channels cytometer date       tube_name filepath
#>    <chr>                        <events>    <int>      <int> <chr>     <date>     <chr>     <chr>   
#>  1 Exp002-iLN-Foxp3_iLN-C0~ 141,722 x 14   141722         14 LSRII     2017-11-10 iLN-C01   demo_fi~
#>  2 Exp002-iLN-Foxp3_iLN-C0~  86,268 x 14    86268         14 LSRII     2017-11-10 iLN-C02   demo_fi~
#>  3 Exp002-iLN-Foxp3_iLN-C0~  60,381 x 14    60381         14 LSRII     2017-11-10 iLN-C03   demo_fi~
#>  4 Exp002-iLN-Foxp3_iLN-C0~  83,091 x 14    83091         14 LSRII     2017-11-10 iLN-C04   demo_fi~
#>  5 Exp002-iLN-Foxp3_iLN-C0~  78,343 x 14    78343         14 LSRII     2017-11-10 iLN-C05   demo_fi~
#>  6 Exp002-iLN-Foxp3_iLN-C0~  68,814 x 14    68814         14 LSRII     2017-11-10 iLN-C06   demo_fi~
#>  7 Exp002-iLN-Foxp3_iLN-M0~  82,548 x 14    82548         14 LSRII     2017-11-10 iLN-M01   demo_fi~
#>  8 Exp002-iLN-Foxp3_iLN-M0~  91,606 x 14    91606         14 LSRII     2017-11-10 iLN-M02   demo_fi~
#>  9 Exp002-iLN-Foxp3_iLN-M0~  86,947 x 14    86947         14 LSRII     2017-11-10 iLN-M03   demo_fi~
#> 10 Exp002-iLN-Foxp3_iLN-M0~  70,610 x 14    70610         14 LSRII     2017-11-10 iLN-M04   demo_fi~
#> 11 Exp002-iLN-Foxp3_iLN-M0~  70,027 x 14    70027         14 LSRII     2017-11-10 iLN-M05   demo_fi~
#> 12 Exp002-iLN-Foxp3_iLN-M0~  75,284 x 14    75284         14 LSRII     2017-11-10 iLN-M06   demo_fi~
```

## The data model

### One row per sample

`read_fcs()` takes files or directories and returns one row per FCS
file. The `events` column holds lazy references to the single-cell data:
here `141,722 × 14` means 141,722 events in 14 channels. No events are
read at this point. They are read when a plot or analysis needs them,
and then cached for the session.

### Channels and markers

Every channel has a detector name (`$PnN`, such as `PE-Cy7-A`) and
usually a marker (`$PnS`, such as `CD4`). tidycyto addresses channels by
`name`: the marker if there is one, otherwise the detector, made
syntactic (`FSC-A` becomes `FSC_A`). Markers and detector names work
too.

``` r
samples |>
  filter(row_number() == 1) |>
  get_channels()
#> # A tibble: 14 x 8
#>    sample                       index name  marker detector          type          range compensated
#>    <chr>                        <int> <chr> <chr>  <chr>             <chr>         <dbl> <lgl>      
#>  1 Exp002-iLN-Foxp3_iLN-C01_004     1 FSC_A <NA>   FSC-A             scatter      262144 FALSE      
#>  2 Exp002-iLN-Foxp3_iLN-C01_004     2 FSC_H <NA>   FSC-H             scatter      262144 FALSE      
#>  3 Exp002-iLN-Foxp3_iLN-C01_004     3 FSC_W <NA>   FSC-W             scatter      262144 FALSE      
#>  4 Exp002-iLN-Foxp3_iLN-C01_004     4 SSC_A <NA>   SSC-A             scatter      262144 FALSE      
#>  5 Exp002-iLN-Foxp3_iLN-C01_004     5 SSC_H <NA>   SSC-H             scatter      262144 FALSE      
#>  6 Exp002-iLN-Foxp3_iLN-C01_004     6 SSC_W <NA>   SSC-W             scatter      262144 FALSE      
#>  7 Exp002-iLN-Foxp3_iLN-C01_004     7 CD25  CD25   Alexa Fluor 488-A fluorescence 262144 TRUE       
#>  8 Exp002-iLN-Foxp3_iLN-C01_004     8 PE_A  <NA>   PE-A              fluorescence 262144 TRUE       
#>  9 Exp002-iLN-Foxp3_iLN-C01_004     9 CD4   CD4    PE-Cy7-A          fluorescence 262144 TRUE       
#> 10 Exp002-iLN-Foxp3_iLN-C01_004    10 Foxp3 Foxp3  Pacific Blue-A    fluorescence 262144 TRUE       
#> 11 Exp002-iLN-Foxp3_iLN-C01_004    11 CD3   CD3    BV605-A           fluorescence 262144 TRUE       
#> 12 Exp002-iLN-Foxp3_iLN-C01_004    12 Ctla4 Ctla4  APC-A             fluorescence 262144 TRUE       
#> 13 Exp002-iLN-Foxp3_iLN-C01_004    13 dead  dead   APC-Cy7-A         fluorescence 262144 TRUE       
#> 14 Exp002-iLN-Foxp3_iLN-C01_004    14 Time  <NA>   Time              time         262144 FALSE
```

### Describe the experiment with `mutate()` and joins

Groups, donors or time points are ordinary columns. Here the group (`C`
or `M`) and the replicate are taken from the tube name; for real
experiments, joining a sample sheet with `left_join()` works just as
well.

``` r
samples <- samples |>
  mutate(
    group = substr(tube_name, 5, 5),
    replicate = as.integer(substr(tube_name, 6, 7))
  )

samples |>
  select(sample, tube_name, group, replicate, n_events)
#> # A tibble: 12 x 5
#>    sample                       tube_name group replicate n_events
#>    <chr>                        <chr>     <chr>     <int>    <int>
#>  1 Exp002-iLN-Foxp3_iLN-C01_004 iLN-C01   C             1   141722
#>  2 Exp002-iLN-Foxp3_iLN-C02_003 iLN-C02   C             2    86268
#>  3 Exp002-iLN-Foxp3_iLN-C03_005 iLN-C03   C             3    60381
#>  4 Exp002-iLN-Foxp3_iLN-C04_006 iLN-C04   C             4    83091
#>  5 Exp002-iLN-Foxp3_iLN-C05_007 iLN-C05   C             5    78343
#>  6 Exp002-iLN-Foxp3_iLN-C06_008 iLN-C06   C             6    68814
#>  7 Exp002-iLN-Foxp3_iLN-M01_018 iLN-M01   M             1    82548
#>  8 Exp002-iLN-Foxp3_iLN-M02_019 iLN-M02   M             2    91606
#>  9 Exp002-iLN-Foxp3_iLN-M03_020 iLN-M03   M             3    86947
#> 10 Exp002-iLN-Foxp3_iLN-M04_021 iLN-M04   M             4    70610
#> 11 Exp002-iLN-Foxp3_iLN-M05_022 iLN-M05   M             5    70027
#> 12 Exp002-iLN-Foxp3_iLN-M06_023 iLN-M06   M             6    75284
```

## FACS plots

### Pseudocolor plots

`plot_cells()` draws one panel per sample. Events are binned on the
display scale and coloured by local density, as in FlowJo. Each panel is
a single raster image, so plots of millions of events stay small and
fast, also as PDF.

Fluorescence channels are shown on a logicle (biexponential) scale. Its
linear region around zero is estimated from the data, so compensated
events below zero are displayed instead of piling up on the axis.

``` r
samples |>
  filter(replicate == 1) |>
  plot_cells(CD4, Foxp3)
```

![](man/figures/README-pseudocolor-1.png)<!-- -->

Scatter and time channels are linear:

``` r
samples |>
  filter(tube_name == "iLN-C01") |>
  plot_cells(FSC_A, SSC_A)
```

![](man/figures/README-scatter-1.png)<!-- -->

### Histograms

With only `x`, `plot_cells()` draws a histogram scaled to the mode:

``` r
samples |>
  filter(replicate == 1) |>
  plot_cells(CD25)
```

![](man/figures/README-histogram-1.png)<!-- -->

### Adjust with tidyplots verbs

`plot_cells()` returns a tidyplot, and `library(tidycyto)` attaches
tidyplots, so plots are adjusted with the tidyplots verbs:
`adjust_size()`, `adjust_font()`, `adjust_x_axis_title()`,
`split_plot()`, `save_plot()` and all the others.

The axis transforms carry their own decade breaks and labels, so they
survive any axis adjustment. `decades()` trims a biexponential axis to
the decades that hold data, here from -10^3 to 10^5 on the x axis and
from -10^2 to 10^5 on the y axis. Only the limits change, not the
transform, so events (and, later, gates) stay where they are:

``` r
samples |>
  filter(replicate == 1) |>
  plot_cells(CD4, Foxp3) |>
  adjust_x_axis(limits = decades(3, 5)) |>
  adjust_y_axis(limits = decades(2, 5))
```

![](man/figures/README-decades-1.png)<!-- -->

The same trimming is available directly as
`plot_cells(x_decades = c(3, 5))`.

`split_plot()` arranges panels by any metadata column. Samples sharing a
panel are pooled, so here every panel shows all events of one group:

``` r
samples |>
  plot_cells(CD4, Foxp3) |>
  split_plot(by = group)
```

![](man/figures/README-split-1.png)<!-- -->

Transforms are chosen per axis, as `"logicle"`, `"arcsinh"`, `"linear"`
or a transform object with fixed parameters, in `plot_cells()` or later
with `adjust_x_axis(transform = )`:

``` r
samples |>
  filter(replicate == 1) |>
  plot_cells(CD4, Foxp3, colors = c("grey85", "grey40", "black")) |>
  adjust_y_axis(transform = transform_logicle(w = 1)) |>
  adjust_x_axis_title("CD4 PE-Cy7") |>
  adjust_y_axis_title("Foxp3 Pacific Blue")
```

![](man/figures/README-verbs-1.png)<!-- -->

### Size, layouts and saving

Like every tidyplot, FACS plots have a fixed panel size in mm, set with
`adjust_size()`, so they line up with other tidyplots in a
[tidylayouts](https://github.com/jbengler/tidylayouts) figure, and
`save_plot()` saves them at their exact size:

``` r
library(tidylayouts)

p1 <- samples |> filter(tube_name == "iLN-C01") |> plot_cells(FSC_A, SSC_A) |> adjust_size(30, 30)
p2 <- samples |> filter(tube_name == "iLN-C01") |> plot_cells(CD4, Foxp3) |> adjust_size(30, 30)

new_row(p1, p2)

save_plot(p2, "cd4_foxp3.pdf")
```

## Single-cell data

`get_cells()` reads events into one wide tibble with the sample metadata
and one column per requested channel, compensated and on the linear
scale. Use `max_events` to keep it small: events are thinned evenly over
the acquisition, which is reproducible without a random seed.

``` r
events <- samples |>
  get_cells(CD4, Foxp3, CD25, max_events = 5000)
events
#> # A tibble: 60,000 x 12
#>    sample   n_events n_channels cytometer date       tube_name filepath group replicate    CD4 Foxp3
#>    <chr>       <int>      <int> <chr>     <date>     <chr>     <chr>    <chr>     <int>  <dbl> <dbl>
#>  1 Exp002-~   141722         14 LSRII     2017-11-10 iLN-C01   demo_fi~ C             1 9.85e2  860.
#>  2 Exp002-~   141722         14 LSRII     2017-11-10 iLN-C01   demo_fi~ C             1 5.08e1  386.
#>  3 Exp002-~   141722         14 LSRII     2017-11-10 iLN-C01   demo_fi~ C             1 5.43e2  282.
#>  4 Exp002-~   141722         14 LSRII     2017-11-10 iLN-C01   demo_fi~ C             1 4.91e2  117.
#>  5 Exp002-~   141722         14 LSRII     2017-11-10 iLN-C01   demo_fi~ C             1 1.38e4  450.
#>  6 Exp002-~   141722         14 LSRII     2017-11-10 iLN-C01   demo_fi~ C             1 1.82e4  397.
#>  7 Exp002-~   141722         14 LSRII     2017-11-10 iLN-C01   demo_fi~ C             1 3.92e2  121.
#>  8 Exp002-~   141722         14 LSRII     2017-11-10 iLN-C01   demo_fi~ C             1 1.77e4  330.
#>  9 Exp002-~   141722         14 LSRII     2017-11-10 iLN-C01   demo_fi~ C             1 2.80e2  257.
#> 10 Exp002-~   141722         14 LSRII     2017-11-10 iLN-C01   demo_fi~ C             1 4.84e0  225.
#> # i 59,990 more rows
#> # i 1 more variable: CD25 <dbl>
```

From here, dplyr summarises and tidyplots plots. Until gating arrives, a
simple threshold stands in for a gate:

``` r
events |>
  filter(CD4 > 5000) |>
  summarise(foxp3_pos = 100 * mean(Foxp3 > 700), .by = c(sample, group)) |>
  tidyplot(x = group, y = foxp3_pos, color = group) |>
  add_mean_bar(alpha = 0.4) |>
  add_data_points_beeswarm() |>
  adjust_y_axis_title("Foxp3+ of CD4+ (%)") |>
  remove_legend()
```

![](man/figures/README-summary-1.png)<!-- -->

## Compensation

If an FCS file contains a spillover matrix, events are compensated with
it. `get_spillover()` shows the matrix in use, and
`adjust_compensation()` replaces it with your own matrix, restores the
one from the file (`"file"`), or turns compensation off (`FALSE`).

``` r
get_spillover(samples, sample = 1)
samples |> adjust_compensation(my_spillover_matrix)
samples |> adjust_compensation(FALSE)
```

Spectral data must be unmixed before export; tidycyto reads unmixed FCS
files like any other.

## Supported files

tidycyto has its own FCS reader, without Bioconductor dependencies. It
reads FCS 3.0, 3.1 and 3.2 files in list mode with float, double or
integer data in either byte order, which covers the files written by
current acquisition software. FCS 2.0 files are not supported; re-export
them as FCS 3.x.
