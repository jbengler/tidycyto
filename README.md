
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

tidycyto reads FCS files, compensates them, draws FACS plots, and gates
cell types with gates written in code, returning frequencies and MFIs as
long tibbles ready for tidyplots. Next up is a Shiny gadget to draw
gates interactively.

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

## Gating

### A gating is separate from the data

A gating holds all gates and all cell types of an analysis. It contains
no event data, so the same gating is applied to any set of samples, and
alternative gatings can be kept side by side and swapped.

Gates are geometry: a polygon, rectangle, interval or quadrant on one or
two channels, in linear data units. Cell types are paths through gates,
read from left to right; `!` negates a gate.

``` r
gating <- new_gating(samples) |>
  add_gate("Cells", gate_polygon(FSC_A, SSC_A, data.frame(
    x = c(6e4, 2.5e5, 2.5e5, 9e4, 6e4),
    y = c(1e4, 1e4, 9e4, 9e4, 5e4)
  ))) |>
  add_gate("Live", gate_interval(dead, max = 3000)) |>
  add_gate(gate = gate_quadrant(CD4, Foxp3, center = c(6000, 700))) |>
  add_population("Tregs", "Cells > Live > CD4+Foxp3+") |>
  add_population("Tconv", "Cells > Live > CD4+Foxp3-")

gating
#> <gating> 6 gates, 2 cell types, 14 channels
#> 
#> All events
#> \-Cells
#>   \-Live
#>     +-CD4+Foxp3+  [Tregs]
#>     \-CD4+Foxp3-  [Tconv]
#> 
#> Gates:
#>   Cells       polygon   FSC_A x SSC_A
#>   Live        interval  dead
#>   CD4+Foxp3+  quadrant  CD4 x Foxp3
#>   CD4-Foxp3+  quadrant  CD4 x Foxp3
#>   CD4-Foxp3-  quadrant  CD4 x Foxp3
#>   CD4+Foxp3-  quadrant  CD4 x Foxp3
```

`new_gating(samples)` fixes one transform per channel for the whole
experiment, estimated from all samples, so every plot of a channel has
the same axis. A gating is a list of four plain tibbles (`gates`,
`vertices`, `populations`, `channels`), saved as CSV files with
`write_gating()` and read back with `read_gating()`.
`adjust_gate(sample = )` nudges a gate for single samples.

### Frequencies and MFIs

``` r
freq <- get_frequencies(samples, gating, of = "Cells > Live")
freq |>
  select(sample, group, population, count, percent_of_parent, percent_of_reference)
#> # A tibble: 24 x 6
#>    sample                       group population count percent_of_parent percent_of_reference
#>    <chr>                        <chr> <chr>      <int>             <dbl>                <dbl>
#>  1 Exp002-iLN-Foxp3_iLN-C01_004 C     Tregs       4532              3.72                 3.72
#>  2 Exp002-iLN-Foxp3_iLN-C01_004 C     Tconv      40775             33.5                 33.5 
#>  3 Exp002-iLN-Foxp3_iLN-C02_003 C     Tregs       3164              4.13                 4.13
#>  4 Exp002-iLN-Foxp3_iLN-C02_003 C     Tconv      24914             32.5                 32.5 
#>  5 Exp002-iLN-Foxp3_iLN-C03_005 C     Tregs       3168              6.32                 6.32
#>  6 Exp002-iLN-Foxp3_iLN-C03_005 C     Tconv      18124             36.2                 36.2 
#>  7 Exp002-iLN-Foxp3_iLN-C04_006 C     Tregs       3189              4.51                 4.51
#>  8 Exp002-iLN-Foxp3_iLN-C04_006 C     Tconv      25068             35.5                 35.5 
#>  9 Exp002-iLN-Foxp3_iLN-C05_007 C     Tregs       3148              4.59                 4.59
#> 10 Exp002-iLN-Foxp3_iLN-C05_007 C     Tconv      19103             27.9                 27.9 
#> # i 14 more rows
```

``` r
freq |>
  tidyplot(x = group, y = percent_of_reference, color = group) |>
  add_mean_bar(alpha = 0.4) |>
  add_data_points_beeswarm() |>
  adjust_y_axis_title("% of live cells") |>
  split_plot(by = population) |>
  remove_legend()
```

![](man/figures/README-frequencies-plot-1.png)<!-- -->

``` r
get_mfi(samples, gating, CD25, Ctla4, populations = c("Tregs", "Tconv")) |>
  select(sample, population, marker, value, count)
#> # A tibble: 48 x 5
#>    sample                       population marker value count
#>    <chr>                        <chr>      <chr>  <dbl> <int>
#>  1 Exp002-iLN-Foxp3_iLN-C01_004 Tregs      CD25   7826.  4532
#>  2 Exp002-iLN-Foxp3_iLN-C01_004 Tregs      Ctla4  1015   4532
#>  3 Exp002-iLN-Foxp3_iLN-C01_004 Tconv      CD25    744. 40775
#>  4 Exp002-iLN-Foxp3_iLN-C01_004 Tconv      Ctla4   298  40775
#>  5 Exp002-iLN-Foxp3_iLN-C02_003 Tregs      CD25   8080.  3164
#>  6 Exp002-iLN-Foxp3_iLN-C02_003 Tregs      Ctla4   999   3164
#>  7 Exp002-iLN-Foxp3_iLN-C02_003 Tconv      CD25    653. 24914
#>  8 Exp002-iLN-Foxp3_iLN-C02_003 Tconv      Ctla4   284  24914
#>  9 Exp002-iLN-Foxp3_iLN-C03_005 Tregs      CD25   8207.  3168
#> 10 Exp002-iLN-Foxp3_iLN-C03_005 Tregs      Ctla4  1162.  3168
#> # i 38 more rows
```

`get_cells(..., gating = gating, population = "Tregs")` returns the
single events of a population.

### Gates in plots

With a gating, `plot_cells()` draws the gates that follow the plotted
population and use the plotted channels, labelled with the percentage of
the plotted events inside them. Labels follow the panels, so after
`split_plot(by = group)` they show the pooled percentage of each group:

``` r
samples |>
  plot_cells(CD4, Foxp3, gating = gating, population = "Cells > Live") |>
  split_plot(by = group)
```

![](man/figures/README-gates-1.png)<!-- -->

`gates = FALSE` hides the gates, `gates = "CD4+Foxp3+"` shows only some,
and `labels = FALSE` hides the percentages.

### Gating schemes

`plot_gating_scheme()` draws the whole gating tree of one sample, or
with `population` only the path to one cell type, as a
[tidylayouts](https://github.com/jbengler/tidylayouts) figure:

``` r
plot_gating_scheme(samples, gating, population = "Tregs")
```

![](man/figures/README-scheme-1.png)<!-- -->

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

From here, dplyr summarises and tidyplots plots, for example with a
simple threshold instead of a gate:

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
