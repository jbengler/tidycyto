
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

tidycyto reads FCS files, compensates them (from the files’ matrix or
from single-stain controls), draws FACS plots, and gates populations,
with gates drawn interactively or written in code, returning frequencies
and MFIs as long tibbles ready for tidyplots. Everything decided by hand
is kept in a workspace, saved as plain CSV tables.

## Getting started

The examples below use 12 FCS files from a Foxp3 regulatory T cell panel
(lymph node cells, BD LSRII) in `demo_files/`. They are not part of the
package, so run the examples from a local checkout that has the folder.

``` r
library(tidycyto)
library(dplyr)

samples <- read_fcs("demo_files", keywords = "TUBE NAME")
samples
#> # A cytometry tibble: 12 x 8
#> # Workspace:          none (attach one with `set_workspace()`)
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
file. The `events` column holds lazy references to the event data: here
`141,722 × 14` means 141,722 events in 14 channels. No events are read
at this point. They are read when a plot or analysis needs them, and
then cached for the session.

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

`plot_events()` pools all samples into one panel, and its strip says so
(“All samples (n = 12)”). Every sample counts equally: each event is
weighted by 1 / (events of its sample), so a big file doesn’t dominate
the picture. Events are binned on the display scale and coloured by
local density, as in FlowJo. Each panel is a single raster image, so
plots of millions of events stay small and fast, also as PDF.

Fluorescence channels are shown on a logicle (biexponential) scale. Its
linear region around zero is estimated from the data, so compensated
events below zero are displayed instead of piling up on the axis.

``` r
samples |>
  plot_events(CD4, Foxp3)
```

<img src="man/figures/README-pseudocolor.png" alt="" width="243" />

`split_plot()` from tidyplots splits by any metadata column, for example
one panel per sample:

``` r
samples |>
  filter(replicate == 1) |>
  plot_events(CD4, Foxp3) |>
  split_plot(by = sample)
```

<img src="man/figures/README-pseudocolor-split.png" alt="" width="498" />

Scatter and time channels are linear:

``` r
samples |>
  filter(tube_name == "iLN-C01") |>
  plot_events(FSC_A, SSC_A)
```

<img src="man/figures/README-scatter.png" alt="" width="244" />

### Styles

`style` chooses how two-channel plots show the events: `"viridis"` (the
default) and `"magma"` show the density in perceptually uniform colours
that stay readable with colour-vision deficiency and in greyscale,
`"greys"` from light grey to near-black, and `"flowjo"` in the familiar
FlowJo colours. `"contour"` draws probability contours, each line
enclosing a further 5% of the events, with the events outside the
outermost line as dots:

``` r
library(tidylayouts)

new_row(
  plot_events(samples, CD4, Foxp3, style = "magma"),
  plot_events(samples, CD4, Foxp3, style = "contour")
)
```

<img src="man/figures/README-styles.png" alt="" width="486" />

With `color`, contours compare groups in one plot, each group’s samples
counting equally:

``` r
plot_events(samples, CD3, CD4, style = "contour", color = group)
```

<img src="man/figures/README-contour-groups.png" alt="" width="325" />

### Histograms

With only `x`, `plot_events()` draws a histogram scaled to the mode:

``` r
samples |>
  plot_events(CD25)
```

<img src="man/figures/README-histogram.png" alt="" width="238" />

### Adjust with tidyplots verbs

`plot_events()` returns a tidyplot, and `library(tidycyto)` attaches
tidyplots, so plots are adjusted with the tidyplots verbs:
`adjust_size()`, `adjust_font()`, `adjust_x_axis_title()`,
`split_plot()`, `save_plot()` and all the others. FACS plots use
`theme_cyto()`, a tidyplots theme with a box around each panel as in
FlowJo; `theme_tidyplot()` switches to open axes.

The axis transforms carry their own decade breaks and labels, so they
survive any axis adjustment. `decades()` trims a biexponential axis to
the decades that hold data, here from -10^3 to 10^5 on the x axis and
from -10^2 to 10^5 on the y axis. Only the limits change, not the
transform, so events (and, later, gates) stay where they are:

``` r
samples |>
  plot_events(CD4, Foxp3) |>
  adjust_x_axis(limits = decades(3, 5)) |>
  adjust_y_axis(limits = decades(2, 5))
```

<img src="man/figures/README-decades.png" alt="" width="243" />

The same trimming is available directly as
`plot_events(x_decades = c(3, 5))`.

Samples sharing a panel are pooled, each counting equally, so here every
panel shows one group, and its title says how many samples it merges:

``` r
samples |>
  plot_events(CD4, Foxp3) |>
  split_plot(by = group)
```

<img src="man/figures/README-split.png" alt="" width="498" />

Transforms are chosen per axis, as `"logicle"`, `"arcsinh"`, `"linear"`
or a transform object with fixed parameters, in `plot_events()` or later
with `adjust_x_axis(transform = )`:

``` r
samples |>
  plot_events(CD4, Foxp3, colors = c("grey85", "grey40", "black")) |>
  adjust_y_axis(transform = transform_logicle(w = 1)) |>
  adjust_x_axis_title("CD4 PE-Cy7") |>
  adjust_y_axis_title("Foxp3 Pacific Blue")
```

<img src="man/figures/README-verbs.png" alt="" width="237" />

### Size, layouts and saving

Like every tidyplot, FACS plots have a fixed panel size in mm, set with
`adjust_size()`, so they line up with other tidyplots in a
[tidylayouts](https://github.com/jbengler/tidylayouts) figure, and
`save_plot()` saves them at their exact size:

``` r
library(tidylayouts)

p1 <- samples |> filter(tube_name == "iLN-C01") |> plot_events(FSC_A, SSC_A) |> adjust_size(30, 30)
p2 <- samples |> filter(tube_name == "iLN-C01") |> plot_events(CD4, Foxp3) |> adjust_size(30, 30)

new_row(p1, p2)

save_plot(p2, "cd4_foxp3.pdf")
```

## Gating

### Gates and populations

A workspace holds what is decided by hand in an analysis: the
compensation, the channel settings, the gates and the populations. It
contains no event data, so the same workspace can be applied to any set
of samples, and alternative workspaces can be kept side by side and
swapped.

Gates are geometry: a polygon, rectangle, interval or quadrant on one or
two channels, in linear data units. Populations are paths through gates,
read from left to right; `!` negates a gate.

Gating verbs work directly on the samples: they update the workspace
attached to them, and start one, with a transform per channel estimated
from all samples, if none is attached yet.

``` r
samples <- samples |>
  add_gate("Cells", gate_polygon(FSC_A, SSC_A, data.frame(
    x = c(6e4, 2.5e5, 2.5e5, 9e4, 6e4),
    y = c(1e4, 1e4, 9e4, 9e4, 5e4)
  ))) |>
  add_gate("Live", gate_interval(dead, max = 3000)) |>
  add_gate(gate = gate_quadrant(CD4, Foxp3, center = c(6000, 700))) |>
  add_population("Tregs", "Cells > Live > CD4+Foxp3+") |>
  add_population("Tconv", "Cells > Live > CD4+Foxp3-")
#> i No workspace attached; starting a new one with channel transforms from the samples.

samples
#> # A cytometry tibble: 12 x 10
#> # Workspace:          6 gates, 2 populations (Tregs, Tconv)
#>    sample         events n_events n_channels cytometer date       tube_name filepath group replicate
#>    <chr>        <events>    <int>      <int> <chr>     <date>     <chr>     <chr>    <chr>     <int>
#>  1 Exp002-~ 141,722 x 14   141722         14 LSRII     2017-11-10 iLN-C01   demo_fi~ C             1
#>  2 Exp002-~  86,268 x 14    86268         14 LSRII     2017-11-10 iLN-C02   demo_fi~ C             2
#>  3 Exp002-~  60,381 x 14    60381         14 LSRII     2017-11-10 iLN-C03   demo_fi~ C             3
#>  4 Exp002-~  83,091 x 14    83091         14 LSRII     2017-11-10 iLN-C04   demo_fi~ C             4
#>  5 Exp002-~  78,343 x 14    78343         14 LSRII     2017-11-10 iLN-C05   demo_fi~ C             5
#>  6 Exp002-~  68,814 x 14    68814         14 LSRII     2017-11-10 iLN-C06   demo_fi~ C             6
#>  7 Exp002-~  82,548 x 14    82548         14 LSRII     2017-11-10 iLN-M01   demo_fi~ M             1
#>  8 Exp002-~  91,606 x 14    91606         14 LSRII     2017-11-10 iLN-M02   demo_fi~ M             2
#>  9 Exp002-~  86,947 x 14    86947         14 LSRII     2017-11-10 iLN-M03   demo_fi~ M             3
#> 10 Exp002-~  70,610 x 14    70610         14 LSRII     2017-11-10 iLN-M04   demo_fi~ M             4
#> 11 Exp002-~  70,027 x 14    70027         14 LSRII     2017-11-10 iLN-M05   demo_fi~ M             5
#> 12 Exp002-~  75,284 x 14    75284         14 LSRII     2017-11-10 iLN-M06   demo_fi~ M             6
```

The workspace stays attached through dplyr verbs such as `filter()`,
`mutate()` and joins, and the header shows it. `get_workspace()` returns
it:

``` r
get_workspace(samples)
#> <workspace> 6 gates, 2 populations, 14 channels, compensated (7 detectors)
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

plot_gating_scheme(samples, height = 20, width = 20, rows = sample)
```

<img src="man/figures/README-get-workspace.png" alt="" width="417" />

The fixed channel transforms make every plot of a channel use the same
axis. A workspace is a list of five plain tibbles (`gates`, `vertices`,
`populations`, `channels`, `spillover`). `adjust_gate(sample = )` nudges
a gate for single samples.

### Saving workspaces

A workspace lives in R until you save it. `write_workspace()` writes it
as a folder of five CSV files, one per table: readable, diffable in git,
and editable in a spreadsheet, with numbers at full precision. The saved
workspace is the record of the analysis; `?workspace_format` specifies
every file and column. Keep versions as separate folders or under git,
and attach one with `set_workspace()`:

``` r
write_workspace(samples, "workspace_v1")

# Later, or in the analysis script
samples <- read_fcs("fcs_files") |> set_workspace("workspace_v1")
```

### Editing a workspace interactively

`edit_workspace()` opens the attached workspace in a Shiny gadget, to
draw, adjust and delete gates, and returns the samples with the edited
workspace, like `edit()` returns an edited copy. Nothing is saved until
you write it. To try it on the demo files:

``` r
library(tidycyto)
library(dplyr)

samples <- read_fcs("demo_files", keywords = "TUBE NAME") |>
  mutate(group = if_else(substr(tube_name, 5, 5) == "C", "control", "treatment"))

# Day 1: gate from scratch, look at the result, keep it
samples <- edit_workspace(samples)
get_frequencies(samples) |> tibble::view()
plot_gating_scheme(samples)
write_workspace(samples, "demo_files/workspace_v1")

# Day 2: continue from the saved version
samples <- samples |> set_workspace("demo_files/workspace_v1") |> edit_workspace()
write_workspace(samples, "demo_files/workspace_v2")
```

### My workflow

``` r
library(dplyr)
my_samples <- read_fcs("demo_files", keywords = "TUBE NAME") |>
  mutate(group = if_else(substr(tube_name, 5, 5) == "C", "control", "treatment"))
```

The workspace, written as code:

``` r
lg <- function(w) transform_logicle(w = w)

my_workspace <- new_workspace(my_samples) |>
  adjust_channel(CD25,  transform = lg(0.733)) |>
  adjust_channel(PE_A,  transform = lg(0.569)) |>
  adjust_channel(CD4,   transform = lg(0.762)) |>
  adjust_channel(Foxp3, transform = lg(0.514)) |>
  adjust_channel(CD3,   transform = lg(0.674)) |>
  adjust_channel(Ctla4, transform = lg(0.831)) |>
  adjust_channel(dead,  transform = lg(0.523)) |>
  add_gate("Cells", gate_polygon(FSC_A, SSC_A, data.frame(
    x = c(58200, 47380, 52790, 126700, 186800, 240900, 254800, 224100, 165800, 120700, 96070),
    y = c(48000, 22750, 8926, 7724, 12530, 16740, 35370, 52210, 73240, 73850, 69040)
  ), x_transform = "linear", y_transform = "linear")) |>
  add_gate("Singlets", gate_polygon(FSC_A, FSC_H, data.frame(
    x = c(35960, 254200, 260200, 50390),
    y = c(40780, 237900, 225300, 28760)
  ), x_transform = "linear", y_transform = "linear")) |>
  add_gate("Living", gate_polygon(FSC_A, dead, data.frame(
    x = c(51580, 78020, 170600, 224700, 250500, 254100, 209700, 148400, 102700),
    y = c(1048, -70.87, -114.2, -68.38, 47.55, 548.5, 1430, 2351, 1673)
  ), x_transform = "linear", y_transform = lg(0.523))) |>
  add_gate("CD4 T cells", gate_polygon(CD3, CD4, data.frame(
    x = c(2494, 1609, 3191, 23540, 68580, 100400, 63850, 11080),
    y = c(63860, 6726, 2417, 3351, 7717, 38800, 70240, 105300)
  ), x_transform = lg(0.674), y_transform = lg(0.762))) |>
  add_gate("Treg", gate_polygon(CD3, Foxp3, data.frame(
    x = c(1392, 103500, 51840, 11680, 2453, 896.8, 793.2, 915.5),
    y = c(222, 1583, 5924, 10190, 8844, 3978, 561.4, 331.1)
  ), x_transform = lg(0.674), y_transform = lg(0.514))) |>
  add_population("Cells", "Cells") |>
  add_population("Singlets", "Cells > Singlets") |>
  add_population("Living", "Cells > Singlets > Living") |>
  add_population("CD4 T cells", "Cells > Singlets > Living > CD4 T cells") |>
  add_population("Treg", "Cells > Singlets > Living > CD4 T cells > Treg")

my_samples <- my_samples |> set_workspace(my_workspace)
```

``` r
plot_gating_scheme(my_samples, population = "Treg", ncol = 3)
```

<img src="man/figures/README-my-gating-scheme.png" alt="" width="618" />

``` r
my_samples |>
  plot_events(CD3, Foxp3, population = "Cells") |>
  split_plot(by = group)
```

<img src="man/figures/README-my-events.png" alt="" width="498" />

``` r
library(tidyplots)

my_samples |>
  get_frequencies() |> 
  tidyplot(x = population, y = percent_of_parent, color = group) |> 
  add_boxplot()
```

<img src="man/figures/README-my-frequencies.png" alt="" width="329" />

``` r
my_samples |>
  get_mfi() |> 
  filter(population == "Treg") |> 
  tidyplot(x = value, y = marker, color = group) |> 
  add_boxplot()
```

<img src="man/figures/README-my-mfi.png" alt="" width="347" />

The gadget opens in a dialog window. If it doesn’t show up (for example
in Positron), open it in the viewer pane or the browser instead:
`edit_workspace(samples, viewer = shiny::paneViewer())` or
`viewer = shiny::browserViewer()`.

Two tabs at the top, **Gating** and **Compensation**, each use the whole
window; `edit_workspace(samples, tab = "compensation")` opens on the
second. The gating tab has three columns:

- **Population** (left): the population shown (↑ goes up one level), and
  the x and y channels. The cog next to a biexponential channel opens a
  slider for its width parameter `w`, the width of the linear region
  around zero (↺ resets it to the estimate from the data); scatter and
  time channels are linear, so their cog is greyed out. These are
  settings of the workspace, shared by all plots, see below. **Display**
  switches between the plot styles.
- **Middle**: **Sample** pools all samples, each counting equally, shows
  one, or shows the **Sample matrix**: a grid of all samples and their
  percentages, so a gate that fits the pool but not a sample stands out;
  click a sample to draw on it.
- **Gate** (right): choose the gate type, then draw: click the corners
  of a polygon, drag a rectangle, click the centre of a quadrant, or
  drag an interval on a histogram. Drag a corner (or the centre, or an
  end) to adjust it. **Save gate…** (or Enter) opens a dialog: a new
  gate with its name (for quadrants, four names), or a replacement for a
  gate on this plot, for all samples or only the sample shown. The
  likely choice is preselected and the name field is ready for typing,
  so: draw, Enter, type the name, Enter. Backspace undoes the last step
  and Escape clears the drawing.

Click a gate’s label for a menu: **Show this population** steps into the
gate, **Edit** puts handles on the gate to drag (then Enter to save; for
a single sample shown, the change applies to that sample), and
**Delete…** removes it, together with the populations using it (the
population shown stays).

The browser only helps you point: the gate you draw or edit is a dashed
outline over the plot, and only saving sends its points to R, which
checks them, stores the gate and draws it. Every line and percentage in
the plot comes from R. When you edit a gate, its dashed outline starts
exactly on the saved gate, so a mismatch would show at once.

**Done** returns the samples with the edited workspace; **Cancel**
leaves them unchanged. Assign the result
(`samples <- edit_workspace(samples)`) and save it with
`write_workspace()`, or the edits are lost.

### Channel settings

Every channel has one transform and one axis range for the whole
experiment, stored in the workspace, so a channel looks the same in
every plot and the settings are saved with the workspace. Change `w` in
the gadget’s gating tab (the cog next to the channel), or both `w` and
the range in decades with `adjust_channel()`:

``` r
samples <- samples |>
  adjust_channel(CD4, transform = transform_logicle(w = 1), decades = c(2, 5))
```

Changing a channel’s transform changes how it is displayed, not which
events are in a gate: gates keep the transform they were drawn in, and
their outlines are drawn correctly on any axis.

### Alternative workspaces

A workspace can also be built on its own with `new_workspace()` and its
verbs, then attached with `set_workspace()`. To compare alternative
analyses, swap the attached workspace with `set_workspace()`, or pass
`workspace =` to a single call:

``` r
workspace_v2 <- get_workspace(samples) |>
  adjust_gate("Live", gate_interval(dead, max = 2000))

get_frequencies(samples, workspace = workspace_v2)
samples_v2 <- set_workspace(samples, workspace_v2)
```

### Frequencies and MFIs

``` r
freq <- get_frequencies(samples, of = "Cells > Live")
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

<img src="man/figures/README-frequencies-plot.png" alt="" width="453" />

``` r
get_mfi(samples, CD25, Ctla4, populations = c("Tregs", "Tconv")) |>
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

`get_events(samples, CD25, population = "Tregs")` returns the single
events of a population.

### Gates in plots

With a workspace attached, `plot_events()` draws the gates that follow
the plotted population and use the plotted channels, labelled with the
percentage of the plotted events inside them. Labels follow the panels,
so after `split_plot(by = group)` they show the mean percentage of each
group’s samples, the same as averaging `get_frequencies()` per group:

``` r
samples |>
  plot_events(CD4, Foxp3, population = "Cells > Live") |>
  split_plot(by = group)
```

<img src="man/figures/README-gates.png" alt="" width="498" />

Labels show the gate name above the percentage, on a semi-transparent
white box so they stay readable on the density. `gate_names = FALSE`
shows only the percentage, `labels = FALSE` hides labels,
`gates = FALSE` hides the gates, and `gates = "CD4+Foxp3+"` shows only
some.

### Histogram overlays

With `color`, histograms show one curve per group, each scaled to its
own mode and pooling its samples equally. `population` accepts several
populations, stacked with a `population` column, so populations can be
compared on one channel:

``` r
plot_events(samples, CD25, population = c("Tregs", "Tconv"),
           color = population)
```

<img src="man/figures/README-overlay-populations.png" alt="" width="315" />

…or conditions within one population, here split by population:

``` r
plot_events(samples, Ctla4, population = c("Tregs", "Tconv"),
           color = group) |>
  split_plot(by = population)
```

<img src="man/figures/README-overlay-groups.png" alt="" width="577" />

Colours are changed with `adjust_colors()`, and `color = sample` shows
every sample as its own curve.

### Gating schemes

`plot_gating_scheme()` draws the gating tree as a
[tidylayouts](https://github.com/jbengler/tidylayouts) figure: the whole
tree, or with `population` only the path to one population. Like
`plot_events()`, it pools all samples; filter `data` to show one sample.

``` r
plot_gating_scheme(samples, population = "Tregs")
```

<img src="man/figures/README-scheme.png" alt="" width="612" />

With `rows`, every step becomes a column split into rows, so conditions
or samples can be compared step by step. `steps` picks the panels to
show:

``` r
plot_gating_scheme(samples, population = "Tregs",
                   steps = c("Live", "CD4+Foxp3+"), rows = group)
```

<img src="man/figures/README-scheme-rows.png" alt="" width="433" />

### Checking a workspace against data

Analysis functions check that the channels of the gates exist before
reading events, and `check_workspace()` checks everything up front,
including gates adjusted for samples that are not in the data (for
example after renaming files):

``` r
check_workspace(samples)
#> v Workspace fits the data: 6 gates on 5 channels in 12 samples.
```

## Event data

`get_events()` reads events into one wide tibble with the sample
metadata and one column per requested channel, compensated and on the
linear scale. Use `max_events` to keep it small: events are thinned
evenly over the acquisition, which is reproducible without a random
seed.

``` r
events <- samples |>
  get_events(CD4, Foxp3, CD25, max_events = 5000)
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

<img src="man/figures/README-summary.png" alt="" width="233" />

## Compensation

Compensation is part of the workspace: it holds one spillover matrix,
and every sample is compensated with it wherever events are read. A new
workspace copies the matrix stored in the FCS files (`$SPILLOVER`), and
stops if the files hold different ones. The matrix is kept by detector
(`FITC-A`, not `CD4`), like in the FCS files, and saved as
`spillover.csv` with the workspace.

``` r
get_spillover(samples)                              # the workspace's matrix
samples <- samples |> adjust_spillover(CD4, CD8, 0.12)  # one value
samples <- samples |> adjust_compensation("donor_3")    # that file's matrix
samples <- samples |> adjust_compensation("none")       # no compensation
```

A matrix can also be computed from single-stain controls, read like any
other files. Each control’s detector is found from its name (“FITC
Stained Control”) or its brightest channel, its positive and negative
events from its own staining or an unstained control:

``` r
controls <- read_fcs("controls")
samples <- samples |> adjust_compensation(compute_spillover(controls))
```

Gates apply to compensated events, so changing the compensation changes
which events fall into existing gates. `plot_compensation()` plots every
compensated channel against every other, the usual way to judge a
compensation, and documents it in a supplement:

``` r
plot_compensation(samples, channels = c("CD4", "Foxp3", "CD25"), size = 25)
```

<img src="man/figures/README-compensation.png" alt="" width="469" />

The **Compensation** tab of `edit_workspace()` shows the same grid next
to the matrix: click a panel or a value to change how much one dye
spills into another detector, or replace the whole matrix with a file’s
own or none. Changes show at once in the grid and in the gating tab.
With `edit_workspace(samples, controls = controls)` the tab also
computes the matrix from the controls: each is shown in its own detector
with its positive and negative events, a wrong detector can be
corrected, and the result is judged in the grid.

Spectral data must be unmixed before export; tidycyto reads unmixed FCS
files like any other.

## Supported files

tidycyto has its own FCS reader, without Bioconductor dependencies. It
reads FCS 3.0, 3.1 and 3.2 files in list mode with float, double or
integer data in either byte order, which covers the files written by
current acquisition software. FCS 2.0 files are not supported; re-export
them as FCS 3.x.
