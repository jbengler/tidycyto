# Edit the data interactively

Opens data from
[`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md)
in a Shiny gadget, to draw gates and set the compensation and the
channels. **Copy code** prints the code that builds the edited data, to
paste into the script over the old assignment: the script is the record
of the analysis, and the data itself is never changed. Two tabs at the
top each use the whole window:

## Usage

``` r
cyto_gadget(
  x,
  controls = NULL,
  tab = c("gating", "compensation"),
  max_events = 20000,
  viewer = shiny::dialogViewer("tidycyto: edit data", width = 1300, height = 850)
)
```

## Arguments

- x:

  Data from
  [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md).

- controls:

  Optionally, single-stain controls from
  [`read_fcs()`](https://jbengler.github.io/tidycyto/reference/read_fcs.md),
  to compute the spillover matrix from in the compensation tab (see
  [`compute_spillover()`](https://jbengler.github.io/tidycyto/reference/compute_spillover.md)).
  They are only used here; the samples' results never include them.

- tab:

  The tab to open: `"gating"` or `"compensation"`.

- max_events:

  Events per sample shown while drawing. Percentages in the gadget are
  computed on these;
  [`get_frequencies()`](https://jbengler.github.io/tidycyto/reference/get_frequencies.md)
  always uses all events.

- viewer:

  Where to show the gadget, see
  [`shiny::runGadget()`](https://rdrr.io/pkg/shiny/man/runGadget.html).

## Value

The code, invisibly, as a `data_code` object (printed as code); empty
after Cancel.

## Details

**Gating** draws, adjusts and deletes gates, defines populations and
sets the channels' axes. Gates are drawn on a pooled view of all samples
(each counting equally, see
[`plot_events()`](https://jbengler.github.io/tidycyto/reference/plot_events.md))
or on a single sample; the "Sample matrix" shows every sample as a small
panel with its percentage, so a gate that fits the pool but not a sample
is easy to spot.

- Choose the parent population and the channels, then draw: click to
  place the corners of a polygon, drag to draw a rectangle, click to set
  the centre of a quadrant gate, or, on a histogram (no y channel), drag
  to set an interval. Drag a corner, centre or end to adjust it.

- **Save gate** (or Enter) adds the gate together with a population of
  the same name for the path to it, so it becomes part of the gating
  tree. Quadrant gates add four. Backspace undoes, Escape clears.

- Click a gate's label to show its population, edit it (drag its
  handles, then save; for all samples, or for the sample shown only, see
  [`adjust_gate()`](https://jbengler.github.io/tidycyto/reference/add_gate.md))
  or delete it.

**Compensation** shows every compensated channel against every other
(see
[`plot_compensation()`](https://jbengler.github.io/tidycyto/reference/plot_compensation.md))
and the spillover matrix. Click a panel or a value to change how much a
dye spills into another detector (see
[`adjust_spillover()`](https://jbengler.github.io/tidycyto/reference/adjust_compensation.md)),
or replace the whole matrix with a file's own or none. With `controls`,
the matrix can be computed from single-stain controls (see
[`compute_spillover()`](https://jbengler.github.io/tidycyto/reference/compute_spillover.md)):
each control is shown in its own detector with its positive and negative
events, and its detector can be corrected before computing. Changes show
at once in the grid and in the gating tab, since gates apply to
compensated events.

The browser only points and reports values: R checks them, stores them
and draws everything, so every line, value and percentage shown comes
from R.

**Copy code** prints the code that builds the data as it is now, copies
it to the clipboard (with the clipr package installed) and returns it.
It assigns to the variable `cyto_gadget()` was opened on, and starts
from
[`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md)
with the samples as it was given them, followed by every entry: channel
settings, spillover values that differ from the matrix the data started
from, gates, per-sample shapes and populations. Channel widths are
estimated when the gadget opens on channels without a setting, and
written out, so the code depends on nothing but the samples. Paste it
over the old assignment, its first line included, and run the script
from there. **Cancel** prints "No changes".

## A script with data

A script has three parts: the inputs, the data (pasted), and the
analysis:

    fcs <- read_fcs("fcs_files", keywords = "TUBE NAME")

    # Data from cyto_gadget(workspace)
    workspace <-
      cyto_data(fcs) |>
      adjust_channel(CD4, w = 0.762) |>
      add_gate("Cells", gate_polygon(FSC_A, SSC_A, data.frame(
        x = c(58200, 47380, 52790, 126700),
        y = c(48000, 22750, 8926, 7724)
      ))) |>
      add_population("Cells", "Cells")

    # cyto_gadget(workspace)

    get_frequencies(workspace)

The first time, the data is `workspace <- cyto_data(fcs)`, and the first
"Copy code" replaces that line like every later one. Give the samples to
[`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md)
as a variable: the code repeats it as written, and other code
(`read_fcs("x") |> cyto_data()`) comes back as `samples`, to be defined
above. Verb calls typed into the assignment by hand are entries too, so
the next "Copy code" prints them back; comments inside it are lost. For
an alternative analysis, make a second data object
(`cyto_gadget(workspace_2)` prints `workspace_2 <- ...`).

## Examples

``` r
if (FALSE) { # \dontrun{
fcs <- read_fcs("fcs_files")
workspace <- cyto_data(fcs)
cyto_gadget(workspace)   # prints `workspace <- cyto_data(fcs) |> ...`
} # }
```
