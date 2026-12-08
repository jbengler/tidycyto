# Start an analysis: data from samples

`cyto_data()` turns a tibble of samples from
[`read_fcs()`](https://jbengler.github.io/tidycyto/reference/read_fcs.md)
into the data of an analysis: the samples together with everything
decided by hand, the compensation, the channel settings, the gates and
the populations. The verbs
([`adjust_spillover()`](https://jbengler.github.io/tidycyto/reference/adjust_compensation.md),
[`adjust_channel()`](https://jbengler.github.io/tidycyto/reference/adjust_channel.md),
[`add_gate()`](https://jbengler.github.io/tidycyto/reference/add_gate.md),
[`adjust_gate()`](https://jbengler.github.io/tidycyto/reference/add_gate.md),
[`add_population()`](https://jbengler.github.io/tidycyto/reference/add_population.md),
...) add these entries, and
[`cyto_gadget()`](https://jbengler.github.io/tidycyto/reference/cyto_gadget.md)
prints the code that builds the data, to paste into the script:

## Usage

``` r
cyto_data(samples, spillover = "files")
```

## Arguments

- samples:

  A tibble of samples from
  [`read_fcs()`](https://jbengler.github.io/tidycyto/reference/read_fcs.md),
  without entries. The code
  [`cyto_gadget()`](https://jbengler.github.io/tidycyto/reference/cyto_gadget.md)
  prints repeats it as it was given here; give it as a variable
  (`cyto_data(fcs)`).

- spillover:

  The compensation to start from: `"files"` takes the matrix stored in
  the FCS files (`$SPILLOVER`), and stops if the files hold different
  ones; a sample name takes that sample's matrix; `"none"` starts
  uncompensated; a matrix starts with that matrix. Change single values
  with
  [`adjust_spillover()`](https://jbengler.github.io/tidycyto/reference/adjust_compensation.md).

## Value

The samples as data, a tibble of class `cyto_tbl` with entries.

## Details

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

The data object is what FlowJo calls a workspace (samples plus gates),
so `workspace` is a good name for the variable. It is still a tibble of
samples: dplyr verbs such as
[`filter()`](https://dplyr.tidyverse.org/reference/filter.html),
[`mutate()`](https://dplyr.tidyverse.org/reference/mutate.html) and
joins keep the entries, and the tibble's header shows them.
[`bind_rows()`](https://dplyr.tidyverse.org/reference/bind_rows.html)
keeps them only if all tibbles carry the same entries. To compare
alternative analyses, make a second data object
(`workspace_2 <- cyto_data(fcs) |> ...`).

`cyto_data()` adds nothing but the compensation: no channel widths are
estimated, so the same code gives the same data, also after a sample is
added.
[`cyto_gadget()`](https://jbengler.github.io/tidycyto/reference/cyto_gadget.md)
estimates the widths of channels without a setting when it opens, and
its code records them.

## See also

[`cyto_gadget()`](https://jbengler.github.io/tidycyto/reference/cyto_gadget.md),
[`adjust_compensation()`](https://jbengler.github.io/tidycyto/reference/adjust_compensation.md),
[`add_gate()`](https://jbengler.github.io/tidycyto/reference/add_gate.md)

## Examples

``` r
if (FALSE) { # \dontrun{
fcs <- read_fcs("fcs_files")
workspace <- cyto_data(fcs)
workspace <- cyto_data(fcs, spillover = "none")
} # }
```
