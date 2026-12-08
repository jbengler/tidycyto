# Package index

## Read samples

- [`read_fcs()`](https://jbengler.github.io/tidycyto/reference/read_fcs.md)
  : Read FCS files
- [`get_channels()`](https://jbengler.github.io/tidycyto/reference/get_channels.md)
  : Channels of samples
- [`clear_cache()`](https://jbengler.github.io/tidycyto/reference/clear_cache.md)
  : Clear the event cache

## Data

Samples together with what is decided by hand: compensation, channel
settings, gates and populations. Draw them with the mouse in
[`cyto_gadget()`](https://jbengler.github.io/tidycyto/reference/cyto_gadget.md),
which prints the code.

- [`cyto_data()`](https://jbengler.github.io/tidycyto/reference/cyto_data.md)
  : Start an analysis: data from samples
- [`cyto_gadget()`](https://jbengler.github.io/tidycyto/reference/cyto_gadget.md)
  : Edit the data interactively
- [`check_data()`](https://jbengler.github.io/tidycyto/reference/check_data.md)
  : Check that the gates fit the samples

## Gates and populations

- [`add_gate()`](https://jbengler.github.io/tidycyto/reference/add_gate.md)
  [`adjust_gate()`](https://jbengler.github.io/tidycyto/reference/add_gate.md)
  [`remove_gate()`](https://jbengler.github.io/tidycyto/reference/add_gate.md)
  : Add, adjust and remove gates
- [`gate_polygon()`](https://jbengler.github.io/tidycyto/reference/gates.md)
  [`gate_rectangle()`](https://jbengler.github.io/tidycyto/reference/gates.md)
  [`gate_interval()`](https://jbengler.github.io/tidycyto/reference/gates.md)
  [`gate_quadrant()`](https://jbengler.github.io/tidycyto/reference/gates.md)
  : Gates
- [`add_population()`](https://jbengler.github.io/tidycyto/reference/add_population.md)
  [`remove_population()`](https://jbengler.github.io/tidycyto/reference/add_population.md)
  : Add and remove populations

## Compensation

- [`adjust_compensation()`](https://jbengler.github.io/tidycyto/reference/adjust_compensation.md)
  [`adjust_spillover()`](https://jbengler.github.io/tidycyto/reference/adjust_compensation.md)
  [`get_spillover()`](https://jbengler.github.io/tidycyto/reference/adjust_compensation.md)
  [`get_file_spillover()`](https://jbengler.github.io/tidycyto/reference/adjust_compensation.md)
  : Compensation of the data
- [`compute_spillover()`](https://jbengler.github.io/tidycyto/reference/compute_spillover.md)
  : Compute a spillover matrix from single-stain controls

## Channels and transforms

- [`adjust_channel()`](https://jbengler.github.io/tidycyto/reference/adjust_channel.md)
  : Adjust a channel's axis
- [`transform_logicle()`](https://jbengler.github.io/tidycyto/reference/transform_logicle.md)
  [`transform_arcsinh()`](https://jbengler.github.io/tidycyto/reference/transform_logicle.md)
  [`transform_linear()`](https://jbengler.github.io/tidycyto/reference/transform_logicle.md)
  : Logicle and arcsinh transforms
- [`estimate_logicle()`](https://jbengler.github.io/tidycyto/reference/estimate_logicle.md)
  : Estimate logicle parameters
- [`decades()`](https://jbengler.github.io/tidycyto/reference/decades.md)
  : Axis limits in decades

## Results

- [`get_frequencies()`](https://jbengler.github.io/tidycyto/reference/get_frequencies.md)
  : Get population frequencies
- [`get_mfi()`](https://jbengler.github.io/tidycyto/reference/get_mfi.md)
  : Get median fluorescence intensities
- [`get_events()`](https://jbengler.github.io/tidycyto/reference/get_events.md)
  : Get event data
- [`is_events()`](https://jbengler.github.io/tidycyto/reference/is_events.md)
  : Test if an object is an events vector

## Plots

- [`plot_events()`](https://jbengler.github.io/tidycyto/reference/plot_events.md)
  : Plot events
- [`plot_gating_scheme()`](https://jbengler.github.io/tidycyto/reference/plot_gating_scheme.md)
  : Plot a gating scheme
- [`plot_compensation()`](https://jbengler.github.io/tidycyto/reference/plot_compensation.md)
  : Plot every channel against every other (N x N)
- [`theme_cyto()`](https://jbengler.github.io/tidycyto/reference/theme_cyto.md)
  : FACS plot theme
- [`colors_pseudocolor`](https://jbengler.github.io/tidycyto/reference/colors_pseudocolor.md)
  : Pseudocolor colours
