# Plan: the workspace as code in the script

Status: all six steps done (2026-12-08). **Superseded in part the same
day by `dev/data-object-plan.md`**: the code in the script, the printer,
sparse spillover and the gadget stay; the workspace object,
`new_workspace()`, `set_workspace()` and `edit_workspace()` went. Replaces "workspace (tidy CSV
folder) as ground truth" (decided 2026-11, see README and `?workspace_format`).

## Goal

The script is the only record of an analysis: FCS files plus script
reproduce every plot, frequency and MFI. `edit_workspace()` prints the code
that builds the workspace; the user pastes it over the old block. No
workspace files, no second copy to keep in step.

This is the pattern tidygels settled on (`edit_data()` prints the data
assignment, `tidygels/dev/design.md`, "Data object"). Writing out a real
workspace (`demo_files/workspace_v1`, README "My workflow") showed that
the code stays readable: about 40 lines for five gates, shorter with the
omissions below.

## Why the earlier objection doesn't apply

Code was rejected as "patchy" when it would have lived next to the CSV
folder: two records, and the question which one wins. Here the CSV folder
goes. The workspace object only exists because the script built it, the
gadget never writes files, and the printed block is replaced whole.

## In a script

```r
samples <- read_fcs("fcs_files", keywords = "TUBE NAME") |>
  mutate(group = ...)

# Workspace from edit_workspace(samples)
workspace <- new_workspace() |>
  adjust_channel(CD25, w = 0.733) |>
  adjust_channel(CD4, w = 0.762) |>
  adjust_spillover(from = "PE-A", to = "PE-Cy7-A", value = 0.0231) |>
  add_gate("Cells", gate_polygon(FSC_A, SSC_A,
    x = c(58200, 47380, 52790, 126700, 186800),
    y = c(48000, 22750, 8926, 7724, 12530))) |>
  adjust_gate("Cells", sample = "donor_7", gate_polygon(FSC_A, SSC_A,
    x = c(...), y = c(...))) |>
  add_gate("CD4 T cells", gate_polygon(CD3, CD4, x = c(...), y = c(...))) |>
  add_population("Cells", "Cells") |>
  add_population("CD4 T cells", "Cells > CD4 T cells")

samples <- samples |> set_workspace(workspace)

# edit_workspace(samples)

get_frequencies(samples)
plot_gating_scheme(samples, population = "CD4 T cells", ncol = 3)
```

The script reads in three blocks: inputs, workspace (pasted), analysis.

## Decisions

- **The gadget prints code.** "Copy code" (was "Done") prints the
  assignment as a `workspace_code` object (character vector with a class
  and a print method), copies it to the clipboard when clipr is available,
  says so, and returns it invisibly. Cancel prints "No changes" and returns
  an empty `workspace_code`. `samples` is never changed; no file is
  written. As tidygels: the gadget calls the print method itself, since
  autoprint is lost when a gadget closes in some RStudio contexts.
- **The printed code depends on nothing but itself.** It starts with
  `new_workspace()` without samples, and prints everything that was
  estimated or copied when the workspace was first made: every
  fluorescence channel's width, and the spillover values. Estimating
  widths from events and copying the files' matrix happen once, when the
  gadget opens on samples without a workspace; from then on they are
  ordinary code. (Without this, adding a sample would change the widths.)
- **Print only what differs from the default**, so the block stays short:
  - Channels: `adjust_channel(CD25, w = 0.733)` for logicle channels;
    other transform parameters, `decades` and non-default transforms only
    where they differ from the defaults. Scatter and time channels that
    are linear print nothing.
  - Gates: `x_transform` / `y_transform` only where they differ from the
    channel's transform at that point (a gate without them takes the
    channel's, as now). Channels come first in the block, so that holds.
  - Spillover: only non-zero values off the diagonal (see below).
- **Polygons print as `data.frame(x = c(...), y = c(...))`** on two
  lines. (`gate_polygon(x =, y =)` was planned, but `x` and `y` are
  already its channel arguments; the printer's layout does the same.)
- **Order**: channels, spillover, then each gate followed by its
  per-sample adjustments, then populations. Gates and populations in the
  order they were added.
- **Numbers print exactly.** The shortest representation that reads back
  identical (`format_exact()`, as used for the CSVs now). Values are
  rounded where they are made, so they print short: the gadget already
  rounds clicks to 4 significant digits and widths to 3 decimals;
  `compute_spillover()` rounds to 4 significant digits (the method is far
  less precise than that).
- **`add_population()` lines stay**, one per named population. The gadget
  names a population after its gate whenever a gate is saved, and those
  names show in frequencies, titles and `population =` arguments.
  `add_gate(parent =)` would save the lines but tie a gate to one place in
  the tree; left open until real workspaces show whether it's worth it.
- **The assigned name**: the variable `set_workspace()` was given
  (`set_workspace(samples, my_workspace)` records `"my_workspace"`), else
  `workspace`. Header: `# Workspace from edit_workspace(samples)`, with
  the variable the gadget was opened on. No date or version.
- **Hand edits are code.** A vertex typed in the script is part of the
  workspace; the next paste writes it back from the object (comments in
  the block are lost, as in tidygels).

## Sparse spillover

The `spillover` table holds only the values that matter: non-zero,
off the diagonal. Missing pairs are 0, the diagonal is 1.

- An empty table is no compensation, as now; an identity matrix from the
  files is the same thing and prints nothing.
- `adjust_spillover(x, from, to, value)` sets one value; `value = 0`
  removes the row. `adjust_compensation(x, matrix)` keeps only the
  non-zero off-diagonal values.
- `get_spillover()` returns the full matrix over the detectors the table
  names.
- Validation: no diagonal rows, no repeated pairs, finite values, and the
  matrix over its detectors is invertible. "Complete" and "diagonal 1"
  checks go.
- Compensation is applied over the detectors the table names; other
  detectors are unchanged (as now).

## What goes

- `write_workspace()`, `read_workspace()`, `set_workspace("folder")` (a
  path), `?workspace_format`, the CSV validation, the `_v1` / `_v2`
  folders in the README. Versions are the script's history (git).
- `edit_workspace()` returning samples with the workspace attached.

`new_workspace()`, `set_workspace(samples, workspace)`, `get_workspace()`,
`check_workspace()` and all verbs stay.

## Steps

1. **Sparse spillover.** Table, verbs, validation, `get_spillover()`,
   file-matrix import and `compute_spillover()` rounding; the gadget's
   compensation tab edits the sparse table.
2. **`adjust_channel(w =)`** (shorthand for a logicle transform with that
   width), so the printed calls are short.
3. **Workspace to code.** Internal `workspace_code()` turning a workspace
   into calls, with the omissions above; the `workspace_code` class and
   print method. **Round-trip tests for every entry kind**: channels
   (each transform type, decades), spillover, polygon, rectangle,
   interval, quadrant, per-sample adjustments, negated population steps;
   build, print, evaluate, compare identical.
4. **The gadget.** "Copy code", clipboard (clipr in Suggests), Cancel,
   header and assigned name; `set_workspace()` records the variable name.
5. **Remove the CSV folder.** Functions, help page, tests; README
   rewritten around the three blocks (the "Saving a workspace" section
   becomes "The workspace in the script"; "My workflow" uses the pasted
   block).
6. **Docs and notes.** Help pages, README, memory notes; the family note
   `tidygenerics/dev/conventions.md` (other repository) should record that
   tidycyto prints the workspace assignment, like tidygels prints the data
   assignment.

Steps 1 and 2 are useful on their own; 3 to 5 depend on them.

Done in steps 1 and 2:

- The `spillover` table keeps only values that are not 0, off the
  diagonal; a file's identity matrix becomes an empty table.
  `adjust_spillover()` works without a matrix, `value = 0` removes a pair,
  and on samples it stops for unknown channels. `get_channels()$compensated`
  now means "has spillover from or into another detector".
- The compensation tab and `plot_compensation()` show all fluorescence
  channels, with or without values, so the first value can be set in the
  grid and uncompensated data can be judged.
- `compute_spillover()` rounds to four significant digits.
- `adjust_channel(w =)` keeps `t`, `m` and `a` of a logicle transform;
  other transforms become logicle with defaults.

Done in step 3 (`R/workspace-code.R`, internal `workspace_code()`):

- **Channels left out**: only rows equal to the default a missing row gets
  (`channel_transform()`: scatter and time linear up to 262144,
  fluorescence logicle with default parameters), with no axis range. A
  default channel is printed anyway when a gate on it has a transform of
  its own, which would otherwise add the channel with that transform.
  Scatter of instruments with another range (for example 1048576) prints
  as `transform = transform_linear(t = 1048576)`.
- **Gate transforms** print where they differ from the channel's transform
  when the code runs (its printed row, or the default), so a gate drawn
  before the channel changed keeps its own.
- **Quadrant gates** print their four names, upper right first, as
  `add_gate(c(...), gate_quadrant(...))`; per-sample shapes name the first.
- **Layout**: a call goes on one line if it fits in 80 characters with the
  step's indent and ` |>`, otherwise one argument per line; long vectors
  wrap. Polygons print as `data.frame(` with `x =` and `y =` on their own
  lines.
- **Numbers**: the shortest decimal that reads back identical
  (`0.3333333333333333` for 1/3), scientific only below 1e-4 or from 1e15.
- **Round trip**: the tests compare workspaces with rows that carry no
  meaning in order (channels by name without default rows; vertices by
  gate, sample, vertex). Demo workspace: identical gates, populations,
  spillover and frequencies after printing and running the code.
- `workspace_code` objects print as code, an empty one as "No changes".

Done in step 4:

- **The name** is kept on the samples as a second attribute,
  `workspace_name`, next to the workspace: set by `set_workspace()` when
  `workspace` is a variable, passed along by dplyr verbs, subsetting,
  `bind_rows()` and verbs that change the attached workspace, dropped with
  the workspace. Not on the workspace object, so workspaces still compare
  by content.
- **"Copy code"** (title bar, was "Done") ends the gadget with the
  workspace; `edit_workspace()` prints its code (header with the samples'
  variable), copies it with clipr when available (clipr in Suggests), and
  returns it invisibly. Without a known name the code assigns to
  `workspace`, and a message says how to attach it
  (`samples <- samples |> set_workspace(workspace)`). Cancel prints "No
  changes" and returns an empty `workspace_code`.
- Checked in the browser: both buttons, and the printed code of the demo
  workspace. The clipboard is tested with mocks only, so the user's
  clipboard was never written.
- Not yet: the README still describes Done and the CSV folder (step 5).

Done in step 5:

- **Removed**: `write_workspace()`, `read_workspace()`, `set_workspace()`
  with a folder (a string now stops: "must be a workspace"),
  `?workspace_format`, the CSV validation, and their tests.
  `validate_workspace()` moved to `R/workspace.R`.
- **README**: "Saving workspaces" became "The workspace in the script" (the
  three blocks, Copy code, git for versions); "My workflow" shows the block
  exactly as `edit_workspace(my_samples)` prints it (same frequencies as the
  hand-written version it replaced); the gadget section describes Copy
  code and Cancel; no CSV mentions left.
- `demo_files/workspace_v1` (old CSV folder) is left on disk, unused.

Done in step 6:

- Help pages were already rewritten in steps 3 to 5; no CSV, folder or
  "Done" wording is left in `R/` or `man/`.
- `dev/compensation-plan.md` notes that its CSV parts are history.
- Memory notes: the "CSV folder as ground truth, no code view" decision is
  marked as replaced.
- The family note was **not** changed: `tidygenerics/dev/conventions.md`
  (rewritten 2026-12-07) already says workspaces are code, but in another
  form (see Open).

## Open

- **Form of the workspace across the family: decided 2026-12-08, tidycyto
  keeps its workspace object** (`workspace <- new_workspace() |> ...`,
  attached with `set_workspace()`, name taken from that call), not the
  function `apply_workspace <- function(x)` that
  `tidygenerics/dev/conventions.md` describes. The note records this since
  2026-12-08 (section 3, status table, "Decided"); it lists as open
  whether the `tidycyto()` constructor still comes, and how the shared
  formatter prints both forms.

- **Large experiments.** Per-sample adjustments are one call each (48
  samples with their own Cells gate: 48 calls). Still honest code; if it
  gets long, the block can go into its own `workspace.R` that the script
  `source()`s. Revisit with a real large workspace.
- **`add_gate(parent =)`** to drop the `add_population()` lines (see
  above).
- **Code without the gadget**: whether to export a way to print a
  workspace's code (for AI and non-interactive use), or keep it to the
  gadget as tidygels does (reopen and "Copy code" prints it again).
- **Name clash**: `edit_workspace()` should become a generic in
  tidygenerics before release if another package of the family keeps a
  function of that name (tidygels now has `edit_data()`).
