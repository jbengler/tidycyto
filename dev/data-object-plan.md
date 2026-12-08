# Plan: a data object, as in tidygels

> 2026-12-08, after this plan: `edit_data()` is renamed `cyto_gadget()`, a
> plain function (tidygels' gadget is `gel_gadget()`), so the two packages
> no longer mask each other. The plan below keeps the old name.

Status: all six steps done (2026-12-08). Follows tidygels' "Data object"
(`tidygels/dev/design.md`, decided and implemented 2026-12-08). Replaces the
workspace object of `dev/workspace-code-plan.md`: the code in the script
stays; the workspace as a package object, `set_workspace()` and the word
"workspace" in the API go.

## Goal

You open what you paste. `edit_data(workspace)` prints
`workspace <- ...`, the assignment that builds the data object: the
samples together with everything decided by hand. No second variable, no
hidden attribute carrying a name.

The data object is the flow cytometry object of an analysis, what FlowJo
calls a workspace (samples plus gates). So users may well call their
variable `workspace`, and the docs do; the package itself has no function
or class of that name.

## In a script

```r
library(tidycyto)
library(dplyr)

fcs <- read_fcs("demo_files", keywords = "TUBE NAME") |>
  mutate(group = if_else(substr(tube_name, 5, 5) == "C", "control", "treatment"))

# Data from edit_data(workspace)
workspace <-
  cyto_data(fcs) |>
  adjust_channel(CD25, w = 0.733) |>
  adjust_spillover(from = "PE-A", to = "PE-Cy7-A", value = 0.0231) |>
  add_gate("Cells", gate_polygon(FSC_A, SSC_A, data.frame(
    x = c(58200, 47380, 52790, 126700),
    y = c(48000, 22750, 8926, 7724)
  ))) |>
  add_population("Cells", "Cells")

# edit_data(workspace)

get_frequencies(workspace)
plot_gating_scheme(workspace, population = "Cells")
```

Three blocks, as in tidygels: inputs, data (pasted), analysis. The first
time, the script has `workspace <- cyto_data(fcs)`, and the first paste
replaces that line like every later one.

## Decisions

All decided 2026-12-08.

- **The constructor `cyto_data(samples, spillover = "files")`**: the
  name mirrors `gel_data()`; and the family note's planned `tidycyto()` is not
  needed, since tidycyto makes no figure object). It takes a tibble from
  `read_fcs()` and returns the data object: still a `cyto_tbl`, so dplyr
  verbs keep working and keep the entries. It records how `samples` was
  given, so the printed code can repeat it: a plain name comes back as
  written (also when piped, `fcs |> cyto_data()`); anything longer gets a
  hint to define it above as a variable (as tidygels).
- **The constructor starts from the files' compensation, nothing else.**
  `spillover = "files"` (default) takes the matrix stored in the FCS files
  and stops if the files hold different ones (as `new_workspace()` does
  now); also `"none"`, a sample name, or a matrix. No widths are
  estimated.
  - **Why the files' matrix may be a default and the widths may not**: the
    matrix is input, stored in the files the script reads anyway, so it
    is as reproducible as the events; a sample with another matrix is an
    error. Width estimates are a calculation that changes when a sample
    is added or the estimator changes, and gates printed without their
    own transform would follow them.
  - **The code prints the start, then the changes.** `cyto_data(fcs)` and
    an `adjust_spillover()` only for values that differ from the files'
    (a pair removed prints as `value = 0`). After "None" or a computed
    matrix: `cyto_data(fcs, spillover = "none")` and every value. With a
    sample's matrix: `spillover = "donor_3"` and the differences. The
    printer compares with the start `cyto_data()` gives.
  - The gadget, opened on data without channel settings, estimates the
    widths; "Copy code" prints them as values.
  - Plain `cyto_data(fcs)` is compensated as the instrument intended, like
    a quick look on `fcs`, so the block holds only corrections, not the
    acquisition matrix again.
  - Rejected: a constructor that adds nothing (the block repeats the
    acquisition matrix, dozens of lines on a real panel); estimating and
    copying with only differences printed (results would shift with the
    estimate).
- **The verbs work on the data object only**: `adjust_channel()`,
  `adjust_spillover()`, `adjust_compensation()`, `add_gate()`,
  `adjust_gate()`, `remove_gate()`, `add_population()`,
  `remove_population()`. On plain samples they stop and say to use
  `cyto_data()` first (no silent start).
- **`edit_data(x)`** replaces `edit_workspace()`: a generic (tidygels has
  one), with a method for the data object; arguments `controls`, `tab`,
  `max_events`, `viewer` as now. It assigns to the variable it was opened
  on, else `workspace`. Header `# Data from edit_data(workspace)`. The code
  is a `data_code` object (tidygels' name; was `workspace_code`). Plain
  samples: an error saying to call `cyto_data()` first.
- **Alternatives are a second data object**: `workspace_2 <-
  cyto_data(fcs) |> ...`, opened with `edit_data(workspace_2)`, as
  tidygels does for figures with other lanes.
- **No "workspace" in the API** (decided 2026-12-08): no function,
  class or argument of that name, as in tidygels. What is decided by hand
  is "the entries" in docs and messages (gates, populations, channel
  settings, compensation). Inside, they are kept as the five tibbles, as
  now.
  - Go: `new_workspace()`, `set_workspace()`, `get_workspace()`,
    `is_workspace()`, `edit_workspace()`, the workspace as a value of its
    own, and the `workspace =` argument of `get_frequencies()`,
    `get_mfi()`, `get_events()`, `plot_events()`, `plot_compensation()`,
    `plot_gating_scheme()` and `check_workspace()`.
  - `check_workspace(data)` becomes `check_data(data)`.
  - `compute_spillover(workspace =)` becomes `data =` (the data object
    whose transforms and gates are used for the controls).
  - Inspecting: `print()` of the data object lists the samples, then the
    entries (gate tree, populations, compensation), like tidygels' print;
    `get_spillover()` and `get_channels()` stay for the parts people
    query.
- **Quick looks without entries stay**: `plot_events(fcs, CD4, CD8)` on
  plain samples still uses estimated transforms and each file's own
  matrix, as now. Only the data object is decided and reproducible.
- **The `workspace_name` attribute goes**: the name comes from the
  argument of `edit_data()`.

## What stays

The code printer (only non-defaults, exact numbers, layout, quadrant
names, per-sample shapes), sparse spillover, `adjust_channel(w =)`, the
gadget, "Copy code", clipr, Cancel / "No changes", the round-trip tests.

## Steps

1. **The data object.** `cyto_data()` with its recorded input and its
   starting spillover (recorded, so the printer can compare), kept
   through dplyr verbs, subsetting and `bind_rows()`; the verbs on data
   objects only; print method (samples, then the entries);
   `check_data()`.
2. **The code.** The printer writes the whole assignment, `name <-` then
   `cyto_data(<input>)` (with `spillover =` unless the files') and the
   entries, spillover as differences from the start; `data_code` class; header;
   the hint for inputs given as code. Round-trip tests rebuilt on data
   objects.
3. **The gadget.** `edit_data()` generic and method; name from the
   argument; widths estimated on first open; "None", a file's matrix or a
   computed one set the start; errors on
   plain samples; `edit_workspace()` removed.
4. **Remove the word.** `new_workspace()`, `set_workspace()`,
   `get_workspace()`, `is_workspace()`, `check_workspace()`, the
   `workspace =` arguments, the `workspace_name` attribute and the
   internal names that show in messages; `compute_spillover(data =)`;
   tests.
5. **README.** The three blocks, "My workflow" with the block as
   `edit_data(my_workspace)` prints it, alternatives as second data
   objects; "workspace" only as the user's variable name;
   render; R CMD check.
6. **Notes.** Memory; `dev/workspace-code-plan.md` marked as superseded
   in part; in tidygenerics, `dev/conventions.md` (still describes the
   workspace function that tidygels dropped, and tidycyto's object) and
   `dev/verb-registry.md`.

Steps 1 to 4 belong together: the package doesn't work between them, so
they are one change, tested at the end of each step.

Done in steps 1 to 4:

- **Internally** the entries are still the five tibbles (class
  `tidycyto_workspace`, unexported), attached to the samples as an
  attribute, with three new fields: `input` (the expression `cyto_data()`
  was given), `start` (`"files"`, `"none"` or a sample name) and
  `start_spillover` (that matrix's table). The `workspace_name` attribute
  is gone. The verbs still accept bare entries, for the gadget and the
  tests; users can't make them.
- **A matrix** given to `cyto_data(spillover =)` or
  `adjust_compensation()` starts from `"none"`, so all its values print.
  `adjust_compensation()` sets the start, like `cyto_data(spillover =)`,
  and takes `"files"` too.
- **The code** is `name <-`, then `cyto_data(input)` and the entries, each
  on its own line; data without entries prints on one line
  (`workspace <- cyto_data(fcs)`). Header `# Data from edit_data(name)`;
  class `data_code`. Opened on an expression, the code assigns to
  `workspace` and says so; samples given as code print as `samples`, with
  a message to define them above.
- **`edit_data()`** is a generic with a `cyto_tbl` method; plain samples
  and other objects are errors. On opening, channels without a setting get
  an estimated width (`estimate_missing_channels()`); existing settings
  stay. The compensation tab's "Replace it with" sets the start.
- **Printing**: the header says "Cytometry samples" or "Cytometry data",
  with gates and compensation; data with populations prints the gating
  tree below the samples.
- **Plain samples**: quick looks (`plot_events()`, `get_events()`,
  `plot_compensation()` without a population) work as before; verbs,
  `get_frequencies()`, `get_mfi()`, `plot_gating_scheme()`,
  `check_data()` and `edit_data()` stop with a hint to `cyto_data()`.
- `compute_spillover(data =)`: gates for `population` from `data`, else
  from `controls` if they are data.
- Tests: 742 expectations pass; round trips run the printed code with a
  stand-in `cyto_data()`, so entries on any channels can be tested; one
  test runs the code on real samples. R CMD check: 0 errors, 0 warnings.
  Checked in the browser: the gadget opens on the README demo, and "Copy
  code" printed `my_workspace <- cyto_data(fcs) |> ...` with the estimated
  widths and a typed spillover value.
- Not yet: internal file names
  (`R/edit-workspace.R`, `R/workspace-code.R`, tests) keep the old words.

Done in step 5 (README):

- "Gates and populations" became "The data of an analysis": `workspace <-
  cyto_data(samples) |> add_gate(...)`, printed with its header and gating
  tree. The plots before it stay quick looks on plain `samples`; every
  analysis after it uses `workspace`.
- "The workspace in the script" became "The data in the script" (three
  blocks: inputs, data, analysis; the first run; what `cyto_data()`
  estimates: nothing). "Alternative workspaces" became "Alternative
  analyses" (a second data object); "Checking a workspace" uses
  `check_data()`; the compensation section describes the starting matrix.
- "My workflow": `my_fcs` and `my_workspace`, the block exactly as
  `edit_data(my_workspace)` prints it (same frequencies as before).
- The gating example no longer estimates widths, so its axes use the
  default logicle width; the plots still read well.
- Rendered without errors; no old function names left.

Done in step 6:

- tidygenerics `dev/conventions.md`: "The data object" describes the form
  tidygels and tidycyto share (replacing the passages that said tidycyto
  keeps a workspace object); the function is marked as the earlier plan,
  open for tidymontage; status table, Decided and Open decisions updated.
- tidygenerics `dev/verb-registry.md`: `is_workspace()` gone from the
  predicates; a "tidycyto follows the data object" block next to
  tidygels'; "Changes in tidycyto" rewritten as done.
- Memory notes; `dev/workspace-code-plan.md` marked as superseded in part.

## Open

- **`edit_data()`** is a working name, as in tidygels (it could clash with
  other packages; `edit_cyto_data()` is the fallback). `cyto_data()` is
  decided.
- **Large experiments**: unchanged from the workspace plan (one
  `adjust_gate()` per shape).
