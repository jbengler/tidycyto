# Plan: compensation in the workspace

Status: done (2026-11-29), all seven steps.
Since 2026-12-08 the spillover table is sparse and the workspace is code,
not CSV files (see dev/workspace-code-plan.md); the CSV parts below are
history. Still open: validation on real
single-stain controls (dev/validation-todo.md), a scatter gate for controls
in the gadget, and the items under "Open for later".

Decided while building steps 1 to 3:

- **No compensation is an empty `spillover` table**, not an identity matrix:
  simpler, and just as explicit (`"not compensated"` when printed).
- **Without a workspace, each file's own matrix is used**, like transforms
  are estimated without a workspace. That only affects quick looks right
  after `read_fcs()`; everything that needs a workspace (frequencies, MFIs,
  populations, gates) uses the workspace's matrix.
- `get_file_spillover(samples, sample)` returns the matrix stored in a file;
  `new_workspace(samples, spillover =)` chooses the starting matrix (a
  sample name, a matrix or `"none"`) when the files differ.
- Step 4: the tabs sit in the title bar and are switched in the browser
  (R hears of it through `input$tab`); the grid is a PNG of exactly the
  layout's size, so a click maps to a panel by position; values are typed
  in percent and apply after a pause (checked by `adjust_spillover()`).
- Step 5: `compute_spillover(controls, primary, negative, positive,
  population, workspace)` returns the matrix with an attribute `"controls"`
  (per control: primary detector, positive and negative counts,
  separation). Primary detectors: given, else the longest detector name in
  the sample or Diva tube name, else the brightest detector relative to the
  other controls. Negatives: an unstained control (named, or found by
  "unstained"), else each control's dimmest quarter. A control needs at
  least 5 SD between positive and negative medians, the SD estimated from
  the unstained control or the control's lower tail. Tested on synthetic
  controls only; real controls still needed (see validation-todo.md).
- Step 6: `edit_workspace(samples, controls = controls)`. The compensation
  tab gets a controls section (negative, positive %, "Compute from
  controls") and switches its middle between the samples' grid and the
  controls (one uncompensated histogram per control in its primary
  detector, cut-offs marked). Each control's detector can be set on the
  right. `analyse_controls()` (internal) records a problem per control
  instead of stopping, so the gadget shows all at once; computing then
  goes through `compute_spillover()` and refuses on any problem. Not in the
  gadget yet: restricting controls to a scatter gate (`population =`).
- Step 7: `?workspace_format` specifies every file and column of a saved
  workspace (units, boundaries, quadrant codes, the spillover orientation),
  linked from `new_workspace()`, `write_workspace()` and the compensation
  help; README updated throughout.
- `plot_compensation()` returns a tidylayouts grid of `plot_events()` panels,
  not a single tidyplot: every channel has its own transform, and ggplot
  facets share one transform per axis.

## Goal

Compensation is a decision made by hand, like gates, so it belongs in the
workspace: saved with it, sent to collaborators with it, and applied
everywhere events are read. tidycyto gets the tools to judge a compensation
(N×N plots), to change it by hand, and to compute it from single-stain
controls, in a compensation tab of `edit_workspace()`.

## Decisions

- **One spillover matrix per workspace.** Every sample is compensated with it.
  No per-sample or per-batch matrices for now.
- **Always explicit.** There is no implicit "use each file's own matrix"
  mode. A workspace started from samples copies the acquisition matrix from
  the files (the FCS `$SPILLOVER` / `SPILL` keyword) into the workspace. If the
  files carry different matrices, that stops with a message listing which
  files differ; the user then picks one or computes a new one. Data without a
  matrix (uncompensated, or unmixed spectral files) get the identity matrix,
  also stored explicitly.
- **Events stay raw.** Compensation leaves the events column. The workspace's
  matrix is applied whenever events are read: `plot_events()`,
  `get_frequencies()`, `get_mfi()`, `get_events()`, `plot_gating_scheme()`
  and the gadget.
- **Record the result, not the process.** The workspace stores only the
  matrix: no record of which controls, gates or method produced it, and no
  distinction between computed and hand-edited values. Compensation is
  judged by its result, in N×N plots, which anyone can recreate from samples
  plus workspace. Provenance can be added later as extra tables if needed.
- **Controls are a separate tibble**, `controls <- read_fcs("controls")`, used
  only while making the matrix. They never enter frequencies, and the
  analysis script does not need them.
- **The gadget gets two tabs at the very top**: Gating (always the default)
  and Compensation, each with the whole window. `edit_workspace(samples, tab
  = "compensation")` opens on the second.
- **Detector names, not channel names.** The matrix is keyed by detectors
  (`FITC-A`, `PE-A`), as in the FCS `$SPILLOVER` keyword, FlowJo and flowCore.
  Spillover is light from a fluorochrome into detectors, independent of the
  antibody; single-stain controls (beads especially) often carry no or other
  marker labels, while their detectors always match the samples'; a matrix
  stays valid across panels with the same fluorochromes; and renaming
  channels can't break it. Gates speak markers, compensation speaks
  detectors. Users still see marker names wherever samples are known
  ("CD4 (FITC-A)").
- Gates live in compensated space: changing the compensation changes which
  events fall into existing gates. The docs say so plainly.

## Workspace format

A fifth table, `spillover`, in long (tidy) form, saved as `spillover.csv`:

| from   | to   | value |
|--------|------|-------|
| FITC-A | PE-A | 0.124 |
| …      | …    | …     |

- Detector names (the FCS `$PnN` of the compensated parameters), as in the
  file's `$SPILLOVER` keyword. `from` is the detector of a fluorochrome's
  primary signal, `to` the detector it spills into.
- One row per pair of compensated detectors, diagonal included (always 1), so
  the matrix is complete and checkable. Validation: square, no missing
  pairs, diagonal 1, invertible.
- Applying the workspace to samples checks that the samples have every
  detector of the matrix (detectors the matrix doesn't name stay
  uncompensated, as with file matrices today).
- Full-precision numbers, like the other tables.

## API

| Function | What it does |
|---|---|
| `new_workspace(samples)` | also copies the acquisition matrix (or stops if the files differ) |
| `adjust_compensation(x, spillover)` | becomes a workspace verb (like `adjust_channel()`): `spillover` is a matrix, `"identity"`, or the name of a sample whose file matrix to take; `x` is a workspace or samples |
| `adjust_spillover(x, from, to, value)` | changes single values by hand; `from` and `to` are detectors, or channel names (`CD4`) when `x` is samples, translated through the samples' channels |
| `get_spillover(x)` | returns the workspace's matrix (as a matrix, with detector names) |
| `compute_spillover(controls, …)` | computes a matrix from single-stain controls (see below); returns a matrix to pass to `adjust_compensation()` |
| `plot_compensation(samples, channels = NULL)` | N×N grid of compensated channels, every channel against every other, as a tidyplot; `channels` narrows it to some |

`get_channels()` keeps its `compensated` column, now meaning "covered by the
workspace's matrix", and its `detector` column is the link between channel
names and the matrix.

## Computing from single-stain controls

Inputs: `controls`, one sample per fluorochrome (cells or beads), plus an
unstained control or an internal negative population.

1. **Primary detector per control**: from Diva's tube names ("FITC Stained
   Control" → `FITC-A`), else the brightest detector; correctable by hand in
   the gadget (and as an argument of `compute_spillover()`). Controls are
   matched to samples by detector, so their marker labels don't matter.
2. **Events**: a scatter gate (beads or cells), then the positive and negative
   populations in the primary channel. Automatic by default (for example the
   top and bottom of the primary channel within the scatter gate), adjustable
   with gates in the gadget.
3. **Values**: for control `i` and channel `j`,
   `(median_pos_j − median_neg_j) / (median_pos_i − median_neg_i)`, the
   classic method (as in flowCore). A robust regression method in the style
   of AutoSpill (Roca et al. 2021) can follow later.
4. **Checks**: `controls` must have the same detectors as `samples`; every
   compensated detector needs a control; a control without a clear positive
   population is reported.

## The compensation tab

- **Left**: the matrix's source and actions: take a file's matrix, identity,
  compute from controls (needs `controls`).
- **Middle (main area)**: either the N×N grid of the samples (pooled, or one
  sample, like the gating tab's "Draw on"), or the controls, one row per
  control with its primary channel and its positive and negative events.
- **Right**: the spillover values as a table, labelled with marker and
  detector ("CD4 (FITC-A)"). Clicking a pair in the grid selects its value;
  editing it redraws the grid at once.
- The browser only points and edits values; R checks, stores and draws, as in
  the gating tab. Switching to the gating tab shows the effect on gates.

## Steps

1. **Workspace table and verbs.** `spillover` table, read/write, validation;
   `new_workspace(samples)` copies the acquisition matrix; `adjust_compensation()`,
   `adjust_spillover()`, `get_spillover()` on the workspace.
2. **Apply it everywhere.** Events stay raw; every reader applies the
   workspace's matrix; the event cache is keyed by the matrix (as now by the
   events' matrix). Remove compensation from the events column.
3. **`plot_compensation()`.** The N×N grid as a tidyplot, usable in analysis
   scripts and supplements, with axes labelled by marker and detector.
4. **Gadget tabs.** Gating and Compensation tabs; the compensation tab with
   the matrix table and the N×N grid; hand edits.
5. **`compute_spillover()`.** From controls, classic method, with checks.
6. **Controls in the gadget.** `edit_workspace(samples, controls = controls)`;
   the controls view; primary channels and positive/negative events
   adjustable; recompute.
7. **Docs.** README section on compensation, the help pages, and the format
   description of `spillover.csv`.

Steps 1 to 3 are useful on their own (compensation becomes part of the
workspace and can be judged); steps 4 to 6 build the interactive part on top.

## Tests

- Round trip: `write_workspace()` / `read_workspace()` keeps the matrix
  exactly; validation rejects incomplete, non-unit-diagonal or singular
  matrices.
- Files with different matrices stop `new_workspace(samples)` with the list of
  files.
- Compensation from the workspace gives the same values as today's
  compensation from the file matrix, on the demo files.
- Controls with other (or no) marker labels than the samples still match by
  detector.
- `compute_spillover()` on synthetic controls with a known spillover recovers
  it.
- Cross-check with flowCore (`spillover()`, `compensate()`) on real controls,
  together with the open items in `dev/validation-todo.md`.

## Open for later

- Provenance of computed matrices (controls, gates, method), as extra tables.
- Per-sample or per-batch matrices.
- AutoSpill-style robust computation; spillover spread matrix as a quality
  measure.
- Import of FlowJo matrices (`.mtx`) and Gating-ML.
