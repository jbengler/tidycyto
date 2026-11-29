# Validation to-do: cross-check against reference implementations

Status: **open**, waiting for FCS files from other instruments (noted 2026-11-26).

tidycyto's FCS reader, compensation and logicle transform are written from the
specifications and tested on synthetic files plus one instrument (BD LSRII /
FACSDiva 8, FCS 3.0, float data, identity spillover). They have not been
compared with an established implementation on real files. A reader that
silently misreads a file is the worst failure this package can have, so this
must be done before tidycyto is used for published numbers.

## Files needed

At least one FCS file each from:

- [ ] Cytek Aurora (unmixed export, many channels, spectral naming)
- [ ] Beckman Coulter CytoFLEX (CytExpert)
- [ ] Thermo Attune NxT
- [ ] BD FACSDiva with a real (non-identity) spillover matrix
- [ ] BD FACSymphony or another instrument writing FCS 3.1 / `$SPILLOVER`
- [ ] Sony (ID7000 or SH800), if available
- [ ] a file with integer data (`$DATATYPE I`), if any instrument still writes it
- [ ] a file larger than 100 MB (data offsets stored in TEXT, not HEADER)
- [ ] single-stain compensation controls (cells and beads) with the samples
  they belong to

Keep them out of git (local folder, like `demo_files/`); tests skip when the
folder is missing.

## Tests to write

Compare with flowCore (Bioconductor) in tests that run only when flowCore and
the files are available (`skip_if_not_installed("flowCore")`), so flowCore
never becomes a dependency:

1. **Raw values:** `event_matrix()` without compensation equals
   `flowCore::exprs(read.FCS(file, transformation = FALSE, truncate_max_range = FALSE))`,
   exactly, for every file.
2. **Keywords and channels:** `$PnN`, `$PnS`, `$PnR`, `$TOT`, `$PAR` match
   `flowCore::keyword()` / `parameters()`.
3. **Spillover:** `fcs_spillover()` equals `flowCore::spillover()` (same
   orientation: rows = dyes, columns = detectors).
4. **Compensation:** compensated values equal `flowCore::compensate()` with the
   file's matrix.
5. **Logicle:** `transform_logicle(t, w, m, a)$transform()` equals
   `flowCore::logicleTransform(w, t, m, a)` on a grid of values, including
   negatives and values above `t`; `estimate_logicle()` compared with
   `flowCore::estimateLogicle()` (expect agreement in method, not necessarily
   identical numbers; document any difference).
6. **Spillover from controls:** `compute_spillover(controls)` compared with
   `flowCore::spillover()` on real single-stain controls (cells and beads,
   with and without an unstained control), and with the matrix the
   instrument software computed from the same controls (the files'
   `$SPILLOVER`). Needs a set of single-stain controls with their samples.
7. **Arcsinh:** `transform_arcsinh(cofactor)` equals
   `flowCore::arcsinhTransform(a = 0, b = 1 / cofactor, c = 0)`.

Optional, once FlowJo `.wsp` import exists: frequencies from a FlowJo workspace
versus `get_frequencies()` on the same gates (via CytoML / flowWorkspace).

## Known differences to document

- Gate boundaries: tidycyto includes the lower and excludes the upper bound of
  intervals, rectangles and quadrants. Check FlowJo's convention; matters only
  for quantised (integer-valued) channels.
