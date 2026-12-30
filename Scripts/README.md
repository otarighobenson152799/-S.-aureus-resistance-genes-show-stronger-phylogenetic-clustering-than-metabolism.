# Scripts

This directory separates **panel entry scripts** from the shared **master**
scripts. Every main panel and every supplementary figure has its own entry
script named with the exact manuscript figure/panel title.

## Layout

- `panels/` — 29 main-panel entry scripts, each named
  `Figure 1A_...py` through `Figure 5H_...py`.
- `supplementary/` — 5 supplementary-figure entry scripts, named
  `Figure S1_...py` through `Figure S5_...py`.
- `tables/` — the Supplementary Table S1 entry script.
- `masters/` — the current multi-panel master/data-preparation scripts. These
  are the code that actually performs figure generation; they are retained for
  provenance and internal reuse.
- `_panel_runner.py` and `panel_config.json` — shared dispatch and extraction
  configuration. Entry scripts call these; no entry script duplicates another.
- `Panel_INDEX.csv` and `Supplementary_INDEX.csv` in the parent directory map
  every output to its exact script.

## How to run

```bash
python "Scripts/panels/Figure 2A_Reaction divergence after CC adjustment.py"
```

The entry script regenerates the relevant master figure(s), extracts the
requested panel, and writes the exact-title PNG to `Panels/`. Supplementary
entry scripts write to `Supplementary/`; the table entry writes to `Tables/`.

## Reproducibility notes

- Master scripts resolve the project root from `SAUREUS_ROOT` or from the
  package location; set `SAUREUS_ROOT` if running outside the original project
  tree.
- The data and intermediate results are not duplicated in this figure package;
  the master scripts expect the project's `results/` and `figures/source_data/`
  directories.
- Figure 2 and 3 panels are exported by the master/export pair (35+36 and
  51+53). Figures 1, 4 and 5 panels are extracted with the crop coordinates in
  `panel_config.json`, using 72_export_main_panels.py's coordinates.
- `_panel_runner.py` runs a master in a subprocess, so each entry script is
  independent; repeated invocations simply regenerate the same outputs.
- The entry scripts do not alter data, statistical analyses, or reported
  values. They only render and extract existing outputs.
