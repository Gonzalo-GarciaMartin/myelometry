---
name: onboard-study
description: Install and verify Myelometry (R >= 4.4, Pandoc, renv packages, tests) and guide a researcher from raw TEM quantification exports (AimSeg *_Results.tsv, AxonDeepSeg, MyelTracer, MyeliMetric, Fiji/ImageJ Results, or custom CSV/Excel spreadsheets) to minimal fibre tables, external config.yml, and a rendered report. Use whenever a user asks to install, set up, test, or run Myelometry.
---

# Onboard a TEM Myelination Study

Check prerequisites and install `myelometry`'s pinned R environment, convert any TEM myelin segmentation export into minimal UTF-8 fibre tables (`fibres.csv`, `animals.csv`, `images.csv`, and optional `unmyelinated.csv`) and an external `config.yml`, validate them, and render the HTML report outside `myelometry` so `data/sample/` stays untouched.

## Step 1 — Check environment, install dependencies, and pick `<study_dir>`

1. **Check prerequisites:**
   - **R ≥ 4.4:** `Rscript --version`.
   - **Pandoc:** `Rscript -e "cat(rmarkdown::pandoc_available(), '\n')"` (or `pandoc --version`; check `RSTUDIO_PANDOC` if RStudio is installed).
   - **Cairo support (Linux/macOS):** `Rscript -e "cat(capabilities('cairo'), '\n')"`.
2. **Install missing system tools (always ask the user's permission before running any system-wide install):**
   - **Windows:** `winget install RProject.R` and `winget install JohnMacFarlane.Pandoc` (or CRAN / Pandoc installers; install Rtools only if `renv::restore()` asks for compilation).
   - **macOS:** `brew install --cask r` and `brew install pandoc` (plus XQuartz if Cairo is unavailable).
   - **Linux (Debian/Ubuntu):** `sudo apt install r-base pandoc libcairo2-dev` (or CRAN repository for R ≥ 4.4).
   - Refresh or restart the shell `PATH` if R or Pandoc was just installed.
3. **Restore pinned R packages and verify** from the `myelometry` root:
   ```sh
   Rscript -e "if (!requireNamespace('renv', quietly = TRUE)) install.packages('renv'); renv::restore(prompt = FALSE)"
   Rscript tests/run_tests.R
   ```
   Do not analyse data until `tests/run_tests.R` passes with `[ FAIL 0 | ...]` (see [`../../../README.md#manual-installation`](../../../README.md#manual-installation) for troubleshooting). If the user only asked to install and try the bundled sample, render the sample report and stop here:
   ```sh
   Rscript -e "rmarkdown::render('analysis.Rmd', output_dir = 'output')"
   ```
4. **Collect raw exports and pick external `<study_dir>`** outside `myelometry` (using `<study_dir>/data/`, `<study_dir>/output/`, and `<study_dir>/config.yml`) so private data stay out of the repository and `data/sample/` remains untouched.

*Done when:* environment checks and `tests/run_tests.R` pass (and, for a user study, raw export path(s) and `<study_dir>` outside `myelometry` are confirmed).

## Step 2 — Inspect the raw files first

Inspect a sample of the raw files before writing any conversion code:
- **Layout & file mapping:** how files correspond to images and animals, and whether zero-fibre images exist.
- **Headers & units:** whether measurements are areas (`µm²` or `px²`), diameters (`µm` or `px`), or sheath thickness.
- **Compartments:** 3-compartment (axon, inner region, outer fibre) vs 2-compartment (axon + outer fibre only).
- **Unmyelinated axons:** whether a separate export or class records unmyelinated axons, and whether they were traced on all images or only a subset (`unmyelinated_traced` `0`/`1`).
- **Magnification uniformity:** verify all images share a single magnification; stop and ask if mixed magnifications are present, because pooling magnifications distorts resolution limits and densities.
- **Lower area tail:** examine the ~15 smallest positive non-edge axon areas to recommend a dataset-appropriate `qc$untraced_axon_floor_um2`.
- **Explicit group column check:** check whether a column explicitly gives experimental groups (never infer group membership from folder or file names).

*Done when:* raw schema, units, compartment count, magnification uniformity, lower area tail, and group status are documented.

## Step 3 — Confirm draft and collect missing facts

Present a plain-language draft summary in the researcher's language and collect unstated facts:
1. **Group assignment & reference level (exactly two groups per run):** confirm or complete the `animal_id -> group` table and identify `groups$reference`. For >2 conditions, offer two paths: (a) planned pairwise comparisons against the control in separate `<study_dir>/<comparison>/` folders (adjusting for multiplicity), or (b) pause for a multi-group model outside this template. Never pool groups or silently drop conditions.
2. **Pixel size (`µm/px`) & calibrated area (`area_um2`):** required whenever any area or diameter is in pixels (`area_um2 = area_px * pixel_size_um^2`).
3. **Compartment & diameter formulas:**
   - For 2-compartment tools, omit `inner_area_um2` from `fibres.csv`; never duplicate `axon_area_um2`.
   - When diameters or thickness are reported instead of areas, confirm $A = \pi (d / 2)^2$ and $d_{\text{fibre}} = d_{\text{axon}} + 2 \cdot \text{thickness}$ before converting.
4. **Edge flag encoding, coverage, & QC/display defaults:** confirm how border-touching profiles are marked, whether unmyelinated axons (if traced) cover all images or only a subset (`unmyelinated_traced` in `images.csv`), `qc$untraced_axon_floor_um2`, `size_match$scale` (`"linear"` default or `"log"` when calibres differ markedly), `breaks_um` (`null` default), and optional group colours.

*Done when:* every unknown parameter has an explicit user-confirmed value.

## Step 4 — Generate & validate external UTF-8 CSVs and `config.yml`

1. Keep raw data, conversion scripts, and output CSVs outside `myelometry` in `<study_dir>/data/` following [`../../../docs/fibre-table.md`](../../../docs/fibre-table.md).
   - **AimSeg (`*_Results.tsv`):** build an explicit manifest (`file`, `animal_id`, `image_id`, `area_um2`) and `animals.csv`, then run `read_aimseg()` and `write_fibre_tables()` from [`../../../R/read_aimseg.R`](../../../R/read_aimseg.R) (passing `pixel_size_um` only if areas are in pixels).
   - **Other tools:** write a reproducible R or Python script preserving IDs as character strings (`animal_id`, `image_id`, `fibre_id`, `axon_id`), ensuring globally unique `image_id`, including zero-fibre images, emitting `unmyelinated_traced` (`0`/`1`) when subset-traced, and keeping **every** segmented profile intact before QC.
2. Validate against the contract:
   ```sh
   Rscript -e "source('R/load.R'); source_library('R'); print(check_fibre_tables(read_fibre_tables('<study_dir>/data')), n = Inf)"
   ```
   Fix every `FAIL` row until 0 remain, and confirm all `WARN` rows.
3. Write `<study_dir>/config.yml` modeled on [`../../../config.yml`](../../../config.yml) (relative `data_dir` and `output_dir` in `<study_dir>/config.yml`, e.g. `"data"` and `"output"`, resolve relative to `<study_dir>`) and validate it:
   ```sh
   Rscript -e "source('R/load.R'); source_library('R'); invisible(read_config('<study_dir>/config.yml')); cat('OK\n')"
   ```

*Done when:* CSVs pass with 0 `FAIL` checks, `config.yml` passes `read_config()`, and data remain outside the repository.

## Step 5 — Render outside the repo and walk through QC first

1. Render the HTML report without writing inside the repository:
   ```sh
   Rscript -e "rmarkdown::render('analysis.Rmd', output_dir = '<study_dir>/output', params = list(config = '<study_dir>/config.yml', output_dir = '<study_dir>/output'))"
   ```
2. Report deliverables (`<study_dir>/output/analysis.html`, `results/`, `figures/`).
3. Walk through Section 2 quality-control counts first (null, untraced, edge, impossible profiles, and `WARN` checks) before summarising findings.

*Done when:* outputs exist in `<study_dir>/output` and the QC summary has been presented.

## Tool-Mapping Reference

| Tool | Compartments | Typical export & units | `inner_area_um2` | Conversion notes |
|---|---|---|---|---|
| **AimSeg** | 3 (axon, inner region, fibre) | Per-image `*_Results.tsv` (`µm²` if calibrated) | Present (`Inner Region Area`) | Use `read_aimseg()` + `write_fibre_tables()` directly with an explicit manifest and `animals.csv`. |
| **AxonDeepSeg** | 2 (axon, myelin -> fibre = axon + myelin) | Per-image morphometrics CSV/Excel (`µm²` or `px`) | Absent (omit column) | Inspect header for axon/myelin areas or diameters (`µm` vs `px`); derive `fibre_area_um2` from axon + myelin area if fibre area is not exported; verify edge flag. |
| **MyelTracer** | 2 (axon, outer fibre) | Summary CSV/Excel (`px` or `µm`) | Absent (omit column) | Inspect header for areas vs diameters and unit scale; convert pixels via confirmed `pixel_size_um` and verify border-exclusion convention. |
| **MyeliMetric** | 2 (axon, outer fibre; check version export) | Per-image or batch CSV/Excel | Absent unless 3-mask export | Inspect exported columns for areas vs diameters, unit calibration, and whether edge profiles were already excluded or flagged. |
| **Fiji / ImageJ Results** | Tool/macro dependent (paired ROIs or single table) | `Results.csv` (`Area` in `µm²` or `px²`, `Label`) | Present only if inner ROI was traced | Confirm image calibration (`Set Scale`), how `Label` pairs axon/inner/fibre ROIs per fibre, and how edge ROIs are marked. |
