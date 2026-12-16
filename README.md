<p align="center">
  <img src="assets/icon.svg" alt="Myelometry" width="160" height="160" />
</p>

<h1 align="center">Myelometry</h1>

Companion code for the chapter *A Standard Workflow for Analysing Myelination in
Transmission Electron Micrographs: From Curated Segmentation to Statistical
Analysis in R* (Neuromethods, Springer; in preparation).

It takes a table of segmented myelinated fibres, from any segmentation tool, and runs
the chapter's standard analysis procedure:
1. quality control of profiles and images;
2. per-fibre measures (axon and myelin g-ratios, myelin and inner-tongue thicknesses, diameters, density);
3. an individual analysis showing every animal side by side;
4. animal-level group comparisons (Welch t-test, Holm adjustment per biological block, nested mixed-model cross-checks), size-matched g-ratio, extended morphometry, and optional inner-tongue and myelination-curve modules.

## Getting started

### With an AI coding assistant (recommended)

Open an AI coding assistant (Claude Code, Codex, Gemini/Antigravity, Cursor, etc.) and let it handle **both installation and study analysis from scratch**—no prior R or terminal setup is needed. Point it to this repository and ask in plain language (in English or your own language):

> *"Clone `https://github.com/Gonzalo-GarciaMartin/myelometry`, install everything it needs, verify the setup, and help me analyse my TEM quantification files in `<path>`."*

Or, to install the workflow and try it on the bundled simulated sample first:

> *"Clone `https://github.com/Gonzalo-GarciaMartin/myelometry`, install everything it needs, and render the sample report."*

Guided by [`AGENTS.md`](AGENTS.md) and [`.agents/skills/onboard-study/SKILL.md`](.agents/skills/onboard-study/SKILL.md), the assistant checks R (≥ 4.4), Pandoc, and Cairo (asking before any system-level install), restores the pinned R packages via `renv::restore()`, verifies the installation with `Rscript tests/run_tests.R`, then inspects your raw exports, drafts the minimal CSVs and external `config.yml`, asks only to confirm the draft and supply missing study details (such as control group, pixel size, or image area), and renders the report outside the repository.

### Manual installation

#### Requirements

- **R 4.4 or later** (<https://cran.r-project.org/>).
- **Pandoc** (for rendering `analysis.Rmd` to HTML). Bundled with RStudio; for command-line rendering outside RStudio, install Pandoc (<https://pandoc.org/>) and verify with `Rscript -e "cat(rmarkdown::pandoc_available(), '\n')"`.
- **Optional:** RStudio or any editor rendering R Markdown.
- On Windows, no compiler is needed for pinned packages; if `renv::restore()` asks for Rtools, install the version matching your R.

#### Steps

1. Clone or download this repository and open a terminal in its root folder:
   ```sh
   git clone https://github.com/Gonzalo-GarciaMartin/myelometry.git
   cd myelometry
   ```
2. Install pinned package versions into a project library (does not touch other projects):
   ```sh
   Rscript -e "renv::restore()"
   ```
   If `renv` is missing: `Rscript -e "install.packages('renv')"`.
3. Check the installation (runs the core test suite: unit tests, pipeline checks, and a full sample report render):
   ```sh
   Rscript tests/run_tests.R
   ```
   Ends with `[ FAIL 0 | ...]` when successful.
4. Optional: render the companion analysis report on sample data (`output/analysis.html`, `output/results/`, and `output/figures/`):
   ```sh
   Rscript -e "rmarkdown::render('analysis.Rmd', output_dir = 'output')"
   ```

<details>
<summary>Troubleshooting</summary>

- **"Run this from the repository root"**: tests resolve paths from the current folder. Change into the folder with `README.md` and run again.
- **"pandoc version ... is required"**: install Pandoc or run from RStudio's terminal / point `RSTUDIO_PANDOC` to your Pandoc directory.
- **Cairo PDF device error when saving figures**: `save_fig()` writes Cairo PDFs via `grDevices::cairo_pdf`; on Linux/macOS, ensure Cairo/XQuartz support is available (`capabilities("cairo")` should be `TRUE`).
- **A package fails to install**: run `Rscript -e "renv::diagnostics()"` and check that your R version meets `renv.lock`.

</details>

### Manual study setup

1. **Create an external folder** outside the repository (`data/`, `output/`, `config.yml`; keep `data/sample/` untouched).
2. **Prepare UTF-8 CSVs** in `data/` with areas in **µm²** (`animals.csv`, `images.csv`, `fibres.csv`, optional `unmyelinated.csv`) following [`docs/fibre-table.md`](docs/fibre-table.md) (see [`data/sample/`](data/sample/) for an example; for AimSeg `*_Results.tsv` exports, use `read_aimseg()` and `write_fibre_tables()` in [`R/read_aimseg.R`](R/read_aimseg.R)).
3. **Copy [`config.yml`](config.yml)** outside the repo and adjust `data_dir`, `output_dir`, `groups`, `qc$untraced_axon_floor_um2`, `size_match$scale`, and `size_classes$breaks_um` (relative `data_dir` and `output_dir`, e.g. `"data"` and `"output"`, resolve relative to the external `config.yml`'s folder).
4. **Render report or export tables**:
   ```sh
   Rscript -e "rmarkdown::render('analysis.Rmd', output_dir = '/path/to/out', params = list(config = '/path/to/config.yml', output_dir = '/path/to/out'))"
   ```
   Or export tables via R:
   ```r
   source(file.path("R", "load.R")); source_library("R")
   cfg <- read_config("/path/to/config.yml"); res <- run_analysis(cfg)
   write_results(res, file.path(cfg$output_dir, "results"))
   ```
   For designs with >2 groups, run planned pairwise comparisons against control in separate folders (adjusting for multiplicity) or use a multi-group model outside this template.

## Optional modules and pitfall simulations

- **Inner region (`inner_area_um2` in `fibres.csv`):** enables compact myelin g-ratio, compact-myelin thickness, and inner-tongue outputs (`has_inner = TRUE`).
- **Unmyelinated axons (`unmyelinated.csv`):** enables myelinated share, all-axon distribution, and `ln(diameter)` curves (`has_unmy = TRUE`).
- **Sample-truth check (`sections/99-sample-truth.Rmd`):** runs when `data_dir` is `data/sample` and both optional inputs are present.
- **Pitfall simulations:**
  ```sh
  Rscript scripts/run_pitfall_simulations.R --quick
  Rscript scripts/run_pitfall_simulations.R
  ```

## Outputs

Rendering `analysis.Rmd` writes all deliverables into `output_dir` (default `output/`):

- **`analysis.html`** — self-contained HTML report covering QC, individual animals, and group comparisons.
- **`results/`** — spreadsheet-ready summary and test tables saved as both `.csv` and `.xlsx`.
- **`figures/`** — publication figures saved as both Cairo `.pdf` and 300-dpi `.png`.

## Licence and citation

MIT License ([`LICENSE`](LICENSE)). Please cite the chapter and this repository ([`CITATION.cff`](CITATION.cff)).
