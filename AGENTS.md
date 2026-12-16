# AGENTS.md

Instructions for an AI agent that installs this repository, or uses it to analyse a
user's data. Humans: see `README.md`.

## What this repository does

It runs a fixed analysis of myelination from electron micrographs: from a table of
segmented fibres to a comparison of **exactly two** groups of animals. The procedure,
its terms and its reasons are in the chapter this repository accompanies. Do not change
the procedure to fit the data; change only the parameters exposed in `config.yml`.

## Architecture

- **`R/`**: modular analysis, statistics, plotting, and simulation functions loaded via
  `source("R/load.R"); source_library("R")`. `run_analysis(config)` computes every
  result in one list (`res`); `write_results(res, dir)` writes every result table.
- **`analysis.Rmd` + `sections/*.Rmd`**: `analysis.Rmd` runs `run_analysis()` and
  `write_results()` once in its `setup` chunk, then includes one child file per step
  (`01-data.Rmd` … `08-summary.Rmd`, with `05-inner-tongue.Rmd`, `06-myelination.Rmd`,
  and `99-sample-truth.Rmd` conditional; `04a-myelin-g.Rmd` is included inside
  `04-myelin-sheath.Rmd` when `has_inner` is `TRUE`). Children only format and plot
  `res`; they never compute state for another child or write CSV/XLSX tables.
- **Data-driven optional modules:** omitting `inner_area_um2` from `fibres.csv` disables
  myelin g-ratio, compact-myelin thickness, and inner-tongue outputs (`has_inner = FALSE`);
  omitting `unmyelinated.csv` disables the myelination step (`has_unmy = FALSE`).

## Install and check

If the user has not installed the environment yet, check R (≥ 4.4) and Pandoc first, ask permission before installing missing system tools (following [`.agents/skills/onboard-study/SKILL.md`](.agents/skills/onboard-study/SKILL.md) Step 1), and then run from the repository root:

```sh
Rscript -e "if (!requireNamespace('renv', quietly = TRUE)) install.packages('renv'); renv::restore(prompt = FALSE)"
Rscript tests/run_tests.R
```

The second command runs the core test suite (calculations, pipeline variants, and a full sample report render) and exits non-zero if any test fails. Do not analyse anything until it passes (see
[`README.md#manual-installation`](README.md#manual-installation) for troubleshooting).

## Analysing a user's data

When a researcher starts a new study, drops raw quantification files, or asks how to
configure the workflow on their own data, follow
[`.agents/skills/onboard-study/SKILL.md`](.agents/skills/onboard-study/SKILL.md)
(with [`docs/fibre-table.md`](docs/fibre-table.md) and
[`R/read_aimseg.R`](R/read_aimseg.R)). The skill inspects raw exports first, drafts the
study mapping, validates tables via `check_fibre_tables()`, writes the external
`config.yml`, and renders the report outside the repository without touching
`data/sample/`.

## Rules

- **The animal is the unit of replication.** Groups are compared on one value per
  animal (Welch t-tests on animal means, with Holm adjustment within each test family,
  plus nested mixed models as cross-checks). Never use Student's t-test or test pooled
  fibres or axons.
- **What is plotted matches what is tested.** Group lines (`group_lines()`), myelination
  curves, and diameter distributions are computed per animal first so every animal
  weighs the same regardless of fibre count.
- **Never invent a value.** A parameter the user has not given and the data do not
  contain is a question for the user.
- **Never drop profiles before quality control.** The analysis classifies every
  profile (null, untraced, edge, impossible, complete) and reports the counts.
- **Check image-to-image and animal-to-animal consistency before group comparisons.**
  Inspect Figure 2.1 and Section 3 visually rather than silently dropping profiles or
  images.
- **Keep the user's data out of this repository.** Write outputs to a folder the
  user chooses.

## Terms

The words below have one meaning here; use them exactly.

- **Fibre**: one myelinated axon profile (axon + inner region + myelin sheath).
- **Complete fibre**: a fibre that is not a null profile, an edge fibre or an
  untraced axon, and whose g-ratios lie between 0 and 1. The only fibres measured.
- **Axon g-ratio**: axon diameter ÷ fibre diameter (circle-equivalent). The primary
  outcome.
- **Myelin g-ratio**: inner-region diameter ÷ fibre diameter (equivalent to the
  classical two-compartment g-ratio isolating compact myelin).
- **Animal mean**: the mean of a quantity over one animal's complete fibres.

## Repository conventions

- Everything is in English: code, comments, documentation, commit messages.
- One file in `R/` per step or figure family; core calculations, pipeline variants, and report rendering are verified in `tests/testthat/`.
- `data/` holds only invented or simulated tables. Never add real measurements.
