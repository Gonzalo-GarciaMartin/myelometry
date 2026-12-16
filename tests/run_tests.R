# Runs the core verification suite from the repository root:
#   Rscript tests/run_tests.R
# Verifies core calculations, pipeline variants, and a full sample report render.
# Exits with a non-zero status if any test fails, so an agent can rely on it.

repo_root <- normalizePath(".")
if (!file.exists(file.path(repo_root, "docs", "fibre-table.md"))) {
    stop("Run this from the repository root (the folder with README.md).")
}

testthat::test_dir(
    file.path(repo_root, "tests", "testthat"),
    env = list2env(list(repo_root = repo_root)),
    stop_on_failure = TRUE
)
