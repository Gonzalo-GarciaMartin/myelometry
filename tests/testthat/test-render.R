# Core end-to-end verification: renders analysis.Rmd once on data/sample/
# and checks the offline HTML, result tables (.csv + .xlsx), and all 14 figures
# (.png + Cairo .pdf).

expected_figs_full <- c(
    "image_means.png",
    "axon_g_per_animal.png",
    "g_vs_diameter_per_animal.png",
    "axon_g_compartment.png",
    "myelin_g_compartment.png",
    "myelin_thickness.png",
    "inner_tongue.png",
    "myelinated_share.png",
    "myelination_curve.png",
    "all_axons_distribution.png",
    "axon_size.png",
    "size_distributions.png",
    "size_class_axon_g.png",
    "fibre_density.png"
)

test_that("analysis.Rmd renders end-to-end on the bundled sample", {
    old <- setwd(repo_root)
    on.exit(setwd(old), add = TRUE)

    out_dir <- tempfile("render_out_")
    on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    html_path <- rmarkdown::render(
        input       = file.path(repo_root, "analysis.Rmd"),
        output_dir  = out_dir,
        output_file = "analysis.html",
        params      = list(output_dir = out_dir),
        envir       = new.env(parent = globalenv()),
        quiet       = TRUE
    )
    expect_true(file.exists(html_path))

    res_dir <- file.path(out_dir, "results")
    fig_dir <- file.path(out_dir, "figures")
    expect_gt(length(list.files(res_dir, pattern = "\\.csv$")), 0L)
    expect_gt(length(list.files(res_dir, pattern = "\\.xlsx$")), 0L)
    expect_setequal(list.files(fig_dir, pattern = "\\.png$"), expected_figs_full)
    expect_setequal(list.files(fig_dir, pattern = "\\.pdf$"),
                    sub("\\.png$", ".pdf", expected_figs_full))

    html <- paste(readLines(html_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    for (heading in c(
        "1. Aim and data", "2. Quality control", "3. Individual analysis",
        "4. Myelin sheath", "5. Inner tongue", "6. Myelination",
        "7. Extended morphometry", "8. Summary and joint interpretation",
        "Recovery of sample ground truth"
    )) {
        expect_true(grepl(heading, html, fixed = TRUE), info = heading)
    }
    for (ui in c("tem-hero", "tem-kpi-grid", "tem-report-meta", "tem-lightbox", "tem-rail-mini")) {
        expect_true(grepl(ui, html, fixed = TRUE), info = ui)
    }

    head_html <- sub("</head>.*", "", html)
    expect_true(grepl('rel="icon"', head_html, fixed = TRUE))
    expect_true(grepl("data:image/svg+xml;charset=utf-8,", head_html, fixed = TRUE))
    expect_false(grepl('<(?:script|link)[^>]+(?:src|href)=["\']https?://', html, perl = TRUE))
    expect_false(grepl('@import\\s+url\\(["\']?https?://', html, perl = TRUE))
    expect_false(grepl("data:image/png;base64,", html, fixed = TRUE))
    expect_true(grepl("From curated segmentation to statistical analysis in R", html, fixed = TRUE))
    expect_false(grepl("Animal-Level", html, fixed = TRUE))
    expect_false(grepl("\\bhistogram\\b", html, ignore.case = TRUE))
    expect_true(grepl('replace(/\\s+/g, " ")', html, fixed = TRUE))
})
