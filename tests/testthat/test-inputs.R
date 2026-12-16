source(file.path(repo_root, "R", "load.R"))
source_library(file.path(repo_root, "R"))

test_that("read_config reads config.yml defaults and rejects invalid settings", {
    old <- setwd(repo_root)
    on.exit(setwd(old), add = TRUE)

    cfg <- read_config(file.path(repo_root, "config.yml"))
    expect_equal(cfg$data_dir, "data/sample")
    expect_equal(cfg$groups$reference, "Control")
    expect_equal(cfg$groups$levels, c("Control", "Hypomyelination"))
    expect_equal(cfg$qc$untraced_axon_floor_um2, 0.0071)
    expect_equal(cfg$size_match$scale, "linear")
    expect_equal(cfg$size_classes$n_classes, 4L)
    expect_null(cfg$size_classes$breaks_um)

    tmp_files <- character(0)
    on.exit(unlink(tmp_files), add = TRUE)
    write_cfg <- function(pattern, replacement) {
        f <- tempfile(fileext = ".yml")
        tmp_files <<- c(tmp_files, f)
        writeLines(sub(pattern, replacement, readLines(file.path(repo_root, "config.yml"))), f)
        f
    }

    expect_error(read_config(write_cfg('^  reference: .*', '  reference: "MissingGroup"')),
                 "must appear in groups\\$levels")
    expect_error(read_config(write_cfg('^  scale: .*', '  scale: "bogus_scale"')),
                 "size_match\\$scale")
    expect_error(read_config(write_cfg('^  breaks_um: .*', '  breaks_um: [0.9, 0.5, .inf]')),
                 "size_classes\\$breaks_um")
    expect_error(read_config(write_cfg('^  edge_weight_density: .*', '  edge_weight_density: false')),
                 "edge_weight_density")
    expect_error(read_config(write_cfg('^    Control: .*', '    Control: "not_a_color"')),
                 "invalid colour")
})

test_that("read_config resolves relative paths against an external config directory", {
    ext_dir <- tempfile("ext_cfg_")
    dir.create(file.path(ext_dir, "data"), recursive = TRUE)
    on.exit(unlink(ext_dir, recursive = TRUE), add = TRUE)

    cfg_lines <- readLines(file.path(repo_root, "config.yml"))
    cfg_lines <- sub('^data_dir: .*', 'data_dir: "data"', cfg_lines)
    cfg_lines <- sub('^output_dir: .*', 'output_dir: "output"', cfg_lines)
    ext_cfg <- file.path(ext_dir, "config.yml")
    writeLines(cfg_lines, ext_cfg)

    old <- setwd(repo_root)
    on.exit(setwd(old), add = TRUE)

    cfg_ext <- read_config(ext_cfg)
    expect_equal(
        normalizePath(cfg_ext$data_dir, winslash = "/", mustWork = FALSE),
        normalizePath(file.path(ext_dir, "data"), winslash = "/", mustWork = FALSE)
    )
    expect_equal(
        normalizePath(cfg_ext$output_dir, winslash = "/", mustWork = FALSE),
        normalizePath(file.path(ext_dir, "output"), winslash = "/", mustWork = FALSE)
    )

    cfg_repo <- read_config(file.path(repo_root, "config.yml"))
    expect_equal(cfg_repo$data_dir, "data/sample")
    expect_equal(cfg_repo$output_dir, "output")
})

test_that("read_fibre_tables and check_fibre_tables validate sample tables and catch contract errors", {
    sample_dir <- file.path(repo_root, "data", "sample")
    tbls <- read_fibre_tables(sample_dir)
    expect_named(tbls, c("fibres", "animals", "images", "unmyelinated"))
    expect_type(tbls$fibres$animal_id, "character")
    expect_type(tbls$fibres$image_id, "character")
    expect_type(tbls$fibres$fibre_id, "character")
    expect_true("001" %in% tbls$fibres$fibre_id)

    checks <- check_fibre_tables(tbls)
    expect_false(any(checks$status == "FAIL"))

    # Sample showcase QC profiles in image M1_01
    m1 <- tbls$fibres[tbls$fibres$image_id == "M1_01", ]
    expect_true(all(unlist(m1[m1$fibre_id == "901", c("axon_area_um2", "fibre_area_um2")]) == 0))
    expect_lt(m1$axon_area_um2[m1$fibre_id == "902"], 0.0071)
    expect_gt(m1$inner_area_um2[m1$fibre_id == "903"], m1$fibre_area_um2[m1$fibre_id == "903"])
    expect_equal(m1$inner_area_um2[m1$fibre_id == "904"], m1$axon_area_um2[m1$fibre_id == "904"])

    # Absent unmyelinated.csv -> NULL; absent inner_area_um2 -> WARN; missing required col -> error
    no_unmy_dir <- tempfile("no_unmy_")
    dir.create(no_unmy_dir)
    on.exit(unlink(no_unmy_dir, recursive = TRUE), add = TRUE)
    file.copy(file.path(sample_dir, c("fibres.csv", "animals.csv", "images.csv")), no_unmy_dir)
    expect_null(read_fibre_tables(no_unmy_dir)$unmyelinated)

    nan_dir <- tempfile("nan_tbl_")
    dir.create(nan_dir)
    on.exit(unlink(nan_dir, recursive = TRUE), add = TRUE)
    writeLines(c("animal_id,group", "A1,Control"), file.path(nan_dir, "animals.csv"))
    writeLines(c("image_id,animal_id,area_um2", "I1,A1,10"), file.path(nan_dir, "images.csv"))
    writeLines(
        c("animal_id,image_id,fibre_id,axon_area_um2,inner_area_um2,fibre_area_um2,edge",
          "A1,I1,1,0.2,NaN,0.5,0"),
        file.path(nan_dir, "fibres.csv")
    )
    expect_no_warning(nan_tbls <- read_fibre_tables(nan_dir))
    expect_true(is.na(nan_tbls$fibres$inner_area_um2[1]))

    no_inner <- tbls
    no_inner$fibres$inner_area_um2 <- NULL
    chk_no_inner <- check_fibre_tables(no_inner)
    expect_equal(chk_no_inner$status[grepl("inner_area_um2", chk_no_inner$check)], "WARN")

    bad_req <- tbls
    bad_req$fibres$axon_area_um2 <- NULL
    expect_error(check_fibre_tables(bad_req), "Missing required column")

    # Contract violations report FAIL without stopping
    bad_tbls <- list(
        animals = tibble::tibble(animal_id = c("A1", "A1"), group = c("Control", "Control")),
        images  = tibble::tibble(
            image_id = c("I1", "I2"), animal_id = c("A1", "A1"),
            area_um2 = c(10, 10), unmyelinated_traced = c(0L, 2L)
        ),
        fibres  = tibble::tibble(
            animal_id = "A1", image_id = "I99", fibre_id = "1",
            axon_area_um2 = 0.2, fibre_area_um2 = 0.5, edge = 2
        ),
        unmyelinated = tibble::tibble(
            animal_id = "A1", image_id = "I1", axon_id = "U1",
            axon_area_um2 = 0.1, edge = 0
        )
    )
    bad_chk <- check_fibre_tables(bad_tbls)
    status_of <- function(pattern) bad_chk$status[grepl(pattern, bad_chk$check)]
    expect_equal(status_of("Animal IDs are unique"), "FAIL")
    expect_equal(status_of("Every fibre image_id exists"), "FAIL")
    expect_equal(status_of("Every fibre animal_id agrees with images\\.csv"), "PASS")
    expect_match(bad_chk$detail[grepl("Every fibre animal_id agrees with images\\.csv", bad_chk$check)],
                 "0 mismatch\\(es\\)")
    expect_equal(status_of("Edge flags in fibres\\.csv"), "FAIL")
    expect_equal(status_of("Unmyelinated-traced flags"), "FAIL")
    expect_equal(status_of("unmyelinated_traced == 1"), "FAIL")
})

test_that("read_aimseg parses AimSeg TSVs, preserves QC categories, scales pixels, and round-trips", {
    tmp <- tempfile("aimseg_")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

    make_tsv_df <- function(labels, axon_a, inner_a, fibre_a, edge) {
        to_d <- function(a) ifelse(is.finite(a) & a >= 0, 2 * sqrt(a / pi), NA_real_)
        d_ax <- to_d(axon_a)
        d_in <- to_d(inner_a)
        d_fb <- to_d(fibre_a)
        df <- tibble::tibble(
            "Label" = labels,
            "Axon Area (squared micron)" = axon_a,
            "Inner Region Area (squared micron)" = inner_a,
            "Fibre Area (squared micron)" = fibre_a,
            "Axon Diameter (micron)" = d_ax,
            "Inner Region Diameter (micron)" = d_in,
            "Fibre Diameter (micron)" = d_fb,
            "Myelin g-ratio" = ifelse(d_fb > 0, d_in / d_fb, NaN),
            "Axon g-ratio" = ifelse(d_fb > 0, d_ax / d_fb, NaN),
            "Edge" = edge
        )
        stopifnot(identical(names(df), aimseg_columns()))
        df
    }

    tsv_empty <- file.path(tmp, "007_01_Results.tsv")
    readr::write_tsv(make_tsv_df(character(0), numeric(0), numeric(0), numeric(0), integer(0)),
                     tsv_empty, na = "NaN")

    # 5 rows covering all 5 QC categories: null, edge, untraced, impossible, complete
    tsv_full <- file.path(tmp, "007_02_Results.tsv")
    readr::write_tsv(
        make_tsv_df(
            labels  = c("001", "002", "003", "004", "005"),
            axon_a  = c(0.000, 0.200, 0.004, 0.250, 0.300),
            inner_a = c(0.000, 0.240, 0.050, 0.650, 0.340),
            fibre_a = c(0.000, 0.480, 0.120, 0.500, 0.620),
            edge    = c(0L,    1L,    0L,    0L,    0L)
        ),
        tsv_full, na = "NaN"
    )

    px_scaled <- read_aimseg_file(tsv_full, "007", "007_02", pixel_size_um = 0.02)
    expect_equal(px_scaled$axon_area_um2[5], 0.300 * 0.02^2)

    tsv_extra <- file.path(tmp, "extra_Results.tsv")
    df_extra <- readr::read_tsv(tsv_full, show_col_types = FALSE)
    df_extra[["Notes"]] <- "extra"
    readr::write_tsv(df_extra, tsv_extra)
    expect_error(read_aimseg_file(tsv_extra, "007", "007_02", strict_header = TRUE))

    manifest <- tibble::tibble(
        file                = c(tsv_empty, tsv_full),
        animal_id           = c("007", "007"),
        image_id            = c("007_01", "007_02"),
        area_um2            = c(85.35, 85.35),
        unmyelinated_traced = c(0L, 1L)
    )
    animals <- tibble::tibble(animal_id = "007", group = "Control")

    tbls <- read_aimseg(manifest, animals = animals)
    expect_identical(nrow(tbls$images), 2L)
    expect_equal(tbls$images$unmyelinated_traced, c(0, 1))
    expect_identical(tbls$fibres$fibre_id, c("001", "002", "003", "004", "005"))

    classified <- classify_profiles(add_measures(tbls$fibres), floor_um2 = 0.0071)
    expect_identical(classified$category, c("null", "edge", "untraced", "impossible", "complete"))

    csv_dir <- file.path(tmp, "tables")
    write_fibre_tables(tbls, csv_dir)
    reloaded <- read_fibre_tables(csv_dir)
    expect_identical(reloaded$fibres$fibre_id, c("001", "002", "003", "004", "005"))
    expect_identical(reloaded$animals$animal_id, "007")
    expect_false(any(check_fibre_tables(reloaded)$status == "FAIL"))
})

test_that("add_measures, classify_profiles, qc_counts, and image_summary compute exact values", {
    area <- function(d) pi * (d / 2)^2
    meas <- add_measures(tibble::tibble(
        axon_area_um2  = c(area(0.4), area(0.5), area(0.6)),
        inner_area_um2 = c(area(0.6), area(0.5), area(0.4)),
        fibre_area_um2 = c(area(1.0), area(1.0), area(1.0))
    ))
    expect_equal(meas$axon_diam, c(0.4, 0.5, 0.6), tolerance = 1e-12)
    expect_equal(meas$axon_g, c(0.4, 0.5, 0.6), tolerance = 1e-12)
    expect_equal(meas$myelin_g, c(0.6, 0.5, 0.4), tolerance = 1e-12)
    expect_equal(meas$myelin_thickness, c(0.2, 0.25, 0.3), tolerance = 1e-12)
    expect_equal(meas$tongue_thickness, c(0.1, 0, 0), tolerance = 1e-12)
    expect_equal(meas$tongue_frac, c((area(0.6) - area(0.4)) / area(0.6), 0, 0), tolerance = 1e-12)

    no_inner_meas <- add_measures(tibble::tibble(axon_area_um2 = area(0.5), fibre_area_um2 = area(1.0)))
    expect_true(is.na(no_inner_meas$myelin_g) && is.na(no_inner_meas$tongue_frac))

    zero_m <- add_measures(tibble::tibble(
        axon_area_um2 = numeric(0), inner_area_um2 = numeric(0), fibre_area_um2 = numeric(0)
    ))
    expect_true(is.double(zero_m$axon_g) && is.double(zero_m$tongue_frac))

    expect_no_warning(neg_m <- add_measures(tibble::tibble(
        axon_area_um2 = -0.1, inner_area_um2 = 0.2, fibre_area_um2 = 0.4
    )))
    expect_true(is.na(neg_m$axon_diam) && is.na(neg_m$tongue_frac))

    # Strict QC priority: null > untraced > edge > impossible > complete
    prio <- tibble::tibble(
        axon_area_um2  = c(0,   0.001, 0.001, 0.2, 0.2, 0.2),
        inner_area_um2 = c(0.1, 0.1,   0.002, 0.5, 0.5, 0.3),
        fibre_area_um2 = c(0.2, 0.2,   0.001, 0.4, 0.4, 0.5),
        edge           = c(0,   1,     0,     1,   0,   0)
    ) |> add_measures() |> classify_profiles(floor_um2 = 0.0071)
    expect_equal(prio$category, c("null", "untraced", "untraced", "edge", "impossible", "complete"))

    animals <- tibble::tibble(animal_id = c("A1", "A2"), group = c("Control", "Treatment"))
    images  <- tibble::tibble(image_id = c("I1", "I2", "I3"), animal_id = c("A1", "A1", "A2"), area_um2 = rep(10, 3))
    fibres  <- tibble::tibble(
        animal_id      = rep("A1", 9),
        image_id       = c("I1", "I1", "I1", "I1", rep("I2", 5)),
        fibre_id       = as.character(1:9),
        axon_area_um2  = c(0,   0.001, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.25),
        fibre_area_um2 = c(0.2, 0.20,  0.10, 0.50, 0.50, 0.49, 0.50, 0.51, 0.85),
        edge           = c(0,   0,     0,    1,    0,    0,    0,    0,    0)
    ) |> add_measures() |> classify_profiles(floor_um2 = 0.0071)

    qc <- qc_counts(fibres, animals)
    expect_equal(qc$complete[qc$animal_id == "A1"], 5L)
    expect_equal(qc$edge[qc$animal_id == "A1"], 1L)
    expect_equal(qc$edge_pct[qc$animal_id == "A1"], 1 / (5 + 1) * 100)
    expect_true(is.na(qc$edge_pct[qc$animal_id == "A2"]))

    imgs <- image_summary(fibres[fibres$category == "complete", ], fibres, images, edge_weight = 0.5)
    expect_equal(imgs$n_complete[imgs$image_id == "I3"], 0L)
    expect_true(is.na(imgs$mean_axon_g[imgs$image_id == "I3"]))
    expect_equal(imgs$density[imgs$image_id == "I1"], (0 + 0.5 * 1) / 10)
})
