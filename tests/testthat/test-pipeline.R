source(file.path(repo_root, "R", "load.R"))
source_library(file.path(repo_root, "R"))

sample_dir <- file.path(repo_root, "data", "sample")

sample_config <- function(data_dir = sample_dir) {
    cfg <- read_config(file.path(repo_root, "config.yml"))
    cfg$data_dir <- data_dir
    cfg
}

copy_sample <- function(drop_inner = FALSE, drop_unmy = FALSE, animals_fun = NULL,
                        dest_dir = tempfile("pipeline_sample_")) {
    dir.create(dest_dir, recursive = TRUE)
    file.copy(file.path(sample_dir, c("fibres.csv", "animals.csv", "images.csv", "unmyelinated.csv")), dest_dir)
    if (drop_inner) {
        f <- read.csv(file.path(dest_dir, "fibres.csv"), colClasses = "character", check.names = FALSE)
        f$inner_area_um2 <- NULL
        write.csv(f, file.path(dest_dir, "fibres.csv"), row.names = FALSE)
    }
    if (drop_unmy) {
        file.remove(file.path(dest_dir, "unmyelinated.csv"))
    }
    if (!is.null(animals_fun)) {
        a <- read.csv(file.path(dest_dir, "animals.csv"), colClasses = "character", check.names = FALSE)
        write.csv(animals_fun(a), file.path(dest_dir, "animals.csv"), row.names = FALSE)
    }
    dest_dir
}

res <- run_analysis(sample_config())

test_that("run_analysis returns documented structure, Holm families, sample truth, and exports results", {
    expect_named(res, c(
        "config", "flags", "groups", "animals", "animal_cols", "tables",
        "checks", "qc", "fibres", "images", "individual", "animal",
        "tests", "lmm", "size", "myelination"
    ))
    expect_true(res$flags$has_inner && res$flags$has_unmy && res$flags$is_sample)
    expect_false("n_groups_ok" %in% names(res$flags))
    expect_false("outcomes" %in% names(res$size))
    expect_false("atypical_summary" %in% names(res$qc))
    expect_false("atypical" %in% names(res$fibres))
    expect_true(all(c("breaks", "breaks_source", "labels", "class_means", "distribution") %in% names(res$size)))
    expect_identical(nrow(res$animals), 8L)
    expect_equal(res$groups$n_per_group, c(Control = 4L, Hypomyelination = 4L))
    expect_equal(res$animal$d_ref, median(res$fibres$axon_diam))

    expect_true(is.na(res$tests$sheath$p_holm[res$tests$sheath$key == "axon_g"]))
    sheath_sub <- dplyr::filter(res$tests$sheath, .data$role == "sheath")
    expect_equal(sheath_sub$p_holm, stats::p.adjust(sheath_sub$p, method = "holm"))
    expect_equal(res$tests$extended$p_holm, stats::p.adjust(res$tests$extended$p, method = "holm"))
    expect_equal(res$tests$tongue$p_holm, stats::p.adjust(res$tests$tongue$p, method = "holm"))
    expect_equal(res$myelination$all_tests$p_holm,
                 stats::p.adjust(res$myelination$all_tests$p, method = "holm"))

    # Sample ground truth features remain significant after Holm adjustment
    expect_lt(res$tests$sheath$p_holm[res$tests$sheath$key == "myelin_g"], 0.05)
    expect_lt(res$tests$tongue$p_holm[res$tests$tongue$key == "tongue_thickness"], 0.05)
    expect_lt(res$myelination$all_tests$p_holm[res$myelination$all_tests$key == "d50"], 0.05)

    out <- tempfile("results_")
    on.exit(unlink(out, recursive = TRUE), add = TRUE)
    stems <- write_results(res, out)
    expect_true(all(file.exists(file.path(out, paste0(stems, ".csv")))))
    expect_true(all(file.exists(file.path(out, paste0(stems, ".xlsx")))))
    expect_true(all(c("group_tests", "lmm_primary", "myelination_tests") %in% stems))
    expect_false(any(c("size_distribution_bins", "all_axons_distribution_bins") %in% stems))
    expect_true(all(c("size_distribution_class_tests", "size_distribution_quantile_tests",
                      "all_axons_class_tests") %in% stems))
})

test_that("without inner_area_um2 the inner-region modules and tables are omitted", {
    sub_dir <- copy_sample(drop_inner = TRUE)
    on.exit(unlink(sub_dir, recursive = TRUE), add = TRUE)

    r <- run_analysis(sample_config(sub_dir))
    expect_false(r$flags$has_inner)
    expect_false(r$flags$is_sample)
    expect_null(r$tests$tongue)
    expect_null(r$lmm$tongue)
    expect_null(r$individual$tongue)
    expect_false("myelin_g" %in% r$tests$main$key)

    out <- tempfile("results_")
    on.exit(unlink(out, recursive = TRUE), add = TRUE)
    stems <- write_results(r, out)
    expect_false(any(c("tongue_tests", "lmm_tongue", "group_mean_sd_myelin_g") %in% stems))
})

test_that("without unmyelinated.csv the myelination module and tables are omitted", {
    sub_dir <- copy_sample(drop_unmy = TRUE)
    on.exit(unlink(sub_dir, recursive = TRUE), add = TRUE)

    r <- run_analysis(sample_config(sub_dir))
    expect_false(r$flags$has_unmy)
    expect_null(r$myelination)

    out <- tempfile("results_")
    on.exit(unlink(out, recursive = TRUE), add = TRUE)
    stems <- write_results(r, out)
    expect_false(any(grepl("^(myelination_|myelinated_share|all_axons_)", stems)))
})

test_that("run_analysis supports log scaling, manual size breaks, unmyelinated_traced subsetting, and external path guard", {
    ext_root <- tempfile("ext_proj_")
    ext_sample <- file.path(ext_root, "data", "sample")
    on.exit(unlink(ext_root, recursive = TRUE), add = TRUE)
    copy_sample(dest_dir = ext_sample)

    imgs <- read.csv(file.path(ext_sample, "images.csv"), colClasses = "character", check.names = FALSE)
    imgs$unmyelinated_traced <- ave(seq_len(nrow(imgs)), imgs$animal_id,
                                    FUN = function(idx) ifelse(seq_along(idx) <= 2L, 1L, 0L))
    write.csv(imgs, file.path(ext_sample, "images.csv"), row.names = FALSE)

    traced_ids <- imgs$image_id[imgs$unmyelinated_traced == 1L]
    unmy <- read.csv(file.path(ext_sample, "unmyelinated.csv"), colClasses = "character", check.names = FALSE)
    unmy <- unmy[unmy$image_id %in% traced_ids, , drop = FALSE]
    write.csv(unmy, file.path(ext_sample, "unmyelinated.csv"), row.names = FALSE)

    cfg <- sample_config(ext_sample)
    cfg$size_match$scale <- "log"
    cfg$size_classes$breaks_um <- c(0.3, 0.5, 0.7, 0.9, Inf)
    r_sub <- run_analysis(cfg)

    expect_false(r_sub$flags$is_sample)
    expect_false(any(r_sub$checks$all$status == "FAIL"))
    expect_identical(r_sub$animal$scale, "log")
    expect_false(isTRUE(all.equal(r_sub$animal$values$size_matched_g, res$animal$values$size_matched_g)))
    expect_equal(r_sub$size$breaks_source, "config")
    expect_equal(r_sub$size$breaks, c(0.3, 0.5, 0.7, 0.9, Inf))
    expect_true(all(r_sub$myelination$share$per_animal$n_images == 2L))
    cov_row <- dplyr::filter(r_sub$checks$extra,
                             .data$check == "Unmyelinated tracing coverage across images")
    expect_identical(cov_row$status, "PASS")
})

test_that("run_analysis stops unless there are exactly two groups", {
    one <- copy_sample(animals_fun = function(a) {
        a$group <- a$group[1]
        a
    })
    on.exit(unlink(one, recursive = TRUE), add = TRUE)
    expect_error(run_analysis(sample_config(one)), "exactly two groups")

    three <- copy_sample(animals_fun = function(a) {
        a$group[1] <- "Third"
        a
    })
    on.exit(unlink(three, recursive = TRUE), add = TRUE)
    expect_error(run_analysis(sample_config(three)), "exactly two groups")
})
