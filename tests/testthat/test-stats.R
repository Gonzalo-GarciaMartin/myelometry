source(file.path(repo_root, "R", "load.R"))
source_library(file.path(repo_root, "R"))

test_that("size_matched_value, resolve_d_ref, and animal_values work on linear and log scales", {
    diam <- c(0.4, 0.6, 0.8, 1.0)
    y_lin <- 0.5 + 0.2 * diam
    expect_equal(size_matched_value(y_lin, diam, d_ref = 0.7), 0.5 + 0.2 * 0.7)
    expect_true(is.na(size_matched_value(0.6, 0.5, 0.5)))

    y_log <- 0.8 + 0.1 * log(diam)
    expect_equal(size_matched_value(y_log, diam, d_ref = 0.7, scale = "log"), 0.8 + 0.1 * log(0.7))
    expect_true(is.na(size_matched_value(y_log, diam, d_ref = 0, scale = "log")))

    animals <- tibble::tibble(
        animal_id = c("A1", "A2", "B1", "B2"),
        group     = factor(c("Ref", "Ref", "Alt", "Alt"), levels = c("Ref", "Alt"))
    )
    xs <- c(0.3, 0.45, 0.6, 0.85, 1.1)
    comp <- tidyr::expand_grid(animal_id = animals$animal_id, idx = seq_along(xs)) |>
        dplyr::left_join(animals, by = "animal_id") |>
        dplyr::mutate(
            axon_diam        = xs[idx],
            axon_g           = 0.68 + 0.05 * log(axon_diam) + ifelse(group == "Alt", 0.05, 0),
            myelin_g         = axon_g + 0.04,
            myelin_thickness = 0.12,
            tongue_thickness = 0.02,
            tongue_frac      = 0.08 + 0.03 * log(axon_diam) + ifelse(group == "Alt", 0.02, 0)
        )
    per_img <- tibble::tibble(animal_id = animals$animal_id, density = c(1.1, 1.2, 0.9, 1.0))

    expect_equal(resolve_d_ref(comp, "pooled_median"), median(comp$axon_diam))
    expect_equal(resolve_d_ref(comp, "pooled_mean"), mean(comp$axon_diam))
    expect_equal(resolve_d_ref(comp, "mean_of_animal_medians"), median(xs))

    av_lin <- animal_values(comp, per_img, animals, scale = "linear")
    expect_identical(nrow(av_lin$values), 4L)
    expect_true(all(is.finite(av_lin$values$size_matched_g)))
    expect_true(all(is.finite(av_lin$values$size_matched_myelin_g)))

    av_log <- animal_values(comp, per_img, animals, scale = "log")
    a1 <- dplyr::filter(comp, .data$animal_id == "A1")
    fit_mg <- stats::lm(myelin_g ~ log(axon_diam), data = a1)
    fit_tf <- stats::lm(tongue_frac ~ log(axon_diam), data = a1)
    expect_equal(
        av_log$values$size_matched_myelin_g[av_log$values$animal_id == "A1"],
        unname(stats::coef(fit_mg)[[1]] + stats::coef(fit_mg)[[2]] * log(av_log$d_ref))
    )
    expect_equal(
        av_log$values$slope_tongue_frac[av_log$values$animal_id == "A1"],
        unname(stats::coef(fit_tf)[[2]])
    )

    no_inner <- dplyr::mutate(
        comp,
        myelin_g = NA_real_, myelin_thickness = NA_real_,
        tongue_thickness = NA_real_, tongue_frac = NA_real_
    )
    av_no_in <- animal_values(no_inner, per_img, animals)
    expect_true(all(is.finite(av_no_in$values$axon_g)))
    expect_true(all(is.na(av_no_in$values$myelin_g)) && all(is.na(av_no_in$values$slope_tongue_frac)))
})

test_that("group_diff and group_tests run Welch tests with per-block Holm adjustment", {
    grp <- factor(c("A", "A", "A", "B", "B", "B"), levels = c("A", "B"))
    val <- c(10, 12, 11, 15, 17, 16)
    gd  <- group_diff(val, grp)
    gd_rev <- group_diff(val, factor(c("A", "A", "A", "B", "B", "B"), levels = c("B", "A")))
    expect_equal(gd$diff, 5)
    expect_equal(gd_rev$diff, -5)
    expect_equal(gd_rev$ci_low, -gd$ci_high)
    expect_true(is.na(group_diff(rep(NA_real_, 6), grp)$p))
    expect_true(is.na(group_diff(rep(1, 6), grp)$p))
    expect_identical(fmt_p(c(Inf, -Inf, NA_real_, NaN)), c("", "", "", ""))
    expect_identical(p_text(c(0.241, NA_real_, Inf), na = "p = NA"), c("p = 0.241", "p = NA", "p = NA"))

    gms_df <- tibble::tibble(
        animal_id = paste0("G", 1:5),
        group     = factor(c("Ref", "Ref", "Test", "Test", "Test"), levels = c("Ref", "Test")),
        axon_g    = c(0.7, 0.72, NA_real_, 0.76, 0.78)
    )
    gms <- group_mean_sd(gms_df, "axon_g")
    expect_equal(gms$mean, c(0.71, 0.77))
    expect_identical(gms$n_animals, c(2L, 2L))

    gms_one <- group_mean_sd(dplyr::mutate(gms_df, axon_g = c(0.7, 0.72, NA_real_, NA_real_, 0.78)), "axon_g")
    expect_identical(gms_one$n_animals[gms_one$group == "Test"], 1L)
    expect_true(is.na(gms_one$sd[gms_one$group == "Test"]))

    values <- tibble::tibble(
        animal_id                = paste0("A", 1:8),
        group                    = factor(rep(c("Ref", "Test"), each = 4), levels = c("Ref", "Test")),
        axon_g                   = c(0.70, 0.71, 0.69, 0.70, 0.76, 0.77, 0.75, 0.76),
        size_matched_g           = c(0.70, 0.71, 0.69, 0.70, 0.76, 0.77, 0.75, 0.76),
        myelin_g                 = c(0.75, 0.76, 0.74, 0.75, 0.81, 0.82, 0.80, 0.81),
        size_matched_myelin_g    = c(0.75, 0.76, 0.74, 0.75, 0.81, 0.82, 0.80, 0.81),
        axon_diam                = c(0.50, 0.52, 0.48, 0.50, 0.51, 0.49, 0.50, 0.52),
        myelin_thickness         = c(0.10, 0.11, 0.10, 0.09, 0.07, 0.08, 0.07, 0.08),
        density                  = c(1.20, 1.15, 1.25, 1.18, 0.90, 0.85, 0.92, 0.88),
        tongue_thickness         = c(0.019, 0.021, 0.020, 0.022, 0.029, 0.031, 0.030, 0.032),
        tongue_frac              = c(0.10, 0.11, 0.09, 0.10, 0.14, 0.15, 0.13, 0.14),
        size_matched_tongue_frac = c(0.10, 0.11, 0.09, 0.10, 0.14, 0.15, 0.13, 0.14),
        slope_tongue_frac        = c(0.01, 0.02, 0.01, 0.02, 0.04, 0.05, 0.04, 0.05)
    )
    gt <- group_tests(values, outcome_table())
    expect_true(is.na(gt$p_holm[gt$role == "primary"]))
    for (r in c("sheath", "extended", "tongue")) {
        blk <- gt[gt$role == r, ]
        expect_equal(blk$p_holm, stats::p.adjust(blk$p, method = "holm"))
    }
})

test_that("mixed_model, variance_components, slopes, and interaction_model handle nested data and singularity", {
    set.seed(123)
    animals <- tibble::tibble(
        animal_id = paste0("A", 1:8),
        group     = factor(rep(c("Base", "Perturbed"), each = 4L), levels = c("Base", "Perturbed")),
        re_int    = stats::rnorm(8L, 0, 0.03),
        re_slope  = stats::rnorm(8L, 0, 0.05)
    )
    fibres_conv <- tidyr::expand_grid(
        animal_id = animals$animal_id,
        image_id  = paste0("Img", 1:5),
        rep       = 1:25
    ) |>
        dplyr::left_join(animals, by = "animal_id") |>
        dplyr::group_by(.data$animal_id, .data$image_id) |>
        dplyr::mutate(img_re = stats::rnorm(1L, 0, 0.015)) |>
        dplyr::ungroup() |>
        dplyr::mutate(
            axon_diam = stats::runif(dplyr::n(), 0.25, 1.35),
            diam_c    = .data$axon_diam - stats::median(.data$axon_diam),
            axon_g    = 0.68 + .data$re_int + .data$img_re +
                (0.05 + .data$re_slope) * .data$diam_c +
                ifelse(.data$group == "Perturbed", 0.04 + 0.03 * .data$diam_c, 0) +
                stats::rnorm(dplyr::n(), 0, 0.02),
            myelin_g  = .data$axon_g + 0.03
        )

    mm <- mixed_model(fibres_conv, "axon_g")
    expect_equal(mm$estimate, 0.04, tolerance = 0.04)
    expect_identical(mm$n_fibres, nrow(fibres_conv))
    expect_identical(mm$n_animals, 8L)

    vc <- variance_components(attr(mm, "fit"))
    expect_identical(nrow(vc), 3L)
    expect_equal(sum(vc$pct), 100, tolerance = 1e-6)

    sl_log <- animal_slopes(fibres_conv, "axon_g", scale = "log")
    a1 <- dplyr::filter(fibres_conv, .data$animal_id == "A1")
    expect_equal(sl_log$slope[sl_log$animal_id == "A1"],
                 unname(stats::coef(stats::lm(axon_g ~ log(axon_diam), data = a1))[[2]]))

    st <- slope_tests(fibres_conv, keys = c("axon_g", "myelin_g"), scale = "linear")
    expect_equal(st$p_holm, stats::p.adjust(st$p, method = "holm"))

    im_conv <- interaction_model(fibres_conv, "axon_g")
    expect_identical(im_conv$random_effects, "intercept + slope per animal")
    expect_false(im_conv$singular_final)
    expect_true(is.finite(im_conv$p))
    expect_lt(im_conv$df, 30)

    fibres_sing <- tidyr::expand_grid(
        animal_id = paste0("S", 1:6), image_id = paste0("I", 1:2), rep = 1:10
    ) |>
        dplyr::mutate(
            group     = factor(ifelse(.data$animal_id %in% c("S1", "S2", "S3"), "Base", "Perturbed"),
                               levels = c("Base", "Perturbed")),
            axon_diam = stats::runif(dplyr::n(), 0.3, 1.0),
            axon_g    = 0.70 + 0.04 * .data$axon_diam + stats::rnorm(dplyr::n(), 0, 0.02)
        )
    im_sing <- interaction_model(fibres_sing, "axon_g")
    expect_identical(im_sing$random_effects, "random-slope fit unavailable (see slope table)")
    expect_true(im_sing$singular_final)
    expect_true(is.na(im_sing$interaction) && is.na(im_sing$p))

    f_one <- dplyr::filter(fibres_sing, .data$animal_id %in% c("S1", "S4", "S5"))
    mm_one <- mixed_model(f_one, "axon_g")
    expect_identical(nrow(mm_one), 1L)
    expect_true(is.na(mm_one$p))

    expect_no_warning(mm_const <- mixed_model(dplyr::mutate(fibres_sing, axon_g = 0.7), "axon_g"))
    expect_identical(nrow(mm_const), 1L)
    expect_true(is.na(mm_const$estimate) && is.na(mm_const$p))

    f_one_grp <- dplyr::filter(fibres_sing, .data$group == "Base")
    im_one_grp <- interaction_model(f_one_grp, "axon_g")
    expect_identical(nrow(im_one_grp), 1L)
    expect_identical(im_one_grp$random_effects, "random-slope fit unavailable (see slope table)")
    expect_true(im_one_grp$singular_final)
    expect_true(is.na(im_one_grp$interaction) && is.na(im_one_grp$p))
})

test_that("size_class, class_means, class_tests, and size_distribution compute animal-level shares and quantiles", {
    cls <- size_class(c(0.25, 0.3, 0.5, 0.7, 0.9, 1.5))
    expect_true(is.na(cls[1]))
    expect_identical(as.character(cls[2:6]),
                     c("0.3\u20130.5", "0.5\u20130.7", "0.7\u20130.9", "\u2265 0.9", "\u2265 0.9"))

    ids <- c("A1", "A2", "B1", "B2")
    grp <- c("ctl", "ctl", "trt", "trt")
    dist_fibres <- do.call(rbind, lapply(seq_along(ids), function(i) {
        shift <- if (grp[i] == "trt") 0.3 else 0
        axon <- seq(0.1, 0.8 + 0.1 * i^2, length.out = 20) + shift
        tibble::tibble(animal_id = ids[i], group = grp[i], axon_diam = axon,
                       axon_g = 0.70 + 0.05 * shift)
    }))
    dist_fibres$group <- factor(dist_fibres$group, levels = c("ctl", "trt"))

    expect_warning(cm <- class_means(dist_fibres, min_fibres = 10L), "fewer than 10 fibres")
    ct <- class_tests(cm, keys = "axon_g")
    expect_equal(ct$p_holm, stats::p.adjust(ct$p, method = "holm"))

    auto_d <- size_distribution(dist_fibres, bin_um = 0.1, n_classes = 5L, x_max = 2.7)
    expect_null(auto_d$bins)
    expect_false("measure" %in% names(auto_d$class_tests))
    expect_true(is.numeric(auto_d$edges))
    expect_equal(as.numeric(tapply(auto_d$class_shares$pct, auto_d$class_shares$animal_id, sum)), rep(100, 4))
    expect_true(all(auto_d$density_summary$density >= 0 & auto_d$density_summary$sd >= 0))
    expect_equal(auto_d$quantile_tests$prob, c(0.1, 0.5, 0.9))

    man_d <- size_distribution(dist_fibres, bin_um = 0.1, axon_edges = c(0.4, 0.6, 0.8),
                               x_max = 1.6)
    expect_equal(man_d$class_tests$size_class, open_class_labels(c(0.4, 0.6, 0.8)))
    expect_identical(nrow(size_density_summary(dist_fibres, "axon_diam", x_max = NA_real_)), 0L)
})

test_that("myelinated_share, all_axons_distribution, coverage/edge checks, and myelination curves work", {
    animals <- tibble::tibble(
        animal_id = c("A1", "A2", "B1", "B2"),
        group     = factor(c("Ref", "Ref", "Alt", "Alt"), levels = c("Ref", "Alt"))
    )
    images <- tibble::tibble(
        image_id  = paste0(rep(animals$animal_id, each = 2), "_", 1:2),
        animal_id = rep(animals$animal_id, each = 2),
        area_um2  = rep(10, 8)
    )
    fibres <- tibble::tibble(
        animal_id = c(rep("A1", 12), rep("A2", 12), rep("B1", 6), rep("B2", 6)),
        image_id  = c(rep("A1_1", 6), rep("A1_2", 6), rep("A2_1", 6), rep("A2_2", 6),
                      rep("B1_1", 3), rep("B1_2", 3), rep("B2_1", 3), rep("B2_2", 3)),
        axon_diam = rep(seq(0.4, 0.9, length.out = 6), 6),
        edge      = c(1L, rep(0L, 35L)),
        category  = c("edge", "untraced", rep("complete", 34L))
    )
    per_image <- dplyr::mutate(
        images,
        n_complete = c(4L, 6L, 6L, 6L, 3L, 3L, 3L, 3L),
        n_edge     = c(2L, 0L, 0L, 0L, 0L, 0L, 0L, 0L)
    )
    unmy <- dplyr::bind_rows(
        tibble::tibble(animal_id = "A1", image_id = "A1_1", axon_area_um2 = pi * (c(0.20, 0.25, 0.30) / 2)^2, edge = c(0L, 0L, 1L)),
        tibble::tibble(animal_id = "A1", image_id = "A1_2", axon_area_um2 = pi * (c(0.22, 0.28) / 2)^2, edge = c(0L, 0L)),
        tibble::tibble(animal_id = "A2", image_id = "A2_1", axon_area_um2 = pi * (c(0.18, 0.24) / 2)^2, edge = c(0L, 0L)),
        tibble::tibble(animal_id = "A2", image_id = "A2_2", axon_area_um2 = pi * (c(0.20, 0.26, 0.32) / 2)^2, edge = c(0L, 1L, 0L)),
        tibble::tibble(animal_id = "B1", image_id = "B1_1", axon_area_um2 = pi * (seq(0.15, 0.45, length.out = 8) / 2)^2, edge = c(rep(0L, 6), 1L, 1L)),
        tibble::tibble(animal_id = "B1", image_id = "B1_2", axon_area_um2 = pi * (seq(0.16, 0.40, length.out = 6) / 2)^2, edge = rep(0L, 6)),
        tibble::tibble(animal_id = "B2", image_id = "B2_1", axon_area_um2 = pi * (seq(0.15, 0.42, length.out = 7) / 2)^2, edge = c(rep(0L, 5), 1L, 0L)),
        tibble::tibble(animal_id = "B2", image_id = "B2_2", axon_area_um2 = pi * (seq(0.17, 0.44, length.out = 7) / 2)^2, edge = rep(0L, 7))
    )

    sh <- myelinated_share(per_image, unmy, images, animals, edge_weight = 0.5)
    a1 <- sh[sh$animal_id == "A1", ]
    expect_equal(a1$density_myel, 0.55)
    expect_equal(a1$density_unmy, 0.225)
    expect_equal(a1$pct_myel, 100 * 0.55 / (0.55 + 0.225))

    imgs_sub <- dplyr::mutate(images, unmyelinated_traced = ifelse(image_id %in% c("A1_2", "B2_2"), 0L, 1L))
    sh_sub <- myelinated_share(per_image, unmy, imgs_sub, animals, edge_weight = 0.5)
    expect_equal(sh_sub$n_images[sh_sub$animal_id == "A1"], 1L)
    expect_equal(sh_sub$density_unmy[sh_sub$animal_id == "A1"], 0.25)

    expect_equal(unmyelinated_edge_check(unmy, images)$status, "PASS")
    expect_equal(unmyelinated_edge_check(dplyr::mutate(unmy, edge = 0L), images)$status, "WARN")
    expect_equal(unmyelinated_coverage_check(unmy, images)$status, "PASS")
    expect_equal(unmyelinated_coverage_check(dplyr::filter(unmy, image_id != "A1_2"), images)$status, "WARN")

    all_d <- all_axons_distribution(fibres, unmy, animals, bin_um = 0.1,
                                    inner_edges = c(0.3, 0.5, 0.7), x_max = 1.0)
    expect_null(all_d$bins)
    expect_equal(as.numeric(tapply(all_d$class_shares$pct, all_d$class_shares$animal_id, sum)), rep(100, 4))
    expect_equal(all_d$density_summary$Myelinated + all_d$density_summary$Unmyelinated,
                 all_d$density_summary$total, tolerance = 1e-10)
    ax_one <- tibble::tibble(
        animal_id = "A1", group = factor("Ref", levels = c("Ref", "Alt")),
        axon_diam = 0.5, status = "Myelinated"
    )
    expect_identical(nrow(all_axons_density_summary(ax_one, x_max = NA_real_)), 0L)

    # Logistic curve fit, AIC comparison, edge warnings, and flagged exclusion
    set.seed(1)
    d <- exp(stats::rnorm(1500, log(0.5), 0.5))
    y <- stats::rbinom(1500, 1, stats::plogis(4 * (log(d) - log(0.6))))
    f1 <- tibble::tibble(animal_id = "C1", axon_diam = d[y == 1], edge = 0)
    u1 <- tibble::tibble(animal_id = "C1", axon_diam = d[y == 0], edge = 0)
    a1_tbl <- tibble::tibble(animal_id = "C1", group = factor("G1", levels = c("G1", "G2")))

    mc <- myelination_curve(f1, u1, a1_tbl)
    expect_equal(mc$d50, 0.6, tolerance = 0.06)
    expect_equal(mc$slope, 4, tolerance = 0.25)
    expect_equal(mc$fold_10_90, exp(2 * log(9) / mc$slope))
    expect_equal(curve_model_comparison(f1, u1, a1_tbl)$better, "ln(d)")

    expect_match(myelination_curve(f1, u1[0, ], a1_tbl)$fit_warning, "only one class")
    sep_d <- c(seq(0.1, 0.4, length.out = 25), seq(0.6, 1.0, length.out = 25))
    mc_sep <- myelination_curve(
        tibble::tibble(animal_id = "S1", axon_diam = sep_d[sep_d > 0.5], edge = 0),
        tibble::tibble(animal_id = "S1", axon_diam = sep_d[sep_d < 0.5], edge = 0),
        tibble::tibble(animal_id = "S1", group = factor("G1", levels = c("G1", "G2")))
    )
    expect_false(is.na(mc_sep$fit_warning))

    ct_df <- tibble::tibble(
        animal_id        = paste0("A", 1:6),
        group            = factor(c("G1", "G1", "G1", "G2", "G2", "G2"), levels = c("G1", "G2")),
        d50              = c(0.40, 0.42, 10.0, 0.65, 0.70, 0.20),
        slope            = c(4.0, 4.2, 20.0, 3.0, 3.2, -1.5),
        fit_warning      = c(NA, NA, "fitted probabilities numerically 0 or 1", NA, NA, NA),
        flag_decreasing  = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
        flag_d50_outside = c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE)
    )
    ct <- curve_tests(ct_df)
    expect_equal(ct$p[ct$key == "d50"], stats::t.test(c(0.65, 0.70), c(0.40, 0.42), var.equal = FALSE)$p.value)
    expect_equal(ct$p[ct$key == "slope"], stats::t.test(c(3.0, 3.2, -1.5), c(4.0, 4.2), var.equal = FALSE)$p.value)

    cdf_pred <- tibble::tibble(
        animal_id        = c("P1", "P2"),
        group            = factor(c("G1", "G2"), levels = c("G1", "G2")),
        intercept        = c(-1.0, -1.0),
        slope            = c(4.0, 4.0),
        d50              = c(exp(0.25), exp(0.25)),
        min_diam         = c(0.2, 0.2),
        max_diam         = c(1.0, 1.0),
        fit_warning      = c(NA_character_, "sep"),
        flag_decreasing  = c(FALSE, FALSE),
        flag_d50_outside = c(FALSE, FALSE)
    )
    pr_ex <- curve_predictions(cdf_pred, diam_grid = c(0.3, 0.6))
    pr_all <- curve_predictions(cdf_pred, diam_grid = c(0.3, 0.6), exclude_flagged = FALSE)
    expect_lt(nrow(pr_ex), nrow(pr_all))
    pr_zero <- curve_predictions(dplyr::filter(cdf_pred, .data$animal_id == "P2"), diam_grid = c(0.3, 0.6))
    expect_identical(nrow(pr_zero), 0L)
    expect_identical(nrow(curve_group_curves(pr_zero)), 0L)

    zero_a <- tibble::tibble(animal_id = c("C1", "C0"), group = factor(c("G1", "G2"), levels = c("G1", "G2")))
    mc_zero <- myelination_curve(f1[1:2, ], u1[1:2, ], zero_a)
    cmc_zero <- curve_model_comparison(f1[1:2, ], u1[1:2, ], zero_a)
    expect_identical(mc_zero$fit_warning[mc_zero$animal_id == "C0"], "no traced axons")
    expect_identical(cmc_zero$fit_warning[cmc_zero$animal_id == "C0"], "no traced axons")
})

test_that("simulate_dataset and the four chapter pitfall scenarios behave as specified", {
    s1 <- simulate_dataset(seed = 42L)
    expect_identical(s1, simulate_dataset(seed = 42L))
    expect_false(any(check_fibre_tables(s1)$status == "FAIL"))

    null_res <- evaluate_null_effect(
        n_rep = 40L, g_sd_animal_grid = 0.213, n_animals = 4L,
        n_images = 6L, n_axons = 95L, include_lmm = FALSE, seed = 11L
    )
    expect_gt(null_res$summary$fpr_fibre, 0.35)
    expect_lt(null_res$summary$fpr_animal, 0.20)

    cal_res <- evaluate_calibre_shift(simulate_scenario("calibre_shift", params = list(n_animals = 10L), seed = 21L))
    expect_gt(cal_res$diff[cal_res$outcome == "axon_g"], 0.02)
    expect_lt(abs(cal_res$diff[cal_res$outcome == "size_matched_g_log"]),
              abs(cal_res$diff[cal_res$outcome == "axon_g"]))

    it_res <- evaluate_inner_tongue(simulate_scenario("inner_tongue", params = list(n_animals = 10L), seed = 1L))
    expect_lt(it_res$diff[it_res$outcome == "axon_g"], -0.015)
    expect_lt(abs(it_res$diff[it_res$outcome == "myelin_g"]), 0.01)
    expect_gt(it_res$diff[it_res$outcome == "tongue_thickness"], 0.01)

    sim_hyp <- simulate_scenario("hypermyelination", params = list(n_animals = 8L), seed = 41L)
    expect_identical(sim_hyp$truth$untraced_injected_n, 0L)
    flt_res <- evaluate_outcome_filter(sim_hyp, g_cutoffs = c(0.4, 0.5))
    flr <- flt_res[flt_res$method == "area_floor" & flt_res$outcome == "axon_g", ]
    expect_equal(flr$real_dropped_ref + flr$real_dropped_other, 0L)
    cut5 <- flt_res[flt_res$method == "axon_g_cutoff" & flt_res$cutoff == 0.5, ]
    expect_gt(cut5$real_dropped_other, 0L)
    expect_lt(abs(cut5$diff), abs(flr$diff))

    sim_hyp_specks <- simulate_scenario(
        "hypermyelination",
        params = list(n_animals = 8L, untraced_rate = 0.02),
        seed = 41L
    )
    expect_gt(sim_hyp_specks$truth$untraced_injected_n, 0L)
    flt_specks <- evaluate_outcome_filter(sim_hyp_specks, g_cutoffs = c(0.4, 0.5))
    flr_specks <- flt_specks[flt_specks$method == "area_floor" & flt_specks$outcome == "axon_g", ]
    expect_equal(flr_specks$specks_kept, 0L)
})
