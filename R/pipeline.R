# =============================================================================
# R/pipeline.R — run the whole analysis and write its tables
# =============================================================================
# `run_analysis(config)` computes every result of the report and returns them in
# one list (`res`); `write_results(res, dir)` saves every result table. The
# report only formats what `res` holds by the parent/child contract. Needs the other files of R/
# to be sourced, and the packages dplyr, tidyr, purrr, tibble and lmerTest.
# =============================================================================

#' Run the full analysis on the tables named in `config`
#'
#' Reads the fibre tables, applies quality control, computes the animal-level
#' values and every test, and returns all of it in one named list.
#'
#' Optional parts depend on the data: without `inner_area_um2` there is no inner
#' tongue and no myelin g-ratio (their fields are `NULL`, and the outcome table
#' leaves them out); without `unmyelinated.csv` there is no myelination curve
#' (`res$myelination` is `NULL`). Stops with an error unless there are exactly
#' two groups.
#'
#' @param config Configuration list from `read_config()`.
#' @return A named list: `config`, `flags`, `groups`, `animals`, `animal_cols`,
#'   `tables`, `checks`, `qc`, `fibres`, `images`, `individual`, `animal`,
#'   `tests`, `lmm`, `size`, and `myelination`.
run_analysis <- function(config) {
    # ---- groups: exactly two ------------------------------------------------
    group_levels <- config$groups$levels
    if (length(group_levels) != 2L) {
        stop("The analysis compares exactly two groups, but config groups$levels ",
             "lists ", length(group_levels), ": ", paste(group_levels, collapse = ", "), ".",
             call. = FALSE)
    }

    # ---- input --------------------------------------------------------------
    tables <- read_fibre_tables(config$data_dir)
    data_groups <- unique(stats::na.omit(tables$animals$group))
    data_groups <- data_groups[nzchar(trimws(data_groups))]
    if (length(data_groups) != 2L) {
        stop("The analysis compares exactly two groups, but animals.csv holds ",
             length(data_groups), ": ", paste(data_groups, collapse = ", "), ".",
             call. = FALSE)
    }
    unknown_groups <- setdiff(data_groups, group_levels)
    missing_groups <- setdiff(group_levels, data_groups)
    if (length(unknown_groups) > 0L || length(missing_groups) > 0L) {
        stop(
            "Group names in animals.csv (", paste(data_groups, collapse = ", "),
            ") do not match config groups$levels (", paste(group_levels, collapse = ", "), ").",
            call. = FALSE
        )
    }

    has_inner <- "inner_area_um2" %in% names(tables$fibres)
    has_unmy  <- !is.null(tables$unmyelinated)
    # The sample is the bundled data/sample folder identified by its README.
    norm_dir <- normalizePath(config$data_dir, winslash = "/", mustWork = FALSE)
    readme_path <- file.path(norm_dir, "README.md")
    is_bundled_readme <- file.exists(readme_path) && {
        txt <- paste(readLines(readme_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
        grepl("data-raw/make_sample\\.R", txt) && grepl("M1_01", txt, fixed = TRUE)
    }
    is_sample <- grepl("/data/sample$", norm_dir) && is_bundled_readme

    ref_grp      <- config$groups$reference
    other_grp    <- setdiff(group_levels, ref_grp)[1]
    group_colors <- group_colors_from(config)

    input_checks <- check_fibre_tables(tables)

    animals <- tables$animals |>
        dplyr::mutate(group = factor(group, levels = group_levels)) |>
        dplyr::arrange(group, animal_id)
    animal_order <- animals$animal_id
    animal_cols  <- animal_shades(animals$animal_id, animals$group, group_colors)

    groups <- list(
        levels      = group_levels,
        reference   = ref_grp,
        other       = other_grp,
        colors      = group_colors,
        n_per_group = vapply(group_levels, function(g) sum(animals$group == g, na.rm = TRUE), integer(1))
    )

    # ---- quality control ----------------------------------------------------
    profiles <- tables$fibres |>
        add_measures() |>
        classify_profiles(floor_um2 = config$qc$untraced_axon_floor_um2)

    qc_per_animal <- qc_counts(profiles, animals) |>
        dplyr::left_join(dplyr::count(tables$images, animal_id, name = "images"), by = "animal_id") |>
        dplyr::mutate(
            images = dplyr::coalesce(.data$images, 0L),
            group  = factor(group, levels = group_levels)
        ) |>
        dplyr::arrange(group, animal_id)

    no_group <- dplyr::filter(animals, is.na(group))
    inner_lt <- if (has_inner) {
        dplyr::filter(qc_per_animal, inner_lt_axon > 0)
    } else {
        tibble::tibble(animal_id = character(0), inner_lt_axon = integer(0))
    }
    extra_checks <- dplyr::bind_rows(
        tibble::tibble(
            check  = "Every animal has a known group in config",
            status = if (nrow(no_group) == 0) "PASS" else "FAIL",
            detail = if (nrow(no_group) == 0) "0 unknown group(s)" else paste(no_group$animal_id, collapse = ", ")
        ),
        if (has_inner) {
            tibble::tibble(
                check  = "No complete fibre has an inner region narrower than its axon",
                status = if (nrow(inner_lt) == 0) "PASS" else "FAIL",
                detail = if (nrow(inner_lt) == 0) "0 fibre(s) with inner_area < axon_area" else paste0(inner_lt$animal_id, ": ", inner_lt$inner_lt_axon, collapse = "; ")
            )
        },
        if (has_unmy) {
            unmyelinated_edge_check(tables$unmyelinated, tables$images)
        },
        if (has_unmy) {
            unmyelinated_coverage_check(tables$unmyelinated, tables$images)
        }
    )
    checks <- list(
        input    = input_checks,
        extra    = extra_checks,
        all      = dplyr::bind_rows(input_checks, extra_checks),
        inner_lt = inner_lt
    )

    fibres <- profiles |>
        dplyr::filter(category == "complete") |>
        dplyr::select(-category) |>
        dplyr::mutate(no_tongue = if (has_inner) inner_area_um2 <= axon_area_um2 else NA) |>
        dplyr::left_join(dplyr::select(animals, animal_id, group), by = "animal_id") |>
        dplyr::mutate(
            animal_id = factor(animal_id, levels = animal_order),
            group     = factor(group, levels = group_levels)
        )

    per_image <- image_summary(
        complete_fibres = fibres,
        all_fibres      = profiles,
        images          = tables$images,
        edge_weight     = config$qc$edge_weight_density
    ) |>
        dplyr::left_join(dplyr::select(animals, animal_id, group), by = "animal_id") |>
        dplyr::mutate(
            animal_id = factor(animal_id, levels = animal_order),
            group     = factor(group, levels = group_levels)
        ) |>
        dplyr::arrange(animal_id, image_id)

    qc <- list(
        per_animal = qc_per_animal,
        null       = dplyr::filter(profiles, category == "null"),
        untraced   = dplyr::filter(profiles, category == "untraced"),
        impossible = dplyr::filter(profiles, category == "impossible")
    )
    images <- list(
        per_image = per_image
    )

    # ---- diameter-class borders (derived from pooled data when config is null)
    dist_x_max <- x_upper(fibres$axon_diam, step = config$size_distribution$bin_um)
    size_breaks_source <- if (is.null(config$size_classes$breaks_um)) "auto" else "config"
    size_breaks <- if (is.null(config$size_classes$breaks_um)) {
        c(
            size_class_edges(
                fibres$axon_diam,
                bin_um    = config$size_distribution$bin_um,
                n_classes = config$size_classes$n_classes + 1L,
                x_max     = dist_x_max
            ),
            Inf
        )
    } else {
        config$size_classes$breaks_um
    }
    small_axon_um <- size_breaks[1L]

    # ---- individual animals -------------------------------------------------
    sm_scale <- config$size_match$scale %||% "linear"
    ani_keys <- dplyr::select(animals, animal_id, group)
    slopes <- list(axon_g = animal_slopes(fibres, "axon_g", scale = sm_scale))
    if (has_inner) {
        slopes$myelin_g <- animal_slopes(fibres, "myelin_g", scale = sm_scale)
    }
    tongue_per_animal <- if (has_inner) {
        tongue_slopes <- animal_slopes(fibres, "tongue_frac", scale = sm_scale)
        tongue_obs <- fibres |>
            dplyr::group_by(animal_id) |>
            dplyr::summarise(
                tongue_thickness = mean(tongue_thickness),
                tongue_frac      = mean(tongue_frac),
                n_fibres         = dplyr::n(),
                n_no_tongue      = sum(no_tongue),
                .groups          = "drop"
            ) |>
            dplyr::mutate(animal_id = as.character(animal_id))
        ani_keys |>
            dplyr::left_join(tongue_obs, by = "animal_id") |>
            dplyr::mutate(
                n_fibres      = dplyr::coalesce(n_fibres, 0L),
                n_no_tongue   = dplyr::coalesce(n_no_tongue, 0L),
                pct_no_tongue = ifelse(n_fibres > 0L, n_no_tongue / n_fibres * 100, NA_real_),
                animal_id     = factor(animal_id, levels = animal_order),
                group         = factor(group, levels = group_levels)
            ) |>
            dplyr::left_join(dplyr::select(tongue_slopes, animal_id, slope), by = "animal_id")
    }
    indiv_obs <- fibres |>
        dplyr::group_by(animal_id) |>
        dplyr::summarise(axon_g = mean(axon_g), axon_diam = mean(axon_diam), .groups = "drop") |>
        dplyr::mutate(animal_id = as.character(animal_id))
    individual <- list(
        summary = ani_keys |>
            dplyr::left_join(indiv_obs, by = "animal_id") |>
            dplyr::mutate(
                animal_id = factor(animal_id, levels = animal_order),
                group     = factor(group, levels = group_levels)
            ),
        slopes  = slopes,
        tongue = tongue_per_animal
    )

    # ---- animal-level values and tests --------------------------------------
    d_ref_rule <- config$size_match$d_ref_rule %||% "pooled_median"
    main <- animal_values(fibres, per_image, animals, d_ref_rule = d_ref_rule, scale = sm_scale)
    per_animal <- main$values |>
        dplyr::mutate(
            animal_id = factor(animal_id, levels = animal_order),
            group     = factor(group, levels = group_levels)
        )
    d_ref  <- main$d_ref
    tested <- dplyr::filter(per_animal, !is.na(group))

    outcomes <- outcome_table(scale = sm_scale)
    if (!has_inner) {
        outcomes <- dplyr::filter(
            outcomes,
            !key %in% c(
                "myelin_g", "size_matched_myelin_g", "myelin_thickness",
                "tongue_thickness", "tongue_frac", "size_matched_tongue_frac",
                "slope_tongue_frac"
            )
        )
    }
    main_outcomes   <- dplyr::filter(outcomes, role %in% c("primary", "sheath", "extended"))
    tongue_outcomes <- dplyr::filter(outcomes, role == "tongue")

    gt_main      <- group_tests(tested, main_outcomes)
    gt_sheath    <- dplyr::filter(gt_main, role %in% c("primary", "sheath"))
    gt_extended  <- dplyr::filter(gt_main, role == "extended")
    tongue_tests <- if (has_inner) group_tests(tested, tongue_outcomes)

    mean_sd <- list(
        axon_g         = group_mean_sd(tested, "axon_g"),
        size_matched_g = group_mean_sd(tested, "size_matched_g")
    )
    if (has_inner) {
        mean_sd$myelin_g              <- group_mean_sd(tested, "myelin_g")
        mean_sd$size_matched_myelin_g <- group_mean_sd(tested, "size_matched_myelin_g")
    }
    animal <- list(values = per_animal, d_ref = d_ref, scale = sm_scale, tested = tested, mean_sd = mean_sd)

    # ---- mixed models -------------------------------------------------------
    lmm_primary <- mixed_model(fibres, "axon_g")
    lmm_tongue <- if (has_inner) {
        purrr::map(c("tongue_thickness", "tongue_frac"), ~ mixed_model(fibres, .x)) |>
            purrr::list_rbind() |>
            dplyr::left_join(dplyr::select(tongue_outcomes, key, Outcome), by = "key") |>
            dplyr::left_join(dplyr::select(tongue_tests, key, p_animal = p), by = "key") |>
            dplyr::relocate(key, Outcome)
    }
    lmm <- list(
        primary  = lmm_primary,
        variance = attr(lmm_primary, "variance_components"),
        tongue   = lmm_tongue
    )

    # ---- axon-size analyses -------------------------------------------------
    min_fibres  <- config$size_classes$min_fibres_per_cell
    size_labels <- levels(size_class(small_axon_um, breaks = size_breaks))
    size_keys   <- intersect(c("axon_g", "myelin_g"), outcomes$key)
    size_outcomes <- dplyr::select(dplyr::filter(outcomes, key %in% size_keys), key, Outcome)

    # Thin cells are reported in res$size$thin_cells, so the warning is muffled.
    cm_df <- suppressWarnings(
        class_means(fibres, breaks = size_breaks, min_fibres = min_fibres, animals = animals)
    ) |>
        dplyr::mutate(animal_id = factor(animal_id, levels = animal_order))

    size <- list(
        breaks        = size_breaks,
        breaks_source = size_breaks_source,
        labels        = size_labels,
        min_fibres    = min_fibres,
        small_axon_um = small_axon_um,
        class_means   = cm_df,
        thin_cells    = dplyr::filter(cm_df, n_fibres < min_fibres),
        slopes = list(
            all    = slope_tests(fibres, keys = size_keys, scale = sm_scale) |>
                dplyr::left_join(size_outcomes, by = "key"),
            ge_min = slope_tests(dplyr::filter(fibres, axon_diam >= small_axon_um), keys = size_keys, scale = sm_scale) |>
                dplyr::left_join(size_outcomes, by = "key")
        ),
        interaction = purrr::map(size_keys, ~ interaction_model(fibres, .x, d_ref = d_ref, scale = sm_scale)) |>
            purrr::list_rbind() |>
            dplyr::left_join(size_outcomes, by = "key"),
        class_tests = class_tests(cm_df, keys = size_keys) |>
            dplyr::left_join(size_outcomes, by = "key"),
        distribution = size_distribution(
            fibres,
            bin_um     = config$size_distribution$bin_um,
            axon_edges = config$size_distribution$axon_breaks_um,
            n_classes  = config$size_distribution$n_classes,
            x_max      = dist_x_max
        )
    )

    # ---- myelination share, all-axon distribution & curve (needs unmyelinated)
    myelination <- if (has_unmy) {
        bin_um <- config$size_distribution$bin_um
        share_df <- myelinated_share(
            per_image, tables$unmyelinated, tables$images, animals,
            edge_weight = config$qc$edge_weight_density
        ) |>
            dplyr::mutate(
                animal_id = factor(.data$animal_id, levels = animal_order),
                group     = factor(.data$group, levels = group_levels)
            )
        share_res      <- myelinated_share_tests(share_df)
        curve_df       <- myelination_curve(fibres, tables$unmyelinated, animals, images = tables$images)
        curve_res      <- curve_tests(curve_df)
        curve_cmp      <- curve_model_comparison(fibres, tables$unmyelinated, animals, images = tables$images)
        curve_axons_df <- curve_axons(fibres, tables$unmyelinated, animals, images = tables$images)

        # Unified 4-test Holm family across myelinated share and threshold/slope.
        myel_all_tests <- dplyr::bind_rows(share_res, curve_res)
        myel_all_tests$p_holm <- NA_real_
        idx_myel <- is.finite(myel_all_tests$p)
        if (any(idx_myel)) {
            myel_all_tests$p_holm[idx_myel] <- stats::p.adjust(
                myel_all_tests$p[idx_myel],
                method = "holm"
            )
        }
        n_share <- nrow(share_res)
        n_curve <- nrow(curve_res)
        if (n_share > 0L) {
            share_res$p_holm <- myel_all_tests$p_holm[seq_len(n_share)]
        }
        if (n_curve > 0L) {
            curve_res$p_holm <- myel_all_tests$p_holm[n_share + seq_len(n_curve)]
        }

        # Align right edge with the all-axon distribution x-axis using the same bin step.
        curve_x_max <- max(
            c(
                size$distribution$x_max,
                x_upper(curve_axons_df$axon_diam, step = bin_um)
            ),
            na.rm = TRUE
        )
        curve_preds <- curve_predictions(curve_df, diam_grid = curve_grid(curve_x_max))
        curve_df <- dplyr::mutate(
            curve_df,
            animal_id = factor(animal_id, levels = animal_order),
            group     = factor(group, levels = group_levels)
        )
        curve_cmp <- dplyr::mutate(
            curve_cmp,
            animal_id = factor(animal_id, levels = animal_order),
            group     = factor(group, levels = group_levels)
        )
        all_axons_dist <- all_axons_distribution(
            fibres, tables$unmyelinated, animals,
            bin_um      = bin_um,
            inner_edges = size$distribution$edges,
            x_max       = size$distribution$x_max,
            images      = tables$images
        )
        list(
            bin_um           = bin_um,
            per_animal       = curve_df,
            tests            = curve_res,
            all_tests        = myel_all_tests,
            model_comparison = curve_cmp,
            curves           = curve_preds,
            group_curves     = curve_group_curves(curve_preds),
            observed_bins    = curve_observed_bins(curve_axons_df, bin_um = bin_um),
            x_max            = curve_x_max,
            share            = list(per_animal = share_df, tests = share_res),
            all_axons        = all_axons_dist
        )
    }

    list(
        config      = config,
        flags       = list(has_inner = has_inner, has_unmy = has_unmy,
                           is_sample = is_sample),
        groups      = groups,
        animals     = animals,
        animal_cols = animal_cols,
        tables      = tables,
        checks      = checks,
        qc          = qc,
        fibres      = fibres,
        images      = images,
        individual  = individual,
        animal      = animal,
        tests       = list(main = gt_main, sheath = gt_sheath, extended = gt_extended, tongue = tongue_tests),
        lmm         = lmm,
        size        = size,
        myelination = myelination
    )
}


#' Save every result table of an analysis
#'
#' The only function that writes result tables (CSV and XLSX). Tables that
#' belong to an absent optional module are not written.
#'
#' @param res Object returned by `run_analysis()`.
#' @param dir Folder for the tables; created if needed.
#' @return The names of the tables written (without extension), invisibly.
write_results <- function(res, dir) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    stems <- character(0)
    save <- function(df, stem) {
        if (is.null(df)) {
            return(invisible())
        }
        save_table(df, stem, dir = dir)
        stems <<- c(stems, stem)
    }

    save(res$checks$input,   "input_checks")
    save(res$qc$null,        "null_profiles")
    save(res$qc$untraced,    "untraced_axons")
    save(res$qc$impossible,  "impossible_values")
    save(res$qc$per_animal,  "qc_per_animal")
    save(res$checks$all,     "qc_checks")
    save(res$fibres,         "fibres_complete")
    save(res$images$per_image, "per_image_summary")
    save(res$individual$tongue, "tongue_per_animal")
    save(dplyr::mutate(res$animal$values, d_ref_um = res$animal$d_ref), "per_animal_values")
    save(res$tests$main,     "group_tests")
    save(res$animal$mean_sd$axon_g,                "group_mean_sd_axon_g")
    save(res$animal$mean_sd$size_matched_g,        "group_mean_sd_size_matched_g")
    save(res$animal$mean_sd$myelin_g,              "group_mean_sd_myelin_g")
    save(res$animal$mean_sd$size_matched_myelin_g, "group_mean_sd_size_matched_myelin_g")
    save(lmm_summary_table(res$lmm$primary, res$lmm$variance), "lmm_primary")
    save(res$tests$tongue,   "tongue_tests")
    save(res$lmm$tongue,     "lmm_tongue")
    save(res$size$class_means, "size_class_animal_means")
    save(dplyr::bind_rows(
        dplyr::mutate(res$size$slopes$all,    fibres = "all complete fibres"),
        dplyr::mutate(res$size$slopes$ge_min, fibres = paste0("axon >= ", res$size$small_axon_um, " um"))
    ), "size_slope_tests")
    save(res$size$interaction, "size_interaction_lmm")
    save(res$size$class_tests, "size_class_tests")
    save(res$size$distribution$class_tests,    "size_distribution_class_tests")
    save(res$size$distribution$quantile_tests, "size_distribution_quantile_tests")
    if (!is.null(res$myelination)) {
        save(res$myelination$share$per_animal,      "myelinated_share_per_animal")
        save(res$myelination$share$tests,           "myelinated_share_tests")
        save(res$myelination$all_axons$class_tests, "all_axons_class_tests")
        save(res$myelination$per_animal,            "myelination_curve_per_animal")
        save(res$myelination$tests,                 "myelination_curve_tests")
        save(res$myelination$all_tests,             "myelination_tests")
        save(res$myelination$model_comparison,      "myelination_model_comparison")
    }
    invisible(stems)
}


#' Long table of the primary mixed model (estimate, variances, shares)
#'
#' @param fit One-row tibble from `mixed_model()`.
#' @param variance Variance-component tibble (`component`, `variance`, `pct`).
#' @return Tibble with `quantity` and `value`.
lmm_summary_table <- function(fit, variance) {
    dplyr::bind_rows(
        tibble::tibble(
            quantity = c(
                "estimate", "std_error", "ci_low", "ci_high",
                "df_satterthwaite", "p", "n_fibres", "n_animals", "singular_fit"
            ),
            value = c(
                fit$estimate, fit$std_error, fit$ci_low, fit$ci_high,
                fit$df, fit$p, fit$n_fibres, fit$n_animals,
                as.numeric(fit$singular_fit)
            )
        ),
        dplyr::transmute(variance, quantity = paste0("variance_", component), value = variance),
        dplyr::transmute(variance, quantity = paste0("percent_", component),  value = pct)
    )
}
