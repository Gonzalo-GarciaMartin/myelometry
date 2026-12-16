# =============================================================================
# R/text.R — wording and display helpers for the report
# =============================================================================
# The report children only format what `res` holds. Every dynamic sentence,
# branch, and display table lives here so sections/*.Rmd never embed raw
# sample conclusions or multi-line inline R expressions. Needs stats.R (fmt_p,
# fmt_diff_ci, p_text).
# =============================================================================

.fmt_f <- function(x, digits) {
    vapply(x, function(v) {
        if (!is.finite(v)) return("NA")
        r <- round(v, digits)
        s <- formatC(abs(r), digits = digits, format = "f")
        if (r < 0) paste0("\u2212", s) else s
    }, character(1))
}


#' Format the finite range of a numeric vector as "lo–hi" (with optional unit suffix)
#'
#' Safely ignores non-finite values and returns `"NA"` when no finite value
#' exists, avoiding empty-range `Inf`/`-Inf` warnings in inline report prose.
#'
#' @param x Numeric vector.
#' @param digits Integer decimal places passed to `formatC(..., format = "f")`.
#' @param suffix Optional suffix appended after `min` and `max` (e.g. `"%"`).
#' @param sep Separator between formatted minimum and maximum.
#' @return Character scalar.
fmt_range <- function(x, digits = 3L, suffix = "", sep = "\u2013") {
    fin <- x[is.finite(x)]
    if (length(fin) == 0L) {
        return("NA")
    }
    paste0(
        .fmt_f(min(fin), digits), suffix,
        sep,
        .fmt_f(max(fin), digits), suffix
    )
}


#' Display table of group-comparison results
#'
#' @param rows Result tibble from `group_tests()`, `curve_tests()`, or
#'   `myelinated_share_tests()` (columns `Outcome`, `reference_mean`,
#'   `other_mean`, `diff`, `ci_low`, `ci_high`, `p` and, if `holm = TRUE`,
#'   `p_holm`).
#' @param groups The `res$groups` list (needs `reference` and `other`).
#' @param holm Logical; add the Holm-adjusted p-value column.
#' @return A tibble of formatted strings.
result_table <- function(rows, groups, holm = FALSE) {
    is_pct <- if ("key" %in% names(rows)) {
        !is.na(rows$key) & rows$key == "pct_myel"
    } else {
        grepl("%", rows$Outcome, fixed = TRUE)
    }
    row_digits <- ifelse(is_pct, 1L, 3L)
    fmt_col <- function(vals, d_vec) {
        vapply(seq_along(vals), function(i) {
            v <- vals[i]
            d <- d_vec[i]
            if (!is.finite(v)) {
                return("")
            }
            r <- round(v, d)
            s <- formatC(abs(r), digits = d, format = "f")
            if (r < 0) paste0("\u2212", s) else s
        }, character(1))
    }
    out <- tibble::tibble(
        Outcome = rows$Outcome,
        ref_col = fmt_col(rows$reference_mean, row_digits),
        alt_col = fmt_col(rows$other_mean, row_digits),
        `Difference [95% CI]` = fmt_diff_ci(rows$diff, rows$ci_low, rows$ci_high, digits = row_digits),
        p = fmt_p(rows$p)
    )
    names(out)[2:3] <- c(paste(groups$reference, "mean"), paste(groups$other, "mean"))
    if (holm) {
        out$`Holm p` <- fmt_p(rows$p_holm)
    }
    out
}


#' Introductory sentence describing the input dataset
#'
#' @param config Configuration list from `read_config()`.
#' @param is_sample Logical flag `res$flags$is_sample`.
#' @return Character scalar.
txt_dataset_intro <- function(config, is_sample) {
    if (isTRUE(is_sample)) {
        paste0(
            "Here the workflow runs on the simulated sample dataset in `",
            config$data_dir,
            "`, a hypothetical two-group study with known ground truth ",
            "(`data/sample/README.md`) designed to verify the pipeline end to end."
        )
    } else {
        paste0(
            "Here the workflow runs on the input tables in `",
            config$data_dir,
            "` using the chapter's fixed analysis procedure."
        )
    }
}


#' Dataset counts summary sentence for section 1
#'
#' @param images,animals,fibres Input tables from `res$tables`.
#' @param groups Group metadata list `res$groups`.
#' @return Character scalar.
txt_dataset_counts <- function(images, animals, fibres, groups) {
    n_img <- nrow(images)
    n_ani <- nrow(animals)
    n_fib <- nrow(fibres)
    n_ref <- unname(groups$n_per_group[[groups$reference]])
    n_oth <- unname(groups$n_per_group[[groups$other]])
    paste0(
        "The dataset contains ", n_img, " ", ifelse(n_img == 1L, "image", "images"),
        " from ", n_ani, " ", ifelse(n_ani == 1L, "animal", "animals"),
        " (", n_ref, " ", groups$reference, ", ", n_oth, " ", groups$other, "), with ",
        n_fib, " outlined ", ifelse(n_fib == 1L, "profile", "profiles"), " in total."
    )
}


#' Summary of dataset-level consistency checks and narrower-inner-region fibres
#'
#' @param checks Tibble of checks (`status` column).
#' @param inner_lt Optional `res$checks$inner_lt` tibble.
#' @return Character scalar.
txt_qc_status <- function(checks, inner_lt = NULL) {
    n_fail <- sum(checks$status == "FAIL", na.rm = TRUE)
    n_warn <- sum(checks$status == "WARN", na.rm = TRUE)
    base <- if (n_fail == 0L) "No check fails." else paste0(n_fail, " check(s) fail.")
    if (n_warn > 0L) {
        base <- paste0(base, " ", n_warn, " check(s) give a warning.")
    }
    if (!is.null(inner_lt) && nrow(inner_lt) > 0L) {
        base <- paste0(
            base, " **Inner region narrower than axon:** ",
            sum(inner_lt$inner_lt_axon),
            " complete fibre(s) affected; kept with inner-tongue thickness set to 0."
        )
    }
    base
}


#' Within-animal image mean span vs across-animal mean span
#'
#' @param per_image `res$images$per_image`.
#' @param animal_summary `res$individual$summary`.
#' @return Character scalar.
txt_image_span <- function(per_image, animal_summary) {
    fin <- dplyr::filter(per_image, is.finite(.data$mean_axon_g))
    if (nrow(fin) == 0L || nrow(animal_summary) == 0L) {
        return("Within-animal image spans cannot be summarised (no finite image means).")
    }
    img_span <- fin |>
        dplyr::group_by(.data$animal_id) |>
        dplyr::summarise(span = max(.data$mean_axon_g) - min(.data$mean_axon_g),
                         .groups = "drop")
    ani_span <- max(animal_summary$axon_g, na.rm = TRUE) -
        min(animal_summary$axon_g, na.rm = TRUE)
    paste0(
        "Within an animal, image means span ", .fmt_f(min(img_span$span), 3L),
        " to ", .fmt_f(max(img_span$span), 3L),
        " (highest minus lowest image), while the ", nrow(animal_summary),
        " animal means span ", .fmt_f(ani_span, 3L), "."
    )
}


#' Direction summary of per-animal g-ratio vs axon diameter slopes
#'
#' @param slopes_df Tibble with numeric `slope` column.
#' @param table_ref Cross-reference label for the per-animal summary table.
#' @return Character scalar.
txt_slope_direction <- function(slopes_df, table_ref = "Table 3.1") {
    s <- slopes_df$slope[is.finite(slopes_df$slope)]
    if (length(s) == 0L) {
        return(paste0("Slopes could not be estimated; see ", table_ref, "."))
    }
    if (all(s > 0)) {
        "All animals show a positive slope: larger axons have higher axon g-ratios (relatively thinner sheath)."
    } else if (all(s < 0)) {
        paste0("All animals show a negative slope: larger axons have lower axon g-ratios; see ", table_ref, ".")
    } else {
        paste0("Slopes vary in sign across animals; see ", table_ref, ".")
    }
}


#' Exact permutation/rank-test floor sentence computed from actual group sizes
#'
#' @param n_per_group Named or two-element integer vector of animal counts per group.
#' @return Character scalar.
txt_rank_test_floor <- function(n_per_group) {
    if (length(n_per_group) < 2L || any(!is.finite(n_per_group[1:2])) ||
        any(n_per_group[1:2] < 1)) {
        return("Rank-based and permutation tests are **not** used because group sizes are incomplete.")
    }
    n1 <- as.integer(n_per_group[1L])
    n2 <- as.integer(n_per_group[2L])
    splits <- choose(n1 + n2, n1)
    floor_p <- 2 / splits
    n_desc <- if (n1 == n2) {
        paste0(n1, " animals per group")
    } else {
        paste0(n1, " and ", n2, " animals per group")
    }
    qual <- if (splits <= 200) "only " else ""
    splits_fmt <- formatC(splits, format = "d", big.mark = ",")
    paste0(
        "Rank-based tests (Mann\u2013Whitney) and permutation tests are **not** used: with ",
        n_desc, " there are ", qual, splits_fmt, " possible splits (C(",
        n1 + n2, ", ", n1, ")), so the smallest attainable two-sided p-value is 2/",
        splits_fmt, " = ", .fmt_f(floor_p, 3L), "."
    )
}


#' Primary axon g-ratio comparison sentence
#'
#' @param primary_row One-row tibble from `res$tests$main` (`key == "axon_g"`).
#' @param groups `res$groups`.
#' @return Character scalar.
txt_primary_result <- function(primary_row, groups) {
    if (nrow(primary_row) == 0L || !is.finite(primary_row$diff)) {
        return("The primary axon g-ratio comparison could not be estimated.")
    }
    d <- primary_row$diff[1L]
    lo <- primary_row$ci_low[1L]
    hi <- primary_row$ci_high[1L]
    pv <- primary_row$p[1L]

    diff_phrase <- if (abs(d) < 1e-12) {
        paste0("no difference in mean axon g-ratio relative to ", groups$reference)
    } else {
        paste0(.fmt_f(abs(d), 3L), " ", if (d > 0) "higher" else "lower",
               " than ", groups$reference, " animals")
    }
    ci_phrase <- if (isTRUE(lo > 0 || hi < 0)) {
        "The 95% CI excludes zero."
    } else {
        "The 95% CI includes zero."
    }
    paste0(
        groups$other, " animals have a mean axon g-ratio ", diff_phrase,
        " (95% CI ", .fmt_f(lo, 3L), " to ", .fmt_f(hi, 3L),
        "; Welch t-test on animal means, ", p_text(pv, na = "p = NA"), "). ",
        ci_phrase
    )
}


#' Primary mixed-model vs animal-level Welch agreement sentence
#'
#' @param lmm_primary One-row tibble `res$lmm$primary`.
#' @param primary_row One-row tibble for `axon_g` from `res$tests$main`.
#' @param table_ref Cross-reference label for the animal-level primary table.
#' @return Character scalar.
txt_lmm_agreement <- function(lmm_primary, primary_row, table_ref = "Table 4.2") {
    if (is.null(lmm_primary) || is.null(primary_row) ||
        nrow(lmm_primary) == 0L || nrow(primary_row) == 0L ||
        !is.finite(lmm_primary$estimate[1L]) || !is.finite(lmm_primary$p[1L]) ||
        !is.finite(primary_row$diff[1L]) || !is.finite(primary_row$p[1L])) {
        return(paste0("Mixed-model agreement with ", table_ref, " could not be evaluated."))
    }
    agrees <- isTRUE(
        sign(lmm_primary$estimate[1L]) == sign(primary_row$diff[1L]) &
            ((lmm_primary$p[1L] < 0.05) == (primary_row$p[1L] < 0.05))
    )
    main_txt <- if (agrees) {
        paste0(
            "The mixed model agrees with ", table_ref, ": estimate ",
            .fmt_f(lmm_primary$estimate, 3L), " (", p_text(lmm_primary$p, na = "p = NA"),
            ") vs ", .fmt_f(primary_row$diff, 3L), " (", p_text(primary_row$p, na = "p = NA"), ")."
        )
    } else {
        paste0(
            "The mixed model differs from ", table_ref, " (",
            .fmt_f(lmm_primary$estimate, 3L), ", ", p_text(lmm_primary$p, na = "p = NA"),
            " vs ", .fmt_f(primary_row$diff, 3L), ", ", p_text(primary_row$p, na = "p = NA"), ")."
        )
    }
    if (isTRUE(lmm_primary$singular_fit)) {
        paste0(
            main_txt,
            " The mixed model gave a singular fit (a variance component estimated as zero), ",
            "which is common with few animals."
        )
    } else {
        main_txt
    }
}


#' Variance-component breakdown sentence
#'
#' @param vc Variance-components tibble `res$lmm$variance` (`component`, `pct`).
#' @return Character scalar.
txt_variance_shares <- function(vc) {
    pct_of <- function(comp) {
        val <- vc$pct[vc$component == comp][1L]
        if (length(val) == 0L || !is.finite(val)) "NA" else .fmt_f(val, 1L)
    }
    paste0(
        pct_of("Between fibres"), "% of the variance lies between fibres of the same image, ",
        pct_of("Between images"), "% between images within an animal, and ",
        pct_of("Between animals"), "% between animals."
    )
}


#' Summary of Holm-significant outcomes in a tested set
#'
#' Handles 0, 1 (singular), and >= 2 (plural) significant results, and formats
#' `Outcome` and/or `size_class` labels cleanly when present.
#'
#' @param tests_df Tibble containing `p_holm` and `Outcome` and/or `size_class`.
#' @param role_filter Optional `role` value to filter `tests_df` before checking.
#' @param label Noun phrase for the tested items (singular).
#' @return Character scalar.
txt_significant_set <- function(tests_df, role_filter = NULL,
                                label = "outcome") {
    d <- tests_df
    if (!is.null(role_filter) && "role" %in% names(d)) {
        d <- dplyr::filter(d, .data$role == role_filter)
    }
    if (nrow(d) == 0L) {
        return(paste0("No ", label, " was tested."))
    }
    sig <- dplyr::filter(d, is.finite(.data$p_holm), .data$p_holm < 0.05)
    if (nrow(sig) == 0L) {
        return(paste0("No ", label, " differs after Holm adjustment."))
    }
    names_vec <- if ("Outcome" %in% names(sig) && "size_class" %in% names(sig)) {
        paste0(sig$Outcome, " (", sig$size_class, " \u00b5m)")
    } else if ("Outcome" %in% names(sig)) {
        sig$Outcome
    } else if ("size_class" %in% names(sig)) {
        paste0(sig$size_class, " \u00b5m")
    } else {
        as.character(seq_len(nrow(sig)))
    }
    verb <- if (nrow(sig) == 1L) "differs" else "differ"
    paste0("After Holm adjustment, ", paste(names_vec, collapse = ", "),
           " ", verb, " between groups.")
}


#' Inner-tongue mixed-model vs animal-level Welch agreement sentence
#'
#' @param tongue_lmm `res$lmm$tongue`.
#' @param tongue_tests `res$tests$tongue`.
#' @param table_ref Cross-reference label for the animal-level inner-tongue table.
#' @return Character scalar.
txt_tongue_lmm_agreement <- function(tongue_lmm, tongue_tests, table_ref = "Table 5.2") {
    if (is.null(tongue_lmm) || is.null(tongue_tests) ||
        nrow(tongue_lmm) == 0L || nrow(tongue_tests) == 0L) {
        return(paste0("Inner-tongue mixed-model agreement with ", table_ref, " could not be evaluated."))
    }
    joined <- dplyr::left_join(
        tongue_lmm,
        dplyr::select(tongue_tests, "key", "diff"),
        by = "key"
    ) |>
        dplyr::filter(
            is.finite(.data$estimate), is.finite(.data$diff),
            is.finite(.data$p), is.finite(.data$p_animal)
        )
    if (nrow(joined) == 0L) {
        return(paste0("Inner-tongue mixed-model agreement with ", table_ref, " could not be evaluated."))
    }
    agree <- isTRUE(all(
        sign(joined$estimate) == sign(joined$diff) &
            (joined$p < 0.05) == (joined$p_animal < 0.05)
    ))
    base <- if (agree) {
        paste0("The mixed model agrees with ", table_ref,
               " on direction and p < 0.05 for all tested outcomes.")
    } else {
        paste0("The mixed model disagrees with ", table_ref,
               " on direction or p < 0.05 for at least one outcome.")
    }
    if (any(isTRUE(tongue_lmm$singular_fit) | tongue_lmm$singular_fit %in% TRUE)) {
        paste0(
            base,
            " At least one model reports a singular fit (a variance component estimated as zero), ",
            "which is common with few animals."
        )
    } else {
        base
    }
}


#' Size-distribution median shift and class significance summary
#'
#' @param dist `res$size$distribution`.
#' @param groups `res$groups`.
#' @return Character scalar.
txt_distribution_summary <- function(dist, groups) {
    q_med <- dplyr::filter(dist$quantile_tests, .data$prob == 0.5)
    med_txt <- if (nrow(q_med) > 0L && is.finite(q_med$diff[1L])) {
        paste0(
            "Median myelinated axon diameter, ", groups$other, " \u2212 ", groups$reference, ": ",
            .fmt_f(q_med$diff[1L], 3L), " \u00b5m (", p_text(q_med$p[1L], na = "p = NA"),
            "; Welch on the animal medians)."
        )
    } else {
        "Median myelinated axon diameter comparison is unavailable."
    }
    cls_raw  <- dplyr::filter(dist$class_tests, is.finite(.data$p), .data$p < 0.05)
    cls_holm <- dplyr::filter(dist$class_tests, is.finite(.data$p_holm), .data$p_holm < 0.05)
    cls_txt <- if (nrow(cls_raw) == 0L) {
        "No class differs in its share of fibres at raw p < 0.05."
    } else {
        paste0(
            "Raw p < 0.05 for the share of fibres in ", nrow(cls_raw),
            " of ", nrow(dist$class_tests), " classes (",
            nrow(cls_holm), " after Holm)."
        )
    }
    paste(med_txt, cls_txt)
}


#' Myelinated share and unmyelinated axon density group-comparison summary
#'
#' @param share_tests `res$myelination$share$tests`.
#' @param density_table_ref Cross-reference label for the myelinated fibre density table.
#' @return Character scalar.
txt_myelinated_share_result <- function(share_tests, density_table_ref = "Table 7.1") {
    if (is.null(share_tests) || nrow(share_tests) == 0L) {
        return("Myelinated share and unmyelinated axon density comparisons could not be computed.")
    }
    get_row <- function(k) dplyr::filter(share_tests, .data$key == k)
    fmt_item <- function(k, digits, unit_label) {
        r <- get_row(k)
        if (nrow(r) == 0L || !is.finite(r$diff[1L])) {
            return("unavailable")
        }
        paste0(.fmt_f(r$diff[1L], digits), " ", unit_label,
               " (Holm ", p_text(r$p_holm[1L], na = "p = NA"), ")")
    }
    paste0(
        "Myelinated share differs by ", fmt_item("pct_myel", 1L, "percentage points"),
        ", and unmyelinated axon density by ", fmt_item("density_unmy", 3L, "axons/\u00b5m\u00b2"),
        " (myelinated fibre density is reported in ", density_table_ref, ")."
    )
}


#' Summary of border-touching (edge) profile shares for myelinated and unmyelinated axons
#'
#' Summarises per-animal edge-profile percentages from `myelinated_share()` and
#' appends a warning referencing Section 2.2 when `checks_df` flags
#' under-outlined border-touching unmyelinated axons.
#'
#' @param share_df Per-animal tibble `res$myelination$share$per_animal`.
#' @param checks_df Optional checks tibble (`res$checks$extra` or `res$checks$all`).
#' @return Character scalar.
txt_unmy_edge_summary <- function(share_df, checks_df = NULL) {
    if (is.null(share_df) || nrow(share_df) == 0L ||
        !"edge_pct_unmy" %in% names(share_df) ||
        !any(is.finite(share_df$edge_pct_unmy))) {
        return("Border-touching shares could not be summarised across animals.")
    }
    fmt_range <- function(x) {
        x <- x[is.finite(x)]
        if (length(x) == 0L) {
            return("NA")
        }
        lo <- .fmt_f(min(x), 1L)
        hi <- .fmt_f(max(x), 1L)
        if (identical(lo, hi)) paste0(lo, "%") else paste0(lo, "\u2013", hi, "%")
    }
    myel_clause <- if ("edge_pct_myel" %in% names(share_df) && any(is.finite(share_df$edge_pct_myel))) {
        paste0(" (compared with ", fmt_range(share_df$edge_pct_myel), " of myelinated fibres)")
    } else {
        ""
    }
    msg <- paste0(
        "Border-touching profiles represent ", fmt_range(share_df$edge_pct_unmy),
        " of unmyelinated axons across animals", myel_clause, "."
    )
    flagged <- !is.null(checks_df) && nrow(checks_df) > 0L &&
        all(c("check", "status") %in% names(checks_df)) &&
        any(
            checks_df$check == "Unmyelinated border-touching share matches field geometry" &
                checks_df$status == "WARN",
            na.rm = TRUE
        )
    if (flagged) {
        msg <- paste0(
            msg,
            " **Warning:** the unmyelinated border-touching share is below the geometric expectation ",
            "(Section 2.2); if border-touching unmyelinated axons were under-outlined, ",
            "unmyelinated density is underestimated and myelinated share is slightly overestimated."
        )
    }
    msg
}


#' Myelination-curve parameters (d50, slope) summary
#'
#' @param curve_res `res$myelination$tests`.
#' @return Character scalar.
txt_curve_result <- function(curve_res) {
    if (is.null(curve_res) || nrow(curve_res) == 0L) {
        return("Myelination-curve comparisons could not be computed.")
    }
    fmt_item <- function(k, digits, unit_label) {
        r <- dplyr::filter(curve_res, .data$key == k)
        if (nrow(r) == 0L || !is.finite(r$diff[1L])) {
            return("unavailable")
        }
        paste0(.fmt_f(r$diff[1L], digits), " ", unit_label,
               " (Holm ", p_text(r$p_holm[1L], na = "p = NA"), ")")
    }
    paste0(
        "The myelination threshold d50 differs by ", fmt_item("d50", 3L, "\u00b5m"),
        ", and the slope by ", fmt_item("slope", 3L, "log-odds per ln-unit"), "."
    )
}


#' Linear vs ln(diameter) logistic fit comparison summary
#'
#' @param curve_cmp `res$myelination$model_comparison`.
#' @return Character scalar.
txt_curve_comparison <- function(curve_cmp) {
    if (is.null(curve_cmp) || nrow(curve_cmp) == 0L) {
        return("Model comparison between ln(d) and linear fits is unavailable.")
    }
    n_tot    <- nrow(curve_cmp)
    n_ln     <- sum(curve_cmp$better == "ln(d)", na.rm = TRUE)
    n_lin    <- sum(curve_cmp$better == "linear", na.rm = TRUE)
    n_tie    <- sum(curve_cmp$better == "tie", na.rm = TRUE)
    hl_ln    <- sum(curve_cmp$hl_p_log < 0.05, na.rm = TRUE)
    hl_lin   <- sum(curve_cmp$hl_p_linear < 0.05, na.rm = TRUE)
    paste0(
        "The ln(d) fit has the lower AIC in ", n_ln, " of ", n_tot,
        " animals, the linear fit in ", n_lin, ", and the two tie in ", n_tie,
        ". The Hosmer\u2013Lemeshow test gives p < 0.05 in ", hl_ln,
        " animal(s) on the ln(d) scale and ", hl_lin, " on the linear scale."
    )
}


#' Honest verification summary for the sample-truth section
#'
#' Evaluates each of the simulated sample differences (`myelin_g`,
#' `tongue_thickness`, `d50`) against the observed Holm-adjusted results without
#' hardcoding a claim that all three were recovered.
#'
#' @param res Full results object returned by `run_analysis()`.
#' @return Character scalar.
txt_sample_truth <- function(res) {
    check_feature <- function(tbl, key_name, label, unit = "") {
        if (is.null(tbl)) {
            return(list(hit = FALSE, text = paste0(label, ": not run")))
        }
        row <- dplyr::filter(tbl, .data$key == key_name)
        if (nrow(row) == 0L || !is.finite(row$diff[1L])) {
            return(list(hit = FALSE, text = paste0(label, ": unavailable")))
        }
        hit <- isTRUE(row$diff[1L] > 0 && is.finite(row$p_holm[1L]) && row$p_holm[1L] < 0.05)
        status <- if (hit) "detected" else "not detected as a positive difference at Holm p < 0.05"
        unit_sp <- if (nzchar(unit)) paste0(" ", unit) else ""
        list(
            hit  = hit,
            text = paste0(label, ": difference ", .fmt_f(row$diff[1L], 3L), unit_sp,
                          " (Holm ", p_text(row$p_holm[1L], na = "p = NA"), "; ", status, ")")
        )
    }

    checks <- list(
        check_feature(res$tests$main,   "myelin_g",         "Myelin g-ratio"),
        check_feature(res$tests$tongue, "tongue_thickness", "Inner-tongue thickness", "\u00b5m"),
        check_feature(if (!is.null(res$myelination)) res$myelination$tests else NULL,
                      "d50", "Myelination threshold d50", "\u00b5m")
    )
    n_hit <- sum(vapply(checks, `[[`, logical(1), "hit"))
    texts <- vapply(checks, `[[`, character(1), "text")
    paste0(
        "Summary: ", n_hit, " of ", length(checks),
        " expected features detected at Holm p < 0.05 in the simulated direction. ",
        paste(texts, collapse = "; "), "."
    )
}


#' Inner-tongue summary bullet for the final summary section
#'
#' @param tongue_tests `res$tests$tongue`.
#' @param tongue_per_animal `res$individual$tongue`.
#' @param table_ref Cross-reference label for the inner-tongue per-animal table.
#' @return Character scalar (formatted markdown list item).
txt_tongue_summary <- function(tongue_tests, tongue_per_animal, table_ref = "Table 5.1") {
    sig_txt <- if (is.null(tongue_tests) || nrow(tongue_tests) == 0L) {
        "No inner-tongue outcome was tested."
    } else {
        txt_significant_set(tongue_tests, label = "inner-tongue outcome")
    }
    thick <- if (!is.null(tongue_tests) && nrow(tongue_tests) > 0L) {
        dplyr::filter(tongue_tests, .data$key == "tongue_thickness")
    } else {
        tibble::tibble()
    }
    thick_txt <- if (nrow(thick) > 0L && is.finite(thick$diff[1L])) {
        paste0(
            "Inner-tongue thickness differs by ", .fmt_f(thick$diff[1L], 3L),
            " \u00b5m (Holm ", p_text(thick$p_holm[1L], na = "p = NA"), ")"
        )
    } else {
        "Inner-tongue thickness comparison is unavailable"
    }
    n_nt <- if (is.null(tongue_per_animal) || !"n_no_tongue" %in% names(tongue_per_animal)) {
        NA_integer_
    } else {
        sum(tongue_per_animal$n_no_tongue, na.rm = TRUE)
    }
    nt_txt <- if (is.finite(n_nt)) {
        paste0(", and ", n_nt, ifelse(n_nt == 1L, " complete fibre has", " complete fibres have"),
               " no visible inner tongue (", table_ref, ").")
    } else {
        "."
    }
    paste0("- **Inner tongue.** ", sig_txt, " ", thick_txt, nt_txt)
}


#' Generic explanation of how axon-size classes were chosen
#'
#' Reads the resolved class borders, source (`"auto"` or `"config"`), and
#' minimum per-cell fibre count from `res$size` so the justification stays
#' accurate under both automatic and manual borders.
#'
#' @param size_obj The `res$size` list from `run_analysis()`.
#' @param table_ref Cross-reference label for the size-class summary table.
#' @return Character scalar formatted as a Markdown bullet list.
txt_size_class_rationale <- function(size_obj, table_ref = "Table 7.4") {
    breaks      <- size_obj$breaks
    finite_b    <- breaks[is.finite(breaks)]
    borders_txt <- paste(finite_b, collapse = ", ")
    widths      <- round(diff(finite_b), 6)
    min_n       <- min(size_obj$class_means$n_fibres, na.rm = TRUE)
    if (!is.finite(min_n)) min_n <- 0L
    min_req     <- if (!is.null(size_obj$min_fibres) && is.finite(size_obj$min_fibres)) {
        size_obj$min_fibres
    } else {
        10L
    }

    source_bullet <- if (identical(size_obj$breaks_source, "auto")) {
        paste0(
            "- **Borders derived without group labels, not quantiles.** Uniform borders (",
            borders_txt, " \u00b5m) are derived from the pooled axon-diameter distribution ",
            "across all animals (ignoring group labels) and rounded to the distribution bin width, ",
            "so each class means the same thing in every animal and group."
        )
    } else {
        paste0(
            "- **Fixed in `config.yml`, not quantiles.** Borders (",
            borders_txt, " \u00b5m) are fixed in advance so each class means the same thing ",
            "in every animal and group; quantile classes would shift with each dataset."
        )
    }

    lower_bullet <- paste0(
        "- **Lower edge ", size_obj$small_axon_um, " \u00b5m.** Fibres narrower than ",
        size_obj$small_axon_um, " \u00b5m fall below the first size class and remain ",
        "in all overall analyses."
    )

    count_phrase <- if (min_n >= min_req) {
        paste0("every animal has at least ", min_n, " fibres per class (", table_ref, ")")
    } else if (min_n > 0L) {
        paste0(
            "the smallest animal \u00d7 class cell holds ", min_n,
            ifelse(min_n == 1L, " fibre", " fibres"),
            " (below the ", min_req, "-fibre check in ", table_ref, ")"
        )
    } else {
        paste0("at least one animal \u00d7 class cell is empty (0 fibres; ", table_ref, ")")
    }

    step_bullet <- if (length(widths) == 0L) {
        paste0(
            "- **Single threshold at ", finite_b[1L], " \u00b5m.** One split defines two classes; ",
            count_phrase, "."
        )
    } else if (length(unique(widths)) == 1L) {
        paste0(
            "- **Uniform ", widths[1L], " \u00b5m steps.** Wide enough that ",
            count_phrase, ", and narrow enough that the g-ratio varies little within each class."
        )
    } else {
        paste0(
            "- **Class widths (", paste(widths, collapse = ", "), " \u00b5m).** ",
            "Keeping axon sizes comparable within each class; ", count_phrase, "."
        )
    }

    top_bullet <- if (is.infinite(utils::tail(breaks, 1L))) {
        paste0(
            "- **Top class \u2265 ", utils::tail(finite_b, 1L), " \u00b5m, open.** Large axons ",
            "are sparser, so leaving the upper class open avoids splitting the upper tail into sparsely populated classes."
        )
    } else {
        paste0(
            "- **Top class closed at ", utils::tail(finite_b, 1L), " \u00b5m.** Fibres above ",
            utils::tail(finite_b, 1L), " \u00b5m fall outside the configured classes."
        )
    }

    paste(c(source_bullet, lower_bullet, step_bullet, top_bullet), collapse = "\n")
}


#' Calibre-scale note for size-matched predictions and slopes
#'
#' Reports when `size_match$scale` is `"log"` (`ln(d)`), or alerts when
#' linear size-matching is used despite a significant group shift in myelinated
#' axon diameter (`p < 0.05`).
#'
#' @param res Results list returned by `run_analysis()`.
#' @return Character scalar (empty string `""` when no note applies).
txt_calibre_scale_note <- function(res) {
    scale <- if (!is.null(res$animal) && !is.null(res$animal$scale)) {
        res$animal$scale
    } else {
        "linear"
    }
    if (identical(scale, "log")) {
        return(
            paste0(
                "Within-animal size-matching and slopes in this section are fitted against ",
                "ln(axon diameter) (size_match: scale: \"log\" in config.yml) to capture g-ratio curvature ",
                "across shifted or wide axon calibres."
            )
        )
    }

    tbl <- if (!is.null(res$tests) && !is.null(res$tests$extended)) {
        res$tests$extended
    } else if (!is.null(res$tests)) {
        res$tests$main
    } else {
        NULL
    }
    if (!is.data.frame(tbl) || !all(c("key", "p") %in% names(tbl))) {
        return("")
    }
    row <- dplyr::filter(tbl, .data$key == "axon_diam")
    if (nrow(row) > 0L && is.finite(row$p[1L]) && row$p[1L] < 0.05) {
        return(
            paste0(
                "Note: myelinated axon diameter differs between groups (Welch ",
                p_text(row$p[1L], na = "p = NA"),
                "). When axon calibres differ markedly, consider setting ",
                "size_match: scale: \"log\" in config.yml to evaluate size-matching ",
                "on ln(d) (chapter Note 6)."
            )
        )
    }
    ""
}


#' Compact multi-compartment diagnostic profile summary table
#'
#' Summarises the active core diagnostic metrics across total sheath, compact
#' myelin, inner tongue, and myelination compartments in a <= 6-column tibble.
#'
#' @param res Results list returned by `run_analysis()`.
#' @return A tibble with columns `Compartment`, `Metric`,
#'   `Difference [95% CI]`, `p`, `Holm p`, and `Direction`.
diagnostic_profile_table <- function(res) {
    has_inner <- isTRUE(res$flags$has_inner)
    has_unmy  <- isTRUE(res$flags$has_unmy)
    other_grp <- if (!is.null(res$groups) && !is.null(res$groups$other)) res$groups$other else "other"

    pick_rows <- function(tbl, keys, compartment) {
        if (!is.data.frame(tbl) || nrow(tbl) == 0L || !"key" %in% names(tbl)) {
            return(NULL)
        }
        matched <- lapply(keys, function(k) {
            r <- dplyr::filter(tbl, .data$key == k)
            if (nrow(r) == 0L) {
                return(NULL)
            }
            r <- r[1L, , drop = FALSE]
            tibble::tibble(
                key         = k,
                Compartment = compartment,
                Metric      = if ("Outcome" %in% names(r)) as.character(r$Outcome[1L]) else k,
                diff        = as.numeric(r$diff[1L]),
                ci_low      = as.numeric(r$ci_low[1L]),
                ci_high     = as.numeric(r$ci_high[1L]),
                p           = as.numeric(r$p[1L]),
                p_holm      = if ("p_holm" %in% names(r)) as.numeric(r$p_holm[1L]) else NA_real_
            )
        })
        matched <- Filter(Negate(is.null), matched)
        if (length(matched) == 0L) NULL else dplyr::bind_rows(matched)
    }

    parts <- list(
        pick_rows(res$tests$main, c("axon_g", "size_matched_g"), "Total sheath")
    )
    if (has_inner) {
        parts <- c(
            parts,
            list(
                pick_rows(res$tests$main, "size_matched_myelin_g", "Compact myelin"),
                pick_rows(res$tests$tongue, c("tongue_thickness", "size_matched_tongue_frac"), "Inner tongue")
            )
        )
    }
    if (has_unmy && !is.null(res$myelination)) {
        myel_tbl <- if (!is.null(res$myelination$all_tests)) {
            res$myelination$all_tests
        } else {
            dplyr::bind_rows(
                if (!is.null(res$myelination$share)) res$myelination$share$tests,
                res$myelination$tests
            )
        }
        parts <- c(parts, list(pick_rows(myel_tbl, c("pct_myel", "d50"), "Myelination")))
    }

    parts <- Filter(Negate(is.null), parts)
    if (length(parts) == 0L) {
        return(tibble::tibble(
            Compartment           = character(0),
            Metric                = character(0),
            `Difference [95% CI]` = character(0),
            p                     = character(0),
            `Holm p`              = character(0),
            Direction             = character(0)
        ))
    }

    rows <- dplyr::bind_rows(parts)
    digits_vec <- ifelse(rows$key == "pct_myel", 1L, 3L)

    dir_vec <- vapply(seq_len(nrow(rows)), function(i) {
        d <- rows$diff[i]
        pv <- rows$p[i]
        ph <- rows$p_holm[i]
        if (!is.finite(d)) {
            return("")
        }
        if (abs(d) < 1e-12) {
            return("No difference")
        }
        base <- paste0(if (d > 0) "Higher in " else "Lower in ", other_grp)
        sig <- if (is.finite(ph) && ph < 0.05) {
            " (Holm p < 0.05)"
        } else if (is.na(ph) && is.finite(pv) && pv < 0.05) {
            " (p < 0.05)"
        } else {
            ""
        }
        paste0(base, sig)
    }, character(1))

    tibble::tibble(
        Compartment           = rows$Compartment,
        Metric                = rows$Metric,
        `Difference [95% CI]` = fmt_diff_ci(rows$diff, rows$ci_low, rows$ci_high, digits = digits_vec),
        p                     = fmt_p(rows$p),
        `Holm p`              = fmt_p(rows$p_holm),
        Direction             = dir_vec
    )
}
