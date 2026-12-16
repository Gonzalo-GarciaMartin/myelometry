#!/usr/bin/env Rscript
# ==============================================================================
# scripts/run_pitfall_simulations.R — run chapter pitfall simulations
# ==============================================================================
# Usage (from the repository root):
#   Rscript scripts/run_pitfall_simulations.R [--quick] [--out <csv_path>]
# ==============================================================================

parse_cli_args <- function(args) {
    quick    <- FALSE
    out_path <- NULL
    i <- 1L
    while (i <= length(args)) {
        a <- args[[i]]
        if (a == "--quick") {
            quick <- TRUE
        } else if (a == "--out") {
            if (i == length(args)) {
                stop("--out requires a file path argument.", call. = FALSE)
            }
            i <- i + 1L
            out_path <- args[[i]]
        } else if (startsWith(a, "--out=")) {
            out_path <- sub("^--out=", "", a)
            if (!nzchar(out_path)) {
                stop("--out= requires a non-empty file path.", call. = FALSE)
            }
        } else {
            stop("Unknown argument: ", a,
                 ". Usage: Rscript scripts/run_pitfall_simulations.R [--quick] [--out <csv_path>]",
                 call. = FALSE)
        }
        i <- i + 1L
    }
    list(quick = quick, out_path = out_path)
}

run_mc_replicates <- function(n_rep, scenario, params = list(), eval_fn, seed) {
    set.seed(seed)
    rows <- vector("list", n_rep)
    for (r in seq_len(n_rep)) {
        sim <- simulate_scenario(scenario, params = params)
        rows[[r]] <- dplyr::mutate(eval_fn(sim), rep = r)
    }
    dplyr::bind_rows(rows)
}

summarise_null_effect <- function(n_rep, n_rep_lmm) {
    grid <- c(0.053, 0.123, 0.213)
    fast <- evaluate_null_effect(
        n_rep            = n_rep,
        g_sd_animal_grid = grid,
        n_animals        = 4L,
        n_images         = 6L,
        n_axons          = 95L,
        include_lmm      = FALSE,
        seed             = 20261203L
    )$summary |>
        dplyr::select(-"fpr_lmm")
    lmm <- evaluate_null_effect(
        n_rep            = n_rep_lmm,
        g_sd_animal_grid = grid,
        n_animals        = 4L,
        n_images         = 6L,
        n_axons          = 95L,
        include_lmm      = TRUE,
        seed             = 20261208L
    )$summary |>
        dplyr::select("g_sd_animal", n_rep_lmm = "n_rep", "fpr_lmm")

    dplyr::left_join(fast, lmm, by = "g_sd_animal")
}

summarise_outcome_reps <- function(reps, n_rep, outcome_order) {
    reps |>
        dplyr::group_by(.data$outcome, .data$method_role) |>
        dplyr::summarise(
            n_rep        = as.integer(n_rep),
            mean_ref     = mean(.data$reference_mean, na.rm = TRUE),
            mean_other   = mean(.data$other_mean, na.rm = TRUE),
            mean_diff    = mean(.data$diff, na.rm = TRUE),
            sd_diff      = stats::sd(.data$diff, na.rm = TRUE),
            rate_p_lt_05 = mean(.data$p < 0.05, na.rm = TRUE),
            .groups      = "drop"
        ) |>
        dplyr::arrange(match(.data$outcome, outcome_order))
}

summarise_calibre_shift <- function(n_rep) {
    reps <- run_mc_replicates(
        n_rep    = n_rep,
        scenario = "calibre_shift",
        eval_fn  = evaluate_calibre_shift,
        seed     = 20261204L
    )
    summarise_outcome_reps(
        reps, n_rep,
        c("axon_g", "size_matched_g", "size_matched_g_log", "axon_diam")
    )
}

summarise_inner_tongue <- function(n_rep) {
    reps <- run_mc_replicates(
        n_rep    = n_rep,
        scenario = "inner_tongue",
        eval_fn  = evaluate_inner_tongue,
        seed     = 20261205L
    )
    summarise_outcome_reps(
        reps, n_rep,
        c("axon_g", "myelin_g", "tongue_thickness", "tongue_frac")
    )
}

summarise_hypermyelination <- function(n_rep) {
    reps <- run_mc_replicates(
        n_rep    = n_rep,
        scenario = "hypermyelination",
        eval_fn  = function(sim) {
            out <- evaluate_outcome_filter(sim, g_cutoffs = c(0.4, 0.5))
            measured <- add_measures(sim$fibres)
            classified <- classify_profiles(measured, floor_um2 = 0.0071)
            eligible <- classified$category != "null" &
                classified$edge == 0L &
                is.finite(classified$axon_g) & classified$axon_g > 0 & classified$axon_g < 1 &
                is.finite(classified$myelin_g) & classified$myelin_g > 0 & classified$myelin_g < 1
            is_speck <- paste(classified$image_id, classified$fibre_id, sep = ":") %in%
                sim$truth$untraced_injected_keys
            grp_map <- stats::setNames(as.character(sim$animals$group), sim$animals$animal_id)
            row_grp <- unname(grp_map[classified$animal_id])
            ref_grp <- as.character(sim$animals$group[1L])
            oth_grp <- setdiff(unique(as.character(sim$animals$group)), ref_grp)[1L]
            n_real_other <- sum(eligible & !is_speck & row_grp == oth_grp)
            n_real_tot   <- sum(eligible & !is_speck)
            dplyr::mutate(
                out,
                pct_dropped_all   = (.data$real_dropped_ref + .data$real_dropped_other) / n_real_tot * 100,
                pct_dropped_other = .data$real_dropped_other / n_real_other * 100
            )
        },
        seed     = 20261206L
    )
    reps |>
        dplyr::group_by(.data$method, .data$outcome, .data$cutoff) |>
        dplyr::summarise(
            n_rep                   = as.integer(n_rep),
            mean_ref                = mean(.data$reference_mean, na.rm = TRUE),
            mean_other              = mean(.data$other_mean, na.rm = TRUE),
            mean_diff               = mean(.data$diff, na.rm = TRUE),
            mean_real_dropped_ref   = mean(.data$real_dropped_ref, na.rm = TRUE),
            mean_real_dropped_other = mean(.data$real_dropped_other, na.rm = TRUE),
            mean_pct_dropped_all    = mean(.data$pct_dropped_all, na.rm = TRUE),
            mean_pct_dropped_other  = mean(.data$pct_dropped_other, na.rm = TRUE),
            mean_specks_kept        = mean(.data$specks_kept, na.rm = TRUE),
            rate_p_lt_05            = mean(.data$p < 0.05, na.rm = TRUE),
            .groups                 = "drop"
        ) |>
        dplyr::arrange(.data$method, .data$cutoff, .data$outcome)
}

build_tidy_export <- function(null_tbl, cal_tbl, tongue_tbl, hyper_tbl) {
    dplyr::bind_rows(
        dplyr::mutate(null_tbl, scenario = "null_effect"),
        dplyr::mutate(cal_tbl, scenario = "calibre_shift"),
        dplyr::mutate(tongue_tbl, scenario = "inner_tongue"),
        dplyr::mutate(hyper_tbl, scenario = "hypermyelination")
    ) |>
        dplyr::relocate("scenario")
}

print_section <- function(title, tbl) {
    cat("\n=== ", title, " ===\n", sep = "")
    print(as.data.frame(tbl), digits = 4, row.names = FALSE)
}

main <- function() {
    if (!file.exists("R/load.R")) {
        stop("Run this script from the repository root (directory containing R/load.R).", call. = FALSE)
    }
    opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))

    source("R/load.R", local = environment(main))
    source_library("R", envir = environment(main))

    n_rep_null <- if (opts$quick) 20L else 1000L
    n_rep_lmm  <- if (opts$quick) 10L else 150L
    n_rep_scen <- if (opts$quick) 20L else 300L

    cat(sprintf(
        "Running chapter pitfall simulations (%s mode: null=%d, lmm=%d, scenarios=%d)\n",
        if (opts$quick) "quick" else "full",
        n_rep_null, n_rep_lmm, n_rep_scen
    ))

    null_tbl   <- summarise_null_effect(n_rep_null, n_rep_lmm)
    cal_tbl    <- summarise_calibre_shift(n_rep_scen)
    tongue_tbl <- summarise_inner_tongue(n_rep_scen)
    hyper_tbl  <- summarise_hypermyelination(n_rep_scen)

    print_section("Scenario 1: Null effect (pseudoreplication vs animal-level & LMM)", null_tbl)
    print_section("Scenario 2: Calibre shift (axon_g vs linear & log size_matched_g)", cal_tbl)
    print_section("Scenario 3: Inner-tongue expansion (axon_g vs myelin_g & tongue metrics)", tongue_tbl)
    print_section("Scenario 4: Hypermyelination (area_floor vs axon_g cutoffs)", hyper_tbl)

    if (!is.null(opts$out_path)) {
        out_dir <- dirname(opts$out_path)
        if (!dir.exists(out_dir)) {
            dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
        }
        tidy_df <- build_tidy_export(null_tbl, cal_tbl, tongue_tbl, hyper_tbl)
        readr::write_csv(tidy_df, opts$out_path, na = "")
        cat("\nWrote summary CSV: ", opts$out_path, "\n", sep = "")
    }
}

if (sys.nframe() == 0L) {
    main()
}
