# ==============================================================================
# R/curve.R — myelination curve (d50 and slope on ln(diameter))
# ==============================================================================
# Requires unmyelinated axons to be outlined alongside
# myelinated fibres (`unmyelinated.csv`). Only complete myelinated fibres and
# non-edge unmyelinated axons enter, because edge profiles have truncated areas
# and no valid diameter.
#
# The curve is fitted on ln(axon diameter): P(myelinated) = plogis(a + b ln d).
# A linear fit (P ~ d) is kept only for the per-animal comparison table
# (`curve_model_comparison()`), which says which scale fits better.
# ==============================================================================


#' Axons of the myelination curve: myelinated fibres and unmyelinated axons
#'
#' Complete myelinated fibres (`myelinated = 1`) and non-edge unmyelinated axons
#' (`myelinated = 0`), one row per axon, joined to the animal's group.
#'
#' @param fibres Fibre tibble (complete fibres, or all profiles if `category` is
#'   present, in which case non-complete profiles are excluded). Edge fibres are
#'   always excluded.
#' @param unmyelinated Unmyelinated axon tibble (`animal_id`, `axon_area_um2` or
#'   `axon_diam`, `edge`).
#' @param animals Animal metadata tibble (`animal_id`, `group`).
#' @param images Optional images metadata tibble; when it contains an
#'   `unmyelinated_traced` column, only images with `unmyelinated_traced == 1`
#'   are included.
#' @return Tibble `animal_id`, `group`, `axon_diam`, `myelinated`.
curve_axons <- function(fibres, unmyelinated, animals, images = NULL) {
    traced_ids <- if (!is.null(images) && "unmyelinated_traced" %in% names(images)) {
        as.character(images$image_id[images$unmyelinated_traced %in% 1])
    } else {
        NULL
    }

    myel <- fibres
    if ("category" %in% names(myel)) {
        myel <- dplyr::filter(myel, .data$category == "complete")
    }
    if (!is.null(traced_ids) && "image_id" %in% names(myel)) {
        myel <- dplyr::filter(myel, as.character(.data$image_id) %in% traced_ids)
    }
    myel <- myel |>
        dplyr::filter(.data$edge == 0, is.finite(.data$axon_diam), .data$axon_diam > 0) |>
        dplyr::transmute(
            animal_id  = as.character(.data$animal_id),
            axon_diam  = .data$axon_diam,
            myelinated = 1L
        )

    unmy <- unmyelinated
    if (!"axon_diam" %in% names(unmy)) {
        unmy <- dplyr::mutate(unmy, axon_diam = 2 * sqrt(.data$axon_area_um2 / pi))
    }
    if (!is.null(traced_ids) && "image_id" %in% names(unmy)) {
        unmy <- dplyr::filter(unmy, as.character(.data$image_id) %in% traced_ids)
    }
    unmy <- unmy |>
        dplyr::filter(.data$edge == 0, is.finite(.data$axon_diam), .data$axon_diam > 0) |>
        dplyr::transmute(
            animal_id  = as.character(.data$animal_id),
            axon_diam  = .data$axon_diam,
            myelinated = 0L
        )

    dplyr::bind_rows(myel, unmy) |>
        dplyr::inner_join(
            dplyr::mutate(dplyr::select(animals, "animal_id", "group"),
                          animal_id = as.character(.data$animal_id)),
            by = "animal_id"
        )
}


#' Per-animal logistic myelination curve on ln(axon diameter)
#'
#' Fits one `glm(myelinated ~ log(axon_diam), binomial)` per animal
#' using complete myelinated fibres and non-edge unmyelinated axons. Returns
#' each animal's `d50 = exp(-a / b)` (um at P = 0.5), `slope` b (log-odds per
#' unit of ln(d)) and `fold_10_90 = exp(2 * log(9) / b)` (factor by which the
#' diameter grows from 10% to 90% myelinated).
#'
#' Fit problems are recorded in the table and never stop the analysis:
#' `fit_warning` (warnings of `glm`, such as perfect separation, or one class
#' only), `flag_decreasing` (slope <= 0) and `flag_d50_outside` (d50 outside the
#' animal's observed diameter range).
#'
#' Requires unmyelinated axons (`unmyelinated.csv`). If `unmyelinated` is
#' `NULL`, emits a message and returns `NULL`.
#'
#' @inheritParams curve_axons
#' @return Tibble with one row per animal, or `NULL` if `unmyelinated` is `NULL`.
myelination_curve <- function(fibres, unmyelinated, animals, images = NULL) {
    if (is.null(unmyelinated)) {
        message("No unmyelinated axon table provided; skipping myelination curve.")
        return(NULL)
    }
    axons <- curve_axons(fibres, unmyelinated, animals, images = images)

    fit_one <- function(d) {
        warn <- character(0)
        n_ax <- nrow(d)
        n_my <- sum(d$myelinated == 1L)
        n_un <- sum(d$myelinated == 0L)
        base <- tibble::tibble(
            n_axons          = n_ax,
            n_myelinated     = n_my,
            n_unmyelinated   = n_un,
            share_myelinated = if (n_ax > 0L) n_my / n_ax else NA_real_
        )
        if (n_ax == 0L) {
            return(dplyr::bind_cols(
                base,
                tibble::tibble(
                    intercept = NA_real_, slope = NA_real_, d50 = NA_real_,
                    fold_10_90 = NA_real_, min_diam = NA_real_, max_diam = NA_real_,
                    fit_warning = "no traced axons",
                    flag_decreasing = FALSE, flag_d50_outside = FALSE
                )
            ))
        }
        rng <- tibble::tibble(min_diam = min(d$axon_diam), max_diam = max(d$axon_diam))

        if (n_my == 0L || n_un == 0L) {
            return(dplyr::bind_cols(
                base,
                tibble::tibble(intercept = NA_real_, slope = NA_real_, d50 = NA_real_,
                               fold_10_90 = NA_real_),
                rng,
                tibble::tibble(fit_warning = "only one class present",
                               flag_decreasing = FALSE, flag_d50_outside = FALSE)
            ))
        }

        fit <- withCallingHandlers(
            tryCatch(
                stats::glm(myelinated ~ log(axon_diam), family = stats::binomial(), data = d),
                error = function(e) {
                    warn <<- c(warn, paste("fit failed:", conditionMessage(e)))
                    NULL
                }
            ),
            warning = function(w) {
                warn <<- c(warn, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        )
        eps  <- sqrt(.Machine$double.eps)
        b    <- if (is.null(fit)) c(NA_real_, NA_real_) else unname(stats::coef(fit))
        b_ok <- length(b) >= 2L && is.finite(b[1L]) && is.finite(b[2L])
        flat <- b_ok && abs(b[2L]) <= eps
        d50  <- if (b_ok && !flat) exp(-b[1L] / b[2L]) else NA_real_
        if (!is.finite(d50)) {
            d50 <- NA_real_
        }
        fold <- if (b_ok && b[2L] > eps) exp(2 * log(9) / b[2L]) else NA_real_
        if (!is.finite(fold)) {
            fold <- NA_real_
        }
        dplyr::bind_cols(
            base,
            tibble::tibble(
                intercept  = if (b_ok) b[1L] else NA_real_,
                slope      = if (b_ok) b[2L] else NA_real_,
                d50        = d50,
                fold_10_90 = fold
            ),
            rng,
            tibble::tibble(
                fit_warning      = if (length(warn) > 0L) paste(unique(warn), collapse = "; ")
                                   else NA_character_,
                flag_decreasing  = b_ok && (b[2L] <= eps),
                flag_d50_outside = (is.finite(d50) && (d50 <= rng$min_diam | d50 >= rng$max_diam)) ||
                    (b_ok && !flat && !is.finite(d50))
            )
        )
    }

    ani_tbl <- dplyr::distinct(animals, .data$animal_id, .data$group) |>
        dplyr::mutate(animal_id = as.character(.data$animal_id))

    if (nrow(ani_tbl) == 0L) {
        return(tibble::tibble(
            animal_id        = character(),
            group            = if (is.factor(ani_tbl$group)) factor(character(), levels = levels(ani_tbl$group)) else character(),
            n_axons          = integer(),
            n_myelinated     = integer(),
            n_unmyelinated   = integer(),
            share_myelinated = numeric(),
            intercept        = numeric(),
            slope            = numeric(),
            d50              = numeric(),
            fold_10_90       = numeric(),
            min_diam         = numeric(),
            max_diam         = numeric(),
            fit_warning      = character(),
            flag_decreasing  = logical(),
            flag_d50_outside = logical()
        ))
    }

    purrr::map(seq_len(nrow(ani_tbl)), function(i) {
        aid <- ani_tbl$animal_id[i]
        grp <- ani_tbl$group[i]
        d <- dplyr::filter(axons, as.character(.data$animal_id) == aid)
        dplyr::bind_cols(tibble::tibble(animal_id = aid, group = grp), fit_one(d))
    }) |>
        purrr::list_rbind()
}


#' Format all active per-animal fit notes without hiding warnings behind each other
#'
#' @param curve_df Output tibble from `myelination_curve()`.
#' @return Character vector of semicolon-joined fit notes (`"none"` when clean).
format_curve_fit_notes <- function(curve_df) {
    vapply(seq_len(nrow(curve_df)), function(i) {
        parts <- character(0)
        fw <- curve_df$fit_warning[i]
        if (!is.na(fw) && nzchar(trimws(fw))) {
            parts <- c(parts, fw)
        }
        if (isTRUE(curve_df$flag_decreasing[i])) {
            parts <- c(parts, "curve decreases with diameter")
        }
        if (isTRUE(curve_df$flag_d50_outside[i])) {
            parts <- c(parts, "d50 outside the animal's diameter range")
        }
        if (length(parts) == 0L) "none" else paste(parts, collapse = "; ")
    }, character(1))
}


#' Hosmer-Lemeshow goodness-of-fit test of a binary fit
#'
#' Observations are split into up to `g` groups by fitted probability; the
#' statistic compares observed and expected myelinated counts and has `g - 2`
#' degrees of freedom. Returns `NA` when the statistic cannot be computed
#' (fewer than 3 groups, or fitted probabilities of exactly 0 or 1).
#'
#' This is a descriptive goodness-of-fit diagnostic assuming independent
#' Bernoulli observations. In TEM data, pooling axons across micrographs of one
#' animal ignores within-animal image clustering (image-to-image heterogeneity in
#' myelination), which can inflate the test statistic and lower `hl_p` even when
#' the functional shape fits well.
#'
#' @param y 0/1 outcome.
#' @param p_hat Fitted probabilities.
#' @param g Maximum number of groups.
#' @return One-row tibble `hl_chi2`, `hl_p`.
hosmer_lemeshow <- function(y, p_hat, g = 10) {
    na_row <- tibble::tibble(hl_chi2 = NA_real_, hl_p = NA_real_)
    keep <- is.finite(y) & is.finite(p_hat)
    y <- y[keep]
    p_hat <- p_hat[keep]
    if (length(y) == 0L) {
        return(na_row)
    }
    brk <- unique(stats::quantile(p_hat, probs = seq(0, 1, length.out = g + 1)))
    if (length(brk) < 2L) {
        return(na_row)
    }
    grp  <- droplevels(cut(p_hat, brk, include.lowest = TRUE))
    obs  <- tapply(y, grp, sum)
    expd <- tapply(p_hat, grp, sum)
    n    <- tapply(y, grp, length)
    df   <- length(obs) - 2L
    if (df < 1L || any(!is.finite(expd)) || any(expd <= 0) || any(expd >= n)) {
        return(na_row)
    }
    chi2 <- sum((obs - expd)^2 / (expd * (1 - expd / n)))
    if (!is.finite(chi2)) {
        return(na_row)
    }
    tibble::tibble(hl_chi2 = chi2, hl_p = stats::pchisq(chi2, df = df, lower.tail = FALSE))
}


#' Per-animal comparison of the linear and the ln(diameter) logistic fits
#'
#' Fits `myelinated ~ axon_diam` and `myelinated ~ log(axon_diam)` for every
#' animal and reports the AIC and the Hosmer-Lemeshow test of both. `better` is
#' the scale with the lower AIC, or `"tie"` when the AICs differ by 2 or less.
#' The report uses the ln(d) fit whichever scale wins; this table is the check.
#'
#' Both per-animal GLM AIC and Hosmer-Lemeshow p-values assume independence
#' across axons and images within an animal and are therefore descriptive
#' within-animal diagnostics for functional form only. Between-group comparisons
#' in `curve_tests()` operate on one summary value per animal and are unaffected
#' by within-animal image clustering.
#'
#' @inheritParams curve_axons
#' @return Tibble with one row per animal (`animal_id`, `group`, `aic_linear`,
#'   `aic_log`, `delta_aic` = linear minus ln, `better`, `hl_chi2_*`, `hl_p_*`,
#'   `fit_warning_linear`, `fit_warning_log`, `fit_warning`), or `NULL` if
#'   `unmyelinated` is `NULL`.
curve_model_comparison <- function(fibres, unmyelinated, animals, images = NULL) {
    if (is.null(unmyelinated)) {
        return(NULL)
    }
    axons <- curve_axons(fibres, unmyelinated, animals, images = images)

    compare_one <- function(d) {
        na_row <- function(note, warn_lin = note, warn_log = note) tibble::tibble(
            aic_linear = NA_real_, aic_log = NA_real_, delta_aic = NA_real_,
            better = NA_character_, hl_chi2_linear = NA_real_, hl_p_linear = NA_real_,
            hl_chi2_log = NA_real_, hl_p_log = NA_real_,
            fit_warning_linear = warn_lin, fit_warning_log = warn_log,
            fit_warning = note
        )
        if (nrow(d) == 0L) {
            return(na_row("no traced axons"))
        }
        if (length(unique(d$myelinated)) < 2L) {
            return(na_row("only one class present"))
        }
        quiet_glm <- function(f) {
            w_vec <- character(0)
            fit <- withCallingHandlers(
                tryCatch(
                    stats::glm(f, family = stats::binomial(), data = d),
                    error = function(e) {
                        w_vec <<- c(w_vec, paste("fit failed:", conditionMessage(e)))
                        NULL
                    }
                ),
                warning = function(w) {
                    w_vec <<- c(w_vec, conditionMessage(w))
                    invokeRestart("muffleWarning")
                }
            )
            list(
                fit  = fit,
                warn = if (length(w_vec) > 0L) paste(unique(w_vec), collapse = "; ")
                       else NA_character_
            )
        }
        res_lin <- quiet_glm(myelinated ~ axon_diam)
        res_lg  <- quiet_glm(myelinated ~ log(axon_diam))
        parts <- c(
            if (!is.na(res_lin$warn)) paste0("linear: ", res_lin$warn),
            if (!is.na(res_lg$warn))  paste0("ln(d): ", res_lg$warn)
        )
        combined_warn <- if (length(parts) > 0L) paste(parts, collapse = "; ") else NA_character_
        if (is.null(res_lin$fit) || is.null(res_lg$fit)) {
            return(na_row(combined_warn, warn_lin = res_lin$warn, warn_log = res_lg$warn))
        }
        lin    <- res_lin$fit
        lg     <- res_lg$fit
        hl_lin <- hosmer_lemeshow(d$myelinated, stats::fitted(lin))
        hl_log <- hosmer_lemeshow(d$myelinated, stats::fitted(lg))
        delta  <- stats::AIC(lin) - stats::AIC(lg)
        tibble::tibble(
            aic_linear         = stats::AIC(lin),
            aic_log            = stats::AIC(lg),
            delta_aic          = delta,
            better             = if (!is.finite(delta)) NA_character_ else if (abs(delta) <= 2) "tie" else if (delta > 0) "ln(d)" else "linear",
            hl_chi2_linear     = hl_lin$hl_chi2,
            hl_p_linear        = hl_lin$hl_p,
            hl_chi2_log        = hl_log$hl_chi2,
            hl_p_log           = hl_log$hl_p,
            fit_warning_linear = res_lin$warn,
            fit_warning_log    = res_lg$warn,
            fit_warning        = combined_warn
        )
    }

    ani_tbl <- dplyr::distinct(animals, .data$animal_id, .data$group) |>
        dplyr::mutate(animal_id = as.character(.data$animal_id))

    if (nrow(ani_tbl) == 0L) {
        return(tibble::tibble(
            animal_id          = character(),
            group              = if (is.factor(ani_tbl$group)) factor(character(), levels = levels(ani_tbl$group)) else character(),
            aic_linear         = numeric(),
            aic_log            = numeric(),
            delta_aic          = numeric(),
            better             = character(),
            hl_chi2_linear     = numeric(),
            hl_p_linear        = numeric(),
            hl_chi2_log        = numeric(),
            hl_p_log           = numeric(),
            fit_warning_linear = character(),
            fit_warning_log    = character(),
            fit_warning        = character()
        ))
    }

    purrr::map(seq_len(nrow(ani_tbl)), function(i) {
        aid <- ani_tbl$animal_id[i]
        grp <- ani_tbl$group[i]
        d <- dplyr::filter(axons, as.character(.data$animal_id) == aid)
        dplyr::bind_cols(tibble::tibble(animal_id = aid, group = grp), compare_one(d))
    }) |>
        purrr::list_rbind()
}


#' Group comparison of myelination-curve parameters
#'
#' Welch test on one value per animal for `d50` and `slope`, with Holm
#' adjustment over the two curve parameters (via `group_diff()`, requires
#' `stats.R`; percentage of myelinated axons is tested in `myelinated_share_tests()`).
#' When `exclude_flagged` is `TRUE` (default), animals with a GLM `fit_warning`
#' are excluded from both tests and animals with `flag_decreasing` are also
#' excluded from the `d50` test.
#'
#' @param curve_df Output tibble from `myelination_curve()`.
#' @param exclude_flagged Logical; exclude flagged fits from group tests
#'   (default `TRUE`).
#' @return Tibble with one row per parameter, or `NULL` if `curve_df` is `NULL`.
curve_tests <- function(curve_df, exclude_flagged = TRUE) {
    if (is.null(curve_df)) {
        return(NULL)
    }
    tested <- dplyr::filter(curve_df, !is.na(.data$group))
    if (!is.factor(tested$group)) {
        tested$group <- factor(tested$group)
    }

    has_fw  <- "fit_warning" %in% names(tested)
    has_dec <- "flag_decreasing" %in% names(tested)
    bad_fit <- if (isTRUE(exclude_flagged) && has_fw) {
        !is.na(tested$fit_warning) & nzchar(trimws(tested$fit_warning))
    } else {
        rep(FALSE, nrow(tested))
    }
    dec_fit <- if (isTRUE(exclude_flagged) && has_dec) {
        vapply(tested$flag_decreasing, isTRUE, logical(1))
    } else {
        rep(FALSE, nrow(tested))
    }

    params <- tibble::tribble(
        ~key,    ~Outcome,
        "d50",   "Myelination threshold d50 (\u00b5m)",
        "slope", "Slope (log-odds per ln-unit of diameter)"
    )

    res <- purrr::map(params$key, function(k) {
        keep <- if (k == "d50") !(bad_fit | dec_fit) else !bad_fit
        sub_df <- tested[keep, , drop = FALSE]
        dplyr::mutate(group_diff(sub_df[[k]], sub_df$group), key = k)
    }) |>
        purrr::list_rbind()

    out <- dplyr::left_join(params, res, by = "key")
    out$p_holm <- NA_real_
    idx <- is.finite(out$p)
    if (any(idx)) {
        out$p_holm[idx] <- stats::p.adjust(out$p[idx], method = "holm")
    }
    out
}


#' Grid of axon diameters for the fitted curves
#'
#' Starts above 0 (ln(0) is undefined; the curve is 0% there) and ends at the
#' right edge of the plot.
#'
#' @param x_max Right edge (um).
#' @param n Number of grid points.
#' @return Numeric vector.
curve_grid <- function(x_max, n = 200L) {
    seq(x_max / n, x_max, length.out = n)
}


#' Predicted myelination probability curves for plotting
#'
#' Evaluates each animal's fitted ln(d) logistic curve over a grid of diameters.
#' Animals without a finite fit are left out.
#'
#' @param curve_df Output tibble from `myelination_curve()`.
#' @param diam_grid Numeric vector of axon diameters (um). If `NULL`, uses
#'   `curve_grid()` up to `x_max`.
#' @param x_max Right edge of the default grid; if `NULL`, the largest observed
#'   diameter.
#' @param exclude_flagged Logical; exclude animals with a `fit_warning` so
#'   plotted curves match `curve_tests()` (default `TRUE`).
#' @return Tibble with `animal_id`, `group`, `axon_diam`, `p_myelinated`, or
#'   `NULL` if `curve_df` is `NULL`.
curve_predictions <- function(curve_df, diam_grid = NULL, x_max = NULL,
                              exclude_flagged = TRUE) {
    if (is.null(curve_df)) {
        return(NULL)
    }
    empty_tbl <- tibble::tibble(
        animal_id    = character(),
        group        = if (is.factor(curve_df$group)) factor(character(), levels = levels(curve_df$group)) else character(),
        axon_diam    = numeric(),
        p_myelinated = numeric()
    )
    x_max_eff <- x_max %||% suppressWarnings(max(curve_df$max_diam, na.rm = TRUE))

    if (isTRUE(exclude_flagged) && "fit_warning" %in% names(curve_df)) {
        bad_fit <- !is.na(curve_df$fit_warning) & nzchar(trimws(curve_df$fit_warning))
        curve_df <- curve_df[!bad_fit, , drop = FALSE]
    }
    ok <- is.finite(curve_df$intercept) & is.finite(curve_df$slope)
    curve_df <- curve_df[ok, , drop = FALSE]

    if (is.null(diam_grid)) {
        if (!is.finite(x_max_eff) || x_max_eff <= 0) {
            return(empty_tbl)
        }
        diam_grid <- curve_grid(x_max_eff)
    }
    if (nrow(curve_df) == 0L || length(diam_grid) == 0L) {
        return(empty_tbl)
    }

    purrr::pmap(
        list(curve_df$animal_id, curve_df$group, curve_df$intercept, curve_df$slope),
        function(aid, grp, a, b) {
            tibble::tibble(
                animal_id    = as.character(aid),
                group        = grp,
                axon_diam    = diam_grid,
                p_myelinated = stats::plogis(a + b * log(diam_grid))
            )
        }
    ) |>
        purrr::list_rbind()
}


#' Group curves: the mean of the animals' curves
#'
#' Every animal weighs the same whatever its number of axons.
#'
#' @param predictions Output of `curve_predictions()`.
#' @return Tibble `group`, `axon_diam`, `p_myelinated`, `n_animals`.
curve_group_curves <- function(predictions) {
    if (is.null(predictions)) {
        return(NULL)
    }
    predictions |>
        dplyr::group_by(.data$group, .data$axon_diam) |>
        dplyr::summarise(
            p_myelinated = mean(.data$p_myelinated),
            n_animals    = dplyr::n(),
            .groups      = "drop"
        )
}


#' Observed proportion myelinated per diameter bin
#'
#' Per animal and bin of `bin_um`, the proportion of myelinated axons; bins with
#' fewer than `min_axons` axons in that animal are dropped, and bins with fewer
#' than `min_animals` contributing animals in a group are dropped. The group
#' value is the mean over the animals that remain.
#'
#' @param axons Output of `curve_axons()`.
#' @param bin_um Bin width (um).
#' @param min_axons Minimum axons of an animal in a bin.
#' @param min_animals Minimum number of animals contributing to a bin (default 2L).
#' @return Tibble `group`, `axon_diam` (bin centre), `p_myelinated`,
#'   `n_animals`.
curve_observed_bins <- function(axons, bin_um = 0.1, min_axons = 10L, min_animals = 2L) {
    if (is.null(axons)) {
        return(NULL)
    }
    axons |>
        dplyr::mutate(bin = floor(.data$axon_diam / bin_um + 1e-9)) |>
        dplyr::group_by(.data$group, .data$animal_id, .data$bin) |>
        dplyr::summarise(
            p_myelinated = mean(.data$myelinated),
            n            = dplyr::n(),
            .groups      = "drop"
        ) |>
        dplyr::filter(.data$n >= min_axons) |>
        dplyr::group_by(.data$group, .data$bin) |>
        dplyr::summarise(
            p_myelinated = mean(.data$p_myelinated),
            n_animals    = dplyr::n(),
            .groups      = "drop"
        ) |>
        dplyr::filter(.data$n_animals >= min_animals) |>
        dplyr::mutate(axon_diam = (.data$bin + 0.5) * bin_um) |>
        dplyr::select("group", "axon_diam", "p_myelinated", "n_animals") |>
        dplyr::arrange(.data$group, .data$axon_diam)
}
