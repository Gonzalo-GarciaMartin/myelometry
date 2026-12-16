# ==============================================================================
# R/simulate.R — calibrated pitfall simulator and scenario evaluation helpers
# ==============================================================================
# Hierarchical log-normal / logit / gamma data-generating process calibrated
# for mouse corpus callosum TEM myelination studies. No real data are used.
# ==============================================================================


#' Calibrated Control baseline parameters for the TEM myelination simulator
#'
#' Returns the default parameter list for mouse corpus callosum Control baseline
#' simulations, used by `data-raw/make_sample.R` and the four chapter pitfall
#' scenarios.
#'
#' @return Named list of simulation parameters.
sim_defaults <- function() {
    list(
        n_animals           = 4L,
        n_images            = 6L,
        n_axons             = 107L,
        image_area          = 85.35,
        axon_meanlog        = -0.67,
        axon_sdlog          = 0.44,
        axon_meanlog_shift  = 0,
        g_control           = 0.75,
        g_slope             = 0.55,
        g_sd_animal         = 0.12,
        g_sd_image          = 0,
        g_sd_fibre          = 0.30,
        delta               = 0,
        tongue_shape        = 2,
        tongue_rate         = 100,
        tongue_factor       = 1,
        include_unmy        = TRUE,
        n_unmy              = 85L,
        unmy_meanlog        = log(0.25),
        unmy_sdlog          = 0.40,
        fail_mid_ctrl       = 0.20,
        fail_mid_other      = 0.20,
        fail_sd_animal      = 0.45,
        fail_steep          = 4,
        edge_rate           = 0.10,
        untraced_rate       = 0,
        untraced_area_range = c(0.002, 0.006),
        groups              = c("Control", "Treatment")
    )
}


# Merge and validate user parameters against `sim_defaults()`.
.resolve_sim_params <- function(params, base = sim_defaults()) {
    if (!is.list(params)) {
        stop("`params` must be a list.")
    }
    if (length(params) > 0L) {
        nms <- names(params)
        if (is.null(nms) || any(!nzchar(nms))) {
            stop("All elements of `params` must be named.")
        }
        unknown <- setdiff(nms, names(base))
        if (length(unknown) > 0L) {
            stop("Unknown simulation parameter(s): ",
                 paste(unknown, collapse = ", "))
        }
        for (nm in nms) {
            base[[nm]] <- params[[nm]]
        }
    }

    is_pos_num <- function(x) {
        is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
    }
    is_nonneg_num <- function(x) {
        is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 0
    }
    is_finite_num <- function(x) {
        is.numeric(x) && length(x) == 1L && is.finite(x)
    }

    if (!is.character(base$groups) || length(base$groups) != 2L ||
        anyNA(base$groups) || any(!nzchar(base$groups)) ||
        anyDuplicated(base$groups) > 0L) {
        stop("`groups` must be a character vector of two unique non-empty names.")
    }
    if (!is_finite_num(base$g_control) || base$g_control <= 0 || base$g_control >= 1) {
        stop("`g_control` must be strictly between 0 and 1.")
    }
    if (!is_finite_num(base$delta) ||
        (base$g_control + base$delta) <= 0 || (base$g_control + base$delta) >= 1) {
        stop("`g_control + delta` must be strictly between 0 and 1.")
    }

    pos_int_fields <- c("n_animals", "n_images", "n_axons")
    for (f in pos_int_fields) {
        val <- base[[f]]
        if (!is_pos_num(val) || val != floor(val)) {
            stop("`", f, "` must be a positive integer.")
        }
        base[[f]] <- as.integer(val)
    }

    pos_fields <- c("image_area", "axon_sdlog", "tongue_shape", "tongue_rate")
    for (f in pos_fields) {
        if (!is_pos_num(base[[f]])) {
            stop("`", f, "` must be a positive finite number.")
        }
    }

    nonneg_fields <- c("g_sd_animal", "g_sd_image", "g_sd_fibre",
                       "fail_sd_animal", "tongue_factor")
    for (f in nonneg_fields) {
        if (!is_nonneg_num(base[[f]])) {
            stop("`", f, "` must be a non-negative finite number.")
        }
    }

    if (!is_finite_num(base$axon_meanlog) || !is_finite_num(base$axon_meanlog_shift) ||
        !is_finite_num(base$g_slope)) {
        stop("`axon_meanlog`, `axon_meanlog_shift`, and `g_slope` must be finite numbers.")
    }
    if (!is.logical(base$include_unmy) || length(base$include_unmy) != 1L ||
        is.na(base$include_unmy)) {
        stop("`include_unmy` must be TRUE or FALSE.")
    }
    if (!is_nonneg_num(base$n_unmy) || base$n_unmy != floor(base$n_unmy)) {
        stop("`n_unmy` must be a non-negative integer.")
    }
    base$n_unmy <- as.integer(base$n_unmy)
    if (!is_pos_num(base$unmy_sdlog) || !is_pos_num(base$fail_mid_ctrl) ||
        !is_pos_num(base$fail_mid_other) || !is_finite_num(base$unmy_meanlog) ||
        !is_finite_num(base$fail_steep)) {
        stop("Unmyelinated and myelination-threshold parameters must be valid finite numbers.")
    }
    if (!is_nonneg_num(base$edge_rate) || base$edge_rate >= 1) {
        stop("`edge_rate` must be in [0, 1).")
    }
    if (!is_nonneg_num(base$untraced_rate) || base$untraced_rate >= 1) {
        stop("`untraced_rate` must be in [0, 1).")
    }
    rng <- base$untraced_area_range
    if (!is.numeric(rng) || length(rng) != 2L || any(!is.finite(rng)) ||
        rng[1L] <= 0 || rng[1L] > rng[2L]) {
        stop("`untraced_area_range` must be a length-2 positive numeric vector with min <= max.")
    }

    base
}


#' Simulate hierarchical TEM myelination tables
#'
#' Generates `fibres`, `animals`, `images`, and (optionally) `unmyelinated`
#' tables conforming to `docs/fibre-table.md`, together with a `truth` list.
#'
#' @param params Named list of parameter overrides on top of `sim_defaults()`.
#' @param seed Optional integer seed passed to `set.seed()`.
#' @param round_digits Optional integer number of decimal places for areas
#'   (default `5L`; `NULL` skips rounding).
#' @return A list with `fibres`, `animals`, `images`, `unmyelinated`, and
#'   `truth`.
simulate_dataset <- function(params = list(), seed = NULL, round_digits = 5L) {
    p <- .resolve_sim_params(params)
    if (!is.null(round_digits)) {
        if (!is.numeric(round_digits) || length(round_digits) != 1L ||
            !is.finite(round_digits) || round_digits < 0 ||
            round_digits != floor(round_digits)) {
            stop("`round_digits` must be NULL or a non-negative integer.")
        }
        round_digits <- as.integer(round_digits)
    }
    if (!is.null(seed)) {
        set.seed(seed)
    }

    round_area <- function(d) {
        a <- pi * (d / 2)^2
        if (is.null(round_digits)) a else round(a, round_digits)
    }

    animals <- tibble::tibble(
        animal_id = sprintf("M%d", seq_len(2L * p$n_animals)),
        group     = rep(p$groups, each = p$n_animals)
    )
    img_grid <- expand.grid(
        img       = seq_len(p$n_images),
        animal_id = animals$animal_id,
        stringsAsFactors = FALSE
    )
    images <- tibble::tibble(
        image_id  = sprintf("%s_%02d", img_grid$animal_id, img_grid$img),
        animal_id = img_grid$animal_id,
        area_um2  = rep(p$image_area, nrow(img_grid))
    )

    group_of      <- stats::setNames(animals$group, animals$animal_id)
    animal_offset <- stats::setNames(
        stats::rnorm(nrow(animals), 0, p$g_sd_animal),
        animals$animal_id
    )
    animal_fail_mid <- if (isTRUE(p$include_unmy)) {
        stats::setNames(
            exp(log(ifelse(animals$group == p$groups[[2L]], p$fail_mid_other, p$fail_mid_ctrl)) +
                    stats::rnorm(nrow(animals), 0, p$fail_sd_animal)),
            animals$animal_id
        )
    } else {
        NULL
    }
    image_offset <- if (p$g_sd_image > 0) {
        stats::setNames(stats::rnorm(nrow(images), 0, p$g_sd_image), images$image_id)
    } else {
        stats::setNames(rep(0, nrow(images)), images$image_id)
    }

    # Anchor reference diameter d0 at Control's median even under calibre shifts
    # so group 2 moves along the shared concave g(d) curve.
    d0 <- exp(p$axon_meanlog)

    one_image <- function(image_id, animal_id) {
        is_other  <- group_of[[animal_id]] == p$groups[[2L]]
        meanlog_i <- p$axon_meanlog + if (is_other) p$axon_meanlog_shift else 0
        d         <- stats::rlnorm(p$n_axons, meanlog_i, p$axon_sdlog)

        if (isTRUE(p$include_unmy)) {
            p_fail <- stats::plogis(-p$fail_steep * log(d / animal_fail_mid[[animal_id]]))
            myel   <- stats::runif(p$n_axons) >= p_fail
            d_my   <- d[myel]
        } else {
            myel <- rep(TRUE, length(d))
            d_my <- d
        }
        n_my <- length(d_my)

        if (n_my > 0L) {
            mu_g   <- stats::qlogis(p$g_control + if (is_other) p$delta else 0)
            g      <- stats::plogis(
                mu_g + p$g_slope * log(d_my / d0) +
                    animal_offset[[animal_id]] +
                    image_offset[[image_id]] +
                    stats::rnorm(n_my, 0, p$g_sd_fibre)
            )
            tongue <- stats::rgamma(n_my, p$tongue_shape, p$tongue_rate) *
                if (is_other) p$tongue_factor else 1
            inner  <- d_my + 2 * tongue
            fibre  <- inner / g

            fib <- tibble::tibble(
                animal_id      = rep(animal_id, n_my),
                image_id       = rep(image_id, n_my),
                fibre_id       = sprintf("%03d", seq_len(n_my)),
                axon_area_um2  = round_area(d_my),
                inner_area_um2 = round_area(inner),
                fibre_area_um2 = round_area(fibre),
                edge           = as.integer(stats::runif(n_my) < p$edge_rate)
            )
        } else {
            fib <- tibble::tibble(
                animal_id      = character(0),
                image_id       = character(0),
                fibre_id       = character(0),
                axon_area_um2  = numeric(0),
                inner_area_um2 = numeric(0),
                fibre_area_um2 = numeric(0),
                edge           = integer(0)
            )
        }

        un <- if (isTRUE(p$include_unmy)) {
            d_un <- c(stats::rlnorm(p$n_unmy, p$unmy_meanlog, p$unmy_sdlog), d[!myel])
            n_un <- length(d_un)
            tibble::tibble(
                animal_id     = rep(animal_id, n_un),
                image_id      = rep(image_id, n_un),
                axon_id       = sprintf("U%03d", seq_len(n_un)),
                axon_area_um2 = round_area(d_un),
                edge          = as.integer(stats::runif(n_un) < p$edge_rate)
            )
        } else {
            NULL
        }

        list(fib = fib, un = un)
    }

    made   <- Map(one_image, images$image_id, images$animal_id)
    fibres <- dplyr::bind_rows(lapply(made, `[[`, "fib"))
    unmy   <- if (isTRUE(p$include_unmy)) {
        dplyr::bind_rows(lapply(made, `[[`, "un"))
    } else {
        NULL
    }

    untraced_injected_keys <- character(0)
    if (p$untraced_rate > 0 && nrow(fibres) > 0L) {
        non_edge_idx <- which(fibres$edge == 0L)
        if (length(non_edge_idx) > 0L) {
            k <- stats::rbinom(1L, length(non_edge_idx), p$untraced_rate)
            if (k > 0L) {
                idx <- non_edge_idx[sample.int(length(non_edge_idx), k)]
                specks <- stats::runif(k, p$untraced_area_range[1L], p$untraced_area_range[2L])
                fibres$axon_area_um2[idx] <- if (is.null(round_digits)) {
                    specks
                } else {
                    round(specks, round_digits)
                }
                untraced_injected_keys <- paste(fibres$image_id[idx], fibres$fibre_id[idx], sep = ":")
            }
        }
    }

    list(
        fibres       = fibres,
        animals      = animals,
        images       = images,
        unmyelinated = unmy,
        truth        = list(
            params                 = p,
            d0                     = d0,
            d_ref_expected         = exp(p$axon_meanlog + 0.5 * p$axon_meanlog_shift),
            untraced_injected_n    = length(untraced_injected_keys),
            untraced_injected_keys = untraced_injected_keys
        )
    )
}


#' Parameter presets for the four chapter pitfall scenarios
#'
#' Returns the scenario-specific overrides over `sim_defaults()` for:
#' `"null_effect"`, `"calibre_shift"`, `"inner_tongue"`,
#' and `"hypermyelination"`.
#'
#' @return Named list of parameter override lists.
pitfall_scenarios <- function() {
    list(
        null_effect = list(
            delta              = 0,
            axon_meanlog_shift = 0,
            tongue_factor      = 1,
            g_sd_animal        = 0.123,
            include_unmy       = FALSE,
            groups             = c("Control", "Treatment")
        ),
        calibre_shift = list(
            delta              = 0,
            axon_meanlog_shift = 0.30,
            tongue_factor      = 1,
            include_unmy       = FALSE,
            groups             = c("Control", "CalibreShift")
        ),
        inner_tongue = list(
            delta              = 0,
            axon_meanlog_shift = 0,
            tongue_factor      = 2.0,
            include_unmy       = FALSE,
            groups             = c("Control", "EnlargedTongue")
        ),
        hypermyelination = list(
            delta               = -0.12,
            axon_meanlog_shift  = 0,
            tongue_factor       = 1,
            untraced_rate       = 0,
            untraced_area_range = c(0.002, 0.006),
            include_unmy        = FALSE,
            groups              = c("Control", "Hypermyelination")
        )
    )
}


#' Simulate one of the four named chapter pitfall scenarios
#'
#' Merges the scenario preset from `pitfall_scenarios()` over `sim_defaults()`,
#' applies any user overrides in `params`, and calls `simulate_dataset()`.
#'
#' @param scenario Character scalar name in `names(pitfall_scenarios())`.
#' @param params Optional named list of extra parameter overrides.
#' @param seed Optional integer seed passed to `simulate_dataset()`.
#' @param round_digits Optional integer number of decimal places for areas
#'   (default `5L`).
#' @return A simulated dataset list from `simulate_dataset()`.
simulate_scenario <- function(scenario, params = list(), seed = NULL, round_digits = 5L) {
    scenarios <- pitfall_scenarios()
    if (!is.character(scenario) || length(scenario) != 1L || !(scenario %in% names(scenarios))) {
        stop("Unknown scenario: ", paste(scenario, collapse = ", "),
             ". Expected one of: ", paste(names(scenarios), collapse = ", "))
    }
    if (!is.list(params)) {
        stop("`params` must be a list.")
    }
    merged <- utils::modifyList(scenarios[[scenario]], params, keep.null = TRUE)
    simulate_dataset(params = merged, seed = seed, round_digits = round_digits)
}


# Fast two-sample Welch t-test p-value matching stats::t.test(..., var.equal = FALSE).
.fast_welch_p <- function(x1, x2) {
    x1 <- x1[is.finite(x1)]
    x2 <- x2[is.finite(x2)]
    n1 <- length(x1)
    n2 <- length(x2)
    if (n1 < 2L || n2 < 2L) {
        return(NA_real_)
    }
    v1 <- stats::var(x1)
    v2 <- stats::var(x2)
    se2 <- v1 / n1 + v2 / n2
    if (!is.finite(se2) || se2 <= 0) {
        return(NA_real_)
    }
    t_stat <- (mean(x2) - mean(x1)) / sqrt(se2)
    df <- se2^2 / ((v1 / n1)^2 / (n1 - 1) + (v2 / n2)^2 / (n2 - 1))
    2 * stats::pt(-abs(t_stat), df = df)
}


# Fast vectorized draw of complete-fibre axon_g matching simulate_dataset()
# with include_unmy = FALSE, round_digits = NULL, untraced_rate = 0.
.fast_complete_fibres <- function(p, floor_um2 = 0.0071, with_ids = FALSE) {
    n_tot_animals <- 2L * p$n_animals
    n_tot_images  <- n_tot_animals * p$n_images
    n_tot         <- n_tot_images * p$n_axons

    animal_idx <- rep(seq_len(n_tot_animals), each = p$n_images * p$n_axons)
    image_idx  <- rep(seq_len(n_tot_images), each = p$n_axons)
    is_other   <- animal_idx > p$n_animals

    u_animal <- stats::rnorm(n_tot_animals, 0, p$g_sd_animal)
    v_image  <- if (p$g_sd_image > 0) stats::rnorm(n_tot_images, 0, p$g_sd_image) else rep(0, n_tot_images)

    meanlog_vec <- if (p$axon_meanlog_shift != 0) {
        ifelse(is_other, p$axon_meanlog + p$axon_meanlog_shift, p$axon_meanlog)
    } else {
        p$axon_meanlog
    }
    d  <- stats::rlnorm(n_tot, meanlog_vec, p$axon_sdlog)
    d0 <- exp(p$axon_meanlog)

    mu_g_vec <- if (p$delta != 0) {
        ifelse(is_other, stats::qlogis(p$g_control + p$delta), stats::qlogis(p$g_control))
    } else {
        stats::qlogis(p$g_control)
    }
    g <- stats::plogis(
        mu_g_vec + p$g_slope * log(d / d0) +
            u_animal[animal_idx] + v_image[image_idx] +
            stats::rnorm(n_tot, 0, p$g_sd_fibre)
    )
    tongue_mult <- if (p$tongue_factor != 1) ifelse(is_other, p$tongue_factor, 1) else 1
    tongue      <- stats::rgamma(n_tot, p$tongue_shape, p$tongue_rate) * tongue_mult
    inner       <- d + 2 * tongue
    fibre       <- inner / g
    axon_g      <- d / fibre
    myelin_g    <- inner / fibre

    edge      <- stats::runif(n_tot) < p$edge_rate
    axon_area <- pi * (d / 2)^2
    keep <- !edge & is.finite(axon_area) & axon_area >= floor_um2 &
        is.finite(axon_g) & axon_g > 0 & axon_g < 1 &
        is.finite(myelin_g) & myelin_g > 0 & myelin_g < 1

    out <- list(
        axon_g     = axon_g[keep],
        animal_idx = animal_idx[keep],
        is_other   = is_other[keep],
        n_animals  = p$n_animals
    )
    if (with_ids) {
        out$image_idx <- image_idx[keep]
        out$groups    <- p$groups
    }
    out
}


# Compute per-animal mean axon_g and return the two-group Welch t-test p-value.
.animal_mean_welch_p <- function(sim) {
    n_animals     <- sim$n_animals
    n_tot_animals <- 2L * n_animals
    counts <- tabulate(sim$animal_idx, nbins = n_tot_animals)
    sums   <- numeric(n_tot_animals)
    if (length(sim$axon_g) > 0L) {
        rs <- rowsum(sim$axon_g, sim$animal_idx, reorder = FALSE)
        sums[as.integer(rownames(rs))] <- rs[, 1L]
    }
    ani_means <- ifelse(counts > 0L, sums / counts, NA_real_)
    .fast_welch_p(
        ani_means[seq_len(n_animals)],
        ani_means[n_animals + seq_len(n_animals)]
    )
}


#' Evaluate false-positive rates under the null-effect pseudoreplication scenario
#'
#' Compares pooled fibre-level Welch t-tests against animal-mean Welch t-tests
#' (and optionally nested mixed models via `mixed_model()`) across a grid of
#' between-animal logit standard deviations.
#'
#' @param n_rep Integer number of Monte Carlo replicates per grid point.
#' @param g_sd_animal_grid Numeric vector of between-animal logit SD values.
#' @param n_animals Integer number of animals per group.
#' @param n_images Integer number of images per animal.
#' @param n_axons Integer number of candidate fibres per image.
#' @param include_lmm Logical; if `TRUE`, also fit `mixed_model()` per replicate.
#' @param alpha Significance threshold (default `0.05`).
#' @param seed Optional integer seed passed to `set.seed()`.
#' @param floor_um2 Minimum axon area (um^2) for complete fibres (default `0.0071`).
#' @return List with `summary` and `replicates` tibbles.
evaluate_null_effect <- function(n_rep = 200L,
                                 g_sd_animal_grid = c(0.053, 0.123, 0.213),
                                 n_animals = 4L,
                                 n_images = 6L,
                                 n_axons = 95L,
                                 include_lmm = FALSE,
                                 alpha = 0.05,
                                 seed = 1L,
                                 floor_um2 = 0.0071) {
    if (!is.null(seed)) {
        set.seed(seed)
    }
    base_scen <- pitfall_scenarios()$null_effect
    g0 <- sim_defaults()$g_control
    jacobian <- g0 * (1 - g0)

    rep_rows <- vector("list", length(g_sd_animal_grid))
    sum_rows <- vector("list", length(g_sd_animal_grid))

    for (gi in seq_along(g_sd_animal_grid)) {
        sd_a <- g_sd_animal_grid[[gi]]
        p <- .resolve_sim_params(utils::modifyList(base_scen, list(
            g_sd_animal = sd_a,
            n_animals   = n_animals,
            n_images    = n_images,
            n_axons     = n_axons
        )))

        p_fibre  <- numeric(n_rep)
        p_animal <- numeric(n_rep)
        p_lmm    <- rep(NA_real_, n_rep)

        grp_levels <- p$groups

        for (r in seq_len(n_rep)) {
            sim <- .fast_complete_fibres(p, floor_um2 = floor_um2, with_ids = include_lmm)

            p_fibre[[r]] <- .fast_welch_p(
                sim$axon_g[!sim$is_other],
                sim$axon_g[sim$is_other]
            )
            p_animal[[r]] <- .animal_mean_welch_p(sim)

            if (isTRUE(include_lmm)) {
                comp <- tibble::tibble(
                    animal_id = sprintf("M%d", sim$animal_idx),
                    image_id  = sprintf("I%d", sim$image_idx),
                    group     = factor(grp_levels[ifelse(sim$is_other, 2L, 1L)],
                                       levels = grp_levels),
                    axon_g    = sim$axon_g
                )
                p_lmm[[r]] <- tryCatch(
                    suppressMessages(suppressWarnings(mixed_model(comp, "axon_g")$p)),
                    error = function(e) NA_real_
                )
            }
        }

        rep_rows[[gi]] <- tibble::tibble(
            g_sd_animal = rep(sd_a, n_rep),
            rep         = seq_len(n_rep),
            p_fibre     = p_fibre,
            p_animal    = p_animal,
            p_lmm       = p_lmm
        )
        sum_rows[[gi]] <- tibble::tibble(
            g_sd_animal          = sd_a,
            g_sd_animal_approx_g = sd_a * jacobian,
            n_rep                = as.integer(n_rep),
            fpr_fibre            = mean(p_fibre < alpha, na.rm = TRUE),
            fpr_animal           = mean(p_animal < alpha, na.rm = TRUE),
            fpr_lmm              = if (isTRUE(include_lmm) && any(is.finite(p_lmm))) {
                mean(p_lmm < alpha, na.rm = TRUE)
            } else {
                NA_real_
            }
        )
    }

    list(
        summary    = dplyr::bind_rows(sum_rows),
        replicates = dplyr::bind_rows(rep_rows)
    )
}


# Shared QC and per-image setup for Scenarios 2 and 3.
.prepare_animal_eval <- function(tables, floor_um2 = 0.0071) {
    classified <- add_measures(tables$fibres) |>
        classify_profiles(floor_um2 = floor_um2)
    complete   <- dplyr::filter(classified, .data$category == "complete")
    animals    <- dplyr::mutate(
        tables$animals,
        group = factor(.data$group, levels = unique(.data$group))
    )
    per_image  <- image_summary(complete, classified, tables$images)
    list(complete = complete, per_image = per_image, animals = animals)
}


# Shared animal-level evaluation helper for Scenarios 2 and 3.
.evaluate_animal_outcomes <- function(tables, outcomes_map, floor_um2 = 0.0071) {
    prep <- .prepare_animal_eval(tables, floor_um2 = floor_um2)
    av   <- animal_values(prep$complete, prep$per_image, prep$animals)$values

    rows <- purrr::imap(outcomes_map, function(role, outcome_key) {
        dplyr::mutate(
            group_diff(av[[outcome_key]], av$group),
            outcome     = outcome_key,
            method_role = role
        )
    })
    dplyr::bind_rows(rows) |>
        dplyr::select("outcome", "method_role", "reference_mean", "other_mean",
                      "diff", "ci_low", "ci_high", "p")
}


#' Evaluate the pure axon-calibre shift scenario
#'
#' Runs the standard pipeline QC and animal-level Welch tests on `axon_g`,
#' linear `size_matched_g`, log-scale `size_matched_g` (`size_matched_g_log`),
#' and `axon_diam` to show how an unadjusted `axon_g` comparison confounds a
#' pure calibre shift with a myelin change and how log-diameter size matching
#' removes residual curvature bias.
#'
#' @param tables Simulated dataset list (from `simulate_scenario("calibre_shift")`).
#' @param floor_um2 Minimum axon area (um^2) for complete fibres (default `0.0071`).
#' @return Tibble with `outcome`, `method_role`, `reference_mean`, `other_mean`,
#'   `diff`, `ci_low`, `ci_high`, and `p`.
evaluate_calibre_shift <- function(tables, floor_um2 = 0.0071) {
    prep   <- .prepare_animal_eval(tables, floor_um2 = floor_um2)
    av_lin <- animal_values(prep$complete, prep$per_image, prep$animals, scale = "linear")$values
    av_log <- animal_values(prep$complete, prep$per_image, prep$animals, scale = "log")$values

    specs <- tibble::tribble(
        ~outcome,             ~method_role,   ~src,     ~key,
        "axon_g",             "confounded",   "linear", "axon_g",
        "size_matched_g",     "adjusted",     "linear", "size_matched_g",
        "size_matched_g_log", "adjusted_log", "log",    "size_matched_g",
        "axon_diam",          "calibre",      "linear", "axon_diam"
    )
    purrr::pmap(specs, function(outcome, method_role, src, key) {
        av <- if (src == "log") av_log else av_lin
        dplyr::mutate(
            group_diff(av[[key]], av$group),
            outcome     = outcome,
            method_role = method_role
        )
    }) |>
        dplyr::bind_rows() |>
        dplyr::select("outcome", "method_role", "reference_mean", "other_mean",
                      "diff", "ci_low", "ci_high", "p")
}


#' Evaluate the pure inner-tongue expansion scenario
#'
#' Runs the standard pipeline QC and animal-level Welch tests on `axon_g`,
#' `myelin_g`, `tongue_thickness`, and `tongue_frac` to show how inner-tongue
#' swelling shifts `axon_g` while leaving compact `myelin_g` unchanged.
#'
#' @param tables Simulated dataset list (from `simulate_scenario("inner_tongue")`).
#' @param floor_um2 Minimum axon area (um^2) for complete fibres (default `0.0071`).
#' @return Tibble with `outcome`, `method_role`, `reference_mean`, `other_mean`,
#'   `diff`, `ci_low`, `ci_high`, and `p`.
evaluate_inner_tongue <- function(tables, floor_um2 = 0.0071) {
    .evaluate_animal_outcomes(
        tables,
        outcomes_map = c(
            axon_g           = "confounded",
            myelin_g         = "compact_myelin",
            tongue_thickness = "inner_tongue",
            tongue_frac      = "inner_tongue"
        ),
        floor_um2 = floor_um2
    )
}


#' Evaluate area-floor QC versus outcome-based g-ratio filtering
#'
#' Compares physical axon-area QC (`axon_area_um2 >= floor_um2`) against
#' outcome-based `axon_g >= cutoff` filters on a hypermyelinated dataset (with or
#' without injected untraced axon specks).
#'
#' @param tables Simulated dataset list (from
#'   `simulate_scenario("hypermyelination")`), or compatible input-table list.
#' @param g_cutoffs Numeric vector of lower `axon_g` cutoffs to compare against
#'   the physical area floor (default `c(0.4, 0.5)`).
#' @param floor_um2 Minimum axon area (um^2) accepted by area-floor QC
#'   (default `0.0071`).
#' @return Tibble with `method`, `outcome`, `cutoff`, `reference_mean`,
#'   `other_mean`, `diff`, `ci_low`, `ci_high`, `p`, `real_dropped_ref`,
#'   `real_dropped_other`, and `specks_kept`.
evaluate_outcome_filter <- function(tables,
                                    g_cutoffs = c(0.4, 0.5),
                                    floor_um2 = 0.0071) {
    measured   <- add_measures(tables$fibres)
    classified <- classify_profiles(measured, floor_um2 = floor_um2)
    animals    <- dplyr::mutate(
        tables$animals,
        group = factor(.data$group, levels = unique(.data$group))
    )
    grp_levels <- levels(animals$group)
    group_map  <- stats::setNames(as.character(animals$group), animals$animal_id)
    row_group  <- unname(group_map[classified$animal_id])

    has_inner <- "inner_area_um2" %in% names(classified)
    # Non-null, non-edge, physically possible fibres (including specks whose
    # axon_area_um2 < floor_um2 but whose g-ratios still fall inside (0, 1)).
    eligible <- classified$category != "null" &
        classified$edge == 0L &
        is.finite(classified$axon_g) & classified$axon_g > 0 & classified$axon_g < 1 &
        (!has_inner | (is.finite(classified$myelin_g) &
                           classified$myelin_g > 0 & classified$myelin_g < 1))

    injected_keys <- tables$truth$untraced_injected_keys
    is_speck <- if (!is.null(injected_keys)) {
        paste(classified$image_id, classified$fibre_id, sep = ":") %in% injected_keys
    } else {
        eligible & classified$axon_area_um2 < floor_um2
    }

    summarise_kept <- function(kept_mask, method, outcome_keys, cutoff_val) {
        sub_fibs  <- classified[kept_mask, , drop = FALSE]
        per_image <- image_summary(sub_fibs, classified, tables$images)
        av        <- animal_values(sub_fibs, per_image, animals)$values
        dropped_real <- eligible & !is_speck & !kept_mask
        n_ref   <- sum(dropped_real & row_group == grp_levels[1L])
        n_other <- sum(dropped_real & row_group == grp_levels[2L])
        n_speck <- sum(kept_mask & is_speck)

        purrr::map(outcome_keys, function(ok) {
            gd <- group_diff(av[[ok]], av$group)
            tibble::tibble(
                method             = method,
                outcome            = ok,
                cutoff             = cutoff_val,
                reference_mean     = gd$reference_mean,
                other_mean         = gd$other_mean,
                diff               = gd$diff,
                ci_low             = gd$ci_low,
                ci_high            = gd$ci_high,
                p                  = gd$p,
                real_dropped_ref   = as.integer(n_ref),
                real_dropped_other = as.integer(n_other),
                specks_kept        = as.integer(n_speck)
            )
        }) |>
            dplyr::bind_rows()
    }

    floor_outcomes <- if (has_inner) c("axon_g", "myelin_g") else "axon_g"
    floor_rows <- summarise_kept(
        kept_mask    = classified$category == "complete",
        method       = "area_floor",
        outcome_keys = floor_outcomes,
        cutoff_val   = NA_real_
    )

    cutoff_rows <- purrr::map(g_cutoffs, function(cut) {
        summarise_kept(
            kept_mask    = eligible & classified$axon_g >= cut,
            method       = "axon_g_cutoff",
            outcome_keys = "axon_g",
            cutoff_val   = cut
        )
    }) |>
        dplyr::bind_rows()

    dplyr::bind_rows(floor_rows, cutoff_rows)
}
