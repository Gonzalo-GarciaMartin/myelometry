# ==============================================================================
# R/animal.R — per-animal summaries and outcome definitions
# ==============================================================================
# The animal is the unit of replication. Each animal contributes one summary
# value per outcome, computed over its complete fibres (and over its images
# for density).
# ==============================================================================


#' Unit label for diameter-slope outcomes
#'
#' @param scale Regression scale: `"linear"` or `"log"`.
#' @return Character scalar unit label.
slope_unit_label <- function(scale = c("linear", "log")) {
    scale <- match.arg(scale)
    if (scale == "log") "per ln(\u00b5m)" else "\u00b5m\u207b\u00b9"
}


#' Human-readable description of a size-matching regression scale
#'
#' @param scale Regression scale: `"linear"` or `"log"`.
#' @return Character scalar prose phrase.
size_match_scale_label <- function(scale = c("linear", "log")) {
    scale <- match.arg(scale)
    if (scale == "log") "log diameter (ln d)" else "linear diameter (d)"
}


#' Size-matched value at a common reference axon diameter
#'
#' Fits a linear model `y ~ axon_diam` (when `scale = "linear"`) or
#' `y ~ log(axon_diam)` (when `scale = "log"`) within one animal and predicts at
#' `d_ref`. Comparing animals at the same axon diameter separates a myelin
#' change from a shift in axon calibre.
#'
#' @param y Numeric vector of fibre-level values for one animal (e.g. `axon_g`
#'   or `tongue_frac`).
#' @param axon_diam Numeric vector of circle-equivalent axon diameters (um).
#' @param d_ref Numeric scalar reference axon diameter (um).
#' @param scale Regression scale: `"linear"` (default) or `"log"`.
#' @return Numeric scalar predicted value at `d_ref`, or `NA_real_` if fewer
#'   than two valid finite pairs with distinct diameters are available.
size_matched_value <- function(y, axon_diam, d_ref, scale = c("linear", "log")) {
    scale <- match.arg(scale)
    if (!is.numeric(d_ref) || length(d_ref) != 1L || !is.finite(d_ref)) {
        return(NA_real_)
    }
    if (scale == "log") {
        if (d_ref <= 0) {
            return(NA_real_)
        }
        keep <- is.finite(y) & is.finite(axon_diam) & axon_diam > 0
        if (sum(keep) < 2L || dplyr::n_distinct(axon_diam[keep]) < 2L) {
            return(NA_real_)
        }
        fit <- stats::lm(y[keep] ~ log(axon_diam[keep]))
        x_ref <- log(d_ref)
    } else {
        keep <- is.finite(y) & is.finite(axon_diam)
        if (sum(keep) < 2L || dplyr::n_distinct(axon_diam[keep]) < 2L) {
            return(NA_real_)
        }
        fit <- stats::lm(y[keep] ~ axon_diam[keep])
        x_ref <- d_ref
    }
    co <- stats::coef(fit)
    if (length(co) < 2L || any(!is.finite(co[1:2]))) {
        return(NA_real_)
    }
    unname(co[[1L]] + co[[2L]] * x_ref)
}


#' Resolve the reference axon diameter from complete fibres
#'
#' Computes `d_ref` using one of `"pooled_median"` (default),
#' `"mean_of_animal_medians"`, or `"pooled_mean"`.
#'
#' @param complete Tibble of complete fibres with `animal_id` and `axon_diam`.
#' @param rule Character scalar rule name.
#' @return Numeric scalar reference diameter (um), or `NA_real_` when no finite
#'   axon diameter is available.
resolve_d_ref <- function(complete, rule = "pooled_median") {
    valid_rules <- c("pooled_median", "mean_of_animal_medians", "pooled_mean")
    if (!is.character(rule) || length(rule) != 1L || is.na(rule) || !rule %in% valid_rules) {
        stop("Unknown d_ref_rule '", rule, "'. Must be one of: ",
             paste(valid_rules, collapse = ", "), ".", call. = FALSE)
    }
    fin <- complete$axon_diam[is.finite(complete$axon_diam)]
    if (length(fin) == 0L) {
        return(NA_real_)
    }
    if (rule == "pooled_median") {
        stats::median(fin)
    } else if (rule == "pooled_mean") {
        mean(fin)
    } else {
        meds <- complete |>
            dplyr::filter(is.finite(.data$axon_diam)) |>
            dplyr::group_by(.data$animal_id) |>
            dplyr::summarise(med = stats::median(.data$axon_diam), .groups = "drop")
        if (nrow(meds) == 0L) NA_real_ else mean(meds$med)
    }
}


#' Human-readable description of a size-matching `d_ref_rule`
#'
#' @param rule Character scalar rule name.
#' @return Character scalar prose phrase.
d_ref_rule_label <- function(rule = "pooled_median") {
    switch(
        rule,
        pooled_median          = "pooled median axon diameter",
        mean_of_animal_medians = "mean of per-animal median axon diameters",
        pooled_mean            = "pooled mean axon diameter",
        paste0("reference axon diameter (", rule, ")")
    )
}


#' Compute per-animal morphometric summaries
#'
#' Computes one row per animal from its complete fibres and per-image density
#' table. The reference diameter `d_ref` defaults to `resolve_d_ref(complete, rule = d_ref_rule)`.
#'
#' @param complete Tibble of complete fibres with `animal_id`, `axon_diam`,
#'   `axon_g`, `myelin_g`, `myelin_thickness`, `tongue_thickness`, and
#'   `tongue_frac`.
#' @param per_image Tibble of image summaries with `animal_id` and `density`.
#' @param animals Tibble of animal metadata with `animal_id` and `group`.
#' @param d_ref Optional numeric reference axon diameter (um). If `NULL`, uses
#'   `resolve_d_ref(complete, rule = d_ref_rule)`.
#' @param d_ref_rule Rule passed to `resolve_d_ref()` when `d_ref` is `NULL`.
#' @param scale Regression scale for size-matching and slopes: `"linear"`
#'   (default) or `"log"`.
#' @return A list with `values` (one row per animal), `d_ref` (numeric), and
#'   `scale` (character).
animal_values <- function(complete, per_image, animals, d_ref = NULL,
                          d_ref_rule = "pooled_median",
                          scale = c("linear", "log")) {
    scale <- match.arg(scale)
    if (is.null(d_ref)) {
        d_ref <- resolve_d_ref(complete, rule = d_ref_rule)
    }

    mean_or_na <- function(x) {
        fin <- x[is.finite(x)]
        if (length(fin) == 0L) NA_real_ else mean(fin)
    }

    slope_or_na <- function(y, axon_diam) {
        ok <- is.finite(y) & is.finite(axon_diam) &
            (scale == "linear" | axon_diam > 0)
        if (sum(ok) < 2L || dplyr::n_distinct(axon_diam[ok]) < 2L) {
            return(NA_real_)
        }
        x <- if (scale == "log") log(axon_diam[ok]) else axon_diam[ok]
        co <- stats::coef(stats::lm(y[ok] ~ x))
        if (length(co) >= 2L && is.finite(co[[2L]])) unname(co[[2L]]) else NA_real_
    }

    from_fibres <- complete |>
        dplyr::group_by(.data$animal_id) |>
        dplyr::summarise(
            sm_g               = size_matched_value(.data$axon_g, .data$axon_diam, d_ref, scale = scale),
            sm_myelin_g        = size_matched_value(.data$myelin_g, .data$axon_diam, d_ref, scale = scale),
            sm_tongue_frac     = size_matched_value(.data$tongue_frac, .data$axon_diam, d_ref, scale = scale),
            slope_tongue_frac  = slope_or_na(.data$tongue_frac, .data$axon_diam),
            mean_axon_g        = mean_or_na(.data$axon_g),
            mean_myelin_g      = mean_or_na(.data$myelin_g),
            mean_axon_diam     = mean_or_na(.data$axon_diam),
            mean_myelin_thick  = mean_or_na(.data$myelin_thickness),
            mean_tongue_thick  = mean_or_na(.data$tongue_thickness),
            mean_tongue_frac   = mean_or_na(.data$tongue_frac),
            .groups = "drop"
        ) |>
        dplyr::transmute(
            animal_id                = .data$animal_id,
            axon_g                   = .data$mean_axon_g,
            size_matched_g           = .data$sm_g,
            myelin_g                 = .data$mean_myelin_g,
            size_matched_myelin_g    = .data$sm_myelin_g,
            axon_diam                = .data$mean_axon_diam,
            myelin_thickness         = .data$mean_myelin_thick,
            tongue_thickness         = .data$mean_tongue_thick,
            tongue_frac              = .data$mean_tongue_frac,
            size_matched_tongue_frac = .data$sm_tongue_frac,
            slope_tongue_frac        = .data$slope_tongue_frac
        )

    from_images <- per_image |>
        dplyr::group_by(.data$animal_id) |>
        dplyr::summarise(density = mean_or_na(.data$density), .groups = "drop")

    values <- animals |>
        dplyr::select("animal_id", "group") |>
        dplyr::left_join(from_fibres, by = "animal_id") |>
        dplyr::left_join(from_images, by = "animal_id") |>
        dplyr::select(
            "animal_id",
            "group",
            "axon_g",
            "size_matched_g",
            "myelin_g",
            "size_matched_myelin_g",
            "axon_diam",
            "myelin_thickness",
            "density",
            "tongue_thickness",
            "tongue_frac",
            "size_matched_tongue_frac",
            "slope_tongue_frac"
        )

    list(values = values, d_ref = d_ref, scale = scale)
}


#' Outcome table with labels and multiplicity roles
#'
#' Defines the primary outcome (`axon_g`) and biological-block roles (`sheath`,
#' `extended`, and `tongue`), each Holm-adjusted independently in
#' `group_tests()`.
#'
#' @param scale Regression scale for diameter slopes: `"linear"` (default) or
#'   `"log"`.
#' @return A tibble with columns `key`, `Outcome`, and `role`.
outcome_table <- function(scale = c("linear", "log")) {
    scale <- match.arg(scale)
    tibble::tribble(
        ~key,                       ~Outcome,                                                       ~role,
        "axon_g",                   "Axon g-ratio",                                                 "primary",
        "size_matched_g",           "Size-matched axon g-ratio",                                    "sheath",
        "myelin_g",                 "Myelin g-ratio",                                               "sheath",
        "size_matched_myelin_g",    "Size-matched myelin g-ratio",                                  "sheath",
        "myelin_thickness",         "Compact myelin thickness (\u00b5m)",                           "sheath",
        "axon_diam",                "Myelinated axon diameter (\u00b5m)",                           "extended",
        "density",                  "Fibre density (fibres/\u00b5m\u00b2)",                         "extended",
        "tongue_thickness",         "Inner-tongue thickness (\u00b5m)",                             "tongue",
        "tongue_frac",              "Inner-tongue fraction",                                        "tongue",
        "size_matched_tongue_frac", "Size-matched inner-tongue fraction",                           "tongue",
        "slope_tongue_frac",        paste0("Inner-tongue fraction slope (", slope_unit_label(scale), ")"), "tongue"
    )
}
