# ==============================================================================
# R/stats.R — group comparisons, mixed models, and size-class analyses
# ==============================================================================
# Primary analysis: Welch t-test on animal means (one value per animal).
# The first level of `group` is always the reference; differences are computed
# as other - reference (positive = higher in the second group).
# ==============================================================================


#' Two-group t-test on animal-level values
#'
#' Compares two groups with a Welch t-test. `group`
#' must be a two-level factor whose first level is the reference. `t.test()`
#' reports level 1 minus level 2, so the estimate and CI are negated to read
#' level 2 minus level 1.
#'
#' @param value Numeric vector (one value per animal).
#' @param group Two-level factor; first level is the reference.
#' @return One-row tibble with `reference_mean`, `other_mean`, `diff`,
#'   `ci_low`, `ci_high`, and `p`.
group_diff <- function(value, group) {
    stopifnot(is.factor(group), nlevels(group) == 2L)
    ref <- levels(group)[1L]
    alt <- levels(group)[2L]

    keep <- is.finite(value) & !is.na(group)
    v <- value[keep]
    g <- droplevels(group[keep])

    ref_vals <- v[g == ref]
    alt_vals <- v[g == alt]
    ref_mean <- if (length(ref_vals) > 0L) mean(ref_vals) else NA_real_
    alt_mean <- if (length(alt_vals) > 0L) mean(alt_vals) else NA_real_

    if (length(ref_vals) < 2L || length(alt_vals) < 2L) {
        return(tibble::tibble(
            reference_mean = ref_mean,
            other_mean     = alt_mean,
            diff           = NA_real_,
            ci_low         = NA_real_,
            ci_high        = NA_real_,
            p              = NA_real_
        ))
    }

    fit <- tryCatch(stats::t.test(v ~ g, var.equal = FALSE), error = function(e) NULL)
    if (is.null(fit)) {
        return(tibble::tibble(
            reference_mean = ref_mean,
            other_mean     = alt_mean,
            diff           = NA_real_,
            ci_low         = NA_real_,
            ci_high        = NA_real_,
            p              = NA_real_
        ))
    }
    tibble::tibble(
        reference_mean = ref_mean,
        other_mean     = alt_mean,
        diff           = unname(fit$estimate[2L] - fit$estimate[1L]),
        ci_low         = -fit$conf.int[2L],
        ci_high        = -fit$conf.int[1L],
        p              = fit$p.value
    )
}


#' Group comparisons across a table of outcomes
#'
#' Runs `group_diff()` (Welch) for every key in `outcomes`, applies Holm
#' adjustment independently within every distinct non-`"primary"` role (ignoring
#' `NA`), and leaves `role == "primary"` unadjusted with `p_holm` as `NA_real_`.
#'
#' @param values Per-animal summary tibble (from `animal_values()$values`).
#' @param outcomes Tibble with columns `key`, `Outcome`, and `role` (from
#'   `outcome_table()`).
#' @return Tibble with one row per outcome.
group_tests <- function(values, outcomes) {
    tested <- dplyr::filter(values, !is.na(.data$group))
    if (!is.factor(tested$group)) {
        tested$group <- factor(tested$group)
    }

    welch <- purrr::map(outcomes$key, function(k) {
        dplyr::mutate(group_diff(tested[[k]], tested$group), key = k)
    }) |>
        purrr::list_rbind()

    out <- outcomes |>
        dplyr::left_join(welch, by = "key") |>
        dplyr::relocate("key", "Outcome", "role")

    # Holm adjustment independently within each non-primary biological block;
    # the primary outcome stands alone (p_holm stays NA).
    out$p_holm <- NA_real_
    roles <- setdiff(stats::na.omit(unique(as.character(out$role))), "primary")
    for (r in roles) {
        idx <- !is.na(out$role) & as.character(out$role) == r & is.finite(out$p)
        if (any(idx)) {
            out$p_holm[idx] <- stats::p.adjust(out$p[idx], method = "holm")
        }
    }
    out
}


#' Format p-values for tables (3 significant figures, "< 0.001" below 0.001)
#'
#' @param p Numeric vector of p-values.
#' @return Character vector; non-finite values become `""`.
fmt_p <- function(p) {
    out <- rep("", length(p))
    ok <- is.finite(p)
    out[ok] <- ifelse(
        p[ok] < 0.001,
        "< 0.001",
        formatC(signif(p[ok], 3), digits = 3, format = "fg", flag = "#")
    )
    out
}


#' Format a difference and its 95% CI as "0.123 [0.045, 0.201]"
#'
#' @param diff,lo,hi Numeric vectors.
#' @param digits Integer decimal places (scalar or vector recycled to length of `diff`, default 3).
#' @return Character vector; returns `""` when any of `diff`, `lo`, or `hi` is non-finite.
fmt_diff_ci <- function(diff, lo, hi, digits = 3L) {
    n <- length(diff)
    if (n == 0L) {
        return(character(0))
    }
    stopifnot(length(lo) == n, length(hi) == n)
    d_vec <- rep_len(as.integer(digits), n)
    fmt_one <- function(val, d) {
        r <- round(val, d)
        s <- formatC(abs(r), digits = d, format = "f")
        if (r < 0) paste0("\u2212", s) else s
    }
    vapply(seq_len(n), function(i) {
        if (!is.finite(diff[i]) || !is.finite(lo[i]) || !is.finite(hi[i])) {
            return("")
        }
        d <- d_vec[i]
        paste0(fmt_one(diff[i], d), " [", fmt_one(lo[i], d), ", ", fmt_one(hi[i], d), "]")
    }, character(1))
}


#' Format p-values for inline prose ("p = 0.241" or "p < 0.001")
#'
#' @param p Numeric vector of p-values.
#' @param na Character scalar returned for non-finite values (default `""`).
#' @return Character vector.
p_text <- function(p, na = "") {
    vapply(p, function(val) {
        if (!is.finite(val)) {
            na
        } else if (val < 0.001) {
            "p < 0.001"
        } else {
            paste("p =", fmt_p(val))
        }
    }, character(1))
}


#' Format p-values across two lines for compact figure annotations
#'
#' Returns `"p\n< 0.001"` when `p < 0.001`, `"p =\n<fmt_p(p)>"` otherwise,
#' and `""` for non-finite values (`NA`, `NaN`, `Inf`).
#'
#' @param p Numeric vector of p-values.
#' @return Character vector of the same length as `p`.
fmt_p_multiline <- function(p) {
    vapply(p, function(x) {
        if (!is.finite(x)) {
            ""
        } else if (x < 0.001) {
            "p\n< 0.001"
        } else {
            paste0("p =\n", fmt_p(x))
        }
    }, character(1))
}


#' Extract variance components from a nested mixed model
#'
#' Splits total variance into between-animal, between-image (within animal),
#' and between-fibre (residual) shares.
#'
#' @param fit A fitted `lmerMod` / `lmerModLmerTest` object with
#'   `(1 | animal_id / image_id)`.
#' @return Tibble with `component`, `variance`, and `pct`.
variance_components <- function(fit) {
    as.data.frame(lme4::VarCorr(fit)) |>
        dplyr::transmute(
            component = dplyr::case_when(
                .data$grp == "animal_id" ~ "Between animals",
                .data$grp == "Residual"  ~ "Between fibres",
                TRUE                     ~ "Between images"
            ),
            variance = .data$vcov
        ) |>
        dplyr::mutate(pct = .data$variance / sum(.data$variance) * 100)
}


#' Fibre-level mixed model cross-check (images nested in animals)
#'
#' Fits `y ~ group + (1 | animal_id / image_id)` with Satterthwaite degrees of
#' freedom (`lmerTest::lmer`). Used as a cross-check of the animal-level Welch
#' t-test: it uses every fibre while accounting for clustering within images and
#' animals.
#'
#' @param fibres Complete fibre tibble with `group`, `animal_id`, `image_id`,
#'   and outcome column `y`.
#' @param y Character scalar outcome column name.
#' @return One-row tibble with `key`, `estimate`, `std_error`, `ci_low`,
#'   `ci_high`, `df`, `p`, `n_fibres`, `n_animals`, `singular_fit`, plus
#'   `pct_between_animals`, `pct_between_images`, and `pct_between_fibres`.
#'   The fitted model and full `variance_components()` tibble are attached as
#'   attributes `"fit"` and `"variance_components"`.
mixed_model <- function(fibres, y) {
    na_result <- function(n_fib, n_ani) {
        out <- tibble::tibble(
            key                 = y,
            estimate            = NA_real_,
            std_error           = NA_real_,
            ci_low              = NA_real_,
            ci_high             = NA_real_,
            df                  = NA_real_,
            p                   = NA_real_,
            n_fibres            = as.integer(n_fib),
            n_animals           = as.integer(n_ani),
            singular_fit        = NA,
            pct_between_animals = NA_real_,
            pct_between_images  = NA_real_,
            pct_between_fibres  = NA_real_
        )
        attr(out, "fit") <- NULL
        attr(out, "variance_components") <- tibble::tibble(
            component = c("Between animals", "Between images", "Between fibres"),
            variance  = NA_real_,
            pct       = NA_real_
        )
        out
    }

    data <- fibres |>
        dplyr::filter(!is.na(.data$group), is.finite(.data[[y]])) |>
        dplyr::mutate(
            group     = if (is.factor(.data$group)) droplevels(.data$group) else factor(.data$group),
            animal_id = factor(as.character(.data$animal_id))
        )
    n_fib <- nrow(data)
    n_ani <- dplyr::n_distinct(data$animal_id)
    if (nlevels(data$group) != 2L ||
        !all(as.integer(tapply(as.character(data$animal_id), data$group, dplyr::n_distinct)) >= 2L)) {
        return(na_result(n_fib, n_ani))
    }

    y_vals <- data[[y]]
    if (dplyr::n_distinct(y_vals) < 2L ||
        !is.finite(stats::sd(y_vals)) ||
        stats::sd(y_vals) <= sqrt(.Machine$double.eps)) {
        return(na_result(n_fib, n_ani))
    }

    res <- tryCatch({
        fit <- lmerTest::lmer(
            stats::reformulate(c("group", "(1 | animal_id / image_id)"), response = y),
            data = data
        )

        alt   <- levels(data$group)[2L]
        term  <- paste0("group", alt)
        coefs <- stats::coef(summary(fit))
        if (!term %in% rownames(coefs)) {
            NULL
        } else {
            co     <- coefs[term, ]
            df_val <- co[["df"]]
            ci <- if (is.finite(df_val) && df_val > 0) {
                co[["Estimate"]] + c(-1, 1) * stats::qt(0.975, df_val) * co[["Std. Error"]]
            } else {
                c(NA_real_, NA_real_)
            }
            vc <- variance_components(fit)

            share <- function(label) {
                val <- vc$pct[vc$component == label]
                if (length(val) == 0L) NA_real_ else val[1L]
            }

            out <- tibble::tibble(
                key                 = y,
                estimate            = co[["Estimate"]],
                std_error           = co[["Std. Error"]],
                ci_low              = ci[1L],
                ci_high             = ci[2L],
                df                  = df_val,
                p                   = co[["Pr(>|t|)"]],
                n_fibres            = as.integer(n_fib),
                n_animals           = as.integer(n_ani),
                singular_fit        = lme4::isSingular(fit),
                pct_between_animals = share("Between animals"),
                pct_between_images  = share("Between images"),
                pct_between_fibres  = share("Between fibres")
            )
            attr(out, "fit") <- fit
            attr(out, "variance_components") <- vc
            out
        }
    }, error = function(e) NULL)

    if (is.null(res)) {
        return(na_result(n_fib, n_ani))
    }
    res
}


#' Per-animal slope of outcome y against axon diameter
#'
#' Fits `lm(y ~ axon_diam)` (when `scale = "linear"`) or `lm(y ~ log(axon_diam))`
#' (when `scale = "log"`) within each animal and extracts the slope.
#'
#' @param fibres Complete fibre tibble with `animal_id`, `group`, `axon_diam`,
#'   and `y`.
#' @param y Character scalar outcome column name.
#' @param scale Regression scale: `"linear"` (default) or `"log"`.
#' @return Tibble with `animal_id`, `group`, and `slope`.
animal_slopes <- function(fibres, y, scale = c("linear", "log")) {
    scale <- match.arg(scale)
    data <- dplyr::filter(fibres, !is.na(.data$group))
    grp_levels <- if (is.factor(data$group)) levels(data$group) else sort(unique(data$group))

    data |>
        dplyr::group_by(.data$animal_id, .data$group) |>
        dplyr::summarise(
            slope = {
                ok <- is.finite(.data[[y]]) & is.finite(.data$axon_diam) &
                    (scale == "linear" | .data$axon_diam > 0)
                if (sum(ok) < 2L || dplyr::n_distinct(.data$axon_diam[ok]) < 2L) {
                    NA_real_
                } else {
                    x <- if (scale == "log") log(.data$axon_diam[ok]) else .data$axon_diam[ok]
                    co <- stats::coef(stats::lm(.data[[y]][ok] ~ x))
                    if (length(co) >= 2L && is.finite(co[[2L]])) unname(co[[2L]]) else NA_real_
                }
            },
            .groups = "drop"
        ) |>
        dplyr::mutate(group = factor(as.character(.data$group), levels = grp_levels))
}


#' Group comparison of per-animal slopes (g-ratio vs axon diameter)
#'
#' Runs a Welch t-test on the per-animal slopes for each outcome key and applies
#' Holm adjustment across the keys tested.
#'
#' @param fibres Complete fibre tibble.
#' @param keys Character vector of outcome columns (default `c("axon_g", "myelin_g")`).
#' @param scale Regression scale: `"linear"` (default) or `"log"`.
#' @return Tibble with one row per key, including `p` and `p_holm`.
slope_tests <- function(fibres, keys = c("axon_g", "myelin_g"),
                        scale = c("linear", "log")) {
    scale <- match.arg(scale)
    purrr::map(keys, function(k) {
        s <- animal_slopes(fibres, k, scale = scale)
        dplyr::mutate(group_diff(s$slope, s$group), key = k)
    }) |>
        purrr::list_rbind() |>
        dplyr::mutate(p_holm = stats::p.adjust(.data$p, method = "holm")) |>
        dplyr::relocate("key")
}


#' Fibre-level mixed model with a group x diameter interaction
#'
#' Centres `axon_diam` (or `log(axon_diam)` when `scale = "log"`) at `d_ref` and
#' fits an uncorrelated random slope per animal
#' `(1 + diam_c || animal_id) + (1 | image_key)` using `bobyqa`
#' (`maxfun = 2e5`), retrying once with `Nelder_Mead` (`maxfun = 2e5`) if the
#' first fit warns, errors, or is singular. Does not fall back to a
#' random-intercept-only model for the cross-level interaction p-value or CI
#' (avoiding fibre-level pseudoreplication); if neither optimizer yields a
#' non-singular warning-free random-slope fit, returns `NA` inference fields
#' with `random_effects = "random-slope fit unavailable (see slope table)"` and
#' `singular_final = TRUE`.
#'
#' @param fibres Complete fibre tibble with `group`, `animal_id`, `image_id`,
#'   `axon_diam`, and outcome `y`.
#' @param y Character scalar outcome column name.
#' @param d_ref Optional numeric centring diameter (um); defaults to the pooled
#'   median of `axon_diam`.
#' @param scale Regression scale: `"linear"` (default) or `"log"`.
#' @return One-row tibble with `key`, `random_effects`, `fallback_reason`,
#'   `interaction`, `ci_low`, `ci_high`, `df`, `p`, and `singular_final`.
interaction_model <- function(fibres, y, d_ref = NULL, scale = c("linear", "log")) {
    scale <- match.arg(scale)
    unavailable_result <- function(reason) {
        tibble::tibble(
            key             = y,
            random_effects  = "random-slope fit unavailable (see slope table)",
            fallback_reason = reason,
            interaction     = NA_real_,
            ci_low          = NA_real_,
            ci_high         = NA_real_,
            df              = NA_real_,
            p               = NA_real_,
            singular_final  = TRUE
        )
    }

    if (!is.null(d_ref) && scale == "log" && (!is.finite(d_ref) || d_ref <= 0)) {
        stop("`d_ref` must be finite and positive when `scale = \"log\"`.", call. = FALSE)
    }

    data <- fibres |>
        dplyr::filter(
            !is.na(.data$group),
            is.finite(.data[[y]]),
            is.finite(.data$axon_diam),
            scale == "linear" | .data$axon_diam > 0
        ) |>
        dplyr::mutate(
            group     = if (is.factor(.data$group)) droplevels(.data$group) else factor(.data$group),
            animal_id = factor(as.character(.data$animal_id))
        )
    if (nlevels(data$group) != 2L ||
        !all(as.integer(tapply(as.character(data$animal_id), data$group, dplyr::n_distinct)) >= 2L)) {
        return(unavailable_result("fewer than two groups with valid data"))
    }

    if (is.null(d_ref)) {
        d_ref <- stats::median(data$axon_diam, na.rm = TRUE)
    }
    if (scale == "log" && (!is.finite(d_ref) || d_ref <= 0)) {
        stop("`d_ref` must be finite and positive when `scale = \"log\"`.", call. = FALSE)
    }

    data <- data |>
        dplyr::mutate(
            image_key = interaction(.data$animal_id, .data$image_id, drop = TRUE),
            diam_c    = if (scale == "log") log(.data$axon_diam) - log(d_ref) else .data$axon_diam - d_ref
        )

    rhs_slope <- "group * diam_c + (1 + diam_c || animal_id) + (1 | image_key)"

    fit_slope <- function(opt) {
        warns <- character(0)
        fit <- withCallingHandlers(
            tryCatch(
                lmerTest::lmer(
                    stats::as.formula(paste(y, "~", rhs_slope)),
                    data    = data,
                    control = lme4::lmerControl(
                        optimizer = opt,
                        optCtrl   = list(maxfun = 2e5)
                    )
                ),
                error = function(e) {
                    warns <<- c(warns, conditionMessage(e))
                    NULL
                }
            ),
            warning = function(w) {
                warns <<- c(warns, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        )
        ok <- !is.null(fit) && length(warns) == 0L && !lme4::isSingular(fit)
        list(
            fit     = fit,
            warning = if (length(warns) > 0L) paste(unique(warns), collapse = "; ") else NA_character_,
            ok      = ok
        )
    }

    attempt <- fit_slope("bobyqa")
    if (!attempt$ok) {
        attempt <- fit_slope("Nelder_Mead")
    }

    if (!attempt$ok) {
        return(unavailable_result(dplyr::coalesce(attempt$warning, "singular fit")))
    }

    fit  <- attempt$fit
    alt  <- levels(data$group)[2L]
    term <- paste0("group", alt, ":diam_c")
    co   <- stats::coef(summary(fit))[term, ]
    ci   <- co[["Estimate"]] + c(-1, 1) * stats::qt(0.975, co[["df"]]) * co[["Std. Error"]]

    tibble::tibble(
        key             = y,
        random_effects  = "intercept + slope per animal",
        fallback_reason = NA_character_,
        interaction     = co[["Estimate"]],
        ci_low          = ci[1L],
        ci_high         = ci[2L],
        df              = co[["df"]],
        p               = co[["Pr(>|t|)"]],
        singular_final  = FALSE
    )
}


#' Bin axon diameters into fixed size classes
#'
#' Uses `right = FALSE` so each lower bound is included, with an open top class
#' when the final break is `Inf`. Fibres below `breaks[1]` receive `NA`.
#'
#' @param axon_diam Numeric vector of axon diameters (um).
#' @param breaks Numeric vector of class boundaries (default
#'   `c(0.3, 0.5, 0.7, 0.9, Inf)`).
#' @return Factor of size classes.
size_class <- function(axon_diam, breaks = c(0.3, 0.5, 0.7, 0.9, Inf)) {
    fin <- breaks[is.finite(breaks)]
    d <- 4L
    if (length(fin) > 0L) {
        for (k in 0:4) {
            if (max(abs(fin - round(fin, k))) < 1e-8) {
                d <- k
                break
            }
        }
    }
    fmt_b <- ifelse(is.finite(breaks), formatC(breaks, digits = d, format = "f"), "")
    labels <- vapply(seq_len(length(breaks) - 1L), function(i) {
        if (is.infinite(breaks[i + 1L])) {
            paste0("\u2265 ", fmt_b[i])
        } else {
            paste0(fmt_b[i], "\u2013", fmt_b[i + 1L])
        }
    }, character(1))
    cut(axon_diam, breaks = breaks, labels = labels, right = FALSE)
}


#' Per-animal mean g-ratios within each axon-size class
#'
#' Empty animal x class cells are kept with `n_fibres = 0L`, preserving all
#' animals even when every fibre lies outside a closed class range. Cells with
#' fewer than `min_fibres` fibres trigger a non-fatal warning.
#'
#' @param fibres Complete fibre tibble.
#' @param breaks Numeric vector of class boundaries.
#' @param min_fibres Integer threshold below which a warning is emitted
#'   (default 10).
#' @param animals Optional animal metadata tibble (`animal_id`, `group`) so
#'   animals with zero in-range fibres are retained in the output.
#' @return Tibble with `animal_id`, `group`, `size_class`, `n_fibres`, `axon_g`,
#'   and `myelin_g`.
class_means <- function(fibres, breaks = c(0.3, 0.5, 0.7, 0.9, Inf),
                        min_fibres = 10L, animals = NULL) {
    grp_src <- if (!is.null(animals)) animals$group else fibres$group
    grp_levels <- if (is.factor(grp_src)) {
        levels(grp_src)
    } else {
        sort(unique(stats::na.omit(as.character(grp_src))))
    }
    all_animals <- (if (!is.null(animals)) animals else fibres) |>
        dplyr::filter(!is.na(.data$group)) |>
        dplyr::transmute(
            animal_id = as.character(.data$animal_id),
            group     = factor(as.character(.data$group), levels = grp_levels)
        ) |>
        dplyr::distinct()

    upper_b <- utils::tail(breaks, 1L)
    data <- fibres |>
        dplyr::filter(
            !is.na(.data$group),
            is.finite(.data$axon_diam),
            .data$axon_diam >= breaks[1L],
            if (is.finite(upper_b)) .data$axon_diam < upper_b else TRUE
        )
    if (!"myelin_g" %in% names(data)) {
        data$myelin_g <- NA_real_
    }

    size_labels <- levels(size_class(breaks[1L], breaks = breaks))
    mean_fin <- function(x) {
        fin <- x[is.finite(x)]
        if (length(fin) == 0L) NA_real_ else mean(fin)
    }

    cell_summary <- data |>
        dplyr::mutate(
            animal_id  = as.character(.data$animal_id),
            group      = factor(as.character(.data$group), levels = grp_levels),
            size_class = size_class(.data$axon_diam, breaks = breaks)
        ) |>
        dplyr::group_by(.data$animal_id, .data$group, .data$size_class) |>
        dplyr::summarise(
            n_fibres = dplyr::n(),
            axon_g   = mean_fin(.data$axon_g),
            myelin_g = mean_fin(.data$myelin_g),
            .groups  = "drop"
        )

    out <- tidyr::expand_grid(
        all_animals,
        size_class = factor(size_labels, levels = size_labels)
    ) |>
        dplyr::left_join(cell_summary, by = c("animal_id", "group", "size_class")) |>
        dplyr::mutate(n_fibres = dplyr::coalesce(.data$n_fibres, 0L))

    thin <- dplyr::filter(out, .data$n_fibres < min_fibres)
    if (nrow(thin) > 0L) {
        warning(
            nrow(thin), " animal x size-class cell(s) have fewer than ",
            min_fibres, " fibres.",
            call. = FALSE
        )
    }
    out
}


#' Per-class Welch t-tests on animal means (descriptive)
#'
#' Compares groups within each size class using `group_diff()` on animal class
#' means, with Holm adjustment across the classes of each outcome key.
#'
#' @param class_means_df Output of `class_means()`.
#' @param keys Character vector of outcome columns (default `c("axon_g", "myelin_g")`).
#' @return Tibble with one row per key x size_class, including `p` and `p_holm`.
class_tests <- function(class_means_df, keys = c("axon_g", "myelin_g")) {
    classes <- levels(class_means_df$size_class)

    tidyr::expand_grid(
        key        = keys,
        size_class = factor(classes, levels = classes)
    ) |>
        purrr::pmap(function(key, size_class) {
            cls <- size_class
            d <- dplyr::filter(
                class_means_df,
                .data$size_class == cls,
                .data$n_fibres > 0L,
                is.finite(.data[[key]])
            )
            dplyr::mutate(
                group_diff(d[[key]], d$group),
                key        = key,
                size_class = cls,
                n_animals  = nrow(d)
            )
        }) |>
        purrr::list_rbind() |>
        dplyr::group_by(.data$key) |>
        dplyr::mutate(p_holm = stats::p.adjust(.data$p, method = "holm")) |>
        dplyr::ungroup() |>
        dplyr::relocate("key", "size_class")
}
