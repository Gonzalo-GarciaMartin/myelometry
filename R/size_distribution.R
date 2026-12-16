# =============================================================================
# R/size_distribution.R — myelinated axon diameter distributions, per animal
# =============================================================================
# The distribution of a diameter is described by the percentage of each animal's
# complete fibres in each bin or class, so animals with different fibre counts
# weigh the same (the animal is the unit). Groups are compared on one value per
# animal with a Welch t-test (`group_diff()`, stats.R). Needs stats.R.
# =============================================================================


#' Labels of classes cut at `inner_edges`: open at both ends
#'
#' @param inner_edges Increasing numeric vector of finite class borders.
#' @return Character vector, one label per class: `"< e1"`, `"e1-e2"`, ...,
#'   `">= ek"` (the same style as `size_class()`).
open_class_labels <- function(inner_edges) {
    fmt_edges <- function(v) {
        fin <- v[is.finite(v)]
        d <- 4L
        if (length(fin) > 0L) {
            for (k in 0:4) {
                if (max(abs(fin - round(fin, k))) < 1e-8) {
                    d <- k
                    break
                }
            }
        }
        formatC(v, digits = d, format = "f")
    }
    e <- fmt_edges(inner_edges)
    k <- length(e)
    c(
        paste0("< ", e[1L]),
        if (k > 1L) paste0(e[-k], "\u2013", e[-1L]),
        paste0("\u2265 ", e[k])
    )
}


# `group_diff()` for per-animal values that can be identical (for example 0 % in
# every animal of both groups): the test is then undefined, so the row is NA
# instead of an error.
share_diff <- function(value, group) {
    if (!is.factor(group)) {
        group <- factor(group)
    }
    tryCatch(
        group_diff(value, group),
        error = function(e) {
            lvls <- if (is.factor(group)) {
                levels(group)
            } else {
                sort(unique(stats::na.omit(as.character(group))))
            }
            ok <- is.finite(value) & !is.na(group)
            f <- factor(as.character(group[ok]), levels = lvls)
            means <- tapply(value[ok], f, mean)
            get_mean <- function(lvl) {
                if (is.na(lvl) || !lvl %in% names(means)) return(NA_real_)
                val <- unname(means[[lvl]])
                if (is.finite(val)) val else NA_real_
            }
            tibble::tibble(
                reference_mean = get_mean(lvls[1L]),
                other_mean     = get_mean(lvls[2L]),
                diff = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p = NA_real_
            )
        }
    )
}


#' Percentage of each animal's fibres in each test class of a diameter
#'
#' The classes are open at both ends: below the first and from the last border.
#'
#' @param fibres Complete fibres with `animal_id`, `group` and the column `x`.
#' @param x Name of the diameter column.
#' @param inner_edges Increasing finite class borders (um).
#' @return Tibble with `animal_id`, `group`, `size_class` (factor), `n`, `pct`.
size_class_shares <- function(fibres, x, inner_edges) {
    d <- dplyr::filter(fibres, !is.na(.data$group), is.finite(.data[[x]]))
    d <- dplyr::mutate(d, animal_id = as.character(.data$animal_id))
    labels <- open_class_labels(inner_edges)
    d$size_class <- cut(d[[x]], c(-Inf, inner_edges, Inf), labels = labels, right = FALSE)

    animals <- dplyr::distinct(d, .data$animal_id, .data$group)
    counts <- dplyr::count(d, .data$animal_id, .data$size_class, name = "n")
    tidyr::expand_grid(animals, size_class = factor(labels, levels = labels)) |>
        dplyr::left_join(counts, by = c("animal_id", "size_class")) |>
        dplyr::mutate(n = dplyr::coalesce(.data$n, 0L)) |>
        dplyr::group_by(.data$animal_id) |>
        dplyr::mutate(pct = 100 * .data$n / sum(.data$n)) |>
        dplyr::ungroup() |>
        dplyr::arrange(.data$group, .data$animal_id, .data$size_class)
}


#' Welch test of the class percentages, Holm across the classes
#'
#' One test per class on the per-animal percentage. The percentages of an
#' animal add up to 100, so the classes are not independent.
#'
#' @param shares Output of `size_class_shares()`.
#' @return Tibble with `size_class`, the `group_diff()` columns, `n_animals`
#'   and `p_holm`.
size_class_share_tests <- function(shares) {
    classes <- levels(shares$size_class)
    purrr::map(classes, function(cls) {
        d <- dplyr::filter(shares, .data$size_class == cls)
        dplyr::mutate(share_diff(d$pct, d$group),
                      size_class = factor(cls, levels = classes),
                      n_animals  = nrow(d))
    }) |>
        purrr::list_rbind() |>
        dplyr::mutate(p_holm = stats::p.adjust(.data$p, method = "holm")) |>
        dplyr::relocate("size_class")
}


#' Quantiles of a diameter within each animal
#'
#' @param fibres Complete fibres with `animal_id`, `group` and the column `x`.
#' @param x Name of the diameter column.
#' @param probs Probabilities (default 0.1, 0.5, 0.9; the median is the 0.5).
#' @return Long tibble with `animal_id`, `group`, `prob` and `value` (um).
animal_quantiles <- function(fibres, x = "axon_diam", probs = c(0.1, 0.5, 0.9)) {
    d <- dplyr::filter(fibres, !is.na(.data$group), is.finite(.data[[x]]))
    d <- dplyr::mutate(d, animal_id = as.character(.data$animal_id))
    d |>
        dplyr::group_by(.data$animal_id, .data$group) |>
        dplyr::reframe(
            prob  = probs,
            value = unname(stats::quantile(.data[[x]], probs = probs, names = FALSE))
        ) |>
        dplyr::arrange(.data$group, .data$animal_id, .data$prob)
}


#' Welch test of each per-animal quantile, Holm across the quantiles
#'
#' @param q Output of `animal_quantiles()`.
#' @return Tibble with `prob`, `quantile` (label such as "q50"), the
#'   `group_diff()` columns and `p_holm`.
quantile_tests <- function(q) {
    probs <- sort(unique(q$prob))
    purrr::map(probs, function(pr) {
        d <- dplyr::filter(q, .data$prob == pr)
        dplyr::mutate(share_diff(d$value, d$group), prob = pr,
                      quantile = paste0("q", format(100 * pr, trim = TRUE)))
    }) |>
        purrr::list_rbind() |>
        dplyr::mutate(p_holm = stats::p.adjust(.data$p, method = "holm")) |>
        dplyr::relocate("prob", "quantile")
}


#' Derive inner class borders from a pooled diameter distribution
#'
#' Computes `n_classes - 1` strictly increasing inner borders spanning the
#' central bulk (`tail_prob` to `1 - tail_prob`) of `x`, blind to group labels,
#' with uniform spacing snapped to multiples of `bin_um` so dashed class lines
#' fall cleanly between distribution bins.
#'
#' @param x Positive numeric diameters across all animals.
#' @param bin_um Distribution bin width (um).
#' @param n_classes Number of open-ended classes (at least 2).
#' @param tail_prob Lower tail quantile for the first border (default 0.10).
#' @param x_max Optional right edge of the axis (um); borders at or beyond it
#'   are dropped.
#' @return Strictly increasing numeric vector of positive inner borders.
size_class_edges <- function(x, bin_um = 0.1, n_classes = 5L, tail_prob = 0.10, x_max = NULL) {
    x <- x[is.finite(x) & x > 0]
    if (length(x) == 0L) {
        stop("size_class_edges() requires at least one positive finite diameter.")
    }
    if (length(n_classes) != 1L || !is.finite(n_classes) || n_classes < 2 || n_classes != floor(n_classes)) {
        stop("n_classes must be an integer of at least 2.")
    }
    n_classes <- as.integer(n_classes)
    n_edges <- n_classes - 1L
    snap <- function(v) round(round(v / bin_um) * bin_um, 10)

    if (n_edges == 1L) {
        edges <- max(round(bin_um, 10), snap(stats::median(x)))
    } else {
        q <- unname(stats::quantile(x, c(tail_prob, 1 - tail_prob), names = FALSE))
        raw_step <- (q[2L] - q[1L]) / (n_edges - 1L)
        step <- max(round(bin_um, 10), snap(raw_step))
        mid <- (q[1L] + q[2L]) / 2
        first <- snap(mid - step * (n_edges - 1L) / 2)
        if (first <= 0) {
            first <- round(bin_um, 10)
        }
        edges <- round(first + seq(0L, n_edges - 1L) * step, 10)
    }

    edges <- sort(unique(edges[edges > 0]))
    if (!is.null(x_max) && is.finite(x_max)) {
        edges <- edges[edges < x_max - 1e-9]
        if (length(edges) == 0L) {
            edges <- round(max(bin_um, snap(x_max / 2)), 10)
        }
    }
    edges
}


#' Smooth per-animal axon-diameter density curves on the log scale
#'
#' Computes a kernel density estimate of `log(x)` for each animal separately
#' (keeping the animal as the unit of replication and preventing boundary bleed
#' below `0`), transforms back to linear diameter via `d(log x)/dx = 1/x`, and
#' scales to `% per bin_um` before averaging across animals in each group.
#'
#' @param fibres Complete fibres with `animal_id`, `group`, and `x`.
#' @param x Name of the positive diameter column (default `"axon_diam"`).
#' @param x_max Right edge of the evaluation grid (um).
#' @param bin_um Reference bin width (um) for percentage scaling (default 0.1).
#' @param n_grid Number of evenly spaced grid points on `[0, x_max]`.
#' @return Tibble with `group`, `x`, `density`, `sd`, and `n_animals`.
size_density_summary <- function(fibres, x = "axon_diam", x_max, bin_um = 0.1, n_grid = 256L) {
    d <- dplyr::filter(fibres, !is.na(.data$group), is.finite(.data[[x]]), .data[[x]] > 0)
    grp_lvls <- if (is.factor(d$group)) levels(d$group) else sort(unique(as.character(d$group)))
    if (nrow(d) == 0L || !is.finite(x_max) || x_max <= 0) {
        return(tibble::tibble(
            group     = factor(character(), levels = grp_lvls),
            x         = numeric(),
            density   = numeric(),
            sd        = numeric(),
            n_animals = integer()
        ))
    }
    xs <- seq(0, x_max, length.out = as.integer(n_grid))

    ani_key <- dplyr::distinct(d, .data$animal_id, .data$group) |>
        dplyr::mutate(
            animal_chr = as.character(.data$animal_id),
            group_chr  = as.character(.data$group)
        )

    per_ani <- purrr::pmap(
        list(ani_key$animal_chr, ani_key$group_chr),
        function(aid, grp) {
            vals <- d[[x]][as.character(d$animal_id) == aid]
            lv   <- log(vals)
            ok   <- length(lv) >= 2L && is.finite(stats::sd(lv)) && stats::sd(lv) > 0
            y <- if (ok) {
                lo_log <- log(max(min(vals) * 0.5, 1e-4))
                hi_log <- log(max(x_max, max(vals)))
                kd     <- stats::density(lv, from = lo_log, to = hi_log, n = 512L, bw = "nrd0")
                lin_x  <- exp(kd$x)
                lin_y  <- (kd$y / lin_x) * 100 * bin_um
                ifelse(xs <= 0, 0, stats::approx(lin_x, lin_y, xout = xs, yleft = 0, yright = 0)$y)
            } else {
                rep(0, length(xs))
            }
            tibble::tibble(animal_id = aid, group = grp, x = xs, density = y)
        }
    ) |>
        purrr::list_rbind()

    per_ani |>
        dplyr::group_by(.data$group, .data$x) |>
        dplyr::summarise(
            n_animals = dplyr::n(),
            sd        = if (dplyr::n() > 1L) stats::sd(.data$density) else 0,
            density   = mean(.data$density),
            .groups   = "drop"
        ) |>
        dplyr::mutate(group = factor(.data$group, levels = grp_lvls)) |>
        dplyr::select("group", "x", "density", "sd", "n_animals") |>
        dplyr::arrange(.data$group, .data$x)
}


#' Myelinated axon size-distribution results of an analysis
#'
#' Myelinated axon diameter: smooth per-animal log-KDE curves
#' (`density_summary`), class shares and their tests, and per-animal quantiles
#' with their tests (the median per animal is the 0.5 quantile). When
#' `axon_edges` is `NULL`, borders are derived from the pooled distribution
#' via `size_class_edges()` without using group labels.
#'
#' @param fibres Complete fibres (`animal_id`, `group`, `axon_diam`).
#' @param bin_um Reference bin width (um) for KDE percentage scaling and class
#'   border snapping.
#' @param axon_edges Inner borders of the axon classes (um), or `NULL` for auto.
#' @param x_max Right edge of the axon-diameter axis (um), as a scalar (or
#'   named numeric including `"axon_diam"`).
#' @param n_classes Number of classes when borders are derived automatically.
#' @param probs Probabilities of the per-animal quantiles.
#' @return A list: `bin_um`, `x_max`, `edges`, `edges_source`, `labels`,
#'   `density_summary`, `class_shares`, `class_tests`, `quantiles`,
#'   `quantile_tests`.
size_distribution <- function(fibres, bin_um, axon_edges = NULL,
                              x_max, n_classes = 5L, probs = c(0.1, 0.5, 0.9)) {
    ax_max <- if (is.null(names(x_max)) || !"axon_diam" %in% names(x_max)) {
        unname(as.numeric(x_max[1L]))
    } else {
        unname(as.numeric(x_max[["axon_diam"]]))
    }
    edges_source <- if (is.null(axon_edges)) "auto" else "config"
    if (is.null(axon_edges)) {
        axon_edges <- size_class_edges(fibres$axon_diam, bin_um = bin_um,
                                       n_classes = n_classes, x_max = ax_max)
    }

    shares_df       <- size_class_shares(fibres, "axon_diam", axon_edges)
    class_tests_df  <- size_class_share_tests(shares_df)
    density_summary <- size_density_summary(fibres, "axon_diam", x_max = ax_max, bin_um = bin_um)
    q               <- animal_quantiles(fibres, "axon_diam", probs)

    list(
        bin_um          = bin_um,
        x_max           = ax_max,
        edges           = axon_edges,
        edges_source    = edges_source,
        labels          = open_class_labels(axon_edges),
        density_summary = density_summary,
        class_shares    = dplyr::mutate(shares_df, size_class = as.character(.data$size_class)),
        class_tests     = dplyr::mutate(class_tests_df, size_class = as.character(.data$size_class)),
        quantiles       = q,
        quantile_tests  = quantile_tests(q)
    )
}
