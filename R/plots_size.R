# =============================================================================
# R/plots_size.R — figures of the axon-size analyses
# =============================================================================
# Needs plots.R (theme_tem), stats.R (fmt_p, fmt_p_multiline, p_text), and
# size_distribution.R (open_class_labels), plus ggplot2 and patchwork.
# =============================================================================


#' Piecewise-linear y transformation for a broken bar axis starting at zero
#'
#' Compresses `[0, lower]` by `squeeze` so bars still start at 0 while keeping
#' `[lower, upper]` at unit scale. Strictly monotonic and invertible.
#'
#' @param lower Break threshold (> 0).
#' @param squeeze Compression factor applied to `[0, lower]` (default 0.12).
#' @return A `scales` transform object named `"broken_y"`.
broken_y_trans <- function(lower, squeeze = 0.12) {
    if (!is.finite(lower) || lower <= 0) {
        stop("broken_y_trans() requires lower > 0.")
    }
    if (!is.finite(squeeze) || squeeze <= 0 || squeeze >= 1) {
        stop("broken_y_trans() requires 0 < squeeze < 1.")
    }
    offset <- lower * squeeze
    scales::new_transform(
        name      = "broken_y",
        transform = function(y) ifelse(y < lower, y * squeeze, offset + (y - lower)),
        inverse   = function(t) ifelse(t < offset, t / squeeze, (t - offset) + lower)
    )
}


#' Choose the break threshold `lower` for a broken bar axis
#'
#' Picks the largest multiple of `step` at or below `min(values) - pad`. When
#' that threshold is less than `min_ratio * upper` (default 25%), returns `0` so
#' the axis stays unbroken.
#'
#' @param values Numeric values to fit above the break (e.g. animal values and
#'   `mean - sd`).
#' @param upper Upper limit of the y-axis.
#' @param step Grid step for `lower` (default 0.05).
#' @param pad Margin below `min(values)` (default 0.02).
#' @param min_ratio Minimum `lower / upper` ratio worth breaking (default 0.25).
#' @return Non-negative numeric threshold (`0` means do not break).
broken_y_lower <- function(values, upper, step = 0.05, pad = 0.02, min_ratio = 0.25) {
    values <- values[is.finite(values)]
    if (length(values) == 0L || !is.finite(upper) || upper <= 0) {
        return(0)
    }
    cand <- round(floor((min(values) - pad) / step + 1e-9) * step, 10)
    if (cand <= 0 || cand < min_ratio * upper) 0 else cand
}


#' Broken y-axis scale and break-mark layers for ggplot2 bar charts
#'
#' Adds a piecewise-linear broken y scale plus a white gap band and two slanted
#' axis ticks when `lower >= 0.25 * upper`; otherwise adds an unbroken y scale
#' starting at 0. Add after `geom_col()` so the white band cuts the bars.
#'
#' @param lower Break threshold from `broken_y_lower()`.
#' @param upper Upper y-axis limit.
#' @param squeeze Compression factor for `[0, lower]` (default 0.12).
#' @param x_break Left edge of the discrete panel where the y-axis line sits
#'   (default 0.4, matching ggplot2's discrete expansion).
#' @param dx Half-width of the slanted break ticks in x units.
#' @return A list of ggplot2 layers, scale, and coord specifications.
scale_y_broken <- function(lower, upper, squeeze = 0.12, x_break = 0.4, dx = 0.05) {
    stopifnot(is.numeric(upper), length(upper) == 1L, is.finite(upper), upper > 0)
    if (!is.finite(lower) || lower <= 0 || lower < 0.25 * upper) {
        return(list(
            ggplot2::scale_y_continuous(
                limits = c(0, upper),
                expand = ggplot2::expansion(mult = 0)
            ),
            ggplot2::coord_cartesian(clip = "off")
        ))
    }

    hi_breaks <- pretty(c(lower, upper), n = 4L)
    hi_breaks <- hi_breaks[hi_breaks >= lower - 1e-9 & hi_breaks <= upper + 1e-9]
    # Keep `lower` labelled unless a pretty break already sits very close to it.
    if (!any(abs(hi_breaks - lower) < 0.04 * (upper - lower))) {
        hi_breaks <- c(lower, hi_breaks)
    }
    y_breaks <- sort(unique(round(c(0, hi_breaks), 10)))

    t_tot    <- lower * squeeze + (upper - lower)
    half_gap <- min(0.22 * lower, 0.025 * t_tot / squeeze)
    y_lo     <- 0.5 * lower - half_gap
    y_hi     <- 0.5 * lower + half_gap
    dy       <- min(0.12 * lower, 0.015 * t_tot / squeeze)

    list(
        ggplot2::annotate(
            "rect", xmin = x_break - dx, xmax = Inf, ymin = y_lo, ymax = y_hi,
            fill = "white", colour = NA
        ),
        ggplot2::annotate(
            "segment", x = x_break - dx, xend = x_break + dx,
            y = y_lo - dy, yend = y_lo + dy, linewidth = 0.45, colour = "#334155"
        ),
        ggplot2::annotate(
            "segment", x = x_break - dx, xend = x_break + dx,
            y = y_hi - dy, yend = y_hi + dy, linewidth = 0.45, colour = "#334155"
        ),
        ggplot2::scale_y_continuous(
            transform = broken_y_trans(lower, squeeze = squeeze),
            limits    = c(0, upper),
            breaks    = y_breaks,
            expand    = ggplot2::expansion(mult = 0)
        ),
        ggplot2::coord_cartesian(clip = "off")
    )
}


#' Axon g-ratio per size class on animal means (single x-axis, broken y-axis)
#'
#' Places all size classes along one x-axis with the two group bars touching in
#' each class (reference group on the left). Bars show group means +/- SD of
#' the per-animal class means, ringed circles show individual animals, and raw
#' animal-level Welch p-values sit above each class. Uses `scale_y_broken()`
#' when the bars do not start near zero.
#'
#' @param class_means Output of `class_means()` (`animal_id`, `group`,
#'   `size_class`, `n_fibres`, and column `y`).
#' @param tests Output of `class_tests()` (with `size_class`, `p`, and
#'   optionally `key`).
#' @param group_colors Named group colours (reference first).
#' @param y Outcome column name (default `"axon_g"`).
#' @param ylab Y-axis label.
#' @param bar_width Combined width of the paired group bars per class.
#' @param seed Random seed for horizontal jitter of animal points.
#' @param animal_cols Optional named animal shades from `animal_shades()`.
#' @return A ggplot object with logical attribute `"y_broken"`.
size_class_plot <- function(class_means, tests, group_colors,
                            y = "axon_g",
                            ylab = "Axon g-ratio (mean \u00b1 SD of animal means)",
                            bar_width = 0.8, seed = 76L,
                            animal_cols = NULL) {
    grp_levels <- names(group_colors)
    cls_levels <- if (is.factor(class_means$size_class)) {
        levels(class_means$size_class)
    } else {
        unique(as.character(class_means$size_class))
    }

    x_offset <- function(sc, g) {
        as.numeric(sc) + (as.integer(g) - 1.5) * (bar_width / 2)
    }

    pts <- dplyr::filter(
        class_means,
        !is.na(.data$group),
        is.finite(.data[[y]])
    )
    if ("n_fibres" %in% names(pts)) {
        pts <- dplyr::filter(pts, .data$n_fibres > 0L)
    }
    pts <- dplyr::mutate(
        pts,
        group      = factor(as.character(.data$group), levels = grp_levels),
        size_class = factor(as.character(.data$size_class), levels = cls_levels),
        x_pos      = x_offset(.data$size_class, .data$group)
    )

    stats <- pts |>
        dplyr::group_by(.data$size_class, .data$group) |>
        dplyr::summarise(
            n_animals = dplyr::n(),
            mean      = mean(.data[[y]]),
            sd        = stats::sd(.data[[y]]),
            .groups   = "drop"
        ) |>
        dplyr::mutate(
            x_pos  = x_offset(.data$size_class, .data$group),
            err_lo = ifelse(is.finite(.data$sd), pmax(.data$mean - .data$sd, 0), .data$mean),
            err_hi = ifelse(is.finite(.data$sd), .data$mean + .data$sd, .data$mean)
        )

    t_y <- if ("key" %in% names(tests)) dplyr::filter(tests, .data$key == y) else tests
    p_lab <- dplyr::mutate(
        t_y,
        size_class = factor(as.character(.data$size_class), levels = cls_levels),
        label      = p_text(.data$p)
    )

    data_hi   <- max(pts[[y]], stats$mean + dplyr::coalesce(stats$sd, 0), na.rm = TRUE)
    raw_vals  <- c(pts[[y]], stats$mean - dplyr::coalesce(stats$sd, 0))
    lower_est <- broken_y_lower(raw_vals, upper = data_hi)
    vis_span  <- max(data_hi - lower_est, 0.05)
    y_label   <- data_hi + 0.07 * vis_span
    y_upper   <- y_label + 0.14 * vis_span
    lower     <- broken_y_lower(raw_vals, upper = y_upper)

    err_data <- dplyr::filter(stats, is.finite(.data$sd))
    use_animal_cols <- !is.null(animal_cols)
    pt_aes <- if (use_animal_cols) {
        ggplot2::aes(.data$x_pos, .data[[y]], fill = .data$animal_id)
    } else {
        ggplot2::aes(.data$x_pos, .data[[y]], fill = .data$group)
    }
    fill_vals <- if (use_animal_cols) c(group_colors, animal_cols) else group_colors

    p <- ggplot2::ggplot(stats, ggplot2::aes(.data$x_pos, .data$mean, fill = .data$group)) +
        ggplot2::geom_col(ggplot2::aes(colour = .data$group),
                          width = bar_width / 2, alpha = 0.28, linewidth = 0.45) +
        ggplot2::geom_errorbar(
            data = err_data,
            ggplot2::aes(x = .data$x_pos, ymin = .data$err_lo, ymax = .data$err_hi),
            inherit.aes = FALSE, width = bar_width * 0.22, linewidth = 0.45,
            colour = "#0F172A"
        ) +
        ggplot2::geom_point(
            data = pts,
            pt_aes,
            inherit.aes = FALSE, shape = 21, size = 1.9, colour = "#0F172A",
            stroke = 0.45, show.legend = FALSE,
            position = ggplot2::position_jitter(width = bar_width * 0.10, height = 0, seed = seed)
        ) +
        scale_y_broken(lower = lower, upper = y_upper, dx = 0.07) +
        ggplot2::geom_text(
            data = p_lab,
            ggplot2::aes(x = .data$size_class, y = y_label, label = .data$label),
            vjust = 0, size = 2.4, colour = "#1E293B", inherit.aes = FALSE
        ) +
        ggplot2::scale_colour_manual(values = group_colors, guide = "none", drop = FALSE) +
        ggplot2::scale_fill_manual(
            values = fill_vals,
            breaks = names(group_colors),
            name   = NULL,
            drop   = FALSE
        ) +
        ggplot2::scale_x_discrete(limits = cls_levels, drop = FALSE) +
        ggplot2::labs(x = "Axon-size class (\u00b5m)", y = ylab) +
        theme_tem(grid = "y") +
        ggplot2::theme(
            legend.position = "top",
            legend.key.size = ggplot2::unit(0.32, "cm")
        )
    attr(p, "y_broken") <- lower > 0
    p
}

#' Smooth axon-diameter distribution panel (per-animal log-KDE mean +/- SD)
#'
#' Plots the group mean and +/- SD shaded ribbon of each animal's log-kernel
#' density estimate (scaled to `% per bin_um`). Dashed lines mark the test
#' classes and the raw Welch p of each class stands above it.
#'
#' @param density_summary Tibble from `size_density_summary()` (`group`, `x`,
#'   `density`, `sd`, and optional `n_animals`).
#' @param class_tests Rows of `res$size$distribution$class_tests`
#'   (`size_class`, `p`).
#' @param inner_edges Finite borders of the test classes (um).
#' @param x_max Right edge of the x axis (um).
#' @param xlab Axis label.
#' @param group_colors Named group colours (reference first).
#' @param bin_um Reference bin width (um) shown in the y-axis label.
#' @return A ggplot object.
size_distribution_panel <- function(density_summary, class_tests, inner_edges, x_max,
                                    xlab, group_colors, bin_um = 0.1) {
    grp_names <- names(group_colors)
    dens <- dplyr::mutate(
        density_summary,
        group = factor(as.character(.data$group), levels = grp_names)
    )
    legend_labels <- if ("n_animals" %in% names(dens)) {
        n_per <- dplyr::distinct(dens, .data$group, .data$n_animals)
        n_map <- stats::setNames(n_per$n_animals, as.character(n_per$group))
        paste0(grp_names, " (n = ", as.integer(n_map[grp_names]), " animals)")
    } else {
        grp_names
    }

    # p label at the centre of each class (open ends: the part on the axis).
    lo <- c(0, inner_edges)
    hi <- c(inner_edges, x_max)
    y_top <- max(dens$density + dens$sd, na.rm = TRUE) * 1.14
    if (!is.finite(y_top) || y_top <= 0) {
        y_top <- 1
    }
    idx <- match(as.character(class_tests$size_class), open_class_labels(inner_edges))
    labels <- dplyr::mutate(
        class_tests,
        x     = ((lo + hi) / 2)[idx],
        y     = y_top,
        label = fmt_p_multiline(.data$p)
    )

    ggplot2::ggplot() +
        ggplot2::geom_vline(xintercept = inner_edges, linetype = "dashed",
                            colour = "#94A3B8", linewidth = 0.35) +
        ggplot2::geom_ribbon(
            data = dens,
            ggplot2::aes(
                x    = .data$x,
                ymin = pmax(.data$density - .data$sd, 0),
                ymax = .data$density + .data$sd,
                fill = .data$group
            ),
            alpha = 0.18, colour = NA
        ) +
        ggplot2::geom_line(
            data = dens,
            ggplot2::aes(.data$x, .data$density, group = .data$group),
            colour = "white", linewidth = 1.8, alpha = 0.90, show.legend = FALSE
        ) +
        ggplot2::geom_line(
            data = dens,
            ggplot2::aes(.data$x, .data$density, colour = .data$group),
            linewidth = 0.95
        ) +
        ggplot2::geom_text(data = labels, ggplot2::aes(x, y, label = label),
                           size = 2.25, lineheight = 0.90, colour = "#1E293B") +
        ggplot2::scale_fill_manual(values = group_colors, breaks = grp_names,
                                   labels = legend_labels, name = NULL) +
        ggplot2::scale_colour_manual(values = group_colors, breaks = grp_names,
                                     labels = legend_labels, name = NULL) +
        ggplot2::scale_x_continuous(
            limits = c(0, x_max),
            breaks = seq(0, x_max, by = if (x_max > 3) 0.5 else 0.2),
            expand = ggplot2::expansion(mult = 0)
        ) +
        ggplot2::scale_y_continuous(limits = c(0, y_top * 1.12),
                                    expand = ggplot2::expansion(mult = 0)) +
        ggplot2::labs(
            x = xlab,
            y = paste0("Myelinated fibres (% per ", bin_um, " \u00b5m,\nmean \u00b1 SD)")
        ) +
        theme_tem(grid = "y") +
        ggplot2::theme(
            legend.position = "top",
            legend.key.size = ggplot2::unit(0.32, "cm")
        )
}


#' Size-distribution figure: smooth myelinated axon diameter curve (mean +/- SD)
#'
#' @param dist `res$size$distribution`.
#' @param group_colors Named group colours (reference first).
#' @return A ggplot object.
size_distribution_plot <- function(dist, group_colors) {
    size_distribution_panel(
        density_summary = dist$density_summary,
        class_tests     = dist$class_tests,
        inner_edges     = dist$edges,
        x_max           = dist$x_max,
        xlab            = "Myelinated axon diameter (\u00b5m)",
        group_colors    = group_colors,
        bin_um          = dist$bin_um
    )
}
