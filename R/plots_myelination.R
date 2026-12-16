# ==============================================================================
# R/plots_myelination.R — figures of the myelination step (Section 6)
# ==============================================================================
# `myelinated_share_plot()` (Figure 6.1), `myelination_curve_plot()` (Figure 6.2),
# and `all_axons_plot()` (Figure 6.3). Needs stats.R (p_text, fmt_p,
# fmt_p_multiline), size_distribution.R (open_class_labels), plots.R
# (theme_tem, animal_shades), and plots_relationship.R (group_bar_panel).
# ==============================================================================


#' Bar of the animals' mean +/- SD with the animals as points and a Welch label
#'
#' One panel of `myelination_curve_plot()`. The bar is the mean of the animals,
#' the whiskers are +/- 1 SD, the points are the animals.
#'
#' @param per_animal Per-animal tibble (`group`, and column `key`).
#' @param key Column to plot.
#' @param ylab Axis label.
#' @param p Welch p-value for the label (`NA` omits it).
#' @param group_colors Named colours by group.
#' @param seed Seed of the jitter.
#' @param animal_cols Optional named animal shades from `animal_shades()`.
#' @param show_legend Logical; whether to display the right-hand `Group` and
#'   `Animal` shade legend (default `FALSE`).
#' @param x_expand Horizontal expansion padding on each side of the touching
#'   bars (default `0.75`).
#' @param p_size Text size for the Welch p-value label (default `2.25`).
#' @return A ggplot.
curve_param_panel <- function(per_animal, key, ylab, p, group_colors, seed = 1L,
                              animal_cols = NULL, show_legend = FALSE,
                              x_expand = 0.75, p_size = 2.25) {
    vals <- dplyr::filter(per_animal, !is.na(.data$group), is.finite(.data[[key]])) |>
        dplyr::mutate(group = factor(as.character(.data$group), levels = names(group_colors)))
    st <- vals |>
        dplyr::group_by(.data$group) |>
        dplyr::summarise(mean = mean(.data[[key]]), sd = stats::sd(.data[[key]]),
                         .groups = "drop")

    vals_all     <- c(vals[[key]], st$mean - dplyr::coalesce(st$sd, 0), st$mean + dplyr::coalesce(st$sd, 0))
    vals_all     <- vals_all[is.finite(vals_all)]
    lo_data      <- if (length(vals_all) > 0L) min(vals_all) else 0
    hi_data      <- if (length(vals_all) > 0L) max(vals_all) else 0
    lo           <- min(0, lo_data, na.rm = TRUE)
    hi           <- max(0, hi_data, na.rm = TRUE)
    y_lo         <- if (lo < 0) lo * 1.15 else 0
    vis_span     <- max(hi - y_lo, 0.1)
    bracket_base <- max(0, hi_data)
    y_bracket    <- bracket_base + 0.08 * vis_span
    y_text       <- y_bracket + 0.05 * vis_span
    y_top        <- max(y_bracket + 0.22 * vis_span, 0.1)

    use_animal_cols <- "animal_id" %in% names(vals)
    if (use_animal_cols && is.null(animal_cols)) {
        animal_cols <- animal_shades(vals$animal_id, vals$group, group_colors)
    }
    pt_aes <- if (use_animal_cols) {
        ggplot2::aes(.data$group, .data[[key]], fill = .data$animal_id)
    } else {
        ggplot2::aes(.data$group, .data[[key]], fill = .data$group)
    }
    fill_vals <- if (use_animal_cols) c(group_colors, animal_cols) else group_colors
    err_data  <- dplyr::filter(st, is.finite(.data$sd))

    if (use_animal_cols) {
        animal_key <- dplyr::distinct(vals, .data$animal_id, .data$group) |>
            dplyr::mutate(
                .grp_ord = match(as.character(.data$group), names(group_colors)),
                .id_chr  = as.character(.data$animal_id)
            ) |>
            dplyr::arrange(.data$.grp_ord, .data$.id_chr)
        animal_breaks <- animal_key$.id_chr
        animal_ncol   <- if (length(animal_breaks) > 4L) 2L else 1L
    } else {
        animal_breaks <- names(group_colors)
        animal_ncol   <- 1L
    }

    p_panel <- ggplot2::ggplot(st, ggplot2::aes(.data$group, .data$mean, fill = .data$group))
    if (y_lo < 0) {
        p_panel <- p_panel +
            ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                                colour = "#94A3B8", linewidth = 0.35)
    }
    p_panel <- p_panel +
        ggplot2::geom_col(ggplot2::aes(colour = .data$group),
                          width = 1.0, alpha = 0.28, linewidth = 0.45,
                          show.legend = c(fill = FALSE, colour = isTRUE(show_legend))) +
        ggplot2::geom_errorbar(
            data = err_data,
            ggplot2::aes(ymin = .data$mean - .data$sd, ymax = .data$mean + .data$sd),
            width = 0.14, linewidth = 0.45, colour = "#0F172A"
        ) +
        ggplot2::geom_point(
            data = vals, pt_aes,
            inherit.aes = FALSE, shape = 21, size = 2.2, colour = "#0F172A", stroke = 0.45,
            position = ggplot2::position_jitter(width = 0.11, height = 0, seed = seed),
            show.legend = c(fill = isTRUE(show_legend), colour = FALSE)
        )
    if (is.finite(p)) {
        p_panel <- p_panel +
            ggplot2::annotate("segment", x = 1, xend = 2,
                              y = y_bracket, yend = y_bracket,
                              linewidth = 0.35, colour = "#0F172A") +
            ggplot2::annotate("text", x = 1.5, y = y_text, vjust = 0,
                              size = p_size, colour = "#0F172A",
                              label = paste0("Welch ", p_text(p)))
    }

    legend_theme <- if (isTRUE(show_legend)) {
        ggplot2::theme(
            legend.position    = "right",
            legend.box         = "vertical",
            legend.box.just    = "left",
            legend.spacing.y   = ggplot2::unit(0.18, "cm"),
            legend.key.size    = ggplot2::unit(0.28, "cm"),
            legend.title       = ggplot2::element_text(size = ggplot2::rel(0.84), face = "bold"),
            legend.text        = ggplot2::element_text(size = ggplot2::rel(0.80)),
            legend.margin      = ggplot2::margin(0, 4, 0, 0),
            legend.box.spacing = ggplot2::unit(0.18, "cm")
        )
    } else {
        ggplot2::theme(legend.position = "none")
    }

    p_panel +
        ggplot2::scale_colour_manual(
            values = group_colors,
            breaks = names(group_colors),
            name   = "Group",
            drop   = FALSE,
            guide  = if (isTRUE(show_legend)) {
                ggplot2::guide_legend(
                    order = 1L, ncol = 1L,
                    override.aes = list(fill = unname(group_colors), alpha = 0.28)
                )
            } else {
                "none"
            }
        ) +
        ggplot2::scale_fill_manual(
            values = fill_vals,
            breaks = animal_breaks,
            name   = "Animal",
            guide  = if (isTRUE(show_legend) && use_animal_cols) {
                ggplot2::guide_legend(order = 2L, ncol = animal_ncol, byrow = FALSE)
            } else {
                "none"
            }
        ) +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0)) +
        ggplot2::coord_cartesian(ylim = c(y_lo, y_top), clip = "off") +
        ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = x_expand)) +
        ggplot2::labs(x = NULL, y = ylab) +
        theme_tem(grid = "y") +
        ggplot2::theme(
            axis.text.x  = ggplot2::element_blank(),
            axis.ticks.x = ggplot2::element_blank()
        ) +
        legend_theme
}


#' Myelination curve on ln(axon diameter): group curves, d50 and slope
#'
#' Panel A: the group curve is the mean of the animals' fitted curves, so every
#' animal weighs the same; the points are the observed proportion of myelinated
#' axons per diameter bin (mean over the animals with enough axons in the bin);
#' the dotted line marks 50% and the dashed vertical lines each group's mean d50.
#' Panels B (d50) and C (slope): bar = mean of the animals +/- SD, points = the
#' animals, label = Welch p-value (raw, one value per animal).
#'
#' @param myelination The `res$myelination` list (needs `per_animal`, `tests`,
#'   `group_curves`, `observed_bins`).
#' @param group_colors Named colours by group (reference first).
#' @param x_max Right edge of the x axis (um).
#' @param animal_cols Optional named animal shades from `animal_shades()`.
#' @return A patchwork object.
myelination_curve_plot <- function(myelination, group_colors, x_max, animal_cols = NULL) {
    pa <- myelination$per_animal
    bad_fit <- if ("fit_warning" %in% names(pa)) {
        !is.na(pa$fit_warning) & nzchar(trimws(pa$fit_warning))
    } else {
        rep(FALSE, nrow(pa))
    }
    dec_fit <- if ("flag_decreasing" %in% names(pa)) {
        vapply(pa$flag_decreasing, isTRUE, logical(1))
    } else {
        rep(FALSE, nrow(pa))
    }
    pa_d50   <- pa[!(bad_fit | dec_fit), , drop = FALSE]
    pa_slope <- pa[!bad_fit, , drop = FALSE]

    d50_means <- pa_d50 |>
        dplyr::filter(!is.na(.data$group), is.finite(.data$d50)) |>
        dplyr::group_by(.data$group) |>
        dplyr::summarise(d50 = mean(.data$d50), .groups = "drop") |>
        dplyr::arrange(.data$d50) |>
        dplyr::mutate(
            label = paste0("d50\n", formatC(.data$d50, digits = 2L, format = "f"), " \u00b5m"),
            y_pos = ifelse(seq_len(dplyr::n()) == 1L, 0.86, 0.24),
            hjust = ifelse(seq_len(dplyr::n()) == 1L, 1.08, -0.08)
        )

    p_a <- ggplot2::ggplot() +
        ggplot2::geom_hline(yintercept = 0.5, linetype = "dotted", colour = "#94A3B8",
                            linewidth = 0.4)
    if (!is.null(myelination$curves) && nrow(myelination$curves) > 0L) {
        p_a <- p_a +
            ggplot2::geom_line(
                data = dplyr::filter(myelination$curves, .data$axon_diam <= x_max),
                ggplot2::aes(.data$axon_diam, .data$p_myelinated,
                             colour = .data$group, group = .data$animal_id),
                alpha = 0.22, linewidth = 0.4, show.legend = FALSE
            )
    }
    group_n <- pa |>
        dplyr::filter(!is.na(.data$group)) |>
        dplyr::mutate(group = factor(as.character(.data$group), levels = names(group_colors))) |>
        dplyr::count(.data$group, name = "n_group")
    obs_bins <- myelination$observed_bins |>
        dplyr::filter(.data$axon_diam <= x_max) |>
        dplyr::mutate(group = factor(as.character(.data$group), levels = names(group_colors))) |>
        dplyr::left_join(group_n, by = "group")
    obs_full <- dplyr::filter(obs_bins, is.na(.data$n_group) | .data$n_animals >= .data$n_group)
    obs_part <- dplyr::filter(obs_bins, !is.na(.data$n_group), .data$n_animals < .data$n_group)

    p_a <- p_a +
        ggplot2::geom_vline(data = d50_means,
                            ggplot2::aes(xintercept = .data$d50, colour = .data$group),
                            linetype = "dashed", linewidth = 0.45, show.legend = FALSE) +
        ggplot2::geom_label(
            data = d50_means,
            ggplot2::aes(x = .data$d50, y = .data$y_pos, label = .data$label,
                         colour = .data$group, hjust = .data$hjust),
            vjust = 0.5, size = 2.1, lineheight = 0.92, fontface = "bold",
            fill = scales::alpha("white", 0.88), linewidth = 0,
            label.padding = ggplot2::unit(0.14, "lines"),
            show.legend = FALSE
        ) +
        ggplot2::geom_point(
            data = obs_full,
            ggplot2::aes(.data$axon_diam, .data$p_myelinated, fill = .data$group),
            shape = 21, colour = "white", stroke = 0.3, size = 1.65, alpha = 0.85,
            show.legend = FALSE
        )
    if (nrow(obs_part) > 0L) {
        p_a <- p_a +
            ggplot2::geom_point(
                data = obs_part,
                ggplot2::aes(.data$axon_diam, .data$p_myelinated, colour = .data$group),
                shape = 21, fill = "white", stroke = 0.65, size = 1.65, alpha = 0.9,
                show.legend = FALSE
            )
    }
    if (!is.null(myelination$group_curves) && nrow(myelination$group_curves) > 0L) {
        p_a <- p_a +
            ggplot2::geom_line(
                data = myelination$group_curves,
                ggplot2::aes(.data$axon_diam, .data$p_myelinated, group = .data$group),
                colour = "white", linewidth = 2.2, alpha = 0.92, show.legend = FALSE
            ) +
            ggplot2::geom_line(
                data = myelination$group_curves,
                ggplot2::aes(.data$axon_diam, .data$p_myelinated, colour = .data$group,
                             group = .data$group),
                linewidth = 1.1
            )
    }
    p_a <- p_a +
        ggplot2::scale_colour_manual(values = group_colors, name = NULL) +
        ggplot2::scale_fill_manual(values = group_colors) +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0)) +
        ggplot2::scale_y_continuous(breaks = seq(0, 1, 0.25), labels = scales::percent,
                                    expand = ggplot2::expansion(mult = c(0, 0))) +
        ggplot2::coord_cartesian(xlim = c(0, x_max), ylim = c(0, 1.03)) +
        ggplot2::labs(x = "Axon diameter (\u00b5m)", y = "Myelinated axons (%)") +
        theme_tem(grid = "xy") +
        ggplot2::theme(
            legend.position = "top",
            legend.location = "plot",
            legend.key.size = grid::unit(0.3, "cm"),
            legend.margin   = ggplot2::margin(0, 0, 2, 0)
        )

    tests <- myelination$tests
    p_of <- function(k) tests$p[tests$key == k][1L]
    p_b <- curve_param_panel(pa_d50, "d50", "Threshold d50 (\u00b5m)", p_of("d50"),
                             group_colors, seed = 714L, animal_cols = animal_cols,
                             show_legend = FALSE, x_expand = 0.80, p_size = 2.20)
    p_c <- curve_param_panel(pa_slope, "slope", "Slope (log-odds per ln-unit)", p_of("slope"),
                             group_colors, seed = 715L, animal_cols = animal_cols,
                             show_legend = TRUE, x_expand = 0.80, p_size = 2.20)

    patchwork::wrap_plots(p_a, p_b, p_c, nrow = 1L, widths = c(2.50, 0.78, 0.78)) +
        patchwork::plot_annotation(tag_levels = "A")
}


#' Share of myelinated axons: per-animal composition (A) and group comparison (B)
#'
#' Panel A shows each animal's axon population faceted by group (solid myelinated
#' bottom with its percentage printed inside; light unmyelinated top). Panel B
#' shows touching group bars (mean +/- SD of animal percentages), each animal as
#' a ringed circle with a right-hand `Group` and `Animal` shade legend, and the
#' animal-level Welch p-value bracket.
#'
#' @param share_df Output tibble from `myelinated_share()`.
#' @param share_tests Output tibble from `myelinated_share_tests()`.
#' @param group_colors Named colours by group (reference first).
#' @param animal_cols Optional named animal shades from `animal_shades()`.
#' @return A patchwork object of two panels.
myelinated_share_plot <- function(share_df, share_tests, group_colors, animal_cols = NULL) {
    tested <- dplyr::filter(share_df, !is.na(.data$group)) |>
        dplyr::mutate(
            group     = factor(as.character(.data$group), levels = names(group_colors)),
            animal_id = factor(as.character(.data$animal_id),
                               levels = as.character(.data$animal_id))
        )

    share_long <- tested |>
        dplyr::transmute(
            animal_id    = .data$animal_id,
            group        = .data$group,
            Myelinated   = .data$pct_myel,
            Unmyelinated = 100 - .data$pct_myel
        ) |>
        tidyr::pivot_longer(c("Myelinated", "Unmyelinated"),
                            names_to = "class", values_to = "pct") |>
        dplyr::mutate(class = factor(.data$class, levels = c("Unmyelinated", "Myelinated")))

    p_a <- ggplot2::ggplot(
        share_long,
        ggplot2::aes(.data$animal_id, .data$pct, fill = .data$group, alpha = .data$class)
    ) +
        ggplot2::geom_col(width = 0.76, colour = "white", linewidth = 0.35) +
        ggplot2::geom_text(
            data = dplyr::filter(share_long, .data$class == "Myelinated", .data$pct >= 8),
            ggplot2::aes(y = .data$pct / 2,
                         label = formatC(.data$pct, digits = 1L, format = "f")),
            alpha = 1, size = 2.3, fontface = "bold", colour = "white"
        ) +
        ggplot2::facet_grid(~ group, scales = "free_x", space = "free_x") +
        ggplot2::scale_fill_manual(values = group_colors, guide = "none") +
        ggplot2::scale_alpha_manual(
            values = c(Myelinated = 0.85, Unmyelinated = 0.28),
            name   = NULL,
            breaks = c("Myelinated", "Unmyelinated")
        ) +
        ggplot2::scale_y_continuous(limits = c(0, 100), expand = ggplot2::expansion(mult = 0)) +
        ggplot2::labs(x = "Animal", y = "Axons (% per animal)") +
        theme_tem(grid = "y") +
        ggplot2::theme(
            legend.position = "top",
            legend.location = "plot",
            legend.key.size = ggplot2::unit(0.30, "cm"),
            legend.margin   = ggplot2::margin(0, 0, 2, 0)
        )

    p_val <- share_tests$p[share_tests$key == "pct_myel"][1L]
    p_lab <- paste0(
        if (!is.finite(p_val)) "" else paste0("Welch ", p_text(p_val), "\n"),
        "Welch t-test, animal values"
    )

    p_b <- group_bar_panel(
        y = "pct_myel", p_label = p_lab,
        ylab = "myelinated axons (%)",
        animal_df = tested, group_colors = group_colors, animal_cols = animal_cols,
        break_y = FALSE, y_upper_fixed = 100,
        x_expand = 0.85, p_size = 2.25
    )

    patchwork::wrap_plots(p_a, p_b, widths = c(2.18, 0.82)) +
        patchwork::plot_annotation(tag_levels = "A")
}


#' Size distribution of all non-edge axons (unmyelinated + myelinated) per animal
#'
#' Plots smooth per-animal log-KDE distributions averaged by group and decomposed
#' additively into myelinated (solid, bottom) and unmyelinated (light, top)
#' fractions, overlaid with outer total-axon outlines. Dashed vertical lines
#' mark the size-class borders and raw animal-level Welch p-values stand above
#' each class.
#'
#' @param all_axons_dist Output list from `all_axons_distribution()`.
#' @param group_colors Named colours by group (reference first).
#' @return A ggplot object.
all_axons_plot <- function(all_axons_dist, group_colors) {
    bin_w       <- all_axons_dist$bin_um
    x_max       <- all_axons_dist$x_max
    inner_edges <- all_axons_dist$edges

    dens <- all_axons_dist$density_summary |>
        dplyr::mutate(
            group = factor(as.character(.data$group), levels = names(group_colors))
        )

    lo     <- c(0, inner_edges)
    hi     <- c(inner_edges, x_max)
    y_peak <- max(dens$total, na.rm = TRUE)
    y_top  <- if (is.finite(y_peak) && y_peak > 0) y_peak * 1.15 else 1
    idx <- match(as.character(all_axons_dist$class_tests$size_class),
                 open_class_labels(inner_edges))
    labels <- dplyr::mutate(
        all_axons_dist$class_tests,
        x     = ((lo + hi) / 2)[idx],
        y     = y_top,
        label = fmt_p_multiline(.data$p)
    )

    ggplot2::ggplot(dens) +
        ggplot2::geom_vline(xintercept = inner_edges, linetype = "dashed",
                            colour = "#94A3B8", linewidth = 0.35) +
        ggplot2::geom_ribbon(
            ggplot2::aes(x = .data$x, ymin = .data$Myelinated, ymax = .data$total,
                         fill = .data$group, alpha = "Unmyelinated")
        ) +
        ggplot2::geom_ribbon(
            ggplot2::aes(x = .data$x, ymin = 0, ymax = .data$Myelinated,
                         fill = .data$group, alpha = "Myelinated")
        ) +
        ggplot2::geom_line(
            ggplot2::aes(x = .data$x, y = .data$Myelinated, group = .data$group),
            colour = "white", linewidth = 1.15, alpha = 0.85, show.legend = FALSE
        ) +
        ggplot2::geom_line(
            ggplot2::aes(x = .data$x, y = .data$Myelinated, colour = .data$group),
            linewidth = 0.60, show.legend = FALSE
        ) +
        ggplot2::geom_line(
            ggplot2::aes(x = .data$x, y = .data$total, group = .data$group),
            colour = "white", linewidth = 1.85, alpha = 0.92, show.legend = FALSE
        ) +
        ggplot2::geom_line(
            ggplot2::aes(x = .data$x, y = .data$total, colour = .data$group),
            linewidth = 0.95, show.legend = FALSE
        ) +
        ggplot2::geom_text(
            data = labels, ggplot2::aes(.data$x, .data$y, label = .data$label),
            size = 2.25, lineheight = 0.88, colour = "#1E293B", inherit.aes = FALSE
        ) +
        ggplot2::scale_fill_manual(values = group_colors, name = NULL) +
        ggplot2::scale_colour_manual(values = group_colors, guide = "none") +
        ggplot2::scale_alpha_manual(
            values = c(Myelinated = 0.85, Unmyelinated = 0.28),
            name   = NULL,
            breaks = c("Myelinated", "Unmyelinated")
        ) +
        ggplot2::guides(
            fill  = ggplot2::guide_legend(
                order = 1L,
                override.aes = list(alpha = 1, colour = NA)
            ),
            alpha = ggplot2::guide_legend(
                order = 2L,
                override.aes = list(fill = "#475569", colour = NA)
            )
        ) +
        ggplot2::scale_x_continuous(
            limits = c(0, x_max),
            breaks = seq(0, x_max, by = if (x_max > 3) 0.5 else 0.2),
            expand = ggplot2::expansion(mult = 0)
        ) +
        ggplot2::scale_y_continuous(
            limits = c(0, y_top * 1.12),
            expand = ggplot2::expansion(mult = 0)
        ) +
        ggplot2::labs(
            x = "Axon diameter (\u00b5m)",
            y = paste0("All axons (% per ", format(bin_w, trim = TRUE), " \u00b5m, group mean)")
        ) +
        theme_tem(grid = "y") +
        ggplot2::theme(
            legend.position    = "top",
            legend.location    = "plot",
            legend.box         = "horizontal",
            legend.box.spacing = ggplot2::unit(0.18, "cm"),
            legend.spacing.x   = ggplot2::unit(0.35, "cm"),
            legend.key.size    = ggplot2::unit(0.30, "cm"),
            legend.margin      = ggplot2::margin(0, 0, 2, 0)
        )
}
