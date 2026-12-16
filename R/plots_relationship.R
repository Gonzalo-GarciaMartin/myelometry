# =============================================================================
# R/plots_relationship.R — group lines, x-axis limit, and compartment figures
# =============================================================================
# Needs plots.R (theme_tem, animal_shades) and plots_size.R (broken_y_lower,
# scale_y_broken).
# =============================================================================

# Internal helper: per-animal linear or log-x fits (intercept, slope, lo, hi)
.animal_line_fits <- function(fibres, y, x = "axon_diam", scale = c("linear", "log")) {
    scale <- match.arg(scale)
    empty <- tibble::tibble(
        group     = fibres$group[0],
        animal_id = fibres$animal_id[0],
        intercept = numeric(),
        slope     = numeric(),
        lo        = numeric(),
        hi        = numeric()
    )
    data <- fibres[!is.na(fibres$group) &
                       is.finite(fibres[[x]]) & is.finite(fibres[[y]]) &
                       (scale == "linear" | fibres[[x]] > 0), ]
    if (nrow(data) == 0L) {
        return(empty)
    }
    fits <- data |>
        dplyr::group_by(.data$group, .data$animal_id) |>
        dplyr::filter(dplyr::n() >= 2L, dplyr::n_distinct(.data[[x]]) >= 2L) |>
        dplyr::summarise(
            intercept = {
                x_vec <- if (scale == "log") log(.data[[x]]) else .data[[x]]
                co <- stats::coef(stats::lm(.data[[y]] ~ x_vec))
                if (length(co) >= 1L && is.finite(co[[1L]])) unname(co[[1L]]) else NA_real_
            },
            slope = {
                x_vec <- if (scale == "log") log(.data[[x]]) else .data[[x]]
                co <- stats::coef(stats::lm(.data[[y]] ~ x_vec))
                if (length(co) >= 2L && is.finite(co[[2L]])) unname(co[[2L]]) else NA_real_
            },
            lo = min(.data[[x]]),
            hi = max(.data[[x]]),
            .groups = "drop"
        )
    dplyr::filter(fits, is.finite(.data$intercept), is.finite(.data$slope))
}

# Internal helper: shuffle fibres without mutating global RNG state
.shuffle_fibres <- function(fibre_df, seed = 14L) {
    local({
        had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
        on.exit({
            if (had_seed) {
                assign(".Random.seed", old_seed, envir = .GlobalEnv)
            } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
                rm(".Random.seed", envir = .GlobalEnv)
            }
        }, add = TRUE)
        set.seed(seed)
        dplyr::filter(fibre_df, !is.na(.data$group)) |>
            dplyr::slice_sample(prop = 1)
    })
}

#' Group lines as the mean of the animals' own fits
#'
#' Fits `lm(y ~ x)` (when `scale = "linear"`) or `lm(y ~ log(x))` (when
#' `scale = "log"`) to each animal (the fit of `animal_slopes()` and
#' `size_matched_value()`). For each group with at least two animals, computes
#' `mean(intercept) + mean(slope) * x_eval` across all animals in the group and
#' draws that line over a grid of `x` spanning the x-range covered by at least
#' two animals. Every animal weighs the same, whatever its number of fibres.
#'
#' @param fibres Tibble of complete fibres with `animal_id` and `group`.
#' @param y Name of the response column.
#' @param x Name of the predictor column.
#' @param grid_n Number of grid points per group.
#' @param scale Regression scale: `"linear"` (default) or `"log"`.
#' @return Tibble with `group`, `x`, `y`, `n_animals`.
group_lines <- function(fibres, y, x = "axon_diam", grid_n = 200,
                        scale = c("linear", "log")) {
    scale <- match.arg(scale)
    empty <- tibble::tibble(group = fibres$group[0], x = numeric(), y = numeric(),
                            n_animals = integer())
    fits <- .animal_line_fits(fibres, y, x = x, scale = scale)
    if (nrow(fits) == 0L) {
        return(empty)
    }
    out <- lapply(split(fits, fits$group, drop = TRUE), function(f) {
        if (nrow(f) < 2L) {
            return(NULL)
        }
        mean_int <- mean(f$intercept)
        mean_slp <- mean(f$slope)
        grid <- seq(min(f$lo), max(f$hi), length.out = grid_n)
        grid_eval <- if (scale == "log") log(grid) else grid
        # Tolerance so an animal's own extremes are not lost to rounding.
        tol <- sqrt(.Machine$double.eps) * max(1, abs(max(f$hi)))
        n_animals <- vapply(
            grid,
            function(g) sum(f$lo - tol <= g & g <= f$hi + tol),
            integer(1)
        )
        tibble::tibble(
            group = f$group[1],
            x = grid,
            y = mean_int + mean_slp * grid_eval,
            n_animals = n_animals
        )
    })
    out <- dplyr::bind_rows(out)
    if (nrow(out) == 0L) {
        return(empty)
    }
    dplyr::filter(out, .data$n_animals >= 2L)
}

#' Group-level reference points at `d_ref` from unweighted animal fits
#'
#' Computes each group's mean of within-animal linear (`y ~ x`) or log
#' (`y ~ log(x)`) predictions evaluated at `d_ref`, matching the unweighted
#' animal averaging used by `group_lines()`. Groups with fewer than two valid
#' animals are omitted.
#'
#' @param fibres Tibble of complete fibres with `animal_id` and `group`.
#' @param y Name of the response column.
#' @param d_ref Numeric scalar reference x value.
#' @param x Name of the predictor column (default `"axon_diam"`).
#' @param scale Regression scale: `"linear"` (default) or `"log"`.
#' @return Tibble with `group`, `x`, `y`.
group_ref_points <- function(fibres, y, d_ref, x = "axon_diam",
                             scale = c("linear", "log")) {
    scale <- match.arg(scale)
    empty <- tibble::tibble(group = fibres$group[0], x = numeric(), y = numeric())
    if (!is.numeric(d_ref) || length(d_ref) != 1L || !is.finite(d_ref)) {
        return(empty)
    }
    if (scale == "log" && d_ref <= 0) {
        return(empty)
    }
    fits <- .animal_line_fits(fibres, y, x = x, scale = scale)
    if (nrow(fits) == 0L) {
        return(empty)
    }
    x_eval <- if (scale == "log") log(d_ref) else d_ref
    out <- lapply(split(fits, fits$group, drop = TRUE), function(f) {
        if (nrow(f) < 2L) {
            return(NULL)
        }
        tibble::tibble(
            group = f$group[1],
            x     = d_ref,
            y     = mean(f$intercept) + mean(f$slope) * x_eval
        )
    })
    out <- dplyr::bind_rows(out)
    if (nrow(out) == 0L) {
        return(empty)
    }
    out
}

#' Upper limit of the x axis: a high percentile of x, rounded up
#'
#' @param x Numeric values (all fibres).
#' @param prob Percentile (default 0.99).
#' @param step Rounding step, rounded up (default 0.1).
#' @return A single number.
x_upper <- function(x, prob = 0.99, step = 0.1) {
    q <- stats::quantile(x, prob, na.rm = TRUE, names = FALSE)
    # Remove floating-point noise so an exact multiple of `step` stays put.
    ceiling(round(q / step, 8)) * step
}

#' One fit per animal, drawn over the animal's observed range, cut at `x_max`
#'
#' @param fibres Tibble of complete fibres with `animal_id`, `group`, `x`, `y`.
#' @param y Name of the response column.
#' @param x Name of the predictor column (default `"axon_diam"`).
#' @param x_max Upper x limit (default `Inf`).
#' @param scale Regression scale: `"linear"` (default) or `"log"`.
#' @return Tibble with `animal_id`, `group`, `x`, `y`.
animal_lines <- function(fibres, y, x = "axon_diam", x_max = Inf,
                         scale = c("linear", "log")) {
    scale <- match.arg(scale)
    fibres |>
        dplyr::filter(
            is.finite(.data[[x]]),
            is.finite(.data[[y]]),
            scale == "linear" | .data[[x]] > 0
        ) |>
        dplyr::group_by(.data$animal_id, .data$group) |>
        dplyr::filter(dplyr::n_distinct(.data[[x]]) >= 2L) |>
        dplyr::reframe({
            lo  <- min(.data[[x]])
            hi  <- min(max(.data[[x]]), x_max)
            xs  <- if (scale == "log") seq(lo, hi, length.out = 60L) else c(lo, hi)
            x_v <- if (scale == "log") log(.data[[x]]) else .data[[x]]
            fit <- stats::lm(.data[[y]] ~ x_v)
            cf  <- unname(stats::coef(fit))
            x_p <- if (scale == "log") log(xs) else xs
            tibble::tibble(x = xs, y = cf[1L] + cf[2L] * x_p)
        })
}


#' Single-panel group bar chart with animal means and Welch p-value bracket
#'
#' Shows touching group bars (mean +/- SD of animal values), ringed per-animal
#' dots, a right-hand `Group` legend above an `Animal` shade sub-legend, and
#' an animal-level Welch p-value bracket. Uses `scale_y_broken()` when the bars
#' do not start near zero, or a zero reference line when any animal value or
#' `mean - sd` is negative.
#'
#' @param y Outcome column name in `animal_df`.
#' @param p_label Label placed above the comparison bracket.
#' @param ylab Outcome name for the y-axis label (`"Mean <ylab> (± SD)"`).
#' @param animal_df Per-animal tibble (`animal_id`, `group`, and `y`).
#' @param group_colors Named group colours (reference first).
#' @param animal_cols Optional named animal shades from `animal_shades()`.
#' @param break_y Whether to break the y-axis when bars start far above zero
#'   (default `TRUE`).
#' @param y_upper_fixed Optional fixed top reference limit (e.g. `100` for
#'   percentages) used when `break_y = FALSE`.
#' @param x_expand Horizontal expansion padding added on each side of the two
#'   group bars (default `0.75`).
#' @param p_size Text size for the comparison label above the bracket (default
#'   `2.5`).
#' @param show_legend Logical; whether to display the `Group` and `Animal`
#'   legends on the right (default `TRUE`).
#' @return A ggplot object.
group_bar_panel <- function(y, p_label, ylab,
                            animal_df, group_colors, animal_cols = NULL,
                            break_y = TRUE, y_upper_fixed = NULL,
                            x_expand = 0.75, p_size = 2.5,
                            show_legend = TRUE) {
    summary <- group_mean_sd(animal_df, y)
    if (is.null(animal_cols)) {
        animal_cols <- animal_shades(animal_df$animal_id, animal_df$group, group_colors)
    }

    animal_key <- dplyr::distinct(animal_df, .data$animal_id, .data$group) |>
        dplyr::mutate(
            .grp_ord = match(as.character(.data$group), names(group_colors)),
            .id_chr  = as.character(.data$animal_id)
        ) |>
        dplyr::arrange(.data$.grp_ord, .data$.id_chr)
    animal_breaks <- animal_key$.id_chr
    animal_ncol   <- if (length(animal_breaks) > 4L) 2L else 1L

    data_hi  <- max(animal_df[[y]], summary$mean + summary$sd, na.rm = TRUE)
    raw_vals <- c(animal_df[[y]], summary$mean - summary$sd)
    raw_min  <- min(raw_vals, na.rm = TRUE)

    if (isTRUE(break_y)) {
        lower_est <- broken_y_lower(raw_vals, upper = data_hi)
        span_raw  <- data_hi - lower_est
        vis_span  <- if (is.finite(span_raw) && span_raw > 0) span_raw else 0.05
        y_bracket <- data_hi + 0.11 * vis_span
        y_upper   <- y_bracket + 0.38 * vis_span
        y_text_y  <- y_bracket + 0.08 * vis_span
        lower     <- broken_y_lower(raw_vals, upper = y_upper)
        x_break_a <- 1 - x_expand
        has_neg   <- lower == 0 && is.finite(raw_min) && raw_min < 0
        y_scale_layers <- if (has_neg) {
            list(
                ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0)),
                ggplot2::coord_cartesian(ylim = c(raw_min * 1.08, y_upper), clip = "off")
            )
        } else {
            scale_y_broken(lower = lower, upper = y_upper, x_break = x_break_a, dx = 0.06)
        }
        err_df <- dplyr::mutate(
            summary,
            ymin = .data$mean - .data$sd,
            ymax = .data$mean + .data$sd
        )
    } else {
        span_base <- if (!is.null(y_upper_fixed)) max(y_upper_fixed, data_hi, na.rm = TRUE) else data_hi
        vis_span  <- if (is.finite(span_base) && span_base > 0) span_base else 0.05
        y_bracket <- data_hi + 0.08 * vis_span
        y_upper   <- if (!is.null(y_upper_fixed)) {
            max(y_upper_fixed, y_bracket + 0.24 * vis_span)
        } else {
            y_bracket + 0.38 * vis_span
        }
        y_text_y <- y_bracket + 0.03 * y_upper
        has_neg  <- is.null(y_upper_fixed) && is.finite(raw_min) && raw_min < 0
        y_scale_layers <- if (!is.null(y_upper_fixed)) {
            list(
                ggplot2::scale_y_continuous(
                    limits = c(0, y_upper),
                    breaks = seq(0, y_upper_fixed, by = y_upper_fixed / 4),
                    expand = ggplot2::expansion(mult = 0)
                ),
                ggplot2::coord_cartesian(clip = "off")
            )
        } else if (has_neg) {
            list(
                ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0)),
                ggplot2::coord_cartesian(ylim = c(raw_min * 1.08, y_upper), clip = "off")
            )
        } else {
            list(
                ggplot2::scale_y_continuous(
                    limits = c(0, y_upper),
                    expand = ggplot2::expansion(mult = 0)
                ),
                ggplot2::coord_cartesian(clip = "off")
            )
        }
        err_df <- if (!is.null(y_upper_fixed)) {
            dplyr::mutate(
                summary,
                ymin = pmax(.data$mean - .data$sd, 0),
                ymax = pmin(.data$mean + .data$sd, y_upper_fixed)
            )
        } else {
            dplyr::mutate(
                summary,
                ymin = .data$mean - .data$sd,
                ymax = .data$mean + .data$sd
            )
        }
    }

    panel <- ggplot2::ggplot(summary, ggplot2::aes(group, mean))
    if (has_neg) {
        panel <- panel +
            ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                                colour = "#94A3B8", linewidth = 0.35)
    }
    col_show_legend <- if (isTRUE(show_legend)) c(fill = FALSE, colour = TRUE) else FALSE
    pt_show_legend  <- if (isTRUE(show_legend)) NA else FALSE

    p_out <- panel +
        ggplot2::geom_col(ggplot2::aes(fill = group, colour = group),
                          width = 1.0, alpha = 0.28, linewidth = 0.45,
                          show.legend = col_show_legend) +
        ggplot2::geom_errorbar(data = err_df,
                               ggplot2::aes(ymin = ymin, ymax = ymax),
                               width = 0.12, linewidth = 0.48, colour = "#0F172A") +
        ggplot2::geom_point(
            data = animal_df, ggplot2::aes(y = .data[[y]], fill = animal_id),
            shape = 21, size = 2.6, colour = "#0F172A", stroke = 0.48,
            position = ggplot2::position_jitter(width = 0.14, height = 0, seed = 5),
            show.legend = pt_show_legend
        ) +
        ggplot2::annotate("segment", x = 1, xend = 2, y = y_bracket, yend = y_bracket,
                          linewidth = 0.35, colour = "#0F172A") +
        ggplot2::annotate("text", x = 1.5, y = y_text_y,
                          vjust = 0, size = p_size, lineheight = 0.95,
                          colour = "#0F172A", label = p_label) +
        ggplot2::scale_colour_manual(
            values = group_colors,
            breaks = names(group_colors),
            name   = "Group",
            drop   = FALSE,
            guide  = if (isTRUE(show_legend)) "legend" else "none"
        ) +
        ggplot2::scale_fill_manual(
            values = c(group_colors, animal_cols),
            breaks = animal_breaks,
            name   = "Animal",
            guide  = if (isTRUE(show_legend)) "legend" else "none"
        ) +
        ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = x_expand)) +
        y_scale_layers +
        ggplot2::labs(
            x = NULL,
            y = {
                base_ylab <- paste0("Mean ", ylab)
                full_ylab <- paste0(base_ylab, " (\u00b1 SD)")
                if (nchar(full_ylab) > 26L) {
                    wrapped <- if (nchar(base_ylab) > 26L) stringr::str_wrap(base_ylab, width = 24L) else base_ylab
                    paste0(wrapped, "\n(\u00b1 SD)")
                } else {
                    full_ylab
                }
            }
        ) +
        theme_tem(grid = "y") +
        ggplot2::theme(
            legend.position    = if (isTRUE(show_legend)) "right" else "none",
            legend.box         = "vertical",
            legend.box.just    = "left",
            legend.spacing.y   = ggplot2::unit(0.18, "cm"),
            legend.key.size    = ggplot2::unit(0.28, "cm"),
            legend.title       = ggplot2::element_text(size = ggplot2::rel(0.84), face = "bold"),
            legend.text        = ggplot2::element_text(size = ggplot2::rel(0.80)),
            legend.margin      = ggplot2::margin(0, 4, 0, 0),
            legend.box.spacing = ggplot2::unit(0.18, "cm"),
            axis.text.x        = ggplot2::element_blank(),
            axis.ticks.x       = ggplot2::element_blank()
        )
    if (isTRUE(show_legend)) {
        p_out <- p_out +
            ggplot2::guides(
                colour = ggplot2::guide_legend(
                    order = 1L, ncol = 1L,
                    override.aes = list(fill = unname(group_colors), alpha = 0.28)
                ),
                fill = ggplot2::guide_legend(
                    order = 2L, ncol = animal_ncol, byrow = FALSE
                )
            )
    }
    p_out
}


#' Three-panel compartment figure: unadjusted bar (A), size-matched bar (B), and scatter + group lines (C)
#'
#' Combines an unadjusted animal-level bar chart (`panel_a`, legend suppressed),
#' a size-matched animal-level bar chart at `d_ref` (`panel_b`, carrying the
#' single shared `Group` + `Animal` legend), and a fibre-level scatter plot
#' against axon diameter (`panel_c`) with unweighted group fit lines, a dashed
#' vertical reference line at `d_ref`, and white-bordered diamond markers from
#' `group_ref_points()`.
#'
#' @param y Unadjusted outcome column name in `animal_df` for panel A.
#' @param sm_y Size-matched outcome column name in `animal_df` for panel B.
#' @param p_label Comparison bracket label for panel A.
#' @param sm_p_label Comparison bracket label for panel B.
#' @param ylab Outcome name for panel A y-axis (`"Mean <ylab> (± SD)"`).
#' @param sm_ylab Outcome name for panel B y-axis (`"Mean <sm_ylab> (± SD)"`).
#' @param animal_df Per-animal tibble (`animal_id`, `group`, `y`, `sm_y`).
#' @param fibre_df Complete fibres tibble (`animal_id`, `group`, `axon_diam`, `scatter_y`).
#' @param group_colors Named group colours (reference first).
#' @param animal_cols Optional named animal shades from `animal_shades()`.
#' @param d_ref Numeric scalar reference axon diameter (um).
#' @param scatter_y Fibre-level y column for panel C (defaults to `y`).
#' @param scatter_ylab Y-axis label for panel C (defaults to `ylab`).
#' @param scatter_note Optional character note placed top-left in panel C.
#' @param scale Regression scale for `group_lines()` and `group_ref_points()`:
#'   `"linear"` (default) or `"log"`.
#' @param break_y Whether panel A uses `scale_y_broken()` (default `TRUE`).
#' @param sm_break_y Whether panel B uses `scale_y_broken()` (defaults to `break_y`).
#' @param clamp_zero Clamp panel C y-axis at 0 with zero bottom padding?
#' @param widths Relative patchwork panel widths `c(panel_a, panel_b, panel_c)`
#'   (default `c(0.95, 0.95, 2.05)`).
#' @param bar_x_expand Horizontal padding passed to `group_bar_panel()` as
#'   `x_expand` (default `0.75`).
#' @param bar_p_size Text size passed to `group_bar_panel()` as `p_size`
#'   (default `2.15`).
#' @return A patchwork object of three panels (`A | B | C`).
compartment_figure <- function(y, sm_y, p_label, sm_p_label, ylab, sm_ylab,
                               animal_df, fibre_df, group_colors,
                               animal_cols = NULL, d_ref,
                               scatter_y = y, scatter_ylab = ylab,
                               scatter_note = NULL,
                               scale = c("linear", "log"),
                               break_y = TRUE, sm_break_y = break_y,
                               clamp_zero = FALSE,
                               widths = c(0.95, 0.95, 2.05),
                               bar_x_expand = 0.75,
                               bar_p_size = 2.15) {
    scale <- match.arg(scale)
    if (is.null(animal_cols)) {
        animal_cols <- animal_shades(animal_df$animal_id, animal_df$group, group_colors)
    }

    grp_names <- names(group_colors)
    n_animal_vec <- vapply(grp_names, function(g) {
        sum(as.character(animal_df$group) == g, na.rm = TRUE)
    }, integer(1))
    legend_labels <- paste0(grp_names, " (n = ", n_animal_vec, " animals)")

    panel_a <- group_bar_panel(
        y = y, p_label = p_label, ylab = ylab,
        animal_df = animal_df, group_colors = group_colors,
        animal_cols = animal_cols, break_y = break_y,
        show_legend = FALSE, x_expand = bar_x_expand, p_size = bar_p_size
    )
    panel_b <- group_bar_panel(
        y = sm_y, p_label = sm_p_label, ylab = sm_ylab,
        animal_df = animal_df, group_colors = group_colors,
        animal_cols = animal_cols, break_y = sm_break_y,
        show_legend = TRUE, x_expand = bar_x_expand, p_size = bar_p_size
    )

    fibres_shuffled <- .shuffle_fibres(fibre_df, seed = 14L)
    scatter_ylab_cap <- paste0(
        toupper(substr(scatter_ylab, 1L, 1L)),
        substr(scatter_ylab, 2L, nchar(scatter_ylab))
    )
    x_max   <- x_upper(fibre_df$axon_diam)
    x_cap   <- .beyond_x_caption(fibre_df$axon_diam, x_max)
    if (!is.null(x_cap)) {
        x_cap <- sub(" \\(", "\n(", x_cap)
    }
    gl_df   <- dplyr::filter(group_lines(fibre_df, scatter_y, scale = scale), x <= x_max)
    ref_pts <- group_ref_points(fibre_df, scatter_y, d_ref = d_ref, scale = scale)

    panel_c <- ggplot2::ggplot(
        fibres_shuffled,
        ggplot2::aes(.data$axon_diam, .data[[scatter_y]])
    ) +
        ggplot2::geom_point(
            ggplot2::aes(colour = .data$group),
            shape = 16, size = 1.4, alpha = 0.28
        )

    if (is.numeric(d_ref) && length(d_ref) == 1L && is.finite(d_ref)) {
        panel_c <- panel_c +
            ggplot2::geom_vline(
                xintercept = d_ref, linetype = "dashed",
                colour = "#475569", linewidth = 0.45
            )
    }

    panel_c <- panel_c +
        ggplot2::geom_line(
            data = gl_df,
            ggplot2::aes(.data$x, .data$y, group = .data$group),
            colour = "white", linewidth = 2.4, alpha = 0.92,
            inherit.aes = FALSE, show.legend = FALSE
        ) +
        ggplot2::geom_line(
            data = gl_df,
            ggplot2::aes(.data$x, .data$y, colour = .data$group),
            linewidth = 1.2
        ) +
        ggplot2::geom_point(
            data = ref_pts,
            ggplot2::aes(.data$x, .data$y, fill = .data$group),
            shape = 23, size = 2.7, colour = "white", stroke = 0.72,
            inherit.aes = FALSE, show.legend = FALSE
        ) +
        ggplot2::coord_cartesian(
            xlim = c(0, x_max),
            ylim = if (isTRUE(clamp_zero)) c(0, NA) else NULL
        ) +
        ggplot2::scale_colour_manual(
            values = group_colors,
            breaks = grp_names,
            labels = legend_labels,
            name = NULL
        ) +
        ggplot2::scale_fill_manual(values = group_colors, guide = "none") +
        ggplot2::guides(colour = ggplot2::guide_legend(
            override.aes = list(alpha = 1, linewidth = 1.2, size = 1.6)
        )) +
        ggplot2::labs(
            x = "Myelinated axon diameter (\u00b5m)",
            y = scatter_ylab_cap,
            caption = x_cap
        ) +
        theme_tem(grid = "xy") +
        ggplot2::theme(
            legend.position       = "top",
            legend.location       = "plot",
            legend.key.size       = ggplot2::unit(0.28, "cm"),
            legend.text           = ggplot2::element_text(size = ggplot2::rel(0.78)),
            legend.margin         = ggplot2::margin(0, 0, 2, 0),
            plot.caption.position = "plot",
            plot.caption          = ggplot2::element_text(hjust = 0, size = ggplot2::rel(0.76), lineheight = 1.05)
        )

    y_expand_top <- if (!is.null(scatter_note)) 0.24 else 0.05
    if (isTRUE(clamp_zero) || !is.null(scatter_note)) {
        panel_c <- panel_c +
            ggplot2::scale_y_continuous(
                expand = ggplot2::expansion(
                    mult = c(if (isTRUE(clamp_zero)) 0 else 0.05, y_expand_top)
                )
            )
    }
    if (!is.null(scatter_note)) {
        panel_c <- panel_c +
            ggplot2::annotate(
                "label", x = 0, y = Inf,
                hjust = 0, vjust = 1, size = 2.15, lineheight = 1.0,
                label = scatter_note, fill = scales::alpha("#FFFFFF", 0.92),
                colour = "#0F172A", linewidth = 0.2,
                label.padding = ggplot2::unit(0.20, "lines")
            )
    }

    patchwork::wrap_plots(panel_a, panel_b, panel_c, nrow = 1L, widths = widths) +
        patchwork::plot_annotation(tag_levels = "A")
}
