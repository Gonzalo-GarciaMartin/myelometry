# =============================================================================
# R/plots.R — theme, colours, figure/table savers, and plot builders
# =============================================================================
# Editorial ggplot2 styling and figure/table builders, generalised to the group
# levels and colours in config.yml.
# =============================================================================

#' Base ggplot2 theme for all chapter figures
#'
#' @param base_size Base font size in pt (default 9.5).
#' @param grid Major gridlines to show: `"y"`, `"xy"`, `"x"`, or `"none"`.
#' @return A `ggplot2` theme object.
theme_tem <- function(base_size = 9.5, grid = c("y", "xy", "x", "none")) {
    grid <- match.arg(grid)
    grid_line <- ggplot2::element_line(colour = "#E2E8F0", linewidth = 0.3)
    blank <- ggplot2::element_blank()

    ggplot2::theme_classic(base_size = base_size) +
        ggplot2::theme(
            plot.background    = ggplot2::element_rect(fill = "white", colour = NA),
            panel.background   = ggplot2::element_rect(fill = "white", colour = NA),
            axis.line          = ggplot2::element_line(colour = "#334155", linewidth = 0.45),
            axis.ticks         = ggplot2::element_line(colour = "#475569", linewidth = 0.35),
            axis.text          = ggplot2::element_text(colour = "#334155"),
            axis.title         = ggplot2::element_text(colour = "#1E293B", face = "bold"),
            panel.grid.major.y = if (grid %in% c("y", "xy")) grid_line else blank,
            panel.grid.major.x = if (grid %in% c("x", "xy")) grid_line else blank,
            panel.grid.minor   = blank,
            strip.background   = ggplot2::element_rect(fill = "#F1F5F9", colour = NA),
            strip.text         = ggplot2::element_text(
                colour = "#0F172A", face = "bold", size = ggplot2::rel(0.9),
                margin = ggplot2::margin(3, 5, 3, 5)
            ),
            legend.background  = blank,
            legend.key         = blank,
            legend.title       = ggplot2::element_text(colour = "#1E293B", face = "bold",
                                                       size = ggplot2::rel(0.88)),
            legend.text        = ggplot2::element_text(colour = "#334155",
                                                       size = ggplot2::rel(0.85)),
            plot.tag           = ggplot2::element_text(colour = "#0F172A", face = "bold",
                                                       size = ggplot2::rel(1.15)),
            plot.subtitle      = ggplot2::element_text(colour = "#475569",
                                                       size = ggplot2::rel(0.88)),
            plot.caption       = ggplot2::element_text(colour = "#64748B",
                                                       size = ggplot2::rel(0.82))
        )
}

#' Extract named group colour vector from a config list (reference first)
group_colors_from <- function(config) {
    config$groups$colors[config$groups$levels]
}

#' Mix a hex colour toward another hex colour by fraction `t` in [0, 1]
.mix_hex <- function(hex, target, t) {
    rgb_a <- grDevices::col2rgb(hex)[, 1L]
    rgb_b <- grDevices::col2rgb(target)[, 1L]
    mixed <- rgb_a * (1 - t) + rgb_b * t
    grDevices::rgb(mixed[1L], mixed[2L], mixed[3L], maxColorValue = 255)
}

#' Assign one shade per animal from its group's base colour
#'
#' Hue carries the group, lightness carries the animal (dark -> light in sorted
#' animal order), bounded so the lightest shade stays crisp on white
#' backgrounds. Single-animal groups receive the exact base colour; unknown
#' groups get `"grey60"`.
#'
#' @param ids Character/factor vector of animal IDs.
#' @param groups Character/factor vector of group names matching `ids`.
#' @param palette Named character vector of group colours.
#' @return Named character vector of hex colours, keyed by `animal_id`.
animal_shades <- function(ids, groups, palette) {
    key <- dplyr::distinct(tibble::tibble(id = as.character(ids),
                                          group = as.character(groups)))
    key <- dplyr::arrange(key, id)
    out <- stats::setNames(rep("grey60", nrow(key)), key$id)
    for (g in intersect(names(palette), key$group)) {
        members <- key$id[key$group %in% g]
        base    <- palette[[g]]
        if (length(members) == 1L) {
            out[members] <- unname(base)
        } else {
            darker  <- .mix_hex(base, "#000000", 0.33)
            lighter <- .mix_hex(base, "#FFFFFF", 0.32)
            out[members] <- grDevices::colorRampPalette(
                c(darker, base, lighter)
            )(length(members))
        }
    }
    out
}

#' Save a ggplot figure as both Cairo PDF and 300-dpi PNG
save_fig <- function(plot, stem, height_cm = 7, dir = "output/figures",
                     width_cm = 10) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    ggplot2::ggsave(file.path(dir, paste0(stem, ".pdf")), plot,
                    width = width_cm, height = height_cm, units = "cm",
                    device = grDevices::cairo_pdf)
    if (isTRUE(capabilities("cairo"))) {
        ggplot2::ggsave(file.path(dir, paste0(stem, ".png")), plot,
                        width = width_cm, height = height_cm, units = "cm",
                        dpi = 300, device = grDevices::png, type = "cairo")
    } else {
        ggplot2::ggsave(file.path(dir, paste0(stem, ".png")), plot,
                        width = width_cm, height = height_cm, units = "cm",
                        dpi = 300)
    }
    invisible(plot)
}

#' Save a table as both CSV and XLSX from the same object
save_table <- function(df, stem, dir = "output/results") {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    df <- dplyr::mutate(df, dplyr::across(where(is.factor), as.character))
    readr::write_csv(df, file.path(dir, paste0(stem, ".csv")), na = "")
    writexl::write_xlsx(df, file.path(dir, paste0(stem, ".xlsx")))
    invisible(df)
}

.is_status_column <- function(col, col_name) {
    if (!is.character(col) && !is.factor(col)) {
        return(FALSE)
    }
    vals <- trimws(as.character(col))
    vals <- vals[!is.na(vals) & nzchar(vals)]
    length(vals) > 0L && (identical(col_name, "Result") || all(vals %in% c("PASS", "WARN", "FAIL")))
}

.is_metric_column <- function(col, col_name) {
    if (is.numeric(col)) {
        return(TRUE)
    }
    if (!is.character(col) && !is.factor(col)) {
        return(FALSE)
    }
    if (grepl("^(Animal|Group|Outcome|Check|Detail|Reason|Component|Random|Better|Fit note|Which)|class|quantile",
              col_name, ignore.case = TRUE)) {
        return(FALSE)
    }
    vals <- trimws(as.character(col))
    vals <- vals[!is.na(vals) & nzchar(vals)]
    if (length(vals) == 0L) {
        return(FALSE)
    }
    metric_pat <- paste0(
        "^([+-]|", "\u2212", ")?\\s*(<\\s*)?\\d+(\\.\\d+)?([eE][+-]?\\d+)?",
        "(\\s*(\\[[^\\]]+\\]|\\([^\\)]+\\)|/\\s*\\d+))?$|^\\[[^\\]]+\\]$"
    )
    all(grepl(metric_pat, vals, perl = TRUE))
}

.format_status_badge <- function(x) {
    val <- trimws(as.character(x))
    cls <- dplyr::case_when(
        val == "PASS" ~ "tem-badge tem-badge-pass",
        val == "WARN" ~ "tem-badge tem-badge-warn",
        val == "FAIL" ~ "tem-badge tem-badge-fail",
        TRUE          ~ ""
    )
    ifelse(
        nzchar(cls),
        paste0('<span class="', cls, '">', htmltools::htmlEscape(val), "</span>"),
        htmltools::htmlEscape(val)
    )
}

#' Format a compact HTML table (at most 6 columns)
#'
#' Automatically right-aligns numeric/metric columns, centre-aligns status
#' columns (`PASS`/`WARN`/`FAIL` badges), and keeps text columns left-aligned.
show_table <- function(df, caption = NULL, digits = 3) {
    stopifnot(ncol(df) <= 6)
    col_names <- names(df)
    status_cols <- vapply(seq_along(df), function(i) {
        .is_status_column(df[[i]], col_names[i])
    }, logical(1))
    align_vec <- vapply(seq_along(df), function(i) {
        if (status_cols[i]) {
            "c"
        } else if (.is_metric_column(df[[i]], col_names[i])) {
            "r"
        } else {
            "l"
        }
    }, character(1))

    has_badges <- any(status_cols)
    disp <- df
    if (has_badges) {
        for (i in seq_along(disp)) {
            if (status_cols[i]) {
                disp[[i]] <- .format_status_badge(disp[[i]])
            } else if (is.character(disp[[i]]) || is.factor(disp[[i]])) {
                raw <- as.character(disp[[i]])
                disp[[i]] <- ifelse(is.na(raw), NA_character_, htmltools::htmlEscape(raw))
            }
        }
    }

    knitr::kable(disp, format = "html", caption = caption, digits = digits,
                 align = align_vec, escape = !has_badges) |>
        kableExtra::kable_styling(
            full_width = FALSE,
            bootstrap_options = c("hover"),
            htmltable_class = "table tem-table"
        )
}

# Local helper: mean with SD for SuperPlots
.mean_sd_df <- function(x) {
    x <- x[is.finite(x)]
    n <- length(x)
    m <- if (n > 0L) mean(x) else NA_real_
    s <- if (n > 1L) stats::sd(x) else NA_real_
    tibble::tibble(mean = m, sd_low = m - s, sd_high = m + s)
}

#' SuperPlot: adaptive background layer, animal means, and group mean +/- SD
#'
#' Uses a soft violin plus fine jitter when `nrow(bg) >= 200` (fibres), and
#' larger visible points when `nrow(bg) < 200` (per-image averages).
superplot <- function(values, y, ylab, group_colors,
                      animal_cols = NULL, bg = NULL, bg_y = NULL) {
    if (is.null(animal_cols)) {
        animal_cols <- animal_shades(values$animal_id, values$group, group_colors)
    }
    stats <- values |>
        dplyr::filter(!is.na(group)) |>
        dplyr::group_by(group) |>
        dplyr::summarise(.mean_sd_df(.data[[y]]), .groups = "drop")

    val_dat <- dplyr::filter(values, !is.na(group))
    n_animals <- length(unique(val_dat$animal_id))
    grp_counts <- dplyr::count(val_dat, .data$group)$n
    max_grp_n  <- if (length(grp_counts) > 0L) max(grp_counts, na.rm = TRUE) else 0L
    animal_pos <- if (max_grp_n <= 6L) {
        ggplot2::position_dodge(width = 0.38)
    } else {
        ggplot2::position_jitter(width = 0.16, height = 0, seed = 5L)
    }
    legend_nrow <- if (n_animals <= 4L) {
        1L
    } else if (n_animals <= 8L) {
        2L
    } else {
        as.integer(ceiling(n_animals / 5L))
    }

    p <- ggplot2::ggplot(mapping = ggplot2::aes(x = group))

    if (!is.null(bg)) {
        bg_dat <- dplyr::filter(bg, !is.na(group), is.finite(.data[[bg_y]]))
        if (nrow(bg_dat) >= 200L) {
            p <- p +
                ggplot2::geom_violin(
                    data = bg_dat,
                    ggplot2::aes(y = .data[[bg_y]], fill = group),
                    alpha = 0.13, colour = NA, width = 0.52, trim = TRUE,
                    show.legend = FALSE
                ) +
                ggplot2::geom_point(
                    data = bg_dat,
                    ggplot2::aes(y = .data[[bg_y]], colour = group),
                    position = ggplot2::position_jitter(width = 0.15, height = 0, seed = 3),
                    shape = 16, size = 0.45, alpha = 0.16, show.legend = FALSE
                )
        } else if (nrow(bg_dat) > 0L) {
            p <- p +
                ggplot2::geom_point(
                    data = bg_dat,
                    ggplot2::aes(y = .data[[bg_y]], colour = group),
                    position = ggplot2::position_jitter(width = 0.16, height = 0, seed = 3),
                    shape = 16, size = 1.4, alpha = 0.45, show.legend = FALSE
                )
        }
    }

    p +
        ggplot2::geom_point(
            data = val_dat,
            ggplot2::aes(y = .data[[y]], fill = animal_id, group = animal_id),
            shape = 21, size = 2.6, colour = "#0F172A", stroke = 0.45,
            position = animal_pos
        ) +
        ggplot2::geom_errorbar(
            data = stats, ggplot2::aes(ymin = sd_low, ymax = sd_high),
            width = 0.08, linewidth = 0.55, colour = "#0F172A",
            position = ggplot2::position_nudge(x = 0.30)
        ) +
        ggplot2::geom_point(
            data = stats, ggplot2::aes(y = mean),
            shape = 23, size = 2.7, fill = "#0F172A", colour = "white", stroke = 0.45,
            position = ggplot2::position_nudge(x = 0.30)
        ) +
        ggplot2::scale_colour_manual(values = group_colors, guide = "none") +
        ggplot2::scale_fill_manual(
            values = c(group_colors, animal_cols),
            breaks = levels(factor(val_dat$animal_id)),
            name = "Animal"
        ) +
        ggplot2::guides(
            fill = ggplot2::guide_legend(
                nrow = legend_nrow,
                byrow = TRUE
            )
        ) +
        ggplot2::labs(x = NULL, y = ylab, caption = "Black diamond and bar: group mean \u00b1 SD") +
        theme_tem(grid = "y") +
        ggplot2::theme(
            legend.position = "bottom",
            legend.key.size = ggplot2::unit(0.32, "cm"),
            plot.caption    = ggplot2::element_text(hjust = 0, size = ggplot2::rel(0.76))
        )
}

#' Group mean and SD of an animal-level outcome
#'
#' Computes unweighted mean, SD, and finite animal count per group.
#'
#' @param values Per-animal tibble with `group` and outcome column `y`.
#' @param y Outcome column name.
#' @return Tibble with `group`, `outcome`, `mean`, `sd`, and `n_animals`.
group_mean_sd <- function(values, y) {
    values |>
        dplyr::filter(!is.na(.data$group)) |>
        dplyr::group_by(.data$group) |>
        dplyr::summarise(
            outcome   = y,
            mean      = {
                v <- .data[[y]][is.finite(.data[[y]])]
                if (length(v) > 0L) mean(v) else NA_real_
            },
            sd        = {
                v <- .data[[y]][is.finite(.data[[y]])]
                if (length(v) > 1L) stats::sd(v) else NA_real_
            },
            n_animals = sum(is.finite(.data[[y]])),
            .groups   = "drop"
        )
}

.beyond_x_caption <- function(x, x_max) {
    n_beyond <- sum(x > x_max, na.rm = TRUE)
    if (n_beyond <= 0L) {
        return(NULL)
    }
    paste0(
        n_beyond, " ", if (n_beyond == 1L) "fibre lies" else "fibres lie",
        " beyond x = ", formatC(x_max, digits = 1L, format = "f"),
        " \u00b5m (included in all fits and statistics)"
    )
}

#' Per-animal scatter and fit of `y` against `axon_diam`
#'
#' @param fibres Complete fibres tibble (`animal_id`, `group`, `axon_diam`, `y`).
#' @param animals Animal metadata tibble (`animal_id`, `group`).
#' @param y Name of the response column.
#' @param ylab Y-axis label.
#' @param animal_cols Named animal shades from `animal_shades()`.
#' @param scale Regression scale: `"linear"` (default) or `"log"`.
#' @return A ggplot object.
g_vs_diam_panels <- function(fibres, animals, y, ylab, animal_cols = NULL,
                             scale = c("linear", "log")) {
    scale <- match.arg(scale)
    if (is.null(animal_cols)) {
        stop("Provide `animal_cols` (from animal_shades()).")
    }
    slopes <- fibres |>
        dplyr::group_by(animal_id, group) |>
        dplyr::summarise(
            slope = {
                ok <- is.finite(.data[[y]]) & is.finite(.data$axon_diam) &
                    (scale == "linear" | .data$axon_diam > 0)
                if (sum(ok) < 2L || dplyr::n_distinct(.data$axon_diam[ok]) < 2L) {
                    NA_real_
                } else {
                    x_vec <- if (scale == "log") log(.data$axon_diam[ok]) else .data$axon_diam[ok]
                    co <- stats::coef(stats::lm(.data[[y]][ok] ~ x_vec))
                    if (length(co) >= 2L && is.finite(co[[2L]])) unname(co[[2L]]) else NA_real_
                }
            },
            .groups = "drop"
        )
    med_slope  <- stats::median(slopes$slope, na.rm = TRUE)
    neg_slopes <- is.finite(med_slope) && med_slope < 0
    facet_labels <- stats::setNames(
        paste0(animals$animal_id, "\n(", animals$group, ")"),
        animals$animal_id
    )
    x_max <- x_upper(fibres$axon_diam)
    lines_df <- animal_lines(fibres, y, x_max = x_max, scale = scale)
    clamp_zero <- identical(y, "tongue_frac") ||
        (all(fibres[[y]][is.finite(fibres[[y]])] >= 0) && any(lines_df$y < 0, na.rm = TRUE))
    x_cap <- .beyond_x_caption(fibres$axon_diam, x_max)
    slope_df <- dplyr::filter(slopes, is.finite(.data$slope)) |>
        dplyr::mutate(
            slope_label = if (scale == "log") {
                sprintf("slope %s / ln(\u00b5m)", formatC(.data$slope, digits = 3, format = "f"))
            } else {
                sprintf("paste('slope %s ', '\u00b5m'^-1)", formatC(.data$slope, digits = 3, format = "f"))
            }
        )

    p <- ggplot2::ggplot(fibres, ggplot2::aes(axon_diam, .data[[y]])) +
        ggplot2::geom_point(ggplot2::aes(colour = animal_id),
                            shape = 16, size = 0.65, alpha = 0.38) +
        ggplot2::geom_line(
            data = lines_df,
            ggplot2::aes(x, y, group = animal_id),
            colour = "white", linewidth = 1.6, alpha = 0.9
        ) +
        ggplot2::geom_line(
            data = lines_df,
            ggplot2::aes(x, y, colour = animal_id), linewidth = 0.7
        ) +
        ggplot2::geom_text(
            data = slope_df,
            ggplot2::aes(label = .data$slope_label),
            parse = (scale == "linear"),
            x = Inf,
            y = if (neg_slopes) Inf else -Inf,
            hjust = 1.06,
            vjust = if (neg_slopes) 1.4 else -0.6,
            size = 2.3,
            colour = "#1E293B"
        ) +
        ggplot2::facet_wrap(~ animal_id, nrow = 2,
                            labeller = ggplot2::as_labeller(facet_labels)) +
        ggplot2::scale_colour_manual(values = animal_cols, guide = "none") +
        ggplot2::coord_cartesian(
            xlim = c(0, x_max),
            ylim = if (clamp_zero) c(0, NA) else NULL
        ) +
        ggplot2::labs(x = "Myelinated axon diameter (\u00b5m)", y = ylab, caption = x_cap) +
        theme_tem(grid = "xy") +
        ggplot2::theme(
            strip.text   = ggplot2::element_text(size = ggplot2::rel(0.82)),
            plot.caption = ggplot2::element_text(hjust = 0, size = ggplot2::rel(0.76))
        )

    if (clamp_zero) {
        p <- p + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05)))
    }
    p
}

#' Three-panel inner-tongue figure: thickness (A), size-matched fraction (B), and fraction vs diameter (C)
#'
#' Delegates to `compartment_figure()` with unbroken y-axes (`break_y = FALSE`,
#' `sm_break_y = FALSE`) and zero-clamped scatter (`clamp_zero = TRUE`). When
#' `size_matched_tongue_frac`, `d_ref`, `p_label`, `sm_p_label`, or
#' `scatter_note` are omitted, computes them directly from `per_animal` and
#' `fibres` using base `stats::lm()` and `stats::t.test(..., var.equal = FALSE)`.
#'
#' @param per_animal Per-animal summary tibble (`animal_id`, `group`,
#'   `tongue_thickness`, and optionally `size_matched_tongue_frac`).
#' @param fibres Complete fibres tibble (`animal_id`, `group`, `axon_diam`,
#'   `tongue_thickness`, `tongue_frac`).
#' @param group_colors Named group colours (reference first).
#' @param animal_cols Optional named animal shades from `animal_shades()`.
#' @param p_label Optional comparison bracket label for panel A; computed via
#'   animal-level Welch t-test when `NULL`.
#' @param d_ref Optional reference axon diameter (um) for size-matching and
#'   panel C reference markers; defaults to the median finite `axon_diam` in
#'   `fibres`.
#' @param sm_p_label Optional comparison bracket label for panel B; computed via
#'   animal-level Welch t-test when `NULL`.
#' @param scatter_note Optional character note placed top-left in panel C;
#'   computed from size-matched height and slope Welch p-values when `NULL`.
#' @param scale Regression scale for size-matching, group lines, and slopes:
#'   `"linear"` (default) or `"log"`.
#' @return A patchwork object of three panels (`A | B | C`).
inner_tongue_plot <- function(per_animal, fibres, group_colors, animal_cols = NULL,
                              p_label = NULL, d_ref = NULL, sm_p_label = NULL,
                              scatter_note = NULL, scale = c("linear", "log")) {
    scale <- match.arg(scale)
    animal_df <- dplyr::filter(per_animal, !is.na(.data$group))
    if (is.null(animal_cols)) {
        animal_cols <- animal_shades(animal_df$animal_id, animal_df$group, group_colors)
    }
    if (is.null(d_ref)) {
        d_ref <- stats::median(fibres$axon_diam[is.finite(fibres$axon_diam)], na.rm = TRUE)
    }

    fit_animal_tf <- function(id) {
        sub <- fibres[as.character(fibres$animal_id) == as.character(id), , drop = FALSE]
        ok <- is.finite(sub$tongue_frac) & is.finite(sub$axon_diam) &
            (scale == "linear" | sub$axon_diam > 0)
        if (sum(ok) < 2L || dplyr::n_distinct(sub$axon_diam[ok]) < 2L) {
            return(c(intercept = NA_real_, slope = NA_real_))
        }
        x_vec <- if (scale == "log") log(sub$axon_diam[ok]) else sub$axon_diam[ok]
        co <- stats::coef(stats::lm(sub$tongue_frac[ok] ~ x_vec))
        if (length(co) < 2L || any(!is.finite(co[1:2]))) {
            return(c(intercept = NA_real_, slope = NA_real_))
        }
        c(intercept = unname(co[[1L]]), slope = unname(co[[2L]]))
    }

    need_sm    <- !"size_matched_tongue_frac" %in% names(animal_df)
    need_slope <- is.null(scatter_note)
    if (need_sm || need_slope) {
        tf_fits <- lapply(animal_df$animal_id, fit_animal_tf)
        if (need_sm) {
            x_ref <- if (scale == "log") {
                if (is.finite(d_ref) && d_ref > 0) log(d_ref) else NA_real_
            } else {
                d_ref
            }
            animal_df$size_matched_tongue_frac <- vapply(tf_fits, function(cf) {
                if (!is.finite(x_ref) || any(!is.finite(cf))) NA_real_ else unname(cf[["intercept"]] + cf[["slope"]] * x_ref)
            }, numeric(1))
        }
    }

    welch_p <- function(vals, grp) {
        keep <- is.finite(vals) & !is.na(grp)
        v <- vals[keep]
        g <- droplevels(factor(grp[keep]))
        if (nlevels(g) != 2L || any(table(g) < 2L)) {
            return(NA_real_)
        }
        tryCatch(stats::t.test(v ~ g, var.equal = FALSE)$p.value, error = function(e) NA_real_)
    }
    fmt_p_local <- function(p_val) {
        if (!is.finite(p_val)) {
            "p = NA"
        } else if (p_val < 0.001) {
            "p < 0.001"
        } else {
            paste("p =", formatC(signif(p_val, 3L), digits = 3L, format = "fg", flag = "#"))
        }
    }

    if (is.null(p_label)) {
        p_val <- welch_p(animal_df$tongue_thickness, animal_df$group)
        p_label <- paste0("Welch ", fmt_p_local(p_val), "\nWelch t-test, animal means")
    }
    if (is.null(sm_p_label) || is.null(scatter_note)) {
        sm_p <- welch_p(animal_df$size_matched_tongue_frac, animal_df$group)
    }
    if (is.null(sm_p_label)) {
        sm_p_label <- paste0("Welch ", fmt_p_local(sm_p), "\nWelch t-test, animal values")
    }
    if (is.null(scatter_note)) {
        tf_slopes <- vapply(tf_fits, function(cf) unname(cf[["slope"]]), numeric(1))
        slope_p <- welch_p(tf_slopes, animal_df$group)
        n_grp <- vapply(names(group_colors), function(g) {
            sum(as.character(animal_df$group) == g, na.rm = TRUE)
        }, integer(1))
        scatter_note <- paste0(
            "Lines compared (Welch, animal values, n = ",
            paste(n_grp, collapse = " vs "), "):\n",
            "Height at ", formatC(d_ref, digits = 3L, format = "f"), " \u00b5m: ",
            fmt_p_local(sm_p), "\n",
            "Slope: ", fmt_p_local(slope_p)
        )
    }

    compartment_figure(
        y = "tongue_thickness",
        sm_y = "size_matched_tongue_frac",
        p_label = p_label,
        sm_p_label = sm_p_label,
        ylab = "inner-tongue thickness (\u00b5m)",
        sm_ylab = "size-matched tongue fraction",
        animal_df = animal_df,
        fibre_df = fibres,
        group_colors = group_colors,
        animal_cols = animal_cols,
        d_ref = d_ref,
        scatter_y = "tongue_frac",
        scatter_ylab = "inner-tongue fraction",
        scatter_note = scatter_note,
        scale = scale,
        break_y = FALSE,
        sm_break_y = FALSE,
        clamp_zero = TRUE
    )
}
