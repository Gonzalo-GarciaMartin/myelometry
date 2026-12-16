# =============================================================================
# R/report_ui.R — HTML UI components for the companion analysis report
# =============================================================================
# Builds the Swiss run datasheet header, unified 4-cell readout matrix,
# configuration / sessionInfo accordion, and footer using htmltools (zero
# external network requests). Every value is read dynamically from `res`.
# =============================================================================

.fmt_signed <- function(x, digits = 3L) {
    if (length(x) != 1L || !is.finite(x)) {
        return("NA")
    }
    rounded <- round(x, digits)
    val <- formatC(abs(rounded), digits = digits, format = "f")
    if (rounded > 0) {
        paste0("+", val)
    } else if (rounded < 0) {
        paste0("\u2212", val)
    } else {
        val
    }
}

.fmt_ci_compact <- function(lo, hi, digits = 3L) {
    if (length(lo) != 1L || length(hi) != 1L || !is.finite(lo) || !is.finite(hi)) {
        return("95% CI NA")
    }
    f <- function(v) {
        r <- round(v, digits)
        s <- formatC(abs(r), digits = digits, format = "f")
        if (r < 0) paste0("\u2212", s) else s
    }
    paste0("95% CI [", f(lo), ", ", f(hi), "]")
}

.safe_p_label <- function(p, adjusted = FALSE) {
    if (length(p) != 1L || !is.finite(p)) {
        return(if (adjusted) "Holm p = NA" else "p = NA")
    }
    txt <- p_text(p)
    if (adjusted) paste("Holm", txt) else txt
}


.resolve_report_icon_path <- function(icon_path = NULL) {
    if (!is.null(icon_path)) {
        if (length(icon_path) == 1L && is.character(icon_path) && nzchar(icon_path) && file.exists(icon_path)) {
            return(icon_path)
        }
        return(NULL)
    }
    default_path <- file.path("assets", "icon.svg")
    if (file.exists(default_path)) {
        return(default_path)
    }
    NULL
}


#' Encode the repository SVG icon as a self-contained data URI
#'
#' Reads `assets/icon.svg` and returns an RFC-encoded `data:image/svg+xml` URI
#' usable offline in both `<link rel="icon">` and `<img>` elements.
#'
#' @param icon_path Optional path to an SVG file; defaults to `assets/icon.svg`.
#' @return Character scalar data URI, or `NULL` if the icon file is not found.
report_icon_uri <- function(icon_path = NULL) {
    resolved <- .resolve_report_icon_path(icon_path)
    if (is.null(resolved)) {
        return(NULL)
    }
    lines <- readLines(resolved, warn = FALSE, encoding = "UTF-8")
    svg_min <- gsub(">\\s+<", "><", trimws(paste(lines, collapse = " ")))
    if (!nzchar(svg_min)) {
        return(NULL)
    }
    paste0("data:image/svg+xml;charset=utf-8,", utils::URLencode(svg_min, reserved = TRUE))
}


#' HTML head dependency for the self-contained SVG favicon
#'
#' Returns an `htmltools::htmlDependency` whose `head` entry is hoisted into
#' `<head>` by `rmarkdown::html_document` without external files or network calls.
#'
#' @param icon_path Optional path to an SVG file; defaults to `assets/icon.svg`.
#' @return An `htmltools::htmlDependency` object, or `NULL` if the icon is absent.
report_favicon <- function(icon_path = NULL) {
    uri <- report_icon_uri(icon_path)
    if (is.null(uri)) {
        return(NULL)
    }
    htmltools::htmlDependency(
        name = "tem-favicon",
        version = "1.0.0",
        src = c(href = ""),
        head = sprintf('<link rel="icon" type="image/svg+xml" href="%s">', uri)
    )
}


#' Run datasheet header for the rendered HTML report
#'
#' Reads cohort counts, groups, colours, data path, and active modules directly
#' from `res` so no sample values are ever hardcoded.
#'
#' @param res Results list returned by `run_analysis()`.
#' @param title Report heading text.
#' @param subtitle Report subtitle text.
#' @param run_date Character run date (default today in ISO format).
#' @param icon_path Optional path to the SVG mark displayed in the header; defaults to `assets/icon.svg`.
#' @return An `htmltools::tags$header` object.
report_hero <- function(
    res,
    title = "Myelination analysis in transmission electron micrographs",
    subtitle = "From curated segmentation to statistical analysis in R",
    run_date = format(Sys.Date(), "%Y-%m-%d"),
    icon_path = NULL
) {
    n_animals <- nrow(res$animals)
    n_images  <- nrow(res$images$per_image)
    n_fibres  <- nrow(res$fibres)
    ref_grp   <- res$groups$reference
    other_grp <- res$groups$other
    n_ref     <- unname(res$groups$n_per_group[[ref_grp]])
    n_other   <- unname(res$groups$n_per_group[[other_grp]])
    data_dir  <- res$config$data_dir

    cols <- res$groups$colors
    ref_col <- if (is.character(cols) && ref_grp %in% names(cols)) {
        unname(cols[[ref_grp]])
    } else {
        "#006475"
    }
    other_col <- if (is.character(cols) && other_grp %in% names(cols)) {
        unname(cols[[other_grp]])
    } else {
        "#898928"
    }

    mods <- c(
        if (isTRUE(res$flags$has_inner)) "Compact myelin & tongue",
        if (isTRUE(res$flags$has_unmy)) "Unmyelinated & curve"
    )

    spec_rows <- list(
        htmltools::tags$tr(
            htmltools::tags$th("Groups"),
            htmltools::tags$td(
                htmltools::tags$span(
                    class = "tem-group-swatches",
                    `aria-hidden` = "true",
                    htmltools::tags$span(
                        class = "tem-chip-dot is-ref",
                        style = paste0("background:", ref_col, ";")
                    ),
                    htmltools::tags$span(
                        class = "tem-chip-dot is-other",
                        style = paste0("background:", other_col, ";")
                    )
                ),
                paste0(ref_grp, " (", n_ref, ") vs ", other_grp, " (", n_other, ")")
            )
        ),
        htmltools::tags$tr(
            htmltools::tags$th("Cohort"),
            htmltools::tags$td(
                paste0(
                    n_animals, " animals \u00b7 ",
                    n_images, " images \u00b7 ",
                    format(n_fibres, big.mark = ",", trim = TRUE), " complete fibres"
                )
            )
        ),
        htmltools::tags$tr(
            htmltools::tags$th("Source"),
            htmltools::tags$td(htmltools::tags$code(data_dir))
        )
    )

    if (length(mods) > 0L) {
        spec_rows <- c(spec_rows, list(htmltools::tags$tr(
            htmltools::tags$th("Modules"),
            htmltools::tags$td(paste(mods, collapse = " \u00b7 "))
        )))
    }

    spec_rows <- c(spec_rows, list(htmltools::tags$tr(
        htmltools::tags$th("Run date"),
        htmltools::tags$td(htmltools::tags$code(run_date))
    )))

    icon_uri <- report_icon_uri(icon_path)
    hero_icon <- if (!is.null(icon_uri)) {
        htmltools::tags$img(
            class = "tem-hero-icon",
            src = icon_uri,
            alt = "",
            `aria-hidden` = "true",
            width = "44",
            height = "44"
        )
    }

    htmltools::tags$header(
        class = "tem-hero",
        htmltools::tags$div(
            class = "tem-hero-grid",
            htmltools::tags$div(
                class = "tem-hero-lead",
                hero_icon,
                htmltools::tags$div(
                    class = "tem-hero-heading",
                    htmltools::tags$div(class = "tem-hero-eyebrow", "TEM // Myelination workflow"),
                    htmltools::tags$h1(class = "tem-hero-title toc-ignore", title),
                    htmltools::tags$p(class = "tem-hero-subtitle", subtitle)
                )
            ),
            htmltools::tags$table(
                class = "tem-spec-kv",
                `aria-label` = "Run specification",
                htmltools::tags$tbody(spec_rows)
            )
        )
    )
}


#' Unified four-cell readout matrix summarising design, outcomes, and QC
#'
#' When `inner_area_um2` is absent (`has_inner = FALSE`), cell 3 degrades
#' gracefully to the size-matched axon g-ratio without emitting any compact-myelin
#' text.
#'
#' @param res Results list returned by `run_analysis()`.
#' @return An `htmltools::tags$section` object.
report_kpi_strip <- function(res) {
    ref_grp   <- res$groups$reference
    other_grp <- res$groups$other
    n_ref     <- unname(res$groups$n_per_group[[ref_grp]])
    n_other   <- unname(res$groups$n_per_group[[other_grp]])
    n_images  <- nrow(res$images$per_image)
    n_fibres  <- nrow(res$fibres)

    gt_main <- res$tests$main
    primary <- dplyr::filter(gt_main, .data$key == "axon_g")
    sm_row  <- dplyr::filter(gt_main, .data$key == "size_matched_g")

    has_inner <- isTRUE(res$flags$has_inner)
    d_ref_str <- if (length(res$animal$d_ref) == 1L && is.finite(res$animal$d_ref)) {
        formatC(res$animal$d_ref, digits = 3L, format = "f")
    } else {
        "NA"
    }

    p_label_for <- function(row) {
        if (nrow(row) == 0L) {
            return("p = NA")
        }
        if ("p_holm" %in% names(row) && is.finite(row$p_holm[1L])) {
            .safe_p_label(row$p_holm[1L], adjusted = TRUE)
        } else {
            .safe_p_label(row$p[1L], adjusted = FALSE)
        }
    }

    size_matched_span <- function(row) {
        htmltools::tags$span(
            paste0(
                "At ", d_ref_str, " \u00b5m: ",
                .fmt_signed(row$diff[1L]),
                " \u00b7 ", p_label_for(row)
            )
        )
    }

    checks  <- res$checks$all
    n_total <- nrow(checks)
    n_fail  <- sum(checks$status == "FAIL", na.rm = TRUE)
    n_warn  <- sum(checks$status == "WARN", na.rm = TRUE)
    n_pass  <- sum(checks$status == "PASS", na.rm = TRUE)

    qc_class <- if (n_fail > 0L) "tem-kpi-card is-fail" else if (n_warn > 0L) "tem-kpi-card is-warn" else "tem-kpi-card is-pass"
    qc_val   <- paste0(n_pass, " / ", n_total, " PASS")
    qc_extra <- if (n_fail > 0L) {
        paste0(n_fail, " failed check(s)", if (n_warn > 0L) paste0(" \u00b7 ", n_warn, " warning(s)") else "")
    } else if (n_warn > 0L) {
        paste0("0 failed \u00b7 ", n_warn, " warning(s)")
    } else {
        "All input & QC checks pass"
    }

    diff_caption <- paste0(other_grp, " \u2212 ", ref_grp)

    card_cohort <- htmltools::tags$div(
        class = "tem-kpi-card is-cohort",
        htmltools::tags$div(class = "tem-kpi-label", "01 // Cohort"),
        htmltools::tags$div(class = "tem-kpi-value", paste0(n_ref, " vs ", n_other, " animals")),
        htmltools::tags$div(
            class = "tem-kpi-detail",
            paste0(n_images, " TEM images \u00b7 ", format(n_fibres, big.mark = ",", trim = TRUE), " complete fibres")
        )
    )

    primary_detail <- list(
        paste0(
            diff_caption, " \u00b7 ",
            .fmt_ci_compact(primary$ci_low[1L], primary$ci_high[1L]),
            " \u00b7 Welch ", .safe_p_label(primary$p[1L])
        )
    )
    if (has_inner && nrow(sm_row) > 0L) {
        primary_detail <- c(primary_detail, list(htmltools::tags$br(), size_matched_span(sm_row)))
    }

    card_primary <- htmltools::tags$div(
        class = "tem-kpi-card is-primary",
        htmltools::tags$div(class = "tem-kpi-label", "02 // Total sheath: axon g-ratio"),
        htmltools::tags$div(class = "tem-kpi-value", .fmt_signed(primary$diff[1L])),
        htmltools::tags$div(class = "tem-kpi-detail", primary_detail)
    )

    if (has_inner) {
        myelin_row <- dplyr::filter(gt_main, .data$key == "myelin_g")
        sm_myelin_row <- dplyr::filter(gt_main, .data$key == "size_matched_myelin_g")
        sec_label <- "03 // Compact myelin: myelin g-ratio"
        sec_val <- .fmt_signed(myelin_row$diff[1L])
        sec_detail <- list(
            paste0(
                diff_caption, " \u00b7 ",
                .fmt_ci_compact(myelin_row$ci_low[1L], myelin_row$ci_high[1L]),
                " \u00b7 ", p_label_for(myelin_row)
            )
        )
        if (nrow(sm_myelin_row) > 0L) {
            sec_detail <- c(sec_detail, list(htmltools::tags$br(), size_matched_span(sm_myelin_row)))
        }
    } else {
        sec_label <- paste0("03 // Size-matched: axon g at ", d_ref_str, " \u00b5m")
        sec_val <- .fmt_signed(sm_row$diff[1L])
        sm_p_str <- if (nrow(sm_row) > 0L && "p_holm" %in% names(sm_row) && is.finite(sm_row$p_holm[1L])) {
            .safe_p_label(sm_row$p_holm[1L], adjusted = TRUE)
        } else {
            paste0("Welch ", .safe_p_label(sm_row$p[1L], adjusted = FALSE))
        }
        sec_detail <- paste0(
            diff_caption, " \u00b7 ",
            .fmt_ci_compact(sm_row$ci_low[1L], sm_row$ci_high[1L]),
            " \u00b7 ", sm_p_str
        )
    }

    card_secondary <- htmltools::tags$div(
        class = "tem-kpi-card is-secondary",
        htmltools::tags$div(class = "tem-kpi-label", sec_label),
        htmltools::tags$div(class = "tem-kpi-value", sec_val),
        htmltools::tags$div(class = "tem-kpi-detail", sec_detail)
    )

    card_qc <- htmltools::tags$div(
        class = qc_class,
        htmltools::tags$div(class = "tem-kpi-label", "04 // Quality control"),
        htmltools::tags$div(class = "tem-kpi-value", qc_val),
        htmltools::tags$div(class = "tem-kpi-detail", qc_extra)
    )

    htmltools::tags$section(
        class = "tem-kpi-grid",
        `aria-label` = "Report key summary metrics",
        card_cohort,
        card_primary,
        card_secondary,
        card_qc
    )
}


#' Collapsible reproducibility panel with configuration summary and sessionInfo
#'
#' @param res Results list returned by `run_analysis()`.
#' @return An `htmltools::tags$details` object.
report_config_details <- function(res) {
    cfg <- res$config
    scale_val <- if (!is.null(cfg$size_match) && !is.null(cfg$size_match$scale)) {
        cfg$size_match$scale
    } else {
        "linear"
    }
    scale_lbl <- if (identical(scale_val, "log")) {
        "log diameter (ln d)"
    } else {
        "linear diameter (d)"
    }
    size_src <- if (is.null(cfg$size_classes$breaks_um)) {
        paste0("auto (", cfg$size_classes$n_classes, " classes)")
    } else {
        paste(cfg$size_classes$breaks_um, collapse = ", ")
    }
    sess_txt <- paste(utils::capture.output(utils::sessionInfo()), collapse = "\n")

    htmltools::tags$details(
        class = "tem-details",
        htmltools::tags$summary("Configuration and R session reproducibility"),
        htmltools::tags$div(
            class = "tem-details-body",
            htmltools::tags$div(
                class = "tem-config-grid",
                htmltools::tags$div(class = "tem-config-item", htmltools::tags$strong("Data folder: "), htmltools::tags$code(cfg$data_dir)),
                htmltools::tags$div(class = "tem-config-item", htmltools::tags$strong("Reference group: "), cfg$groups$reference),
                htmltools::tags$div(class = "tem-config-item", htmltools::tags$strong("Untraced axon floor: "), paste0(cfg$qc$untraced_axon_floor_um2, " \u00b5m\u00b2")),
                htmltools::tags$div(class = "tem-config-item", htmltools::tags$strong("Edge density weight: "), cfg$qc$edge_weight_density),
                htmltools::tags$div(class = "tem-config-item", htmltools::tags$strong("Size-match rule: "), cfg$size_match$d_ref_rule),
                htmltools::tags$div(class = "tem-config-item", htmltools::tags$strong("Size-match scale: "), scale_lbl),
                htmltools::tags$div(class = "tem-config-item", htmltools::tags$strong("Size classes: "), size_src),
                htmltools::tags$div(class = "tem-config-item", htmltools::tags$strong("Distribution bin: "), paste0(cfg$size_distribution$bin_um, " \u00b5m"))
            ),
            htmltools::tags$pre(htmltools::tags$code(sess_txt))
        )
    )
}


#' Machine-readable report metadata for progressive sidebar badges
#'
#' Emits a self-contained JSON payload read by `assets/report.js` to decorate
#' the table-of-contents sidebar with dynamic QC status badges.
#' Never includes sample text or p-values.
#'
#' @param res Results list returned by `run_analysis()`.
#' @return An `htmltools::tags$script` tag (`type = "application/json"`).
report_meta_json <- function(res) {
    checks <- res$checks$all
    if (is.data.frame(checks) && nrow(checks) > 0L) {
        qc_total <- nrow(checks)
        qc_pass  <- sum(checks$status == "PASS", na.rm = TRUE)
        qc_warn  <- sum(checks$status == "WARN", na.rm = TRUE)
        qc_fail  <- sum(checks$status == "FAIL", na.rm = TRUE)
    } else {
        qc_total <- 0L
        qc_pass  <- 0L
        qc_warn  <- 0L
        qc_fail  <- 0L
    }

    count_checks <- function(df) {
        if (!is.data.frame(df) || !"status" %in% names(df)) {
            return(list(pass = "null", warn = "null", fail = "null", total = "null"))
        }
        list(
            pass  = as.character(as.integer(sum(df$status == "PASS", na.rm = TRUE))),
            warn  = as.character(as.integer(sum(df$status == "WARN", na.rm = TRUE))),
            fail  = as.character(as.integer(sum(df$status == "FAIL", na.rm = TRUE))),
            total = as.character(as.integer(nrow(df)))
        )
    }

    qc_in <- count_checks(res$checks$input)
    qc_ex <- count_checks(res$checks$extra)

    json_str <- sprintf(
        paste0(
            '{"qc_pass":%d,"qc_warn":%d,"qc_fail":%d,"qc_total":%d,',
            '"qc_input_pass":%s,"qc_input_warn":%s,"qc_input_fail":%s,"qc_input_total":%s,',
            '"qc_extra_pass":%s,"qc_extra_warn":%s,"qc_extra_fail":%s,"qc_extra_total":%s}'
        ),
        as.integer(qc_pass),
        as.integer(qc_warn),
        as.integer(qc_fail),
        as.integer(qc_total),
        qc_in$pass,
        qc_in$warn,
        qc_in$fail,
        qc_in$total,
        qc_ex$pass,
        qc_ex$warn,
        qc_ex$fail,
        qc_ex$total
    )

    htmltools::tags$script(
        id = "tem-report-meta",
        type = "application/json",
        htmltools::HTML(json_str)
    )
}


#' Footer with chapter citation and companion repository license
#'
#' @return An `htmltools::tags$footer` object.
report_footer <- function() {
    htmltools::tags$footer(
        class = "tem-footer",
        htmltools::tags$span(
            "Companion workflow for Myelin Research Methods (Springer, Neuromethods series)."
        ),
        htmltools::tags$span(
            "MIT License."
        )
    )
}
