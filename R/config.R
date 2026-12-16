# =============================================================================
# R/config.R — read and validate the analysis configuration (config.yml)
# =============================================================================

.is_abs_path <- function(p) grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)", p)

#' Read and validate the YAML analysis configuration
#'
#' @param path Path to the YAML configuration file.
#' @return A named list with validated configuration fields.
read_config <- function(path = "config.yml") {
    if (!file.exists(path)) {
        stop("Config file not found: ", path)
    }
    cfg_dir <- dirname(normalizePath(path, winslash = "/", mustWork = TRUE))
    cwd_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
    cfg <- yaml::read_yaml(path)

    if (is.null(cfg$data_dir))   cfg$data_dir   <- "data/sample"
    if (is.null(cfg$output_dir)) cfg$output_dir <- "output"

    if (!identical(cfg_dir, cwd_dir)) {
        if (is.character(cfg$data_dir) && length(cfg$data_dir) == 1L &&
            !is.na(cfg$data_dir) && nzchar(cfg$data_dir) && !.is_abs_path(cfg$data_dir)) {
            cand <- file.path(cfg_dir, cfg$data_dir)
            if (dir.exists(cand)) {
                cfg$data_dir <- normalizePath(cand, winslash = "/", mustWork = FALSE)
            } else if (!dir.exists(cfg$data_dir)) {
                cfg$data_dir <- normalizePath(cand, winslash = "/", mustWork = FALSE)
            }
        }
        if (is.character(cfg$output_dir) && length(cfg$output_dir) == 1L &&
            !is.na(cfg$output_dir) && nzchar(cfg$output_dir) && !.is_abs_path(cfg$output_dir)) {
            cfg$output_dir <- normalizePath(
                file.path(cfg_dir, cfg$output_dir),
                winslash = "/",
                mustWork = FALSE
            )
        }
    }

    # Groups: reference must appear in exactly two unique non-empty levels, and
    # colors must be a named character vector ordered with levels (reference first).
    ref_raw <- cfg$groups$reference
    if (is.null(ref_raw) || length(ref_raw) != 1L || is.na(ref_raw) ||
        !nzchar(trimws(as.character(ref_raw)))) {
        stop("groups$reference must be a single non-empty group name.")
    }
    if (is.null(cfg$groups$levels)) {
        stop("Config must define groups$reference and groups$levels.")
    }
    lvls_raw <- trimws(as.character(unlist(cfg$groups$levels)))
    if (length(lvls_raw) != 2L || any(is.na(lvls_raw)) ||
        any(!nzchar(lvls_raw)) || anyDuplicated(lvls_raw) != 0L) {
        stop("groups$levels must list exactly two unique non-empty group names.")
    }
    cfg$groups$reference <- trimws(as.character(ref_raw))
    cfg$groups$levels    <- lvls_raw
    if (!cfg$groups$reference %in% cfg$groups$levels) {
        stop("groups$reference ('", cfg$groups$reference,
             "') must appear in groups$levels.")
    }
    if (cfg$groups$levels[1] != cfg$groups$reference) {
        cfg$groups$levels <- c(cfg$groups$reference,
                               setdiff(cfg$groups$levels, cfg$groups$reference))
    }

    if (is.null(cfg$groups$colors)) {
        stop("Config must define groups$colors.")
    }
    cols <- unlist(cfg$groups$colors, use.names = TRUE)
    if (is.null(cols) || is.null(names(cols))) {
        stop("groups$colors must be a named collection mapping each group level to a colour.")
    }
    cols <- stats::setNames(trimws(as.character(cols)), trimws(names(cols)))
    missing_cols <- setdiff(cfg$groups$levels, names(cols))
    if (length(missing_cols) > 0) {
        stop("groups$colors is missing colour(s) for: ",
             paste(missing_cols, collapse = ", "))
    }
    cfg$groups$colors <- cols[cfg$groups$levels]
    bad_cols <- vapply(cfg$groups$colors, function(col) {
        is.na(col) || !nzchar(col) ||
            !tryCatch({ grDevices::col2rgb(col); TRUE }, error = function(e) FALSE)
    }, logical(1))
    if (any(bad_cols)) {
        stop(
            "groups$colors has invalid colour(s) for ",
            paste(names(cfg$groups$colors)[bad_cols], collapse = ", "),
            ": ",
            paste(cfg$groups$colors[bad_cols], collapse = ", ")
        )
    }

    as_strict_numeric <- function(val) {
        if (is.logical(val)) return(NA_real_)
        suppressWarnings(as.numeric(val))
    }

    # QC parameters
    floor_um2 <- as_strict_numeric(cfg$qc$untraced_axon_floor_um2)
    if (is.null(cfg$qc$untraced_axon_floor_um2) || length(floor_um2) != 1L ||
        !is.finite(floor_um2) || floor_um2 < 0) {
        stop("qc$untraced_axon_floor_um2 must be a non-negative finite number.")
    }
    cfg$qc$untraced_axon_floor_um2 <- floor_um2
    ew <- as_strict_numeric(cfg$qc$edge_weight_density %||% 0.5)
    if (length(ew) != 1L || !is.finite(ew) || ew < 0 || ew > 1) {
        stop("qc$edge_weight_density must be a single finite number in [0, 1].")
    }
    cfg$qc$edge_weight_density <- ew

    # Size-matching rule
    valid_d_ref_rules <- c("pooled_median", "mean_of_animal_medians", "pooled_mean")
    if (is.null(cfg$size_match$d_ref_rule)) {
        cfg$size_match$d_ref_rule <- "pooled_median"
    }
    d_rule <- cfg$size_match$d_ref_rule
    if (!is.character(d_rule) || length(d_rule) != 1L || is.na(d_rule) ||
        !d_rule %in% valid_d_ref_rules) {
        stop(
            "size_match$d_ref_rule must be one of: ",
            paste(valid_d_ref_rules, collapse = ", "), "."
        )
    }

    valid_scales <- c("linear", "log")
    if (is.null(cfg$size_match$scale)) {
        cfg$size_match$scale <- "linear"
    }
    scale_val <- cfg$size_match$scale
    if (!is.character(scale_val) || length(scale_val) != 1L || is.na(scale_val) ||
        !scale_val %in% valid_scales) {
        stop("size_match$scale must be one of: linear, log.")
    }

    # Size classes: automatic by default (breaks_um: null), or manual list ending in .inf
    sc_nc <- as_strict_numeric(cfg$size_classes$n_classes %||% 4L)
    if (length(sc_nc) != 1L || !is.finite(sc_nc) || sc_nc < 2 || sc_nc != floor(sc_nc)) {
        stop("size_classes$n_classes must be an integer of at least 2.")
    }
    raw_breaks <- cfg$size_classes$breaks_um
    if (is.null(raw_breaks)) {
        breaks <- NULL
    } else {
        raw_list <- if (is.list(raw_breaks)) raw_breaks else as.list(raw_breaks)
        breaks <- vapply(raw_list, function(x) {
            if (is.logical(x) || length(x) != 1L) return(NA_real_)
            if (is.character(x) && tolower(x) %in% c("inf", ".inf")) Inf else suppressWarnings(as.numeric(x))
        }, numeric(1))
        k <- length(breaks)
        if (k < 2L || any(is.na(breaks)) || any(breaks <= 0) ||
            any(!is.finite(breaks[-k])) || is.unsorted(breaks, strictly = TRUE)) {
            stop("size_classes$breaks_um must be positive, strictly increasing and finite except for an optional trailing Inf.")
        }
    }
    cfg$size_classes$n_classes <- as.integer(sc_nc)
    cfg$size_classes$breaks_um <- breaks
    min_f <- as_strict_numeric(cfg$size_classes$min_fibres_per_cell %||% 10L)
    if (length(min_f) != 1L || !is.finite(min_f) || min_f < 0 || min_f != floor(min_f)) {
        stop("size_classes$min_fibres_per_cell must be a non-negative integer.")
    }
    cfg$size_classes$min_fibres_per_cell <- as.integer(min_f)

    # Size distribution: bin width, automatic class count, and optional manual borders
    bin_um <- as_strict_numeric(cfg$size_distribution$bin_um %||% 0.1)
    if (length(bin_um) != 1L || !is.finite(bin_um) || bin_um <= 0) {
        stop("size_distribution$bin_um must be one positive number.")
    }
    nc <- as_strict_numeric(cfg$size_distribution$n_classes %||% 5L)
    if (length(nc) != 1L || !is.finite(nc) || nc < 2 || nc != floor(nc)) {
        stop("size_distribution$n_classes must be an integer of at least 2.")
    }
    parse_optional_breaks <- function(val, field) {
        if (is.null(val)) {
            return(NULL)
        }
        val_list <- if (is.list(val)) val else as.list(val)
        breaks <- vapply(val_list, function(x) {
            if (length(x) != 1L) NA_real_ else as_strict_numeric(x)
        }, numeric(1))
        if (length(breaks) < 1L || any(!is.finite(breaks)) ||
            any(breaks <= 0) || is.unsorted(breaks, strictly = TRUE)) {
            stop("size_distribution$", field,
                 " must be finite, positive and strictly increasing.")
        }
        breaks
    }
    cfg$size_distribution$bin_um          <- bin_um
    cfg$size_distribution$n_classes       <- as.integer(nc)
    cfg$size_distribution$axon_breaks_um  <- parse_optional_breaks(
        cfg$size_distribution$axon_breaks_um, "axon_breaks_um"
    )

    cfg
}
