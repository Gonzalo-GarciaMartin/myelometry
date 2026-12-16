# =============================================================================
# R/read_aimseg.R — read AimSeg *_Results.tsv exports into the fibre-table contract
# =============================================================================
# Converts AimSeg per-image TSV outputs into the minimal fibre tables documented
# in docs/fibre-table.md without dropping any segmented profiles prior to QC.
# =============================================================================

#' Return the standard AimSeg *_Results.tsv column names in order
#'
#' @return Character vector of length 10 with the exact AimSeg TSV headers.
aimseg_columns <- function() {
    c(
        "Label",
        "Axon Area (squared micron)",
        "Inner Region Area (squared micron)",
        "Fibre Area (squared micron)",
        "Axon Diameter (micron)",
        "Inner Region Diameter (micron)",
        "Fibre Diameter (micron)",
        "Myelin g-ratio",
        "Axon g-ratio",
        "Edge"
    )
}

#' Read one AimSeg *_Results.tsv file into the `fibres.csv` schema
#'
#' Preserves leading zeros on character identifiers and keeps every profile
#' (including zero/null areas, edge profiles, untraced specks, and impossible
#' geometries) so downstream quality control classifies them.
#'
#' @param path Path to a single AimSeg `*_Results.tsv` file.
#' @param animal_id Non-empty character identifier of the animal.
#' @param image_id Non-empty character identifier of the image.
#' @param strict_header Logical; when `TRUE` (default), require exact 10-column
#'   AimSeg header equality with `aimseg_columns()`. When `FALSE`, require only
#'   the five columns used to build `fibres.csv`.
#' @param pixel_size_um Optional positive finite scalar pixel size in um/px.
#'   When supplied, area columns are multiplied by `pixel_size_um^2`.
#' @return Tibble with columns `animal_id`, `image_id`, `fibre_id`,
#'   `axon_area_um2`, `inner_area_um2`, `fibre_area_um2`, and `edge`.
read_aimseg_file <- function(path, animal_id, image_id,
                             strict_header = TRUE, pixel_size_um = NULL) {
    if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) {
        stop("AimSeg file path must be a single non-empty character string.", call. = FALSE)
    }
    if (!file.exists(path)) {
        stop("AimSeg file not found: ", path, call. = FALSE)
    }
    validate_scalar_id(animal_id, "animal_id")
    validate_scalar_id(image_id, "image_id")
    if (!is.logical(strict_header) || length(strict_header) != 1L || is.na(strict_header)) {
        stop("strict_header must be TRUE or FALSE.", call. = FALSE)
    }

    scale <- validate_pixel_scale(pixel_size_um)

    raw <- readr::read_tsv(
        path,
        col_types = readr::cols(.default = readr::col_character()),
        show_col_types = FALSE,
        progress = FALSE
    )

    expected <- aimseg_columns()
    required <- c(
        "Label",
        "Axon Area (squared micron)",
        "Inner Region Area (squared micron)",
        "Fibre Area (squared micron)",
        "Edge"
    )
    if (strict_header) {
        if (!identical(names(raw), expected)) {
            stop(
                "Unexpected AimSeg header in ", path, ".\n",
                "Expected: ", paste(expected, collapse = ", "), "\n",
                "Found:    ", paste(names(raw), collapse = ", "),
                call. = FALSE
            )
        }
    } else {
        missing_cols <- setdiff(required, names(raw))
        if (length(missing_cols) > 0L) {
            stop(
                "Missing required AimSeg column(s) in ", path, ": ",
                paste(missing_cols, collapse = ", "),
                call. = FALSE
            )
        }
    }

    n <- nrow(raw)
    tibble::tibble(
        animal_id      = rep(animal_id, n),
        image_id       = rep(image_id, n),
        fibre_id       = as.character(raw[["Label"]]),
        axon_area_um2  = suppressWarnings(as.numeric(raw[["Axon Area (squared micron)"]])) * scale,
        inner_area_um2 = suppressWarnings(as.numeric(raw[["Inner Region Area (squared micron)"]])) * scale,
        fibre_area_um2 = suppressWarnings(as.numeric(raw[["Fibre Area (squared micron)"]])) * scale,
        edge           = suppressWarnings(as.numeric(raw[["Edge"]]))
    )
}

#' Read an entire AimSeg dataset from a manifest into minimal fibre tables
#'
#' Never infers experimental `group` from filenames; provide group assignments
#' explicitly via `animals`. Images with zero rows in their AimSeg TSV remain
#' present in `images`.
#'
#' @param manifest Data frame or path to a CSV/TSV file with required columns
#'   `file`, `animal_id`, `image_id`, and `area_um2`.
#' @param animals Optional data frame or CSV/TSV path with required columns
#'   `animal_id` and `group`.
#' @param unmyelinated Optional data frame or CSV/TSV path with required columns
#'   `animal_id`, `image_id`, `axon_id`, `axon_area_um2`, and `edge`.
#' @param strict_header Passed to `read_aimseg_file()`.
#' @param pixel_size_um Passed to `read_aimseg_file()`.
#' @return List `list(fibres, animals, images, unmyelinated)` matching
#'   `read_fibre_tables()`.
read_aimseg <- function(manifest, animals = NULL, unmyelinated = NULL,
                        strict_header = TRUE, pixel_size_um = NULL) {
    validate_pixel_scale(pixel_size_um)

    manifest_is_path <- is.character(manifest)
    manifest_tbl <- read_tabular_input(manifest, label = "manifest")
    manifest_dir <- if (manifest_is_path) dirname(manifest) else NULL

    req_manifest <- c("file", "animal_id", "image_id", "area_um2")
    missing_man <- setdiff(req_manifest, names(manifest_tbl))
    if (length(missing_man) > 0L) {
        stop(
            "Missing required column(s) in manifest: ",
            paste(missing_man, collapse = ", "),
            call. = FALSE
        )
    }
    if (nrow(manifest_tbl) < 1L) {
        stop("manifest must contain at least one row.", call. = FALSE)
    }

    manifest_tbl$file      <- as.character(manifest_tbl$file)
    manifest_tbl$animal_id <- as.character(manifest_tbl$animal_id)
    manifest_tbl$image_id  <- as.character(manifest_tbl$image_id)
    manifest_tbl$area_um2  <- suppressWarnings(as.numeric(manifest_tbl$area_um2))

    for (col in c("file", "animal_id", "image_id")) {
        vals <- manifest_tbl[[col]]
        if (any(is.na(vals) | !nzchar(trimws(vals)))) {
            stop("manifest column '", col, "' contains missing or empty values.", call. = FALSE)
        }
    }
    if (anyDuplicated(manifest_tbl$image_id) > 0L) {
        dups <- unique(manifest_tbl$image_id[duplicated(manifest_tbl$image_id)])
        stop(
            "manifest image_id values must be unique; duplicate(s): ",
            paste(dups, collapse = ", "),
            call. = FALSE
        )
    }
    if (any(!is.finite(manifest_tbl$area_um2) | manifest_tbl$area_um2 <= 0)) {
        stop("manifest area_um2 values must all be finite and > 0.", call. = FALSE)
    }

    resolved_files <- vapply(manifest_tbl$file, function(f) {
        resolve_relative_path(f, base_dir = manifest_dir)
    }, character(1))
    missing_files <- resolved_files[!file.exists(resolved_files)]
    if (length(missing_files) > 0L) {
        stop(
            "AimSeg file(s) listed in manifest not found: ",
            paste(missing_files, collapse = ", "),
            call. = FALSE
        )
    }

    per_file <- lapply(seq_len(nrow(manifest_tbl)), function(i) {
        read_aimseg_file(
            path          = resolved_files[i],
            animal_id     = manifest_tbl$animal_id[i],
            image_id      = manifest_tbl$image_id[i],
            strict_header = strict_header,
            pixel_size_um = pixel_size_um
        )
    })
    fibres <- dplyr::bind_rows(per_file)

    images <- tibble::tibble(
        image_id  = manifest_tbl$image_id,
        animal_id = manifest_tbl$animal_id,
        area_um2  = manifest_tbl$area_um2
    )
    extra_cols <- setdiff(names(manifest_tbl), c("file", "image_id", "animal_id", "area_um2"))
    for (col in extra_cols) {
        images[[col]] <- if (col == "unmyelinated_traced") {
            suppressWarnings(as.numeric(manifest_tbl[[col]]))
        } else {
            manifest_tbl[[col]]
        }
    }

    animals_tbl <- if (is.null(animals)) {
        NULL
    } else {
        df <- read_tabular_input(animals, label = "animals", base_dir = manifest_dir)
        req_ani <- c("animal_id", "group")
        miss_ani <- setdiff(req_ani, names(df))
        if (length(miss_ani) > 0L) {
            stop(
                "Missing required column(s) in animals: ",
                paste(miss_ani, collapse = ", "),
                call. = FALSE
            )
        }
        df$animal_id <- as.character(df$animal_id)
        df$group     <- as.character(df$group)
        dplyr::select(df, "animal_id", "group", dplyr::everything())
    }

    unmy_tbl <- if (is.null(unmyelinated)) {
        NULL
    } else {
        df <- read_tabular_input(unmyelinated, label = "unmyelinated", base_dir = manifest_dir)
        req_unmy <- c("animal_id", "image_id", "axon_id", "axon_area_um2", "edge")
        miss_unmy <- setdiff(req_unmy, names(df))
        if (length(miss_unmy) > 0L) {
            stop(
                "Missing required column(s) in unmyelinated: ",
                paste(miss_unmy, collapse = ", "),
                call. = FALSE
            )
        }
        df$animal_id     <- as.character(df$animal_id)
        df$image_id      <- as.character(df$image_id)
        df$axon_id       <- as.character(df$axon_id)
        df$axon_area_um2 <- suppressWarnings(as.numeric(df$axon_area_um2))
        df$edge          <- suppressWarnings(as.numeric(df$edge))
        dplyr::select(
            df,
            "animal_id", "image_id", "axon_id", "axon_area_um2", "edge",
            dplyr::everything()
        )
    }

    list(
        fibres       = fibres,
        animals      = animals_tbl,
        images       = images,
        unmyelinated = unmy_tbl
    )
}

#' Write minimal fibre tables as UTF-8 CSV files
#'
#' Writes `fibres.csv` and `images.csv`, plus `animals.csv` and
#' `unmyelinated.csv` whenever non-`NULL`.
#'
#' @param tables List returned by `read_aimseg()` or `read_fibre_tables()`.
#' @param out_dir Output directory path (created recursively if needed).
#' @return `out_dir` invisibly.
write_fibre_tables <- function(tables, out_dir) {
    if (!is.list(tables) || is.null(tables$fibres) || is.null(tables$images)) {
        stop("tables must be a list containing non-NULL 'fibres' and 'images' tables.", call. = FALSE)
    }
    validate_scalar_id(out_dir, "out_dir")

    if (!dir.exists(out_dir)) {
        dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    }
    if (!dir.exists(out_dir)) {
        stop("Could not create output directory: ", out_dir, call. = FALSE)
    }

    readr::write_csv(tables$fibres, file.path(out_dir, "fibres.csv"))
    readr::write_csv(tables$images, file.path(out_dir, "images.csv"))
    if (!is.null(tables$animals)) {
        readr::write_csv(tables$animals, file.path(out_dir, "animals.csv"))
    }
    if (!is.null(tables$unmyelinated)) {
        readr::write_csv(tables$unmyelinated, file.path(out_dir, "unmyelinated.csv"))
    }
    invisible(out_dir)
}

# ---- internal helpers -------------------------------------------------------

validate_scalar_id <- function(x, name) {
    if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(trimws(x))) {
        stop(name, " must be a single non-empty character string.", call. = FALSE)
    }
    invisible(x)
}

validate_pixel_scale <- function(pixel_size_um) {
    if (is.null(pixel_size_um)) {
        return(1)
    }
    if (!is.numeric(pixel_size_um) || length(pixel_size_um) != 1L ||
        !is.finite(pixel_size_um) || pixel_size_um <= 0) {
        stop("pixel_size_um must be NULL or a single finite positive number.", call. = FALSE)
    }
    pixel_size_um^2
}

resolve_relative_path <- function(path, base_dir = NULL) {
    is_abs <- grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)", path)
    if (!is_abs && !is.null(base_dir)) {
        candidate <- file.path(base_dir, path)
        if (file.exists(candidate)) {
            return(candidate)
        }
    }
    if (file.exists(path)) {
        return(path)
    }
    path
}

read_tabular_input <- function(x, label, base_dir = NULL) {
    if (is.data.frame(x)) {
        return(tibble::as_tibble(x))
    }
    if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
        stop(label, " must be a data frame or a path to a CSV/TSV file.", call. = FALSE)
    }
    resolved <- resolve_relative_path(x, base_dir = base_dir)
    if (!file.exists(resolved)) {
        stop(label, " file not found: ", x, call. = FALSE)
    }
    is_tsv <- grepl("\\.(tsv|txt)$", resolved, ignore.case = TRUE)
    if (is_tsv) {
        readr::read_tsv(
            resolved,
            col_types = readr::cols(.default = readr::col_character()),
            show_col_types = FALSE,
            progress = FALSE
        )
    } else {
        readr::read_csv(
            resolved,
            col_types = readr::cols(.default = readr::col_character()),
            show_col_types = FALSE,
            progress = FALSE
        )
    }
}
