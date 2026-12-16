# =============================================================================
# R/fibre_table.R — read and validate the minimal fibre tables
# =============================================================================
# Implements the input contract in docs/fibre-table.md. Identifiers are always
# read as character so leading zeros ("007") are preserved.
# =============================================================================

#' Read the minimal fibre tables from a directory
#'
#' @param dir Directory containing `fibres.csv`, `animals.csv`, `images.csv`,
#'   and optionally `unmyelinated.csv`.
#' @return A list with elements `fibres`, `animals`, `images`, and
#'   `unmyelinated` (`NULL` if `unmyelinated.csv` is absent).
read_fibre_tables <- function(dir) {
    if (!dir.exists(dir)) {
        stop("Data directory not found: ", dir)
    }
    required_files <- c("fibres.csv", "animals.csv", "images.csv")
    missing_files <- required_files[!file.exists(file.path(dir, required_files))]
    if (length(missing_files) > 0) {
        stop("Missing required table(s) in ", dir, ": ",
             paste(missing_files, collapse = ", "))
    }

    read_csv_char_ids <- function(path, num_cols) {
        df <- readr::read_csv(
            path,
            col_types = readr::cols(.default = readr::col_character()),
            show_col_types = FALSE,
            progress = FALSE
        )
        tbl_name <- basename(path)
        for (col in intersect(num_cols, names(df))) {
            raw_col <- trimws(as.character(df[[col]]))
            parsed  <- suppressWarnings(as.numeric(raw_col))
            bad_idx <- which(!is.na(raw_col) & nzchar(raw_col) & is.na(parsed) & !(tolower(raw_col) %in% c("na", "nan")))
            if (length(bad_idx) > 0L) {
                has_comma <- any(grepl("^[+-]?[0-9]+,[0-9]+$", raw_col[bad_idx]))
                hint <- if (has_comma) {
                    " (detected comma decimal separator; use '.' for decimals)"
                } else {
                    ""
                }
                warning(
                    tbl_name, "$", col, ": ", length(bad_idx),
                    " non-numeric value(s) coerced to NA", hint, ".",
                    call. = FALSE
                )
            }
            df[[col]] <- parsed
        }
        df
    }

    fibres <- read_csv_char_ids(
        file.path(dir, "fibres.csv"),
        c("axon_area_um2", "inner_area_um2", "fibre_area_um2", "edge")
    )
    animals <- read_csv_char_ids(
        file.path(dir, "animals.csv"),
        character(0)
    )
    images <- read_csv_char_ids(
        file.path(dir, "images.csv"),
        c("area_um2", "unmyelinated_traced")
    )

    unmy_path <- file.path(dir, "unmyelinated.csv")
    unmyelinated <- if (file.exists(unmy_path)) {
        read_csv_char_ids(unmy_path, c("axon_area_um2", "edge"))
    } else {
        NULL
    }

    list(
        fibres       = fibres,
        animals      = animals,
        images       = images,
        unmyelinated = unmyelinated
    )
}

#' Validate input tables against the minimal fibre-table contract
#'
#' Stops if any required column is missing; otherwise reports all structural
#' and referential checks as a tibble without stopping.
#'
#' @param tables List returned by `read_fibre_tables()`.
#' @return A tibble with columns `check`, `status` ("PASS", "FAIL", "WARN"),
#'   and `detail`.
check_fibre_tables <- function(tables) {
    req_fibres <- c("animal_id", "image_id", "fibre_id",
                    "axon_area_um2", "fibre_area_um2", "edge")
    req_animals <- c("animal_id", "group")
    req_images  <- c("image_id", "animal_id", "area_um2")
    req_unmy    <- c("animal_id", "image_id", "axon_id", "axon_area_um2", "edge")

    check_cols <- function(df, req, label) {
        miss <- setdiff(req, names(df))
        if (length(miss) > 0) {
            stop("Missing required column(s) in ", label, ": ",
                 paste(miss, collapse = ", "))
        }
    }
    check_cols(tables$fibres,  req_fibres,  "fibres")
    check_cols(tables$animals, req_animals, "animals")
    check_cols(tables$images,  req_images,  "images")
    if (!is.null(tables$unmyelinated)) {
        check_cols(tables$unmyelinated, req_unmy, "unmyelinated")
    }

    fib <- tables$fibres
    ani <- tables$animals
    img <- tables$images

    make_row <- function(name, ok, detail = "", warn_only = FALSE) {
        tibble::tibble(
            check  = name,
            status = if (isTRUE(ok)) "PASS" else if (warn_only) "WARN" else "FAIL",
            detail = if (isTRUE(ok) && detail == "") "" else detail
        )
    }

    # Uniqueness and completeness checks
    is_blank <- function(x) is.na(x) | !nzchar(trimws(as.character(x)))
    id_cols <- list(
        ani$animal_id, ani$group,
        img$image_id, img$animal_id,
        fib$animal_id, fib$image_id, fib$fibre_id
    )
    if (!is.null(tables$unmyelinated)) {
        id_cols <- c(id_cols, list(
            tables$unmyelinated$animal_id,
            tables$unmyelinated$image_id,
            tables$unmyelinated$axon_id
        ))
    }
    n_blank_ids <- sum(vapply(id_cols, function(v) sum(is_blank(v)), integer(1)))
    dup_animals <- sum(duplicated(ani$animal_id))
    dup_images  <- sum(duplicated(img$image_id))
    dup_fibres  <- sum(duplicated(fib[c("image_id", "fibre_id")]))

    # Referential integrity
    unknown_fib_img <- setdiff(unique(fib$image_id), img$image_id)
    unknown_img_ani <- setdiff(unique(img$animal_id), ani$animal_id)
    img_ani_map     <- stats::setNames(img$animal_id, img$image_id)
    known_fib       <- fib$image_id %in% img$image_id
    n_ani_mismatch  <- sum(known_fib & !((img_ani_map[fib$image_id] == fib$animal_id) %in% TRUE))

    # Value checks
    bad_edge    <- sum(!(fib$edge %in% c(0, 1)))
    bad_img_ar  <- sum(!is.finite(img$area_um2) | img$area_um2 <= 0)
    has_inner   <- "inner_area_um2" %in% names(fib)
    area_cols   <- c("axon_area_um2", "fibre_area_um2",
                     if (has_inner) "inner_area_um2")
    neg_areas   <- sum(vapply(fib[area_cols], function(x) {
        sum(!is.finite(x) | x < 0)
    }, integer(1)))

    rows <- list(
        make_row("Identifiers and group labels are non-empty",
                 n_blank_ids == 0,
                 paste(n_blank_ids, "missing or blank identifier/group value(s)")),
        make_row("Animal IDs are unique in animals.csv",
                 dup_animals == 0,
                 paste(dup_animals, "duplicate(s)")),
        make_row("Image IDs are unique in images.csv",
                 dup_images == 0,
                 paste(dup_images, "duplicate(s)")),
        make_row("Fibre IDs are unique within each image",
                 dup_fibres == 0,
                 paste(dup_fibres, "duplicate(s)")),
        make_row("Every fibre image_id exists in images.csv",
                 length(unknown_fib_img) == 0,
                 if (length(unknown_fib_img) == 0) {
                     "0 unknown image_id(s)"
                 } else {
                     paste0(length(unknown_fib_img), " unknown: ",
                            paste(unknown_fib_img, collapse = ", "))
                 }),
        make_row("Every fibre animal_id agrees with images.csv",
                 n_ani_mismatch == 0,
                 paste(n_ani_mismatch, "mismatch(es)")),
        make_row("Every image animal_id exists in animals.csv",
                 length(unknown_img_ani) == 0,
                 if (length(unknown_img_ani) == 0) {
                     "0 unknown animal_id(s)"
                 } else {
                     paste0(length(unknown_img_ani), " unknown: ",
                            paste(unknown_img_ani, collapse = ", "))
                 }),
        make_row("Edge flags in fibres.csv are 0 or 1",
                 bad_edge == 0,
                 paste(bad_edge, "invalid edge flag(s)")),
        make_row("Image areas are finite and positive",
                 bad_img_ar == 0,
                 paste(bad_img_ar, "invalid image area(s)")),
        make_row("Fibre areas are finite and non-negative",
                 neg_areas == 0,
                 paste(neg_areas, "negative or non-finite area(s)"),
                 warn_only = TRUE),
        make_row("Inner-region area column (inner_area_um2) is present",
                 has_inner,
                 if (has_inner) "present" else "absent (myelin_g and inner-tongue outcomes will be NA)",
                 warn_only = TRUE)
    )

    if (!is.null(tables$unmyelinated)) {
        unm <- tables$unmyelinated
        dup_unm      <- sum(duplicated(unm[c("image_id", "axon_id")]))
        unk_unm_img  <- setdiff(unique(unm$image_id), img$image_id)
        known_unm    <- unm$image_id %in% img$image_id
        n_unm_mis    <- sum(known_unm & !((img_ani_map[unm$image_id] == unm$animal_id) %in% TRUE))
        bad_unm_edge <- sum(!(unm$edge %in% c(0, 1)))
        bad_unm_area <- sum(!is.finite(unm$axon_area_um2) | unm$axon_area_um2 <= 0)
        rows <- c(rows, list(
            make_row("Unmyelinated axon IDs are unique within each image",
                     dup_unm == 0, paste(dup_unm, "duplicate(s)")),
            make_row("Every unmyelinated image_id exists in images.csv",
                     length(unk_unm_img) == 0,
                     if (length(unk_unm_img) == 0) {
                         "0 unknown image_id(s)"
                     } else {
                         paste0(length(unk_unm_img), " unknown: ",
                                paste(unk_unm_img, collapse = ", "))
                     }),
            make_row("Every unmyelinated animal_id agrees with images.csv",
                     n_unm_mis == 0, paste(n_unm_mis, "mismatch(es)")),
            make_row("Edge flags in unmyelinated.csv are 0 or 1",
                     bad_unm_edge == 0, paste(bad_unm_edge, "invalid edge flag(s)")),
            make_row("Unmyelinated axon areas are finite and positive",
                     bad_unm_area == 0, paste(bad_unm_area, "invalid area(s)"))
        ))
    }

    if ("unmyelinated_traced" %in% names(img)) {
        bad_ut <- sum(!(img$unmyelinated_traced %in% c(0, 1)))
        rows <- c(rows, list(
            make_row("Unmyelinated-traced flags in images.csv are 0 or 1",
                     bad_ut == 0, paste(bad_ut, "invalid unmyelinated_traced flag(s)"))
        ))
        if (!is.null(tables$unmyelinated)) {
            unm <- tables$unmyelinated
            img_ut_map <- stats::setNames(img$unmyelinated_traced, img$image_id)
            n_untraced_img <- sum(
                unm$image_id %in% img$image_id & !(img_ut_map[unm$image_id] %in% 1)
            )
            rows <- c(rows, list(
                make_row(
                    "Every unmyelinated axon belongs to an image with unmyelinated_traced == 1",
                    n_untraced_img == 0,
                    paste(n_untraced_img, "unmyelinated row(s) in untraced image(s)")
                )
            ))
        }
    }

    dplyr::bind_rows(rows)
}
