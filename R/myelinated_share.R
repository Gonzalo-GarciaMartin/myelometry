# ==============================================================================
# R/myelinated_share.R — share of myelinated axons and all-axon distribution
# ==============================================================================
# Requires `unmyelinated.csv`. Only complete myelinated
# fibres and non-edge unmyelinated axons contribute diameters; edge profiles of
# both classes enter the counting-frame densities with `edge_weight`.
# Needs stats.R (group_diff), size_distribution.R (share_diff, size_class_edges,
# size_class_shares, size_class_share_tests, open_class_labels), curve.R
# (curve_axons), and plots_relationship.R (x_upper).
# ==============================================================================


#' Subset images to those where unmyelinated axons were traced
#'
#' When `images` includes an `unmyelinated_traced` (0/1) column, returns only
#' rows with `unmyelinated_traced == 1`; otherwise returns `images` unchanged.
#'
#' @param images Images metadata tibble, or `NULL`.
#' @return Filtered `images` tibble, or `images` unchanged.
unmyelinated_image_subset <- function(images) {
    if (is.null(images) || !"unmyelinated_traced" %in% names(images)) {
        return(images)
    }
    dplyr::filter(images, .data$unmyelinated_traced %in% 1)
}


#' Check unmyelinated tracing coverage across images
#'
#' Verifies whether unmyelinated axons were traced across all images or on a
#' declared subset (`unmyelinated_traced` 0/1 column in `images`). When the
#' `unmyelinated_traced` column is present, reports how many images are marked
#' `unmyelinated_traced = 1` (`"WARN"` if 0, `"PASS"` otherwise). When the
#' column is absent, checks how many images have at least one valid row in
#' `unmyelinated` (`"PASS"` if all images are covered, `"WARN"` if any image has
#' zero rows, advising to add `unmyelinated_traced` if tracing was performed on
#' a subset).
#'
#' @param unmyelinated Unmyelinated axon tibble (`image_id`, `axon_area_um2`,
#'   `edge`), or `NULL`.
#' @param images Images metadata tibble (`image_id`, and optionally
#'   `unmyelinated_traced`).
#' @return A one-row tibble (`check`, `status`, `detail`), or `NULL` if
#'   `unmyelinated` is `NULL`.
unmyelinated_coverage_check <- function(unmyelinated, images) {
    if (is.null(unmyelinated)) {
        return(NULL)
    }
    check_name <- "Unmyelinated tracing coverage across images"
    n_tot <- nrow(images)

    if ("unmyelinated_traced" %in% names(images)) {
        n_traced <- sum(images$unmyelinated_traced %in% 1, na.rm = TRUE)
        status   <- if (n_traced == 0L) "WARN" else "PASS"
        detail   <- sprintf("%d of %d image(s) marked unmyelinated_traced = 1", n_traced, n_tot)
    } else {
        valid <- unmyelinated |>
            dplyr::filter(
                is.finite(.data$axon_area_um2),
                .data$axon_area_um2 > 0,
                .data$edge %in% c(0, 1)
            )
        traced_imgs <- unique(as.character(valid$image_id))
        n_missing   <- sum(!(as.character(images$image_id) %in% traced_imgs))
        if (n_missing == 0L) {
            status <- "PASS"
            detail <- sprintf("All %d image(s) contain traced unmyelinated axons", n_tot)
        } else {
            status <- "WARN"
            detail <- sprintf(
                "%d of %d image(s) have 0 rows in unmyelinated.csv; if unmyelinated axons were traced on a subset of images, add unmyelinated_traced (0/1) to images.csv so myelinated fibres are restricted to the same subset",
                n_missing, n_tot
            )
        }
    }

    tibble::tibble(check = check_name, status = status, detail = detail)
}


#' Per-animal myelinated share and myelinated / unmyelinated axon densities
#'
#' Computes per-image densities `(n_complete + edge_weight * n_edge) / area_um2`
#' for both myelinated fibres (from `per_image`) and unmyelinated axons (from
#' `unmyelinated`), averages them per animal, and derives the percentage of
#' myelinated axons as `100 * density_myel / (density_myel + density_unmy)`.
#' Non-edge counts (`n_myelinated`, `n_unmyelinated`), edge counts
#' (`n_myel_edge`, `n_unmy_edge`), and per-animal border-touching percentages
#' (`edge_pct_myel`, `edge_pct_unmy`) are also reported.
#'
#' @param per_image Per-image summary tibble (`animal_id`, `image_id`,
#'   `n_complete`, `n_edge`).
#' @param unmyelinated Unmyelinated axon tibble (`animal_id`, `image_id`,
#'   `axon_area_um2`, `edge`), or `NULL`.
#' @param images Images metadata tibble (`image_id`, `animal_id`, `area_um2`).
#' @param animals Animals metadata tibble (`animal_id`, `group`).
#' @param edge_weight Weight given to edge profiles in density (default 0.5).
#' @return One row per animal, or `NULL` if `unmyelinated` is `NULL`.
myelinated_share <- function(per_image, unmyelinated, images, animals,
                             edge_weight = 0.5) {
    if (is.null(unmyelinated)) {
        return(NULL)
    }
    stopifnot(is.numeric(edge_weight), length(edge_weight) == 1L,
              is.finite(edge_weight), edge_weight >= 0)
    if (any(!is.finite(images$area_um2) | images$area_um2 <= 0)) {
        stop("images$area_um2 must be finite and positive.")
    }
    traced_images <- unmyelinated_image_subset(images)
    traced_ids    <- as.character(traced_images$image_id)

    unmy_valid <- unmyelinated |>
        dplyr::filter(
            is.finite(.data$axon_area_um2),
            .data$axon_area_um2 > 0,
            .data$edge %in% c(0, 1),
            as.character(.data$image_id) %in% traced_ids
        ) |>
        dplyr::mutate(
            animal_id = as.character(.data$animal_id),
            image_id  = as.character(.data$image_id)
        )

    unmy_counts <- unmy_valid |>
        dplyr::group_by(.data$animal_id, .data$image_id) |>
        dplyr::summarise(
            n_unmy_complete = sum(.data$edge == 0),
            n_unmy_edge     = sum(.data$edge == 1),
            .groups         = "drop"
        )

    img_myel <- per_image |>
        dplyr::mutate(
            animal_id = as.character(.data$animal_id),
            image_id  = as.character(.data$image_id)
        ) |>
        dplyr::select("animal_id", "image_id", "n_complete", "n_edge")

    per_img <- traced_images |>
        dplyr::mutate(
            animal_id = as.character(.data$animal_id),
            image_id  = as.character(.data$image_id)
        ) |>
        dplyr::select("animal_id", "image_id", "area_um2") |>
        dplyr::left_join(img_myel,    by = c("animal_id", "image_id")) |>
        dplyr::left_join(unmy_counts, by = c("animal_id", "image_id")) |>
        dplyr::mutate(
            dplyr::across(
                c("n_complete", "n_edge", "n_unmy_complete", "n_unmy_edge"),
                ~ dplyr::coalesce(.x, 0L)
            ),
            density_myel = (.data$n_complete + edge_weight * .data$n_edge) / .data$area_um2,
            density_unmy = (.data$n_unmy_complete + edge_weight * .data$n_unmy_edge) / .data$area_um2
        )

    mean_or_na <- function(x) {
        fin <- x[is.finite(x)]
        if (length(fin) == 0L) NA_real_ else mean(fin)
    }

    per_ani <- per_img |>
        dplyr::group_by(.data$animal_id) |>
        dplyr::summarise(
            n_images       = dplyr::n(),
            n_myelinated   = sum(.data$n_complete),
            n_myel_edge    = sum(.data$n_edge),
            n_unmyelinated = sum(.data$n_unmy_complete),
            n_unmy_edge    = sum(.data$n_unmy_edge),
            density_myel   = mean_or_na(.data$density_myel),
            density_unmy   = mean_or_na(.data$density_unmy),
            .groups        = "drop"
        ) |>
        dplyr::mutate(
            pct_myel = ifelse(
                .data$density_myel + .data$density_unmy > 0,
                100 * .data$density_myel / (.data$density_myel + .data$density_unmy),
                NA_real_
            ),
            edge_pct_myel = ifelse(
                .data$n_myelinated + .data$n_myel_edge > 0,
                100 * .data$n_myel_edge / (.data$n_myelinated + .data$n_myel_edge),
                NA_real_
            ),
            edge_pct_unmy = ifelse(
                .data$n_unmyelinated + .data$n_unmy_edge > 0,
                100 * .data$n_unmy_edge / (.data$n_unmyelinated + .data$n_unmy_edge),
                NA_real_
            )
        )

    animals |>
        dplyr::select("animal_id", "group") |>
        dplyr::mutate(aid_chr = as.character(.data$animal_id)) |>
        dplyr::left_join(per_ani, by = c("aid_chr" = "animal_id")) |>
        dplyr::select(-"aid_chr")
}


#' Check whether the border-touching share of unmyelinated axons matches field geometry
#'
#' Computes the observed percentage of `edge == 1` among valid unmyelinated
#' profiles and compares it against a conservative square-field geometric lower
#' bound `1 - (1 - min(d / L, 1))^2`, where `L = sqrt(area_um2)` and
#' `d = 2 * sqrt(axon_area_um2 / pi)` are evaluated on non-edge axons when
#' available. A square minimises the perimeter-to-area ratio among rectangles of
#' area `area_um2`, and requiring an axon's centre within `d / 2` of a boundary
#' gives a lower fraction than full outline-border intersection, so datasets
#' that outline border-touching unmyelinated axons normally exceed this bound.
#' Emits a non-blocking `"WARN"` (never `"FAIL"`) when at least `min_axons`
#' profiles are present and the observed edge share falls below
#' `min_ratio * expected`.
#'
#' @param unmyelinated Unmyelinated axon tibble (`animal_id`, `image_id`,
#'   `axon_area_um2`, `edge`), or `NULL`.
#' @param images Images metadata tibble (`animal_id`, `image_id`, `area_um2`).
#' @param min_axons Minimum number of valid unmyelinated profiles required before
#'   emitting a warning (default `20L`).
#' @param min_ratio Warning threshold expressed as a fraction of the geometric
#'   lower bound (default `0.5`).
#' @return A one-row tibble (`check`, `status`, `detail`), or `NULL` if
#'   `unmyelinated` is `NULL`.
unmyelinated_edge_check <- function(unmyelinated, images,
                                    min_axons = 20L, min_ratio = 0.5) {
    if (is.null(unmyelinated)) {
        return(NULL)
    }
    stopifnot(
        is.numeric(min_axons), length(min_axons) == 1L,
        is.finite(min_axons), min_axons >= 1,
        is.numeric(min_ratio), length(min_ratio) == 1L,
        is.finite(min_ratio), min_ratio > 0, min_ratio <= 1
    )

    check_name <- "Unmyelinated border-touching share matches field geometry"

    traced_images <- unmyelinated_image_subset(images)
    img_area <- traced_images |>
        dplyr::mutate(
            animal_id = as.character(.data$animal_id),
            image_id  = as.character(.data$image_id)
        ) |>
        dplyr::select("animal_id", "image_id", "area_um2")

    valid <- unmyelinated |>
        dplyr::filter(
            is.finite(.data$axon_area_um2),
            .data$axon_area_um2 > 0,
            .data$edge %in% c(0, 1)
        ) |>
        dplyr::mutate(
            animal_id = as.character(.data$animal_id),
            image_id  = as.character(.data$image_id)
        ) |>
        dplyr::left_join(img_area, by = c("animal_id", "image_id")) |>
        dplyr::filter(is.finite(.data$area_um2), .data$area_um2 > 0)

    if (nrow(valid) == 0L) {
        return(tibble::tibble(
            check  = check_name,
            status = "PASS",
            detail = "0 valid unmyelinated profiles with finite image area"
        ))
    }

    obs_pct   <- 100 * mean(valid$edge == 1)
    size_rows <- if (any(valid$edge == 0)) dplyr::filter(valid, .data$edge == 0) else valid
    diam      <- 2 * sqrt(size_rows$axon_area_um2 / pi)
    side      <- sqrt(size_rows$area_um2)
    exp_pct   <- 100 * mean(1 - (1 - pmin(diam / side, 1))^2)

    if (nrow(valid) < min_axons) {
        return(tibble::tibble(
            check  = check_name,
            status = "PASS",
            detail = sprintf(
                "%.1f%% edge observed (n = %d; < %d profiles, geometry check not triggered)",
                obs_pct, nrow(valid), as.integer(min_axons)
            )
        ))
    }

    warn <- is.finite(exp_pct) && exp_pct > 0 && obs_pct < min_ratio * exp_pct
    status <- if (warn) "WARN" else "PASS"
    detail <- if (warn) {
        sprintf(
            "%.1f%% edge observed vs %.1f%% geometric lower bound (n = %d; border-touching unmyelinated axons may be under-outlined)",
            obs_pct, exp_pct, nrow(valid)
        )
    } else {
        sprintf(
            "%.1f%% edge observed (geometric lower bound %.1f%%; n = %d)",
            obs_pct, exp_pct, nrow(valid)
        )
    }

    tibble::tibble(check = check_name, status = status, detail = detail)
}


#' Group comparisons of myelinated percentage and unmyelinated axon density
#'
#' Runs Welch t-tests on animal-level `pct_myel` and `density_unmy`, with Holm
#' adjustment across the two outcomes unique to the unmyelinated dataset
#' (myelinated fibre density is already tested with Holm adjustment in Table 7.1).
#'
#' @param share_df Output tibble from `myelinated_share()`.
#' @return Tibble with `key`, `Outcome`, `reference_mean`, `other_mean`, `diff`,
#'   `ci_low`, `ci_high`, `p`, `p_holm`, or `NULL` if `share_df` is `NULL`.
myelinated_share_tests <- function(share_df) {
    if (is.null(share_df)) {
        return(NULL)
    }
    tested <- dplyr::filter(share_df, !is.na(.data$group))
    if (!is.factor(tested$group)) {
        tested$group <- factor(tested$group)
    }

    outcomes <- tibble::tribble(
        ~key,           ~Outcome,
        "pct_myel",     "Myelinated axons (% of axons)",
        "density_unmy", "Unmyelinated axon density (axons/\u00b5m\u00b2)"
    )

    res <- purrr::map(outcomes$key, function(k) {
        dplyr::mutate(share_diff(tested[[k]], tested$group), key = k)
    }) |>
        purrr::list_rbind()

    out <- dplyr::left_join(outcomes, res, by = "key")
    out$p_holm <- NA_real_
    idx <- is.finite(out$p)
    if (any(idx)) {
        out$p_holm[idx] <- stats::p.adjust(out$p[idx], method = "holm")
    }
    out
}


#' Smooth additive per-animal density curves for all non-edge axons
#'
#' Computes each animal's log-scale kernel density estimate (`bw = "nrd0"`) over
#' all non-edge axons, then decomposes it additively into `Myelinated` and
#' `Unmyelinated` components using the same per-animal bandwidth so the two
#' shares sum to `total` at every grid point before averaging across animals in
#' each group.
#'
#' @param axons Tibble from `curve_axons()` (`animal_id`, `group`, `axon_diam`,
#'   `myelinated`).
#' @param x_max Right edge of the evaluation grid (um).
#' @param bin_um Reference bin width (um) for percentage scaling (default 0.1).
#' @param n_grid Number of evenly spaced grid points on `[0, x_max]`.
#' @return Tibble with `group`, `x`, `Myelinated`, `Unmyelinated`, `total`,
#'   `sd`, and `n_animals`.
all_axons_density_summary <- function(axons, x_max, bin_um = 0.1, n_grid = 256L) {
    d <- dplyr::filter(axons, !is.na(.data$group), is.finite(.data$axon_diam),
                       .data$axon_diam > 0)
    grp_lvls <- if (is.factor(d$group)) {
        levels(d$group)
    } else {
        sort(unique(as.character(d$group)))
    }
    if (nrow(d) == 0L || !is.finite(x_max) || x_max <= 0) {
        return(tibble::tibble(
            group        = factor(character(), levels = grp_lvls),
            x            = numeric(),
            Myelinated   = numeric(),
            Unmyelinated = numeric(),
            total        = numeric(),
            sd           = numeric(),
            n_animals    = integer()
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
            sub_df <- dplyr::filter(d, as.character(.data$animal_id) == aid)
            vals   <- sub_df$axon_diam
            lv     <- log(vals)
            ok     <- length(lv) >= 2L && is.finite(stats::sd(lv)) && stats::sd(lv) > 0
            if (ok) {
                is_m   <- sub_df$myelinated == 1L
                lo_log <- log(max(min(vals) * 0.5, 1e-4))
                hi_log <- log(max(x_max, max(vals)))
                kd_tot <- stats::density(lv, from = lo_log, to = hi_log,
                                         n = 512L, bw = "nrd0")
                bw_h   <- kd_tot$bw
                interp_kd <- function(kd, weight) {
                    lin_x <- exp(kd$x)
                    lin_y <- (kd$y / lin_x) * 100 * bin_um * weight
                    ifelse(
                        xs <= 0, 0,
                        stats::approx(lin_x, lin_y, xout = xs, yleft = 0, yright = 0)$y
                    )
                }
                myel_y <- if (any(is_m) && is.finite(bw_h) && bw_h > 0) {
                    kd_m <- stats::density(lv[is_m], from = lo_log, to = hi_log,
                                           n = 512L, bw = bw_h)
                    interp_kd(kd_m, mean(is_m))
                } else {
                    rep(0, length(xs))
                }
                unmy_y <- if (any(!is_m) && is.finite(bw_h) && bw_h > 0) {
                    kd_u <- stats::density(lv[!is_m], from = lo_log, to = hi_log,
                                           n = 512L, bw = bw_h)
                    interp_kd(kd_u, mean(!is_m))
                } else {
                    rep(0, length(xs))
                }
                tot_y <- myel_y + unmy_y
            } else {
                zeros  <- rep(0, length(xs))
                myel_y <- zeros
                unmy_y <- zeros
                tot_y  <- zeros
            }
            tibble::tibble(
                animal_id = aid,
                group     = grp,
                x         = xs,
                myel      = myel_y,
                unmy      = unmy_y,
                total     = tot_y
            )
        }
    ) |>
        purrr::list_rbind()

    per_ani |>
        dplyr::group_by(.data$group, .data$x) |>
        dplyr::summarise(
            n_animals    = dplyr::n(),
            sd           = if (dplyr::n() > 1L) stats::sd(.data$total) else 0,
            Myelinated   = mean(.data$myel),
            Unmyelinated = mean(.data$unmy),
            total        = mean(.data$total),
            .groups      = "drop"
        ) |>
        dplyr::mutate(group = factor(.data$group, levels = grp_lvls)) |>
        dplyr::select("group", "x", "Myelinated", "Unmyelinated", "total", "sd", "n_animals") |>
        dplyr::arrange(.data$group, .data$x)
}


#' Size distribution of all non-edge axons (myelinated + unmyelinated) per animal
#'
#' Excludes edge profiles in both sets because cut outlines do not have valid
#' diameters. Within each animal, percentages across all diameter classes add up
#' to 100%. Group comparisons per size class use Welch t-tests on animal
#' percentages with Holm adjustment across the classes.
#'
#' @inheritParams curve_axons
#' @param bin_um Distribution bin width (um).
#' @param inner_edges Increasing finite class borders (um), or `NULL` for auto.
#' @param x_max Right edge of the x-axis (um), or `NULL` for `x_upper()`.
#' @param n_classes Number of open-ended classes if `inner_edges` is `NULL`.
#' @return List `bin_um`, `x_max`, `edges`, `labels`, `density_summary`,
#'   `class_shares`, `class_tests`, or `NULL` if `unmyelinated` is `NULL`.
all_axons_distribution <- function(fibres, unmyelinated, animals, bin_um = 0.1,
                                   inner_edges = NULL, x_max = NULL,
                                   n_classes = 5L, images = NULL) {
    if (is.null(unmyelinated)) {
        return(NULL)
    }
    stopifnot(is.numeric(bin_um), length(bin_um) == 1L, is.finite(bin_um), bin_um > 0)
    if (!is.null(x_max)) {
        stopifnot(is.numeric(x_max), length(x_max) == 1L, is.finite(x_max), x_max > 0)
    }
    axons <- curve_axons(fibres, unmyelinated, animals, images = images)

    data_x_max <- x_upper(axons$axon_diam, step = bin_um)
    x_max <- if (is.null(x_max)) data_x_max else max(c(x_max, data_x_max), na.rm = TRUE)
    if (is.null(inner_edges)) {
        inner_edges <- size_class_edges(axons$axon_diam, bin_um = bin_um,
                                        n_classes = n_classes, x_max = x_max)
    }

    density_summary <- all_axons_density_summary(axons, x_max = x_max, bin_um = bin_um)
    class_shares <- size_class_shares(axons, "axon_diam", inner_edges)
    class_tests  <- size_class_share_tests(class_shares)

    list(
        bin_um          = bin_um,
        x_max           = x_max,
        edges           = inner_edges,
        labels          = open_class_labels(inner_edges),
        density_summary = density_summary,
        class_shares    = dplyr::mutate(class_shares, size_class = as.character(.data$size_class)),
        class_tests     = dplyr::mutate(class_tests,  size_class = as.character(.data$size_class))
    )
}
