# =============================================================================
# R/qc.R — profile classification and per-image summary
# =============================================================================

#' Classify every segmented profile into exactly one QC category
#'
#' Rules are evaluated in strict order:
#' 1. `null` — any required geometry column non-finite or <= 0, any required
#'    g-ratio non-finite, or `edge` not in `{0, 1}`.
#' 2. `untraced` — `axon_area_um2 < floor_um2` (size rule on the axon ROI,
#'    never a g-ratio cutoff, so low g-ratio fibres above the floor are kept;
#'    checked before `edge` so untraced tracing specks touching the border are
#'    not counted with `+0.5` weight in fibre density).
#' 3. `edge` — `edge == 1`.
#' 4. `impossible` — g-ratio outside the open interval `(0, 1)`.
#' 5. `complete` — everything else (the analysed population).
#'
#' @param fibres Tibble after `add_measures()`.
#' @param floor_um2 Minimum axon area (um^2) accepted as a traced axon.
#' @return `fibres` with a `category` column.
classify_profiles <- function(fibres, floor_um2) {
    if (!all(c("axon_diam", "fibre_diam", "axon_g") %in% names(fibres))) {
        stop("Run add_measures() before classify_profiles().")
    }
    has_inner <- "inner_area_um2" %in% names(fibres)

    geom_cols <- c("axon_area_um2", "fibre_area_um2", "axon_diam", "fibre_diam",
                   if (has_inner) c("inner_area_um2", "inner_diam"))

    bad_geometry <- Reduce(`|`, lapply(fibres[geom_cols],
                                       function(x) !is.finite(x) | x <= 0))
    bad_g <- if (has_inner) {
        !is.finite(fibres$axon_g) | !is.finite(fibres$myelin_g)
    } else {
        !is.finite(fibres$axon_g)
    }
    # An edge flag that is neither 0 nor 1 (e.g. NA) is also a null profile:
    # without it we cannot tell whether the outline was truncated.
    bad_edge <- !(fibres$edge %in% c(0, 1))

    impossible <- function(g) g <= 0 | g >= 1
    bad_impossible <- if (has_inner) {
        impossible(fibres$axon_g) | impossible(fibres$myelin_g)
    } else {
        impossible(fibres$axon_g)
    }

    dplyr::mutate(
        fibres,
        category = dplyr::case_when(
            bad_geometry | bad_g | bad_edge     ~ "null",
            axon_area_um2 < floor_um2           ~ "untraced",
            edge == 1                           ~ "edge",
            bad_impossible                      ~ "impossible",
            TRUE                                ~ "complete"
        )
    )
}

#' Per-animal quality-control counts and edge percentage
#'
#' Edge % is computed over real segmented fibres (complete + edge).
#'
#' @param fibres Classified fibres tibble (with `category`).
#' @param animals Animals tibble (`animal_id`, `group`).
#' @return One row per animal with QC counts and `edge_pct`.
qc_counts <- function(fibres, animals) {
    has_inner <- "inner_area_um2" %in% names(fibres)
    counts <- fibres |>
        dplyr::group_by(animal_id) |>
        dplyr::summarise(
            profiles      = dplyr::n(),
            null          = sum(category == "null"),
            edge          = sum(category == "edge"),
            untraced      = sum(category == "untraced"),
            impossible    = sum(category == "impossible"),
            complete      = sum(category == "complete"),
            inner_lt_axon = if (has_inner) {
                sum(category == "complete" & inner_diam < axon_diam)
            } else {
                NA_integer_
            },
            .groups = "drop"
        )

    animals |>
        dplyr::select(animal_id, group) |>
        dplyr::left_join(counts, by = "animal_id") |>
        dplyr::mutate(
            dplyr::across(c(profiles, null, edge, untraced, impossible, complete),
                          ~ dplyr::coalesce(.x, 0L)),
            inner_lt_axon = if (has_inner) dplyr::coalesce(inner_lt_axon, 0L) else inner_lt_axon,
            edge_pct = ifelse(complete + edge > 0,
                              edge / (complete + edge) * 100,
                              NA_real_)
        )
}

#' Summarise every image
#'
#' Starts from `images` so an image with zero fibres still appears with counts
#' of 0 and `mean_axon_g = NA_real_`.
#'
#' @param complete_fibres Tibble of complete fibres.
#' @param all_fibres Tibble of all classified fibres (for `n_edge`).
#' @param images Images tibble (`image_id`, `animal_id`, `area_um2`).
#' @param edge_weight Weight given to edge fibres in density (default 0.5,
#'   approximating a counting frame).
#' @return One row per image with `animal_id`, `image_id`, `n_complete`,
#'   `n_edge`, `mean_axon_g`, and `density`.
image_summary <- function(complete_fibres, all_fibres, images,
                          edge_weight = 0.5) {
    edge_counts <- all_fibres |>
        dplyr::group_by(animal_id, image_id) |>
        dplyr::summarise(n_edge = sum(category == "edge"), .groups = "drop")

    comp_stats <- complete_fibres |>
        dplyr::mutate(animal_id = as.character(animal_id)) |>
        dplyr::group_by(animal_id, image_id) |>
        dplyr::summarise(
            n_complete  = dplyr::n(),
            mean_axon_g = mean(axon_g),
            .groups = "drop"
        )

    images |>
        dplyr::select(animal_id, image_id, area_um2) |>
        dplyr::left_join(comp_stats,  by = c("animal_id", "image_id")) |>
        dplyr::left_join(edge_counts, by = c("animal_id", "image_id")) |>
        dplyr::mutate(
            dplyr::across(c(n_complete, n_edge), ~ dplyr::coalesce(.x, 0L)),
            density = (n_complete + edge_weight * n_edge) / area_um2
        ) |>
        dplyr::select(animal_id, image_id, n_complete, n_edge,
                      mean_axon_g, density)
}
