# =============================================================================
# R/measures.R — derive circle-equivalent diameters, g-ratios and thicknesses
# =============================================================================

#' Add morphometric measures derived from segmented areas
#'
#' Computes circle-equivalent diameters (`d = 2 * sqrt(A / pi)`), g-ratios,
#' compact-myelin thickness, and inner-tongue thickness and fraction. When
#' `inner_area_um2` is absent, inner-region and compact-myelin measures are
#' set to `NA_real_`.
#'
#' @param fibres Data frame / tibble containing at least `axon_area_um2` and
#'   `fibre_area_um2`, and optionally `inner_area_um2`.
#' @return `fibres` with added columns `axon_diam`, `inner_diam`, `fibre_diam`,
#'   `axon_g`, `myelin_g`, `myelin_thickness`, `tongue_thickness`, `tongue_frac`.
add_measures <- function(fibres) {
    area_to_diam <- function(a) {
        out <- rep(NA_real_, length(a))
        ok  <- is.finite(a) & a >= 0
        out[ok] <- 2 * sqrt(a[ok] / pi)
        out
    }
    has_inner <- "inner_area_um2" %in% names(fibres)

    axon_diam  <- area_to_diam(fibres$axon_area_um2)
    fibre_diam <- area_to_diam(fibres$fibre_area_um2)
    axon_g     <- dplyr::if_else(
        is.finite(fibre_diam) & fibre_diam > 0 & is.finite(axon_diam),
        axon_diam / fibre_diam,
        NA_real_
    )

    if (has_inner) {
        inner_diam <- area_to_diam(fibres$inner_area_um2)
        myelin_g   <- dplyr::if_else(
            is.finite(fibre_diam) & fibre_diam > 0 & is.finite(inner_diam),
            inner_diam / fibre_diam,
            NA_real_
        )
        myelin_thickness <- dplyr::if_else(
            is.finite(fibre_diam) & is.finite(inner_diam),
            (fibre_diam - inner_diam) / 2,
            NA_real_
        )
        # A fibre whose inner region is not larger than its axon has no inner
        # tongue: kept with 0 (a negative inner tongue can only come from how
        # the two outlines were drawn).
        tongue_thickness <- dplyr::if_else(
            is.finite(inner_diam) & is.finite(axon_diam),
            pmax(0, (inner_diam - axon_diam) / 2),
            NA_real_
        )
        tongue_frac <- dplyr::if_else(
            is.finite(fibres$inner_area_um2) &
                fibres$inner_area_um2 > 0 &
                is.finite(fibres$axon_area_um2) &
                fibres$axon_area_um2 >= 0,
            pmax(0, (fibres$inner_area_um2 - fibres$axon_area_um2) /
                     fibres$inner_area_um2),
            NA_real_
        )
    } else {
        n <- nrow(fibres)
        inner_diam       <- rep(NA_real_, n)
        myelin_g         <- rep(NA_real_, n)
        myelin_thickness <- rep(NA_real_, n)
        tongue_thickness <- rep(NA_real_, n)
        tongue_frac      <- rep(NA_real_, n)
    }

    dplyr::mutate(
        fibres,
        axon_diam        = axon_diam,
        inner_diam       = inner_diam,
        fibre_diam       = fibre_diam,
        axon_g           = axon_g,
        myelin_g         = myelin_g,
        myelin_thickness = myelin_thickness,
        tongue_thickness = tongue_thickness,
        tongue_frac      = tongue_frac
    )
}
