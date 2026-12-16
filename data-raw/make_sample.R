# Builds the sample tables in data/sample/.
#
# The sample shows the input format (docs/fibre-table.md), exercises every
# quality-control category, and lets the whole workflow run on two groups with
# a known truth: Control and Hypomyelination. It is a worked test case, not a
# pitfall demonstration (that is the simulator's job in R/simulate.R).
#
# Both groups are hypothetical. They illustrate how the workflow behaves. The
# parameters were chosen to simulate a control condition and a hypomyelination
# condition, in which it is common to find thinner myelin (Nawaz et al. 2015;
# Sanz-Rodriguez et al. 2018; Kaiser et al. 2021) and fewer myelinated axons
# (Nawaz et al. 2015; Sanz-Rodriguez et al. 2018), sometimes with an enlarged
# inner tongue (Nawaz et al. 2015). The analysis does not depend on them.
#   Nawaz et al. 2015          doi:10.1016/j.devcel.2015.05.013
#   Sanz-Rodriguez et al. 2018 doi:10.1523/JNEUROSCI.3364-17.2018
#   Kaiser et al. 2021         doi:10.1523/ENEURO.0558-20.2021
#
# What differs between the groups (everything else is identical):
#   1. Thinner compact myelin: the myelin g-ratio is higher by `delta`.
#   2. A thicker inner tongue (tongue_factor).
#   3. Fewer myelinated axons: more axons, mostly small ones, stay unmyelinated
#      (Control keeps a few; the threshold also varies between animals).
#      The calibre of all axons is drawn from the same distribution in both groups.
#
# Run from the repository root (or from any working directory):
#   Rscript data-raw/make_sample.R [delta] [out_dir]
# delta defaults to 0.06; out_dir defaults to data/sample.

full_args  <- commandArgs(trailingOnly = FALSE)
file_arg   <- full_args[startsWith(full_args, "--file=")]
script_dir <- if (length(file_arg) > 0L) {
    dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = FALSE))
} else {
    file.path(getwd(), "data-raw")
}
sim_path <- file.path(normalizePath(file.path(script_dir, ".."), mustWork = FALSE),
                      "R", "simulate.R")
if (!file.exists(sim_path)) {
    sim_path <- file.path("R", "simulate.R")
}
source(sim_path)

args    <- commandArgs(trailingOnly = TRUE)
delta   <- if (length(args) >= 1L) as.numeric(args[[1L]]) else 0.06
out_dir <- if (length(args) >= 2L) args[[2L]] else file.path("data", "sample")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sim <- simulate_dataset(
    params = list(
        delta          = delta,
        tongue_factor  = 1.5,
        fail_mid_ctrl  = 0.20,
        fail_mid_other = 0.40,
        include_unmy   = TRUE,
        groups         = c("Control", "Hypomyelination")
    ),
    seed         = 20261127L,
    round_digits = 5L
)

# --- Deliberate quality-control cases, one of each, in image M1_01 ------------
# Each is a non-edge profile so that its category comes from its geometry.
qc_case <- function(id, axon, inner, fibre) {
    data.frame(
        animal_id      = "M1",
        image_id       = "M1_01",
        fibre_id       = id,
        axon_area_um2  = axon,
        inner_area_um2 = inner,
        fibre_area_um2 = fibre,
        edge           = 0L,
        stringsAsFactors = FALSE
    )
}
qc_cases <- rbind(
    qc_case("901", 0,       0,       0),        # null profile: zero areas
    qc_case("902", 0.00400, 0.01500, 0.30000),  # untraced axon: speck of an axon
    qc_case("903", 0.20000, 0.45000, 0.40000),  # impossible: inner region > fibre
    qc_case("904", 0.25000, 0.25000, 0.55000)   # complete, with no inner tongue
)
fibres <- rbind(as.data.frame(sim$fibres), qc_cases)
rownames(fibres) <- NULL

# --- Write --------------------------------------------------------------------
write_sample <- function(df, name) {
    readr::write_csv(as.data.frame(df), file.path(out_dir, name), na = "")
}
write_sample(fibres,           "fibres.csv")
write_sample(sim$animals,      "animals.csv")
write_sample(sim$images,       "images.csv")
write_sample(sim$unmyelinated, "unmyelinated.csv")

message("delta = ", delta, ": wrote ", nrow(fibres), " fibres, ",
        nrow(sim$unmyelinated), " unmyelinated axons, ",
        nrow(sim$images), " images, ", nrow(sim$animals),
        " animals to ", out_dir)
