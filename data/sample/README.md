# Sample tables

Simulated tables in the input format of `docs/fibre-table.md`, with a known truth, so
that the whole workflow can be run on two groups.

- Design: 8 animals (4 Control, 4 Hypomyelination), 6 images each of 85.35 µm²
  (a 9.238 µm square frame, as in TEM at 5000x). Per image: about 95 fibres and
  97 unmyelinated axons in Control, about 38 fibres and 154 unmyelinated axons in
  Hypomyelination.
- Control: myelin g-ratio 0.75 at the median axon diameter (0.51 µm), with log-normal
  axon diameters. The g-ratio is simulated on the logit scale, so it is never clipped
  (no pile of values at a bound), it rises with diameter and flattens above about 1 µm
  (concave, as is usual in real data), and it differs between animals. A few small
  axons stay unmyelinated also in Control, in a share that varies between animals,
  so the myelination threshold d50 differs between Control animals too.
- Hypomyelination, compared with Control:
  1. the myelin g-ratio is 0.06 higher at the median diameter (thinner compact myelin);
  2. the inner tongue is 1.5 times thicker;
  3. some axons, mostly small ones, stay unmyelinated. Fewer axons are myelinated,
     and the myelinated ones are larger on average, although the calibre of all
     axons is the same in both groups.
- Both groups are hypothetical. They illustrate how the workflow behaves. The
  parameters were chosen to simulate a control condition and a hypomyelination
  condition, in which it is common to find thinner myelin (Nawaz et al. 2015;
  Sanz-Rodriguez et al. 2018; Kaiser et al. 2021) and fewer myelinated axons
  (Nawaz et al. 2015; Sanz-Rodriguez et al. 2018), sometimes with an enlarged
  inner tongue (Nawaz et al. 2015). The analysis does not depend on them.
- All parameter values (logit slope 0.55, between-animal and within-animal SD 0.12 and
  0.30 on the logit scale, underlying myelination-failure midpoint parameters
  `fail_mid_ctrl = 0.20 µm` in Control and `fail_mid_other = 0.40 µm` in Hypomyelination
  with a between-animal log-SD of 0.45 before adding the `n_unmy = 85` background
  unmyelinated axons, yielding realized per-animal logistic thresholds `d50` around
  0.38 µm in Control vs 0.67 µm in Hypomyelination) are invented for this sample; none
  comes from real data.
- Image `M1_01` holds one profile of each quality-control case, with fibre IDs
  `901` (null profile), `902` (untraced axon), `903` (impossible value: inner region
  larger than the fibre) and `904` (complete fibre with no inner tongue).
- About 10% of profiles are edge fibres.

Use them to check an installation, to see what a reader must produce, to run the
workflow end to end, and in tests. The pitfall scenarios use the simulator.

They are built by `data-raw/make_sample.R` (fixed seed). Rebuild them with
`Rscript data-raw/make_sample.R` from the repository root; an optional first
argument sets the g-ratio difference (default 0.06).
