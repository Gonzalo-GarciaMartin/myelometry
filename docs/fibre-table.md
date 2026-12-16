# Input contract: the minimal fibre table

Every step of the analysis starts from the same few tables. Any segmentation tool can
produce them; `read_aimseg()` in [`R/read_aimseg.R`](../R/read_aimseg.R) converts
AimSeg `*_Results.tsv` exports, and
[`.agents/skills/onboard-study/SKILL.md`](../.agents/skills/onboard-study/SKILL.md)
guides AI agents through converting exports from other segmentation tools. Areas are
in µm², never in pixels: convert with the image's pixel size first.

All tables are UTF-8 CSV with a header row. Identifiers are text, never numbers, so
`"007"` keeps its zeros.

## `fibres.csv`: one row per segmented profile

| Column | Type | Required | Meaning |
|---|---|---|---|
| `animal_id` | text | yes | The animal the image belongs to. Must match `animals.csv`. |
| `image_id` | text | yes | Unique across the whole dataset, not only within an animal. Must match `images.csv`. |
| `fibre_id` | text | yes | Unique within its image (for example the tool's label). |
| `axon_area_um2` | number | yes | Area of the axon outline. |
| `inner_area_um2` | number | no | Area inside the inner edge of compact myelin (axon + inner tongue). Leave the column out if the tool gives only two compartments. |
| `fibre_area_um2` | number | yes | Area inside the outer edge of the myelin sheath. |
| `edge` | 0 / 1 | yes | 1 if the profile touches the image border. |

Keep every profile the tool outlined, including empty or broken ones: quality control
classifies them, it does not expect them to be removed beforehand.

Without `inner_area_um2`, the myelin g-ratio, the myelin thickness of compact myelin
and every inner-tongue outcome cannot be computed; the analysis says so and skips them.

## `animals.csv`: one row per animal

| Column | Type | Required | Meaning |
|---|---|---|---|
| `animal_id` | text | yes | As in `fibres.csv`. |
| `group` | text | yes | Experimental group. Exactly two groups must be present (`run_analysis()` stops otherwise); the reference level (for example Control) is set in `config.yml`, not by row order. |

Extra columns (sex, age, batch) are allowed and preserved for record-keeping (ignored by the analysis).

## `images.csv`: one row per image

| Column | Type | Required | Meaning |
|---|---|---|---|
| `image_id` | text | yes | As in `fibres.csv`. Every analysed image appears here, even one with no fibres. |
| `animal_id` | text | yes | Must agree with `fibres.csv`. |
| `area_um2` | number | yes | Area of the image (or of the counting region), for densities. |
| `unmyelinated_traced` | 0 / 1 | no | 1 if unmyelinated axons were traced on this image, 0 otherwise; when omitted, all images are assumed traced when `unmyelinated.csv` is provided. |

## `unmyelinated.csv` (optional): one row per unmyelinated axon

Needed only for the myelinated share and axon densities, the size distribution of all
non-edge axons, and the myelination curve on `ln(axon diameter)` ($d_{50}$) in Section 6.
Edge profiles (`edge == 1`) enter per-image densities with the configured edge weight;
only non-edge profiles (`edge == 0`) enter diameters and the curve. Outline and include
border-touching unmyelinated axons with `edge = 1` (using the same border rule as
`fibres.csv`) so the counting-frame density rule stays symmetric across both classes;
if unmyelinated axons were traced on only a subset of images, set `unmyelinated_traced`
(`0`/`1`) in `images.csv` so both myelinated and unmyelinated counts use the exact same
image subset. Section 2.2 checks unmyelinated tracing coverage across images as well as
the observed unmyelinated edge share against field geometry, emitting a non-blocking
warning if images lack rows without `unmyelinated_traced` or if border axons appear
under-outlined.

| Column | Type | Required | Meaning |
|---|---|---|---|
| `animal_id` | text | yes | As above. |
| `image_id` | text | yes | As above. |
| `axon_id` | text | yes | Unique within its image. |
| `axon_area_um2` | number | yes | Area of the axon outline. |
| `edge` | 0 / 1 | yes | 1 if the outline touches the image border. |

## What the analysis derives from these columns

Diameters are circle-equivalent: d = 2·√(A/π).

- Axon g-ratio = axon diameter ÷ fibre diameter (primary outcome in 3-compartment segmentations).
- Myelin g-ratio = inner-region diameter ÷ fibre diameter (equivalent to the classical two-compartment g-ratio isolating compact myelin).
- Myelin thickness = (fibre diameter − inner-region diameter) ÷ 2.
- Inner-tongue thickness = (inner-region diameter − axon diameter) ÷ 2.
- Inner-tongue fraction = (inner-region area − axon area) ÷ inner-region area (clamped to 0 when inner region ≤ axon).

Each profile then falls in exactly one quality-control category: null profile, untraced
axon, edge fibre, impossible value or complete fibre. Only complete fibres are
measured. The rules and their parameters are in the analysis config.
