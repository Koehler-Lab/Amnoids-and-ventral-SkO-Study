# Amnioid-on-chip: GFP-high epithelium area (Extended Data Fig. 8j)

Code, per-chip values and sample images for the quantification shown in Extended Data
Fig. 8j: the area of reporter-bright ("GFP-high") epithelium in amnioids grown on chip,
with and without CHIR99021, measured from live confocal z-stacks.

**Result reproduced by this repository:** CHIR-treated chips have a larger GFP-high
epithelium area than control chips of the same batch (median 5.3-fold; 5.1-, 5.1- and
5.6-fold in batches #1, #2 and #3; 12 control and 10 CHIR chips; two-sided permutation
test within batch, p = 2 x 10^-5).

## Contents

```
scripts/
  1a_reduce_projection.py     raw .nd2  ->  maximum projection per chip
  1b_reduce_stack.py          raw .nd2  ->  small GFP z-stack per chip (TJP1-GFP chips)
  2_measure_gfp_high_area.py  reduced files  ->  GFP-high area per chip (mm2)
  3_plot_panel.py             per-chip table ->  statistics and violin plot
data/
  ExtDataFig8j_chip_values.csv   the 22 chips of the panel (same values as the Source Data)
  plate_map.csv                  condition of every chip on the three plates
  sample/                        four real chips, to run step 2 (see below)
expected_output/                 what the commands below should produce
requirements.txt
```

## Installation

Python 3.10 or later.

```
pip install -r requirements.txt
```

## Quick start

**1. Reproduce the panel and its statistics from the per-chip table** (a few seconds):

```
python scripts/3_plot_panel.py
```

writes `results/ExtDataFig8j_violin.png`, `.svg` and `ExtDataFig8j_statistics.csv`.

**2. Run the image measurement on the sample chips** (a few seconds):

```
python scripts/2_measure_gfp_high_area.py dsp \
    --projections data/sample/batch3_DSP-GFP_d28/projections \
    --plate-reference data/sample/batch3_DSP-GFP_d28/plate_reference.npz \
    --batch "Batch #3" --plate-map data/plate_map.csv \
    --out results/sample_batch3.csv --qc results/sample_batch3_qc.png

python scripts/2_measure_gfp_high_area.py tjp1 \
    --stacks data/sample/batch1_TJP1-GFP_d25/stacks \
    --projections data/sample/batch1_TJP1-GFP_d25/projections \
    --plate-reference data/sample/batch1_TJP1-GFP_d25/plate_reference.json \
    --batch "Batch #1" --plate-map data/plate_map.csv \
    --out results/sample_batch1.csv --qc results/sample_batch1_qc.png
```

The areas in the two output tables equal those of the same chips in
`data/ExtDataFig8j_chip_values.csv` (to the four decimals given there). The `--qc` images
show each chip with the GFP-high region outlined in yellow.

## Full pipeline from raw images

The raw Nikon `.nd2` files (10-28 GB each) are not in this repository; see *Data
availability* in the paper.

```
# step 1, per plate: reduce the raw file (reads one frame at a time; restartable)
python scripts/1a_reduce_projection.py plate.nd2 reduced/batch3/projections 2
python scripts/1b_reduce_stack.py      plate.nd2 reduced/batch1/stacks 4      # TJP1-GFP plates only

# step 2, per plate: measure all chips of the plate together
python scripts/2_measure_gfp_high_area.py dsp  --projections reduced/batch3/projections \
    --batch "Batch #3" --plate-map data/plate_map.csv --out batch3.csv
python scripts/2_measure_gfp_high_area.py tjp1 --stacks reduced/batch1/stacks \
    --projections reduced/batch1/projections \
    --batch "Batch #1" --plate-map data/plate_map.csv --out batch1.csv

# step 3: pool the batches
python scripts/3_plot_panel.py batch1.csv batch2.csv batch3.csv
```

Step 1 expects one named stage position per chip, channel order GFP, RFP, transmitted
light, and frames stored position by position (see the script headers).

## Method

**Samples.** Amnioids on chip from three batches; one chip is one data point.

| Batch | Cell line | Reporter | Day 0 | Imaged | Control chips | CHIR chips |
|---|---|---|---|---|---|---|
| #1 | 1 | TJP1-GFP | 19 Jul 2024 | day 25 | 2 | 3 |
| #2 | 1 | TJP1-GFP | 19 Jul 2024 | day 25 | 2 | 3 |
| #3 | 3 | DSP-GFP | 14 Aug 2026 | day 28 | 8 | 4 |

CHIR chips are the positions labelled "d19 CHIR" at acquisition (3 uM CHIR99021 from day 19).
Batches #1 and #2 are two plates of the same differentiation. Each plate holds 12 chips; chips
with other treatments or organoid types (`Other (not in panel)` in `plate_map.csv`) are not
plotted, but they are part of the plate-level background estimates described below.

**Imaging.** Live confocal z-stacks, 10x objective, 5 um z step, one tiled field per chip
(1.7 um pixels).

**GFP-high epithelium area.** The area of the maximum projection in which the reporter
is clearly above background and the bright region is at least 50 um wide.

* *DSP-GFP (batch #3).* Maximum projection, binned to 3.5 um pixels. Each chip is divided
  by the median image of the 12 chips of the plate, which removes medium autofluorescence,
  chip walls and tile shading; remaining column and row offsets (tile seams) are removed by
  dividing by the column and row medians inside the chip. The ratio (1 = background) is
  smoothed with a 15 um Gaussian; pixels more than 15% above background are kept.
* *TJP1-GFP (batches #1 and #2).* GFP stack binned to 6.8 um pixels, smoothed with a
  one-voxel Gaussian, dark level (5th percentile) subtracted, maximum projection. The signal
  is divided by its median inside the central chamber (between the two rows of posts, found
  in the transmitted-light image) and smoothed with a 15 um Gaussian. Pixels are kept when
  they exceed the plate median + 4 robust standard deviations (1.4826 x median absolute
  deviation), both taken over the analysed region of all 12 chips of the plate. The analysed
  region is the chamber plus the adjoining part of the side channels.
* *Both.* The kept pixels are opened with a disk of 25 um radius, so that only regions at
  least 50 um wide remain, and the remaining area is reported in mm2.

The two reporters and background models give areas on different scales, so each chip is
expressed as **fold of the median control chip of its own batch** before pooling.

**Statistics.** Two-sided exact permutation test: treatment labels are permuted within
each batch (all 49,500 arrangements), and the statistic is the sum over batches of the
difference in mean log2 fold between CHIR and control chips.

**Plot.** Log2 axis. Violins are Gaussian kernel density estimates of the log2 values,
drawn two bandwidths beyond the data; solid lines are medians, dotted lines quartiles; one
dot per chip, coloured by batch. One control chip of batch #1 has no GFP-high area: it is
drawn as an open dot at "0" below an axis break, is left out of the violin, and enters the
test at the display floor (0.125-fold).

## Data files

`data/ExtDataFig8j_chip_values.csv`: one row per chip.

| Column | Meaning |
|---|---|
| `batch` | Batch #1, #2 or #3 |
| `cell_line` | cell line number as used in the paper |
| `reporter` | TJP1-GFP or DSP-GFP |
| `imaging_day` | day of differentiation at imaging |
| `chip` | position on the plate (row A-C, column 1-4) |
| `condition` | Control or CHIR |
| `GFP_high_area_mm2` | GFP-high epithelium area |
| `fold_of_batch_control` | area / median area of the control chips of the same batch |

`data/sample/`: reduced images of four chips, as written by step 1 (unused arrays removed
to keep the files small), with the plate-level values needed to measure them without the
other chips of their plates.

| Folder | Chips | Files |
|---|---|---|
| `batch3_DSP-GFP_d28/` | B1 (control), A3 (CHIR) | `projections/*.npz` (`gfp_max`, `px_um`, `name`); `plate_reference.npz` = median image of the 12 chips of the plate |
| `batch1_TJP1-GFP_d25/` | A2 (control), B3 (CHIR) | `stacks/*.npz` (`g`, `px_um`, `z_um`); `projections/*.npz` (`td_focus`, `px_um`, `name`); `plate_reference.json` = plate threshold |

## Checks

* Step 2, run on the reduced images of the three complete plates, returns the published
  area of all 22 chips of the panel (largest difference 0.00005 mm2, the rounding of the table).
* Step 2, run on the four sample chips with the saved plate-level values, returns the same
  areas as on the complete plates (`expected_output/sample_batch*.csv`).
* Step 3 gives the same figure from `data/ExtDataFig8j_chip_values.csv` and from the three
  plate tables of step 2 (`expected_output/ExtDataFig8j_violin.png`).

## Notes

* The measurement is an area of reporter-bright epithelium in a projection. It is not a
  measurement of epithelial thickness.
* Thresholds are relative to the background of each plate and are not comparable between
  reporters; compare chips within a batch, or as fold of the batch control.
* `1a_reduce_projection.py` and `1b_reduce_stack.py` are the scripts that were run on the
  raw files, with comments added. They cannot be run from this repository alone because
  the raw files are not included.

## Citation

Please cite the paper: *(add reference and DOI on publication)*.

## Licence

*(to be added)*
