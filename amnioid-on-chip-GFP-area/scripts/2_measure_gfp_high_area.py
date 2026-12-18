#!/usr/bin/env python3
"""Measure the GFP-high epithelium area of every chip on one plate.

GFP-high epithelium area = area (mm2) of the maximum projection in which the reporter is
clearly above the background of the plate AND the bright region is at least 50 um wide
(morphological opening with a disk of 25 um radius).

Two reporters were imaged, and each needs its own background model:

  dsp   DSP-GFP chips (batch #3). Input: maximum projections from 1a_reduce_projection.py.
        Background = the median image of all chips on the plate (medium autofluorescence,
        chip walls and tile shading are common to all chips; the tissue is not).
        A pixel is GFP-high when the 15-um-smoothed ratio to background exceeds 1.15.

  tjp1  TJP1-GFP chips (batches #1 and #2). Input: z-stacks from 1b_reduce_stack.py plus the
        transmitted-light image from 1a_reduce_projection.py (to find the two rows of posts).
        Background = the median signal inside the central chamber of each chip.
        A pixel is GFP-high when the 15-um-smoothed relative signal exceeds
        plate median + 4 robust s.d. (s.d. = 1.4826 x median absolute deviation),
        both taken over all chips of the plate.

Both background models use every chip on the plate. To measure only some chips of a plate
(as in data/sample), pass the plate-level values saved from the full plate with
--plate-reference; write them with --save-plate-reference when running a full plate.

Examples
--------
    python 2_measure_gfp_high_area.py dsp  --projections reduced/batch3/projections \
        --batch "Batch #3" --plate-map data/plate_map.csv --out batch3_chips.csv --qc batch3_qc.png

    python 2_measure_gfp_high_area.py tjp1 --stacks reduced/batch1/stacks \
        --projections reduced/batch1/projections \
        --batch "Batch #1" --plate-map data/plate_map.csv --out batch1_chips.csv
"""
import argparse
import glob
import json
import os
import warnings

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage import morphology as mo

warnings.filterwarnings("ignore")   # scikit-image deprecation notices (see requirements.txt for tested versions)

SMOOTH_UM = 15.0          # Gaussian sigma applied to the normalised signal
OPEN_RADIUS_UM = 25.0     # opening radius: keeps bright regions at least 50 um wide
DSP_THRESHOLD = 0.15      # DSP-GFP: fraction above plate background
DSP_MIN_OBJECT_UM2 = 1e4  # DSP-GFP: smallest GFP-high object kept
TJP1_N_SD = 4.0           # TJP1-GFP: robust s.d. above the plate median
TJP1_MIN_OBJECT_PX = 10   # TJP1-GFP: specks below this many pixels are removed before opening


def chip_files(folder):
    files = sorted(glob.glob(os.path.join(folder, "P*.npz")))
    if not files:
        raise SystemExit(f"no P*.npz files in {folder}")
    return files


def well_name(path, z=None):
    """Position name as acquired, e.g. 'A3-d19CHIR'; the chip is its first two characters."""
    if z is not None and "name" in z.files:
        return str(z["name"])
    return os.path.splitext(os.path.basename(path))[0].split("_", 1)[1]


# --------------------------------------------------------------------------- DSP-GFP
def measure_dsp(proj_dir, plate_reference=None, save_plate_reference=None):
    files = chip_files(proj_dir)
    chips = [np.load(f) for f in files]
    px = float(chips[0]["px_um"])
    S = np.stack([z["gfp_max"].astype(np.float32) for z in chips])

    # plate background: median image over all chips of the plate
    if plate_reference:
        plate_median = np.load(plate_reference)["plate_median"].astype(np.float32)
    else:
        if len(files) < 6:
            print(f"WARNING: plate background estimated from only {len(files)} chips")
        plate_median = np.median(S, axis=0)
    if save_plate_reference:
        np.savez_compressed(save_plate_reference, plate_median=plate_median, px_um=px)
    med = ndi.gaussian_filter(plate_median, 3)

    # chip interior: where the medium is, shrunk by 70 um to stay clear of the chip walls
    level = np.median(med[med > np.percentile(med, 30)])
    erode = int(70 / px)
    template_inside = ndi.binary_erosion(ndi.gaussian_filter(med, 8) > 0.5 * level, iterations=erode)

    rows, overlays = [], []
    for f, z, img in zip(files, chips, S):
        inside = ndi.binary_erosion(ndi.gaussian_filter(img, 8) > 0.5 * level, iterations=erode) & template_inside
        # flat-field: ratio to plate background, then remove column and row offsets (tile seams)
        r = img / np.maximum(med, 1)
        col = np.nanmedian(np.where(inside, r, np.nan), axis=0)
        r = r / np.where(np.isfinite(col), col, 1)[None, :]
        row = np.nanmedian(np.where(inside, r, np.nan), axis=1)
        r = r / np.where(np.isfinite(row), row, 1)[:, None]
        G = r / np.nanmedian(np.where(inside, r, np.nan))          # 1.0 = background
        E = ndi.gaussian_filter(G - 1, SMOOTH_UM / px)
        high = mo.binary_opening((E > DSP_THRESHOLD) & inside, mo.disk(int(round(OPEN_RADIUS_UM / px))))
        high = mo.remove_small_objects(high, int(DSP_MIN_OBJECT_UM2 / px**2))
        name = well_name(f, z)
        rows.append(dict(chip=name.strip()[:2], well_name=name, GFP_high_area_mm2=high.sum() * px**2 / 1e6))
        overlays.append((G, high, (0.8, 2.0)))
    return pd.DataFrame(rows), overlays, {"threshold": DSP_THRESHOLD}


# --------------------------------------------------------------------------- TJP1-GFP
def post_rows(td):
    """Rows (pixels) of the upper and lower line of posts in a transmitted-light image."""
    t = ndi.gaussian_filter(td.astype(np.float32), 1)
    gy, gx = np.gradient(t)
    e = gx**2 + gy**2
    H, Wd = e.shape
    prof = ndi.gaussian_filter1d(np.median(e[:, int(.3 * Wd):int(.7 * Wd)], axis=1), 4)
    top = int(np.argmax(prof[int(.08 * H):int(.42 * H)]) + .08 * H)
    bot = int(np.argmax(prof[int(.58 * H):int(.92 * H)]) + .58 * H)
    return top, bot


def measure_tjp1(stack_dir, proj_dir, plate_reference=None, save_plate_reference=None):
    files = chip_files(stack_dir)
    per = []
    for f in files:
        z = np.load(f)
        px = float(z["px_um"])
        # decode the sqrt-encoded stack, smooth lightly in 3D, subtract the dark level, project
        g = ndi.gaussian_filter(z["g"].astype(np.float32) ** 2, (1, 1, 1))
        g -= np.percentile(g, 5)
        peak = g.max(axis=0)
        # central chamber = between the two rows of posts (found in transmitted light)
        td = np.load(os.path.join(proj_dir, os.path.basename(f)))["td_focus"]
        scale = td.shape[0] / peak.shape[0]
        top, bot = [r / scale for r in post_rows(td)]
        H, Wd = peak.shape
        yy, xx = np.mgrid[:H, :Wd]
        chamber = (yy > top) & (yy < bot)
        # analysed region: the chamber plus the adjoining part of the side channels
        region = ((xx - Wd / 2) / (0.49 * Wd)) ** 2 + ((yy - (top + bot) / 2) / (0.95 * (bot - top))) ** 2 < 1
        E = ndi.gaussian_filter(peak / np.median(peak[chamber]) - 1, SMOOTH_UM / px)   # 0 = chamber background
        per.append(dict(file=f, px=px, E=E, region=region))

    # plate threshold: median + 4 robust s.d. of the normalised signal over all chips
    if plate_reference:
        T = float(json.load(open(plate_reference))["threshold"])
    else:
        if len(files) < 6:
            print(f"WARNING: plate threshold estimated from only {len(files)} chips")
        allE = np.concatenate([c["E"][c["region"]] for c in per])
        sd = 1.4826 * np.median(np.abs(allE - np.median(allE)))
        T = float(np.median(allE) + TJP1_N_SD * sd)
    if save_plate_reference:
        json.dump({"threshold": T, "n_sd": TJP1_N_SD, "n_chips": len(files)}, open(save_plate_reference, "w"), indent=1)

    rows, overlays = [], []
    for c in per:
        px = c["px"]
        positive = mo.remove_small_objects((c["E"] > T) & c["region"], TJP1_MIN_OBJECT_PX)
        high = mo.binary_opening(positive, mo.disk(int(round(OPEN_RADIUS_UM / px))))
        name = well_name(c["file"])
        rows.append(dict(chip=name.strip()[:2], well_name=name, GFP_high_area_mm2=high.sum() * px**2 / 1e6))
        overlays.append((c["E"], high, (-0.3, 3.0)))
    return pd.DataFrame(rows), overlays, {"threshold": T}


# --------------------------------------------------------------------------- output
def save_qc(table, overlays, path, title):
    """One panel per chip: normalised GFP image with the GFP-high region outlined."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = len(overlays); ncol = min(4, n); nrow = int(np.ceil(n / ncol))
    h, w = overlays[0][0].shape
    fig, axs = plt.subplots(nrow, ncol, figsize=(4.5 * ncol, 4.5 * h / w * nrow + 0.4 * nrow + 0.4), squeeze=False)
    for ax in axs.ravel():
        ax.axis("off")
    for ax, (img, high, (vmin, vmax)), (_, r) in zip(axs.ravel(), overlays, table.iterrows()):
        ax.imshow(img, cmap="gray", vmin=vmin, vmax=vmax)
        if high.any():
            ax.contour(high, [0.5], colors="y", linewidths=0.8)
        ax.set_title(f"{r.well_name}   {r.GFP_high_area_mm2:.3f} mm2", fontsize=9)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("reporter", choices=["dsp", "tjp1"])
    ap.add_argument("--projections", required=True, help="folder written by 1a_reduce_projection.py")
    ap.add_argument("--stacks", help="folder written by 1b_reduce_stack.py (tjp1 only)")
    ap.add_argument("--out", required=True, help="output table (.csv), one row per chip")
    ap.add_argument("--qc", help="optional overlay image (.png) to check the segmentation by eye")
    ap.add_argument("--batch", help='batch label, e.g. "Batch #1"; with --plate-map adds the conditions')
    ap.add_argument("--plate-map", help="csv with columns batch, cell_line, reporter, imaging_day, chip, condition")
    ap.add_argument("--plate-reference", help="plate-level values saved from a full plate (dsp: .npz, tjp1: .json)")
    ap.add_argument("--save-plate-reference", help="write the plate-level values of this run to this file")
    a = ap.parse_args()

    if a.reporter == "dsp":
        table, overlays, info = measure_dsp(a.projections, a.plate_reference, a.save_plate_reference)
    else:
        if not a.stacks:
            ap.error("tjp1 needs --stacks")
        table, overlays, info = measure_tjp1(a.stacks, a.projections, a.plate_reference, a.save_plate_reference)

    if a.batch:
        table.insert(0, "batch", a.batch)
        if a.plate_map:
            pm = pd.read_csv(a.plate_map)
            table = pm[pm.batch == a.batch].merge(table, on=["batch", "chip"], how="right")
    table.to_csv(a.out, index=False, float_format="%.6f")
    if a.qc:
        save_qc(table, overlays, a.qc, f"{a.batch or ''} {a.reporter.upper()}-GFP: yellow = GFP-high epithelium (threshold {info['threshold']:.3g})")
    print(f"threshold {info['threshold']:.4g}" + ("  (plate-level values from " + a.plate_reference + ")" if a.plate_reference else ""))
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
