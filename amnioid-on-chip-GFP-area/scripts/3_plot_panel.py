#!/usr/bin/env python3
"""Statistics and violin plot for Extended Data Fig. 8j (GFP-high epithelium area, control vs CHIR).

Usage
-----
    python 3_plot_panel.py                                   # uses data/ExtDataFig8j_chip_values.csv
    python 3_plot_panel.py batch1.csv batch2.csv batch3.csv  # tables from 2_measure_gfp_high_area.py
    python 3_plot_panel.py --out my_folder

Input: one row per chip with the columns batch, chip, condition ("Control" or "CHIR") and
GFP_high_area_mm2. Chips with any other condition are ignored. If the column
fold_of_batch_control is present it is used as given; otherwise it is computed as
area / median area of the control chips of the same batch.

Output (in --out, default: results/):
    ExtDataFig8j_violin.png / .svg     24 x 40 mm panel
    ExtDataFig8j_statistics.csv        group sizes, medians and the permutation p value

Statistics: two-sided exact permutation test. Treatment labels are permuted within each
batch (all arrangements are enumerated); the statistic is the sum over batches of the
difference in mean log2 fold between CHIR and control chips. A chip with zero area is set
to the display floor (0.125-fold) for the test, is drawn as an open dot at "0" and is left
out of the violin.
"""
import argparse
import itertools
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager as fm
from scipy import stats

REPO = pathlib.Path(__file__).resolve().parent.parent
FLOOR = 0.125                                    # fold value at which a zero-area chip is drawn
INK = "#000000"
VIOLIN = {"Control": ("#AEBDB2", "#6E8876", 0.55),   # fill, edge, fill opacity
          "CHIR": ("#74C476", "#238B45", 0.70)}
BATCH_COLOURS = {"Batch #1": "#264653", "Batch #2": "#E9B44C", "Batch #3": "#D1603D"}
HALF_WIDTH = 0.40                                # half width of a violin at its widest point
MM = 1 / 25.4


def load_table(paths):
    q = pd.concat([pd.read_csv(p) for p in paths], ignore_index=True)
    q = q[q.condition.isin(["Control", "CHIR"])].reset_index(drop=True)
    if "fold_of_batch_control" not in q or q.fold_of_batch_control.isna().any():
        ctrl = q[q.condition == "Control"].groupby("batch").GFP_high_area_mm2.median()
        q["fold_of_batch_control"] = q.GFP_high_area_mm2 / q.batch.map(ctrl)
    q["log2_fold"] = np.log2(q.fold_of_batch_control.clip(lower=FLOOR))
    return q


def permutation_test(q):
    """Exact two-sided permutation of treatment labels within batch."""
    parts = [(g.log2_fold.values, np.nonzero((g.condition == "CHIR").values)[0]) for _, g in q.groupby("batch")]

    def statistic(selection):
        return sum(v[list(s)].mean() - np.delete(v, list(s)).mean() for (v, _), s in zip(parts, selection))

    observed = statistic([s for _, s in parts])
    arrangements = itertools.product(*[list(itertools.combinations(range(len(v)), len(s))) for v, s in parts])
    null = np.array([statistic(c) for c in arrangements])
    return float(np.mean(np.abs(null) >= abs(observed) - 1e-12)), len(null)


def swarm(y, dy=0.2, dx=0.115):
    """Sideways offsets for points that lie closer than dy on the log2 axis."""
    x = np.zeros(len(y))
    placed = []
    for i in np.argsort(y):
        k = 0
        while any(abs(y[i] - yy) < dy and abs(xx - (((k + 1) // 2) * dx * (1 if k % 2 else -1))) < dx * 0.9
                  for yy, xx in placed):
            k += 1
        x[i] = ((k + 1) // 2) * dx * (1 if k % 2 else -1)
        placed.append((y[i], x[i]))
    return x


def set_style():
    have = {f.name for f in fm.fontManager.ttflist}
    family = next((f for f in ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"] if f in have), "sans-serif")
    plt.rcParams.update({
        "font.family": family, "font.size": 6, "font.weight": "bold",
        "axes.labelsize": 6, "axes.labelweight": "bold", "xtick.labelsize": 6, "ytick.labelsize": 5.5,
        "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.major.size": 2, "ytick.major.size": 2, "xtick.direction": "out", "ytick.direction": "out",
        "axes.edgecolor": INK, "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK, "text.color": INK,
        "axes.spines.top": False, "axes.spines.right": False,
        "svg.fonttype": "none", "pdf.fonttype": 42, "savefig.bbox": "standard", "savefig.dpi": 600,
    })
    return family


def draw_panel(q, p):
    fig = plt.figure(figsize=(24 * MM, 40 * MM))
    ax = fig.add_axes([0.415, 0.125, 0.565, 0.845])

    for j, cond in enumerate(["Control", "CHIR"]):
        fill, edge, alpha = VIOLIN[cond]
        d = q[q.condition == cond].reset_index(drop=True)
        shown = (d.fold_of_batch_control > FLOOR).values          # zero-area chips are not in the violin
        v = d.log2_fold[shown].values

        # violin: Gaussian kernel density of the log2 values, drawn two bandwidths beyond the data
        kde = stats.gaussian_kde(v)
        bw = kde.factor * v.std(ddof=1)
        ys = np.linspace(v.min() - 2 * bw, v.max() + 2 * bw, 200)
        peak = kde(ys).max()
        dens = kde(ys) / peak * HALF_WIDTH
        ax.fill_betweenx(2 ** ys, j - dens, j + dens, facecolor=fill, alpha=alpha, edgecolor="none", zorder=1)
        ax.plot(np.r_[j - dens, (j + dens)[::-1], j - dens[0]], 2 ** np.r_[ys, ys[::-1], ys[0]],
                color=edge, lw=0.8, zorder=2)

        # median (solid) and quartiles (dotted) of all chips of the group, clipped to the violin outline
        fold = d.fold_of_batch_control
        for value, style, width in [(fold.median(), "-", 0.9),
                                    (fold.quantile(0.25), (0, (1.2, 1.0)), 0.6),
                                    (fold.quantile(0.75), (0, (1.2, 1.0)), 0.6)]:
            half = kde(np.log2(value))[0] / peak * HALF_WIDTH
            ax.plot([j - half, j + half], [value, value], color=edge, lw=width, ls=style, zorder=3)

        # one dot per chip, coloured by batch
        offsets = np.zeros(len(d))
        offsets[shown] = swarm(v)
        ax.scatter(j + offsets[shown], fold[shown], s=5.5, c=[BATCH_COLOURS[b] for b in d.batch[shown]],
                   edgecolor="w", lw=0.25, zorder=4)
        ax.scatter(j + offsets[~shown], [FLOOR] * (~shown).sum(), s=5.5, facecolor="w",
                   edgecolor=[BATCH_COLOURS[b] for b in d.batch[~shown]], lw=0.55, zorder=4, clip_on=False)

    # axes: log2 scale with a break before the "0" floor
    ax.set_yscale("log", base=2)
    ax.set_ylim(FLOOR, 56)
    ax.set_yticks([FLOOR, 0.5, 2, 8, 32])
    ax.set_yticklabels(["0", "0.5", "2", "8", "32"])
    ax.minorticks_off()
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Ctrl", "CHIR"])
    ax.set_xlim(-0.62, 1.62)
    ax.tick_params(axis="x", length=2, pad=1.5)
    ax.tick_params(axis="y", pad=1.5)
    ax.set_ylabel("GFP-high epithelium area\n(fold of control)", labelpad=1.5, linespacing=1.05)
    for yb in (0.20, 0.235):
        ax.plot([-0.03, 0.03], [yb * 0.94, yb * 1.06], transform=ax.get_yaxis_transform(),
                color=INK, lw=0.5, clip_on=False, zorder=10)
    ax.plot([-0.012, 0.012], [0.203, 0.232], transform=ax.get_yaxis_transform(),
            color="w", lw=1.2, clip_on=False, zorder=9)

    # significance bar
    stars = "****" if p < 1e-4 else "***" if p < 1e-3 else "**" if p < 1e-2 else "*" if p < 0.05 else "ns"
    ax.plot([0, 1], [30, 30], color=INK, lw=0.8)
    ax.text(0.5, 27.5, stars, ha="center", va="bottom", fontsize=7)

    # batch key
    ax.text(0.985, 0.262, "Batch", transform=ax.transAxes, va="center", ha="right", fontsize=5.5, color=INK)
    for k, (batch, colour) in enumerate(BATCH_COLOURS.items()):
        y = 0.20 - k * 0.062
        ax.scatter([0.74], [y], s=5.5, color=colour, edgecolor="w", lw=0.3, transform=ax.transAxes,
                   zorder=6, clip_on=False)
        ax.text(0.80, y, batch.replace("Batch ", ""), transform=ax.transAxes, va="center", ha="left",
                fontsize=5.5, color=INK)
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tables", nargs="*", default=[str(REPO / "data" / "ExtDataFig8j_chip_values.csv")])
    ap.add_argument("--out", default=str(REPO / "results"))
    a = ap.parse_args()
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    q = load_table(a.tables)
    p, n_arrangements = permutation_test(q)
    summary = q.groupby("condition").fold_of_batch_control.agg(n_chips="size", median_fold="median").reset_index()
    summary["p_permutation_two_sided"] = p
    summary["n_arrangements"] = n_arrangements
    summary.to_csv(out / "ExtDataFig8j_statistics.csv", index=False)

    family = set_style()
    fig = draw_panel(q, p)
    fig.savefig(out / "ExtDataFig8j_violin.svg")
    fig.savefig(out / "ExtDataFig8j_violin.png", dpi=600)
    plt.close(fig)

    print(summary.to_string(index=False))
    print("median fold of CHIR chips per batch:",
          q[q.condition == "CHIR"].groupby("batch").fold_of_batch_control.median().round(2).to_dict())
    print(f"font: {family}; files written to {out}")


if __name__ == "__main__":
    main()
