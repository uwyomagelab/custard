"""Rarefaction curves for all samples (Snakemake script).

Expected observed ASVs at each sequencing depth is computed exactly (Hurlbert's
formula, i.e. the mean over random subsamples without replacement) instead of
by Monte-Carlo subsampling, so it is fast, smooth and reproducible, and it works
for any sample depth, including samples with only a handful of reads.

Each curve is labelled at its own end with the sample name. Samples are coloured
by their metadata Group; groups whose name looks like a negative control
(blank / negative / NTC) are drawn dashed.
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.special import gammaln

N_POINTS = 120  # depths per curve

# Okabe-Ito palette
PALETTE = ["#4c78a8", "#e69f00", "#009e73", "#cc79a7", "#56b4e9", "#d55e00",
           "#f0e442", "#999999"]
CONTROL_COLOR = "#d62728"
CONTROL_WORDS = ("blank", "blnk", "negative", "neg", "ntc")


def _lcomb(n, k):
    return gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)


def expected_richness(counts, depths):
    """Expected number of distinct ASVs in a random subsample of d reads."""
    c = counts[counts > 0].astype(float)
    total = c.sum()
    out = np.empty(len(depths))
    for i, d in enumerate(depths):
        rest = total - c
        with np.errstate(invalid="ignore", over="ignore"):
            p_absent = np.where(rest >= d, np.exp(_lcomb(rest, d) - _lcomb(total, d)), 0.0)
        out[i] = (1.0 - p_absent).sum()
    return out


def is_control(group):
    g = str(group).lower()
    return any(w in g for w in CONTROL_WORDS)


def main(asv_path, meta_path, out_path):
    asv = pd.read_csv(asv_path, sep="\t", index_col=0)  # rows = ASVs, cols = samples

    group = pd.Series("Samples", index=asv.columns)
    if meta_path and os.path.isfile(meta_path):
        meta = pd.read_csv(meta_path, sep="\t", index_col=0, dtype=str)
        gcol = "Group" if "Group" in meta.columns else meta.columns[0]
        group = meta[gcol].reindex(asv.columns).fillna("Unassigned")

    curves = {}
    for s in asv.columns:
        counts = asv[s].values.astype(np.int64)
        n = int(counts.sum())
        if n == 0:
            continue
        depths = np.unique(np.linspace(0, n, N_POINTS).astype(int))
        depths = depths[depths > 0]
        curves[s] = (depths, expected_richness(counts, depths))

    groups = list(dict.fromkeys(group[s] for s in curves))
    colors, k = {}, 0
    for g in groups:
        if is_control(g):
            colors[g] = CONTROL_COLOR
        else:
            colors[g] = PALETTE[k % len(PALETTE)]
            k += 1

    n = len(curves)
    fs = 6.8 if n <= 60 else 5.5
    fig_w, fig_h = 14, max(8.0, 0.12 * n + 3)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    ends = []
    for s, (d, r) in curves.items():
        g = group[s]
        ctl = is_control(g)
        ax.plot(d, r, color=colors[g], lw=1.6 if ctl else 1.0, alpha=1 if ctl else 0.75,
                ls="--" if ctl else "-", zorder=3 if ctl else 2)
        ends.append((s, d[-1], r[-1], colors[g]))

    xmax = max(e[1] for e in ends) * 1.12 if ends else 1
    ymax = max(e[2] for e in ends) * 1.05 if ends else 1
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, ymax)

    # label sizes in data units
    ax_h_in, ax_w_in = fig_h * 0.84, fig_w * 0.9
    H = ymax * (fs / 72 * 1.35) / ax_h_in
    off = xmax * 0.006
    placed, pos = [], {}
    for s, x, y, _ in sorted(ends, key=lambda e: -e[2]):
        W = xmax * (len(s) * fs * 0.62 / 72) / ax_w_in
        yy = y
        for _ in range(500):
            hit = [p for p in placed if p[0] < x + off + W and x + off < p[1] and abs(p[2] - yy) < H]
            if not hit:
                break
            yy = min(p[2] for p in hit) - H  # move below the collision
        placed.append((x + off, x + off + W, yy))
        pos[s] = yy

    for s, x, y, c in ends:
        yy = pos[s]
        if abs(yy - y) > H * 0.45:
            ax.plot([x, x + off * 1.6], [y, yy], color=c, lw=0.5, alpha=0.7, zorder=1)
        ax.plot([x], [y], marker="o", ms=2.2, color=c, zorder=4)
        ax.text(x + off * 1.8, yy, s, fontsize=fs, va="center", ha="left", color=c, zorder=5,
                path_effects=[pe.withStroke(linewidth=2.2, foreground="white")])

    handles = [Line2D([0], [0], color=colors[g], ls="--" if is_control(g) else "-")
               for g in groups]
    labels = [f"{g} (n={sum(group[s] == g for s in curves)})" for g in groups]
    if handles:
        ax.legend(handles, labels, loc="lower right", frameon=False, fontsize=10)

    ax.set_xlabel("Sequencing depth (reads after DADA2)", fontsize=12)
    ax.set_ylabel("Expected observed ASVs", fontsize=12)
    ax.set_title("Rarefaction curves", fontsize=14, pad=12)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e6e6e6", lw=0.6)
    ax.set_axisbelow(True)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{int(v):,}"))
    plt.subplots_adjust(left=0.07, right=0.97, top=0.94, bottom=0.08)

    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    plt.savefig(out_path, dpi=170)
    plt.close()


if __name__ == "__main__":
    main(snakemake.input["asv_table"], getattr(snakemake.input, "metadata", None), snakemake.output[0])
