"""Plot a CCCo(p) similarity matrix written by ccc.py: heat map and average-linkage dendrogram.

This is the figure used in the survey paper (fig_pilot_grqc.pdf).

Usage:
    python plot_pilot.py results/ca-GrQc_ccco_0.05.csv figures/fig_pilot_grqc
writes figures/fig_pilot_grqc.pdf and figures/fig_pilot_grqc.png.
"""
import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", help="matrix written by ccc.py; first line lists the measures")
    ap.add_argument("out", help="output path without extension")
    ap.add_argument("--title", default=None)
    args = ap.parse_args()

    with open(args.csv) as f:
        names = f.readline().lstrip("# ").strip().split(",")
    mat = np.loadtxt(args.csv, delimiter=",")
    # File names look like <network>_ccco_<p>.csv
    stem = os.path.basename(args.csv).rsplit(".", 1)[0]
    network, _, p = stem.rpartition("_ccco_")
    title = args.title or f"{network}: CCCo({p})"

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
    im = ax[0].imshow(mat, vmin=0, vmax=1, cmap="viridis")
    ax[0].set_xticks(range(len(names)))
    ax[0].set_xticklabels(names, rotation=90)
    ax[0].set_yticks(range(len(names)))
    ax[0].set_yticklabels(names)
    for i in range(len(names)):
        for j in range(len(names)):
            colour = "white" if mat[i, j] < 0.6 else "black"
            ax[0].text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=6, color=colour)
    ax[0].set_title(title)
    fig.colorbar(im, ax=ax[0], fraction=0.046)

    dendrogram(linkage(squareform(1 - mat, checks=False), method="average"), labels=names, ax=ax[1], leaf_rotation=90)
    ax[1].set_title(f"Average linkage on 1 - CCCo({p})")
    ax[1].set_ylabel("dissimilarity")
    fig.tight_layout()

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(f"{args.out}.{ext}", dpi=150)


if __name__ == "__main__":
    main()
