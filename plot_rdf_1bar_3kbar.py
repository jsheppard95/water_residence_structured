#!/usr/bin/env python3
"""
Recreate 1 bar vs 3 kbar protein–solvent RDF plot from GROMACS .xvg outputs.

Usage:
  python plot_rdf_1bar_3kbar.py rdf_1bar.xvg rdf_3kbar.xvg -o rdf_compare.png --cutoff 0.4
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt


def read_xvg_xy(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """Read a GROMACS XVG file containing '@TYPE xy' data into (x, y)."""
    xs, ys = [], []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("@"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            try:
                x = float(parts[0])
                y = float(parts[1])
            except ValueError:
                continue
            xs.append(x)
            ys.append(y)
    if not xs:
        raise ValueError(f"No numeric xy data found in {path}")
    return np.asarray(xs), np.asarray(ys)


def add_cutoff(ax, cutoff_nm: float, text: str | None = None):
    ax.axvline(cutoff_nm, linestyle="--", linewidth=2, color="red", label="Local Water Cutoff")
    if text is None:
        text = f"{cutoff_nm:.2f} nm"
    # Put label near the cutoff line, rotated (similar to your example figure)
    y0, y1 = ax.get_ylim()
    y_text = y0 + 0.65 * (y1 - y0)
    ax.text(
        cutoff_nm + 0.02,
        y_text,
        text,
        rotation=270,
        va="center",
        ha="left",
        fontsize=18,
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("rdf_1bar", help="Path to rdf_1bar.xvg")
    p.add_argument("rdf_3kbar", help="Path to rdf_3kbar.xvg")
    p.add_argument("-o", "--out", default="rdf_1bar_3kbar.png", help="Output image filename")
    p.add_argument("--cutoff", type=float, default=0.4, help="Vertical cutoff line location in nm")
    p.add_argument("--title", default="Protein–Solvent Radial Distribution Function")
    args = p.parse_args()

    r1, g1 = read_xvg_xy(args.rdf_1bar)
    r3, g3 = read_xvg_xy(args.rdf_3kbar)

    # Make a comparable y-scale across panels (like your screenshot)
    ymax = max(float(np.max(g1)), float(np.max(g3))) * 1.05

    fig, axes = plt.subplots(1, 2, figsize=(18, 7), sharey=True)
    fig.suptitle(args.title, fontsize=26)

    # Left: 1 bar
    ax = axes[0]
    ax.plot(r1, g1, linewidth=2, label="g(r) at 1 bar")
    ax.set_xlabel(r"$r$ (nm)", fontsize=18)
    ax.set_ylabel(r"$g(r)$ ($N_{\mathrm{solvent}}$ per protein atom)", fontsize=20)
    ax.set_xlim(0, 4.5)
    add_cutoff(ax, args.cutoff, text=f"{args.cutoff:.2f} nm")
    ax.legend(loc="upper center", bbox_to_anchor=(0.63, 0.98), frameon=True, fontsize=16)

    # Right: 3 kbar
    ax = axes[1]
    ax.plot(r3, g3, linewidth=2, label="g(r) at 3 kbar")
    ax.set_xlabel(r"$r$ (nm)", fontsize=18)
    ax.set_xlim(0, 4.5)
    add_cutoff(ax, args.cutoff, text=f"{args.cutoff:.2f} nm")
    ax.legend(loc="upper center", bbox_to_anchor=(0.70, 0.98), frameon=True, fontsize=16)

    for ax in axes:
        ax.tick_params(labelsize=14)

    fig.tight_layout()
    fig.savefig(args.out, dpi=300)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()