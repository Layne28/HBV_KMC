"""Size and strain vs MC sweeps for a gox (dG_apoholo) sweep, in the style of
plot_dimers_vs_time.py (your matplotlibrc: LaTeX text, 3.75 in panels;
plasma colormap, 1 pt lines; --bands adds +-2 standard error bands, which
crowd the plot with 12 values).

Reads the seed-averaged curves that gox_sweep_analysis.py writes
(summary_size.csv, summary_strain.csv), so run that first.

Outputs, in the analysis directory:
  size_vs_time_paper.png    A: dimers remaining, B: holo fraction of the remaining dimers, side by side
  strain_vs_time_paper.png  RMS strain of bond length (A), binding angle (B)
                            and dihedral (C), side by side

Usage:
  python plot_gox_summary.py /home/lfrechet/storage1/disassembly/analysis [--bands]
"""
import argparse
import csv
import os
import sys
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_dimers_vs_time import PARAM_LABELS  # noqa: E402


def read_summary(path):
    """{quantity: {gox: (sweep, mean, se)}}"""
    data = defaultdict(lambda: defaultdict(list))
    with open(path) as f:
        for r in csv.DictReader(f):
            data[r["quantity"]][float(r["gox"])].append(
                (float(r["sweep"]), float(r["mean"]), float(r["standard_error"] or "nan")))
    return {q: {g: tuple(np.array(c) for c in zip(*sorted(rows))) for g, rows in d.items()}
            for q, d in data.items()}


def gox_colors(goxs):
    """Weakest (closest to 0) light, strongest dark; skip plasma's pale yellow end."""
    vals = sorted(goxs, key=abs)
    cols = plt.colormaps["plasma"](np.linspace(0, 1, len(vals) + 1))[:-1][::-1]
    return vals, dict(zip(vals, cols))


def draw(ax, curves, vals, colors, bands):
    for v in vals:
        if v not in curves:
            continue
        x, m, se = curves[v]
        x = x / 1e5
        ax.plot(x, m, color=colors[v], linewidth=1.0, label=f"${v:g}$")
        if bands:
            ok = np.isfinite(se)
            ax.fill_between(x[ok], (m - 2 * se)[ok], (m + 2 * se)[ok], color=colors[v], alpha=0.3, linewidth=0)
    ax.set_xlim(0, np.ceil(max(curves[v][0][-1] for v in curves) / 1e5))


def panel_letter(ax, letter):
    ax.text(-0.2, 1.02, letter, transform=ax.transAxes, fontsize=14, family="sans-serif",
            usetex=False, va="bottom", ha="left")


def legend(fig, axes, vals, ncol=1):
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, title=PARAM_LABELS["gox"], handlelength=0.8, handletextpad=0.4,
               fontsize=8, title_fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False,
               ncol=ncol, columnspacing=0.8)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("analysis_dir")
    ap.add_argument("--bands", action="store_true", help="add +-2 standard error bands")
    args = ap.parse_args()
    bands = args.bands
    w, h = plt.rcParams["figure.figsize"]

    size = read_summary(os.path.join(args.analysis_dir, "summary_size.csv"))
    vals, colors = gox_colors(size["dimers"].keys())
    fig, axes = plt.subplots(1, 2, figsize=(2 * w, h), constrained_layout=True)
    draw(axes[0], size["dimers"], vals, colors, bands)
    axes[0].set_ylabel("number of dimers")
    axes[0].set_ylim(0, 125)
    draw(axes[1], size["holo_fraction"], vals, colors, bands)
    axes[1].set_ylabel("holo fraction")
    axes[1].set_ylim(-0.02, 1.02)
    for ax, L in zip(axes, "AB"):
        ax.set_xlabel(r"MC sweeps, $t/10^5$", labelpad=0)
        panel_letter(ax, L)
    legend(fig, axes, vals, ncol=2)
    out = os.path.join(args.analysis_dir, "size_vs_time_paper.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")

    strain = read_summary(os.path.join(args.analysis_dir, "summary_strain.csv"))
    rows = [("length", "bond length strain", ""),
            ("angle", "angle strain", r" ($^\circ$)"),
            ("dihedral", "dihedral strain", r" ($^\circ$)")]
    # RMS strain only, one panel per strain kind, side by side
    fig, axes = plt.subplots(1, 3, figsize=(3 * w, h), constrained_layout=True)
    for i, (key, name, unit) in enumerate(rows):
        ax = axes[i]
        draw(ax, strain[f"rms_{key}"], vals, colors, bands)
        ax.set_ylabel(f"RMS {name}{unit}")
        ax.set_ylim(bottom=0)
        ax.set_xlabel(r"MC sweeps, $t/10^5$", labelpad=0)
        panel_letter(ax, "ABC"[i])
    legend(fig, axes, vals, ncol=2)
    out = os.path.join(args.analysis_dir, "strain_vs_time_paper.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
