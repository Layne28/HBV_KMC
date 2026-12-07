"""Apo/holo state of the dimers that leave the structure, for a gox (dG_apoholo) sweep.

Uses <run>/seed=*/prod/apoholo_switch.dat, written every 200 sweeps. Each row gives
the number of holo and apo dimers and the cumulative number of accepted
apo->holo and holo->apo switches. With addition moves off, between two rows

    holo removed = -(change in holo count) + (apo->holo switches) - (holo->apo switches)
    apo removed  = -(change in apo count)  - (apo->holo switches) + (holo->apo switches)

This is exact (no assumption about when within the 200 sweeps a dimer switched or
left). It cannot be split into AB and CD, because the type-change moves convert
dimers between AB and CD.

For comparison, "random" is the holo share expected if every removed dimer had been
picked at random from the structure: each interval's removals times the holo
fraction of the structure at the start of the interval.

If a job was requeued and rerun in the same directory, apoholo_switch.dat holds
both passes without a second header; only the rows after the last reset of the
sweep number are used.

Outputs, in the output directory:
  removed_states.csv        per gox: removed holo / apo, holo share, random expectation, CI
  removed_states_runs.csv   the same per run
  removed_states.png        A: dimers removed per run, holo and apo
                            B: holo share of removed dimers vs the random expectation

Usage:
  python removed_dimer_states.py /home/lfrechet/storage1/disassembly [--out DIR]
"""
import argparse
import csv
import glob
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_dimers_vs_time import PARAM_LABELS  # noqa: E402


def read_switch(path):
    """Columns of apoholo_switch.dat for the last pass of the run."""
    head, rows = None, []
    for line in open(path):
        t = line.strip().split(",")
        if t[0] == "sweep":
            head, rows = t, []
        elif head is not None and len(t) == len(head):
            r = [float(x) for x in t]
            if rows and r[0] < rows[-1][0]:  # rerun appended without a header
                rows = []
            rows.append(r)
    a = np.array(rows)
    return {h: a[:, i] for i, h in enumerate(head)}


def removals(d):
    """Per 200-sweep interval: holo removed, apo removed, holo fraction at the start."""
    n = d["NAB"] + d["NCD"]
    holo = d["NAB_holo"] + d["NCD_holo"]
    apo = n - holo
    up = sum(v for k, v in d.items() if k.startswith("accepts_") and "_toholo_" in k)
    down = sum(v for k, v in d.items() if k.startswith("accepts_") and "_toapo_" in k)
    net = np.diff(up) - np.diff(down)
    hr = -np.diff(holo) + net
    ar = -np.diff(apo) - net
    frac = holo[:-1] / np.maximum(n[:-1], 1)
    return d["sweep"][1:], hr, ar, frac


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("data_dir", help="folder holding the *_gox=<value> run folders")
    ap.add_argument("--out", default=None, help="output folder (default: <data_dir>/analysis)")
    ap.add_argument("--boot", type=int, default=2000, help="bootstrap resamples over runs for the 95%% interval")
    args = ap.parse_args()
    out = args.out or os.path.join(args.data_dir, "analysis")
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(0)

    runs = []  # (gox, seed, holo, apo, random-expected holo)
    for f in sorted(glob.glob(os.path.join(args.data_dir, "*gox=*", "seed=*", "prod", "apoholo_switch.dat"))):
        g = float(re.search(r"gox=(-?[\d.]+)", f).group(1))
        seed = int(re.search(r"seed=(\d+)", f).group(1))
        _, hr, ar, frac = removals(read_switch(f))
        bad = (hr < 0) | (ar < 0)
        if bad.any():
            print(f"warning: {f}: {bad.sum()} intervals with a negative removal count")
        runs.append((g, seed, hr.sum(), ar.sum(), ((hr + ar) * frac).sum()))
    if not runs:
        sys.exit("no apoholo_switch.dat found")

    with open(os.path.join(out, "removed_states_runs.csv"), "w", newline="") as fo:
        w = csv.writer(fo)
        w.writerow(["gox", "seed", "holo_removed", "apo_removed", "holo_removed_if_random"])
        w.writerows(sorted(runs))

    goxs = sorted({r[0] for r in runs}, key=abs)
    summary = []
    for g in goxs:
        a = np.array([r[2:] for r in runs if r[0] == g])  # holo, apo, random per run
        tot = a[:, 0].sum() + a[:, 1].sum()
        share = a[:, 0].sum() / tot if tot else np.nan
        rand = a[:, 2].sum() / tot if tot else np.nan
        boots = []
        for _ in range(args.boot):
            b = a[rng.integers(0, len(a), len(a))]
            t = b[:, 0].sum() + b[:, 1].sum()
            if t:
                boots.append(b[:, 0].sum() / t)
        lo, hi = np.percentile(boots, [2.5, 97.5]) if len(boots) > 10 and tot >= 10 else (np.nan, np.nan)
        summary.append([g, len(a), a[:, 0].sum(), a[:, 1].sum(), share, lo, hi, rand])
        print(f"gox {g:6g}: {len(a)} runs, removed {tot:5.0f} (holo {a[:, 0].sum():4.0f}, apo {a[:, 1].sum():4.0f}); "
              f"holo share {share:6.1%} [{lo:.1%}, {hi:.1%}], if picked at random {rand:6.1%}")
    with open(os.path.join(out, "removed_states.csv"), "w", newline="") as fo:
        w = csv.writer(fo)
        w.writerow(["gox", "n_runs", "holo_removed", "apo_removed", "holo_share",
                    "holo_share_ci_low", "holo_share_ci_high", "holo_share_if_random"])
        w.writerows(summary)

    # Figure: your matplotlibrc (LaTeX, 3.75 in panels), side by side
    s = np.array(summary, dtype=float)
    x = s[:, 0]
    w_, h_ = plt.rcParams["figure.figsize"]
    fig, axes = plt.subplots(1, 2, figsize=(2 * w_, h_), constrained_layout=True)
    holo_c, apo_c = plt.colormaps["plasma"](0.15), plt.colormaps["plasma"](0.7)

    ax = axes[0]
    pos = np.arange(len(x))
    ax.bar(pos, s[:, 2] / s[:, 1], color=holo_c, width=0.75, label="holo")
    ax.bar(pos, s[:, 3] / s[:, 1], bottom=s[:, 2] / s[:, 1], color=apo_c, width=0.75, label="apo")
    ax.set_xticks(pos, [f"${v:g}$" for v in s[:, 0]], rotation=90)
    ax.set_xlabel(PARAM_LABELS["gox"], labelpad=1)
    ax.set_ylabel("dimers removed per run")
    ax.legend(fontsize=8, frameon=False, handlelength=0.8, loc="upper right")

    ax = axes[1]
    ok = (s[:, 2] + s[:, 3]) >= 10  # skip gox values with almost no removals
    yerr = np.array([s[ok, 4] - s[ok, 5], s[ok, 6] - s[ok, 4]])
    ax.errorbar(x[ok], s[ok, 4], yerr=yerr, color=holo_c, marker="o", ms=3.5, lw=1.0, capsize=2,
                label="removed dimers")
    ax.plot(x[ok], s[ok, 7], color="0.45", marker="o", ms=3.5, mfc="white", lw=1.0, ls="--",
            label="if picked at random")
    ax.set_xlabel(PARAM_LABELS["gox"], labelpad=1)
    ax.invert_xaxis()  # same left-to-right order as panel A
    ax.set_ylabel("holo share")
    ax.set_ylim(0, 1)
    ax.legend(fontsize=8, frameon=False, handlelength=1.5, loc="lower right")

    for ax, L in zip(axes, "AB"):
        ax.text(-0.25, 1.02, L, transform=ax.transAxes, fontsize=14, family="sans-serif",
                usetex=False, va="bottom", ha="left")
    path = os.path.join(out, "removed_states.png")
    fig.savefig(path)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
