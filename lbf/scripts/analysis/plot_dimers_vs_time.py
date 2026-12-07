"""Number of dimers vs MC sweeps for a set of runs, one line per run folder.

Reads <folder>/seed=*/prod/energy.dat (column NE = number of dimers). If a
folder has several seeds, the line is the mean over seeds, with a band of
+-2 standard errors. Folders are labelled and colored by the number after the
last '=' in the folder name (e.g. disassemble_gb0=-4.5). If both
<name>=<value> and <name>=<value>_highfreq exist, the _highfreq folder is used.

Styling comes from your matplotlibrc (LaTeX text, 3.75 in wide, 300 dpi),
with the conventions of the ACS Nano figure scripts: plasma colormap, 1 pt
lines, small two-column legend.

Usage:
  python plot_dimers_vs_time.py 'data/disassemble_gb0=*' [--out FILE] [--logx]
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# legend title for known parameter names (LaTeX); others are shown as written
PARAM_LABELS = {"gb0": r"$g_{0}^{\text{bind}}$ ($k_{\text{B}}T$)",
                "gox": r"$\Delta G_{\text{apo-holo}}$ ($k_{\text{B}}T$)"}


def load_dimers(path):
    """Sweep and NE from the last run in an energy.dat (a rerun in the same
    directory appends a new header line)."""
    head, rows = None, []
    with open(path) as f:
        for line in f:
            t = line.strip().split(",")
            if t[0] == "sweep":
                head, rows = t, []
            elif head is not None and len(t) == len(head):
                rows.append([float(t[head.index("sweep")]), float(t[head.index("NE")])])
    a = np.array(rows)
    return a[:, 0], a[:, 1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folders", nargs="+", help="run folders or glob patterns")
    ap.add_argument("--out", default=None, help="output file (default: dimers_vs_time.png next to the folders)")
    ap.add_argument("--logx", action="store_true", help="log sweep axis")
    args = ap.parse_args()

    folders = sorted({f.rstrip("/") for p in args.folders for f in glob.glob(p) if os.path.isdir(f)})
    # one folder per value: <name>=<value>_highfreq if it exists, else <name>=<value>
    chosen, name = {}, None
    for f in folders:
        m = re.search(r"([^/_]+)=(-?[\d.]+)(_highfreq)?$", f)
        if not m:
            print(f"skipping {f}: name does not end in '=<number>' or '=<number>_highfreq'")
            continue
        name = name or m.group(1)
        v, high = float(m.group(2)), m.group(3) is not None
        if v not in chosen or (high and not chosen[v][1]):
            chosen[v] = (f, high)
    runs = {}
    for v, (f, high) in chosen.items():
        series = [load_dimers(e) for e in sorted(glob.glob(os.path.join(f, "seed=*", "prod", "energy.dat")))]
        if series:
            runs[v] = series
            print(f"{name}={v:g}: using {f}")
        else:
            print(f"skipping {f}: no seed=*/prod/energy.dat")
    if not runs:
        sys.exit("no runs found")

    vals = sorted(runs, key=abs)
    colors = plt.colormaps["plasma"](np.linspace(0, 1, len(vals) + 1))[:-1][::-1]  # skip the pale yellow end
    fig, ax = plt.subplots()
    for v, c in zip(vals, colors):
        series = runs[v]
        n = min(len(x) for x, _ in series)
        x = series[0][0][:n] / 1e5
        ys = np.array([s[1][:n] for s in series])
        y = ys.mean(axis=0)
        ax.plot(x, y, color=c, linewidth=1.0, label=f"${v:g}$")
        if len(series) > 1:
            err = ys.std(axis=0, ddof=1) / np.sqrt(len(series))
            ax.fill_between(x, y - 2 * err, y + 2 * err, color=c, alpha=0.5, linewidth=0)
        print(f"{name}={v:g}: {len(series)} seed(s), dimers {y[0]:.0f} -> {y[-1]:.0f} at sweep {x[-1] * 1e5:.0f}")

    ax.set_xlabel(r"MC sweeps, $t/10^5$", labelpad=0)
    ax.set_ylabel("number of dimers")
    ax.set_ylim(-3, 130)
    if args.logx:
        ax.set_xscale("log")
    else:
        ax.set_xlim(0, *x[-1])
    ax.legend(title=PARAM_LABELS.get(name, name), handlelength=0.6, handletextpad=0.4, fontsize=8,
              title_fontsize=8, ncol=2, columnspacing=0.7, loc="center right", bbox_to_anchor=(1.0, 0.5))
    out = args.out or os.path.join(os.path.dirname(os.path.abspath(folders[0])), "dimers_vs_time.png")
    fig.savefig(out)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
