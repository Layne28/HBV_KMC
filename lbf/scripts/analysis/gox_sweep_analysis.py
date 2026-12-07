#!/usr/bin/env python3
"""Compare disassembly runs across oxidant strengths (dG_apoholo, "gox").

Reads a directory laid out by do_submit_dG_sweep.sh:
  PARENT/<base>_gox=<dG>/seed=<n>/
      restart_lammps_<sweep>.dat   full structure every print_freq sweeps
      prod/energy.dat              NE column = number of dimers, every thermo_freq sweeps
      prod/apoholo_switch.dat      apo/holo switch attempts and acceptances (newer runs only)

Strain definitions are those of strain_analysis.py (actual minus preferred value):
  bond length    l - l0 (apo) or l - l0h (holo), one value per dimer
  binding angle  phi - phi0, one value per contact
  dihedral       theta - theta0, one value per dimer with complete triangles on both sides
Angles in degrees, lengths in simulation units.

Outputs (in --outdir):
  size_vs_time.png         dimers remaining and holo fraction vs sweep, mean over seeds, one line per gox
  strain_vs_time.png       RMS and mean bond / angle / dihedral strain vs sweep, mean over seeds
  movies/gox=<dG>_seed=<n>_{bond,angle,dihedral}.mp4
                           every dimer colored by its strain, one frame per restart file
  switch_cooperativity.png P(apo -> holo switch accepted | k of the dimer's contact partners are holo)
                           from apoholo_switch.dat
  holo_contacts.png        holo-holo contacts relative to random placement of the same holo
                           dimers, vs sweep (from the restart files; works for any run)
  summary_<name>.csv       the numbers behind each figure
  runs.csv                 every run found: last sweep, starting size, whether it was used

A run is skipped if its first restart file has fewer than --min-start dimers (for
example a run that could not read its initial_config and started from a triangle).
Runs that stopped early are used up to their last sweep, so later averages are over
fewer seeds; the n_runs column of the CSV files says how many.

Usage:
  python gox_sweep_analysis.py PARENT [--input IN] [--outdir DIR] [--jobs 4]
         [--movie-seed N] [--movie-every K] [--no-movies] [--until SWEEP]
"""

import argparse
import csv
import glob
import math
import os
import re
import sys
import warnings
from multiprocessing import Pool

import numpy as np
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["text.usetex"] = False
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.animation import FFMpegWriter
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from mpl_toolkits.mplot3d.art3d import Line3DCollection

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from strain_analysis import (DIVERGING, INK, INK_SECONDARY, NO_VALUE, compute_strains, find_snapshots,
                             load_snapshot, preferred_values, read_params, style_axes)

# One blue ramp for the ordered gox values: light = weakest oxidant, dark = strongest.
# Steps 250-700 of the reference palette's blue (the lightest still clears 2:1 on white).
GOX_RAMP = LinearSegmentedColormap.from_list(
    "gox", ["#86b6ef", "#6da7ec", "#5598e7", "#3987e5", "#2a78d6",
            "#256abf", "#1c5cab", "#184f95", "#104281", "#0d366b"])
# Movies draw thin lines on white, so the zero-strain midpoint is a mid gray rather
# than the near-white of strain_analysis.DIVERGING (which would vanish).
MOVIE_DIVERGING = LinearSegmentedColormap.from_list("strain_lines", ["#2a78d6", "#a8a7a1", "#e34948"])
STRAIN_KINDS = [("bond", "length", "length", "Bond length strain", "simulation units"),
                ("angle", "angle", "d_angle", "Binding angle strain", "degrees"),
                ("dihedral", "dihedral", "d_dihedral", "Dihedral strain", "degrees")]


def gox_colors(goxs):
    """goxs sorted from weakest (closest to 0) to strongest."""
    if len(goxs) == 1:
        return {goxs[0]: GOX_RAMP(1.0)}
    return {g: GOX_RAMP(i / (len(goxs) - 1)) for i, g in enumerate(goxs)}


# ----------------------------------------------------------------------------
# Finding runs
# ----------------------------------------------------------------------------
def find_runs(parent):
    runs = []
    for d in sorted(glob.glob(os.path.join(parent, "*_gox=*"))):
        m = re.search(r"_gox=(-?[\d.]+)$", d.rstrip("/"))
        if not m or not os.path.isdir(d):
            continue
        gox = float(m.group(1))
        for sd in glob.glob(os.path.join(d, "seed=*")):
            ms = re.search(r"seed=(\d+)$", sd)
            if ms:
                runs.append(dict(gox=gox, seed=int(ms.group(1)), dir=sd, name=os.path.basename(d.rstrip("/"))))
    return sorted(runs, key=lambda r: (-r["gox"], r["seed"]))


def input_for(parent, run, override):
    if override:
        return override
    for pattern in (os.path.join(parent, "*_dG_sweep_scratch", run["name"] + ".in"),
                    os.path.join(parent, run["name"] + ".in")):
        for cand in glob.glob(pattern):
            return cand
    return None


def fmt_gox(g):
    return f"{g:g}"


# ----------------------------------------------------------------------------
# Per-run data (cached in OUTDIR/cache)
# ----------------------------------------------------------------------------
def last_run_rows(lines):
    """Rows of the last run in a file that hbv_kmc appends to: a rerun in the same
    directory adds a new header line (energy.dat) or restarts the sweep count
    (apoholo_switch.dat). Returns the header and the numeric rows after it."""
    head, rows = None, []
    for line in lines:
        t = line.strip().split(",")
        if not t or t == [""]:
            continue
        if t[0] == "sweep":
            head, rows = t, []
            continue
        if head is None or len(t) != len(head):
            continue
        r = [float(x) for x in t]
        if rows and r[0] < rows[-1][0]:
            rows = []  # sweep count restarted without a new header
        rows.append(r)
    return head, rows


def read_csv_columns(path):
    with open(path) as f:
        head, rows = last_run_rows(f)
    if head is None or not rows:
        return None
    data = np.array(rows)
    return {h: data[:, i] for i, h in enumerate(head)}


def contact_pairs(s):
    """Distinct pairs of dimers in contact, each dimer labelled by its lower halfedge index."""
    op, nxt = s["op"], s["nxt"]
    pairs = set()
    for h in np.where(nxt >= 0)[0]:
        a, b = min(h, op[h]), min(nxt[h], op[nxt[h]])
        if a != b:
            pairs.add((min(a, b), max(a, b)))
    return pairs


def holo_contact_stats(s):
    """Observed holo-holo contacts and the number expected if the same numbers of
    holo AB and holo CD dimers were placed at random among the AB and CD dimers."""
    op, typ, holo = s["op"], s["type"], s["holo"]
    dimers = [h for h in range(len(op)) if h < op[h]]
    cls = {h: (1 if typ[h] in (0, 3) else 0) for h in dimers}
    N = [sum(1 for h in dimers if cls[h] == c) for c in (0, 1)]
    H = [sum(1 for h in dimers if cls[h] == c and holo[h]) for c in (0, 1)]

    def p_pair(c1, c2):
        if c1 == c2:
            return H[c1] * (H[c1] - 1) / (N[c1] * (N[c1] - 1)) if N[c1] > 1 else 0.0
        return (H[c1] / N[c1]) * (H[c2] / N[c2]) if N[c1] and N[c2] else 0.0

    obs, exp_ = 0, 0.0
    for a, b in contact_pairs(s):
        obs += int(holo[a] and holo[b])
        exp_ += p_pair(cls[a], cls[b])
    return obs, exp_


SNAP_COLS = ["sweep", "dimers", "holo", "rms_length", "mean_length", "rms_angle", "mean_angle",
             "rms_dihedral", "mean_dihedral", "hh_observed", "hh_expected"]


def analyse_run(args):
    run, infile, cachedir = args
    snaps = find_snapshots(run["dir"])
    cache = os.path.join(cachedir, f"{run['name']}_seed={run['seed']}.csv")
    if snaps and os.path.exists(cache) and os.path.getmtime(cache) >= max(os.path.getmtime(p) for _, p in snaps):
        return run, read_csv_columns(cache)
    if not snaps or infile is None:
        return run, None
    l0, l0h, phi0, theta0 = preferred_values(read_params(infile))
    rows = []
    for sweep, path in snaps:
        s = load_snapshot(path)
        st = compute_strains(s, l0, l0h, phi0, theta0)
        rms = lambda v: float(np.sqrt(np.mean(v ** 2))) if len(v) else math.nan
        mean = lambda v: float(np.mean(v)) if len(v) else math.nan
        obs, exp_ = holo_contact_stats(s)
        rows.append([sweep, len(st["length"]), int(st["holo"].sum()),
                     rms(st["length"]), mean(st["length"]), rms(st["angle"]), mean(st["angle"]),
                     rms(st["dihedral"]), mean(st["dihedral"]), obs, exp_])
    with open(cache, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(SNAP_COLS)
        w.writerows(rows)
    return run, read_csv_columns(cache)


def load_energy(run):
    path = os.path.join(run["dir"], "prod", "energy.dat")
    if not os.path.exists(path):
        return None
    d = read_csv_columns(path)
    if d is None or "NE" not in d:
        return None
    return np.stack([d["sweep"], d["NE"]], axis=1)


def load_switch(run):
    path = os.path.join(run["dir"], "prod", "apoholo_switch.dat")
    return read_csv_columns(path) if os.path.exists(path) else None


# ----------------------------------------------------------------------------
# Averaging over seeds
# ----------------------------------------------------------------------------
def average_on_grid(series):
    """series: list of (x, y) arrays from different seeds sharing the same x values
    where they overlap. Returns x, mean, standard error, number of runs."""
    xs = sorted(set(np.concatenate([x for x, _ in series]).tolist()))
    idx = {x: i for i, x in enumerate(xs)}
    vals = np.full((len(series), len(xs)), np.nan)
    for j, (x, y) in enumerate(series):
        for xv, yv in zip(x, y):
            vals[j, idx[xv]] = yv
    n = np.sum(~np.isnan(vals), axis=0)
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        mean = np.nanmean(vals, axis=0)
        sem = np.nanstd(vals, axis=0, ddof=1) / np.sqrt(n)
    return np.array(xs), mean, sem, n


def write_summary(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def sweep_axis(ax):
    """Sweep ticks as 0, 200k, 1M instead of a 1e6 offset."""
    def fmt(x, _):
        if x == 0:
            return "0"
        return f"{x / 1e6:g}M" if abs(x) >= 1e6 else f"{x / 1e3:g}k"
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(fmt))


def legend_outside(ax, title="dG_apoholo (kT)"):
    ax.legend(title=title, fontsize=8, title_fontsize=8, frameon=False, labelcolor=INK,
              loc="upper left", bbox_to_anchor=(1.01, 1.0))


# ----------------------------------------------------------------------------
# Figures 1 and 2: size, holo fraction and strain vs time
# ----------------------------------------------------------------------------
def plot_size(groups, colors, outdir, logx):
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 7.5), sharex=True, constrained_layout=True)
    rows = []
    for gox, runs in groups.items():
        series = [(e[:, 0], e[:, 1]) for e in (r["energy"] for r in runs) if e is not None]
        if series:
            x, m, se, n = average_on_grid(series)
            ax1.plot(x, m, color=colors[gox], linewidth=2, label=fmt_gox(gox))
            rows += [[gox, "dimers", a, b, c, d] for a, b, c, d in zip(x, m, se, n)]
        hs = []
        for r in runs:
            sw = r["switch"]
            if sw is not None:  # every thermo_freq sweeps
                hs.append((sw["sweep"], (sw["NAB_holo"] + sw["NCD_holo"]) / np.maximum(1, sw["NAB"] + sw["NCD"])))
            elif r["snap"] is not None:
                hs.append((r["snap"]["sweep"], r["snap"]["holo"] / np.maximum(1, r["snap"]["dimers"])))
        if hs:
            x, m, se, n = average_on_grid(hs)
            ax2.plot(x, m, color=colors[gox], linewidth=2, label=fmt_gox(gox))
            rows += [[gox, "holo_fraction", a, b, c, d] for a, b, c, d in zip(x, m, se, n)]
    ax1.set_title("Dimers remaining (mean over seeds)", color=INK, fontsize=11, loc="left")
    ax2.set_title("Fraction of remaining dimers that are holo (mean over seeds)", color=INK, fontsize=11, loc="left")
    ax2.set_ylim(-0.02, 1.02)
    ax2.set_xlabel("MC sweeps", color=INK_SECONDARY, fontsize=9)
    for ax in (ax1, ax2):
        style_axes(ax)
        sweep_axis(ax)
        if logx:
            ax.set_xscale("symlog", linthresh=1e4)
    legend_outside(ax1)
    fig.savefig(os.path.join(outdir, "size_vs_time.png"), dpi=150)
    plt.close(fig)
    write_summary(os.path.join(outdir, "summary_size.csv"),
                  ["gox", "quantity", "sweep", "mean", "standard_error", "n_runs"], rows)


def plot_strain(groups, colors, outdir, logx):
    panels = [("rms_length", "RMS bond length strain", "simulation units"),
              ("mean_length", "Mean bond length strain (positive = stretched)", "simulation units"),
              ("rms_angle", "RMS binding angle strain", "degrees"),
              ("mean_angle", "Mean binding angle strain", "degrees"),
              ("rms_dihedral", "RMS dihedral strain", "degrees"),
              ("mean_dihedral", "Mean dihedral strain", "degrees")]
    fig, axes = plt.subplots(3, 2, figsize=(14, 10), sharex=True, constrained_layout=True)
    rows = []
    for k, (key, title, unit) in enumerate(panels):
        ax = axes[k // 2, k % 2]
        for gox, runs in groups.items():
            series = [(r["snap"]["sweep"], r["snap"][key]) for r in runs if r["snap"] is not None]
            if not series:
                continue
            x, m, se, n = average_on_grid(series)
            ax.plot(x, m, color=colors[gox], linewidth=2, label=fmt_gox(gox))
            rows += [[gox, key, a, b, c, d] for a, b, c, d in zip(x, m, se, n)]
        if key.startswith("mean"):
            ax.axhline(0, color=INK_SECONDARY, linewidth=1, linestyle=":")
        ax.set_title(title, color=INK, fontsize=11, loc="left")
        ax.set_ylabel(unit, color=INK_SECONDARY, fontsize=9)
        style_axes(ax)
        sweep_axis(ax)
        if logx:
            ax.set_xscale("symlog", linthresh=1e4)
    for ax in axes[-1]:
        ax.set_xlabel("MC sweeps", color=INK_SECONDARY, fontsize=9)
    legend_outside(axes[0, 1])
    fig.suptitle("Strain of the remaining structure, mean over seeds (dihedral: dimers with a complete "
                 "triangle on both sides only)", color=INK_SECONDARY, fontsize=9, x=0.01, ha="left")
    fig.savefig(os.path.join(outdir, "strain_vs_time.png"), dpi=150)
    plt.close(fig)
    write_summary(os.path.join(outdir, "summary_strain.csv"),
                  ["gox", "quantity", "sweep", "mean", "standard_error", "n_runs"], rows)


# ----------------------------------------------------------------------------
# Figure 4: cooperativity
# ----------------------------------------------------------------------------
def wilson(k, n, z=1.0):
    """Probability estimate and a 1-sigma Wilson interval for k successes in n trials."""
    if n == 0:
        return math.nan, math.nan, math.nan
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, max(0.0, c - h), c + h


def switch_counts(sw, until):
    """Cumulative counts at the last line at or before `until`: dict (which, cls, dir, n, k) -> count."""
    i = len(sw["sweep"]) - 1
    if until is not None:
        ok = np.where(sw["sweep"] <= until)[0]
        if not len(ok):
            return None
        i = ok[-1]
    out = {}
    for col, v in sw.items():
        m = re.match(r"(attempts|accepts)_(AB|CD)_(toholo|toapo)_n(\d)_k(\d)$", col)
        if m:
            out[(m.group(1), m.group(2), m.group(3), int(m.group(4)), int(m.group(5)))] = v[i]
    return out


def plot_cooperativity(groups, colors, outdir, until, min_attempts):
    tot = {}
    for gox, runs in groups.items():
        for r in runs:
            if r["switch"] is None:
                continue
            c = switch_counts(r["switch"], until)
            if c is None:
                continue
            t = tot.setdefault(gox, {})
            for key, v in c.items():
                t[key] = t.get(key, 0) + v
    if not tot:
        print("no apoholo_switch.dat files: skipping switch_cooperativity.png "
              "(they are written by hbv_kmc builds from 2026-11-18 on)")
        return
    rows = []
    for g, t in tot.items():
        for (which, cls, d, n, k), v in t.items():
            if which == "attempts":
                acc = t.get(("accepts", cls, d, n, k), 0)
                p, lo, hi = wilson(acc, v)
                rows.append([g, cls, d, n, k, int(v), int(acc), p, lo, hi])
    write_summary(os.path.join(outdir, "summary_switch.csv"),
                  ["gox", "dimer", "direction", "contact_partners", "holo_partners", "attempts", "accepted",
                   "p_accept", "p_low_1sigma", "p_high_1sigma"], sorted(rows))

    # rows: AB, CD. columns: dimers with 4 contact partners, 3 partners, any number of partners
    cols = [("n = 4 contact partners", [4]), ("n = 3 contact partners", [3]), ("any number of partners", [0, 1, 2, 3, 4])]
    fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharey=True, constrained_layout=True)
    for i, cls in enumerate(("AB", "CD")):
        for j, (ctitle, ns) in enumerate(cols):
            ax = axes[i, j]
            for gox in groups:
                t = tot.get(gox)
                if t is None:
                    continue
                ks, ps, los, his = [], [], [], []
                for k in range(5):
                    att = sum(t.get(("attempts", cls, "toholo", n, k), 0) for n in ns if k <= n)
                    acc = sum(t.get(("accepts", cls, "toholo", n, k), 0) for n in ns if k <= n)
                    if att < min_attempts:
                        continue
                    p, lo, hi = wilson(acc, att)
                    ks.append(k); ps.append(p); los.append(max(0.0, p - lo)); his.append(max(0.0, hi - p))
                if ks:
                    ax.errorbar(ks, ps, yerr=[los, his], color=colors[gox], linewidth=2, marker="o",
                                markersize=5, capsize=0, label=fmt_gox(gox))
            ax.set_ylim(-0.02, 1.02)
            ax.set_xticks(range(5))
            ax.set_title(f"{cls} dimers, {ctitle}", color=INK, fontsize=11, loc="left")
            if j == 0:
                ax.set_ylabel("P(apo → holo switch accepted)", color=INK_SECONDARY, fontsize=9)
            if i == 1:
                ax.set_xlabel("k = holo dimers among its contact partners", color=INK_SECONDARY, fontsize=9)
            style_axes(ax)
    legend_outside(axes[0, 2])
    span = "the whole run" if until is None else f"sweeps 0–{until}"
    fig.suptitle(f"Acceptance of apo → holo switch attempts by number of holo contact partners, pooled over seeds "
                 f"and {span}.\nRising with k = cooperative. Points with fewer than {min_attempts} attempts are omitted; "
                 f"bars are ±1σ. Counts per point are in summary_switch.csv.",
                 color=INK_SECONDARY, fontsize=9, x=0.01, ha="left")
    fig.savefig(os.path.join(outdir, "switch_cooperativity.png"), dpi=150)
    plt.close(fig)


def plot_holo_contacts(groups, colors, outdir, logx, min_expected):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 4.8), constrained_layout=True)
    rows = []
    for gox, runs in groups.items():
        snaps = [r["snap"] for r in runs if r["snap"] is not None]
        if not snaps:
            continue
        # pool over seeds at each sweep: sum observed / sum expected
        xs = sorted(set(np.concatenate([s["sweep"] for s in snaps]).tolist()))
        obs = {x: 0.0 for x in xs}
        exp_ = {x: 0.0 for x in xs}
        hol = {x: 0.0 for x in xs}
        dim = {x: 0.0 for x in xs}
        for s in snaps:
            for x, o, e, h, d in zip(s["sweep"], s["hh_observed"], s["hh_expected"], s["holo"], s["dimers"]):
                obs[x] += o; exp_[x] += e; hol[x] += h; dim[x] += d
        ratio = np.array([obs[x] / exp_[x] if exp_[x] >= min_expected else np.nan for x in xs])
        frac = np.array([hol[x] / dim[x] for x in xs])
        ax1.plot(xs, ratio, color=colors[gox], linewidth=2, label=fmt_gox(gox))
        ax2.plot(frac, ratio, color=colors[gox], linewidth=1.5, marker="o", markersize=3, label=fmt_gox(gox))
        rows += [[gox, x, obs[x], exp_[x], r_, f] for x, r_, f in zip(xs, ratio, frac)]
    for ax in (ax1, ax2):
        ax.axhline(1, color=INK_SECONDARY, linewidth=1, linestyle=":")
        ax.set_ylabel("holo–holo contacts / expected at random", color=INK_SECONDARY, fontsize=9)
        style_axes(ax)
    ax1.set_xlabel("MC sweeps", color=INK_SECONDARY, fontsize=9)
    sweep_axis(ax1)
    if logx:
        ax1.set_xscale("symlog", linthresh=1e4)
    ax2.set_xlabel("holo fraction of the remaining dimers", color=INK_SECONDARY, fontsize=9)
    ax1.set_title("Holo dimers in contact with each other, vs time", color=INK, fontsize=11, loc="left")
    ax2.set_title("Same, vs holo fraction", color=INK, fontsize=11, loc="left")
    legend_outside(ax2)
    fig.suptitle("Expected = the same numbers of holo AB and holo CD dimers placed at random on the same structure. "
                 f"Above 1: holo dimers sit next to each other more than chance. Pooled over seeds; points with "
                 f"fewer than {min_expected:g} expected contacts omitted.",
                 color=INK_SECONDARY, fontsize=9, x=0.01, ha="left")
    fig.savefig(os.path.join(outdir, "holo_contacts.png"), dpi=150)
    plt.close(fig)
    write_summary(os.path.join(outdir, "summary_holo_contacts.csv"),
                  ["gox", "sweep", "holo_holo_contacts", "expected_at_random", "ratio", "holo_fraction"], rows)


# ----------------------------------------------------------------------------
# Figure 3: movies
# ----------------------------------------------------------------------------
def movie_frames(run, infile, every):
    l0, l0h, phi0, theta0 = preferred_values(read_params(infile))
    frames = []
    for sweep, path in find_snapshots(run["dir"])[::every]:
        st = compute_strains(load_snapshot(path), l0, l0h, phi0, theta0)
        frames.append((sweep, st))
    return frames


def render_movie(args):
    run, infile, kind, limit, outpath, every, fps = args
    key = {k: d for k, _, d, _, _ in STRAIN_KINDS}[kind]
    title, unit = {k: (t, u) for k, _, _, t, u in STRAIN_KINDS}[kind]
    frames = movie_frames(run, infile, every)
    if not frames:
        return outpath, 0
    ends0 = frames[0][1]["ends"].reshape(-1, 3)
    center = ends0.mean(axis=0)
    span = np.abs(ends0 - center).max() * 1.05
    norm = TwoSlopeNorm(vcenter=0.0, vmin=-limit, vmax=limit)
    fig = plt.figure(figsize=(7, 6.4), dpi=120)
    ax = fig.add_axes([0.0, 0.0, 0.82, 0.86], projection="3d")
    cax = fig.add_axes([0.84, 0.2, 0.025, 0.55])
    sm = plt.cm.ScalarMappable(norm=norm, cmap=MOVIE_DIVERGING)
    cb = fig.colorbar(sm, cax=cax, extend="both")
    cb.set_label(unit, color=INK_SECONDARY, fontsize=9)
    cb.ax.tick_params(labelsize=8, colors=INK_SECONDARY)
    head = fig.text(0.02, 0.96, "", color=INK, fontsize=11, ha="left", va="top")
    fig.text(0.02, 0.885, "thick = holo, thin = apo, dotted gray = no value", color=INK_SECONDARY, fontsize=8,
             ha="left", va="top")
    writer = FFMpegWriter(fps=fps, bitrate=2400)
    with writer.saving(fig, outpath, dpi=120):
        for sweep, st in frames:
            ax.cla()
            ends = st["ends"]
            values = st[key]
            widths = np.where(st["holo"], 3.5, 1.4)
            has = ~np.isnan(values)
            if (~has).any():
                ax.add_collection3d(Line3DCollection(ends[~has], colors=NO_VALUE, linewidths=widths[~has],
                                                     linestyles="dotted"))
            if has.any():
                lc = Line3DCollection(ends[has], cmap=MOVIE_DIVERGING, norm=norm, linewidths=widths[has])
                lc.set_array(values[has])
                ax.add_collection3d(lc)
            for i, axis in enumerate("xyz"):
                getattr(ax, f"set_{axis}lim")(center[i] - span, center[i] + span)
            ax.set_box_aspect((1, 1, 1))
            ax.view_init(elev=20, azim=35)
            ax.set_axis_off()
            head.set_text(f"{title}   dG_apoholo = {fmt_gox(run['gox'])} kT, seed {run['seed']}\n"
                          f"sweep {sweep:>8d}   {len(values)} dimers, {int(st['holo'].sum())} holo")
            writer.grab_frame()
    plt.close(fig)
    return outpath, len(frames)


def movie_limits(movie_runs, infile_of, every):
    """Color limit per strain kind: 98th percentile of |strain| over all movie frames,
    shared by all gox values so the movies can be compared."""
    vals = {k: [] for k, *_ in STRAIN_KINDS}
    for run in movie_runs:
        for _, st in movie_frames(run, infile_of(run), every):
            for kind, _, key, _, _ in STRAIN_KINDS:
                v = st[key]
                vals[kind].append(np.abs(v[~np.isnan(v)]))
    return {k: (float(np.percentile(np.concatenate(v), 98)) if v and np.concatenate(v).size else 1.0)
            for k, v in vals.items()}


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("parent", help="directory holding the <base>_gox=<dG> folders")
    ap.add_argument("--input", default=None,
                    help="the .in file (for the preferred lengths and angles); default: each gox's .in in "
                         "PARENT/<base>_dG_sweep_scratch/ or PARENT/")
    ap.add_argument("--outdir", default=None, help="output directory (default: PARENT/analysis)")
    ap.add_argument("--jobs", type=int, default=4, help="parallel processes for reading runs and making movies")
    ap.add_argument("--min-start", type=int, default=60,
                    help="skip runs whose first restart file has fewer dimers than this")
    ap.add_argument("--no-movies", action="store_true")
    ap.add_argument("--movie-seed", type=int, default=None,
                    help="seed to make movies of (default: the lowest-numbered seed that ran to the end)")
    ap.add_argument("--movie-every", type=int, default=1, help="use every K-th restart file as a movie frame")
    ap.add_argument("--fps", type=int, default=12)
    ap.add_argument("--until", type=int, default=None,
                    help="cooperativity: only count switch attempts up to this sweep")
    ap.add_argument("--min-attempts", type=int, default=20,
                    help="cooperativity: omit points with fewer attempts than this")
    ap.add_argument("--logx", action="store_true", help="symmetric-log sweep axis")
    args = ap.parse_args()

    outdir = args.outdir or os.path.join(args.parent, "analysis")
    cachedir = os.path.join(outdir, "cache")
    os.makedirs(cachedir, exist_ok=True)

    runs = find_runs(args.parent)
    if not runs:
        sys.exit(f"no <base>_gox=<dG>/seed=<n> directories in {args.parent}")
    infile_of = lambda r: input_for(args.parent, r, args.input)
    missing_in = sorted({r["name"] for r in runs if infile_of(r) is None})
    if missing_in:
        sys.exit("no input file found for " + ", ".join(missing_in) + "; pass --input")

    with Pool(max(1, args.jobs)) as pool:
        results = pool.map(analyse_run, [(r, infile_of(r), cachedir) for r in runs])

    used, table = [], []
    for run, snap in results:
        run["snap"] = snap
        run["energy"] = load_energy(run)
        run["switch"] = load_switch(run)
        start = int(snap["dimers"][0]) if snap is not None else 0
        last = int(snap["sweep"][-1]) if snap is not None else 0
        ok = snap is not None and start >= args.min_start
        reason = "" if ok else ("no restart files" if snap is None else
                                f"starts with {start} dimers (initial_config not read?)")
        table.append([fmt_gox(run["gox"]), run["seed"], start, last, int(snap["dimers"][-1]) if snap is not None else "",
                      run["switch"] is not None, "yes" if ok else "no: " + reason])
        if ok:
            used.append(run)
    write_summary(os.path.join(outdir, "runs.csv"),
                  ["gox", "seed", "start_dimers", "last_sweep", "end_dimers", "has_switch_file", "used"], table)
    if not used:
        sys.exit("no usable runs (see runs.csv)")
    last_sweep = max(int(r["snap"]["sweep"][-1]) for r in used)

    groups = {}
    for r in sorted(used, key=lambda r: -r["gox"]):
        groups.setdefault(r["gox"], []).append(r)
    colors = gox_colors(list(groups))
    print("runs used per gox (seeds that reached the last sweep / all used seeds):")
    for gox, rs in groups.items():
        full = sum(1 for r in rs if int(r["snap"]["sweep"][-1]) == last_sweep)
        print(f"  gox={fmt_gox(gox):>6}: {full}/{len(rs)}")
    skipped = len(runs) - len(used)
    if skipped:
        print(f"{skipped} runs skipped, see runs.csv")

    plot_size(groups, colors, outdir, args.logx)
    plot_strain(groups, colors, outdir, args.logx)
    plot_cooperativity(groups, colors, outdir, args.until, args.min_attempts)
    plot_holo_contacts(groups, colors, outdir, args.logx, min_expected=3.0)

    if not args.no_movies:
        movie_runs = []
        for gox, rs in groups.items():
            if args.movie_seed is not None:
                pick = [r for r in rs if r["seed"] == args.movie_seed]
            else:
                pick = [r for r in rs if int(r["snap"]["sweep"][-1]) == last_sweep] or rs
            if pick:
                movie_runs.append(min(pick, key=lambda r: r["seed"]))
        print(f"movies of {len(movie_runs)} runs; computing shared color limits")
        limits = movie_limits(movie_runs, infile_of, args.movie_every)
        print("color limits (98th percentile of |strain|): " +
              ", ".join(f"{k} {v:.3g}" for k, v in limits.items()))
        moviedir = os.path.join(outdir, "movies")
        os.makedirs(moviedir, exist_ok=True)
        tasks = [(r, infile_of(r), kind, limits[kind],
                  os.path.join(moviedir, f"gox={fmt_gox(r['gox'])}_seed={r['seed']}_{kind}.mp4"),
                  args.movie_every, args.fps)
                 for r in movie_runs for kind, *_ in STRAIN_KINDS]
        with Pool(max(1, args.jobs)) as pool:
            for path, n in pool.imap_unordered(render_movie, tasks):
                print(f"  wrote {os.path.basename(path)} ({n} frames)")
    print(f"wrote figures and CSV files to {outdir}")


if __name__ == "__main__":
    main()
