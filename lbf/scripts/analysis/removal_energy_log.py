"""Energy budget of the accepted removals, from prod/removals.dat (written when the
input has log_removals: 1; one line per accepted interior, hole-merge or fragment
removal, logged before the dimers are deleted).

Each line has, for the removal as the move evaluated it:
  dE_stretch, dE_angle, dE_dihedral   change of each elastic term (after - before)
  contacts                            binding free energy of the contacts broken (< 0)
  conf, mu                            the apo/holo intradimer term and chemical potential
  df = dE_stretch + dE_angle + dE_dihedral - contacts - conf + mu

Released strain is -dE. Results are per removed dimer, pooled over seeds.

Usage:
  python removal_energy_log.py RUNS_DIR [--out DIR]
    RUNS_DIR holds gox=<value>/seed=*/prod/removals.dat
"""
import argparse
import csv
import glob
import os
import re
import sys
from collections import defaultdict

import numpy as np

TERMS = ["stretch", "angle", "dihedral"]
NAMES = {"stretch": "bond stretch", "angle": "binding angle", "dihedral": "dihedral"}


def read_log(path):
    head, rows = None, []
    for line in open(path):
        t = line.strip().split(",")
        if t[0] == "sweep":
            head, rows = t, []
        elif head and len(t) == len(head):
            rows.append(dict(zip(head, t)))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs_dir")
    ap.add_argument("--out", default=None)
    ap.add_argument("--boot", type=int, default=1000)
    args = ap.parse_args()
    out = args.out or args.runs_dir
    rng = np.random.default_rng(0)

    data = defaultdict(list)  # gox -> list of (seed, move, dimers, holo, rel_s, rel_a, rel_d, contacts, conf, mu, df, sweep)
    for f in sorted(glob.glob(os.path.join(args.runs_dir, "gox=*", "seed=*", "prod", "removals.dat"))):
        g = float(re.search(r"gox=(-?[\d.]+)", f).group(1))
        seed = int(re.search(r"seed=(\d+)", f).group(1))
        for r in read_log(f):
            data[g].append((seed, r["move"], int(r["dimers"]), int(r["holo"]),
                            -float(r["dE_stretch"]), -float(r["dE_angle"]), -float(r["dE_dihedral"]),
                            -float(r["contacts"]), float(r["conf"]), float(r["mu"]), float(r["df"]), int(r["sweep"])))
    if not data:
        sys.exit("no removals.dat found")

    summary = []
    for g in sorted(data, key=abs):
        rows = data[g]
        seeds = sorted({r[0] for r in rows})
        for move in ["all", "interior", "merge", "fragment"]:
            rr = [r for r in rows if move == "all" or r[1] == move]
            if not rr:
                continue

            def per_dimer(sample):
                a = np.array([r[2:11] for r in sample], dtype=float)
                n = a[:, 0].sum()
                return {"stretch": a[:, 2].sum() / n, "angle": a[:, 3].sum() / n, "dihedral": a[:, 4].sum() / n,
                        "contacts": a[:, 5].sum() / n, "conf": a[:, 6].sum() / n, "mu": a[:, 7].sum() / n,
                        "holo_share": a[:, 1].sum() / n}
            est = per_dimer(rr)
            by_seed = {s: [r for r in rr if r[0] == s] for s in seeds}
            boots = []
            for _ in range(args.boot):
                sample = [r for s in rng.choice(seeds, len(seeds)) for r in by_seed[s]]
                if sample:
                    boots.append(per_dimer(sample))
            res = dict(gox=g, move=move, events=len(rr), dimers=sum(r[2] for r in rr), seeds=len(seeds))
            el = sum(est[t] for t in TERMS)
            for q in TERMS + ["contacts", "conf", "mu", "holo_share"]:
                lo, hi = np.percentile([b[q] for b in boots], [2.5, 97.5]) if len(seeds) > 1 else (np.nan, np.nan)
                res[q], res[q + "_lo"], res[q + "_hi"] = est[q], lo, hi
            for t in TERMS:
                res[f"share_{t}"] = est[t] / el if el else np.nan
            summary.append(res)
            print(f"gox {g:6g} {move:>9}: {res['events']:4d} removals, {res['dimers']:4d} dimers | per dimer released: "
                  + "  ".join(f"{NAMES[t]} {est[t]:5.1f} [{res[t + '_lo']:5.1f},{res[t + '_hi']:5.1f}] ({res['share_' + t]:4.0%})" for t in TERMS)
                  + f" | contacts {est['contacts']:5.1f}  holo {est['conf']:3.1f}  mu {est['mu']:4.1f}")

    path = os.path.join(out, "removal_energy_summary.csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)
    print(f"wrote {path}")
    figure(summary, out)


def figure(summary, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from plot_dimers_vs_time import PARAM_LABELS
    from plot_gox_summary import panel_letter

    kT = r"($k_{\text{B}}T$)"
    cmap = plt.colormaps["plasma"]
    tc = {"stretch": cmap(0.05), "angle": cmap(0.45), "dihedral": cmap(0.75)}
    w, h = plt.rcParams["figure.figsize"]
    rr = [r for r in summary if r["move"] == "all"]
    gx = np.array([r["gox"] for r in rr])
    fig, axes = plt.subplots(1, 2, figsize=(2 * w, h), constrained_layout=True)
    ax = axes[0]
    for t in TERMS:
        y = np.array([r[t] for r in rr])
        err = np.array([[r[t] - r[t + "_lo"] for r in rr], [r[t + "_hi"] - r[t] for r in rr]])
        ax.errorbar(gx, y, yerr=np.nan_to_num(np.clip(err, 0, None)), color=tc[t], marker="o", ms=3, lw=1.0,
                    capsize=1.5, label=NAMES[t])
    ax.plot(gx, [r["contacts"] for r in rr], color="0.45", ls="--", marker="o", ms=3, mfc="white", lw=1.0,
            label="contacts broken")
    ax.set_xlabel(PARAM_LABELS["gox"], labelpad=1)
    ax.set_ylabel(f"per removed dimer {kT}")
    ax.set_ylim(bottom=0)
    ax.invert_xaxis()
    ax = axes[1]
    pos = np.arange(len(rr))
    bottom = np.zeros(len(rr))
    for t in TERMS:
        y = np.array([max(r[f"share_{t}"], 0) for r in rr])
        ax.bar(pos, y, bottom=bottom, color=tc[t], width=0.75, label=NAMES[t])
        bottom += y
    ax.set_xticks(pos, [f"${g:g}$" for g in gx])
    ax.set_xlabel(PARAM_LABELS["gox"], labelpad=1)
    ax.set_ylabel("share of strain released")
    ax.set_ylim(0, 1)
    for a, L in zip(axes, "AB"):
        panel_letter(a, L)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, fontsize=8, frameon=False, handlelength=1.5, loc="center left",
               bbox_to_anchor=(1.0, 0.5))
    p = os.path.join(out, "removal_energy.png")
    fig.savefig(p)
    print(f"wrote {p}")


if __name__ == "__main__":
    main()
