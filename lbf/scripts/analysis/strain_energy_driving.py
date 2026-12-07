"""Which strain energy (bond stretch, binding angle, dihedral) pays for disassembly,
across a gox (dG_apoholo) sweep.

For every restart snapshot (every 10^4 sweeps) of every run:

1. Stored energy: the stretch, angle and dihedral energy of the structure
   (strain_energy_terms; matches the 'energy' column of energy.dat).

2. Release on removal: every removal that the three moves which remove ~95% of
   the dimers could make from this snapshot is evaluated without carrying it out:
     interior  a dimer between two triangles (attempt_remove_interior_dimer)
     merge     a dimer bordering a hole (attempt_remove_merge_dimer)
     fragment  a piece of >= 2 dimers attached to the rest through one vertex,
               the largest piece staying (attempt_release_fragment)
   with the eligibility rules of those moves (keep at least a triangle, never
   leave a new vertex with a single dimer, a merge must not split the structure
   unless the dimer is pendant, interior: distinct apexes and <= 6 dimers at its
   ends; the overlap checks are not reproduced). For each, the change in each
   energy term, the binding free energy of the contacts broken and the apo/holo
   term give the move's df exactly as in the C++:
     interior / merge:  df = dE_elastic - gbb - dg_conf + mu   (mu = dmu for AB, muCD for CD)
     fragment:          df = dE_elastic - gbb
   Each candidate is weighted by min(1, exp(-df)), its Metropolis acceptance
   (move-specific proposal factors are left out), so the weighted means are the
   expected energy released per removed dimer in accepted removals.

Outputs (analysis directory):
  strain_energy_snapshots.csv   per snapshot: stored energies and the weighted sums per move
  strain_energy_driving.csv     per gox and move: weighted release per removed dimer
  strain_energy_stored.png      stored energy per dimer vs time, per term
  strain_energy_driving.png     energy released per removed dimer, per term, vs gox

Usage:
  python strain_energy_driving.py /home/lfrechet/storage1/disassembly [--jobs 20]
"""
import argparse
import csv
import glob
import os
import re
import sys
from collections import defaultdict
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from strain_analysis import find_snapshots, load_snapshot  # noqa: E402
from strain_energy_terms import Model, bind_energy, binding_table, energies, prepare  # noqa: E402

MOVES = ["interior", "merge", "fragment"]
TERMS = ["stretch", "angle", "dihedral"]
SUMS = ["n_cand", "W", "Wn", "Wholo"] + [f"W_{t}" for t in TERMS] + ["W_bind", "W_conf"]


# ----------------------------------------------------------------------------
# Topology helpers
# ----------------------------------------------------------------------------
def in_triangle(nxt, h):
    a = nxt[h]
    if a < 0:
        return False
    b = nxt[a]
    return b >= 0 and nxt[b] == h


def degrees(vin, alive):
    return np.bincount(vin[alive], minlength=vin.max() + 1 if len(vin) else 1)


def components(edges, nodes):
    """Union-find over vertex pairs; returns {node: root}."""
    parent = {v: v for v in nodes}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    return {v: find(v) for v in nodes}


def new_dangling(vin, alive_before, alive_after):
    d0 = degrees(vin, alive_before)
    d1 = degrees(vin, alive_after)
    return np.any((d1 == 1) & (d0 != 1))


def connected(vin, vout, alive):
    h = np.where(alive)[0]
    if len(h) == 0:
        return True
    nodes = set(vin[h]) | set(vout[h])
    root = components(zip(vin[h], vout[h]), nodes)
    return len(set(root.values())) == 1


def only_triangle_left(nxt, alive):
    h = np.where(alive)[0]
    return len(h) == 6 and all(in_triangle(nxt, x) and alive[nxt[x]] and alive[nxt[nxt[x]]] for x in h)


# ----------------------------------------------------------------------------
# Candidate removals
# ----------------------------------------------------------------------------
def evaluate(s, m, gb, removed, kind, base):
    """Energy change etc. if the halfedges in `removed` leave."""
    nxt, prv, typ = s["nxt"].copy(), s["prv"].copy(), s["type"]
    alive = np.ones(len(typ), bool)
    alive[removed] = False
    rem = ~alive
    # contacts broken: directed contacts g -> nxt[g] with exactly one end removed
    g = np.where(nxt >= 0)[0]
    cross = g[rem[g] != rem[nxt[g]]]
    gbb = float(gb[typ[cross], typ[nxt[cross]]].sum())
    nxt[alive & (nxt >= 0) & np.isin(nxt, removed)] = -1
    prv[alive & (prv >= 0) & np.isin(prv, removed)] = -1
    after = energies(s, m, nxt, prv, alive)
    dE = [a - b for a, b in zip(after, base)]
    dimers = [h for h in removed if h < s["op"][h]]
    nholo = int(s["holo"][dimers].sum())
    conf, mu = 0.0, 0.0
    if kind != "fragment":
        for h in dimers:
            mu += m.mu[typ[h]]
            if s["holo"][h]:
                conf += m.dgintra["CD" if typ[h] in (0, 3) else "AB"]
    df = sum(dE) - gbb - conf + mu
    return len(dimers), nholo, dE, -gbb, conf - mu, df


def candidates(s, m):
    """Yield (kind, halfedges removed) for every eligible removal."""
    nxt, prv, op, vin, vout = s["nxt"], s["prv"], s["op"], s["vin"], s["vout"]
    n = len(vin)
    all_alive = np.ones(n, bool)
    deg = degrees(vin, all_alive)
    ndimers = n // 2
    for h in range(n):
        if h > op[h]:
            continue
        o = op[h]
        rem = np.array([h, o])
        after = all_alive.copy()
        after[rem] = False
        th, to = in_triangle(nxt, h), in_triangle(nxt, o)
        if th and to:
            a, b = vin[h], vout[h]
            c, d = vout[nxt[h]], vout[nxt[o]]
            if c != d and len({a, b, c, d}) == 4 and deg[a] <= 6 and deg[b] <= 6 and ndimers - 1 >= 3:
                yield "interior", rem
            continue
        # merge: borders a hole; the other side a hole or a triangle
        if ndimers - 1 < 3 or (ndimers - 1 == 3 and not only_triangle_left(nxt, after)):
            continue
        if new_dangling(vin, all_alive, after):
            continue
        if not connected(vin, vout, after):
            continue  # would split the structure
        yield "merge", rem
    # fragments: cut at each vertex
    verts = np.unique(vin)
    for v0 in verts:
        if deg[v0] < 2:
            continue
        hs = [h for h in range(n) if h < op[h]]
        others = [(vin[h], vout[h]) for h in hs if vin[h] != v0 and vout[h] != v0]
        nodes = set(vin) - {v0}
        root = components(others, nodes)
        piece = {}
        for h in hs:
            a, b = vin[h], vout[h]
            u = b if a == v0 else a
            piece.setdefault(root[u], []).append(h)
        if len(piece) < 2:
            continue
        keep = max(piece, key=lambda r: len(piece[r]))
        for r, ds in piece.items():
            if r == keep or len(ds) < 2:
                continue
            rem = np.array(ds + [op[h] for h in ds])
            after = all_alive.copy()
            after[rem] = False
            left = after.sum()
            if left < 6 or (left == 6 and not only_triangle_left(nxt, after)):
                continue
            if new_dangling(vin, all_alive, after):
                continue
            yield "fragment", rem


def analyse_run(task):
    run_dir, infile, gox, seed = task
    m = Model(infile)
    gb = binding_table(os.path.join(run_dir, "prod", "parameters_run.out"))
    rows, cands = [], []
    for sweep, path in find_snapshots(run_dir):
        s = load_snapshot(path)
        n = len(s["type"])
        if n == 0:
            continue
        s = prepare(s, m)
        alive = np.ones(n, bool)
        base = energies(s, m, s["nxt"], s["prv"], alive)
        row = dict(gox=gox, seed=seed, sweep=sweep, dimers=n // 2,
                   holo=int(s["holo"][np.arange(n) < s["op"]].sum()),
                   E_stretch=base[0], E_angle=base[1], E_dihedral=base[2],
                   E_bind=bind_energy(gb, s["type"], s["nxt"], alive))
        acc = {k: dict.fromkeys(SUMS, 0.0) for k in MOVES}
        for kind, rem in candidates(s, m):
            nd, nh, dE, cost, conf, df = evaluate(s, m, gb, rem, kind, base)
            w = 1.0 if df <= 0 else float(np.exp(-df))
            cands.append([gox, seed, sweep, MOVES.index(kind), nd, nh, -dE[0], -dE[1], -dE[2], cost, conf, df])
            a = acc[kind]
            a["n_cand"] += 1
            a["W"] += w
            a["Wn"] += w * nd
            a["Wholo"] += w * nh
            for t, x in zip(TERMS, dE):
                a[f"W_{t}"] += -w * x  # released energy (positive = strain relieved)
            a["W_bind"] += w * cost
            a["W_conf"] += w * conf
        for k in MOVES:
            for q in SUMS:
                row[f"{k}_{q}"] = acc[k][q]
        rows.append(row)
    return rows, cands


# ----------------------------------------------------------------------------
def move_counts(data_dir):
    """Dimers removed by each move per gox, from the cumulative counters in the job logs."""
    counts = defaultdict(lambda: defaultdict(float))
    for f in glob.glob(os.path.join(data_dir, "*_scratch", "*gox=*_*.out")):
        mm = re.search(r"gox=(-?[\d.]+)_(\d+)\.out$", f)
        if not mm:
            continue
        g = float(mm.group(1))
        last, cur = {}, {}
        for line in open(f, errors="replace"):
            if "INTERIOR DIMER REMOVED" in line:
                cur["interior"] = int(line.split()[4])
            elif "HOLE MERGE DIMER REMOVED" in line:
                cur["merge"] = int(line.split()[5])
            elif "FRAGMENTS RELEASED" in line:
                cur["fragment"] = int(re.search(r"\((\d+) dimers", line).group(1))
            elif "NCD_Hex" in line:
                last = dict(cur)
        for k in MOVES:
            counts[g][k] += last.get(k, 0)
    return counts


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("data_dir")
    ap.add_argument("--out", default=None)
    ap.add_argument("--jobs", type=int, default=20)
    ap.add_argument("--reuse", action="store_true", help="reuse the saved snapshot and candidate files")
    ap.add_argument("--boot", type=int, default=500, help="bootstrap resamples over runs")
    args = ap.parse_args()
    out = args.out or os.path.join(args.data_dir, "analysis")
    os.makedirs(out, exist_ok=True)
    snap_csv = os.path.join(out, "strain_energy_snapshots.csv")

    cand_npz = os.path.join(out, "strain_energy_candidates.npz")
    if args.reuse and os.path.exists(snap_csv) and os.path.exists(cand_npz):
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(snap_csv))]
        C = np.load(cand_npz)["c"]
    else:
        tasks = []
        for run_dir in sorted(glob.glob(os.path.join(args.data_dir, "*gox=*", "seed=*"))):
            g = float(re.search(r"gox=(-?[\d.]+)", run_dir).group(1))
            seed = int(re.search(r"seed=(\d+)", run_dir).group(1))
            name = os.path.basename(os.path.dirname(run_dir))
            infile = glob.glob(os.path.join(args.data_dir, "*_scratch", name + ".in"))
            if not infile:
                print(f"skipping {run_dir}: no {name}.in")
                continue
            tasks.append((run_dir, infile[0], g, seed))
        rows, cl = [], []
        with Pool(args.jobs) as pool:
            for r, c in pool.imap_unordered(analyse_run, tasks):
                rows += r
                cl += c
        rows.sort(key=lambda r: (r["gox"], r["seed"], r["sweep"]))
        with open(snap_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        C = np.array(cl)
        np.savez_compressed(cand_npz, c=C, columns=np.array(CAND_COLS))
        print(f"wrote {snap_csv}, {cand_npz} ({len(C)} candidate removals)")

    summary = summarize(C, move_counts(args.data_dir), args.boot)
    sum_csv = os.path.join(out, "strain_energy_driving.csv")
    with open(sum_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)
    print(f"wrote {sum_csv}")
    for r in summary:
        print(f"gox {r['gox']:6g} {r['move']:>9}: removals {r['share']:4.0%}  per removed dimer: "
              + "  ".join(f"{t} {r[t]:5.1f} [{r[t + '_lo']:5.1f},{r[t + '_hi']:5.1f}]" for t in TERMS + ["contacts"])
              + f"  holo+mu term {r['conf']:4.1f}  eff. candidates {r['n_eff']:6.1f}")
    make_figures(rows, summary, out)


CAND_COLS = ["gox", "seed", "sweep", "move", "dimers", "holo", "release_stretch", "release_angle",
             "release_dihedral", "contacts", "conf", "df"]
QUANT = TERMS + ["contacts", "conf"]


def weighted_per_dimer(c):
    """Acceptance-weighted energy per removed dimer for candidate rows c."""
    w = np.where(c[:, 11] <= 0, 1.0, np.exp(-np.clip(c[:, 11], 0, 700)))
    wn = np.sum(w * c[:, 4])
    if wn <= 0:
        return None
    cols = {"stretch": 6, "angle": 7, "dihedral": 8, "contacts": 9, "conf": 10}
    res = {q: np.sum(w * c[:, cols[q]]) / wn for q in QUANT}
    res["n_eff"] = w.sum() ** 2 / np.sum(w ** 2)
    res["holo_share"] = np.sum(w * c[:, 5]) / wn
    return res


def summarize(C, counts, nboot, rng=np.random.default_rng(0)):
    """Per gox: weighted energy per removed dimer for each move, and all moves
    combined with the shares of removed dimers from the job logs. 95% intervals
    from resampling runs."""
    out = []
    for g in sorted(set(C[:, 0]), key=abs):
        cg = C[C[:, 0] == g]
        seeds = np.unique(cg[:, 1])
        by_seed = {sd: cg[cg[:, 1] == sd] for sd in seeds}
        tot = sum(counts[g].values())
        shares = {k: (counts[g][k] / tot if tot else 0) for k in MOVES}

        def estimate(sample_seeds):
            c = np.concatenate([by_seed[sd] for sd in sample_seeds])
            per = {k: weighted_per_dimer(c[c[:, 3] == i]) for i, k in enumerate(MOVES)}
            comb = {q: sum(shares[k] * per[k][q] for k in MOVES if per[k]) for q in QUANT}
            return per, comb

        per, comb = estimate(seeds)
        boots = [estimate(rng.choice(seeds, len(seeds))) for _ in range(nboot)]
        for k in MOVES + ["all"]:
            est = comb if k == "all" else per[k]
            if est is None:
                continue
            r = dict(gox=g, move=k, share=1.0 if k == "all" else shares[k],
                     removed=tot if k == "all" else counts[g][k])
            for q in QUANT:
                vals = [(b[1] if k == "all" else (b[0][k] or {})).get(q, np.nan) for b in boots]
                lo, hi = np.nanpercentile(vals, [2.5, 97.5])
                r[q], r[q + "_lo"], r[q + "_hi"] = est[q], lo, hi
            r["n_eff"] = np.nan if k == "all" else est["n_eff"]
            r["holo_share"] = np.nan if k == "all" else est["holo_share"]
            out.append(r)
    return out


def make_figures(rows, summary, out):
    import matplotlib
    matplotlib.rc_file_defaults()  # your matplotlibrc (strain_analysis turns LaTeX off)
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from plot_dimers_vs_time import PARAM_LABELS
    from plot_gox_summary import gox_colors, panel_letter, legend

    kT = r"($k_{\text{B}}T$)"
    goxs = sorted({r["gox"] for r in rows}, key=abs)
    vals, colors = gox_colors(goxs)
    w, h = plt.rcParams["figure.figsize"]

    # stored energy per dimer vs time (mean over runs that still have dimers)
    fig, axes = plt.subplots(1, 3, figsize=(3 * w, h), constrained_layout=True)
    names = {"stretch": "bond stretch", "angle": "binding angle", "dihedral": "dihedral"}
    for i, t in enumerate(TERMS):
        ax = axes[i]
        for g in vals:
            by_sweep = defaultdict(list)
            for r in rows:
                if r["gox"] == g and r["dimers"] > 0:
                    by_sweep[r["sweep"]].append(r[f"E_{t}"] / r["dimers"])
            x = np.array(sorted(by_sweep))
            y = np.array([np.mean(by_sweep[k]) for k in x])
            ax.plot(x / 1e5, y, color=colors[g], lw=1.0, label=f"${g:g}$")
        ax.set_xlabel(r"MC sweeps, $t/10^5$", labelpad=0)
        ax.set_ylabel(f"{names[t]} / dimer {kT}")
        ax.set_xlim(0, 10)
        ax.set_ylim(bottom=0)
        panel_letter(ax, "ABC"[i])
    legend(fig, axes, vals, ncol=2)
    p = os.path.join(out, "strain_energy_stored.png")
    fig.savefig(p)
    plt.close(fig)
    print(f"wrote {p}")

    # energy released per removed dimer vs gox: A all moves combined, B interior, C hole merge
    cmap = plt.colormaps["plasma"]
    tc = {"stretch": cmap(0.05), "angle": cmap(0.45), "dihedral": cmap(0.75)}
    fig, axes = plt.subplots(1, 3, figsize=(3 * w, h), constrained_layout=True, sharey=True)
    titles = {"all": "all removals", "interior": "interior removals", "merge": "hole-merge removals"}
    for i, k in enumerate(["all", "interior", "merge"]):
        ax = axes[i]
        rr = [r for r in summary if r["move"] == k and r["removed"] >= 10]
        gx = np.array([r["gox"] for r in rr])
        for t in TERMS:
            y = np.array([r[t] for r in rr])
            err = np.array([[r[t] - r[t + "_lo"] for r in rr], [r[t + "_hi"] - r[t] for r in rr]])
            ax.errorbar(gx, y, yerr=np.clip(err, 0, None), color=tc[t], marker="o", ms=3, lw=1.0, capsize=1.5,
                        label=names[t])
        y = np.array([r["contacts"] for r in rr])
        ax.plot(gx, y, color="0.45", ls="--", marker="o", ms=3, mfc="white", lw=1.0, label="contacts broken")
        ax.set_xlabel(PARAM_LABELS["gox"], labelpad=1)
        ax.invert_xaxis()
        ax.set_title(titles[k], fontsize=9)
        panel_letter(ax, "ABC"[i])
    axes[0].set_ylabel(f"per removed dimer {kT}")
    axes[0].set_ylim(bottom=0)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, fontsize=8, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5),
               handlelength=1.5)
    p = os.path.join(out, "strain_energy_driving.png")
    fig.savefig(p)
    plt.close(fig)
    print(f"wrote {p}")


if __name__ == "__main__":
    main()
