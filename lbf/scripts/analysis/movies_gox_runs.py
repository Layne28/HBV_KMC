"""Strain movies (bond, binding angle, dihedral) for runs laid out as
PARENT/gox=<g>/seed=<n>/restart_lammps_<sweep>.dat with the inputs at PARENT/gox=<g>.in
(the layout of the logged removal runs). Uses render_movie from gox_sweep_analysis.py;
the color limit of each strain kind is shared by all the movies.

Usage:
  python movies_gox_runs.py PARENT [--seed 1] [--jobs 4] [--fps 12] [--out PARENT/movies]
"""
import argparse
import glob
import os
import re
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gox_sweep_analysis import STRAIN_KINDS, fmt_gox, movie_limits, render_movie  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("parent")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--fps", type=int, default=12)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    out = args.out or os.path.join(args.parent, "movies")
    os.makedirs(out, exist_ok=True)

    runs = []
    for d in glob.glob(os.path.join(args.parent, "gox=*", f"seed={args.seed}")):
        g = float(re.search(r"gox=(-?[\d.]+)", d).group(1))
        infile = os.path.join(args.parent, f"gox={fmt_gox(g)}.in")
        runs.append(dict(gox=g, seed=args.seed, dir=d, infile=infile))
    runs.sort(key=lambda r: -r["gox"])
    if not runs:
        sys.exit("no runs found")
    infile_of = lambda r: r["infile"]
    limits = movie_limits(runs, infile_of, 1)
    print("color limits (98th percentile of |strain|): " + ", ".join(f"{k} {v:.3g}" for k, v in limits.items()))
    tasks = [(r, r["infile"], kind, limits[kind],
              os.path.join(out, f"gox={fmt_gox(r['gox'])}_seed={r['seed']}_{kind}.mp4"), 1, args.fps)
             for r in runs for kind, *_ in STRAIN_KINDS]
    with Pool(max(1, args.jobs)) as pool:
        for path, n in pool.imap_unordered(render_movie, tasks):
            print(f"wrote {path} ({n} frames)", flush=True)


if __name__ == "__main__":
    main()
