import matplotlib.pyplot as plt
import numpy as np
import glob
import os
import re

# Average assembly size (NE = number of dimers) at the final frame of each
# trajectory, vs gox. Mean over seeds, error bars = +/- 2*SEM.

base_pattern = '/home/lfrechet/storage1/disassembly/disassembly_crosslinked_extreme_gox=*'
seeds = range(1, 11)
final_sweep = 1000000      # full-length run
complete_only = True      # True: drop runs that stopped before final_sweep

gox_vals = []
means = []
sems = []
for folder in glob.glob(base_pattern):
    gox = float(re.search(r'gox=(-?[\d.]+)', folder).group(1))
    sizes = []
    for seed in seeds:
        myfile = folder + '/seed=%d/prod/energy.dat' % seed
        if not os.path.isfile(myfile):
            print('missing: %s' % myfile)
            continue
        data = np.genfromtxt(myfile, dtype=float, delimiter=',', names=True, usecols=('sweep', 'NE'))
        last = data[-1]
        if last['sweep'] < final_sweep:
            print('gox=%g seed=%d stopped at sweep %d (NE=%d)%s'
                  % (gox, seed, last['sweep'], last['NE'], ', excluded' if complete_only else ''))
            if complete_only:
                continue
        sizes.append(last['NE'])
    sizes = np.array(sizes)
    gox_vals.append(gox)
    means.append(sizes.mean())
    sems.append(sizes.std(ddof=1) / np.sqrt(len(sizes)))
    print('gox=%g  n=%d  mean=%.2f  sem=%.2f' % (gox, len(sizes), means[-1], sems[-1]))

order = np.argsort(gox_vals)
gox_vals = np.array(gox_vals)[order]
means = np.array(means)[order]
sems = np.array(sems)[order]

fig = plt.figure()
ax = plt.gca()

plt.errorbar(gox_vals, means, yerr=2*sems, fmt='o-', markersize=3, capsize=2)
ax.set_xlabel(r'oxidation free energy ($g_{\text{ox}}$)')
ax.set_ylabel(r'final assembly size ($n_{\text{dimer}}$)')
ax.set_ylim([0, 125])

#outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'plots')
outdir = '/home/lfrechet/research/capsid-assembly/hbv_assembly/disassembly/HBV_KMC/lbf/plots/'#os.path.join(os.path.dirname(os.path.abspath(__file__)), 'plots')
os.makedirs(outdir, exist_ok=True)
plt.savefig(os.path.join(outdir, 'final_size_vs_gox.png'))
