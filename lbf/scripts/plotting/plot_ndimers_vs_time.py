import matplotlib.pyplot as plt
import numpy as np
import sys
import os

seednum=1
base_folder = '/home/lfrechet/storage1/disassembly/disassembly_crosslinked_extreme_gox=-50'
myfile = base_folder + '/seed=%d/prod/energy.dat' % seednum

data = np.genfromtxt(myfile, dtype=float, delimiter=',', names=True, usecols=('sweep','NE','NCD_T4','NCD_T3','NAB'))

fig = plt.figure()
ax = plt.gca()

plt.plot(data['sweep']/10**5, data['NE'])
ax.set_xlabel(r'time (sec)')
ax.set_ylabel(r'assembly size ($n_{\text{dimer}}$)')
ax.set_ylim([0,120])
#ax.set_xlim([0,10])
ax.set_xlim([0,6])

plt.savefig('plots/ndimers_vs_time.png')

