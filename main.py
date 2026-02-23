# main.py

import matplotlib.pyplot as plt
import numpy as np
from config import FIELDS, MASS_BINS, Z_BINS, N_BOOTSTRAP, OUTPUT_PLOT
from analysis import compute_major_pair_fraction

# Run analysis for all fields
field_results = {f: compute_major_pair_fraction(f) for f in FIELDS}

# Combine across fields
z_mids = [(Z_BINS[i]+Z_BINS[i+1])/2 for i in range(len(Z_BINS)-1)]
final_results = {}
for j, (m1, m2) in enumerate(MASS_BINS):
    y, yerr = [], []
    for i in range(len(Z_BINS)-1):
        values = [np.mean(field_results[f][(i,j)]) for f in FIELDS]
        avg = np.mean(values)
        err = np.sqrt(np.sum((np.array(values)-avg)**2)/(len(values)-1))
        y.append(avg)
        yerr.append(err)
    final_results[(m1,m2)] = (z_mids, y, yerr)

# Plotting
markers = ['o', 's', '^', 'v', 'D', 'P', '*']
colors = ['tab:blue', 'tab:orange', 'tab:green', 'tab:red', 'tab:purple', 'tab:brown', 'tab:cyan']

mass_bin_labels = [
    r"$8.0 < \log_{10}(M_\star) < 8.5$",
    r"$8.5 < \log_{10}(M_\star) < 9.0$",
    r"$9.0 < \log_{10}(M_\star) < 10.0$"
]

fig, axs = plt.subplots(1, 3, figsize=(18,6), sharey=True)

for j, (m1,m2) in enumerate(MASS_BINS):
    ax = axs[j]

    for f_idx, field in enumerate(FIELDS):
        y_field = [np.mean(field_results[field][(i,j)]) for i in range(len(Z_BINS)-1)]
        y_err_field = [np.std(field_results[field][(i,j)]) for i in range(len(Z_BINS)-1)]
        ax.errorbar(z_mids, y_field, yerr=y_err_field, label=field,
                    fmt=markers[f_idx], color=colors[f_idx], alpha=0.6, capsize=3)

    z_vals, y_avg, yerr_avg = final_results[(m1,m2)]
    ax.plot(z_vals, y_avg, 'o-', color='black', lw=2, label="Average")
    ax.fill_between(z_vals, np.array(y_avg)-np.array(yerr_avg), np.array(y_avg)+np.array(yerr_avg),
                    color='gray', alpha=0.3)

    ax.set_title(mass_bin_labels[j], fontsize=15)
    ax.set_xlabel("Redshift", fontsize=14)
    ax.grid(True)
    if j == 0:
        ax.set_ylabel("Major Merger Pair Fraction, $f_p$", fontsize=14)

axs[0].legend(fontsize=10, frameon=True)
plt.tight_layout()
plt.subplots_adjust(top=0.88)
fig.suptitle("Redshift Evolution of Major Merger Pair Fractions (Red Galaxies)", fontsize=16)
plt.savefig(OUTPUT_PLOT, dpi=300, bbox_inches="tight")
plt.show()
