# analysis.py

import numpy as np
from astropy.table import Table, join
from colossus.cosmology import cosmology
from config import FIELDS, Z_BINS, MASS_BINS, N_BOOTSTRAP, RED_MAJOR_PAIRS_PATHS, VALID_RED_PATHS, MASS_PATHS

cosmo = cosmology.setCosmology('planck18')

def compute_major_pair_fraction(field):
    # Load pair table
    pairs = Table.read(RED_MAJOR_PAIRS_PATHS[field])

    # Load mass catalog (mock or real)
    mass_cat = Table.read(MASS_PATHS[field], format='ascii')

    # Join to get primary galaxy mass
    pairs = join(pairs, mass_cat, keys_left='red_ID', keys_right='ID', join_type='inner')
    pairs.rename_column('lgM', 'lgM_p')
    pairs.rename_column('z', 'z_p')

    # Join to get companion mass
    pairs = join(pairs, mass_cat, keys_left='companion_ID', keys_right='ID', join_type='inner')
    pairs.rename_column('lgM', 'lgM_c')
    pairs.rename_column('z', 'z_c')

    # Mass ratio (major mergers)
    pairs['log_mu'] = pairs['lgM_c'] - pairs['lgM_p']
    major_pairs = pairs[pairs['log_mu'] >= -0.602]

    # Load all red galaxies
    red_cat = Table.read(VALID_RED_PATHS[field])
    if 'lgM' not in red_cat.colnames:
        red_cat = join(red_cat, mass_cat, keys='ID', join_type='inner')

    # Prepare results dictionary
    results = {(i, j): [] for i in range(len(Z_BINS)-1) for j in range(len(MASS_BINS))}

    for b in range(N_BOOTSTRAP):
        resample = major_pairs[np.random.choice(len(major_pairs), len(major_pairs), replace=True)]

        for i in range(len(Z_BINS)-1):
            z1, z2 = Z_BINS[i], Z_BINS[i+1]
            for j, (m1, m2) in enumerate(MASS_BINS):
                in_denom = (red_cat['zphot'] > z1) & (red_cat['zphot'] <= z2) & \
                           (red_cat['lgM'] > m1) & (red_cat['lgM'] <= m2)
                N1 = np.sum(in_denom)

                in_numer = (resample['z_p'] > z1) & (resample['z_p'] <= z2) & \
                           (resample['lgM_p'] > m1) & (resample['lgM_p'] <= m2)
                N_pair = len(np.unique(resample['red_ID'][in_numer]))

                f_pair = N_pair / N1 if N1 > 0 else 0.0
                results[(i,j)].append(f_pair)

    return results
