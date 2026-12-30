"""Checks the water dataset distributed in data/01_water_51_samples.csv.

The dataset was built from the primary source (Cordeiro 2024, Table 5) with the
corrections described in the manuscript (Materials and methods, Section 2.2):

  1. SO4 = 687.07 umol/L (campaign C1): excluded (the source reports a maximum of 77.04; n = 24)
  2. Cl  = 817.98 umol/L (campaign C1): excluded (the source reports a maximum of 70.52; n = 24)
  3. Organic carbon = 21.00 mg/L (campaign C2): treated as below the limit of quantification (0)
  4. Dissolved Fe: removed (below the limit of quantification, 0.100 mg/L, in all C1 samples)
  5. Organic carbon named COT (total organic carbon: SMWW 5310 B on an unfiltered sample)
  6. Silicic acid converted from mg/L (as SiO2, SMWW 4500-SiO2 C) to umol/L:
     H4SiO4 = SiO2_mgL * 1000 / 60.08

The raw source table is not redistributed. This script verifies that the distributed
file reflects these corrections and prints its structure.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'

w = pd.read_csv(DATA / '01_water_51_samples.csv')
RET = ['Na', 'K', 'Ca', 'Mg', 'Mn', 'Cu', 'Ba', 'Zn', 'Sr', 'SO4', 'Cl', 'H4SiO4', 'Dureza', 'Alcalinidade', 'COT']

assert len(w) == 51, 'expected 51 samples'
assert all(v in w.columns for v in RET), 'missing variables'
assert 'Fe' not in w.columns, 'dissolved Fe should not be in the retained set'
c1 = w.camp == 'C1'
assert w.loc[c1, 'SO4'].isna().sum() == 1 and w.loc[c1, 'Cl'].isna().sum() == 1, 'excluded anion records'
assert (w.loc[w.camp == 'C2', 'COT'] > 10).sum() == 0, 'organic-carbon record of 21.00 mg/L should be 0'
assert np.allclose(w['H4SiO4'], w['SiO2_mgL'] * 1000 / 60.08), 'silicic acid conversion'

print('Water dataset: corrections verified')
print(f'  n = {len(w)} samples; retained variables = {len(RET)}')
print('  ' + ', '.join(RET))
print('\nSamples by campaign and station (Ponto 1 = J = downstream, D; Ponto 2 = M = upstream, U):')
print(w.groupby(['camp', 'Ponto', 'est']).size().to_string())
print('\nMissing values (excluded records):', w[RET].isna().sum()[lambda s: s > 0].to_dict())
for c in ['C1', 'C2']:
    s = w.loc[w.camp == c, 'H4SiO4']
    print(f'H4SiO4 median {c}: {s.median():.2f} umol/L')
