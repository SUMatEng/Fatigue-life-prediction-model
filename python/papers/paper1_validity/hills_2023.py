"""Predicted fatigue limits for the etched Ti-6Al-4V of Hills et al. (port of
validation/compareHills2023.m).

Hills, Malcolm, Dhansay & Becker, Int. J. Fatigue 175 (2023) 107774: EOS M280
Ti-6Al-4V, 920 C / 2 h, etched 0, 5, 15 and 90 min, axial, R = 0.1, run-out
5e6. Fatigue limits (amplitude) refitted from Table 3 of the paper: 128, 150,
162 and 191 MPa (90 % bounds 118-134, 137-161, 150-172, 180-200); the rounded
values quoted before were 130, 150, 170 and 190.

The data are not in the repository. data_folder must hold
  Collated_Porosity_Database/XCT_Pore_Data_rebuilt.csv   (bars S1-S3)
and profile_folder the Mahr profiles *_{0,5,15}min.txt.

  python3 papers/paper1_validity/hills_2023.py --data DIR --profiles DIR [--bars 16] [--gauge 3] [--lr 0.45|eh|0.030]
"""
import argparse
import glob
import json
import os
import sys
import time
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import flpm  # noqa: E402


def hills_pores(data_folder):
    T = pd.read_csv(os.path.join(data_folder, 'Collated_Porosity_Database', 'XCT_Pore_Data_rebuilt.csv'))
    ids = ['Ti64_M280_SU_J_S1', 'Ti64_M280_SU_J_S2', 'Ti64_M280_SU_J_S3']
    P = []; z0 = 0.0; D = 0.0
    for i in ids:
        t = T[T['dataset_id'] == i]
        x = t['x_um'].to_numpy() / 1e3; y = t['y_um'].to_numpy() / 1e3; z = t['z_um'].to_numpy() / 1e3
        a = np.sqrt(t['proj_area_xy_um2'].to_numpy()) / 1e3
        xc = (x.max() + x.min()) / 2; yc = (y.max() + y.min()) / 2
        D = max(D, 2 * np.max(np.hypot(x - xc, y - yc) + a / np.sqrt(np.pi)))
        P.append(np.column_stack([x - xc, y - yc, z - z.min() + z0, a]))
        z0 = z0 + z.max() - z.min()
    D = np.ceil(D * 20) / 20
    return np.vstack(P), D


def compare_hills(data_folder, profile_folder, NumBars=40, Seed=1, GaugeLength=10, LRcurve='default',
                  workers=None, conditions=(0, 1, 2, 3), Method='full'):
    mat = flpm.material('Ti64-AN')
    if LRcurve != 'default':
        mat = flpm.with_rcurve(mat, LRcurve)
    P, D = hills_pores(data_folder)
    cond = ['0 min', '5 min', '15 min', '90 min (pores only)']
    tag = ['0min', '5min', '15min', '']
    measured = [128, 150, 162, 191]
    out = []
    for k in conditions:
        surf = None
        if tag[k]:
            surf = sorted(glob.glob(os.path.join(profile_folder, '*_%s.txt' % tag[k])))
        t0 = time.time()
        Q = flpm.fatigue_limit(mat, Diameter=D, GaugeLength=GaugeLength, Pores=P, Surface=surf,
                               SurfaceTail='exponential', LoadRatio=0.1, RunOut=5e6, NumBars=NumBars, Seed=Seed,
                               workers=workers, Method=Method)
        q = Q['quantiles'].set_index('probability')
        r = dict(condition=cond[k], measured=measured[k], amplitude=Q['amplitude'],
                 p10=q.loc[0.1, 'amplitude'], p90=q.loc[0.9, 'amplitude'], B1=Q['B1']['amplitude'],
                 governing=Q['governing'].to_dict('list'),
                 scanned=Q.get('scanned', {}).get('amplitude', np.nan), seconds=time.time() - t0,
                 bars=Q['bars']['stress'].tolist() if 'bars' in Q else None)
        out.append(r)
        print('%-22s measured %3d   predicted %5.1f (10-90 %%: %5.1f to %5.1f) MPa amplitude  [%.0f s]'
              % (r['condition'], r['measured'], r['amplitude'], r['p10'], r['p90'], r['seconds']), flush=True)
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', required=True)
    ap.add_argument('--profiles', required=True)
    ap.add_argument('--bars', type=int, default=40)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--gauge', type=float, default=10)
    ap.add_argument('--lr', default='default', help="R-curve length in mm, 'eh' for the El Haddad rule")
    ap.add_argument('--workers', type=int, default=None)
    ap.add_argument('--conditions', default='0,1,2,3', help='0 = 0 min, 1 = 5 min, 2 = 15 min, 3 = 90 min')
    ap.add_argument('--method', default='full')
    ap.add_argument('--out', default=None)
    ap.add_argument('--cache', default=None, help='folder for per-bar / per-search results (resume after a stop)')
    a = ap.parse_args()
    if a.cache:
        flpm.set_cache(a.cache)
    lr = a.lr if a.lr in ('default', 'measured', 'el_haddad') else ('el_haddad' if a.lr == 'eh' else float(a.lr))
    res = compare_hills(a.data, a.profiles, a.bars, a.seed, a.gauge, lr, a.workers,
                        [int(c) for c in a.conditions.split(',')], a.method)
    if a.out:
        json.dump(res, open(a.out, 'w'), indent=1, default=float)
