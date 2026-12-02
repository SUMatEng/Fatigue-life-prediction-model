"""Paper 1, path 1b: single-defect calibration on the Kitagawa-Takahashi diagram.

For each material and each R-curve build-up length of the bracket (El Haddad,
measured, the range of the measured source, and any extra lengths), the
strength of a bar with one deep internal pore is computed over pore sizes and
compared with the El Haddad curve built from the same dKth_lc and dSigma_e
(Y = 0.5, internal). Output: one CSV row per material, length and size.

  python3 papers/paper1_validity/kt_diagram.py --out kt.csv [--materials Ti64-AN,Ti64-AB]
         [--extra kt_fit=0.030] [--sizes 24] [--workers 4]
"""
import argparse
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import flpm  # noqa: E402
from flpm.prediction import _pmap  # noqa: E402


def el_haddad(a, mat, Y=0.5):
    """El Haddad curve (range, MPa) for sqrt(area) a (mm)."""
    a0 = (1 / np.pi) * (mat['dKth_lc'] / (Y * mat['dSigma_e'])) ** 2 * 1e3
    return mat['dSigma_e'] * np.sqrt(a0 / (a + a0))


def _one(args):
    name, lname, l, a = args
    m = flpm.with_rcurve(flpm.material(name), 'el_haddad' if lname == 'el_haddad' else l)
    r = flpm.fatigue_strength(flpm.defect_set(a, max(1.0, 10 * a), 0), m)
    return dict(material=name, rcurve=lname, lRcurve_mm=l, sqrtArea_mm=a, strength=r['stress'], onset=r['onset'],
                elHaddad=el_haddad(a, m), dSigma_e=m['dSigma_e'])


def kt_table(materials=('Ti64-AB', 'Ti64-AN', 'AlSi10Mg-AB'), sizes=None, extra=None, workers=4):
    sizes = np.logspace(np.log10(0.005), 0, 24) if sizes is None else np.asarray(sizes, float)
    jobs = []
    for name in materials:
        L = flpm.rcurve_lengths(flpm.material(name), **(extra or {}))
        for lname, l in L.items():
            jobs += [(name, lname, l, a) for a in sizes]
    rows = _pmap(_one, jobs, workers)          # parallel, cached when flpm.set_cache() is on
    T = pd.DataFrame(rows)
    T['ratioToElHaddad'] = T['strength'] / T['elHaddad']
    return T


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--materials', default='Ti64-AB,Ti64-AN,AlSi10Mg-AB')
    ap.add_argument('--extra', default='', help='extra named lengths, e.g. kt_fit=0.030,other=0.1 (mm)')
    ap.add_argument('--sizes', type=int, default=24)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--cache', default=None, help='folder for per-bar / per-search results (resume after a stop)')
    a = ap.parse_args()
    if a.cache:
        flpm.set_cache(a.cache)
    extra = dict((kv.split('=')[0], float(kv.split('=')[1])) for kv in a.extra.split(',') if kv)
    T = kt_table(a.materials.split(','), np.logspace(np.log10(0.005), 0, a.sizes), extra, a.workers)
    T.to_csv(a.out, index=False)
    print(T.groupby(['material', 'rcurve'])['ratioToElHaddad'].describe()[['min', '50%', 'max']])
