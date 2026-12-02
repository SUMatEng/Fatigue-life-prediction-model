"""Paper 2: describe a pore population by its size tail and tie it to B1.

For one XCT pore table (x, y, z, sqrtArea in mm) of a round bar this reports
  - the spliced size fit (lognormal body above the median, exponential tail
    above a joint t chosen by the data): t, tail fraction phi, mean excess s
  - the severity descriptor of the size quantiles of the fitted tail
    (single-pore strength / defect-free strength, blended with p = 4)
  - the predicted fatigue limit of a bar (median, 10-90 % and B1) by the
    fast weakest-link method, and the full method when asked.

  python3 papers/paper2_inputs/population_descriptors.py --pores table.csv --diameter 7.35
          [--material Ti64-AN] [--gauge 10] [--full 200] [--out result.json]
"""
import argparse
import json
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import flpm  # noqa: E402


def describe(pores, diameter, material='Ti64-AN', gauge=10.0, full_bars=0, workers=4):
    mat = flpm.material(material)
    pop = flpm.pores_from_xct(pores, diameter)
    pops = pop if isinstance(pop, list) else [pop]
    out = dict(material=material, diameter=diameter, gauge=gauge, zones=[])
    for p in pops:
        f = p['fit']
        z = dict(name=p['name'], nPores=f['nPores'], threshold=f['threshold'], sizeModel=f['sizeModel'],
                 perArea=f['perArea'], countCoV=f['countCoV'], clustered=p.get('clustering') is not None)
        if f['sizeModel'] == 'spliced':
            s = f['spliced']
            z.update(t=s['t'], phi=s['phi'], meanExcess=s['s'], tQuantile=s['tQuantile'])
        d = p['size']['value']
        q = np.array([0.9, 0.99, 0.999])
        sz = np.array([float(d.icdf(x)) for x in q]) + p['sizeOffset']
        z['sizeQuantiles'] = dict(zip(['q90', 'q99', 'q999'], sz.tolist()))
        z['severity'] = dict(zip(['q90', 'q99', 'q999'], np.atleast_1d(flpm.severity(sz, mat=mat)).tolist()))
        out['zones'].append(z)
    P = flpm.fatigue_limit(mat, Diameter=diameter, GaugeLength=gauge, Pores=pop, Method='fast', workers=workers)
    q = P['quantiles'].set_index('probability')
    out['fast'] = dict(median=P['amplitude'], p10=q.loc[0.1, 'amplitude'], p90=q.loc[0.9, 'amplitude'],
                       B1=P['B1']['amplitude'])
    if full_bars:
        F = flpm.fatigue_limit(mat, Diameter=diameter, GaugeLength=gauge, Pores=pop, Method='full',
                               NumBars=full_bars, workers=workers)
        qf = F['quantiles'].set_index('probability')
        out['full'] = dict(median=F['amplitude'], p10=qf.loc[0.1, 'amplitude'], p90=qf.loc[0.9, 'amplitude'],
                           B1=F['B1']['amplitude'], bars=full_bars)
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--pores', required=True)
    ap.add_argument('--diameter', type=float, required=True)
    ap.add_argument('--material', default='Ti64-AN')
    ap.add_argument('--gauge', type=float, default=10.0)
    ap.add_argument('--full', type=int, default=0, help='number of bars for the full method (0 = fast only)')
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--out', default=None)
    ap.add_argument('--cache', default=None, help='folder for per-bar / per-search results (resume after a stop)')
    a = ap.parse_args()
    if a.cache:
        flpm.set_cache(a.cache)
    r = describe(pd.read_csv(a.pores), a.diameter, a.material, a.gauge, a.full, a.workers)
    print(json.dumps(r, indent=1, default=float))
    if a.out:
        json.dump(r, open(a.out, 'w'), indent=1, default=float)
