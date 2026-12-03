"""The entry point of the tool (fatigueLimit.m): the fatigue limit of a round
bar from its XCT pores and surface profiles, as a distribution over bars with
its median, 10-90 % band and B1 (the 1 % quantile)."""
import numpy as np
import pandas as pd
from .materials import material as _material
from .body import body
from .model import options, fatigue_strength
from .pores import pores_from_xct
from .surface import surface_from_profiles
from .prediction import monte_carlo, weakest_link
from .distributions import quantile


def _joint_sets(sets):
    sets = [dict(s) for s in sets]
    for s in sets:
        if 'kfactor' not in s:
            s['kfactor'] = np.ones(len(s['size']))
        if 'kt' not in s:
            s['kt'] = np.full(len(s['size']), np.inf)
    M = dict(sets[0])
    for s in sets[1:]:
        for k in list(M.keys()):
            if k in s:
                M[k] = np.concatenate([M[k], s[k]])
    return M


def _most_critical(M, nKeep):
    n = len(M['size'])
    if n <= nKeep:
        return M
    Y = 0.5 + 0.15 * (M['depth'] < M['size'])
    k = np.argsort(-(Y * np.sqrt(M['size'])), kind='stable')[:nKeep]
    k = np.sort(k)
    return {f: (v[k] if isinstance(v, np.ndarray) and v.size == n else v) for f, v in M.items()}


def _killer_size(sz, pop):
    return sz / np.sqrt(np.pi * pop['valleyAspect']) if pop['type'] == 'surface' else sz


def _weighted_median(x, w):
    if x.size == 0 or np.sum(w) <= 0:
        return np.nan
    o = np.argsort(x, kind='stable'); x = x[o]; w = w[o]
    c = np.cumsum(w) / np.sum(w)
    return x[np.nonzero(c >= 0.5)[0][0]]


def _predict(pops, names, mat, opts, method, o, notes):
    p = np.array([0.01, 0.05, 0.10, 0.50, 0.90, 0.95])
    P = {}
    if not pops:
        q = mat['dSigma_e'] * np.ones(p.size)
        P['governing'] = pd.DataFrame(dict(population=[], share=[], medianSize=[]))
    else:
        if method == 'full':
            T = monte_carlo(pops, mat, Options=opts, NumSimulations=o['NumBars'], Seed=o['Seed'],
                            workers=o['workers'])
            ok = T['converged'].to_numpy(bool)
            if (~ok).any():
                notes.append('%d of %d bars did not converge and are left out.' % ((~ok).sum(), len(T)))
            st = T['stress'].to_numpy(float)[ok]
            q = quantile(st, p)
            q[p == 0.5] = np.median(st)
            share = np.zeros(len(pops)); med = np.full(len(pops), np.nan)
            kp = T['killerPopulation'].to_numpy(float); ks = T['killerSize'].to_numpy(float)
            for j in range(len(pops)):
                inn = ok & (kp == j + 1)
                share[j] = inn.sum() / max(ok.sum(), 1)
                med[j] = np.median(_killer_size(ks[inn], pops[j])) if inn.any() else np.nan
            P['bars'] = T
            if o['NumBars'] < 100:
                notes.append('Only %d bars were simulated: the 5 %% and 95 %% quantiles are rough.' % o['NumBars'])
            if o['NumBars'] < 500:
                notes.append('B1 (the 1 %% quantile) from %d simulated bars is extrapolated by the sample '
                             'quantile; use the fast method or at least 500 bars for B1.' % o['NumBars'])
        else:
            W = weakest_link(pops, mat, Options=opts, workers=o['workers'])
            q = np.array([W.quantile(pp) for pp in p])
            K = W['killers']
            share = np.zeros(len(pops)); med = np.full(len(pops), np.nan)
            for j in range(len(pops)):
                inn = (K['population'] == j + 1).to_numpy()
                share[j] = K['weight'].to_numpy()[inn].sum()
                med[j] = _weighted_median(_killer_size(K['size'].to_numpy()[inn], pops[j]), K['weight'].to_numpy()[inn])
            share = share / max(share.sum(), np.finfo(float).eps)
            P['killers'] = K
            notes.append("Fast method: cracks do not interact, pores are discs and their positions independent; "
                         "use 'full' for the complete model.")
        P['governing'] = pd.DataFrame(dict(population=names, share=share, medianSize=med))
    R = o['LoadRatio']
    P['range'] = float(q[p == 0.5][0])
    P['amplitude'] = P['range'] / 2
    P['maxStress'] = P['range'] / (1 - R)
    P['quantiles'] = pd.DataFrame(dict(probability=p, amplitude=q / 2, range=q, maxStress=q / (1 - R)))
    P['B1'] = dict(amplitude=float(q[0]) / 2, range=float(q[0]), maxStress=float(q[0]) / (1 - R))
    return P, notes


def _pore_notes(pores, o):
    notes = []
    f = next((pp['fit'] for pp in pores if 'fit' in pp), None)
    if f is None:
        return notes
    if abs(f['scanDiameter'] - o['Diameter']) > 1e-6 * o['Diameter']:
        notes.append('The pore depths were measured in a %.3g mm bar and are applied to a %.3g mm bar.'
                     % (f['scanDiameter'], o['Diameter']))
    vol = o['GaugeLength'] / f['scanLength']
    if vol > 1.5:
        notes.append('The gauge length is %.1f times the scanned length: the largest pores come from the fitted '
                     'tail, not from the scan.' % vol)
    if len(pores) > 1:
        t = f['zoneTest']
        notes.append('The largest pores of the outer ring and of the core differ (mean excess %.0f and %.0f um, '
                     'p = %.2g): the two zones are described separately.' % (1e3 * t['sRing'], 1e3 * t['sCore'], t['p']))
    for pp in pores:
        g = pp.get('fit')
        if not g:
            continue
        if g.get('sizeModel') == 'spliced':
            notes.append('%s: sizes from %.0f um (median) up, lognormal body and exponential tail above %.0f um '
                         '(%.0fth percentile).' % (pp['name'], 1e3 * g['threshold'], 1e3 * g['spliced']['t'],
                                                   100 * g['spliced']['tQuantile']))
        elif 'sizeModel' in g:
            notes.append('%s: exponential tail above %.0f um (too few pores for a body and a tail, or chosen).'
                         % (pp['name'], 1e3 * g['threshold']))
    c = pores[0].get('clustering')
    if c is not None:
        notes.append('The pore centres are clustered (Thomas process, %.1f pores per cluster, spread %.0f um in '
                     'the section and %.0f um along the axis).' % (c['meanClusterSize'], 1e3 * c['spread'][0],
                                                                    1e3 * c['spread'][1]))
    elif f.get('clusteringFit') is not None:
        notes.append('The pore centres are consistent with independent positions.')
    if f.get('countCoV', 0) > 0:
        notes.append('The pore count varies between bars beyond Poisson (coefficient of variation %.2f of the '
                     'mean count, from slabs of the scan).' % f['countCoV'])
    return notes


def fatigue_limit(material, Diameter=None, GaugeLength=None, Pores=None, ScanDiameter=None, Surface=None,
                  SurfaceTail='both', Loading='axial', LoadRatio=0.1, RunOut=1e7, ResidualStress=None,
                  Method='full', NumBars=100, Seed=0, workers=None, verbose=False, ClusteringSeed=0):
    """flpm.fatigueLimit. Pores: N x 4 array [x y z sqrtArea] (mm), a dict/DataFrame with those
    columns, a population or a list of populations. Surface: list of profile files / [x z] arrays,
    (Rv, RSm) or a population. workers: processes for the simulated bars (default all cores)."""
    if Diameter is None or GaugeLength is None:
        raise ValueError("flpm:fatigueLimit:bar: Give the bar 'Diameter' and 'GaugeLength' (mm).")
    if Method not in ('full', 'fast'):
        raise ValueError("Method must be 'full' or 'fast'")
    mat = _material(material) if isinstance(material, str) else material
    notes = []
    o = dict(Diameter=Diameter, GaugeLength=GaugeLength, LoadRatio=LoadRatio, NumBars=NumBars, Seed=Seed,
             workers=workers, Loading=Loading, RunOut=RunOut)
    B = body('roundBar', Diameter=Diameter, GaugeLength=GaugeLength, Loading=Loading)
    opts = options(LoadRatio=LoadRatio, TargetLife=RunOut, ResidualStress=ResidualStress, Body=B)
    pops = []
    scanned = []
    if Pores is not None:
        pores = Pores
        is_table = (hasattr(pores, 'columns') or (isinstance(pores, dict) and 'sqrtArea' in pores)
                    or (isinstance(pores, np.ndarray) and pores.ndim == 2 and pores.shape[1] == 4))
        if is_table:
            Ds = ScanDiameter if ScanDiameter is not None else Diameter
            pores = pores_from_xct(pores, Ds)
        if isinstance(pores, dict):
            pores = [pores]
        for pk in pores:
            if not (isinstance(pk, dict) and pk.get('type') == 'volumetric'):
                raise ValueError("flpm:fatigueLimit:pores: 'Pores' must be a pore table or volumetric population(s).")
            pk = dict(pk)
            if pk.get('depthBounds') is not None:
                db = list(pk['depthBounds'])
                db[1] = min(db[1], Diameter / 2)
                pk['depthBounds'] = tuple(db)
                if db[0] >= db[1]:
                    continue
            if 'measured' in pk:
                scanned.append(pk)
            pops.append(pk)
        notes += _pore_notes(pores, o)
    surfB = None
    if Surface is not None:
        surf = Surface
        is_pop = isinstance(surf, dict) and 'type' in surf
        is_rv = isinstance(surf, (tuple, list, np.ndarray)) and len(surf) == 2 and np.isscalar(surf[0]) \
            and not isinstance(surf[0], str)
        fromProfiles = not is_pop and not is_rv
        if not (is_pop and surf['type'] == 'surface'):
            surf = surface_from_profiles(surf)
        if surf.get('fit', {}).get('periodic'):
            notes.append('The surface is described by Rv and RSm only (identical, periodic valleys, one per bar); '
                         'surfaces with the same Rv and RSm are not told apart.')
        notes.append('The valley length along the surface is assumed (%g times its depth); a line profile does not '
                     'measure it.' % surf['valleyAspect'])
        if fromProfiles and SurfaceTail.lower() == 'both':
            try:
                surfB = surface_from_profiles(Surface, Tail='gp')
                if not surfB['size']['value'].k < 0:
                    notes.append('The valley depths show no upper bound (generalised Pareto shape >= 0): only the '
                                 'exponential surface tail is reported.')
                    surfB = None
            except Exception:  # noqa: BLE001
                surfB = None
        pops.append(surf)
    if not pops:
        notes.append('No defects were given: the limit is the defect-free strength of the material.')
    names = [p['name'] for p in pops]
    P, notes = _predict(pops, names, mat, opts, Method, o, notes)
    if surfB is not None:
        popsB = list(pops); popsB[-1] = surfB
        PB, _ = _predict(popsB, names, mat, opts, Method, o, [])
        gp = surfB['size']['value']
        P['boundedSurface'] = dict(amplitude=PB['amplitude'], range=PB['range'], maxStress=PB['maxStress'],
                                   quantiles=PB['quantiles'], governing=PB['governing'],
                                   maxDepth=surfB['sizeOffset'] - gp.sigma / gp.k)
        notes.append('With the valley depth bounded (largest possible valley %.0f um), the median limit is %.0f MPa '
                     'amplitude instead of %.0f MPa: the measured profiles cannot tell which tail is right.'
                     % (1e3 * P['boundedSurface']['maxDepth'], PB['amplitude'], P['amplitude']))
    if scanned:
        f = scanned[0]['fit']
        Bs = body('roundBar', Diameter=f['scanDiameter'], GaugeLength=f['scanLength'], Loading=Loading)
        os_ = dict(opts); os_['Body'] = Bs
        M = _joint_sets([p['measured'] for p in scanned])
        M = _most_critical(M, 200)
        S = fatigue_strength(M, mat, os_)
        k = S['killer'] - 1
        P['scanned'] = dict(amplitude=S['stress'] / 2, range=S['stress'], maxStress=S['stress'] / (1 - LoadRatio),
                            killerSize=M['size'][k], killerDepth=M['depth'][k], nPores=len(M['size']))
    P['method'] = Method
    P['notes'] = notes
    P['inputs'] = dict(material=mat, populations=pops, body=B, options=opts)
    if verbose:
        print_summary(P, mat, o)
    return P


def print_summary(P, mat, o):
    print('\nFatigue limit, %s, %g mm bar, %s loading, R = %g, run-out %.3g cycles (%s method)'
          % (mat['name'], o['Diameter'], o['Loading'], o['LoadRatio'], o['RunOut'], P['method']))
    print('  median: amplitude %.0f MPa (range %.0f, max %.0f)' % (P['amplitude'], P['range'], P['maxStress']))
    q = P['quantiles'].set_index('probability')
    print('  10-90 %%: amplitude %.0f to %.0f MPa' % (q.loc[0.1, 'amplitude'], q.loc[0.9, 'amplitude']))
    print('  B1 (1 %% quantile): amplitude %.0f MPa' % P['B1']['amplitude'])
    for _, g in P['governing'].iterrows():
        print('  set by %s in %.0f %% of bars (median size %.0f um)' % (g['population'], 100 * g['share'],
                                                                       1e3 * g['medianSize']))
    if 'boundedSurface' in P:
        b = P['boundedSurface']; qb = b['quantiles'].set_index('probability')
        print('  with the valley depth bounded (at most %.0f um): amplitude %.0f MPa (10-90 %%: %.0f to %.0f)'
              % (1e3 * b['maxDepth'], b['amplitude'], qb.loc[0.1, 'amplitude'], qb.loc[0.9, 'amplitude']))
    if 'scanned' in P:
        print('  scanned pores alone: amplitude %.0f MPa (pore %.0f um at %.0f um depth)'
              % (P['scanned']['amplitude'], 1e3 * P['scanned']['killerSize'], 1e3 * P['scanned']['killerDepth']))
    for n in P['notes']:
        print('  note: %s' % n)
    print()
