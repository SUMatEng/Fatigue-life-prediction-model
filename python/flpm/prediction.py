"""Arrest map, closed-form weakest link, Monte Carlo and killer distribution.

Port of arrestMap.m, weakestLink.m, monteCarlo.m and killerDistribution.m.
"""
import hashlib
import os
import pickle
import time
import multiprocessing
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor, as_completed
from .model import options, defect_set, fatigue_strength
from .mechanics import constants
from .populations import sample_population, threshold_nodes, threshold_draw, copula_pdf
from .distributions import quantile


# ---- arrestMap.m ----------------------------------------------------------------
def _one_strength(args):
    a, z, mat, opts = args
    return fatigue_strength(defect_set(a, z, 0), mat, opts)['stress']


def _init_worker():
    try:
        import numba
        numba.set_num_threads(1)      # one process per core; no threads inside
    except Exception:  # noqa: BLE001
        pass


_CACHE = {'dir': None}


def set_cache(folder):
    """Keep every strength search of arrest maps and every simulated bar of
    Monte Carlo runs as a small file in `folder` (None: off; default
    $FLPM_CACHE). A run that is cut off (e.g. the cloud container stops)
    resumes where it stopped when called again with the same inputs, and a
    repeated arrest map costs nothing. Files are keyed by a hash of the
    inputs and of the package source, so neither changed inputs nor changed
    code reuse old results."""
    _CACHE['dir'] = folder
    if folder:
        os.makedirs(folder, exist_ok=True)


def _cache_dir():
    d = _CACHE['dir'] if _CACHE['dir'] is not None else os.environ.get('FLPM_CACHE')
    if d:
        os.makedirs(d, exist_ok=True)
    return d


_CODE = {}


def _code_version():
    """Hash of the package source: a change of the model never reuses results
    cached by an earlier version of the code."""
    if 'v' not in _CODE:
        h = hashlib.sha1()
        root = os.path.dirname(os.path.abspath(__file__))
        for base, _, files in sorted(os.walk(root)):
            for f in sorted(files):
                if f.endswith('.py'):
                    with open(os.path.join(base, f), 'rb') as fh:
                        h.update(f.encode())
                        h.update(fh.read())
        _CODE['v'] = h.hexdigest()
    return _CODE['v']


def _key(fun, item):
    try:
        b = pickle.dumps((_code_version(), fun.__module__, fun.__qualname__, item), protocol=4)
    except Exception:  # noqa: BLE001  (unpicklable input: no caching)
        return None
    return hashlib.sha1(b).hexdigest()


def _pmap(fun, items, workers):
    """map(fun, items), in worker processes when workers > 1, with an optional
    per-item result cache on disk (see set_cache)."""
    d = _cache_dir()
    out = [None] * len(items)
    todo = list(range(len(items)))
    keys = [None] * len(items)
    if d:
        todo = []
        for i, it in enumerate(items):
            keys[i] = _key(fun, it)
            f = os.path.join(d, keys[i] + '.pkl') if keys[i] else None
            if f and os.path.exists(f):
                try:
                    with open(f, 'rb') as h:
                        out[i] = pickle.load(h)
                    continue
                except Exception:  # noqa: BLE001  (half-written file: recompute)
                    pass
            todo.append(i)

    def keep(i, r):
        out[i] = r
        if d and keys[i]:
            tmp = os.path.join(d, keys[i] + '.tmp%d' % os.getpid())
            with open(tmp, 'wb') as h:
                pickle.dump(r, h, protocol=4)
            os.replace(tmp, os.path.join(d, keys[i] + '.pkl'))

    if workers and workers > 1 and len(todo) > 1:
        # forkserver, not fork: the parent may already run numba's OpenMP threads,
        # and forking such a process aborts ("fork() called from a process already using GNU OpenMP").
        # Scripts that call this with workers > 1 need an `if __name__ == '__main__':` guard.
        ctx = multiprocessing.get_context('forkserver')
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, mp_context=ctx) as ex:
            fut = {ex.submit(fun, items[i]): i for i in todo}
            for f in as_completed(fut):
                keep(fut[f], f.result())
    else:
        for i in todo:
            keep(i, fun(items[i]))
    return out


def default_workers():
    """Worker processes when none are given: $FLPM_WORKERS, else all cores."""
    env = os.environ.get('FLPM_WORKERS')
    if env:
        return max(1, int(env))
    return max(1, (os.cpu_count() or 1))


class _Interp2:
    """griddedInterpolant({x, y}, V, 'linear') with the query clamped to the grid."""

    def __init__(self, x, y, V):
        self.x = np.asarray(x, float); self.y = np.asarray(y, float); self.V = np.asarray(V, float)

    def __call__(self, xq, yq):
        xq = np.clip(np.asarray(xq, float), self.x[0], self.x[-1])
        yq = np.clip(np.asarray(yq, float), self.y[0], self.y[-1])
        i = np.clip(np.searchsorted(self.x, xq, side='right') - 1, 0, self.x.size - 2)
        j = np.clip(np.searchsorted(self.y, yq, side='right') - 1, 0, self.y.size - 2)
        tx = (xq - self.x[i]) / (self.x[i + 1] - self.x[i])
        ty = (yq - self.y[j]) / (self.y[j + 1] - self.y[j])
        V = self.V
        return ((1 - tx) * (1 - ty) * V[i, j] + tx * (1 - ty) * V[i + 1, j]
                + (1 - tx) * ty * V[i, j + 1] + tx * ty * V[i + 1, j + 1])


class ArrestMap(dict):
    def eval(self, size, depth):
        a = np.asarray(size, float); z = np.asarray(depth, float)
        sz = self['size']
        if np.any((a < sz[0] * (1 - 1e-9)) | (a > sz[-1] * (1 + 1e-9))):
            raise ValueError("flpm:arrestMap:range: Size outside the map (%.4g-%.4g mm)." % (sz[0], sz[-1]))
        a, z = np.broadcast_arrays(a, z)
        zeta = z * np.sqrt(np.pi) / a
        s = np.zeros(a.shape)
        near = zeta < self['zetaCritical']
        s[near] = np.exp(self['_gN'](np.log(a[near]), zeta[near]))
        s[~near] = np.exp(self['_gD'](np.log(a[~near]), zeta[~near]))
        return s


def arrest_map(mat, opts=None, SizeRange=(0.005, 2), NumSizes=36, MaxRelDepth=8, workers=None):
    if opts is None:
        opts = options()
    k = constants()
    zc = 1 + 1 / k['proximity']
    sz = np.logspace(np.log10(SizeRange[0]), np.log10(SizeRange[1]), NumSizes)
    zN = np.concatenate([np.linspace(0, 1, 11), [1.01, 1.025], np.linspace(1.05, zc, 13)])
    zN[-1] = zc * (1 - 1e-9)
    zD = np.concatenate([[zc * (1 + 1e-9)], np.linspace(2.5, 4, 4), np.linspace(5, MaxRelDepth, 4)])
    A1, Z1 = np.meshgrid(sz, zN, indexing='ij')
    A2, Z2 = np.meshgrid(sz, zD, indexing='ij')
    a = np.concatenate([A1.ravel(order='F'), A2.ravel(order='F')])
    z = np.concatenate([Z1.ravel(order='F'), Z2.ravel(order='F')]) * a / np.sqrt(np.pi)
    if workers is None:
        workers = default_workers()
    s = np.array(_pmap(_one_strength, [(a[j], z[j], mat, opts) for j in range(a.size)], workers))
    n1 = A1.size
    M = ArrestMap()
    M['size'] = sz; M['zetaNear'] = zN; M['zetaDeep'] = zD
    M['sNear'] = s[:n1].reshape(A1.shape, order='F')
    M['sDeep'] = s[n1:].reshape(A2.shape, order='F')
    M['material'] = mat; M['options'] = opts; M['zetaCritical'] = zc
    M['_gN'] = _Interp2(np.log(sz), zN, np.log(M['sNear']))
    M['_gD'] = _Interp2(np.log(sz), zD, np.log(M['sDeep']))
    return M


# ---- weakestLink.m -------------------------------------------------------------------
def _nodes(d, n, bounds, tail=False):
    if d['kind'] == 'const':
        return np.array([d['value']]), np.array([1.0]), np.array([0.5])
    lo, hi = bounds
    Flo = float(d['value'].cdf(lo)) if np.isfinite(lo) else 0.0
    Fhi = float(d['value'].cdf(hi)) if np.isfinite(hi) else 1.0
    u = (np.arange(1, n + 1) - 0.5) / n
    w = np.ones(n) / n
    if tail:
        e = 1 - 2.0 ** -np.arange(0, 25) / n
        e = np.append(e, 1.0)
        u = np.concatenate([u[:-1], (e[:-1] + e[1:]) / 2])
        w = np.concatenate([w[:-1], np.diff(e)])
    x = d['value'].icdf(Flo + u * (Fhi - Flo))
    return np.minimum(np.maximum(x, lo), hi), w, u


def _survival(Pi, s, strict=False):
    T = Pi['T']
    cw = np.concatenate([[0.0], np.cumsum(T['w'])])
    c = T['sigmaC'][np.isfinite(T['sigmaC'])]
    s = np.atleast_1d(np.asarray(s, float)).ravel()
    if c.size:
        if strict:
            idx = np.searchsorted(c, s, side='left')      # nodes with sigmaC < s
        else:
            idx = np.searchsorted(c, s, side='right')     # nodes with sigmaC <= s
    else:
        idx = np.zeros(s.size, dtype=int)
    F = cw[idx]
    Lam = Pi['mu'] * F
    if Pi['poisson'] and Pi.get('cv', 0) > 0:
        logS = -np.log1p(Pi['cv'] ** 2 * Lam) / Pi['cv'] ** 2
    elif Pi['poisson']:
        logS = -Lam
    else:
        with np.errstate(divide='ignore'):
            logS = Pi['mu'] * np.log(np.maximum(1 - F, 0))
    return Lam, logS, F


def _valley_strength(T, p, mat, opts):
    ar = p.get('valleyAspect') or 10.0
    lam = p.get('release')
    if lam is None:
        lam = np.inf
    s = np.zeros(len(T['size']))
    uF = np.unique(T['shielding'])
    for F in uF:
        inn = T['shielding'] == F
        d = T['valleyDepth'][inn]
        g = np.unique(np.exp(np.linspace(np.log(d.min()), np.log(d.max()), 14)))
        sg = np.array([fatigue_strength(defect_set(gq * np.sqrt(np.pi * ar), 0, 0, Aspect=ar,
                                                             Shielding=F, Release=lam), mat, opts)['stress']
                       for gq in g])
        if g.size == 1:
            s[inn] = sg[0]
        else:
            lg = np.log(g); ls = np.log(sg); ld = np.log(d)
            val = np.interp(ld, lg, ls)
            lo = ld < lg[0]; hi = ld > lg[-1]
            val[lo] = ls[0] + (ld[lo] - lg[0]) * (ls[1] - ls[0]) / (lg[1] - lg[0])
            val[hi] = ls[-1] + (ld[hi] - lg[-1]) * (ls[-1] - ls[-2]) / (lg[-1] - lg[-2])
            s[inn] = np.exp(val)
    return s


def _core(P, M, f, k):
    P = [dict(q) for q in P]
    for i, q in enumerate(P):
        T = dict(q['T'])
        if q.get('sw') is not None:
            sw = q['sw'][k]
        else:
            sw = M.eval(T['size'], T['depth']) / q['kf']
        n = len(T['size'])
        fi = np.ones(n) if f is None else np.asarray(f[i], float) * np.ones(n)
        with np.errstate(divide='ignore'):
            sc = sw / np.maximum(fi, np.finfo(float).eps)
        sc[fi <= 0] = np.inf
        T['sigmaC'] = sc
        order = np.argsort(sc, kind='stable')
        T = {kk: np.asarray(v)[order] for kk, v in T.items()}
        q['T'] = T
        P[i] = q
    sc_all = np.unique(np.concatenate([q['T']['sigmaC'][np.isfinite(q['T']['sigmaC'])] for q in P]))
    killers = []
    for i, q in enumerate(P):
        T = q['T']
        logOther = np.zeros(len(T['size']))
        for kk, qk in enumerate(P):
            if kk == i:
                continue
            logOther += _survival(qk, T['sigmaC'], strict=True)[1]
        cw = np.cumsum(T['w'])
        Fb = np.concatenate([[0.0], cw[:-1]])
        if q['poisson'] and q['cv'] > 0:
            Sfun = lambda F, q=q: (1 + q['cv'] ** 2 * q['mu'] * F) ** (-1 / q['cv'] ** 2)
        elif q['poisson']:
            Sfun = lambda F, q=q: np.exp(-q['mu'] * F)
        else:
            Sfun = lambda F, q=q: np.maximum(1 - F, 0) ** q['mu']
        h = Sfun(Fb) - Sfun(cw)
        h[~np.isfinite(T['sigmaC'])] = 0
        K = {kk: v for kk, v in T.items() if kk != 'w'}
        K['weight'] = h * np.exp(logOther)
        killers.append(pd.DataFrame(K))

    def at(s):
        s = np.atleast_1d(np.asarray(s, float)).ravel()
        Lam = np.zeros(s.size); logS = np.zeros(s.size)
        for q in P:
            li, lsi, _ = _survival(q, s)
            Lam += li; logS += lsi
        return Lam, logS
    return dict(sc=sc_all, at=at, killers=pd.concat(killers, ignore_index=True))


class WeakestLink(dict):
    def quantile(self, p):
        sc, Pfn = self['_sc'], self['_Pfn']
        j = np.nonzero(Pfn >= p)[0]
        return sc[j[0]] if j.size else np.nan

    def Pf_at(self, s):
        sc, Pfn = self['_sc'], self['_Pfn']
        s = np.atleast_1d(np.asarray(s, float))
        out = np.zeros(s.size)
        for k, sk in enumerate(s):
            j = np.nonzero(sc <= sk)[0]
            if j.size:
                out[k] = Pfn[j[-1]]
        return out


def weakest_link(pops, mat, SurfaceLength=None, AxialLength=0.0, StressField=None, Map=None,
                 Options=None, NumQuad=(200, 80, 16, 16), Stress=None, workers=None):
    opts = Options if Options is not None else options()
    if opts.get('Body'):
        Bd = opts['Body']
        if SurfaceLength is None:
            SurfaceLength = Bd['surfaceLength']
        if AxialLength == 0:
            AxialLength = Bd['gaugeLength']
        if StressField is None:
            StressField = Bd['stressField']
        opts = dict(opts); opts['Body'] = None
    if SurfaceLength is None:
        raise ValueError("flpm:weakestLink:length: 'SurfaceLength' (mm) is required.")
    if isinstance(pops, dict):
        pops = [pops]
    L, Lz, nq = SurfaceLength, AxialLength, NumQuad
    P = []
    for i, p in enumerate(pops, start=1):
        if p.get('aspect') is not None:
            print('warning flpm:weakestLink:aspect: population %d has an aspect ratio; treated as discs' % i)
        if p.get('clustering') is not None:
            print('warning flpm:weakestLink:clustering: population %d is clustered; treated as Poisson' % i)
        hasCop = p.get('copula') is not None
        sz, ws, us = _nodes(p['size'], nq[0], p['sizeBounds'], not hasCop)
        sz = sz + p['sizeOffset']
        if p.get('threshold') is not None:
            ws = ws.copy(); ws[sz <= p['threshold']] = 0
        vd = np.full(sz.shape, np.nan); vf = np.full(sz.shape, np.nan)
        if p['type'] == 'surface':
            ar = p.get('valleyAspect') or 10.0
            Fs = p['shielding'].ravel()
            if Fs.size > 5:
                Fs = quantile(Fs, [0.1, 0.3, 0.5, 0.7, 0.9])
            VDg, VFg = np.meshgrid(sz, Fs, indexing='ij')
            ws = np.tile(ws / Fs.size, Fs.size)
            us = np.tile(us, Fs.size)
            vd = VDg.ravel(order='F'); vf = VFg.ravel(order='F')
            sz = vd * np.sqrt(np.pi * ar)
            dp = np.array([0.0]); wd = np.array([1.0]); ud = np.array([0.5])
        else:
            dp, wd, ud = _nodes(p['depth'], nq[1], p['depthBounds'])
        cop = hasCop and p['type'] == 'volumetric' and sz.size > 1 and dp.size > 1
        if StressField is None:
            ps = np.array([0.0]); wp = np.array([1.0]); ya = np.array([0.0]); wy = np.array([1.0])
        else:
            ps = (np.arange(1, nq[2] + 1) - 0.5) / nq[2] * L; wp = np.ones(nq[2]) / nq[2]
            if Lz > 0:
                ya = (np.arange(1, nq[3] + 1) - 0.5) / nq[3] * Lz; wy = np.ones(nq[3]) / nq[3]
            else:
                ya = np.array([0.0]); wy = np.array([1.0])
        S1, D1, P1, Y1 = np.meshgrid(sz, dp, ps, ya, indexing='ij')
        shp = S1.shape
        VD = np.broadcast_to(vd.reshape(-1, 1, 1, 1), shp)
        VF = np.broadcast_to(vf.reshape(-1, 1, 1, 1), shp)
        w1, w2, w3, w4 = np.meshgrid(ws, wd, wp, wy, indexing='ij')
        if cop:
            U1, U2 = np.meshgrid(us, ud, indexing='ij')
            cc = copula_pdf(p['copula'], np.column_stack([U1.ravel(), U2.ravel()])).reshape(U1.shape)
            cc = cc / cc.sum()
            w12 = np.broadcast_to(cc[:, :, None, None], shp).copy()
            w12[ws <= 0] = 0
            w = w12 * w3 * w4
        else:
            w = w1 * w2 * w3 * w4
        f = lambda X: X.ravel(order='F')
        keep = f(w) > 0
        T = dict(population=np.full(int(keep.sum()), i), size=f(S1)[keep], depth=f(D1)[keep],
                 position=f(P1)[keep], axial=f(Y1)[keep], valleyDepth=f(VD)[keep],
                 shielding=f(VF)[keep], w=f(w)[keep])
        if p['countPerLength'] is not None:
            mu = p['countPerLength'] * L
        elif p.get('countPerArea') is not None:
            if Lz <= 0:
                raise ValueError("flpm:weakestLink:axial: 'CountPerArea' needs 'AxialLength' > 0.")
            mu = p['countPerArea'] * L * Lz
        else:
            mu = p['count']
        poisson = p['countModel'] == 'poisson'
        if not poisson:
            mu = np.round(mu)
        cv = p.get('countCoV') or 0.0
        kf = p.get('kFactor') or 1.0
        P.append(dict(T=T, mu=mu, poisson=poisson, cv=cv, kf=kf))
    mats, wt = threshold_nodes(mat)
    Ms = Map
    if Ms is None:
        vol = np.concatenate([np.isnan(q['T']['valleyDepth']) for q in P])
        allS = np.concatenate([q['T']['size'] for q in P])
        if vol.any():
            rngS = np.array([allS[vol].min(), allS[vol].max()])
            Ms = [arrest_map(m, opts, SizeRange=tuple([0.9, 1.1] * rngS), workers=workers) for m in mats]
        else:
            Ms = [None] * len(mats)
    elif isinstance(Ms, dict):
        Ms = [Ms]
    if len(Ms) != len(mats):
        raise ValueError('flpm:weakestLink:map: Give one map per threshold node.')
    for i, p in enumerate(pops):
        if p['type'] != 'surface':
            continue
        P[i]['sw'] = [_valley_strength(P[i]['T'], p, m, opts) for m in mats]
    fl = None
    if StressField is not None:
        fl = [StressField(q['T']['depth'], q['T']['position'], q['T']['axial']) for q in P]
    R = [_core(P, Ms[k], fl, k) for k in range(len(Ms))]
    sc = np.unique(np.concatenate([r['sc'] for r in R]))
    stress = sc if Stress is None else np.atleast_1d(np.asarray(Stress, float)).ravel()
    Lam = np.zeros(stress.size); S = np.zeros(stress.size); Sn = np.zeros(sc.size)
    K = []
    for k, r in enumerate(R):
        Lk, lSk = r['at'](stress)
        Lam += wt[k] * Lk
        S += wt[k] * np.exp(lSk)
        _, lSn = r['at'](sc)
        Sn += wt[k] * np.exp(lSn)
        Kk = r['killers'].copy()
        Kk['weight'] = wt[k] * Kk['weight']
        Kk['thresholdNode'] = k + 1
        K.append(Kk)
    W = WeakestLink()
    W['stress'] = stress; W['Lambda'] = Lam; W['Pf'] = 1 - S
    W['_sc'] = sc; W['_Pfn'] = 1 - Sn
    W['median'] = W.quantile(0.5)
    W['killers'] = pd.concat(K, ignore_index=True)
    W['map'] = Ms[0] if len(Ms) == 1 else Ms
    W['thresholdWeights'] = wt
    W['surfaceLength'] = L; W['axialLength'] = Lz
    return W


# ---- monteCarlo.m ---------------------------------------------------------------------
def _nn_spacing(st, k):
    if len(st['size']) < 2:
        return np.nan
    r = st['size'] / np.sqrt(np.pi)
    y = st.get('axial')
    if y is None or np.size(y) == 0:
        y = np.zeros(r.size)
    d = np.sqrt((st['position'] - st['position'][k]) ** 2 + (st['depth'] - st['depth'][k]) ** 2
                + (y - y[k]) ** 2) - r - r[k]
    d[k] = np.inf
    return max(np.min(d), 0)


def _run_one(args):
    k, st, sampleInside, pops, mat, opts, L, Lz, seed = args
    t0 = time.time()
    if sampleInside:
        st = sample_population(pops, SurfaceLength=L, AxialLength=Lz, Seed=seed, simulation=k)
    n = len(st['size'])
    mat = threshold_draw(mat, seed, k)
    row = dict(stress=mat['dSigma_e'], converged=True, stepInSN=False, N=np.inf, status='noDefects',
               nDefects=n, killer=np.nan, killerPopulation=np.nan, killerSize=np.nan, killerDepth=np.nan,
               killerSpacing=np.nan, nEval=0, runtime=0.0)
    if n > 0:
        res = fatigue_strength(st, mat, opts)
        kk = res['killer'] - 1
        row.update(stress=res['stress'], converged=res['converged'], stepInSN=res['stepInSN'],
                   N=res['N'], status=res['status'], killer=res['killer'])
        if 'population' in st:
            row['killerPopulation'] = st['population'][kk]
        row['killerSize'] = st['size'][kk]; row['killerDepth'] = st['depth'][kk]
        row['killerSpacing'] = _nn_spacing(st, kk); row['nEval'] = res['nEval']
    row['runtime'] = time.time() - t0
    return st, row


def monte_carlo(pops, mat, SurfaceLength=None, AxialLength=0.0, NumSimulations=400, Seed=0,
                Options=None, DefectSets=None, workers=None, return_sets=False):
    """flpm.monteCarlo. workers: processes (default: all cores)."""
    opts = Options if Options is not None else options()
    sampleInside = DefectSets is None
    Bd = opts.get('Body')
    if Bd and Bd.get('surfaceLength') is not None:
        if SurfaceLength is None:
            SurfaceLength = Bd['surfaceLength']
        if AxialLength == 0:
            AxialLength = Bd['gaugeLength']
    if sampleInside:
        if SurfaceLength is None:
            raise ValueError("flpm:monteCarlo:length: 'SurfaceLength' (mm) is required for sampling.")
        nSim = NumSimulations
        sets = [None] * nSim
    else:
        sets = list(DefectSets)
        nSim = len(sets)
    if workers is None:
        workers = default_workers()
    items = [(k + 1, sets[k], sampleInside, pops, mat, opts, SurfaceLength, AxialLength, Seed)
             for k in range(nSim)]
    out = _pmap(_run_one, items, workers)
    T = pd.DataFrame([o[1] for o in out])
    T.insert(0, 'simulation', np.arange(1, nSim + 1))
    if return_sets:
        return T, [o[0] for o in out]
    return T


# ---- killerDistribution.m ---------------------------------------------------------------
def killer_distribution(src, Observed=None):
    if isinstance(src, pd.DataFrame):
        ok = np.isfinite(src['killerSize'].to_numpy(float))
        a = src['killerSize'].to_numpy(float)[ok]; z = src['killerDepth'].to_numpy(float)[ok]
        w = np.ones(ok.sum())
    else:
        a = src['killers']['size'].to_numpy(); z = src['killers']['depth'].to_numpy()
        w = src['killers']['weight'].to_numpy()
    w = w / w.sum()

    def wecdf(x, w):
        o = np.argsort(x, kind='stable'); x = x[o]; w = w[o]
        xu, j = np.unique(x, return_inverse=True)
        return dict(x=xu, cdf=np.minimum(np.cumsum(np.bincount(j, w)), 1))

    def wq(T, q):
        return np.array([T['x'][np.nonzero(T['cdf'] >= p - 1e-12)[0][0]] for p in q])

    def ks(xo, T):
        xo = np.sort(np.asarray(xo, float)); n = xo.size
        c = np.concatenate([[0.0], T['cdf']])
        Fm = c[np.sum(T['x'][None, :] <= xo[:, None], axis=1)]
        Fl = c[np.sum(T['x'][None, :] < xo[:, None], axis=1)]
        Fo = np.arange(1, n + 1) / n
        D = max(np.max(np.concatenate([Fo - Fm, Fl - np.arange(n) / n])), 0)
        lam = (np.sqrt(n) + 0.12 + 0.11 / np.sqrt(n)) * D
        kk = np.arange(1, 101)
        p = min(max(2 * np.sum((-1.0) ** (kk - 1) * np.exp(-2 * kk ** 2 * lam ** 2)), 0), 1)
        return np.array([D, p])
    K = dict(size=wecdf(a, w), depth=wecdf(z, w))
    q = [0.05, 0.25, 0.5, 0.75, 0.95]
    K['sizeQuantiles'] = wq(K['size'], q); K['depthQuantiles'] = wq(K['depth'], q)
    K['ksSize'] = np.array([np.nan, np.nan]); K['ksDepth'] = np.array([np.nan, np.nan])
    if Observed is not None:
        obs = np.asarray(Observed, float)
        K['ksSize'] = ks(obs[:, 0], K['size']); K['ksDepth'] = ks(obs[:, 1], K['depth'])
    return K
