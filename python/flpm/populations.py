"""Defect populations and Monte Carlo sampling.

Port of defectPopulation.m, samplePopulation.m, extras/clustering.m and the
internal copula / threshold helpers.

Random numbers: MATLAB's mrg32k3a substreams cannot be reproduced in numpy,
so draws differ from MATLAB draw by draw; the distributions are the same.
Simulation k uses its own generator seeded with (seed, k), so results do not
depend on the order of evaluation (as with the MATLAB substreams).
"""
import numpy as np
from scipy import stats
from .distributions import to_distribution, sample_descriptor, descriptor_icdf


def rng_for(seed, k, stream=0):
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence([int(seed), int(k), int(stream)])))


# ---- extras/clustering.m ------------------------------------------------------
def clustering(MeanClusterSize=None, Spread=None, ParentDepth=None):
    if MeanClusterSize is None or Spread is None or MeanClusterSize < 1:
        raise ValueError('flpm:clustering:input')
    sp = np.atleast_1d(np.asarray(Spread, float))
    c = dict(type='thomas', meanClusterSize=float(MeanClusterSize), spread=np.array([sp[0], sp[-1]]),
             parentDepth=None)
    if ParentDepth is not None:
        c['parentDepth'] = to_distribution(ParentDepth, 'ParentDepth')
    return c


# ---- toCopula.m ------------------------------------------------------------------
def to_copula(spec):
    if spec is None:
        return None
    if isinstance(spec, dict) and 'copula' in spec:
        spec = spec['copula']
    if isinstance(spec, dict):
        c = dict(spec)
    elif isinstance(spec, (list, tuple)):
        c = dict(family=spec[0].lower(), rho=float(spec[1]), nu=np.inf)
        if len(spec) > 2:
            c['nu'] = float(spec[2])
    else:
        raise ValueError('flpm:population:copula')
    c['family'] = c['family'].lower()
    if c['family'] not in ('gaussian', 't') or not abs(c['rho']) < 1:
        raise ValueError('flpm:population:copula: Copula must be Gaussian or t with |rho| < 1.')
    if c['family'] == 't' and not (c.get('nu', 0) > 0 and np.isfinite(c['nu'])):
        raise ValueError('flpm:population:copula: A t copula needs nu > 0.')
    return c


def copula_draw(cop, n, rng):
    R = np.array([[1, cop['rho']], [cop['rho'], 1]])
    Z = rng.standard_normal((n, 2)) @ np.linalg.cholesky(R).T
    if cop['family'] == 'gaussian':
        U = stats.norm.cdf(Z)
    else:
        W = stats.gamma.ppf(rng.random(n), cop['nu'] / 2, scale=2) / cop['nu']
        U = stats.t.cdf(Z / np.sqrt(W)[:, None], cop['nu'])
    eps = np.finfo(float).eps
    return np.minimum(np.maximum(U, eps), 1 - eps)


def copula_pdf(cop, U):
    x = stats.norm.ppf(U) if cop['family'] == 'gaussian' else stats.t.ppf(U, cop['nu'])
    R = np.array([[1, cop['rho']], [cop['rho'], 1]])
    if cop['family'] == 'gaussian':
        num = stats.multivariate_normal(mean=[0, 0], cov=R).pdf(x)
        den = stats.norm.pdf(x[:, 0]) * stats.norm.pdf(x[:, 1])
    else:
        num = stats.multivariate_t(loc=[0, 0], shape=R, df=cop['nu']).pdf(x)
        den = stats.t.pdf(x[:, 0], cop['nu']) * stats.t.pdf(x[:, 1], cop['nu'])
    return num / den


# ---- defectPopulation.m ------------------------------------------------------------
def defect_population(type, Size=None, SizeOffset=0.0, Depth=None, Aspect=None, KFactor=1.0, Tilt=None,
                      Count=None, CountPerLength=None, CountPerArea=None, CountModel='fixed',
                      CountCoV=0.0, Threshold=None, SizeBounds=(1e-6, np.inf), DepthBounds=(0.0, np.inf),
                      ShieldingFactor=1.12, ReleaseLength=np.inf, ValleyAspect=10.0, Clustering=None,
                      Copula=None, Name=None, Kt=np.inf):
    if type not in ('volumetric', 'surface'):
        raise ValueError('type must be volumetric or surface')
    if Size is None:
        raise ValueError("flpm:population:size: A 'Size' descriptor is required.")
    given = [x for x in (Count, CountPerLength, CountPerArea) if x is not None]
    if len(given) != 1:
        raise ValueError("flpm:population:count: Give exactly one of Count, CountPerLength or CountPerArea.")
    if not (np.isscalar(given[0]) and given[0] >= 0):
        raise ValueError('flpm:population:count')
    pop = dict(type=type, name=Name if Name is not None else type)
    pop['size'] = to_distribution(Size, 'Size')
    pop['sizeOffset'] = float(SizeOffset)
    pop['sizeBounds'] = tuple(SizeBounds)
    pop['count'] = Count; pop['countPerLength'] = CountPerLength; pop['countPerArea'] = CountPerArea
    if CountModel not in ('fixed', 'poisson'):
        raise ValueError('CountModel must be fixed or poisson')
    pop['countModel'] = CountModel
    pop['countCoV'] = float(CountCoV)
    if pop['countCoV'] > 0 and CountModel != 'poisson':
        raise ValueError("flpm:population:countCoV: 'CountCoV' needs 'CountModel' 'poisson'.")
    pop['threshold'] = Threshold
    pop['aspect'] = None
    pop['kFactor'] = float(KFactor)
    if not (np.isscalar(Kt) and Kt >= 1):
        raise ValueError('flpm:population:kt: Kt must be one value >= 1 (inf = crack-like).')
    pop['kt'] = float(Kt)
    pop['tilt'] = None
    pop['clustering'] = None
    if Clustering is not None:
        c = Clustering
        if isinstance(c, dict) and 'clustering' in c:
            c = c['clustering']
        if not (isinstance(c, dict) and c.get('type') == 'thomas'):
            raise ValueError('flpm:population:clustering')
        pop['clustering'] = c
    pop['copula'] = to_copula(Copula)
    if pop['copula'] is not None and (type != 'volumetric' or pop['clustering'] is not None):
        raise ValueError('flpm:population:copula')
    if type == 'volumetric':
        if Depth is None:
            raise ValueError("flpm:population:depth: Give a 'Depth' descriptor for a volumetric population.")
        pop['depth'] = to_distribution(Depth, 'Depth')
        pop['depthBounds'] = tuple(DepthBounds)
        pop['shielding'] = None
        if Aspect is not None:
            pop['aspect'] = to_distribution(Aspect, 'Aspect')
        if Tilt is not None:
            pop['tilt'] = to_distribution(Tilt, 'Tilt')
    else:
        pop['depth'] = None
        pop['depthBounds'] = None
        pop['shielding'] = np.atleast_1d(np.asarray(ShieldingFactor, float)).ravel()
        pop['release'] = float(ReleaseLength)
        pop['valleyAspect'] = float(ValleyAspect)
    return pop


# ---- samplePopulation.m --------------------------------------------------------------
def sample_population(pops, nSim=None, SurfaceLength=None, AxialLength=0.0, Seed=0, simulation=None):
    """Returns a list of defect sets, or one set if simulation=k is given (1-based)."""
    if SurfaceLength is None:
        raise ValueError("flpm:sample:length: 'SurfaceLength' (mm) is required.")
    if isinstance(pops, dict):
        pops = [pops]
    if simulation is not None:
        return _draw_one(pops, SurfaceLength, AxialLength, Seed, simulation)
    return [_draw_one(pops, SurfaceLength, AxialLength, Seed, k) for k in range(1, nSim + 1)]


def _valley_shape(p):
    ar = p.get('valleyAspect') or 10.0
    lam = p.get('release')
    if lam is None:
        lam = np.inf
    return ar, lam


def _poissinv(u, mu):
    return float(stats.poisson.ppf(u, mu)) if mu > 0 else 0.0


def _draw_one(pops, L, Lz, seed, k):
    rs = rng_for(seed, k)
    parts = []
    for j, p in enumerate(pops, start=1):
        if p['countPerLength'] is not None:
            mu = p['countPerLength'] * L
        elif p.get('countPerArea') is not None:
            if Lz <= 0:
                raise ValueError("flpm:sample:axial: 'CountPerArea' needs 'AxialLength' > 0.")
            mu = p['countPerArea'] * L * Lz
        else:
            mu = p['count']
        if p.get('countCoV', 0) > 0:
            k2 = 1 / p['countCoV'] ** 2
            mu = mu * stats.gamma.ppf(rs.random(), k2, scale=1 / k2)
        if p.get('clustering') is not None:
            dep, pos, ax = _clustered_locations(p, mu, L, Lz, rs)
            n = dep.size
            sz = sample_descriptor(p['size'], n, p['sizeBounds'], rs) + p['sizeOffset']
        else:
            if p['countModel'] == 'poisson':
                n = int(_poissinv(rs.random(), mu))
            else:
                n = int(np.round(mu))
            if p.get('copula') is not None:
                U = copula_draw(p['copula'], n, rs)
                sz = descriptor_icdf(p['size'], U[:, 0], p['sizeBounds']) + p['sizeOffset']
                dep = descriptor_icdf(p['depth'], U[:, 1], p['depthBounds'])
            else:
                sz = sample_descriptor(p['size'], n, p['sizeBounds'], rs) + p['sizeOffset']
                if p['type'] == 'volumetric':
                    dep = sample_descriptor(p['depth'], n, p['depthBounds'], rs)
                else:
                    dep = np.zeros(n)
            pos = L * rs.random(n)
            ax = Lz * rs.random(n)
        if p.get('threshold') is not None:
            keep = sz > p['threshold']
            sz, dep, pos, ax = sz[keep], dep[keep], pos[keep], ax[keep]
            n = sz.size
        asp = np.ones(n); tlt = np.zeros(n)
        shd = np.full(n, np.nan); rel = np.full(n, np.inf)
        if p['type'] == 'surface':
            ar, lam = _valley_shape(p)
            shd = p['shielding'][0] * np.ones(n)
            if p['shielding'].size > 1 and n > 0:
                shd = p['shielding'][rs.integers(0, p['shielding'].size, n)]
            rel[:] = lam
            asp[:] = ar
            sz = sz * np.sqrt(np.pi * ar)
        if p.get('aspect') is not None:
            asp = sample_descriptor(p['aspect'], n, (1, np.inf), rs)
        if p.get('tilt') is not None:
            tlt = sample_descriptor(p['tilt'], n, (-np.inf, np.inf), rs)
        kf = p.get('kFactor') or 1.0
        parts.append(np.column_stack([sz, dep, pos, ax, np.full(n, j), asp, tlt, shd, rel, np.full(n, kf),
                                      np.full(n, p.get('kt') or np.inf)]))
    M = np.vstack(parts) if parts else np.zeros((0, 11))
    out = dict(size=M[:, 0], depth=M[:, 1], position=M[:, 2], axial=M[:, 3], population=M[:, 4].astype(int))
    if np.any(M[:, 5] != 1):
        out['aspect'] = M[:, 5]; out['tilt'] = M[:, 6]
    if np.any(M[:, 9] != 1):
        out['kfactor'] = M[:, 9]
    if np.any(np.isfinite(M[:, 10])):
        out['kt'] = M[:, 10]
    if np.any(~np.isnan(M[:, 7])):
        out['shielding'] = M[:, 7]; out['release'] = M[:, 8]
    return out


def _clustered_locations(p, mu, L, Lz, rs):
    c = p['clustering']
    m = c['meanClusterSize']
    if p['countModel'] == 'poisson':
        npar = int(_poissinv(rs.random(), mu / m))
        k = stats.poisson.ppf(rs.random(npar), m).astype(int) if npar > 0 else np.zeros(0, int)
    else:
        n = int(np.round(mu))
        npar = min(n, max(1, int(np.round(mu / m))))
        k = np.bincount(rs.integers(0, max(npar, 1), n), minlength=npar)[:npar]
    n = int(np.sum(k))
    idx = np.repeat(np.arange(npar), k)
    pPos = L * rs.random(npar)
    pAx = Lz * rs.random(npar)
    pos = np.mod(pPos[idx] + c['spread'][0] * rs.standard_normal(n), L)
    if Lz > 0:
        ax = np.mod(pAx[idx] + c['spread'][1] * rs.standard_normal(n), Lz)
    else:
        ax = np.zeros(n)
    if p['type'] == 'volumetric':
        d = c.get('parentDepth')
        if d is None:
            d = p['depth']
        pDep = sample_descriptor(d, npar, p['depthBounds'], rs)
        lo, hi = p['depthBounds']
        dep = pDep[idx] + c['spread'][0] * rs.standard_normal(n)
        dep = lo + np.abs(dep - lo)
        dep = np.minimum(dep, hi)
    else:
        dep = np.zeros(n)
    return dep, pos, ax


# ---- thresholdNodes.m / thresholdDraw.m ------------------------------------------------
def threshold_nodes(mat, n=7):
    if not mat.get('dKth_cov') or mat['dKth_cov'] <= 0:
        return [mat], np.array([1.0])
    s = np.sqrt(np.log(1 + mat['dKth_cov'] ** 2))
    J = np.diag(np.sqrt(np.arange(1, n)), 1) + np.diag(np.sqrt(np.arange(1, n)), -1)
    z, V = np.linalg.eigh(J)
    w = V[0, :] ** 2
    return [_drawn(mat, np.exp(s * zk)) for zk in z], w


def _drawn(mat, f):
    m = dict(mat)
    m['dKth_lc'] = max(mat['dKth_lc'] * f, mat['dKth_eff'] * (1 + 1e-6))
    m['dKth_cov'] = 0
    return m


def threshold_draw(mat, seed, k):
    if not mat.get('dKth_cov') or mat['dKth_cov'] <= 0:
        return mat
    rs = rng_for(seed, k, stream=1)
    s = np.sqrt(np.log(1 + mat['dKth_cov'] ** 2))
    return _drawn(mat, np.exp(s * rs.standard_normal()))
