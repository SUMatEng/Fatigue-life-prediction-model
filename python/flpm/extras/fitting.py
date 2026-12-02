"""Out-of-scope helpers kept from +flpm/+extras: fitGrowthLaw, fitSizeDistribution,
testDependence. (Plotting stays in MATLAB; clustering/fitClustering are in
population.py / xct.py.)"""
import numpy as np
from scipy import stats, optimize
from ..materials import material
from ..mechanics import newman_u
from .. import distributions as dists


def _fminsearch(f, x0, maxfev, xtol=1e-10, ftol=1e-12):
    r = optimize.minimize(f, x0, method='Nelder-Mead',
                          options=dict(maxfev=maxfev, maxiter=maxfev, xatol=xtol, fatol=ftol))
    return r.x, r.fun


def fit_growth_law(dK, dadN, LoadRatio=0.1, Material=None, Closure=True, FixExponents=False):
    mat = Material if Material is not None else material('Ti64-AB')
    x = np.asarray(dK, float).ravel(); y = np.asarray(dadN, float).ravel()
    ok = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    R = (np.asarray(LoadRatio, float).ravel() * np.ones(x.size))[ok]
    x = x[ok]; y = y[ok]
    if x.size < 4:
        raise ValueError('flpm:fitGrowthLaw:data: At least 4 valid (dK, da/dN) points are needed.')
    U = newman_u(R, mat['alpha']) if Closure else np.ones(x.size)
    ly = np.log(y)
    tiny = np.finfo(float).tiny

    def model(q, xx, UU):
        return q[0] + np.log(UU) * q[1] + (q[1] - q[2]) * np.log(xx) + q[2] * np.log(np.maximum(xx - q[3], tiny))

    def obj(q):
        if q[3] >= x.min() or q[3] <= 0 or q[2] <= 0 or q[1] <= 0:
            return 1e10
        return np.sum((ly - model(q, x, U)) ** 2)
    if FixExponents:
        full = lambda v: np.array([v[0], mat['m'], mat['p'], v[1]])
        f = lambda v: obj(full(v))
        v0 = np.array([np.log(mat['C1']), 0.8 * x.min()])
    else:
        full = lambda v: np.asarray(v)
        f = obj
        v0 = np.array([np.log(mat['C1']), mat['m'], mat['p'], 0.8 * x.min()])
    best = np.inf
    for th in (0.5, 0.8, 0.95):
        v0 = v0.copy(); v0[-1] = th * x.min()
        v, fv = _fminsearch(f, v0, 20000)
        if fv < best:
            best = fv; vb = v
    q = full(vb)
    G = dict(C1=np.exp(q[0]), m=q[1], p=q[2], dKth=q[3], rmsLog=np.sqrt(best / x.size) / np.log(10),
             closure=bool(Closure))
    if Closure:
        G['sealed'] = dict(C1=G['C1'], dKth_lc=G['dKth'])
    else:
        G['sealed'] = dict(C1=G['C1'], dKth_eff=G['dKth'], dKth_lc=G['dKth'], closure=False)
    alpha = mat['alpha']

    def rate(k, r):
        k = np.asarray(k, float)
        UU = newman_u(r, alpha) * np.ones(k.shape) if Closure else np.ones(k.shape)
        return np.exp(model(q, k, UU)) * (k > q[3])
    G['rate'] = rate
    return G


_PARAMS = dict(Lognormal=('mu', 'sigma'), Weibull=('a', 'b'), Exponential=('mu',), Gamma=('a', 'b'),
               GeneralizedPareto=('k', 'sigma', 'theta'), Normal=('mu', 'sigma'))


def _naive_fit(x, name):
    if name == 'Lognormal':
        lx = np.log(x); return dists.Lognormal(lx.mean(), lx.std(ddof=1))
    if name == 'Exponential':
        return dists.Exponential(x.mean())
    if name == 'Normal':
        return dists.Normal(x.mean(), x.std(ddof=1))
    if name == 'Weibull':
        c, _, sc = stats.weibull_min.fit(x, floc=0); return dists.Weibull(sc, c)
    if name == 'Gamma':
        a, _, sc = stats.gamma.fit(x, floc=0); return dists.Gamma(a, sc)
    raise ValueError('unsupported distribution %s' % name)


def fit_size_distribution(x, distName, DetectionLimit=0.0):
    u = DetectionLimit
    x = np.asarray(x, float).ravel(); x = x[np.isfinite(x)]
    if np.any(x < u):
        raise ValueError('flpm:fitSize:limit: Observations below the detection limit.')
    naive = _naive_fit(x, distName)
    names = _PARAMS[distName]
    q0 = np.array([getattr(naive, n) for n in names])
    F = dict(naive=naive, detectionLimit=u)
    if u <= 0:
        F.update(dist=naive, logL=np.sum(np.log(naive.pdf(x))), fractionBelow=0.0)
        return F
    mk = lambda q: dists.makedist(distName, **dict(zip(names, q)))

    def nll(q):
        try:
            d = mk(q)
            S = 1 - d.cdf(u); l = d.pdf(x)
            if S <= 1e-12 or np.any(~np.isfinite(l)) or np.any(l <= 0):
                return 1e10
            return -(np.sum(np.log(l)) - x.size * np.log(S))
        except Exception:  # noqa: BLE001
            return 1e10
    q, _ = _fminsearch(nll, q0, 10000, 1e-4, 1e-4)
    F['dist'] = mk(q); F['logL'] = -nll(q); F['fractionBelow'] = float(F['dist'].cdf(u))
    return F


def test_dependence(sz, depth):
    x = np.asarray(sz, float).ravel(); y = np.asarray(depth, float).ravel()
    ok = np.isfinite(x) & np.isfinite(y)
    x = x[ok]; y = y[ok]; n = x.size
    if n < 10:
        raise ValueError('flpm:testDependence:input: Need at least 10 paired observations.')
    D = dict(n=n, spearman=np.array(stats.spearmanr(x, y)), kendall=np.array(stats.kendalltau(x, y)))
    U = np.column_stack([stats.rankdata(x), stats.rankdata(y)]) / (n + 1)
    Z = stats.norm.ppf(U)

    def lg_gauss(r):
        return np.sum(-0.5 * np.log(1 - r ** 2) - (r ** 2 * (Z[:, 0] ** 2 + Z[:, 1] ** 2) - 2 * r * Z[:, 0] * Z[:, 1])
                      / (2 * (1 - r ** 2)))
    rg = optimize.minimize_scalar(lambda r: -lg_gauss(r), bounds=(-0.999, 0.999), method='bounded').x
    lg = lg_gauss(rg)
    D['gaussian'] = dict(rho=rg, logL=lg, aic=2 - 2 * lg, pLR=1 - stats.chi2.cdf(2 * max(lg, 0), 1))

    def lt(p):
        r, nu = np.tanh(p[0]), np.exp(p[1])
        T = stats.t.ppf(U, nu)
        R = np.array([[1, r], [r, 1]])
        num = stats.multivariate_t(loc=[0, 0], shape=R, df=nu).logpdf(T)
        return np.sum(num - stats.t.logpdf(T[:, 0], nu) - stats.t.logpdf(T[:, 1], nu))
    try:
        best = None
        for nu0 in (4, 10, 30):
            r = optimize.minimize(lambda p: -lt(p), [np.arctanh(rg), np.log(nu0)], method='Nelder-Mead')
            if best is None or r.fun < best.fun:
                best = r
        l_t = -best.fun
        D['t'] = dict(rho=np.tanh(best.x[0]), nu=np.exp(best.x[1]), logL=l_t, aic=4 - 2 * l_t,
                      pLR=1 - stats.chi2.cdf(2 * max(l_t, 0), 2))
    except Exception:  # noqa: BLE001
        D['t'] = dict(rho=np.nan, nu=np.nan, logL=-np.inf, aic=np.inf, pLR=1.0)
    D['aicIndependent'] = 0
    aics = [0, D['gaussian']['aic'], D['t']['aic']]
    k = int(np.argmin(aics)); bestA = aics[k]
    pk = [1, D['gaussian']['pLR'], D['t']['pLR']]
    D['warranted'] = bool(k > 0 and bestA < 0 and pk[k] < 0.05)
    if not D['warranted']:
        k = 0
    D['copula'] = [None, dict(family='gaussian', rho=D['gaussian']['rho'], nu=np.inf),
                   dict(family='t', rho=D['t'].get('rho'), nu=D['t'].get('nu'))][k]
    return D
