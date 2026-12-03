"""Pore populations from XCT: poresFromXCT.m, splicedSize.m, extras/fitClustering.m."""
import numpy as np
from scipy import stats, special, optimize
from scipy.spatial import cKDTree
from .distributions import PiecewiseLinear, Exponential, Kernel, prctile, silverman_bandwidth
from .populations import defect_population, clustering
from .mechanics import constants, irregular_factor, blunt_kt
from .body import body


# ---- splicedSize.m -------------------------------------------------------------
def _log_trunc_logn(b, mu, sg, u, t):
    """Log density of a lognormal truncated to (u, t].

    The normalising mass Z = F(t) - F(u) is taken from the side of the normal
    where it does not cancel. MATLAB's splicedSize.m subtracts the two CDFs
    directly; when the optimiser moves mu far below log(u) both CDFs round to
    1, Z to 0, and the likelihood jumps to a spurious, unbounded optimum
    (Octave's fminsearch lands there for the Hills 2023 sizes). Away from
    that region the two forms are identical."""
    if not (np.isfinite(mu) and np.isfinite(sg) and 0 < sg < 1e6):
        return np.full(np.size(b), -1e300)
    zu = (np.log(u) - mu) / sg
    zt = (np.log(t) - mu) / sg
    if zu > 0:      # both in the upper tail: difference of survival functions, in logs
        lZ = stats.norm.logsf(zu) + np.log1p(-np.exp(min(stats.norm.logsf(zt) - stats.norm.logsf(zu), 0.0)))
    else:
        lZ = stats.norm.logcdf(zt) + np.log1p(-np.exp(min(stats.norm.logcdf(zu) - stats.norm.logcdf(zt), 0.0)))
    if not np.isfinite(lZ):
        return np.full(np.size(b), -1e300)
    with np.errstate(all='ignore'):
        return stats.lognorm.logpdf(b, sg, scale=np.exp(mu)) - lZ


def spliced_size(a, u):
    a = np.asarray(a, float).ravel()
    x = a[a > u]
    n = x.size
    if n < 45:
        raise ValueError('flpm:splicedSize:few: Only %d sizes exceed the threshold; the spliced fit needs 45.' % n)
    lx = np.log(x)
    best = -np.inf
    f = None
    for q in range(60, 98):
        t = prctile(x, q)
        b = x[x <= t]; tl = x[x > t]
        if tl.size < 15 or b.size < 30:
            continue
        phi = tl.size / n
        s = np.mean(tl - t)
        nll = lambda p: -np.sum(_log_trunc_logn(b, p[0], np.exp(p[1]), u, t))
        x0 = [np.mean(lx), np.log(max(np.std(lx, ddof=1), 1e-3))]
        r = optimize.minimize(nll, x0, method='Nelder-Mead',
                              options=dict(xatol=1e-8, fatol=1e-10, maxfev=2000, maxiter=2000))
        p = r.x
        ll = -nll(p) + b.size * np.log(1 - phi) + tl.size * (np.log(phi) - np.log(s)) - np.sum(tl - t) / s
        if ll > best:
            best = ll
            f = dict(u=u, t=t, phi=phi, s=s, mu=p[0], sigma=np.exp(p[1]))
    if not np.isfinite(best):
        raise ValueError('flpm:splicedSize:fit: No admissible joint between body and tail was found.')
    f['n'] = n
    f['nTail'] = int(np.round(f['phi'] * n))
    f['tQuantile'] = float(np.mean(a <= f['t']))
    f['logLik'] = best
    Fb = lambda z: stats.lognorm.cdf(z, f['sigma'], scale=np.exp(f['mu']))
    zb = np.linspace(u, f['t'], 200)
    Cb = (1 - f['phi']) * (Fb(zb) - Fb(u)) / (Fb(f['t']) - Fb(u))
    Sz = np.logspace(0, -12, 300)
    zt = f['t'] - f['s'] * np.log(Sz)
    Ct = (1 - f['phi']) + f['phi'] * (1 - Sz)
    X = np.concatenate([zb, zt[1:]])
    C = np.concatenate([Cb, Ct[1:]])
    C[0] = 0; C[-1] = 1
    X, k = np.unique(X, return_index=True)
    C = np.maximum.accumulate(C[k])
    f['dist'] = PiecewiseLinear(X, C)
    return f


# ---- extras/fitClustering.m ----------------------------------------------------------
def _disc_overlap(R, d):
    d = np.minimum(d, 2 * R)
    return 2 * R ** 2 * np.arccos(d / (2 * R)) - 0.5 * d * np.sqrt(4 * R ** 2 - d ** 2)


def _make_window(xyz, Disc=None, Box=None, Cylinder=None):
    dim = xyz.shape[1]
    if Disc is not None:
        R = Disc
        return dict(type='disc', R=R, volume=np.pi * R ** 2, minExtent=2 * R, lo=np.array([-R, -R]), hi=np.array([R, R]))
    if Cylinder is not None:
        R, z0, z1 = Cylinder
        h = z1 - z0
        return dict(type='cylinder', R=R, volume=np.pi * R ** 2 * h, minExtent=min(2 * R, h),
                    lo=np.array([-R, -R, z0]), hi=np.array([R, R, z1]))
    b = np.vstack([xyz.min(axis=0), xyz.max(axis=0)]) if Box is None else np.asarray(Box, float)
    return dict(type='box', R=np.nan, volume=np.prod(np.diff(b, axis=0)), minExtent=np.min(np.diff(b, axis=0)),
                lo=b[0], hi=b[1])


def _overlap(W, dx):
    if W['type'] == 'box':
        return np.prod(np.maximum((W['hi'] - W['lo']) - np.abs(dx), 0), axis=1)
    if W['type'] == 'disc':
        return _disc_overlap(W['R'], np.hypot(dx[:, 0], dx[:, 1]))
    return _disc_overlap(W['R'], np.hypot(dx[:, 0], dx[:, 1])) * np.maximum((W['hi'][2] - W['lo'][2]) - np.abs(dx[:, 2]), 0)


def _close_pairs(xyz, rlim):
    tree = cKDTree(xyz)
    pr = tree.query_pairs(rlim, output_type='ndarray')
    I = np.concatenate([pr[:, 0], pr[:, 1]]); J = np.concatenate([pr[:, 1], pr[:, 0]])
    return I, J, xyz[J] - xyz[I]


def _k_estimate(xyz, W, r, li):
    n, dim = xyz.shape
    rmax = r[-1]
    edges = np.concatenate([[0.0], r])
    if dim == 2:
        I, J, dx = _close_pairs(xyz, rmax)
        w = W['volume'] / _overlap(W, dx)
        if li is not None:
            w = w / (li[I] * li[J])
        d = np.hypot(dx[:, 0], dx[:, 1])
        b = np.digitize(d, edges, right=False)
        ok = (b > 0) & (b <= r.size)
        K = np.cumsum(np.bincount(b[ok] - 1, w[ok], minlength=r.size)[:r.size])
    else:
        I, J, dx = _close_pairs(xyz, np.sqrt(2) * rmax)
        w = W['volume'] / _overlap(W, dx)
        if li is not None:
            w = w / (li[I] * li[J])
        dp = np.hypot(dx[:, 0], dx[:, 1]); dz = np.abs(dx[:, 2])
        bp = np.digitize(dp, edges); bz = np.digitize(dz, edges)
        ok = (bp > 0) & (bp <= r.size) & (bz > 0) & (bz <= r.size)
        H = np.zeros((r.size, r.size))
        np.add.at(H, (bp[ok] - 1, bz[ok] - 1), w[ok])
        K = np.cumsum(np.cumsum(H, axis=0), axis=1)
    if li is None:
        K = K * W['volume'] / (n * (n - 1))
    else:
        K = K / W['volume']
    return K


def _reflect_kde(rr, R, bw):
    """ksdensity(rr, x, 'Support', [0 R], 'BoundaryCorrection', 'reflection')."""
    U = R * (1 + 1e-9)

    def f(x):
        x = np.asarray(x, float)
        z = lambda c: np.exp(-0.5 * ((x[:, None] - c[None, :]) / bw) ** 2)
        out = np.zeros(x.size)
        for i0 in range(0, rr.size, 4000):
            c = rr[i0:i0 + 4000]
            out += (z(c) + z(-c) + z(2 * U - c)).sum(axis=1)
        return out / (rr.size * bw * np.sqrt(2 * np.pi))
    return f


def _intensity_function(spec, xyz, W):
    if spec is None:
        return None
    if callable(spec):
        return spec
    if spec != 'radial' or W['type'] not in ('disc', 'cylinder'):
        raise ValueError("flpm:fitClustering:intensity")
    rr = np.hypot(xyz[:, 0], xyz[:, 1])
    n = rr.size
    bw = silverman_bandwidth(rr)
    h = 1.0 if W['type'] != 'cylinder' else W['hi'][2] - W['lo'][2]
    kde = _reflect_kde(rr, W['R'], bw)
    return lambda x: n * kde(np.minimum(np.hypot(x[:, 0], x[:, 1]), W['R'])) / (
        2 * np.pi * np.maximum(np.hypot(x[:, 0], x[:, 1]), bw) * h)


def _k_thomas(r, dim, kappa, sp, sa):
    if dim == 2:
        return np.pi * r ** 2 + (1 - np.exp(-r ** 2 / (4 * sp ** 2))) / kappa
    t = r[None, :]
    rc = r[:, None]
    return 2 * t * (np.pi * rc ** 2) + (1 - np.exp(-rc ** 2 / (4 * sp ** 2))) * special.erf(t / (2 * sa)) / kappa


def _in_window(x, W):
    if W['type'] == 'box':
        return np.all((x >= W['lo']) & (x <= W['hi']), axis=1)
    if W['type'] == 'disc':
        return np.hypot(x[:, 0], x[:, 1]) <= W['R']
    return (np.hypot(x[:, 0], x[:, 1]) <= W['R']) & (x[:, 2] >= W['lo'][2]) & (x[:, 2] <= W['hi'][2])


def _uniform_in(W, n, rs):
    dim = W['lo'].size
    x = np.zeros((0, dim))
    n = int(n)
    while x.shape[0] < n:
        y = W['lo'] + (W['hi'] - W['lo']) * rs.random((2 * n + 10, dim))
        x = np.vstack([x, y[_in_window(y, W)]])
    return x[:n]


def _sim_poisson(lam, W, rs):
    return _uniform_in(W, stats.poisson.ppf(rs.random(), lam * W['volume']), rs)


def _sim_thomas(kappa, mu, sigma, W, rs):
    dim = W['lo'].size
    s = np.full(dim, sigma[0])
    if dim == 3:
        s[2] = sigma[-1]
    s = np.minimum(s, W['minExtent'])
    lo = W['lo'] - 4 * s; hi = W['hi'] + 4 * s
    npar = int(stats.poisson.ppf(rs.random(), kappa * np.prod(hi - lo)))
    P = lo + (hi - lo) * rs.random((npar, dim))
    k = stats.poisson.ppf(rs.random(npar), mu).astype(int) if npar else np.zeros(0, int)
    x = np.repeat(P, k, axis=0) + s * rs.standard_normal((int(k.sum()), dim))
    return x[_in_window(x, W)]


def _thin(x, lamFun, lamMax, rs):
    if x.shape[0] == 0:
        return x
    return x[rs.random(x.shape[0]) < lamFun(x) / lamMax]


def _g_estimate(xyz, W, rg):
    n = xyz.shape[0]
    G = np.full(rg.size, np.nan)
    if n < 2:
        return G
    d, _ = cKDTree(xyz).query(xyz, k=2)
    d = d[:, 1]
    if W['type'] == 'box':
        b = np.min(np.minimum(xyz - W['lo'], W['hi'] - xyz), axis=1)
    elif W['type'] == 'disc':
        b = W['R'] - np.hypot(xyz[:, 0], xyz[:, 1])
    else:
        b = np.min(np.column_stack([W['R'] - np.hypot(xyz[:, 0], xyz[:, 1]), xyz[:, 2] - W['lo'][2],
                                    W['hi'][2] - xyz[:, 2]]), axis=1)
    for k, r in enumerate(rg):
        inn = b >= r
        if inn.any():
            G[k] = np.mean(d[inn] <= r)
    return G


def _dev_test(Gobs, Gsim):
    m = np.nanmean(Gsim, axis=1)
    u0 = np.nanmax(np.abs(Gobs - m))
    us = np.nanmax(np.abs(Gsim - m[:, None]), axis=0)
    return (1 + np.sum(us >= u0)) / (us.size + 1), m


def _nelder_mead_matlab(obj, x0):
    r = optimize.minimize(obj, x0, method='Nelder-Mead',
                          options=dict(maxfev=4000, maxiter=4000, xatol=1e-8, fatol=1e-12))
    return r.x, r.fun


def fit_clustering(xyz, Disc=None, Box=None, Cylinder=None, AxialDim=3, Isotropic=False, RMax=None,
                   NumR=40, NumSimulations=99, NumPermutations=999, Sizes=None, Depth=None, Seed=0,
                   Intensity=None):
    xyz = np.asarray(xyz, float)
    n, dim = xyz.shape
    if n < 10 or dim not in (2, 3):
        raise ValueError('flpm:fitClustering:input')
    if dim == 3:
        cols = [c for c in range(3) if c != AxialDim - 1] + [AxialDim - 1]
        xyz = xyz[:, cols]
    W = _make_window(xyz, Disc, Box, Cylinder)
    lam = n / W['volume']
    lamFun = _intensity_function(Intensity, xyz, W)
    li = None
    if lamFun is not None:
        li = lamFun(xyz)
        c = np.sum(1 / li) / W['volume']
        lf0 = lamFun
        lamFun = lambda x, c=c, lf0=lf0: c * lf0(x)
        li = c * li
    rmax = RMax if RMax is not None else 0.25 * W['minExtent']
    r = np.linspace(rmax / NumR, rmax, NumR)
    rs = np.random.Generator(np.random.PCG64(np.random.SeedSequence([int(Seed), 0, 7])))
    Khat = _k_estimate(xyz, W, r, li)
    cpow = 0.25
    iso = dim == 2 or Isotropic
    Kfun = lambda q: _k_thomas(r, dim, np.exp(q[0]), np.exp(q[1]), np.exp(q[-1]))
    sMax = W['minExtent']

    def obj(q):
        return (np.sum((Khat ** cpow - np.maximum(Kfun(q), 0) ** cpow) ** 2)
                + 1e3 * max(0, q[0] - np.log(lam)) ** 2
                + 1e3 * np.sum(np.maximum(0, np.asarray(q[1:]) - np.log(sMax)) ** 2)
                + 1e3 * max(0, np.log(lam) - q[0] - np.log(n)) ** 2)
    q0s = np.log(np.array([[lam / 5, rmax / 4, rmax / 4], [lam / 20, rmax / 10, rmax / 10],
                           [lam / 2, rmax / 2, rmax / 2]]))
    if iso:
        q0s = q0s[:, :2]
    best = np.inf
    for q0 in q0s:
        q, fv = _nelder_mead_matlab(obj, q0)
        if fv < best:
            best = fv; qb = q
    kappa = np.exp(qb[0])
    sigma = np.minimum(np.exp(qb[1:]), sMax)
    if iso and dim == 3:
        sigma = np.array([sigma[0], sigma[0]])
    mu = max(lam / kappa, 1)
    fit = dict(dim=dim, n=n, volume=W['volume'], **{'lambda': lam}, kappa=kappa, mu=mu, sigma=sigma,
               contrast=best)
    fit['clustering'] = clustering(mu, sigma)
    Kt = Kfun(qb)
    if dim == 2:
        fit['K'] = dict(r=r, Khat=Khat, Kthomas=Kt, Kpoisson=np.pi * r ** 2)
    else:  # the diagonal t = r of the cylindrical K
        fit['K'] = dict(r=r, Khat=np.diag(Khat), Kthomas=np.diag(Kt), Kpoisson=2 * np.pi * r ** 3)
    rg = np.linspace(0, rmax, 60)
    if lamFun is not None:
        lamMax = 1.05 * np.max(lamFun(_uniform_in(W, 20000, rs)))
    Gobs = _g_estimate(xyz, W, rg)
    nS = NumSimulations
    GT = np.zeros((rg.size, nS)); GP = np.zeros((rg.size, nS))
    for k in range(nS):
        if lamFun is None:
            GT[:, k] = _g_estimate(_sim_thomas(kappa, mu, sigma, W, rs), W, rg)
            GP[:, k] = _g_estimate(_sim_poisson(lam, W, rs), W, rg)
        else:
            GT[:, k] = _g_estimate(_thin(_sim_thomas(kappa, lamMax / kappa, sigma, W, rs), lamFun, lamMax, rs), W, rg)
            GP[:, k] = _g_estimate(_thin(_sim_poisson(lamMax, W, rs), lamFun, lamMax, rs), W, rg)
    fit['pThomas'], mT = _dev_test(Gobs, GT)
    fit['pPoisson'], mP = _dev_test(Gobs, GP)
    fit['G'] = dict(r=rg, Gobs=Gobs, Gthomas=mT, Gpoisson=mP)
    fit['marks'] = dict(nnCorr=np.nan, pNN=np.nan, depthRho=np.nan, pDepth=np.nan)
    if Sizes is not None:
        s = np.asarray(Sizes, float).ravel()
        _, j = cKDTree(xyz).query(xyz, k=2)
        j = j[:, 1]
        c0 = stats.spearmanr(s, s[j])[0]
        cp = np.zeros(NumPermutations)
        for k in range(NumPermutations):
            sp = s[rs.permutation(n)]
            cp[k] = stats.spearmanr(sp, sp[j])[0]
        fit['marks']['nnCorr'] = c0
        fit['marks']['pNN'] = (1 + np.sum(np.abs(cp) >= abs(c0))) / (NumPermutations + 1)
        if Depth is not None:
            rho, p = stats.spearmanr(s, np.asarray(Depth, float).ravel())
            fit['marks']['depthRho'] = rho; fit['marks']['pDepth'] = p
    return fit


# ---- poresFromXCT.m --------------------------------------------------------------------
def _columns(T):
    asp = tlt = None
    if isinstance(T, dict) or hasattr(T, 'columns'):
        get = (lambda k: np.asarray(T[k], float).ravel())
        keys = list(T.keys()) if isinstance(T, dict) else list(T.columns)
        miss = [k for k in ('x', 'y', 'z', 'sqrtArea') if k not in keys]
        if miss:
            raise ValueError('flpm:poresFromXCT:columns: The pore table needs %s (mm).' % ', '.join(miss))
        x, y, z, a = get('x'), get('y'), get('z'), get('sqrtArea')
        if 'aspect' in keys:
            asp = get('aspect')
        if 'tilt' in keys:
            tlt = get('tilt')
    else:
        M = np.asarray(T, float)
        if M.ndim != 2 or M.shape[1] != 4:
            raise ValueError('flpm:poresFromXCT:columns: Give a table (x, y, z, sqrtArea) or an N x 4 matrix.')
        x, y, z, a = M[:, 0], M[:, 1], M[:, 2], M[:, 3]
    ok = np.all(np.isfinite(np.column_stack([x, y, z, a])), axis=1) & (a > 0)
    return (x[ok], y[ok], z[ok], a[ok], None if asp is None else asp[ok], None if tlt is None else tlt[ok])


def _test_zones(a, inR):
    u = prctile(a, 90)
    y1 = a[inR & (a > u)] - u; y2 = a[~inR & (a > u)] - u
    T = dict(p=np.nan, nRing=y1.size, nCore=y2.size, sRing=np.mean(y1) if y1.size else np.nan,
             sCore=np.mean(y2) if y2.size else np.nan)
    if y1.size < 20 or y2.size < 20:
        return False, T
    s = np.mean(np.concatenate([y1, y2]))
    lr = 2 * (y1.size * np.log(s / np.mean(y1)) + y2.size * np.log(s / np.mean(y2)))
    T['p'] = 1 - stats.chi2.cdf(lr, 1)
    return T['p'] < 0.01, T


def _count_scatter(z, z0, Ls):
    k = np.minimum(np.maximum(np.floor((z - z0) / Ls * 5), 0), 4).astype(int)
    c = np.bincount(k, minlength=5).astype(float)
    m = c.mean()
    if m <= 0:
        return 0.0
    return min(np.sqrt(max(np.var(c, ddof=1) - m, 0)) / m, 1)


def _fit_locations(x, y, z, R, seed=0):
    n = x.size
    if n < 50:
        return None, None
    xyz = np.column_stack([x, y, z])
    f = 1.0
    if n > 3000:
        rs = np.random.Generator(np.random.PCG64(np.random.SeedSequence([0, 0, 11])))
        xyz = xyz[rs.permutation(n)[:3000]]
        f = 3000 / n
    try:
        fit = fit_clustering(xyz, Cylinder=[R, z.min(), z.max()], Intensity='radial', NumSimulations=39, Seed=seed)
    except Exception as err:  # noqa: BLE001
        print('warning flpm:poresFromXCT:clustering: the cluster fit failed (%s); locations are independent.' % err)
        return None, None
    fit['thinning'] = f
    clu = None
    if fit['pPoisson'] <= 0.05 and fit['mu'] / f > 1.05:
        clu = clustering(fit['mu'] / f, fit['sigma'])
    return clu, fit


def _depth_descriptor(v, bounds):
    if np.unique(v).size < 2:
        return float(v[0])
    return Kernel(np.concatenate([v, 2 * bounds[0] - v]))


def _descriptor(v):
    return float(v[0]) if np.unique(v).size < 2 else v


def pores_from_xct(pores, diameter, ScanLength=None, SizeModel='spliced', Threshold=None, Zones='auto',
                   RingDepth=None, Clustering='auto', CountCoV='auto', Irregular=False, Solidity=None, Name='pores',
                   HeightRatio=None):
    if SizeModel not in ('spliced', 'exponential'):
        raise ValueError('SizeModel must be spliced or exponential')
    if not (np.isscalar(diameter) and np.isfinite(diameter) and diameter > 0):
        raise ValueError('flpm:poresFromXCT:diameter: Give the diameter of the scanned bar (mm).')
    x, y, z, a, asp, tlt = _columns(pores)
    R = diameter / 2
    rho = np.hypot(x, y)
    if np.any(rho > 1.02 * R):
        raise ValueError('flpm:poresFromXCT:outside: Pore centres lie outside the bar (largest radius %.3f mm, '
                         'R = %.3f mm).' % (rho.max(), R))
    depth = np.maximum(R - rho, 0)
    Ls = ScanLength if ScanLength is not None else z.max() - z.min()
    if not Ls > 0:
        raise ValueError("flpm:poresFromXCT:length: Give a positive 'ScanLength' (mm).")
    D = dict(x=x, y=y, z=z, a=a, asp=asp, tlt=tlt, depth=depth, z0=z.min(), R=R, Ls=Ls, diameter=diameter)
    hR = RingDepth if RingDepth is not None else 0.1 * R
    zoneTest = dict(p=np.nan, nRing=np.nan, nCore=np.nan, sRing=np.nan, sCore=np.nan)
    split = False
    if Zones == 'auto':
        split, zoneTest = _test_zones(a, depth < hR)
    elif Zones != 'none':
        raise ValueError("flpm:poresFromXCT:zones: Zones must be 'auto' or 'none'.")
    u0 = Threshold
    if u0 is None:
        u0 = np.median(a) if SizeModel == 'spliced' else prctile(a, 75)
    clu = None; cfit = None
    if isinstance(Clustering, dict):
        clu = Clustering
        if 'clustering' in clu:
            cfit = clu; clu = clu['clustering']
    elif Clustering == 'auto':
        k = a > u0
        clu, cfit = _fit_locations(x[k], y[k], z[k], R)
    elif Clustering != 'none':
        raise ValueError("flpm:poresFromXCT:clustering: Clustering must be 'auto', 'none' or a fit.")
    o = dict(SizeModel=SizeModel, Threshold=Threshold, CountCoV=CountCoV, Irregular=Irregular, Solidity=Solidity, Name=Name,
             HeightRatio=HeightRatio)
    if split:
        inR = depth < hR
        pop = [_zone_population(D, inR, (0, hR), 'ring', o, clu, cfit),
               _zone_population(D, ~inR, (hR, R), 'core', o, clu, cfit)]
        for p in pop:
            p['fit']['zoneTest'] = zoneTest
    else:
        pop = _zone_population(D, np.ones(a.size, bool), (0, R), '', o, clu, cfit)
        pop['fit']['zoneTest'] = zoneTest
    return pop


def _zone_population(D, inn, bounds, zone, o, clu, cfit):
    a = D['a'][inn]
    model = o['SizeModel']
    u = o['Threshold']
    thr = np.median(a) if u is None else max(u, np.median(a))
    if model == 'spliced' and np.sum(a > thr) < 45:
        model = 'exponential'
    if u is None:
        u = np.median(a) if model == 'spliced' else prctile(a, 75)
    ex = inn & (D['a'] > u)
    if ex.sum() < 5:
        raise ValueError('flpm:poresFromXCT:few: Fewer than 5 pores exceed the threshold of %.4g mm.' % u)
    if model == 'spliced':
        sp = spliced_size(a, u)
        sizeArgs = dict(Size=sp['dist'])
    else:
        sp = None
        sizeArgs = dict(Size=Exponential(np.mean(D['a'][ex] - u)), SizeOffset=u)
    perArea = ex.sum() / (np.pi * D['diameter'] * D['Ls'])
    cv = o['CountCoV']
    if isinstance(cv, str):
        cv = _count_scatter(D['z'][ex], D['z0'], D['Ls'])
    name = o['Name'] if not zone else '%s (%s)' % (o['Name'], zone)
    kc = constants()
    Solidity = o.get('Solidity')
    if Solidity is not None and not (np.isscalar(Solidity) and 0 < Solidity <= 1):
        raise ValueError('flpm:poresFromXCT:Solidity: Solidity must be one value in (0, 1].')
    kf = irregular_factor(Solidity) if o['Irregular'] else 1.0
    args = dict(sizeArgs, Depth=_depth_descriptor(D['depth'][ex], bounds), DepthBounds=bounds,
                CountPerArea=perArea, CountModel='poisson', CountCoV=cv, Name=name, KFactor=kf)
    # smooth pores: blunt-void factor from the height ratio (not for irregular voids)
    kt = np.inf if o['Irregular'] else blunt_kt(o.get('HeightRatio'))
    args['Kt'] = kt
    if clu is not None:
        args['Clustering'] = clu
    if D['asp'] is not None:
        args['Aspect'] = _descriptor(np.maximum(D['asp'][ex], 1))
    if D['tlt'] is not None:
        args['Tilt'] = _descriptor(D['tlt'][ex])
    pop = defect_population('volumetric', **args)
    pop['fit'] = dict(sizeModel=model, threshold=u, nPores=a.size, nExceedances=int(ex.sum()), spliced=sp,
                      meanExcess=np.mean(D['a'][ex] - u), countCoV=cv, clusteringFit=cfit, zone=zone,
                      zoneTest=None, scanLength=D['Ls'], scanDiameter=D['diameter'], perArea=perArea)
    B = body('roundBar', Diameter=D['diameter'], GaugeLength=D['Ls'])
    extra = {}
    if D['asp'] is not None:
        extra['Aspect'] = np.maximum(D['asp'][ex], 1)
    if D['tlt'] is not None:
        extra['Tilt'] = D['tlt'][ex]
    if kf != 1:
        extra['KFactor'] = kf
    if np.isfinite(kt):
        extra['Kt'] = kt
    pop['measured'] = B['fromCartesian'](D['x'][ex], D['y'][ex], D['z'][ex] - D['z0'], D['a'][ex], **extra)
    return pop
