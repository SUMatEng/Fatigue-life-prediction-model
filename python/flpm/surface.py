"""Surface roughness: profileValleys.m, roughnessShielding.m, roughnessPopulation.m,
surfaceFromProfiles.m."""
import re
import numpy as np
from scipy import stats, optimize
from scipy.signal import find_peaks, peak_prominences
from .mechanics import edge_crack_array
from .distributions import prctile, Exponential, GeneralizedPareto
from .populations import defect_population


def roughness_shielding(Rv, RSm):
    Rv = np.asarray(Rv, float); RSm = np.asarray(RSm, float)
    x = np.atleast_1d(Rv / RSm)
    f = 0.38 * np.ones(x.shape)
    low = (x > 0) & (x <= 0.195)
    xl = x[low]
    f[low] = 2.97 * xl - 3.51 * xl ** 2 - 9.74 * xl ** 3
    f[~((x > 0) & (x <= 3))] = np.nan
    if np.ndim(Rv / RSm) == 0:
        f = f[0]
    sqrtAreaR = RSm * f
    YR = 0.65 * np.sqrt(sqrtAreaR / Rv)
    if YR.ndim == 0:
        return float(YR), float(sqrtAreaR)
    return YR, sqrtAreaR


def _gaussian_filter(x, z, lc):
    dx = np.median(np.diff(x))
    al = np.sqrt(np.log(2) / np.pi) * lc
    m = int(np.ceil(lc / dx))
    t = np.arange(-m, m + 1) * dx
    w = np.exp(-np.pi * (t / al) ** 2)
    w = w / w.sum()
    z = z - z.mean()
    mean_line = np.convolve(z, w, mode='same') / np.convolve(np.ones(z.size), w, mode='same')
    r = z - mean_line
    inn = (x >= x[0] + lc / 2) & (x <= x[-1] - lc / 2)
    x = x[inn]; r = r[inn]
    return x, r - r.mean()


def _islocalmin(z, min_prominence):
    """islocalmin(z, 'MinProminence', p, 'FlatSelection', 'center')."""
    y = -z
    pk, _ = find_peaks(y)
    if pk.size == 0:
        return np.zeros(z.size, bool)
    prom = peak_prominences(y, pk, wlen=None)[0]
    out = np.zeros(z.size, bool)
    out[pk[prom >= min_prominence]] = True
    return out


def profile_valleys(x, z, Filter=True, Cutoff=0.8, MinProminence=0.001, MinDepth=0.001, Threshold=None,
                    Extension=0.015, Elements=10):
    x = np.asarray(x, float).ravel(); z = np.asarray(z, float).ravel()
    if x.size != z.size or x.size < 10:
        raise ValueError('flpm:profileValleys:input')
    if Filter:
        x, z = _gaussian_filter(x, z, Cutoff)
    else:
        z = z - z.mean()
    isMin = _islocalmin(z, MinProminence)
    keep = isMin & (-z >= MinDepth)
    xm = x[keep]; d = -z[keep]
    if d.size == 0:
        raise ValueError("flpm:profileValleys:none: No valley deeper than 'MinDepth' found.")
    n = Elements
    m = d.size
    psi = np.zeros(m)
    blk, pad = 30, 8
    for s in range(0, m, blk):
        lo = max(0, s - pad); hi = min(m, s + blk + pad)
        p = edge_crack_array(xm[lo:hi], d[lo:hi], n)
        idx = np.arange(s, min(m, s + blk))
        psi[idx] = p[idx - lo]
    F = 1.1215 * psi
    lam = np.full(m, np.nan); Fext = np.full(m, np.nan)
    u = Threshold if Threshold is not None else prctile(d, 75)
    if Extension > 0:
        for i in np.nonzero(d >= u)[0]:
            lo = max(0, i - pad); hi = min(m, i + pad + 1)
            dd = d[lo:hi].copy()
            dd[i - lo] += Extension
            p = edge_crack_array(xm[lo:hi], dd, n)
            Fext[i] = 1.1215 * p[i - lo]
            if F[i] < 1.1215 - 1e-3:
                q = min(max((1.1215 - Fext[i]) / (1.1215 - F[i]), 0.05), 0.999)
                lam[i] = -Extension / np.log(q)
    V = dict(position=xm, depth=d, F=F, sqrtArea=(F / 0.65) ** 2 * d, release=lam, Fext=Fext,
             length=x[-1] - x[0])
    V['Rv'] = d.mean()
    V['RSm'] = V['length'] / m
    V['Yperiodic'] = roughness_shielding(V['Rv'], V['RSm'])[0]
    V['threshold'] = u
    V['x'] = x; V['z'] = z
    return V


def gpfit(y):
    """Maximum-likelihood generalised Pareto fit (theta = 0), as gpfit.m: returns (k, sigma)."""
    y = np.asarray(y, float)

    def nll(p):
        k, ls = p
        s = np.exp(ls)
        if abs(k) < 1e-10:
            return y.size * ls + np.sum(y) / s
        t = 1 + k * y / s
        if np.any(t <= 0):
            return np.inf
        return y.size * ls + (1 + 1 / k) * np.sum(np.log(t))
    best = None
    for k0 in (0.1, -0.1, 0.0, -0.3):
        r = optimize.minimize(nll, [k0, np.log(np.mean(y))], method='Nelder-Mead',
                              options=dict(xatol=1e-10, fatol=1e-12, maxiter=5000, maxfev=10000))
        if best is None or r.fun < best.fun:
            best = r
    return best.x[0], np.exp(best.x[1])


def roughness_population(V, Threshold=None, Tail='exponential', ValleyAspect=10.0, Density='area',
                         Name='roughness'):
    if isinstance(V, dict):
        V = [V]
    d = np.concatenate([v['depth'] for v in V])
    F = np.concatenate([v['F'] for v in V])
    lam = np.concatenate([v['release'] for v in V])
    L = sum(v['length'] for v in V)
    u = Threshold if Threshold is not None else prctile(d, 75)
    ex = d > u
    if ex.sum() < 5:
        raise ValueError('flpm:roughnessPopulation:few: Fewer than 5 valleys exceed the threshold of %.4g mm.' % u)
    y = d[ex] - u
    if Tail == 'exponential':
        dist = Exponential(y.mean())
    elif Tail == 'gp':
        k, s = gpfit(y)
        dist = GeneralizedPareto(k, s, 0.0)
    else:
        raise ValueError("Tail must be 'exponential' or 'gp'")
    rl = lam[ex]
    rel = np.nanmedian(rl) if np.any(~np.isnan(rl)) else np.nan
    if np.isnan(rel):
        rel = np.inf
    args = dict(Size=dist, SizeOffset=u, ShieldingFactor=F[ex], ReleaseLength=rel, ValleyAspect=ValleyAspect,
                Name=Name)
    perLength = ex.sum() / L
    if Density == 'area':
        pop = defect_population('surface', **args, CountPerArea=perLength / (2 * ValleyAspect * (u + y.mean())))
    else:
        pop = defect_population('surface', **args, CountPerLength=perLength)
    pop['fit'] = dict(tail=Tail.lower(), threshold=u, nExceedances=int(ex.sum()), profileLength=L,
                      perLength=perLength, meanExceedance=y.mean(), medianF=np.median(F[ex]), releaseLength=rel)
    return pop


def read_mahr(file):
    txt = open(file, 'r', errors='replace').read()
    k = txt.find('[PROFILE_VALUES]')
    if k < 0:
        raise ValueError('flpm:surfaceFromProfiles:file: %s is not a MarSurf text export.' % file)
    rows = re.findall(r'^\s*[-+0-9.eE]+=([-+0-9.eE]+)\s+([-+0-9.eE]+)', txt[k + 16:], flags=re.M)
    return np.array(rows, dtype=float)


def surface_from_profiles(profiles, Cutoff=0.8, Threshold=None, ValleyAspect=10.0, Tail='exponential',
                          Name='surface'):
    """profiles: list of file names, list of N x 2 arrays [x z], list of profile_valleys dicts, or (Rv, RSm)."""
    if isinstance(profiles, (tuple, list, np.ndarray)) and len(profiles) == 2 and np.isscalar(profiles[0]) \
            and not isinstance(profiles[0], str):
        return _periodic(float(profiles[0]), float(profiles[1]), ValleyAspect, Name)
    if isinstance(profiles, str):
        profiles = [profiles]
    if isinstance(profiles, dict):
        profiles = [profiles]
    V = []
    for p in profiles:
        if isinstance(p, dict) and 'F' in p:
            V.append(p); continue
        if isinstance(p, str):
            p = read_mahr(p)
        p = np.asarray(p, float)
        if p.ndim != 2 or p.shape[1] != 2:
            raise ValueError('flpm:surfaceFromProfiles:input: a profile is not an N x 2 [x z] matrix.')
        V.append(profile_valleys(p[:, 0], p[:, 1], Cutoff=Cutoff))
    pop = roughness_population(V, Threshold=Threshold, Tail=Tail, ValleyAspect=ValleyAspect, Name=Name)
    pop['fit']['periodic'] = False
    pop['fit']['Rv'] = np.mean([v['Rv'] for v in V])
    pop['fit']['RSm'] = np.mean([v['RSm'] for v in V])
    return pop


def _periodic(Rv, RSm, ar, name):
    if not (Rv > 0 and RSm > 0):
        raise ValueError('flpm:surfaceFromProfiles:input: Rv and RSm must be positive (mm).')
    YR = roughness_shielding(Rv, RSm)[0]
    if np.isnan(YR):
        raise ValueError("flpm:surfaceFromProfiles:input: Rv/RSm outside Murakami's range.")
    pop = defect_population('surface', Size=Rv, ShieldingFactor=YR, ValleyAspect=ar, Count=1, Name=name)
    pop['fit'] = dict(periodic=True, Rv=Rv, RSm=RSm, medianF=YR)
    return pop
