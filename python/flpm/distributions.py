"""Probability distributions with the MATLAB (makedist/fitdist) parameterisations.

Each distribution has cdf(x), icdf(p), pdf(x), mean(), and its parameters as
attributes. kind 'dist' or 'const' descriptors are dicts as in
toDistribution.m: {'kind': 'dist', 'value': dist} or {'kind': 'const', 'value': v}.
"""
import numpy as np
from scipy import stats, special


class Dist:
    name = ''

    def mean(self):
        return self._frozen.mean()

    def cdf(self, x):
        return self._frozen.cdf(np.asarray(x, float))

    def icdf(self, p):
        return self._frozen.ppf(np.asarray(p, float))

    def pdf(self, x):
        return self._frozen.pdf(np.asarray(x, float))

    def __repr__(self):
        return '%s(%s)' % (self.name, ', '.join('%s=%g' % (k, v) for k, v in self.params().items()))

    def params(self):
        return {}


class Exponential(Dist):
    name = 'Exponential'

    def __init__(self, mu):
        self.mu = float(mu)
        self._frozen = stats.expon(scale=self.mu)

    def params(self):
        return dict(mu=self.mu)


class Lognormal(Dist):
    name = 'Lognormal'

    def __init__(self, mu, sigma):
        self.mu = float(mu); self.sigma = float(sigma)
        self._frozen = stats.lognorm(s=self.sigma, scale=np.exp(self.mu))

    def params(self):
        return dict(mu=self.mu, sigma=self.sigma)


class GeneralizedPareto(Dist):
    name = 'GeneralizedPareto'

    def __init__(self, k, sigma, theta=0.0):
        self.k = float(k); self.sigma = float(sigma); self.theta = float(theta)
        self._frozen = stats.genpareto(c=self.k, scale=self.sigma, loc=self.theta)

    def params(self):
        return dict(k=self.k, sigma=self.sigma, theta=self.theta)


class Weibull(Dist):
    name = 'Weibull'

    def __init__(self, a, b):
        self.a = float(a); self.b = float(b)
        self._frozen = stats.weibull_min(c=self.b, scale=self.a)

    def params(self):
        return dict(a=self.a, b=self.b)


class Gamma(Dist):
    name = 'Gamma'

    def __init__(self, a, b):
        self.a = float(a); self.b = float(b)
        self._frozen = stats.gamma(self.a, scale=self.b)

    def params(self):
        return dict(a=self.a, b=self.b)


class Normal(Dist):
    name = 'Normal'

    def __init__(self, mu=0.0, sigma=1.0):
        self.mu = float(mu); self.sigma = float(sigma)
        self._frozen = stats.norm(self.mu, self.sigma)

    def params(self):
        return dict(mu=self.mu, sigma=self.sigma)


class Uniform(Dist):
    name = 'Uniform'

    def __init__(self, lower=0.0, upper=1.0):
        self.lower = float(lower); self.upper = float(upper)
        self._frozen = stats.uniform(self.lower, self.upper - self.lower)

    def params(self):
        return dict(lower=self.lower, upper=self.upper)


class PiecewiseLinear(Dist):
    """makedist('PiecewiseLinear', 'x', x, 'Fx', Fx): linear cdf between nodes."""
    name = 'PiecewiseLinear'

    def __init__(self, x, Fx):
        self.x = np.asarray(x, float).ravel(); self.Fx = np.asarray(Fx, float).ravel()

    def cdf(self, v):
        return np.interp(np.asarray(v, float), self.x, self.Fx, left=0.0, right=1.0)

    def icdf(self, p):
        p = np.asarray(p, float)
        # the inverse of a piecewise-linear cdf; flat parts map to their left end
        Fu, iu = np.unique(self.Fx, return_index=True)
        return np.interp(p, Fu, self.x[iu])

    def pdf(self, v):
        v = np.asarray(v, float)
        dens = np.diff(self.Fx) / np.diff(self.x)
        j = np.clip(np.searchsorted(self.x, v, side='right') - 1, 0, dens.size - 1)
        out = dens[j]
        return np.where((v < self.x[0]) | (v > self.x[-1]), 0.0, out)

    def mean(self):
        xm = 0.5 * (self.x[1:] + self.x[:-1])
        return float(np.sum(xm * np.diff(self.Fx)))

    def params(self):
        return dict(n=self.x.size)


def silverman_bandwidth(x):
    """MATLAB ksdensity/fitdist default bandwidth (normal kernel)."""
    x = np.asarray(x, float).ravel()
    n = x.size
    sig = np.median(np.abs(x - np.median(x))) / 0.6745
    if sig <= 0:
        sig = np.max(x) - np.min(x)
    if sig <= 0:
        sig = 1.0
    return sig * (4 / (3 * n)) ** 0.2


class Kernel(Dist):
    """fitdist(x, 'Kernel'): normal kernel, unbounded support, Silverman bandwidth."""
    name = 'Kernel'

    def __init__(self, data, bandwidth=None):
        self.data = np.sort(np.asarray(data, float).ravel())
        self.bandwidth = silverman_bandwidth(self.data) if bandwidth is None else float(bandwidth)
        self._grid = None

    def cdf(self, v):
        v = np.asarray(v, float)
        flat = v.ravel()
        out = np.empty(flat.size)
        h = self.bandwidth
        for i0 in range(0, flat.size, 2000):
            blk = flat[i0:i0 + 2000]
            out[i0:i0 + 2000] = special.ndtr((blk[:, None] - self.data[None, :]) / h).mean(axis=1)
        return out.reshape(v.shape)

    def pdf(self, v):
        v = np.asarray(v, float)
        h = self.bandwidth
        z = (v.ravel()[:, None] - self.data[None, :]) / h
        return (np.exp(-0.5 * z ** 2).mean(axis=1) / (h * np.sqrt(2 * np.pi))).reshape(v.shape)

    def mean(self):
        return float(self.data.mean())

    def icdf(self, p):
        p = np.asarray(p, float)
        if self._grid is None:
            h = self.bandwidth
            g = np.linspace(self.data[0] - 9 * h, self.data[-1] + 9 * h, 8001)
            self._grid = (g, self.cdf(g))
        g, F = self._grid
        Fu, iu = np.unique(F, return_index=True)
        x = np.interp(p, Fu, g[iu])
        # Newton refinement to machine precision
        for _ in range(4):
            fx = self.cdf(x) - p
            d = np.maximum(self.pdf(x), 1e-300)
            x = x - fx / d
        x = np.where(p <= 0, -np.inf, np.where(p >= 1, np.inf, x))
        return x

    def params(self):
        return dict(bandwidth=self.bandwidth, n=self.data.size)


_MAKERS = dict(exponential=Exponential, lognormal=Lognormal, generalizedpareto=GeneralizedPareto,
               weibull=Weibull, gamma=Gamma, normal=Normal, uniform=Uniform,
               piecewiselinear=PiecewiseLinear)


def makedist(name, *args, **kw):
    """makedist('Weibull', 'a', 0.06, 'b', 4) or makedist('Weibull', a=0.06, b=4)."""
    if args:
        kw.update(dict(zip(args[::2], args[1::2])))
    cls = _MAKERS[name.lower()]
    if cls is PiecewiseLinear:
        return PiecewiseLinear(kw['x'], kw['Fx'])
    return cls(**kw)


def to_distribution(spec, name='descriptor'):
    """toDistribution.m"""
    if isinstance(spec, Dist):
        return dict(kind='dist', value=spec)
    if isinstance(spec, (tuple, list)) and spec and isinstance(spec[0], str):
        return dict(kind='dist', value=makedist(*spec))
    arr = np.asarray(spec, dtype=float) if not isinstance(spec, dict) else None
    if arr is not None and arr.ndim == 0:
        return dict(kind='const', value=float(arr))
    if arr is not None and arr.ndim == 1 and arr.size == 1:
        return dict(kind='const', value=float(arr[0]))
    if arr is not None and arr.ndim >= 1:
        x = arr.ravel(); x = x[np.isfinite(x)]
        if x.size < 2:
            raise ValueError('flpm:descriptor:data: %s: need at least two observations.' % name)
        return dict(kind='dist', value=Kernel(x))
    raise ValueError('flpm:descriptor:type: %s: unsupported descriptor.' % name)


def descriptor_icdf(d, u, bounds):
    """descriptorIcdf.m: inverse cdf truncated to bounds."""
    u = np.asarray(u, float)
    if d['kind'] == 'const':
        return np.full(u.shape, d['value'])
    lo, hi = bounds
    Flo = float(d['value'].cdf(lo)) if np.isfinite(lo) else 0.0
    Fhi = float(d['value'].cdf(hi)) if np.isfinite(hi) else 1.0
    if Fhi - Flo <= 0:
        raise ValueError('flpm:sample:bounds: Descriptor has no probability mass inside [%g, %g].' % (lo, hi))
    x = d['value'].icdf(Flo + u * (Fhi - Flo))
    return np.minimum(np.maximum(x, lo), hi)


def sample_descriptor(d, n, bounds, rng):
    """sampleDescriptor.m"""
    if d['kind'] == 'const':
        return np.full(int(n), d['value'])
    return descriptor_icdf(d, rng.random(int(n)), bounds)


def prctile(x, p):
    """MATLAB prctile (classic midpoint/Hazen definition)."""
    return np.percentile(np.asarray(x, float), p, method='hazen')


def quantile(x, p):
    return np.quantile(np.asarray(x, float), p, method='hazen')
