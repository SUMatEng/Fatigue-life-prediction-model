"""Compiled kernels (numba) for the two-crack solution of pairInteraction.m.

Same formulas as internal.penny_stress / internal._two_penny, evaluated for
many pairs at once. Falls back to numpy if numba is not installed.
"""
import math
import cmath
import numpy as np

try:
    from numba import njit, prange
    HAVE_NUMBA = True
except ImportError:  # pragma: no cover
    HAVE_NUMBA = False

    def njit(*a, **k):
        def deco(f):
            return f
        return deco
    prange = range


@njit(cache=True)
def _ps(rho, z):
    z = abs(z)
    if z == 0.0:
        if rho < 1.0:
            return -1.0
        if rho == 1.0:
            return 0.0            # Inf in pennyStress; induced() sets it to 0
    l2 = 0.5 * (math.sqrt((rho + 1.0) ** 2 + z * z) + math.sqrt((rho - 1.0) ** 2 + z * z))
    zc = complex(z, 1.0)
    w = complex(rho * rho, 0.0) + zc * zc
    Q = 1.0 / cmath.sqrt(w)
    G = math.asin(min(1.0 / l2, 1.0)) - Q.real
    Gz = Q.imag + (zc * Q * Q * Q).real
    s = -(2.0 / math.pi) * (G - z * Gz)
    if not math.isfinite(s):
        return 0.0
    return s


@njit(cache=True)
def _two_penny_one(a1, a2, d, h, xq, wq, xf, Wt, colW):
    nq = xq.shape[0]
    nf = xf.shape[0]
    s12 = np.empty(nq)
    s21 = np.empty(nq)
    a = 0.0; b = 0.0
    for k in range(nq):
        # points of crack 1, stress of crack 2 (centre (d, 0), radius a2)
        x = a1 * xq[k, 0]; y = a1 * xq[k, 1]
        s12[k] = _ps(math.hypot(x - d, y) / a2, h / a2)
        a += wq[k] * s12[k]
        # points of crack 2, stress of crack 1 (centre (0, 0), radius a1)
        x = d + a2 * xq[k, 0]; y = a2 * xq[k, 1]
        s21[k] = _ps(math.hypot(x, y) / a1, h / a1)
        b += wq[k] * s21[k]
    # [1, -a; -b, 1] p = [1; 1]
    det = 1.0 - a * b
    pp1 = (1.0 + a) / det
    pp2 = (1.0 + b) / det
    best1 = -np.inf; best2 = -np.inf
    for j in range(nf):
        x = a1 * xf[j, 0]; y = a1 * xf[j, 1]
        tQ1 = 1.0 + pp2 * _ps(math.hypot(x - d, y) / a2, h / a2)
        x = d + a2 * xf[j, 0]; y = a2 * xf[j, 1]
        tQ2 = 1.0 + pp1 * _ps(math.hypot(x, y) / a1, h / a1)
        acc1 = 0.0; acc2 = 0.0
        for k in range(nq):
            acc1 += s12[k] * Wt[k, j]
            acc2 += s21[k] * Wt[k, j]
        # sum_k (t_k - tQ) W_kj with t_k = 1 + p s_k
        v1 = tQ1 + 0.5 * ((1.0 - tQ1) * colW[j] + pp2 * acc1)
        v2 = tQ2 + 0.5 * ((1.0 - tQ2) * colW[j] + pp1 * acc2)
        if v1 > best1:
            best1 = v1
        if v2 > best2:
            best2 = v2
    return best1, best2


@njit(cache=True, parallel=True)
def two_penny_batch(r1, r2, dd, H, xq, wq, xf, Wt):
    m = r1.size
    g1 = np.empty(m)
    g2 = np.empty(m)
    nf = xf.shape[0]
    colW = np.zeros(nf)
    for j in range(nf):
        for k in range(xq.shape[0]):
            colW[j] += Wt[k, j]
    for p in prange(m):
        g1[p], g2[p] = _two_penny_one(r1[p], r2[p], dd[p], H[p], xq, wq, xf, Wt, colW)
    return g1, g2


@njit(cache=True)
def ellipse_gap(s1, z1, b1, c1, t1, s2, z2, b2, c2, t2):
    """Outlines of two ellipses at 360 points (1 deg): (overlap, min point distance),
    as the outline / inside / gap steps of pairInteraction.m."""
    n = 360
    X1 = np.empty(n); Y1 = np.empty(n); X2 = np.empty(n); Y2 = np.empty(n)
    ct1 = math.cos(t1); st1 = math.sin(t1); ct2 = math.cos(t2); st2 = math.sin(t2)
    for k in range(n):
        t = k * (math.pi / 180.0)
        x = c1 * math.cos(t); y = b1 * math.sin(t)
        X1[k] = s1 + x * ct1 - y * st1; Y1[k] = z1 + x * st1 + y * ct1
        x = c2 * math.cos(t); y = b2 * math.sin(t)
        X2[k] = s2 + x * ct2 - y * st2; Y2[k] = z2 + x * st2 + y * ct2
    for k in range(n):
        x = X1[k] - s2; y = Y1[k] - z2
        u = x * ct2 + y * st2; v = -x * st2 + y * ct2
        if (u / c2) ** 2 + (v / b2) ** 2 < 1.0:
            return True, 0.0
    for k in range(n):
        x = X2[k] - s1; y = Y2[k] - z1
        u = x * ct1 + y * st1; v = -x * st1 + y * ct1
        if (u / c1) ** 2 + (v / b1) ** 2 < 1.0:
            return True, 0.0
    best = np.inf
    for i in range(n):
        for j in range(n):
            dx = X1[i] - X2[j]; dy = Y1[i] - Y2[j]
            d2 = dx * dx + dy * dy
            if d2 < best:
                best = d2
    return False, math.sqrt(best)
