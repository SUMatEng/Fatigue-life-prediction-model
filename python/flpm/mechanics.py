"""Internal pieces of the model: geometry, stress intensity, interaction, link-up.

Line-by-line port of +flpm/+internal (MATLAB). The solver state S is a dict of
column vectors (numpy 1-D arrays) in SI units, as in prepareState.m.
"""
import numpy as np
from scipy.special import ellipe
from scipy.spatial import ConvexHull
from . import _fast

_EPS = np.finfo(float).eps
_REALMIN = np.finfo(float).tiny


# ----------------------------------------------------------------------------
def constants():
    """constants.m"""
    return dict(Yinternal=0.5, Ysurface=0.65, Ybreak=0.72, proximity=0.8,
                rpFactor=1.0 / (6.0 * np.pi), Kirregular=1.25, KirregularDecay=0.3,
                bluntScale=0.385, bluntExponent=1.735)


def blunt_kt(q=None):
    """bluntKt.m: peak stress of a smooth void, Kt = 1 + 1.18 / q^0.965, q = height
    along the load / mean diameter normal to the load (1 for a sphere). None or
    NaN gives inf (crack-like, no correction)."""
    if q is None:
        return np.inf
    q = np.asarray(q, float)
    if np.any(q < 0):
        raise ValueError('flpm:blunt:ratio: Height ratios must be >= 0.')
    with np.errstate(divide='ignore'):
        Kt = np.where(np.isnan(q), np.inf, 1 + 1.18 / q ** 0.965)
    return float(Kt) if Kt.ndim == 0 else Kt


def blunt_factor(e, Kt):
    """bluntFactor.m: factor on K of a crack growing out of a smooth blunt void,
    [1 + (es/e)^p]^(-1/(2p)), es = 0.385 / Kt^2, p = 1.735; 1 for Kt = inf."""
    k = constants()
    e = np.asarray(e, float); Kt = np.asarray(Kt, float) * np.ones(np.shape(e))
    fin = np.isfinite(Kt)
    es = np.where(fin, k['bluntScale'] / np.where(fin, Kt, 1.0) ** 2, 0.0)
    f = (1 + (es / np.maximum(e, _REALMIN)) ** k['bluntExponent']) ** (-1 / (2 * k['bluntExponent']))
    return np.where(fin, f, 1.0)


def blunt_start(S, mat):
    """bluntStart.m: intrinsic crack length over the equivalent radius of every void."""
    if 'kt' not in S:
        return S
    k = constants()
    a0e = (1 / np.pi) * (mat['dKth_eff'] / (k['Ysurface'] * mat['dSigma_e'])) ** 2
    S['e0'] = a0e / (S['a0'] / np.sqrt(np.pi))
    return S


def irregular_factor(solidity=None):
    """irregularFactor.m: factor on K of an irregular (lack-of-fusion) void,
    1.05 + (1 - S) with S the solidity of the projected outline (projected area
    over convex-hull area, normal to the load); 1.25 (constants Kirregular) when
    S is None or NaN. FE of 47 synthetic voids, S = 0.79-0.99 (Paper 1a, 2 Dec 2026)."""
    k = constants()
    S = np.nan if solidity is None else solidity
    S = np.asarray(S, float)
    if np.any((S <= 0) | (S > 1)):
        raise ValueError('flpm:irregular:solidity: Solidity must lie in (0, 1].')
    f = np.where(np.isnan(S), k['Kirregular'], 1.05 + (1 - S))
    return float(f) if f.ndim == 0 else f


def newman_u(R, alpha, smax_sigma0=None):
    """newmanU.m: Newman closure ratio U = dKeff/dK (vectorised over R)."""
    R = np.asarray(R, dtype=float)
    if smax_sigma0 is None:
        smax_sigma0 = 0.2 * (R > 0) + 0.3 * (R <= 0)
    smax_sigma0 = np.asarray(smax_sigma0, dtype=float)
    A0 = (0.8613 - 0.3387 * alpha + 0.0465 * alpha ** 2) * np.cos(np.pi / 2 * smax_sigma0) ** (1 / alpha)
    A1 = (1.047 - 0.233 * alpha) * smax_sigma0
    A3 = 2 * A0 + A1 - 1
    A2 = 1 - A0 - A1 - A3
    fPos = np.maximum(R, A0 + A1 * R + A2 * R ** 2 + A3 * R ** 3)
    fNeg = np.maximum(R, A0 + A1 * R)
    f = np.where(R > 0, fPos, fNeg)
    U = (1 - f) / (1 - R)
    return U


def growth_parameters(S, mat):
    """growthParameters.m: C1 and thresholds of every crack (sealed cracks)."""
    n = S['a'].size
    C1 = mat['C1'] * np.ones(n)
    dKe = mat['dKth_eff'] * np.ones(n)
    dKl = mat['dKth_lc'] * np.ones(n)
    noClosure = np.zeros(n, dtype=bool)
    sealed = S['z'] > S['a'] / np.sqrt(np.pi)
    e = mat.get('sealed')
    if not e or not sealed.any():
        return C1, dKe, dKl, noClosure
    if 'C1' in e and e['C1'] is not None:
        C1[sealed] = e['C1']
    if 'dKth_eff' in e and e['dKth_eff'] is not None:
        dKe[sealed] = e['dKth_eff']
    if 'dKth_lc' in e and e['dKth_lc'] is not None:
        dKl[sealed] = e['dKth_lc']
    if 'closure' in e and not e['closure']:
        noClosure = sealed.copy()
    return C1, dKe, dKl, noClosure


def with_shape(S):
    """Return S with the shape fields (ar0, a0, tilt) added if missing."""
    if 'ar0' in S:
        return S
    S = dict(S)
    S['ar0'] = np.ones_like(S['a'])
    S['a0'] = S['a'].copy()
    S['tilt'] = np.zeros_like(S['a'])
    return S


def shape(S):
    """shape.m: semi-axes b <= c and half-extents h (normal), w (along surface)."""
    if 'ar0' in S:
        ar0, a0, tilt = S['ar0'], S['a0'], S['tilt']
    else:
        ar0 = np.ones_like(S['a']); a0 = S['a']; tilt = np.zeros_like(S['a'])
    a = S['a']
    b0 = a0 / np.sqrt(np.pi * ar0)
    c0 = ar0 * b0
    e = (-(b0 + c0) + np.sqrt((b0 + c0) ** 2 + 4 * np.maximum(a ** 2 / np.pi - b0 * c0, 0))) / 2
    b = b0 + e
    c = c0 + e
    ct = np.cos(tilt); st = np.sin(tilt)
    h = np.sqrt((c * st) ** 2 + (b * ct) ** 2)
    w = np.sqrt((c * ct) ** 2 + (b * st) ** 2)
    return b, c, h, w


def local_stress(S, field):
    """localStress.m: relative stress that drives every crack."""
    if field is None:
        return np.ones_like(S['a'])
    _, _, h, w = shape(S)
    z = S['z'] * 1e3; s = S['s'] * 1e3; y = S['y'] * 1e3
    dz = (2 / 3) * h * 1e3; ds = (2 / 3) * w * 1e3
    o = np.ones_like(S['a'])
    f = field(z, s, y) * o
    f = np.maximum(f, field(np.maximum(z - dz, 0), s, y) * o)
    f = np.maximum(f, field(z + dz, s, y) * o)
    f = np.maximum(f, field(z, s - ds, y) * o)
    f = np.maximum(f, field(z, s + ds, y) * o)
    return np.maximum(f, 0)


def surface_factor(t, w, h):
    """surfaceFactor.m: K amplification of a sub-surface crack by the free surface."""
    t = np.asarray(t, dtype=float); w = np.asarray(w, dtype=float); h = np.asarray(h, dtype=float)
    p = (0.4066287, 0.0552301, 0.7432199, 0.4665852)
    F = np.ones(t.shape)
    x = np.full(t.shape, np.inf)
    k = t > 0
    if not k.any():
        return F, x
    wk = w[k]; hk = h[k]
    rho = wk * (np.minimum(wk, hk) / np.maximum(wk, hk)) ** p[0]
    X = np.maximum(t[k] / rho, 0.05)
    F[k] = 1 + p[1] / (X ** p[2] * (1 + p[3] * X) ** (3 - p[2]))
    x[k] = 2 * t[k] / wk
    return F, x


def stress_intensity(S, D=np.inf):
    """stressIntensity.m: Murakami sqrt(area) geometry. Returns Y, A, cls, fw."""
    k = constants()
    b, c, h, w = shape(S)
    z = S['z']
    surf = z <= h
    A = S['a'].copy()
    ar = c / b
    E = ellipe(1 - 1 / ar ** 2)
    Y = k['Yinternal'] * ar ** (-0.25) * (np.pi / 2) / E
    if 'env' in S:
        env = S['env']
        Y = np.where(env > 0, k['Yinternal'] * env, Y)
    if surf.any():
        t = np.maximum(z[surf] / h[surf], -1)
        inside = b[surf] * c[surf] * (np.arccos(-t) + t * np.sqrt(np.maximum(1 - t ** 2, 0)))
        A[surf] = np.sqrt(inside)
        Y[surf] = k['Ysurface']
        if 'sub0' in S:
            # started below the surface and broke through its ligament
            Y[surf & S['sub0']] = k['Ybreak']
    sn = surf
    A[sn] = np.minimum(A[sn], np.sqrt(10) * (z[sn] + h[sn]))
    cls = np.zeros(A.shape, dtype=int)
    cls[surf] = 2
    if 'F0' in S:
        rg = ~np.isnan(S['F0']) & surf
        if rg.any():
            ext = np.maximum(h[rg] - S['d0'][rg], 0)
            lam = np.maximum(S['lam'][rg], _REALMIN)
            F = 1.1215 - (1.1215 - S['F0'][rg]) * np.exp(-ext / lam)
            Y[rg] = Y[rg] * F / (k['Ysurface'] * 10 ** 0.25)
    if 'kf' in S:
        # irregular voids: factor at the void, decaying linearly to 1 as the
        # crack grows out of it
        kf = S['kf']
        if 'a0' in S:
            e = np.maximum(S['a'] / S['a0'] - 1, 0)
            L = np.maximum(k['KirregularDecay'], 2 * (S['kf'] - 1.05))
            kf = 1 + (S['kf'] - 1) * np.maximum(1 - e / L, 0)
        Y = Y * kf
    if 'kt' in S and np.any(np.isfinite(S['kt'])):
        # smooth blunt voids: short crack in the notch field of the void
        e0 = S['e0'] if 'e0' in S else 0.0
        Y = Y * blunt_factor(np.maximum(S['a'] / S['a0'] - 1, 0) + e0, S['kt'])
    fw = np.ones(A.shape)
    if np.isfinite(D):
        x = np.minimum(np.maximum((z[sn] + h[sn]) / D, 1e-9), 0.9)
        B = np.pi * x / 2
        F = 0.92 * (2 / np.pi) / np.cos(B) * np.sqrt(np.tan(B) / B) * (0.752 + 2.02 * x + 0.37 * (1 - np.sin(B)) ** 3)
        fw[sn] = F / (0.92 * (2 / np.pi) * 1.122)
        inn = ~sn
        L = np.minimum(2 * S['a'][inn] / np.sqrt(np.pi) / D, 0.95)
        fw[inn] = (1 + L / 2 - 0.625 * L ** 2 + 0.421 * L ** 3) / ((1 + L) * np.sqrt(1 - L))
        Y = Y * fw
    return Y, A, cls, fw


def polar_radius(b, c, tilt, phi):
    """polarRadius.m"""
    return b * c / np.sqrt((b * np.cos(phi - tilt)) ** 2 + (c * np.sin(phi - tilt)) ** 2)


def align_radius(S):
    """alignRadius.m"""
    r = S['a'] / np.sqrt(np.pi)
    if 'F0' in S:
        rough = ~np.isnan(S['F0'])
        if rough.any():
            _, _, h, _ = shape(S)
            r = r.copy()
            r[rough] = h[rough]
    return r


def penny_stress(rho, z):
    """pennyStress.m: sigma_zz/p of a pressurised penny crack of unit radius."""
    rho = np.asarray(rho, dtype=float)
    z = np.abs(np.asarray(z, dtype=float))
    rho, z = np.broadcast_arrays(rho, z)
    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        l2 = 0.5 * (np.sqrt((rho + 1) ** 2 + z ** 2) + np.sqrt((rho - 1) ** 2 + z ** 2))
        w = (rho ** 2 + (z + 1j) ** 2).astype(complex)
        Q = 1 / np.sqrt(w)
        on = (z == 0) & (rho < 1)
        if on.any():
            Q = Q.copy()
            Q[on] = -1j / np.sqrt(1 - rho[on] ** 2)
        G = np.arcsin(np.minimum(1 / l2, 1)) - Q.real
        Gz = Q.imag + ((z + 1j) * Q ** 3).real
        s = -(2 / np.pi) * (G - z * Gz)
    s = np.array(s, dtype=float)
    s[on] = -1
    s[(z == 0) & (rho == 1)] = np.inf
    return s


# ---- pair interaction (pairInteraction.m) ---------------------------------
_QUAD = None


def _quadrature():
    global _QUAD
    if _QUAD is None:
        nr, nt = 32, 64
        rr = np.sqrt((np.arange(1, nr + 1) - 0.5) / nr)
        th = np.arange(nt) / nt * 2 * np.pi
        R, T = np.meshgrid(rr, th, indexing='ij')
        Rf = R.flatten(order='F'); Tf = T.flatten(order='F')
        X = np.column_stack([Rf * np.cos(Tf), Rf * np.sin(Tf)])
        W = np.ones(X.shape[0]) / X.shape[0]
        tf = np.arange(24) / 24 * 2 * np.pi
        F = np.column_stack([np.cos(tf), np.sin(tf)])
        dx = X[:, [0]] - F[:, 0][None, :]
        dy = X[:, [1]] - F[:, 1][None, :]
        WT = (np.sqrt(np.maximum(1 - np.sum(X ** 2, axis=1), 0)) * W)[:, None] / (dx ** 2 + dy ** 2)
        _QUAD = (X, W, F, WT)
    return _QUAD


def _induced(P, cx, r, H):
    rho = np.hypot(P[:, 0] - cx, P[:, 1]) / r
    s = penny_stress(rho, (H / r) * np.ones_like(rho))
    s[~np.isfinite(s)] = 0
    return s


def _front(t, tQ, Wt):
    return np.max(tQ + 0.5 * np.sum((t[:, None] - tQ[None, :]) * Wt, axis=0))


def _two_penny(r1, r2, dd, H):
    xq, wq, xf, Wt = _quadrature()
    P1 = r1 * xq
    P2 = np.column_stack([dd + r2 * xq[:, 0], r2 * xq[:, 1]])
    Q1 = r1 * xf
    Q2 = np.column_stack([dd + r2 * xf[:, 0], r2 * xf[:, 1]])
    s12 = _induced(P1, dd, r2, H)
    s21 = _induced(P2, 0, r1, H)
    M = np.array([[1, -(wq @ s12)], [-(wq @ s21), 1]])
    p = np.linalg.solve(M, np.array([1.0, 1.0]))
    g1 = _front(1 + p[1] * s12, 1 + p[1] * _induced(Q1, dd, r2, H), Wt)
    g2 = _front(1 + p[0] * s21, 1 + p[0] * _induced(Q2, 0, r1, H), Wt)
    return g1, g2


def _extents(E, dv, d, m):
    if d < 1e-12 * E['c']:
        hpar = np.sqrt(E['b'] * E['c']); hper = hpar
    else:
        phi = np.arctan2(dv[1], dv[0]) - E['tilt']
        hpar = np.hypot(E['c'] * np.cos(phi), E['b'] * np.sin(phi))
        hper = np.hypot(E['c'] * np.sin(phi), E['b'] * np.cos(phi))
    rho = hper * (E['b'] / E['c']) ** m
    return hpar, rho


_T360 = np.arange(360) * (np.pi / 180)


def _outline(E):
    x = E['c'] * np.cos(_T360); y = E['b'] * np.sin(_T360)
    ct, st = np.cos(E['tilt']), np.sin(E['tilt'])
    return np.column_stack([E['s'] + x * ct - y * st, E['z'] + x * st + y * ct])


def _inside(P, E, lim=1.0):
    x = P[:, 0] - E['s']; y = P[:, 1] - E['z']
    ct, st = np.cos(E['tilt']), np.sin(E['tilt'])
    u = x * ct + y * st
    v = -x * st + y * ct
    return (u / E['c']) ** 2 + (v / E['b']) ** 2 < lim


def _can_shield(E1, E2):
    """Step 6 of pairInteraction.m: shielding needs parallel long axes (within
    20 deg, or either outline within 1.1:1 of a circle) and the smaller
    projection wholly inside the larger."""
    round1 = E1['c'] <= 1.1 * E1['b']; round2 = E2['c'] <= 1.1 * E2['b']
    dt = abs(np.mod(E1['tilt'] - E2['tilt'] + np.pi / 2, np.pi) - np.pi / 2)
    if not (round1 or round2 or dt <= 20 * np.pi / 180 + 1e-12):
        return False
    Es, El = (E1, E2) if E1['b'] * E1['c'] <= E2['b'] * E2['c'] else (E2, E1)
    return bool(np.all(_inside(_outline(Es), El, 1 + 1e-9)))


def _pair_geometry(E1, E2, H):
    """Steps 1-4 of pairInteraction.m: effective radii, centre distance and gap."""
    mAsp = 0.27
    dv = (E2['s'] - E1['s'], E2['z'] - E1['z'])
    d = np.hypot(dv[0], dv[1])
    hp1, rho1 = _extents(E1, dv, d, mAsp)
    hp2, rho2 = _extents(E2, dv, d, mAsp)
    circles = (E1['c'] - E1['b'] <= 1e-12 * E1['c']) and (E2['c'] - E2['b'] <= 1e-12 * E2['c'])
    if circles:
        gap = d - E1['c'] - E2['c']
        overlap = gap <= 0
    elif _fast.HAVE_NUMBA:
        overlap, gap = _fast.ellipse_gap(E1['s'], E1['z'], E1['b'], E1['c'], E1['tilt'],
                                         E2['s'], E2['z'], E2['b'], E2['c'], E2['tilt'])
    else:
        P1 = _outline(E1); P2 = _outline(E2)
        overlap = bool(_inside(P1, E2).any() or _inside(P2, E1).any())
        if not overlap:
            dx = P1[:, [0]] - P2[:, 0][None, :]
            dy = P1[:, [1]] - P2[:, 1][None, :]
            gap = np.sqrt(np.min(dx ** 2 + dy ** 2))
    if overlap:
        gap = min(d - hp1 - hp2, -1e-9 * (rho1 + rho2))
        f = rho1 / hp1 if hp1 <= hp2 else rho2 / hp2
        dd = max(0.0, rho1 + rho2 + gap * f)
    else:
        dd = rho1 + rho2 + gap
    return rho1, rho2, dd, gap


def _pair_solve(rho1, rho2, dd, gap, H):
    """Step 5 of pairInteraction.m for arrays of pairs: Kachanov's solution and the
    small-gap correction."""
    rho1 = np.asarray(rho1, float); rho2 = np.asarray(rho2, float)
    dd = np.asarray(dd, float); gap = np.asarray(gap, float); H = np.abs(np.asarray(H, float))
    xq, wq, xf, Wt = _quadrature()
    if _fast.HAVE_NUMBA:
        g1, g2 = _fast.two_penny_batch(rho1, rho2, dd, H, xq, wq, xf, Wt)
    else:
        g = [_two_penny(rho1[i], rho2[i], dd[i], H[i]) for i in range(rho1.size)]
        g1 = np.array([x[0] for x in g]); g2 = np.array([x[1] for x in g])
    kk = np.where(gap > 0, 1 + 0.66 * np.exp(-(np.hypot(np.maximum(gap, 0), H) / np.minimum(rho1, rho2)) / 0.06), 1.0)
    return 1 + (g1 - 1) * kk, 1 + (g2 - 1) * kk


def pair_interaction(E1, E2, H):
    """pairInteraction.m: K amplification of two parallel elliptical cracks.
    E1, E2: dicts with s, z, b, c, tilt. Returns g1, g2, gap, rho1, rho2."""
    rho1, rho2, dd, gap = _pair_geometry(E1, E2, H)
    g1, g2 = _pair_solve([rho1], [rho2], [dd], [gap], [H])
    g1, g2 = float(g1[0]), float(g2[0])
    if (g1 < 1 or g2 < 1) and not _can_shield(E1, E2):
        g1, g2 = max(g1, 1.0), max(g2, 1.0)
    return g1, g2, gap, rho1, rho2


# ---- interaction factor (interactionFactor.m) -----------------------------
_PROF = (0.0535663, 0.0105820, 57.2640, 0.3529836)


def _profile(x, dl):
    p = _PROF
    x = np.maximum(x, 0.03)
    with np.errstate(divide='ignore', invalid='ignore'):
        sInf = np.minimum(np.maximum(p[0] + p[1] * np.log(x), 0.02), 0.6)
        return sInf + (1 - sInf) / (1 + (dl / (p[2] * x ** p[3])) ** 2)


def _find_triu_colmajor(M):
    """[I, J] = find(triu(M)) in MATLAB (column-major) order, 0-based."""
    Mt = np.triu(M)
    J, I = np.nonzero(Mt.T)
    return I, J


def _pair_terms(S, b, c, h, rough):
    n = S['a'].size
    info = dict(pairs=0, rows=np.zeros(0, dtype=int), T=None, dSurf=None)
    if n < 2:
        return info
    r = align_radius(S)
    s, z, y = S['s'], S['z'], S['y']
    D = np.sqrt((s[:, None] - s[None, :]) ** 2 + (z[:, None] - z[None, :]) ** 2 + (y[:, None] - y[None, :]) ** 2)
    rr = r[:, None] + r[None, :]
    near = (D - rr < 4 * rr) & ~np.eye(n, dtype=bool) & ~(rough[:, None] & rough[None, :])
    I, J = _find_triu_colmajor(near)
    m = I.size
    info['pairs'] = m
    if m == 0:
        return info
    tilt = S['tilt'] if 'tilt' in S else np.zeros(n)
    bb = b.copy(); cc = c.copy()
    bb[rough] = h[rough]; cc[rough] = h[rough]
    ii = np.zeros(2 * m, dtype=int); amp = np.zeros(2 * m); dirn = np.zeros(2 * m); x = np.zeros(2 * m)
    R1 = np.zeros(m); R2 = np.zeros(m); DD = np.zeros(m); GP = np.zeros(m); HH = np.zeros(m)
    Es = []
    for q in range(m):
        i = I[q]; j = J[q]
        Ei = dict(s=s[i], z=z[i], b=bb[i], c=cc[i], tilt=tilt[i])
        Ej = dict(s=s[j], z=z[j], b=bb[j], c=cc[j], tilt=tilt[j])
        Es.append((Ei, Ej))
        HH[q] = abs(y[i] - y[j])
        R1[q], R2[q], DD[q], GP[q] = _pair_geometry(Ei, Ej, HH[q])
    G1, G2 = _pair_solve(R1, R2, DD, GP, HH)
    for q in np.nonzero((G1 < 1) | (G2 < 1))[0]:          # step 6: shielding only if allowed
        if not _can_shield(*Es[q]):
            G1[q] = max(G1[q], 1.0); G2[q] = max(G2[q], 1.0)
    e = np.hypot(np.maximum(GP, 0), HH)
    t0 = np.arctan2(z[J] - z[I], s[J] - s[I])
    ii[0::2] = I; amp[0::2] = G1 - 1; dirn[0::2] = t0; x[0::2] = e / R1
    ii[1::2] = J; amp[1::2] = G2 - 1; dirn[1::2] = t0 + np.pi; x[1::2] = e / R2
    rows = np.unique(ii)
    grid = np.arange(0, 356, 5) * (np.pi / 180)
    nMax = np.max(np.bincount(ii))
    th = np.full((rows.size, grid.size + nMax), np.nan)
    T = th.copy()
    for a_, row in enumerate(rows):
        k = ii == row
        ak = amp[k]; dk = dirn[k]; xk = x[k]
        uni = ak <= 0
        t = np.concatenate([grid, dk[~uni]])
        dl = np.abs(np.mod(t[None, :] - dk[:, None] + np.pi, 2 * np.pi) - np.pi) * (180 / np.pi)
        sp = _profile(xk[:, None], dl)
        sp[uni, :] = 1
        th[a_, :t.size] = t
        T[a_, :t.size] = ak @ sp
    info['rows'] = rows
    info['T'] = T
    info['dSurf'] = np.abs(np.mod(th + np.pi / 2 + np.pi, 2 * np.pi) - np.pi) * (180 / np.pi)
    return info


def interaction_factor(S, info=None):
    """interactionFactor.m. Returns gam, info."""
    n = S['a'].size
    b, c, h, w = shape(S)
    rough = ~np.isnan(S['F0']) if 'F0' in S else np.zeros(n, dtype=bool)
    if info is None:
        info = _pair_terms(S, b, c, h, rough)
    F, xs = surface_factor(S['z'] - h, w, h)
    F[rough] = 1
    gam = F.copy()
    if info['rows'].size == 0:
        return gam, info
    k = info['rows']
    tot = info['T'] + (F[k] - 1)[:, None] * _profile(xs[k][:, None], info['dSurf'])
    with np.errstate(all='ignore'):
        mx = np.nanmax(np.where(np.isnan(tot), -np.inf, tot), axis=1)
    gam[k] = np.maximum(1 + mx, 0)
    return gam, info


# ---- link-up (coalesce.m) ---------------------------------------------------
_T180 = np.arange(0, 359, 2) * (np.pi / 180)


def _hull_area(s, z, b, c, tilt):
    x = c[:, None] * np.cos(_T180)[None, :]
    y = b[:, None] * np.sin(_T180)[None, :]
    ct = np.cos(tilt)[:, None]; st = np.sin(tilt)[:, None]
    X = s[:, None] + x * ct - y * st
    Z = z[:, None] + x * st + y * ct
    pts = np.column_stack([X.ravel(), Z.ravel()])
    return ConvexHull(pts).volume


def _components(A):
    n = A.shape[0]
    comp = np.zeros(n, dtype=int)
    cnum = 0
    for s in range(n):
        if comp[s]:
            continue
        cnum += 1
        stack = [s]
        comp[s] = cnum
        while stack:
            v = stack.pop()
            nb = np.nonzero(A[:, v] & (comp == 0))[0]
            comp[nb] = cnum
            stack.extend(nb.tolist())
    return comp


def _interacting(S):
    r = align_radius(S)
    b, c, _, _ = shape(S)
    s, z, y = S['s'], S['z'], S['y']
    phi = np.arctan2(z[:, None] - z[None, :], s[:, None] - s[None, :])
    rho = polar_radius(b[:, None], c[:, None], S['tilt'][:, None], phi)
    H = np.abs(y[:, None] - y[None, :])
    dIn = np.hypot(s[:, None] - s[None, :], z[:, None] - z[None, :])
    grown = S['ext'] > 0
    rr = r[:, None] + r[None, :]
    A = (dIn <= rho + rho.T) & (H <= rr) & ((H <= 1e-9 * rr) | grown[:, None] | grown[None, :])
    np.fill_diagonal(A, False)
    return A


def coalesce(S):
    """coalesce.m: link-up of cracks that touch. Returns S, merged."""
    merged = False
    S = with_shape(S)
    if 'env' not in S:
        S = dict(S); S['env'] = np.zeros_like(S['a'])
    while S['a'].size > 1:
        A = _interacting(S)
        if not A.any():
            return S, merged
        merged = True
        S = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in S.items()}
        comp = _components(A)
        bb, cc, hh, ww = shape(S)
        keep = np.ones(S['a'].size, dtype=bool)
        for g in np.unique(comp):
            m = np.nonzero(comp == g)[0]
            if m.size < 2:
                continue
            rep = m[np.argmax(S['dK'][m])]
            s0 = np.min(S['s'][m] - ww[m]); s1 = np.max(S['s'][m] + ww[m])
            z0 = np.min(S['z'][m] - hh[m]); z1 = np.max(S['z'][m] + hh[m])
            c = (s1 - s0) / 2; h = (z1 - z0) / 2
            wgt = S['a'][m] ** 2
            aHull = np.sqrt(_hull_area(S['s'][m], S['z'][m], bb[m], cc[m], S['tilt'][m]))
            S['s'][rep] = (s0 + s1) / 2
            S['z'][rep] = max((z0 + z1) / 2, 0)
            S['y'][rep] = np.sum(wgt * S['y'][m]) / np.sum(wgt)
            S['a'][rep] = aHull
            S['a0'][rep] = aHull
            S['env'][rep] = 1.07
            S['ar0'][rep] = max(c, h) / min(c, h)
            S['tilt'][rep] = (h > c) * np.pi / 2
            if 'F0' in S:
                S['F0'][rep] = np.nan
            S['ext'][rep] = np.max(S['ext'][m])
            if 'kf' in S:
                S['kf'][rep] = np.max(S['kf'][m])
            if 'sub0' in S:
                S['sub0'][rep] = np.any(S['sub0'][m])
            if 'kt' in S:
                S['kt'][rep] = np.inf       # a linked crack is crack-like
            S['dK'][rep] = np.max(S['dK'][m])
            keep[m[m != rep]] = False
        S = {k: (v[keep] if isinstance(v, np.ndarray) and v.shape == keep.shape else v) for k, v in S.items()}
    return S, merged


# ---- roughness: 2D edge-crack array (edgeCrackArray.m) ---------------------
_ECA_REF = {}


def edge_crack_array(xm, d, n=10):
    """edgeCrackArray.m: shielding psi of parallel edge cracks of unequal depth."""
    if n not in _ECA_REF:
        _ECA_REF[n] = _tip_opening(np.array([0.0]), np.array([1.0]), n)[0]
    xm = np.asarray(xm, dtype=float).ravel(); d = np.asarray(d, dtype=float).ravel()
    return np.minimum(_tip_opening(xm, d, n) / d / _ECA_REF[n], 1)


def _surface_nodes(xm, h0, L):
    grow = 1.3
    pts = np.concatenate([[xm[0] - L], xm, [xm[-1] + L]])
    hh = np.concatenate([[np.nan], h0, [np.nan]])
    C = []
    for k in range(pts.size - 1):
        pa = pts[k]; pb = pts[k + 1]
        sa = hh[k]; sb = hh[k + 1]
        left = []; right = []
        while pb - pa > 1e-12 * L:
            if not np.isnan(sa) and (np.isnan(sb) or sa <= sb):
                s = min(sa, pb - pa)
                if pb - pa - s < 0.5 * s:
                    s = pb - pa
                pa = pa + s; left.append(pa); sa = sa * grow
            else:
                s = min(sb, pb - pa)
                if pb - pa - s < 0.5 * s:
                    s = pb - pa
                pb = pb - s; right.append(pb); sb = sb * grow
        C.append(np.concatenate([[pts[k]], left, right[::-1]]))
    xs = np.unique(np.concatenate(C + [[pts[-1]]]))
    keep = np.concatenate([[True], np.diff(xs) > 1e-12 * L])
    return xs[keep]


def _influence(x, y, b, a):
    nu = 0.3
    con = 1 / (4 * np.pi * (1 - nu))
    cb = np.cos(b); sb = np.sin(b)
    dx = x[:, None] - x[None, :]; dy = y[:, None] - y[None, :]
    cj = cb[None, :]; sj = sb[None, :]; aj = a[None, :]
    Xl = dx * cj + dy * sj
    Yl = -dx * sj + dy * cj
    r1 = (Xl - aj) ** 2 + Yl ** 2
    r2 = (Xl + aj) ** 2 + Yl ** 2
    Fxy = con * (Yl / r1 - Yl / r2)
    Fyy = -con * ((Xl - aj) / r1 - (Xl + aj) / r2)
    Fxyy = con * (((Xl - aj) ** 2 - Yl ** 2) / r1 ** 2 - ((Xl + aj) ** 2 - Yl ** 2) / r2 ** 2)
    Fyyy = 2 * con * Yl * ((Xl - aj) / r1 ** 2 - (Xl + aj) / r2 ** 2)
    sxxS = 2 * Fxy + Yl * Fxyy; sxxN = Fyy + Yl * Fyyy
    syyS = -Yl * Fxyy; syyN = Fyy - Yl * Fyyy
    sxyS = Fyy + Yl * Fyyy; sxyN = -Yl * Fxyy
    cg = cb[:, None] * cj + sb[:, None] * sj
    sg = sb[:, None] * cj - cb[:, None] * sj

    def nrm(sxx, syy, sxy):
        return sxx * sg ** 2 - 2 * sxy * sg * cg + syy * cg ** 2

    def shr(sxx, syy, sxy):
        return -(sxx - syy) * sg * cg + sxy * (cg ** 2 - sg ** 2)
    return np.block([[shr(sxxS, syyS, sxyS), shr(sxxN, syyN, sxyN)],
                     [nrm(sxxS, syyS, sxyS), nrm(sxxN, syyN, sxyN)]])


def _tip_opening(xm, d, n):
    m = xm.size
    xs = _surface_nodes(xm, d / n, 30 * np.max(d))
    X = [(xs[:-1] + xs[1:]) / 2]
    Y = [np.zeros(xs.size - 1)]
    B = [np.zeros(xs.size - 1)]
    A = [np.diff(xs) / 2]
    t = (np.arange(1, n + 1) - 0.5) / n
    for i in range(m):
        X.append(xm[i] * np.ones(n))
        Y.append(-d[i] * (1 - t))
        B.append((np.pi / 2) * np.ones(n))
        A.append(d[i] / (2 * n) * np.ones(n))
    ns = X[0].size
    x = np.concatenate(X); y = np.concatenate(Y); b = np.concatenate(B); a = np.concatenate(A)
    N = x.size
    bn = np.zeros(N)
    bn[ns:] = -1
    M = _influence(x, y, b, a)
    Dsol = np.linalg.solve(M, np.concatenate([np.zeros(N), bn]))
    Dn = Dsol[N:]
    return np.abs(Dn[ns + np.arange(m) * n])
