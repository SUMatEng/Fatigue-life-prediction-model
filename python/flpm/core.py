"""Material, options, defect sets, body, crack growth and strength solver.

Port of material.m, options.m, defectSet.m, body.m, prepareState.m,
fatigueLife.m and fatigueStrength.m.
"""
import numpy as np
from functools import partial
from . import internal as I


# ---- material.m ------------------------------------------------------------
def _base(name, C1, p, m, alpha, dKlc, dKeff, dSe, KIC, s0, lR):
    return dict(name=name, C1=C1, p=p, m=m, alpha=alpha, dKth_lc=dKlc, dKth_eff=dKeff,
                dSigma_e=dSe, KIC=KIC, sigma0=s0, dKth_cov=0.0, lRcurve=lR, sealed=None)


def material(name, **overrides):
    """flpm.material(name, field=value, ...). lRcurve in mm (None = El Haddad rule)."""
    key = name.replace('_', '-').lower()
    if key in ('ti64-ab', 'ti64-af', 'ti-6al-4v'):
        mat = _base('Ti64-AB', 1.61e-10, 0.35, 2.77, 2.73, 2.70, 1.80, 450, 50.0, 1100, 0.45)
    elif key == 'ti64-an':
        mat = _base('Ti64-AN', 1.87e-11, 0.35, 2.94, 1.11, 5.6, 2.7, 487, 50.0, 900, 0.45)
    elif key in ('alsi10mg-ab', 'alsi10mg', 'al-10si-mg'):
        mat = _base('AlSi10Mg-AB', 12.7e-9, 0.48, 1.30, 3.53, 1.26, 1.03, 182, 37.4, 304, 0.15)
    else:
        raise ValueError('flpm:material:unknown: Unknown material "%s".' % name)
    for k, v in overrides.items():
        if k not in mat:
            raise ValueError('flpm:material:field: Unknown material field "%s".' % k)
        mat[k] = v
    return mat


# ---- options.m ---------------------------------------------------------------
def options(LoadRatio=0.1, TargetLife=1e7, Eta=0.005, MaxStep=1e4, MinStep=1, StressTol=0.05,
            RecordHistory=False, ResidualStress=None, Body=None):
    """flpm.options(...). ResidualStress: callable depth(mm) -> MPa; Body: body(...)."""
    if not (LoadRatio < 1):
        raise ValueError('LoadRatio must be < 1')
    return dict(LoadRatio=LoadRatio, TargetLife=TargetLife, Eta=Eta, MaxStep=MaxStep,
                MinStep=MinStep, StressTol=StressTol, RecordHistory=bool(RecordHistory),
                ResidualStress=ResidualStress, Body=Body, MaxLife=1.02 * TargetLife)


# ---- defectSet.m ---------------------------------------------------------------
def _col(v, n):
    return (np.asarray(v, dtype=float).ravel() * np.ones(n)).astype(float)


def defect_set(size, depth, position, Axial=None, Aspect=None, Tilt=None, Shielding=None,
               Release=None, KFactor=None, Population=None):
    size = np.atleast_1d(np.asarray(size, dtype=float)).ravel()
    n = size.size
    v = [size, _col(depth, n), _col(position, n)]
    keep = ~np.any(np.isnan(np.column_stack(v)), axis=1)
    if Axial is not None:
        keep &= ~np.isnan(_col(Axial, n))
    out = dict(size=v[0][keep], depth=v[1][keep], position=v[2][keep])
    if Axial is not None:
        out['axial'] = _col(Axial, n)[keep]
    if Aspect is not None:
        out['aspect'] = _col(Aspect, n)[keep]
    if Tilt is not None:
        out['tilt'] = _col(Tilt, n)[keep]
    if Shielding is not None:
        out['shielding'] = _col(Shielding, n)[keep]
        rel = np.full(n, np.inf) if Release is None else _col(Release, n)
        out['release'] = rel[keep]
    if KFactor is not None:
        out['kfactor'] = _col(KFactor, n)[keep]
    if Population is not None:
        out['population'] = _col(Population, n)[keep]
    return out


# ---- body.m --------------------------------------------------------------------
def body(type='halfSpace', Diameter=None, GaugeLength=0, Loading='axial', StressField=None):
    B = dict(type=type, gaugeLength=GaugeLength, loading=Loading, diameter=np.inf,
             sectionArea=np.inf, surfaceLength=None)
    if type == 'halfSpace':
        if Loading != 'axial':
            raise ValueError('flpm:body:loading')
        B['stressField'] = None
        B['fromCartesian'] = _from_half_space
    elif type == 'roundBar':
        D = Diameter
        if D is None or not np.isfinite(D) or D <= 0:
            raise ValueError('flpm:body:diameter: A round bar needs a positive Diameter (mm).')
        R = D / 2
        B['diameter'] = D
        B['sectionArea'] = np.pi * R ** 2
        B['surfaceLength'] = np.pi * D
        if Loading == 'axial':
            B['stressField'] = None
        elif Loading == 'bending':
            B['stressField'] = partial(_bending_field, R)
        elif Loading == 'rotatingBending':
            B['stressField'] = partial(_rotating_field, R)
        else:
            raise ValueError('Loading must be axial, bending or rotatingBending')
        B['fromCartesian'] = partial(_from_cyl, R=R)
        B['toCartesian'] = partial(_to_cyl, R=R)
    else:
        raise ValueError('type must be halfSpace or roundBar')
    if StressField is not None:
        B['stressField'] = StressField
        B['loading'] = 'custom'
    return B


def _bending_field(R, dep, pos, ax):
    return (1 - dep / R) * np.cos(pos / R)


def _rotating_field(R, dep, pos, ax):
    return (1 - dep / R) + 0 * pos


def _from_half_space(x, y, z, a, **kw):
    return defect_set(a, y, x, Axial=z, **kw)


def _from_cyl(x, y, z, a, R, **kw):
    x = np.asarray(x, float).ravel(); y = np.asarray(y, float).ravel()
    rho = np.hypot(x, y)
    if np.any(rho > R * 1.02):
        raise ValueError('flpm:body:outside: Defect centres lie outside the bar.')
    return defect_set(np.asarray(a, float).ravel(), np.maximum(R - rho, 0), R * np.arctan2(y, x),
                      Axial=np.asarray(z, float).ravel(), **kw)


def _to_cyl(dep, pos, ax, R):
    rho = R - dep
    return rho * np.cos(pos / R), rho * np.sin(pos / R), ax + 0 * rho


# ---- prepareState.m --------------------------------------------------------------
def prepare_state(defects):
    n = np.size(defects['size'])
    for f in ('size', 'depth', 'position'):
        if f not in defects or np.size(defects[f]) != n:
            raise ValueError('flpm:defects:field: Defect field "%s" missing or of the wrong length.' % f)
    if n == 0:
        raise ValueError('flpm:defects:empty: The defect set is empty.')
    sz = np.asarray(defects['size'], float).ravel()
    if np.any(~np.isfinite(sz)) or np.any(sz <= 0):
        raise ValueError('flpm:defects:size: Defect sizes must be positive and finite.')
    dep = np.asarray(defects['depth'], float).ravel()
    if np.any(~np.isfinite(dep)) or np.any(dep < 0):
        raise ValueError('flpm:defects:depth: Defect depths must be finite and >= 0.')
    S = {}
    S['a'] = sz / 1000
    S['z'] = dep / 1000
    S['s'] = np.asarray(defects['position'], float).ravel() / 1000
    ax = defects.get('axial')
    S['y'] = _col(ax, n) / 1000 if ax is not None and np.size(ax) > 0 else np.zeros(n)
    S['ar0'] = np.ones(n)
    S['a0'] = S['a'].copy()
    S['tilt'] = np.zeros(n)
    asp = defects.get('aspect')
    if asp is not None and np.size(asp) > 0:
        ar = _col(asp, n)
        if np.any(~np.isfinite(ar)) or np.any(ar <= 0):
            raise ValueError('flpm:defects:aspect: Aspect ratios must be positive and finite.')
        S['ar0'] = np.maximum(ar, 1 / ar)
    tl = defects.get('tilt')
    if tl is not None and np.size(tl) > 0:
        S['tilt'] = _col(tl, n) * np.pi / 180
    S['F0'] = np.full(n, np.nan)
    S['lam'] = np.full(n, np.inf)
    sh = defects.get('shielding')
    if sh is not None and np.size(sh) > 0:
        S['F0'] = _col(sh, n)
        rel = defects.get('release')
        if rel is not None and np.size(rel) > 0:
            S['lam'] = _col(rel, n) / 1000
    S['kf'] = np.ones(n)
    kf = defects.get('kfactor')
    if kf is not None and np.size(kf) > 0:
        kf = _col(kf, n)
        if np.any(~np.isfinite(kf)) or np.any(kf <= 0):
            raise ValueError('flpm:defects:kfactor: K factors must be positive and finite.')
        S['kf'] = kf
    S['d0'] = S['a0'] / np.sqrt(np.pi * S['ar0'])
    S['env'] = np.zeros(n)
    S['ext'] = np.zeros(n)
    S['id'] = np.arange(1, n + 1)
    S['dK'] = np.zeros(n)
    return S


# ---- fatigueLife.m -----------------------------------------------------------------
def _life_constants(mat, opts):
    k = I.constants()
    c = dict(R=opts['LoadRatio'], alpha=mat['alpha'], res=opts.get('ResidualStress'),
             field=None, sectionArea=np.inf, D=np.inf)
    c['U'] = float(I.newman_u(c['R'], mat['alpha']))
    Bd = opts.get('Body')
    if Bd:
        c['field'] = Bd['stressField']
        c['sectionArea'] = Bd['sectionArea'] * 1e-6
        c['D'] = Bd['diameter'] * 1e-3
    c['l'] = rcurve_length(mat)
    c['rpFactor'] = k['rpFactor']
    c['proximity'] = k['proximity']
    return c


def rcurve_length(mat):
    """Build-up length (m): mat['lRcurve'] (mm) or the El Haddad difference."""
    k = I.constants()
    if mat.get('lRcurve') is not None and np.size(mat['lRcurve']) > 0:
        return float(mat['lRcurve']) * 1e-3
    a0 = (1 / np.pi) * (mat['dKth_lc'] / (k['Ysurface'] * mat['dSigma_e'])) ** 2
    a0e = (1 / np.pi) * (mat['dKth_eff'] / (k['Ysurface'] * mat['dSigma_e'])) ** 2
    return a0 - a0e


def _front_advance(S):
    b = I.shape(S)[0]
    return b - S['a0'] / np.sqrt(np.pi * S['ar0'])


def _local(S, c, s):
    n = S['a'].size
    if c['res'] is None:
        return np.ones(n) / (1 - c['R']), c['U'] * np.ones(n), np.ones(n, dtype=bool)
    s = np.maximum(s, 1e-9)
    smax = s / (1 - c['R'])
    sr = np.asarray(c['res'](S['z'] * 1e3), float).ravel() * np.ones(n)
    isOpen = smax + sr > 0
    kmax = np.maximum(smax + sr, 0) / s
    Rl = (smax * c['R'] + sr) / np.maximum(smax + sr, I._EPS)
    U = I.newman_u(np.minimum(Rl, 0.99), c['alpha'])
    return kmax, U, isOpen


def _growth_rates(S, Y, A, s, c, mat):
    dK = s * Y * np.sqrt(np.pi * A)
    kmax, U, isOpen = _local(S, c, s)
    rp = c['rpFactor'] * (dK * kmax / mat['sigma0']) ** 2
    dKg = s * Y * np.sqrt(np.pi * (A + rp))
    decay = np.exp(-np.sqrt(np.maximum(S['ext'], 0) / c['l']))
    C1, dKe, dKl, noCl = I.growth_parameters(S, mat)
    U = U * np.ones(S['a'].size)
    U[noCl] = 1
    dKth = dKe + (dKl - dKe) * (1 - decay)
    F1 = 1 - (1 - U ** mat['m']) * (1 - decay)
    F2 = 1 - (1 - U) * (1 - decay)
    active = (F2 * dK >= dKe) & isOpen
    rate = np.zeros(S['a'].size)
    g = active & (dKg > dKth)
    rate[g] = C1[g] * F1[g] * dKg[g] ** (mat['m'] - mat['p']) * (dKg[g] - dKth[g]) ** mat['p']
    return rate, active


def _step_size(S, rate, cls, c, opts):
    eta = opts['Eta']
    g = rate > 0
    adv = eta * S['a']
    dq = 0.02
    q = np.sqrt(np.maximum(S['ext'], 0) / c['l'])
    building = q < 5
    adv = adv.copy()
    adv[building] = np.minimum(adv[building], np.sqrt(np.pi) * (2 * q[building] * dq + dq ** 2) * c['l'])
    dN = np.min(adv[g] / rate[g])
    r = S['a'] / np.sqrt(np.pi)
    vr = rate / np.sqrt(np.pi)
    small = 0.01 * eta * r
    n = S['a'].size
    b, cc, h, _ = I.shape(S)
    if n > 1:
        s, z, y = S['s'], S['z'], S['y']
        rho = I.polar_radius(b[:, None], cc[:, None], S['tilt'][:, None],
                             np.arctan2(z[:, None] - z[None, :], s[:, None] - s[None, :]))
        gap = np.hypot(s[:, None] - s[None, :], z[:, None] - z[None, :]) - rho - rho.T
        ra = I.align_radius(S)
        aligned = np.abs(y[:, None] - y[None, :]) <= ra[:, None] + ra[None, :]
        v = vr[:, None] + vr[None, :]
        allow = 0.5 * gap + np.minimum(small[:, None], small[None, :])
        mask = (v > 0) & ~np.eye(n, dtype=bool) & (gap > 0) & aligned
        if mask.any():
            dN = min(dN, np.min(allow[mask] / v[mask]))
    for j in np.nonzero(g & (cls < 2))[0]:
        dN = min(dN, (0.5 * max(S['z'][j] - h[j], 0) + small[j]) / vr[j])
    return min(max(dN, opts['MinStep']), opts['MaxStep'])


def _frame(S, N, gam):
    b, c, _, _ = I.shape(S)
    return dict(N=N, size=S['a'] * 1e3, depth=S['z'] * 1e3, position=S['s'] * 1e3,
                axial=S['y'] * 1e3, id=S['id'].copy(), dK=S['dK'].copy(), gamma=gam,
                aspect=c / b, tilt=S['tilt'] * 180 / np.pi)


def fatigue_life(stress_range, defects, mat, opts=None):
    """flpm.fatigueLife: cycles to failure from a set of interacting defects."""
    if opts is None:
        opts = options()
    s = stress_range
    if not (np.isscalar(s) and np.isfinite(s) and s > 0):
        raise ValueError('flpm:fatigueLife:stress: Stress range must be a positive scalar.')
    S = prepare_state(defects)
    c = _life_constants(mat, opts)

    def field(S_):
        return I.local_stress(S_, c['field'])

    Y0, A0, _, _ = I.stress_intensity(S, c['D'])
    S['dK'] = s * field(S) * Y0 * np.sqrt(np.pi * A0)
    N = 0.0
    nSteps = 0
    gRef = None
    rec = opts['RecordHistory']
    hist = []
    frames = []
    lastA = None; lastId = None
    Nc = 0.0
    while True:
        nSteps += 1
        S, _ = I.coalesce(S)
        Y, A, cls, _ = I.stress_intensity(S, c['D'])
        if (gRef is None or not np.array_equal(gRef['id'], S['id'])
                or np.any(np.abs(S['a'] - gRef['a']) > gRef['tol'])):
            _, pairs = I.interaction_factor(S)
            gRef = dict(id=S['id'].copy(), a=S['a'].copy(), pairs=pairs, tol=2 * opts['Eta'] * S['a'])
        gam, _ = I.interaction_factor(S, gRef['pairs'])
        Y = Y * gam
        sv = s * field(S)
        S['dK'] = sv * Y * np.sqrt(np.pi * A)
        if rec and (lastId is None or not np.array_equal(lastId, S['id']) or np.any(S['a'] > 1.02 * lastA)):
            frames.append(_frame(S, Nc, gam))
            lastA = S['a'].copy(); lastId = S['id'].copy()
        kmax = _local(S, c, sv)[0]
        if np.max(S['dK'] / np.maximum(gam, 1) * kmax) >= mat['KIC']:
            status = 'Kc'
            break
        if np.isfinite(c['sectionArea']):
            lig = 1 - np.max(A ** 2) / c['sectionArea']
            if lig <= 0 or s / (1 - c['R']) / lig >= mat['sigma0']:
                status = 'netSection'
                break
        rate, active = _growth_rates(S, Y, A, sv, c, mat)
        if nSteps == 1 and not active.any():
            status = 'noGrowth'; N = np.inf
            break
        if not np.any(rate > 0):
            status = 'arrest'; N = np.inf
            break
        if N > opts['MaxLife']:
            status = 'runout'; N = np.inf
            break
        dN = _step_size(S, rate, cls, c, opts)
        # Heun predictor-corrector
        T = dict(S)
        T['a'] = S['a'] + rate * dN
        T['ext'] = S['ext'] + _front_advance(T) - _front_advance(S)
        YT, AT, _, _ = I.stress_intensity(T, c['D'])
        YT = YT * I.interaction_factor(T, gRef['pairs'])[0]
        rateT = _growth_rates(T, YT, AT, s * field(T), c, mat)[0]
        rate = 0.5 * (rate + rateT * (rate > 0))
        e0 = _front_advance(S)
        S['a'] = S['a'] + rate * dN
        S['ext'] = S['ext'] + _front_advance(S) - e0
        N = N + dN
        Nc = N
        if rec:
            hist.append((N, np.max(S['a']) * 1e3, S['a'].size))
    k = int(np.argmax(S['dK']))
    b_end, c_end, _, _ = I.shape(S)
    out = dict(N=N, status=status, killer=int(S['id'][k]), nSteps=nSteps,
               final=dict(size=S['a'] * 1e3, depth=S['z'] * 1e3, position=S['s'] * 1e3,
                          axial=S['y'] * 1e3, extension=S['ext'] * 1e3, id=S['id'].copy(),
                          aspect=c_end / b_end, tilt=S['tilt'] * 180 / np.pi))
    if rec:
        h = np.array(hist).reshape(-1, 3)
        h = h[h[:, 0] > 0]
        out['history'] = dict(N=h[:, 0], aMax=h[:, 1], nDefects=h[:, 2])
        gEnd, _ = I.interaction_factor(S)
        fEnd = _frame(S, N, gEnd)
        fEnd['N'] = Nc
        frames.append(fEnd)
        out['frames'] = frames
        out['stress'] = s
    return out


# ---- fatigueStrength.m -----------------------------------------------------------
def _growth_onset(defects, mat, opts):
    S = prepare_state(defects)
    D = np.inf; fld = None
    Bd = opts.get('Body')
    if Bd:
        D = Bd['diameter'] * 1e-3
        fld = Bd['stressField']
    Y, A, _, _ = I.stress_intensity(S, D)
    S['dK'] = Y * np.sqrt(np.pi * A)
    S, _ = I.coalesce(S)
    Y, A, _, _ = I.stress_intensity(S, D)
    Y = Y * I.interaction_factor(S)[0]
    _, dKe, _, _ = I.growth_parameters(S, mat)
    f = I.local_stress(S, fld)
    with np.errstate(divide='ignore'):
        s = np.min(dKe / (f * Y * np.sqrt(np.pi * A))) * (1 + 1e-9)
    if not np.isfinite(s):
        raise ValueError('flpm:fatigueStrength:noStress: No defect lies in a tensile part of the stress field.')
    return s


def _pack(s, ok, out, onset, nEval):
    return dict(stress=s, converged=ok, N=out['N'], killer=out['killer'], status=out['status'],
                onset=onset, nEval=nEval, onsetLimited=False, stepInSN=False)


def fatigue_strength(defects, mat, opts=None):
    """flpm.fatigueStrength: stress range giving failure at the target life."""
    if opts is None:
        opts = options()
    Nt = opts['TargetLife']
    cnt = [0]

    def G(s):
        out = fatigue_life(s, defects, mat, opts)
        cnt[0] += 1
        with np.errstate(divide='ignore'):
            g = np.log(out['N']) - np.log(Nt)
        return g, out

    onset = _growth_onset(defects, mat, opts)
    lo = onset
    gLo, outLo = G(lo)
    if gLo < 0:
        res = _pack(lo, True, outLo, onset, cnt[0])
        res['onsetLimited'] = True
        return res
    hi = max(1.2 * lo, lo + 1)
    gHi, outHi = G(hi)
    k = 0
    while gHi > 0:
        lo = hi; gLo = gHi
        hi = 1.5 * hi
        gHi, outHi = G(hi)
        k += 1
        if k > 40:
            return _pack(np.nan, False, outHi, onset, cnt[0])
    useSecant = True
    while hi - lo > opts['StressTol']:
        if useSecant and np.isfinite(gLo):
            x = np.exp(np.log(lo) + (np.log(hi) - np.log(lo)) * gLo / (gLo - gHi))
            if not (lo < x < hi) or min(x - lo, hi - x) < 0.01 * (hi - lo):
                x = 0.5 * (lo + hi)
        else:
            x = 0.5 * (lo + hi)
        useSecant = not useSecant
        gx, outx = G(x)
        if gx > 0:
            lo = x; gLo = gx
        else:
            hi = x; gHi = gx; outHi = outx
        if np.isfinite(gx) and abs(gx) < 1e-4:
            return _pack(x, True, outx, onset, cnt[0])
    res = _pack(hi, True, outHi, onset, cnt[0])
    res['stepInSN'] = bool(abs(gHi) > np.log(1.02))
    return res
