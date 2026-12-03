"""Material constants and the R-curve build-up length (material.m).

Predefined materials (Macallister, Deillon & Becker, Mater. Des. 266 (2026)
116162, Table 2; Macallister & Becker, Acta Mater. 237 (2022) 118189, Table 1):

    'Ti64-AB'      PBF-LB Ti-6Al-4V, as-built
    'Ti64-AN'      PBF-LB Ti-6Al-4V, annealed
    'AlSi10Mg-AB'  PBF-LB AlSi10Mg, as-built

Fields (MPa, MPa m^0.5, m/cycle): C1, p, m (NASGRO), alpha (Newman
constraint), dKth_lc, dKth_eff, dSigma_e (defect-free strength, range), KIC,
sigma0 (cyclic yield), dKth_cov (scatter of dKth_lc, see extras), lRcurve,
sealed (internal-crack growth constants, see extras), Rref (load ratio at which
dKth_lc was measured, 0.1; at another R the model uses dKth_lc U(Rref)/U(R) with
Newman's closure ratio U; dSigma_e is not converted between load ratios).

R-curve build-up length
-----------------------
The threshold builds up as dKth = dKth,eff + (dKth,lc - dKth,eff)(1 - exp(-sqrt(Da/l))).
l is the largest single uncertainty of the model, so it is an explicit
parameter that can be bracketed:

    lRcurve = 0.45          a length in mm
    lRcurve = 'measured'    fitted to measured cyclic R-curves of long through-cracks
                            (an upper bracket, set by hand):
                              AlSi10Mg 0.15 mm  Roveda et al., Int. J. Fatigue 175 (2023) 107808
                              Ti-6Al-4V 0.45 mm Patriarca et al., Adv. Eng. Mater. 26 (2024) 2400447
                                                (the two published points allow 0.26-1.2 mm)
    lRcurve = 'el_haddad'   difference of the El Haddad lengths of dKth,lc and dKth,eff
                            (Y = 0.65); None means the same (MATLAB's []). This is
                            the default: 15 / 86 / 76.5 um for Ti64-AB / AlSi10Mg-AB (ΔKth,lc 2.2) /
                            Ti64-AN

`rcurve_lengths(mat)` lists the bracket, `with_rcurve(mat, l)` returns a copy.
See docs/MODEL.md, "R-curve length", for the fits and the caveat on long
through-cracks.
"""
import numpy as np
from . import mechanics as I

# measured build-up lengths (mm): value, and the range the source allows
MEASURED_RCURVE = {
    'Ti64-AB': dict(value=0.45, low=0.26, high=1.2, source='Patriarca et al. (2024)'),
    'Ti64-AN': dict(value=0.45, low=0.26, high=1.2, source='Patriarca et al. (2024)'),
    'AlSi10Mg-AB': dict(value=0.15, low=0.15, high=0.15, source='Roveda et al. (2023)'),
}


def _base(name, C1, p, m, alpha, dKlc, dKeff, dSe, KIC, s0):
    return dict(name=name, C1=C1, p=p, m=m, alpha=alpha, dKth_lc=dKlc, dKth_eff=dKeff,
                dSigma_e=dSe, KIC=KIC, sigma0=s0, dKth_cov=0.0, lRcurve=None,
                sealed=None, Rref=0.1)


def material(name, **overrides):
    """flpm.material(name, field=value, ...). lRcurve: mm, 'measured' or 'el_haddad' (None)."""
    key = name.replace('_', '-').lower()
    if key in ('ti64-ab', 'ti64-af', 'ti-6al-4v'):
        mat = _base('Ti64-AB', 1.61e-10, 0.35, 2.77, 2.73, 2.70, 1.80, 450, 50.0, 1100)
    elif key == 'ti64-an':
        mat = _base('Ti64-AN', 1.87e-11, 0.35, 2.94, 1.11, 5.6, 2.7, 487, 50.0, 900)
    elif key in ('alsi10mg-ab', 'alsi10mg', 'al-10si-mg'):
        # dKth_lc 2.2 at R 0.1 (was 1.26, Mater Des 2026 Table 2): fitted to the near-limit
        # literature KT points of Romano et al. (2018) and the Beretta & Romano (2017)
        # compilation, consistent with Romano's measured long-crack threshold (3 Dec 2026)
        mat = _base('AlSi10Mg-AB', 12.7e-9, 0.48, 1.30, 3.53, 2.2, 1.03, 182, 37.4, 304)
    else:
        raise ValueError('flpm:material:unknown: Unknown material "%s".' % name)
    for k, v in overrides.items():
        if k not in mat:
            raise ValueError('flpm:material:field: Unknown material field "%s".' % k)
        mat[k] = v
    mat['lRcurve'] = _resolve(mat, mat['lRcurve'])
    return mat


def _resolve(mat, l):
    """A length in mm, or None for the El Haddad rule."""
    if isinstance(l, str):
        key = l.lower().replace('-', '_').replace(' ', '_')
        if key == 'measured':
            if mat['name'] not in MEASURED_RCURVE:
                raise ValueError('flpm:material:lRcurve: No measured R-curve length for %s.' % mat['name'])
            return MEASURED_RCURVE[mat['name']]['value']
        if key in ('el_haddad', 'elhaddad', 'eh'):
            return None
        raise ValueError("flpm:material:lRcurve: lRcurve must be a length (mm), 'measured' or 'el_haddad'.")
    if l is None or np.size(l) == 0:
        return None
    l = float(l)
    if not (np.isfinite(l) and l > 0):
        raise ValueError('flpm:material:lRcurve: lRcurve must be a positive length (mm).')
    return l


def with_rcurve(mat, l):
    """Copy of mat with the build-up length l (mm, 'measured' or 'el_haddad')."""
    m = dict(mat)
    m['lRcurve'] = _resolve(m, l)
    return m


def el_haddad_length(mat):
    """Difference of the El Haddad lengths of dKth,lc and dKth,eff (Y = 0.65), mm."""
    k = I.constants()
    a0 = (1 / np.pi) * (mat['dKth_lc'] / (k['Ysurface'] * mat['dSigma_e'])) ** 2
    a0e = (1 / np.pi) * (mat['dKth_eff'] / (k['Ysurface'] * mat['dSigma_e'])) ** 2
    return (a0 - a0e) * 1e3


def rcurve_lengths(mat, **extra):
    """The bracket of build-up lengths (mm) for a material: El Haddad, measured
    (value and the range its source allows) and any extra named lengths, e.g.
    rcurve_lengths(mat, kt_fit=0.030)."""
    out = dict(el_haddad=el_haddad_length(mat))
    m = MEASURED_RCURVE.get(mat['name'])
    if m is not None:
        out.update(measured=m['value'], measured_low=m['low'], measured_high=m['high'])
    out.update({k: float(v) for k, v in extra.items()})
    return out


def rcurve_length(mat):
    """Build-up length used by the growth model (m)."""
    l = mat.get('lRcurve')
    if isinstance(l, str):
        l = _resolve(mat, l)
    if l is not None and np.size(l) > 0:
        return float(l) * 1e-3
    return el_haddad_length(mat) * 1e-3
