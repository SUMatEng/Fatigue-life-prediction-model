"""Defect descriptors tied to the fatigue limit (Paper 2).

severity(size, depth, material)
    Strength of a bar with this one defect divided by the defect-free strength
    dSigma_e: the descriptor that collapses pore populations across scans best
    (project decision, Nov 2026). The raw ratio g can exceed 1 for very small
    defects (the defect is then not the weakest link); the default blends it
    into the defect-free limit, s = (1 + g^-p)^(-1/p) with p = 4 (decision of
    1 Dec 2026). blend=None returns g.

b1(P)
    The B1 limit (1 % quantile) of a fatigue_limit result, amplitude in MPa.
"""
import numpy as np
from .materials import material as _material
from .model import defect_set, fatigue_strength, options
from .prediction import arrest_map


def severity(size, depth=None, mat='Ti64-AN', blend=4.0, Options=None, Map=None, Fast=False):
    """size: sqrt(area) (mm), scalar or array; depth: centre depth (mm), default deep inside
    (10 x size). Fast=True interpolates an arrest map (give Map= to reuse one)."""
    m = _material(mat) if isinstance(mat, str) else mat
    a = np.atleast_1d(np.asarray(size, float)).ravel()
    z = 10 * a if depth is None else np.atleast_1d(np.asarray(depth, float)).ravel() * np.ones(a.size)
    o = Options if Options is not None else options()
    if Fast:
        M = Map if Map is not None else arrest_map(m, o, SizeRange=(0.9 * a.min(), 1.1 * a.max()))
        s = np.array([float(M.eval(ai, zi)) for ai, zi in zip(a, z)])
    else:
        s = np.array([fatigue_strength(defect_set(ai, zi, 0), m, o)['stress'] for ai, zi in zip(a, z)])
    g = s / m['dSigma_e']
    out = g if blend is None else (1 + g ** (-blend)) ** (-1 / blend)
    return out if out.size > 1 else float(out[0])


def b1(P):
    """B1 fatigue limit (1 % quantile), stress amplitude (MPa), of a fatigue_limit result."""
    return P['B1']['amplitude']
