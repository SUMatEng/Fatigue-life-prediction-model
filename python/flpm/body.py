"""Specimen body: half-space or round bar, its stress field and coordinates (body.m)."""
import numpy as np
from functools import partial
from .model import defect_set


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


