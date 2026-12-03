"""Equivalence with the MATLAB code: strengths and lives from +flpm (commit 0f93590)
run unchanged in GNU Octave 8.4, for synthetic defect sets covering every branch of
the model (materials, surface and near-surface pores, pairs, stacked pores, aspect and
tilt, K factor and its decay, ligament break-through, valleys with shielding release,
a round bar, El Haddad and measured lengths, load ratios -1, 0 and 0.5, Rref, residual stress).
The reference numbers are in tests/reference/octave_0f93590.json."""
import json
import os
import numpy as np
import pytest
import flpm

REF = json.load(open(os.path.join(os.path.dirname(__file__), 'reference', 'octave_0f93590.json')))
RTOL = 1e-7
# two equal coplanar pores: both reach Kc together, the killer is decided by round-off
TIES = {'AN_pair_gap05': (1, 2)}


def _cases():
    a = 0.06; r = a / np.sqrt(np.pi); d = 0.04
    C = {}
    for name in ('Ti64-AB', 'Ti64-AN', 'AlSi10Mg-AB'):
        C[name + '_internal'] = (name, flpm.defect_set(0.05, 1, 0), {})
        C[name + '_surface'] = (name, flpm.defect_set(0.05, 0.02, 0), {})
        C[name + '_nearsurf'] = (name, flpm.defect_set(0.05, 0.04, 0), {})
    C['AN_pair_gap05'] = ('Ti64-AN', flpm.defect_set([a, a], 1, [0, 2.5 * r]), {})
    C['AN_stacked'] = ('Ti64-AN', flpm.defect_set([a, a], 1, [0, 0.5 * r], Axial=[0, r]), {})
    C['AN_aspect_tilt'] = ('Ti64-AN', flpm.defect_set([0.05, 0.04, 0.06], [0.05, 0.08, 0.2], [0, 0.07, 0.1],
                                                      Axial=[0, 0.01, 0.03], Aspect=[1, 2, 1.5], Tilt=[0, 30, 80]), {})
    C['AN_kfactor'] = ('Ti64-AN', flpm.defect_set(0.06, 0.5, 0, KFactor=1.1), {})
    C['AN_valley_release'] = ('Ti64-AN', flpm.defect_set(d * np.sqrt(np.pi * 10), 0, 0, Aspect=10, Shielding=0.8,
                                                         Release=0.05), {})
    C['AN_valley_pore'] = ('Ti64-AN', flpm.defect_set([0.04 * np.sqrt(np.pi * 10), 0.05], [0, 0.09], 0,
                                                      Aspect=[10, 1], Shielding=[0.9, np.nan]), {})
    C['AN_roundbar'] = ('Ti64-AN', flpm.defect_set([0.08, 0.05, 0.06], [0.12, 0.6, 1.2], [0, 2, 5], Axial=[1, 2.5, 4]),
                        dict(Body=flpm.body('roundBar', Diameter=3, GaugeLength=5)))
    C['AN_elhaddad'] = (('Ti64-AN', 'el_haddad'), flpm.defect_set(0.06, 1, 0), {})
    C['AN_measured'] = (('Ti64-AN', 0.45), flpm.defect_set(0.06, 1, 0), {})
    C['AN_kf125'] = ('Ti64-AN', flpm.defect_set(0.06, 0.5, 0, KFactor=1.25), {})
    C['AN_breakthrough'] = ('Ti64-AN', flpm.defect_set(a, 1.1 * r, 0), {})
    C['AN_breakthrough_irregular'] = ('Ti64-AN', flpm.defect_set(a, 1.1 * r, 0, KFactor=1.2), {})
    C['AB_pair_one_subsurface'] = ('Ti64-AB', flpm.defect_set([a, a], [1.2 * r, 0.5 * r], [0, 2.2 * r]), {})
    C['AN_R-1'] = ('Ti64-AN', flpm.defect_set(0.06, 1, 0), dict(LoadRatio=-1))
    C['AN_R0'] = ('Ti64-AN', flpm.defect_set(0.06, 1, 0), dict(LoadRatio=0))
    C['AN_R05'] = ('Ti64-AN', flpm.defect_set(0.06, 1, 0), dict(LoadRatio=0.5))
    C['Al_surface_R-1'] = ('AlSi10Mg-AB', flpm.defect_set(0.1, 0.02, 0), dict(LoadRatio=-1))
    C['Al_Rref-1_R-1'] = (('AlSi10Mg-AB', None, -1), flpm.defect_set(0.5, 3, 0), dict(LoadRatio=-1))
    C['AN_pair_R-1'] = ('Ti64-AN', flpm.defect_set([a, a], [1.2 * r, 0.5 * r], [0, 2.2 * r]), dict(LoadRatio=-1))
    C['AN_residual_R-1'] = ('Ti64-AN', flpm.defect_set(0.06, 0.2, 0),
                            dict(LoadRatio=-1, ResidualStress=lambda z: 100 * np.exp(-np.asarray(z) / 0.1)))
    return C


CASES = _cases()


@pytest.mark.slow
@pytest.mark.parametrize('tag', sorted(CASES))
def test_strength_equals_matlab(tag):
    name, d, o = CASES[tag]
    if isinstance(name, tuple):
        m = flpm.material(name[0], lRcurve=name[1], **(dict(Rref=name[2]) if len(name) > 2 else {}))
    else:
        m = flpm.material(name)
    if m['name'] == 'AlSi10Mg-AB':
        m = dict(m, dKth_lc=1.26)   # the Octave reference predates dKth_lc 2.2 (3 Dec 2026); the engine is what is compared
    r = flpm.fatigue_strength(d, m, flpm.options(**o))
    e = REF['strength'][tag]
    assert r['status'] == e['status'] and r['killer'] in TIES.get(tag, (e['killer'],))
    np.testing.assert_allclose(r['onset'], e['onset'], rtol=RTOL)
    np.testing.assert_allclose(r['stress'], e['stress'], rtol=RTOL)


def test_multi_defect_lives_equal_matlab():
    m = flpm.material('Ti64-AB')
    multi = flpm.defect_set([0.06, 0.045, 0.07, 0.05, 0.055], [0.25, 0.20, 1.65, 0.15, 0.23], [0, 0.05, 5, 9, 0.12])
    for s, N in REF['lives_Ti64AB_multi'].items():
        np.testing.assert_allclose(flpm.fatigue_life(float(s), multi, m)['N'], N, rtol=1e-9)
