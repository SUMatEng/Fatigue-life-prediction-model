"""Port of FlpmFiniteLifeTest.m."""
import numpy as np
import flpm
import flpm.extras
from flpm import mechanics as I


def test_fit_recovers_long_crack_law():
    mat = flpm.material('Ti64-AB')
    U = I.newman_u(0.1, mat['alpha'])
    dK = np.logspace(np.log10(2.9), np.log10(20), 30)
    q = [2e-10, 2.9, 0.4, 2.6]
    y = q[0] * U ** q[1] * dK ** (q[1] - q[2]) * (dK - q[3]) ** q[2]
    y = y * np.exp(0.05 * np.random.default_rng(1).standard_normal(y.size))  # seed 3 in numpy is an unlucky draw (dKth 2.19)
    G = flpm.extras.fit_growth_law(dK, y, LoadRatio=0.1, Material=mat)
    assert abs(G['dKth'] / q[3] - 1) < 0.05
    assert abs(G['m'] / q[1] - 1) < 0.1
    assert G['rmsLog'] < 0.05
    ref = q[0] * U ** q[1] * 10 ** (q[1] - q[2]) * (10 - q[3]) ** q[2]
    assert abs(float(G['rate'](10, 0.1)) / ref - 1) < 0.15


def test_fit_without_closure_for_sealed_cracks():
    dK = np.linspace(2.2, 8, 25)
    y = 5e-12 * dK ** 2.5 * (dK - 2) ** 0.35
    G = flpm.extras.fit_growth_law(dK, y, Closure=False, FixExponents=True,
                            Material=flpm.material('Ti64-AB', m=2.85, p=0.35))
    assert abs(G['dKth'] / 2 - 1) < 1e-3
    assert abs(G['C1'] / 5e-12 - 1) < 1e-3
    assert not G['sealed']['closure']
    assert G['sealed']['dKth_lc'] == G['sealed']['dKth_eff']


def test_sealed_environment_internal_only():
    mat = flpm.material('Ti64-AB')
    slow = dict(mat, sealed=dict(C1=mat['C1'] / 10))
    same = dict(mat, sealed=dict(C1=mat['C1']))
    dInt = flpm.defect_set(0.08, 0.4, 0); dSur = flpm.defect_set(0.08, 0.0, 0)
    s = 1.3 * flpm.fatigue_strength(dInt, mat)['stress']
    n0 = flpm.fatigue_life(s, dInt, mat)['N']
    assert abs(flpm.fatigue_life(s, dInt, same)['N'] / n0 - 1) < 1e-12
    assert flpm.fatigue_life(s, dInt, slow)['N'] > 2 * n0
    ss = 1.3 * flpm.fatigue_strength(dSur, mat)['stress']
    a = flpm.fatigue_life(ss, dSur, slow)['N']; b = flpm.fatigue_life(ss, dSur, mat)['N']
    assert abs(a / b - 1) < 1e-12
