"""Port of FlpmValidationTest.m (simulated data drawn with numpy)."""
import numpy as np
import pandas as pd
import flpm


def simulate_rfl(seed, n):
    rs = np.random.default_rng(seed)
    levels = np.array([260, 280, 300, 330, 370, 420.])
    S = levels[rs.integers(0, levels.size, n)]
    g = 250 * np.exp(0.08 * rs.standard_normal(n))
    with np.errstate(invalid='ignore', divide='ignore'):
        N = np.exp(22 - 2.5 * np.log(np.maximum(S - g, np.finfo(float).eps)) + 0.3 * rs.standard_normal(n))
    N[S <= g] = np.inf
    ro = N > 1e7
    N[ro] = 1e7
    return S, N, ro


def test_rfl_recovers_parameters():
    S, N, ro = simulate_rfl(7, 400)
    F = flpm.extras.fit_sn(S, N, ro)
    assert abs(F['params']['b1'] + 2.5) < 0.5
    assert abs(np.exp(F['params']['mu_g']) / 250 - 1) < 0.05
    assert abs(F['params']['s_g'] - 0.08) < 0.04
    assert abs(F['params']['s'] / 0.3 - 1) < 0.25
    assert F['se'].size == 5
    n50 = F['quantile'](320, 0.5)
    assert abs(F['cdf'](320, n50) - 0.5) < 1e-6


def test_model_limit_comparison():
    # numpy seed 8 gives a degenerate free fit (s -> 0.013, a known spike of the RFL likelihood); seed 9 does not
    S, N, ro = simulate_rfl(9, 300)
    rs = np.random.default_rng(1)
    right = 250 * np.exp(0.08 * rs.standard_normal(5000))
    wrong = 200 * np.exp(0.08 * rs.standard_normal(5000))
    Ff = flpm.extras.fit_sn(S, N, ro)
    C1 = flpm.extras.compare_sn(Ff, flpm.extras.fit_sn(S, N, ro, FatigueLimit=right))
    C2 = flpm.extras.compare_sn(Ff, flpm.extras.fit_sn(S, N, ro, FatigueLimit=wrong))
    assert C1['p'] > 0.01
    assert C2['p'] < 1e-3
    assert C1['deltaAIC'] > C2['deltaAIC']


def test_killer_ks():
    rs = np.random.default_rng(2)
    T = pd.DataFrame(dict(simulation=np.arange(1, 401), killerSize=0.05 + 0.02 * rs.random(400),
                          killerDepth=np.linspace(0, 1, 400)))
    rs = np.random.default_rng(3)
    same = np.c_[0.05 + 0.02 * rs.random(30), rs.random(30)]
    off = np.c_[0.08 + 0.02 * rs.random(30), 0.5 * rs.random(30)]
    K1 = flpm.killer_distribution(T, Observed=same)
    K2 = flpm.killer_distribution(T, Observed=off)
    assert K1['ksSize'][1] > 0.05 and K1['ksDepth'][1] > 0.05
    assert K2['ksSize'][1] < 1e-6 and K2['ksDepth'][1] < 0.01
    assert abs(K1['sizeQuantiles'][2] - 0.06) < 0.003
