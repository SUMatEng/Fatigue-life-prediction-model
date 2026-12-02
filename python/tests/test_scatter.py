"""Port of FlpmScatterTest.m (bootstrapStrength is not ported: test skipped)."""
import numpy as np
import pytest
from scipy import stats
import flpm
import flpm.extras as E
from flpm import mechanics as I


@pytest.fixture(scope='module')
def mat():
    return flpm.material('Ti64-AB')


@pytest.fixture(scope='module')
def wide_map(mat):
    return flpm.arrest_map(mat, None, SizeRange=(0.01, 0.4), NumSizes=16)


@pytest.mark.slow
def test_threshold_scatter(mat):
    b = dict(mat, lRcurve=None)
    m = dict(b, dKth_cov=0.1)
    mats, w = flpm.extras.threshold_nodes(m)
    assert len(mats) == 7
    assert abs(np.sum(w) - 1) < 1e-12
    f = np.array([q['dKth_lc'] for q in mats]) / m['dKth_lc']
    assert abs(np.sum(w * np.log(f) ** 2) / np.log(1.01) - 1) < 1e-9
    p = flpm.defect_population('volumetric', Size=0.06, Depth=0.5, Count=1)
    T0 = flpm.monte_carlo(p, b, SurfaceLength=10, NumSimulations=40, Seed=2, workers=4)
    T1 = flpm.monte_carlo(p, m, SurfaceLength=10, NumSimulations=40, Seed=2, workers=4)
    assert T0['stress'].std() < 1e-6
    assert T1['stress'].std() > 5
    assert abs(T1['stress'].median() / T0['stress'][0] - 1) < 0.05
    Ms = [flpm.arrest_map(q, None, SizeRange=(0.055, 0.065), NumSizes=3) for q in mats]
    W = flpm.weakest_link(p, m, SurfaceLength=10, Map=Ms)
    assert abs(W['killers']['weight'].sum() - 1) < 1e-9
    assert abs(W['median'] / T0['stress'][0] - 1) < 0.03
    qs = flpm.quantile(T1['stress'].to_numpy(), [0.1, 0.9])
    assert abs((W.quantile(0.9) - W.quantile(0.1)) / (qs[1] - qs[0]) - 1) < 0.5


def test_copula_sampling_and_closed_form(mat, wide_map):
    base = dict(Size=flpm.makedist('Lognormal', mu=np.log(0.05), sigma=0.3),
                Depth=flpm.makedist('Exponential', mu=0.4), Count=2000, SizeBounds=(0.012, 0.35))
    p = flpm.defect_population('volumetric', **base, Copula=('Gaussian', 0.6))
    s = flpm.sample_population(p, simulation=1, SurfaceLength=10, Seed=1)
    assert abs(stats.spearmanr(s['size'], s['depth'])[0] - 6 / np.pi * np.arcsin(0.3)) < 0.04
    pt = flpm.defect_population('volumetric', **base, Copula=('t', -0.5, 4))
    st = flpm.sample_population(pt, simulation=1, SurfaceLength=10, Seed=1)
    assert stats.spearmanr(st['size'], st['depth'])[0] < -0.35
    base['Count'] = 6
    q0 = flpm.defect_population('volumetric', **base)
    q1 = flpm.defect_population('volumetric', **base, Copula=('Gaussian', 1e-9))
    q2 = flpm.defect_population('volumetric', **base, Copula=('Gaussian', -0.8))
    a = dict(SurfaceLength=10, Map=wide_map, NumQuad=(120, 60, 1, 1))
    W0, W1, W2 = (flpm.weakest_link(q, mat, **a) for q in (q0, q1, q2))
    assert abs(W1['median'] / W0['median'] - 1) < 1e-3
    assert round(W2['median']) != round(W0['median'])
    with pytest.raises(ValueError, match='flpm:population:copula'):
        flpm.defect_population('surface', Size=0.01, Count=2, Copula=('Gaussian', 0.5))


def test_truncated_fit():
    x = np.exp(np.log(0.03) + 0.5 * np.random.default_rng(4).standard_normal(4000))
    u = 0.03
    x = x[x > u]
    F = E.fit_size_distribution(x, 'Lognormal', DetectionLimit=u)
    assert abs(F['dist'].mu - np.log(0.03)) < 0.08
    assert abs(F['dist'].sigma / 0.5 - 1) < 0.1
    assert F['naive'].mu > np.log(0.03) + 0.2
    assert abs(F['fractionBelow'] - 0.5) < 0.1


def test_dependence():
    z = np.random.default_rng(5).standard_normal((300, 2))
    Di = E.test_dependence(z[:, 0], z[:, 1])
    assert Di['spearman'][1] > 0.01
    Z = z @ np.linalg.cholesky(np.array([[1, 0.7], [0.7, 1]])).T
    Dd = E.test_dependence(np.exp(Z[:, 0]), Z[:, 1])
    assert Dd['warranted']
    assert abs(Dd['gaussian']['rho'] - 0.7) < 0.07
    p = flpm.defect_population('volumetric', Size=0.05, Depth=1, Count=2, Copula=Dd)
    assert p['copula'] is not None


@pytest.mark.skip(reason='extras.bootstrapStrength not ported (not used by the tool or the papers)')
def test_bootstrap_bands():
    pass
