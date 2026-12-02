"""Port of FlpmPopulationFitTest.m (synthetic tables drawn with numpy)."""
import numpy as np
import pandas as pd
import pytest
import flpm


@pytest.fixture(scope='module')
def mat():
    return flpm.material('Ti64-AB')


def bar(n, lo, mexcess, D, rhoRange=None):
    if rhoRange is None:
        rhoRange = (0, D / 2 - 0.05)
    rs = np.random.default_rng(n + round(1e4 * mexcess))
    r2 = np.asarray(rhoRange, float) ** 2
    rho = np.sqrt(r2[0] + (r2[1] - r2[0]) * rs.random(n)); th = 2 * np.pi * rs.random(n)
    a = lo - mexcess * np.log(rs.random(n))
    return pd.DataFrame(dict(x=rho * np.cos(th), y=rho * np.sin(th), z=5 * rs.random(n), sqrtArea=a))


def test_spliced_fit_follows_data():
    a = np.exp(np.log(0.02) + 0.45 * np.random.default_rng(11).standard_normal(4000))
    u = np.median(a)
    f = flpm.spliced_size(a, u)
    x = np.sort(a[a > u])
    assert f['t'] > flpm.prctile(x, 60) - 1e-12 and f['t'] < flpm.prctile(x, 97) + 1e-12
    assert abs(f['dist'].cdf(u)) < 1e-12
    assert abs(f['dist'].cdf(f['t']) - (1 - f['phi'])) < 2e-3
    Fe = np.arange(1, x.size + 1) / x.size
    assert np.max(np.abs(f['dist'].cdf(x) - Fe)) < 0.03
    with pytest.raises(ValueError, match='flpm:splicedSize:few'):
        flpm.spliced_size(a[:60], np.median(a[:60]))


def test_pores_from_the_median_up():
    T = bar(1500, 0.02, 0.02, 7)
    pop = flpm.pores_from_xct(T, 7, ScanLength=5, Clustering='none', CountCoV=0)
    assert pop['fit']['sizeModel'] == 'spliced'
    assert abs(pop['fit']['threshold'] / np.median(T['sqrtArea']) - 1) < 1e-12
    assert pop['fit']['nExceedances'] == int((T['sqrtArea'] > np.median(T['sqrtArea'])).sum())
    s = flpm.sample_population(pop, simulation=1, SurfaceLength=np.pi * 7, AxialLength=5)
    assert np.all(s['size'] > pop['fit']['threshold'] - 1e-12)
    e = flpm.pores_from_xct(T, 7, ScanLength=5, SizeModel='exponential', Clustering='none', CountCoV=0)
    assert abs(e['fit']['threshold'] / flpm.prctile(T['sqrtArea'].to_numpy(), 75) - 1) < 1e-12


@pytest.mark.slow
def test_count_scatter_between_bars(mat):
    pop = flpm.defect_population('volumetric', Size=0.05, Depth=1, DepthBounds=(0, 3.5), Count=20,
                                 CountModel='poisson', CountCoV=0.5)
    n = np.array([flpm.sample_population(pop, simulation=k, SurfaceLength=np.pi * 7)['size'].size
                  for k in range(1, 3001)])
    assert abs(n.mean() / 20 - 1) < 0.05
    assert abs(n.var(ddof=1) / (20 + 0.25 * 400) - 1) < 0.15
    with pytest.raises(ValueError, match='flpm:population:countCoV'):
        flpm.defect_population('volumetric', Size=0.05, Depth=1, Count=20, CountCoV=0.5)
    opts = flpm.options(Body=flpm.body('roundBar', Diameter=7, GaugeLength=5))
    pv = flpm.defect_population('volumetric', Size=flpm.makedist('Exponential', mu=0.02), SizeOffset=0.03,
                                Depth=flpm.makedist('Uniform', lower=0, upper=3.5), DepthBounds=(0, 3.5), Count=20,
                                CountModel='poisson', CountCoV=0.5)
    W = flpm.weakest_link([pv], mat, Options=opts)
    np.testing.assert_allclose(W['Pf'], 1 - (1 + 0.25 * W['Lambda']) ** (-4), atol=1e-10)
    pv['countCoV'] = 0
    W0 = flpm.weakest_link([pv], mat, Options=opts, Map=W['map'])
    np.testing.assert_allclose(W0['Pf'], 1 - np.exp(-W0['Lambda']), atol=1e-10)


@pytest.mark.slow
def test_ring_and_core_split(mat):
    R = 3.5
    ring = bar(600, 0.015, 0.03, 7, (R - 0.3, R - 0.02))
    core = bar(1500, 0.015, 0.012, 7, (0, R - 0.4))
    both = pd.concat([ring, core], ignore_index=True)
    P = flpm.pores_from_xct(both, 7, ScanLength=5, Clustering='none')
    assert isinstance(P, list)
    np.testing.assert_allclose(P[0]['depthBounds'], (0, 0.35), atol=1e-12)
    np.testing.assert_allclose(P[1]['depthBounds'], (0.35, 3.5), atol=1e-12)
    assert P[0]['name'] == 'pores (ring)'
    assert P[0]['fit']['zoneTest']['p'] < 0.01
    U = flpm.pores_from_xct(core, 7, ScanLength=5, Clustering='none')
    assert isinstance(U, dict) and tuple(U['depthBounds']) == (0, 3.5)
    N = flpm.pores_from_xct(both, 7, ScanLength=5, Zones='none', Clustering='none')
    assert isinstance(N, dict)
    F = flpm.fatigue_limit(mat, Diameter=5, GaugeLength=5, Pores=P, Method='fast')
    assert len(F['governing']) == 2
    np.testing.assert_allclose(F['inputs']['populations'][1]['depthBounds'], (0.35, 2.5), atol=1e-12)
    assert any('described separately' in s for s in F['notes'])


def test_clustered_pores_are_detected():
    rs = np.random.default_rng(5)
    npar, m = 60, 8
    c = np.c_[2.5 * np.sqrt(rs.random(npar)), 2 * np.pi * rs.random(npar), 8 * rs.random(npar)]
    X = []
    for k in range(npar):
        xy = np.array([c[k, 0] * np.cos(c[k, 1]), c[k, 0] * np.sin(c[k, 1])]) + 0.08 * rs.standard_normal((m, 2))
        X.append(np.c_[xy, c[k, 2] + 0.08 * rs.standard_normal(m)])
    X = np.vstack(X)
    X = X[(np.hypot(X[:, 0], X[:, 1]) < 3.4) & (X[:, 2] > 0) & (X[:, 2] < 8)]
    a = np.exp(np.log(0.02) + 0.4 * rs.standard_normal(len(X)))
    T = pd.DataFrame(dict(x=X[:, 0], y=X[:, 1], z=X[:, 2], sqrtArea=a))
    pop = flpm.pores_from_xct(T, 7, ScanLength=8, Threshold=0, SizeModel='exponential', Zones='none')
    assert pop['clustering'] is not None
    assert pop['clustering']['meanClusterSize'] > 2
    assert pop['clustering']['spread'][0] < 0.3


@pytest.mark.slow
def test_surface_tail_both_ways(mat):
    rs = np.random.default_rng(9)
    p, nv = 0.1, 300
    d = 0.01 + 0.01 * rs.random(nv)
    x = np.arange(0, nv * p - 0.001 + 1e-12, 0.001)
    k = np.floor(x / p).astype(int)
    k = np.minimum(k, nv - 1)
    z = 0.002 - d[k] * np.sin(np.pi * (x - k * p) / p) ** 2
    P = flpm.fatigue_limit(mat, Diameter=7, GaugeLength=10, Surface=[np.c_[x, z]], Method='fast')
    assert 'boundedSurface' in P
    b = P['boundedSurface']
    assert b['maxDepth'] > 0
    assert b['amplitude'] >= P['amplitude'] - 1e-9
    assert any('bounded' in s for s in P['notes'])
    Q = flpm.fatigue_limit(mat, Diameter=7, GaugeLength=10, Surface=[np.c_[x, z]], Method='fast',
                           SurfaceTail='exponential')
    assert 'boundedSurface' not in Q
    assert Q['amplitude'] == P['amplitude']
