"""Port of FlpmClusteringTest.m. Synthetic point patterns are drawn with numpy, so
the fits see different (equally distributed) data than in MATLAB."""
import numpy as np
import pytest
from scipy import stats
from scipy.spatial import cKDTree
import flpm
from flpm.populations import rng_for


def test_default_is_unclustered():
    p = flpm.defect_population('volumetric', Size=0.05, Depth=1, Count=5)
    assert p['clustering'] is None
    s = flpm.sample_population(p, simulation=1, SurfaceLength=10, Seed=3)
    assert s['position'].size == 5 and np.all((s['position'] >= 0) & (s['position'] < 10))


def test_clustered_count_and_bounds():
    c = flpm.clustering(MeanClusterSize=5, Spread=[0.05, 0.2])
    p = flpm.defect_population('volumetric', Size=0.05, Depth=flpm.makedist('Exponential', mu=0.5), CountPerArea=2,
                               CountModel='poisson', Clustering=c)
    s = flpm.sample_population(p, 300, SurfaceLength=10, AxialLength=3, Seed=1)
    n = np.array([x['size'].size for x in s])
    assert abs(n.mean() / 60 - 1) < 0.1
    assert n.var(ddof=1) > 3 * n.mean()
    P = np.concatenate([np.c_[x['depth'], x['position'], x['axial']] for x in s])
    assert np.all((P[:, 0] >= 0) & (P[:, 1] >= 0) & (P[:, 1] < 10) & (P[:, 2] >= 0) & (P[:, 2] < 3))
    p2 = flpm.defect_population('volumetric', Size=0.05, Depth=1, Count=12, Clustering=c)
    assert flpm.sample_population(p2, simulation=1, SurfaceLength=10)['size'].size == 12
    p3 = flpm.defect_population('volumetric', Size=0.05, Depth=1, Count=9,
                                Clustering=flpm.clustering(MeanClusterSize=9, Spread=0.1))
    assert flpm.sample_population(p3, simulation=1, SurfaceLength=10, AxialLength=2)['position'].size == 9


def test_clustering_shortens_neighbour_distance():
    base = dict(Size=0.05, Depth=1, Count=200)
    P = [flpm.defect_population('volumetric', **base),
         flpm.defect_population('volumetric', **base,
                                Clustering=flpm.clustering(MeanClusterSize=10, Spread=0.05))]
    d = []
    for p in P:
        s = flpm.sample_population(p, simulation=1, SurfaceLength=50, AxialLength=50, Seed=2)
        X = np.c_[s['position'], s['axial']]
        dd, _ = cKDTree(X).query(X, k=2)
        d.append(np.median(dd[:, 1]))
    assert d[1] < 0.5 * d[0]


def _thomas2d(rs, kappa, mu, sig, Lb):
    npar = rs.poisson(kappa * (Lb + 1) ** 2)
    P = -0.5 + (Lb + 1) * rs.random((npar, 2))
    k = rs.poisson(mu, npar)
    X = np.repeat(P, k, axis=0) + sig * rs.standard_normal((k.sum(), 2))
    return X[np.all((X >= 0) & (X <= Lb), axis=1)]


@pytest.mark.slow
def test_fit_recovers_thomas_2d():
    X = _thomas2d(np.random.default_rng(4), 2, 8, 0.08, 10)
    f = flpm.fit_clustering(X, Box=[[0, 0], [10, 10]], RMax=1, NumSimulations=99)
    assert abs(f['kappa'] / 2 - 1) < 0.3
    assert abs(f['mu'] / 8 - 1) < 0.3
    assert abs(f['sigma'][0] / 0.08 - 1) < 0.2
    assert f['pThomas'] > 0.05 and f['pPoisson'] < 0.05


def test_poisson_data_weak_clustering():
    X = 10 * np.random.default_rng(5).random((400, 2))
    f = flpm.fit_clustering(X, Box=[[0, 0], [10, 10]], RMax=1.5, NumSimulations=19)
    r = f['K']['r']; big = r >= 0.5
    assert np.max(np.abs(f['K']['Khat'][big] - np.pi * r[big] ** 2) / (np.pi * r[big] ** 2)) < 0.15
    assert f['pPoisson'] > 0.05


@pytest.mark.slow
def test_fit_anisotropic_3d():
    rs = np.random.default_rng(6)
    kappa, mu, sp, sa, R, h = 1, 10, 0.05, 0.2, 3, 6
    lo = np.array([-R - 1, -R - 1, -1]); hi = np.array([R + 1, R + 1, h + 1])
    npar = rs.poisson(kappa * np.prod(hi - lo))
    P = lo + (hi - lo) * rs.random((npar, 3))
    k = rs.poisson(mu, npar)
    X = np.repeat(P, k, axis=0) + np.array([sp, sp, sa]) * rs.standard_normal((k.sum(), 3))
    X = X[(np.hypot(X[:, 0], X[:, 1]) <= R) & (X[:, 2] >= 0) & (X[:, 2] <= h)]
    f = flpm.fit_clustering(X, Cylinder=[R, 0, h], RMax=0.8, NumSimulations=9)
    assert abs(f['sigma'][0] / sp - 1) < 0.25
    assert abs(f['sigma'][1] / sa - 1) < 0.25
    assert abs(f['mu'] / mu - 1) < 0.35
    Y = np.zeros((0, 2))
    while len(Y) < 600:
        y = 2 * R * rs.random((800, 2)) - R
        Y = np.vstack([Y, y[np.hypot(y[:, 0], y[:, 1]) <= R]])
    g = flpm.fit_clustering(Y[:600], Disc=R, RMax=1.5, NumSimulations=9)
    assert abs(g['K']['Khat'][-1] / (np.pi * 1.5 ** 2) - 1) < 0.15


@pytest.mark.slow
def test_inhomogeneous_intensity_is_not_clustering():
    rs = np.random.default_rng(9)
    R, h = 3, 6
    X = np.zeros((0, 3))
    while len(X) < 500:
        y = np.c_[2 * R * rs.random((4000, 2)) - R, h * rs.random(4000)]
        r = np.hypot(y[:, 0], y[:, 1])
        keep = (r <= R) & (rs.random(4000) < np.exp(-(R - r) / 0.4))
        X = np.vstack([X, y[keep]])
    X = X[:500]
    fh = flpm.fit_clustering(X, Cylinder=[R, 0, h], RMax=0.8, NumSimulations=39)
    fi = flpm.fit_clustering(X, Cylinder=[R, 0, h], RMax=0.8, NumSimulations=39, Intensity='radial')
    assert fh['pPoisson'] < 0.05
    assert fi['pPoisson'] > 0.05
    big = fi['K']['r'] >= 0.4
    assert np.max(np.abs(fi['K']['Khat'][big] / fi['K']['Kpoisson'][big] - 1)) < 0.3


def test_mark_tests():
    rs = np.random.default_rng(7)
    X = 10 * rs.random((300, 2))
    s = X[:, 0] + 0.5 * rs.standard_normal(300)
    f = flpm.fit_clustering(X, Box=[[0, 0], [10, 10]], Sizes=s, Depth=X[:, 0], NumSimulations=9,
                            NumPermutations=199)
    assert f['marks']['pNN'] < 0.01
    assert f['marks']['depthRho'] > 0.8


def test_invalid_clustering():
    with pytest.raises(ValueError, match='flpm:clustering:input'):
        flpm.clustering(Spread=0.1)
    with pytest.raises(ValueError, match='flpm:population:clustering'):
        flpm.defect_population('volumetric', Size=0.05, Depth=1, Count=3, Clustering=dict(a=1))
