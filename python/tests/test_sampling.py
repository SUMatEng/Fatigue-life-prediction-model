"""Port of FlpmSamplingTest.m. Draws use numpy streams, not MATLAB mrg32k3a: the
reproducibility and distribution checks are kept, exact draws are not comparable."""
import numpy as np
import pytest
from scipy import stats
import flpm
from flpm import internal as I

L = 22.9


@pytest.fixture
def vol():
    return flpm.defect_population('volumetric', Size=flpm.makedist('Weibull', a=0.055, b=5),
                                  Depth=flpm.makedist('Exponential', mu=0.3), Count=12, Name='pores')


@pytest.fixture
def surf():
    return flpm.defect_population('surface', Size=flpm.makedist('Exponential', mu=0.008), SizeOffset=0.020,
                                  CountPerLength=0.5, ShieldingFactor=1.02, Name='roughness')


def _eq(a, b):
    assert a.keys() == b.keys()
    for k in a:
        np.testing.assert_array_equal(np.asarray(a[k]), np.asarray(b[k]))


def test_reproducible_and_order_independent(vol):
    a = flpm.sample_population(vol, 5, SurfaceLength=L, Seed=7)
    b = flpm.sample_population(vol, 5, SurfaceLength=L, Seed=7)
    for x, y in zip(a, b):
        _eq(x, y)
    _eq(flpm.sample_population(vol, simulation=4, SurfaceLength=L, Seed=7), a[3])
    d = flpm.sample_population(vol, 5, SurfaceLength=L, Seed=8)
    assert not np.array_equal(a[0]['size'], d[0]['size'])


def test_bounds_and_positions(vol):
    sets = flpm.sample_population(vol, 200, SurfaceLength=L, Seed=2)
    Z = np.concatenate([s['depth'] for s in sets]); P = np.concatenate([s['position'] for s in sets])
    S = np.concatenate([s['size'] for s in sets])
    assert sets[0]['size'].size == 12
    assert np.all(Z >= 0) and np.all((P >= 0) & (P < L)) and np.all(S > 0)


def test_surface_valleys_shielded_k(surf):
    s = flpm.sample_population(surf, simulation=1, SurfaceLength=L, Seed=3)
    assert s['size'].size == round(0.5 * L)
    np.testing.assert_array_equal(s['depth'], 0)
    S = flpm.prepare_state(s)
    Y, A = I.stress_intensity(S)[:2]
    Rv = s['size'] / np.sqrt(np.pi * 10) / 1000
    h = I.shape(S)[2]
    np.testing.assert_allclose(h, Rv, rtol=1e-12)
    np.testing.assert_allclose(Y * np.sqrt(A), 1.02 * np.sqrt(Rv), rtol=1e-12)
    assert np.all(Rv * 1000 >= 0.020 - 1e-12)


def test_appended_populations(vol, surf):
    s = flpm.sample_population([vol, surf], simulation=1, SurfaceLength=L, Seed=3)
    assert np.sum(s['population'] == 1) == 12
    assert np.sum(s['population'] == 2) == round(0.5 * L)


def test_threshold_thinning():
    p = flpm.defect_population('volumetric', Size=flpm.makedist('Lognormal', mu=np.log(0.05), sigma=0.4),
                               Depth=flpm.makedist('Uniform', lower=0, upper=3), Count=100, Threshold=0.08)
    s = flpm.sample_population(p, 100, SurfaceLength=L, Seed=5)
    n = np.array([x['size'].size for x in s])
    assert np.all(np.concatenate([x['size'] for x in s]) > 0.08)
    pExc = 1 - stats.lognorm.cdf(0.08, 0.4, scale=0.05)
    assert abs(n.mean() / (100 * pExc) - 1) < 0.1


def test_data_vector_gives_kernel_fit():
    data = 0.04 + 0.02 * np.random.default_rng(0).random(300)
    p = flpm.defect_population('volumetric', Size=data, Depth=0.3, Count=9)
    assert isinstance(p['size']['value'] if isinstance(p['size'], dict) else p['size'], flpm.dists.Kernel)
    s = flpm.sample_population(p, simulation=1, SurfaceLength=L)
    np.testing.assert_array_equal(s['depth'], 0.3)


def test_count_per_length_scales():
    p = flpm.defect_population('volumetric', Size=0.05, Depth=1, CountPerLength=0.4)
    assert flpm.sample_population(p, simulation=1, SurfaceLength=10)['size'].size == 4
    assert flpm.sample_population(p, simulation=1, SurfaceLength=40)['size'].size == 16


def test_poisson_count():
    p = flpm.defect_population('volumetric', Size=0.05, Depth=1, Count=10, CountModel='poisson')
    n = np.array([x['size'].size for x in flpm.sample_population(p, 400, SurfaceLength=L, Seed=11)])
    assert abs(n.mean() - 10) < 0.6 and n.var(ddof=1) > 5


def test_invalid_inputs(vol):
    with pytest.raises(ValueError, match='flpm:population:depth'):
        flpm.defect_population('volumetric', Size=0.05, Count=3)
    with pytest.raises(ValueError, match='flpm:population:count'):
        flpm.defect_population('surface', Size=0.01)
    with pytest.raises(ValueError, match='flpm:population:size'):
        flpm.defect_population('volumetric', Depth=1, Count=3)
    with pytest.raises(ValueError, match='flpm:sample:length'):
        flpm.sample_population(vol, 2)
