"""Port of FlpmRoughnessTest.m."""
import numpy as np
import pytest
import flpm
from flpm import mechanics as I


@pytest.fixture(scope='module')
def mat():
    return flpm.material('Ti64-AB')


def test_single_and_periodic_edge_cracks():
    assert abs(I.edge_crack_array(np.array([0.0]), np.array([0.03]))[0] - 1) < 1e-9
    for x in (0.1, 0.195, 0.4):
        a = 0.02; pitch = a / x; m = 31
        psi = I.edge_crack_array(np.arange(m) * pitch, a * np.ones(m))
        F = 1.1215 * psi[(m + 1) // 2 - 1]
        assert abs(F / flpm.roughness_shielding(a, pitch)[0] - 1) < 0.04


def test_deep_valley_less_shielded():
    m = 21; pitch = 0.1; d = 0.03 * np.ones(m)
    p0 = I.edge_crack_array(np.arange(m) * pitch, d)
    d[10] = 0.06
    p1 = I.edge_crack_array(np.arange(m) * pitch, d)
    assert p1[10] > p0[10] + 0.1
    assert p1[11] < p0[11] - 0.1
    assert np.max(p1) <= 1 + 1e-6


def test_valleys_of_a_profile():
    x = np.arange(0, 4.8 + 1e-12, 0.0005)
    z = 0.02 * np.cos(2 * np.pi * x / 0.16)
    V = flpm.profile_valleys(x, z, Filter=False, Threshold=0.019, Extension=0.03)
    assert abs(V['depth'].size - 30) <= 1
    np.testing.assert_allclose(V['depth'], 0.02, atol=1e-4)
    mid = int(round(V['F'].size / 2)) - 1
    assert abs(V['F'][mid] / V['Yperiodic'] - 1) < 0.05
    assert V['Fext'][mid] > V['F'][mid]
    assert V['release'][mid] > 0
    assert abs(V['sqrtArea'][mid] / ((V['F'][mid] / 0.65) ** 2 * V['depth'][mid]) - 1) < 1e-12


@pytest.mark.slow
def test_valley_in_the_model(mat):
    d = 0.04; F = 0.8; a = d * np.sqrt(np.pi * 10)
    v = flpm.defect_set(a, 0, 0, Aspect=10, Shielding=F, Release=0.05)
    S = flpm.prepare_state(v)
    Y, A = I.stress_intensity(S)[:2]
    np.testing.assert_allclose(Y * np.sqrt(A), F * np.sqrt(d / 1000), rtol=1e-12)
    fixed = flpm.fatigue_strength(flpm.defect_set(a, 0, 0, Aspect=10, Shielding=F), mat)['stress']
    rel = flpm.fatigue_strength(v, mat)['stress']
    bare = flpm.fatigue_strength(flpm.defect_set(a, 0, 0, Aspect=10, Shielding=1.1215), mat)['stress']
    assert rel <= fixed + 0.2 and rel >= bare - 0.2 and fixed > bare


def test_valleys_do_not_interact_twice():
    a = 0.04 * np.sqrt(np.pi * 10)
    v = flpm.defect_set([a, a], 0, [0, 0.3], Axial=[0, 0.05], Aspect=10, Shielding=0.9)
    g = I.interaction_factor(flpm.prepare_state(v))[0]
    np.testing.assert_array_equal(g, [1, 1])
    v = flpm.defect_set([a, 0.05], [0, 0.09], 0, Aspect=[10, 1], Shielding=[0.9, np.nan])
    g = I.interaction_factor(flpm.prepare_state(v))[0]
    assert g[1] != 1


@pytest.mark.slow
def test_population_from_profiles(mat):
    rs = np.random.default_rng(4)
    x = np.arange(0, 4.8 + 1e-12, 0.0005)
    z = np.zeros(x.size)
    for _ in range(40):
        z += 0.004 * rs.random() * np.cos(2 * np.pi * x / (0.08 + 0.3 * rs.random()) + 2 * np.pi * rs.random())
    V = flpm.profile_valleys(x, z, Filter=False)
    pop = flpm.roughness_population(V)
    assert pop['countPerArea'] > 0
    assert pop['shielding'].size == pop['fit']['nExceedances']
    assert np.max(pop['shielding']) <= 1.1215 + 1e-6
    s = flpm.sample_population(pop, simulation=1, SurfaceLength=20, AxialLength=5)
    assert np.all(np.isin(s['shielding'], pop['shielding']))
    np.testing.assert_array_equal(s['aspect'], 10 * np.ones(s['size'].size))
    r = flpm.fatigue_strength(s, mat)
    assert r['converged']
    W = flpm.weakest_link(pop, mat, SurfaceLength=20, AxialLength=5)
    assert abs(W['median'] / r['stress'] - 1) < 0.25
