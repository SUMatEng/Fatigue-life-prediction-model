"""Port of FlpmBodyTest.m (plotting test omitted: plotting stays in MATLAB)."""
import numpy as np
import pytest
import flpm


@pytest.fixture(scope='module')
def mat():
    return flpm.material('Ti64-AB')


@pytest.fixture(scope='module')
def dset():
    return flpm.defect_set([0.06, 0.05], [0.10, 0.60], [0, 3], Axial=[1, 4])


def test_coordinates_round_trip():
    B = flpm.body('roundBar', Diameter=7, GaugeLength=10)
    x = np.array([3.2, -1, 0.5]); y = np.array([0.4, 2, -3.1]); z = np.array([1, 5, 9.])
    s = B['fromCartesian'](x, y, z, [0.05, 0.06, 0.07])
    x2, y2, z2 = B['toCartesian'](s['depth'], s['position'], s['axial'])
    np.testing.assert_allclose(np.c_[x2, y2, z2], np.c_[x, y, z], atol=1e-12)
    np.testing.assert_allclose(s['depth'], 3.5 - np.hypot(x, y), atol=1e-12)
    with pytest.raises(ValueError, match='flpm:body:outside'):
        B['fromCartesian'](10, 0, 0, 0.05)


@pytest.mark.slow
def test_axial_bar_equals_half_space(dset, mat):
    B = flpm.body('roundBar', Diameter=7, GaugeLength=10)
    a = flpm.fatigue_strength(dset, mat)['stress']
    b = flpm.fatigue_strength(dset, mat, flpm.options(Body=B))['stress']
    assert abs(b / a - 1) < 0.01 and b <= a + 0.2


def test_bending_scales_with_local_stress(mat):
    R = 3.5
    d = flpm.defect_set(0.06, 0.5, 0)
    B = flpm.body('roundBar', Diameter=2 * R, Loading='bending')
    a = flpm.fatigue_strength(d, mat)['stress']
    b = flpm.fatigue_strength(d, mat, flpm.options(Body=B))['stress']
    r0 = 0.06 / np.sqrt(np.pi)
    assert b < a / (1 - 0.5 / R)
    assert abs(b / (a / (1 - (0.5 - 2 / 3 * r0) / R)) - 1) < 0.015
    r = flpm.fatigue_life(600, flpm.defect_set(0.06, 0.5, np.pi * R), mat, flpm.options(Body=B))
    assert r['N'] == np.inf


def test_rotating_bending_ignores_angle(mat):
    R = 3.5
    B = flpm.body('roundBar', Diameter=2 * R, Loading='rotatingBending')
    o = flpm.options(Body=B, LoadRatio=-1)
    a = flpm.fatigue_strength(flpm.defect_set(0.06, 0.5, 0), mat, o)['stress']
    b = flpm.fatigue_strength(flpm.defect_set(0.06, 0.5, 4), mat, o)['stress']
    assert abs(a / b - 1) < 1e-9


def test_net_section_ends_life(mat):
    B = flpm.body('roundBar', Diameter=1.2)
    d = flpm.defect_set(0.08, 0.12, 0)
    r = flpm.fatigue_life(500, d, mat, flpm.options(Body=B))
    assert r['status'] in ('Kc', 'netSection')
    assert np.max(r['final']['size']) ** 2 < B['sectionArea']
    h = flpm.fatigue_life(500, d, mat)
    assert r['N'] < h['N']
    soft = dict(mat, sigma0=620)
    r = flpm.fatigue_life(500, d, soft, flpm.options(Body=B))
    assert r['status'] == 'netSection'
    assert np.max(r['final']['size']) ** 2 < B['sectionArea']


@pytest.mark.slow
def test_weakest_link_uses_body(mat):
    pop = flpm.defect_population('volumetric', Size=flpm.makedist('Lognormal', mu=np.log(0.05), sigma=0.25),
                                 Depth=flpm.makedist('Uniform', lower=0.03, upper=3), CountPerLength=3)
    Ba = flpm.body('roundBar', Diameter=7, GaugeLength=10)
    Bb = flpm.body('roundBar', Diameter=7, GaugeLength=10, Loading='bending')
    Wa = flpm.weakest_link(pop, mat, Options=flpm.options(Body=Ba))
    Wb = flpm.weakest_link(pop, mat, Options=flpm.options(Body=Bb), Map=Wa['map'])
    assert Wb['median'] > Wa['median']
