"""Port of FlpmToolTest.m (the synthetic pore table is drawn with numpy)."""
import os
import tempfile
import numpy as np
import pandas as pd
import pytest
import flpm


@pytest.fixture(scope='module')
def mat():
    return flpm.material('Ti64-AB')


@pytest.fixture(scope='module')
def pores():
    rs = np.random.default_rng(3)
    n = 60
    rho = 3.4 * np.sqrt(rs.random(n)); th = 2 * np.pi * rs.random(n)
    return pd.DataFrame(dict(x=rho * np.cos(th), y=rho * np.sin(th), z=5 * rs.random(n),
                             sqrtArea=0.02 + 0.02 * rs.random(n)))


def test_pore_table_to_population(pores):
    T = pores
    pop = flpm.pores_from_xct(T, 7, ScanLength=5, Threshold=0.03)
    assert pop['fit']['sizeModel'] == 'exponential'
    ex = T['sqrtArea'] > 0.03; n = int(ex.sum())
    assert pop['fit']['nExceedances'] == n
    assert abs(pop['countPerArea'] / (n / (np.pi * 7 * 5)) - 1) < 1e-12
    assert pop['sizeOffset'] == 0.03
    assert abs(pop['size']['value'].mu / (T['sqrtArea'][ex].mean() - 0.03) - 1) < 1e-12
    assert pop['measured']['size'].size == n
    assert tuple(pop['depthBounds']) == (0, 3.5)
    s = flpm.sample_population(pop, simulation=1, SurfaceLength=np.pi * 7, AxialLength=500)
    assert s['depth'].size > 10
    assert np.all((s['depth'] >= 0) & (s['depth'] <= 3.5)) and np.all(s['size'] > 0.03)
    with pytest.raises(ValueError, match='flpm:poresFromXCT:columns'):
        flpm.pores_from_xct(T[['x', 'y', 'z']], 7)
    with pytest.raises(ValueError, match='flpm:poresFromXCT:outside'):
        flpm.pores_from_xct(T, 4)


def test_periodic_surface():
    pop = flpm.surface_from_profiles([0.02, 0.16])
    assert pop['shielding'][0] == flpm.roughness_shielding(0.02, 0.16)[0]
    assert pop['count'] == 1
    assert pop['countPerArea'] is None
    assert pop['fit']['periodic']


def test_mahr_file_is_read():
    x = np.arange(0, 4.8 + 1e-12, 0.0005)
    z = 0.01 * np.sin(2 * np.pi * x / 0.15) + 0.004 * np.sin(2 * np.pi * x / 0.037)
    fd, f = tempfile.mkstemp(suffix='.txt'); os.close(fd)
    try:
        with open(f, 'w', newline='') as h:
            h.write('[PROFILE_HEADER]\r\nNO_POINTS=%d\r\n[PROFILE_VALUES]\r\n' % x.size)
            for i in range(x.size):
                h.write('%d=%.6f %.6f 0\r\n' % (i, x[i], z[i]))
        a = flpm.surface_from_profiles(f)
    finally:
        os.remove(f)
    b = flpm.surface_from_profiles([np.c_[x, z]])
    assert a['fit']['nExceedances'] == b['fit']['nExceedances']
    np.testing.assert_allclose(a['shielding'], b['shielding'], rtol=1e-3)
    assert not a['fit']['periodic']


def test_no_defects_gives_material_strength(mat):
    P = flpm.fatigue_limit(mat, Diameter=7, GaugeLength=10)
    assert P['range'] == mat['dSigma_e']
    assert P['amplitude'] == mat['dSigma_e'] / 2
    assert abs(P['maxStress'] / (mat['dSigma_e'] / 0.9) - 1) < 1e-12


@pytest.mark.slow
def test_fast_method_pores_only(mat, pores):
    P = flpm.fatigue_limit('Ti64-AB', Diameter=7, GaugeLength=5, Pores=pores, Method='fast')
    assert abs(P['governing']['share'].iloc[0] - 1) < 1e-9
    assert P['range'] < mat['dSigma_e']
    q = P['quantiles']
    assert np.all(np.diff(q['range']) >= 0)
    np.testing.assert_array_equal(q['amplitude'], q['range'] / 2)
    assert 'scanned' in P
    assert 0 < P['scanned']['range'] < mat['dSigma_e']
    assert P['scanned']['killerSize'] > 0.03 - 1e-12


@pytest.mark.slow
def test_full_method_equals_monte_carlo(mat, pores):
    pop = flpm.pores_from_xct(pores, 7)
    surf = flpm.surface_from_profiles([0.02, 0.16])
    P = flpm.fatigue_limit(mat, Diameter=7, GaugeLength=1, Pores=pop, Surface=surf, NumBars=4, Seed=2, workers=1)
    B = flpm.body('roundBar', Diameter=7, GaugeLength=1)
    T = flpm.monte_carlo([pop, surf], mat, Options=flpm.options(Body=B), NumSimulations=4, Seed=2, workers=1)
    np.testing.assert_array_equal(P['bars']['stress'], T['stress'])
    assert P['range'] == np.median(T['stress'][T['converged']])
    assert abs(P['governing']['share'].sum() - 1) < 1e-12
    assert list(P['governing']['population']) == ['pores', 'surface']
    assert 'scanned' in P
    assert any('Rv and RSm' in s for s in P['notes'])


@pytest.mark.slow
def test_notes_flag_extrapolation(mat, pores):
    P = flpm.fatigue_limit(mat, Diameter=6, GaugeLength=20, Pores=pores, ScanDiameter=7, NumBars=1, workers=1)
    assert any('measured in a 7 mm bar' in s for s in P['notes'])
    assert any('fitted tail' in s for s in P['notes'])
    assert tuple(P['inputs']['populations'][0]['depthBounds']) == (0, 3)
