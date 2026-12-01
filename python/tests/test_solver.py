"""Port of FlpmSolverTest.m (plotting test reduced to the frame checks)."""
import numpy as np
import pytest
import flpm


@pytest.fixture(scope='module')
def mat():
    return flpm.material('Ti64-AB')


@pytest.fixture(scope='module')
def single():
    return flpm.defect_set(0.056, 0.256, 0)


@pytest.fixture(scope='module')
def multi():
    return flpm.defect_set([0.06, 0.045, 0.07, 0.05, 0.055], [0.25, 0.20, 1.65, 0.15, 0.23], [0, 0.05, 5, 9, 0.12])


def test_progression_frames(multi, mat):
    r = flpm.fatigue_life(450, multi, mat, flpm.options(RecordHistory=True))
    F = r['frames']
    assert len(F) > 2
    assert F[0]['N'] == 0
    assert np.all(np.diff([f['N'] for f in F]) >= 0)
    np.testing.assert_array_equal(F[-1]['size'], r['final']['size'])
    assert len(F[-1]['id']) < len(F[0]['id'])


def test_step_size_convergence(multi, mat):
    for s in (300, 400):
        a = flpm.fatigue_life(s, multi, mat, flpm.options(Eta=0.005))
        b = flpm.fatigue_life(s, multi, mat, flpm.options(Eta=0.0025))
        if np.isfinite(b['N']):
            assert abs(a['N'] / b['N'] - 1) < 5e-3


def test_no_growth_below_onset(single, mat):
    r = flpm.fatigue_life(50, single, mat)
    assert r['N'] == np.inf and r['status'] == 'noGrowth'


def test_life_decreases_with_stress(multi, mat):
    N = np.array([flpm.fatigue_life(s, multi, mat)['N'] for s in (350, 400, 500, 600)])
    assert np.all(np.diff(N[np.isfinite(N)]) < 0)


def test_strength_monotonic_in_size(mat):
    s = [flpm.fatigue_strength(flpm.defect_set(a, 0.4, 0), mat)['stress'] for a in (0.04, 0.06, 0.09)]
    assert np.all(np.diff(s) < 0)


def test_thin_ligament_most_severe(mat):
    s = [flpm.fatigue_strength(flpm.defect_set(0.05, z, 0), mat)['stress'] for z in (0.01, 0.031, 0.5, 2)]
    assert s[1] < s[0] and s[1] < s[2] and s[2] <= s[3] + 1e-9


def test_bracket_solution_hits_target(multi, mat):
    r = flpm.fatigue_strength(multi, mat)
    assert r['converged']
    lo = flpm.fatigue_life(r['stress'] - 0.2, multi, mat)
    if r['stepInSN']:
        assert lo['N'] > 1e7
    elif not r['onsetLimited']:
        assert abs(r['N'] / 1e7 - 1) < 0.02
        assert lo['N'] > r['N']


def test_failure_by_toughness(multi, mat):
    r = flpm.fatigue_life(600, multi, mat)
    assert r['status'] == 'Kc' and np.isfinite(r['N'])


def test_monte_carlo_smoke(mat):
    pop = flpm.defect_population('volumetric', Size=flpm.makedist('Weibull', a=0.06, b=5),
                                 Depth=flpm.makedist('Exponential', mu=0.4), Count=6)
    T = flpm.monte_carlo(pop, mat, SurfaceLength=22.9, NumSimulations=4, Seed=2, workers=1)
    assert len(T) == 4
    assert np.all((T['stress'] > 50) & (T['stress'] < 600))
    T2 = flpm.monte_carlo(pop, mat, SurfaceLength=22.9, NumSimulations=4, Seed=2, workers=1)
    np.testing.assert_array_equal(T2['stress'], T['stress'])


def test_empty_thresholded_set(mat):
    pop = flpm.defect_population('volumetric', Size=0.01, Depth=1, Count=3, Threshold=0.05)
    T = flpm.monte_carlo(pop, mat, SurfaceLength=10, NumSimulations=2, workers=1)
    np.testing.assert_array_equal(T['stress'], [450, 450])
    assert list(T['status']) == ['noDefects', 'noDefects']


def test_input_validation(single, mat):
    bad = flpm.defect_set(0.05, -0.1, 0)
    with pytest.raises(ValueError, match='flpm:defects:depth'):
        flpm.fatigue_life(300, bad, mat)
    with pytest.raises(ValueError, match='flpm:fatigueLife:stress'):
        flpm.fatigue_life(-1, single, mat)
