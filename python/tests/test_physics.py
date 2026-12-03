"""Port of tests/FlpmPhysicsTest.m, FlpmShapeTest.m, FlpmFlatDiskTest.m, FlpmRCurveTest.m."""
import numpy as np
import pytest
import flpm
from flpm import mechanics as I
from conftest import close, state


# ---- FlpmPhysicsTest ----------------------------------------------------------
def test_newman_closure_ratio():
    assert abs(float(I.newman_u(0.1, 2.73)) - 0.782309004496420) < 1e-12
    assert float(I.newman_u(0.7, 2.73)) <= 1


def test_murakami_internal_and_surface():
    a = 0.05e-3; r = a / np.sqrt(np.pi)
    S = state([a, a, a], [1e-3, r, 0])
    Y, A, cls, _ = I.stress_intensity(S)
    assert list(cls) == [0, 2, 2]
    assert np.allclose(Y, [0.5, 0.65, 0.65], rtol=0, atol=1e-15)
    close(A[0], a, rtol=1e-12); close(A[1], a, rtol=1e-12); close(A[2], a / np.sqrt(2), rtol=1e-12)


def test_sub_surface_pore_stays_internal():
    a = 0.05e-3; r = a / np.sqrt(np.pi)
    S = state([a, a, a], [1.01 * r, 1.5 * r, 3 * r], [0, 1e-2, 2e-2])
    Y, A, cls, _ = I.stress_intensity(S)
    assert list(cls) == [0, 0, 0]
    assert np.allclose(Y, 0.5)
    close(A, [a, a, a], rtol=1e-12)
    g = I.interaction_factor(S)[0]
    assert np.all(np.diff(g) < 0) and 1 < g[2] < 1.01
    F = I.surface_factor([0.1, 0.2, 0.5, 1.25], [1, 1, 1, 1], [1, 1, 1, 1])[0]
    close(F, [1.271, 1.153, 1.053, 1.013], rtol=0.01)
    F = I.surface_factor([0.2, 0.2], [2, 1], [1, 2])[0]
    close(F, [1.263, 1.122], rtol=0.04)
    assert list(I.surface_factor([0, -0.3], [1, 1], [1, 1])[0]) == [1, 1]


def test_surface_area_decreases_as_centre_rises():
    a = 0.05e-3; r = a / np.sqrt(np.pi)
    z = np.linspace(r, 0, 20)
    A = I.stress_intensity(state(a * np.ones(20), z))[1]
    assert np.all(np.diff(A) < 0)


def test_no_specimen_dimension(ti64ab):
    d1 = flpm.defect_set([0.06, 0.05], [0.2, 0.25], [0, 0.12])
    d2 = flpm.defect_set([0.06, 0.05], [0.2, 0.25], np.array([0, 0.12]) + 1234.5)
    close(flpm.fatigue_life(300, d2, ti64ab)['N'], flpm.fatigue_life(300, d1, ti64ab)['N'], rtol=1e-12)


def test_roughness_shielding_factor():
    YR, sa = flpm.roughness_shielding(0.010, 0.100)
    assert abs(YR - 1.032170528546519) < 1e-12
    assert abs(sa - 0.1 * (2.97 * 0.1 - 3.51 * 0.01 - 9.74 * 0.001)) < 1e-15
    assert abs(flpm.roughness_shielding(0.05, 0.1)[1] - 0.038) < 1e-15
    assert flpm.roughness_shielding(np.array([0.01, 0.02, 0.05]), 0.1)[0].shape == (3,)


def test_link_up_and_recharacterisation():
    a1 = 0.06e-3; a2 = 0.04e-3; r1 = a1 / np.sqrt(np.pi); r2 = a2 / np.sqrt(np.pi)
    d = r1 + r2 - 0.1 * r2
    S = state([a1, a2], [0.5e-3, 0.5e-3], [0, d])
    S['ext'] = np.array([2e-6, 5e-6]); S['dK'] = np.array([2.0, 1.0])
    M, merged = I.coalesce(S)
    assert merged
    be = np.arcsin((r1 - r2) / d)
    hull = (r1 + r2) * d * np.cos(be) + r1 ** 2 * (np.pi / 2 + be) + r2 ** 2 * (np.pi / 2 - be)
    close(M['a'], np.sqrt(hull), rtol=1e-3)
    c = (2 * r1 + 2 * r2 - 0.1 * r2) / 2
    close(M['s'], -r1 + c, rtol=1e-12)
    close(M['ar0'], c / r1, rtol=1e-12)
    assert M['ext'][0] == 5e-6 and M['id'][0] == 1
    close(I.stress_intensity(M)[0], 0.5 * 1.07, rtol=1e-12)
    S = state([a1, a2], [0.5e-3, 0.5e-3], [0, r1 + r2 + 0.05 * r2])
    assert not I.coalesce(S)[1]


def test_merged_defect_matches_fe():
    S = state(np.sqrt(np.pi) * np.array([1, 1]), [50, 50], [0, 2])
    M = I.coalesce(S)[0]
    Y, A, _, _ = I.stress_intensity(M)
    close(Y * np.sqrt(np.pi * A), 1.570, rtol=0.02)
    S = state(np.sqrt(np.pi) * np.array([1, 0.5]), [50, 50], [0, 1.5])
    M = I.coalesce(S)[0]
    Y, A, _, _ = I.stress_intensity(M)
    close(Y * np.sqrt(np.pi * A), 1.381, rtol=0.02)


def test_link_up_needs_aligned_planes_and_growth():
    a = 0.05e-3; r = a / np.sqrt(np.pi)
    S = state([a, a], [0.5e-3, 0.5e-3], [0, 1.5 * r])
    S['y'] = np.array([0, 1.9 * r])
    assert not I.coalesce(S)[1]
    S['ext'] = np.array([0, 1e-9])
    M, merged = I.coalesce(S)
    assert merged
    close(M['y'], 0.95 * r, rtol=1e-12)
    S['y'] = np.array([0, 2.1 * r])
    assert not I.coalesce(S)[1]


def test_coalescence_is_transitive():
    a = 0.05e-3; r = a / np.sqrt(np.pi); d = 1.9 * r
    S = state([a, a, a], [1e-3] * 3, [0, d, 2 * d])
    S['dK'] = np.array([1.0, 3.0, 2.0])
    M = I.coalesce(S)[0]
    assert M['a'].size == 1 and M['id'][0] == 2
    close(M['a'], np.sqrt(np.pi * r ** 2 + 2 * r * 2 * d), rtol=1e-3)


def test_penny_crack_stress_field():
    ps = I.penny_stress
    assert np.allclose(ps([0, 0.5, 0.9], [0, 0, 0]), -1, atol=1e-12)
    rho = np.array([1.2, 2, 5])
    close(ps(rho, 0 * rho), (2 / np.pi) * (1 / np.sqrt(rho ** 2 - 1) - np.arcsin(1 / rho)), rtol=1e-10)
    z = np.array([0.3, 1, 3])
    close(ps(0 * z, z), -(2 / np.pi) * (np.arctan(1 / z) - z * (z ** 2 - 1) / (1 + z ** 2) ** 2), rtol=1e-10)
    close(ps(2, 1e-7), ps(2, 0), rtol=1e-5)


def test_interaction_factor_values():
    a = np.sqrt(np.pi)

    def st(s, y):
        return dict(a=np.array([a, a]), s=np.array(s, float), z=np.array([1e4, 1e4]), y=np.array(y, float))
    close(I.interaction_factor(st([0, 2.1], [0, 0]))[0], [1.296, 1.296], rtol=0.01)
    close(I.interaction_factor(st([0, 2.5], [0, 0]))[0][0], 1.064, rtol=0.01)
    close(I.interaction_factor(st([0, 0], [0, 0.5]))[0][0], 0.768, rtol=0.01)
    assert np.allclose(I.interaction_factor(st([0, 30], [0, 0]))[0], 1, atol=1e-9)
    S = st([0, 2.3], [0, 0.4]); S2 = {k: 1e-4 * v for k, v in S.items()}
    close(I.interaction_factor(S2)[0], I.interaction_factor(S)[0], rtol=1e-9)


def test_newman_vectorised():
    R = np.array([-1, -0.2, 0, 0.1, 0.5, 0.8])
    U = I.newman_u(R, 2.73)
    for k, Rk in enumerate(R):
        close(U[k], I.newman_u(Rk, 2.73, 0.2 if Rk > 0 else 0.3), rtol=1e-12)


def test_residual_stress_shifts_mean_stress(ti64ab):
    d = flpm.defect_set(0.06, 0.03, 0)
    s0 = flpm.fatigue_strength(d, ti64ab, flpm.options())['stress']
    z0 = flpm.fatigue_strength(d, ti64ab, flpm.options(ResidualStress=lambda z: 0 * z))['stress']
    assert abs(z0 - s0) <= 0.06
    sc = flpm.fatigue_strength(d, ti64ab, flpm.options(ResidualStress=lambda z: -200 + 0 * z))['stress']
    st = flpm.fatigue_strength(d, ti64ab, flpm.options(ResidualStress=lambda z: 200 + 0 * z))['stress']
    assert sc > s0 > st


def test_no_coalescence_when_apart():
    a = 0.05e-3
    M, merged = I.coalesce(state([a, a], [1e-3, 1e-3], [0, 3 * a]))
    assert not merged and M['a'].size == 2


# ---- FlpmShapeTest ---------------------------------------------------------------
def test_irwin_shape_factor():
    d = flpm.defect_set([0.05] * 4, 5, 0, Aspect=[1, 2, 5, 10])
    Y = I.stress_intensity(flpm.prepare_state(d))[0]
    assert np.allclose(Y / 0.5, [1, 1.0907, 1.0000, 0.8694], atol=2e-4)
    Y2 = I.stress_intensity(flpm.prepare_state(flpm.defect_set(0.05, 5, 0, Aspect=0.5)))[0]
    close(Y2, Y[1], rtol=1e-12)


def test_tilt_decides_the_ligament(ti64ab):
    d = flpm.defect_set([0.06, 0.06], 0.065, [0, 5], Aspect=3, Tilt=[0, 90])
    S = flpm.prepare_state(d)
    assert list(I.stress_intensity(S)[2]) == [0, 0]
    g = I.interaction_factor(S)[0]
    assert g[1] > g[0]
    a = flpm.fatigue_strength(flpm.defect_set(0.06, 0.065, 0, Aspect=3, Tilt=0), ti64ab)
    b = flpm.fatigue_strength(flpm.defect_set(0.06, 0.065, 0, Aspect=3, Tilt=90), ti64ab)
    assert b['stress'] < a['stress']


def test_disc_is_unchanged(ti64ab):
    a = flpm.fatigue_strength(flpm.defect_set(0.06, 0.3, 0), ti64ab)
    b = flpm.fatigue_strength(flpm.defect_set(0.06, 0.3, 0, Aspect=1, Tilt=40), ti64ab)
    close(a['stress'], b['stress'], rtol=1e-9)


def test_crack_rounds_as_it_grows(ti64ab):
    r = flpm.fatigue_life(600, flpm.defect_set(0.08, 2, 0, Aspect=4), ti64ab)
    assert np.isfinite(r['N']) and 1 <= r['final']['aspect'][0] < 1.5


def test_ellipses_touch_along_their_long_axes():
    a = 0.05e-3; r = a / np.sqrt(np.pi)
    S = dict(a=np.array([a, a]), z=np.array([1e-3, 1e-3]), s=np.array([0, 3 * r]), y=np.zeros(2),
             ext=np.zeros(2), id=np.array([1, 2]), dK=np.ones(2))
    S['a0'] = S['a'].copy(); S['ar0'] = np.array([4.0, 4.0]); S['tilt'] = np.zeros(2)
    M, merged = I.coalesce(S)
    assert merged
    close(M['ar0'], (3 * r + 4 * r) / r, rtol=1e-9)
    S['tilt'] = np.array([np.pi / 2, np.pi / 2])
    assert not I.coalesce(S)[1]


def test_stress_follows_the_crack_front():
    R = 3.5
    B = flpm.body('roundBar', Diameter=2 * R, Loading='rotatingBending')
    S = flpm.prepare_state(flpm.defect_set(0.2, 1, 0))
    r = 0.2 / np.sqrt(np.pi)
    close(I.local_stress(S, B['stressField']), 1 - (1 - 2 / 3 * r) / R, rtol=1e-12)
    assert I.local_stress(S, None)[0] == 1


def test_finite_section_correction():
    D = 8e-3
    S = flpm.prepare_state(flpm.defect_set([0.01, 2 * np.sqrt(np.pi)], [0, 0], 0))
    Y, _, _, fw = I.stress_intensity(S, D)
    assert abs(fw[0] - 1) < 2e-3 and abs(fw[1] - 1.332) < 2e-3
    close(Y[1], 0.65 * fw[1], rtol=1e-12)
    S = flpm.prepare_state(flpm.defect_set(1.5 * np.sqrt(np.pi), 4, 0))
    _, _, cls, fw = I.stress_intensity(S, D)
    assert cls[0] == 0 and abs(fw[0] - 1.0320) < 1e-3
    assert I.stress_intensity(S)[3][0] == 1


def test_finite_section_shortens_the_life(ti64ab):
    d = flpm.defect_set(0.08, 0, 0)
    h = flpm.fatigue_life(400, d, ti64ab)
    b = flpm.fatigue_life(400, d, ti64ab, flpm.options(Body=flpm.body('roundBar', Diameter=5)))
    assert b['N'] < h['N']


def test_population_with_aspect(ti64ab):
    pop = flpm.defect_population('volumetric', Size=flpm.makedist('Lognormal', mu=np.log(0.05), sigma=0.2),
                                 Depth=flpm.makedist('Uniform', lower=0.05, upper=3),
                                 Aspect=flpm.makedist('Uniform', lower=1, upper=4),
                                 Tilt=flpm.makedist('Uniform', lower=0, upper=180), Count=40)
    s = flpm.sample_population(pop, SurfaceLength=20, simulation=1)
    assert s['aspect'].size == 40 and s['aspect'].min() >= 1 and s['aspect'].max() <= 4
    assert flpm.fatigue_strength(s, ti64ab)['converged']


# ---- FlpmFlatDiskTest ------------------------------------------------------------
def test_extension_is_front_advance(ti64ab):
    a0 = 0.08
    st = flpm.defect_set(a0, 2, 0)
    r = flpm.fatigue_strength(st, ti64ab)
    out = flpm.fatigue_life(1.3 * r['stress'], st, ti64ab)
    assert out['final']['size'][0] > 1.5 * a0
    close(out['final']['extension'], (out['final']['size'] - a0) / np.sqrt(np.pi), rtol=1e-9)


def test_extension_of_an_ellipse(ti64ab):
    a0 = 0.08; ar = 3
    st = flpm.defect_set(a0, 2, 0, Aspect=ar)
    r = flpm.fatigue_strength(st, ti64ab)
    out = flpm.fatigue_life(1.3 * r['stress'], st, ti64ab)
    b0 = a0 / np.sqrt(np.pi * ar); c0 = ar * b0; e = out['final']['extension'][0]
    close(np.pi * (b0 + e) * (c0 + e), out['final']['size'][0] ** 2, rtol=1e-9)


def test_k_factor_scales_the_strength(ti64ab):
    # a factor f on K divides the onset stress by f; the limit lies between
    # 1/f and 1 because the factor decays while the threshold builds up
    d0 = flpm.defect_set(0.08, 2, 0)
    d1 = flpm.defect_set(0.08, 2, 0, KFactor=1.10)
    s1 = flpm.fatigue_strength(d0, ti64ab)
    s2 = flpm.fatigue_strength(d1, ti64ab)
    assert s1['stress'] / 1.10 * (1 - 2e-3) <= s2['stress'] < s1['stress']
    Y0 = I.stress_intensity(flpm.prepare_state(d0))[0]
    np.testing.assert_allclose(I.stress_intensity(flpm.prepare_state(d1))[0], 1.10 * Y0, rtol=1e-12)
    with pytest.raises(ValueError, match='flpm:defects:kfactor'):
        flpm.fatigue_life(100, dict(size=0.08, depth=2, position=0, kfactor=-1), ti64ab)


def test_load_ratio_follows_closure():
    # R < 0: only the tensile part of the cycle opens a crack without a wake,
    # and dKth,lc scales with Newman's closure ratio. R = 0.1 is the reference.
    mat = flpm.material('AlSi10Mg-AB', dKth_lc=1.26)   # reference values computed before dKth_lc 2.2 (3 Dec 2026)
    d = flpm.defect_set(0.5, 3, 0)
    s01 = flpm.fatigue_strength(d, mat, flpm.options(LoadRatio=0.1))
    sm1 = flpm.fatigue_strength(d, mat, flpm.options(LoadRatio=-1))
    s0 = flpm.fatigue_strength(d, mat, flpm.options(LoadRatio=0))
    close(sm1['onset'], 2 * s0['onset'], rtol=1e-9)
    close(s01['onset'], s0['onset'], rtol=1e-9)
    u = I.newman_u(0.1, mat['alpha']) / I.newman_u(-1, mat['alpha'])
    close(sm1['stress'] / s01['stress'], u, rtol=0.03)
    close([s01['onset'], sm1['onset'], s01['stress'], sm1['stress']], [51.965136, 103.930273, 58.298, 114.567], rtol=1e-5)
    m2 = flpm.material('AlSi10Mg-AB', Rref=-1, dKth_lc=1.26)
    assert flpm.fatigue_strength(d, m2, flpm.options(LoadRatio=-1))['stress'] <= sm1['stress'] + 0.1
    mat = flpm.material('Ti64-AN')
    d = flpm.defect_set(0.1, 3, 0)
    a = flpm.fatigue_strength(d, mat, flpm.options(LoadRatio=0.1))['stress']
    b = flpm.fatigue_strength(d, mat, flpm.options(LoadRatio=-1))['stress']
    assert 1.35 < b / a < 2 and abs(b / a - 1.6669) < 1e-3


def test_smooth_blunt_void():
    # K/K_rule = [1 + (es/e)^p]^(-1/(2p)), es = 0.385/Kt^2; Octave reference 3 Dec 2026
    M = flpm.mechanics
    assert np.allclose(M.blunt_kt([0.25, 0.5, 1, 2, np.nan]), [5.4965, 3.3034, 2.18, 1.6045, np.inf], atol=1e-4)
    assert np.allclose(M.blunt_factor([0.01, 0.1, 0.5, 5], 2.18), [0.348698, 0.859081, 0.988071, 0.999775], atol=1e-6)
    assert M.blunt_factor(0.01, np.inf) == 1
    g = M.blunt_factor([1e-4, 4e-4], 2.18)
    assert abs(g[1] / g[0] - 2) < 2e-3
    mat = flpm.material('AlSi10Mg-AB', dKth_lc=1.26)   # Octave reference values computed with the earlier 1.26
    s = lambda a, **kw: flpm.fatigue_strength(flpm.defect_set(a, 3, 0, **kw), mat)['stress']
    for got, ref in [(s(0.18008), 93.576512), (s(0.18008, Kt=np.inf), 93.576512), (s(0.18008, Kt=2.18), 96.232828),
                     (s(0.8, Kt=2.18), 59.177016), (s(0.8, Kt=1.6), 74.681059)]:
        assert abs(got / ref - 1) < 1e-6
    mat = flpm.material('Ti64-AN'); a = 0.1; r = a / np.sqrt(np.pi)
    assert abs(flpm.fatigue_strength(flpm.defect_set(a, 0, 0, Kt=2.18), mat)['stress'] / 343.286179 - 1) < 1e-6
    assert abs(flpm.fatigue_strength(flpm.defect_set([a, a], 3, [0, 2.2 * r], Kt=2.18), mat)['stress'] / 293.256011 - 1) < 1e-6
    S = flpm.prepare_state(flpm.defect_set([0.1, 0.1], [3, 0.01], [0, 5], Kt=2.18, Shielding=[np.nan, 1]))
    assert S['kt'][0] == 2.18 and np.isinf(S['kt'][1])
    with pytest.raises(ValueError):
        flpm.prepare_state(flpm.defect_set(0.1, 3, 0, Kt=0.5))


def test_irregular_factor_decays_with_growth():
    # f(e) = 1 + (f - 1)(1 - e/L), L = max(0.3, 2 (f - 1.05)), e = relative
    # growth of sqrt(area); 1 beyond L
    f0 = np.array([1.10, 1.25, 1.38])
    L = np.array([0.3, 0.4, 0.66])
    S = flpm.prepare_state(flpm.defect_set(0.08 * np.ones(3), 2, [0, 5, 10], KFactor=f0))
    Y0 = I.stress_intensity(S)[0] / f0
    for e in (0, 0.15, 0.3, 0.5, 0.7):
        T = dict(S, a=S['a0'] * (1 + e))
        ref = 1 + (f0 - 1) * np.maximum(1 - e / L, 0)
        np.testing.assert_allclose(I.stress_intensity(T)[0] / Y0, ref, rtol=1e-12)


def test_break_through_raises_y():
    # a sub-surface pore that has grown through its ligament has Y = 0.72; a
    # defect open to the surface from the start 0.65
    k = I.constants()
    assert k['Ybreak'] == 0.72
    r = 0.05 / np.sqrt(np.pi)
    S = flpm.prepare_state(flpm.defect_set([0.05, 0.05], [1.3 * r, 0.5 * r], [0, 5]))
    np.testing.assert_array_equal(S['sub0'], [True, False])
    Y, _, cls, _ = I.stress_intensity(S)
    np.testing.assert_array_equal(cls, [0, 2])
    np.testing.assert_allclose(Y, [k['Yinternal'], k['Ysurface']], rtol=1e-12)
    Y, _, cls, _ = I.stress_intensity(dict(S, a=1.5 * S['a']))
    np.testing.assert_array_equal(cls, [2, 2])
    np.testing.assert_allclose(Y, [k['Ybreak'], k['Ysurface']], rtol=1e-12)


# ---- FlpmRCurveTest ---------------------------------------------------------------
def test_strength_is_smooth_in_defect_size():
    mat = flpm.material('Ti64-AN')
    a = np.logspace(np.log10(0.012), np.log10(0.3), 12)
    s = np.array([flpm.fatigue_strength(flpm.defect_set(ak, 3, 0), mat)['stress'] for ak in a])
    slope = np.diff(np.log(s)) / np.diff(np.log(a))
    assert np.all(slope < 0) and np.all(slope > -0.5 - 1e-3)
    assert np.max(np.abs(np.diff(slope))) < 0.08
    on = mat['dKth_eff'] / (0.5 * np.sqrt(np.pi * a * 1e-3))
    assert np.all(s > on)
    assert mat['lRcurve'] is None      # default: difference of the El Haddad lengths
    l = ((mat['dKth_lc'] / (0.65 * mat['dSigma_e'])) ** 2 - (mat['dKth_eff'] / (0.65 * mat['dSigma_e'])) ** 2) / np.pi
    e = np.concatenate([[0], np.logspace(-10, -2, 4000)])
    Kth = mat['dKth_eff'] + (mat['dKth_lc'] - mat['dKth_eff']) * (1 - np.exp(-np.sqrt(e / l)))
    ref = np.array([np.max(Kth / (0.5 * np.sqrt(np.pi * (aj * 1e-3 + np.sqrt(np.pi) * e)))) for aj in a])
    close(s, ref, rtol=0.05)


def test_measured_length_is_used():
    d = flpm.defect_set(0.1, 3, 0)
    mat = flpm.material('Ti64-AN')
    assert mat['lRcurve'] is None and flpm.material('AlSi10Mg-AB')['lRcurve'] is None
    sEH = flpm.fatigue_strength(d, mat)['stress']
    sMeas = flpm.fatigue_strength(d, flpm.material('Ti64-AN', lRcurve='measured'))['stress']
    sLong = flpm.fatigue_strength(d, flpm.material('Ti64-AN', lRcurve=0.90))['stress']
    assert sEH > sMeas > sLong
    assert flpm.material('Ti64-AN', lRcurve='measured')['lRcurve'] == 0.45


def test_k_factor_in_populations(ti64ab):
    k = flpm.mechanics.constants()
    assert k['Kirregular'] == 1.25
    args = dict(Size=flpm.makedist('Lognormal', mu=np.log(0.05), sigma=0.25),
                Depth=flpm.makedist('Uniform', lower=0.2, upper=3), Count=20)
    p0 = flpm.defect_population('volumetric', **args)
    p1 = flpm.defect_population('volumetric', **args, KFactor=k['Kirregular'])
    assert p0['kFactor'] == 1
    s0 = flpm.sample_population(p0, simulation=1, SurfaceLength=20)
    s1 = flpm.sample_population(p1, simulation=1, SurfaceLength=20)
    assert 'kfactor' not in s0
    np.testing.assert_array_equal(s1['kfactor'], 1.25 * np.ones(s1['size'].size))


def test_irregular_pores_from_xct():
    import pandas as pd
    rs = np.random.default_rng(3)
    n = 60
    rho = 3.4 * np.sqrt(rs.random(n)); th = 2 * np.pi * rs.random(n)
    T = pd.DataFrame(dict(x=rho * np.cos(th), y=rho * np.sin(th), z=5 * rs.random(n),
                          sqrtArea=0.02 + 0.02 * rs.random(n)))
    p0 = flpm.pores_from_xct(T, 7, ScanLength=5, Threshold=0.03)
    p1 = flpm.pores_from_xct(T, 7, ScanLength=5, Threshold=0.03, Irregular=True)
    assert p0['kFactor'] == 1 and 'kfactor' not in p0['measured']
    assert p1['kFactor'] == 1.25
    np.testing.assert_array_equal(p1['measured']['kfactor'], 1.25 * np.ones(p1['measured']['size'].size))
    p2 = flpm.pores_from_xct(T, 7, ScanLength=5, Threshold=0.03, Irregular=True, Solidity=0.85)
    assert abs(p2['kFactor'] - 1.20) < 1e-12


def test_irregular_factor_follows_solidity():
    # FE of 47 voids (Paper 1a): K excess about 1.05 + (1 - S)
    f = flpm.mechanics.irregular_factor([1, 0.95, 0.9, 0.8, np.nan])
    np.testing.assert_allclose(f, [1.05, 1.10, 1.15, 1.25, 1.25], atol=1e-12)
    assert flpm.mechanics.irregular_factor() == 1.25
    with pytest.raises(ValueError, match='solidity'):
        flpm.mechanics.irregular_factor(1.2)
