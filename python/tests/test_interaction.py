"""Port of FlpmInteractionTest.m (FE reference values from docs/MODEL.md)."""
import numpy as np
import pytest
import flpm
from flpm import mechanics as I

PAIRS = np.array([
    [1, 1, 2.2, 0, 0, 1, 1, 1.1668, 1.1668, 1.1682, 1.1658],
    [1, 1, 2.1, 0, 0, 1, 1, 1.3044, 1.3044, 1.3045, 1.3019],
    [1, 1, 3.0, 0, 0, 1, 1, 1.0232, 1.0232, 1.0250, 1.0201],
    [1, 1, 0, 0, 0.5, 1, 1, 0.7691, 0.7691, 0.7610, 0.7610],
    [1, 1, 0, 0, 1.5, 1, 1, 0.8783, 0.8783, 0.8838, 0.8830],
    [1, 1, 1.6, 0, 0, 0.5, 0.5, 1.1262, 1.3621, 1.1388, 1.3621],
    [2, 1, 4.1, 0, 0, 2, 1, 1.2612, 1.2612, 1.2723, 1.2690],
    [2, 1, 3.05, 0, 0, 1, 1, 1.5231, 1.3963, 1.4899, 1.4283],
    [2, 1, 3.2, 0, 0, 1, 2, 1.3136, 1.1069, 1.2901, 1.1385],
    [1, 2, 1.6, 0, 0, 0.5, 1, 1.1885, 1.5243, 1.2256, 1.5573],
    [2, 1, 1.8596, 1.8596, 0, 2, 1, 1.4135, 1.4135, 1.4769, 1.4725],
    [1, 1, 2.2, 0, 1.5, 1, 1, 1.0113, 1.0113, 1.0130, 1.0121],
    [1, 1, 3.3, 0, 1.5, 2, 2, 1.0599, 1.0110, 1.0599, 1.0129],
    [1, 2, 2.3, 0, 1.0, 1, 2, 1.0777, 1.0777, 1.0699, 1.0698],
    [1, 2, 0, 0, 0.5, 1, 2, 0.7620, 0.7620, 0.7814, 0.7822],
    [3, 1, 3.9373, 0, 0.3, 0.4160, 0.4160, 1.0165, 1.0549, 1.0059, 1.0729],
    [1, 2, 2.6005, 0, 0, 0.8089, 2.4268, 1.0752, 1.0645, 1.0647, 1.0673],
    [1, 1.5, 0.6355, 0, 1.0, 0.5204, 0.5204, 1.0005, 1.0000, 1.0026, 0.8716]])  # crack 2 partly outside: no shielding credit (was 0.8817)


def _ell(s, z, ax, by, turn):
    return dict(s=s, z=z, b=min(ax, by), c=max(ax, by), tilt=turn + (by > ax) * np.pi / 2)


def pair_of(p, turn):
    R = np.array([[np.cos(turn), -np.sin(turn)], [np.sin(turn), np.cos(turn)]])
    c2 = R @ np.array([p[2], p[3]])
    g1, g2, *_ = I.pair_interaction(_ell(0, 0, p[0], p[1], turn), _ell(c2[0], c2[1], p[5], p[6], turn), p[4])
    return np.array([g1, g2])


def _S(a, s, z, y, **kw):
    d = dict(a=np.asarray(a, float), s=np.asarray(s, float), z=np.asarray(z, float), y=np.asarray(y, float))
    d.update({k: np.asarray(v, float) for k, v in kw.items()})
    return d


def test_pair_reproduces_reference():
    for k, p in enumerate(PAIRS):
        np.testing.assert_allclose(pair_of(p, 0), p[7:9], atol=2e-3, err_msg='pair %d' % (k + 1))


def test_pair_matches_fe():
    e = np.array([pair_of(p, 0) / p[9:11] - 1 for p in PAIRS])
    floored = (PAIRS[:, 7:9] == 1) & (PAIRS[:, 9:11] < 1)     # shielding not credited
    assert np.max(np.abs(e[~floored])) < 0.07
    assert abs(np.median(e[~floored])) < 0.01
    assert np.all(e[floored] > 0)                             # conservative


def test_crossed_pairs_get_no_shielding():
    # FE (Paper 1a, 2 Dec 2026): 2:1 crack over a 2:1 crack turned by 90 deg
    E = lambda s, b, c, t: dict(s=s, z=0.0, b=b, c=c, tilt=t)
    for H in (0.2, 0.5, 1.0):
        for f in (0, 0.5):
            g1, g2, *_ = I.pair_interaction(E(0, 1, 2, 0), E(2 * f, 1, 2, np.pi / 2), H)
            assert g1 >= 1 and g2 >= 1
    g1, g2, *_ = I.pair_interaction(E(0, 1, 2, 0), E(0, 1, 2, 0), 0.2)     # parallel, stacked
    assert g1 < 0.8 and g2 < 0.8
    assert I.pair_interaction(E(0, 1, 2, 0), E(0, 0.5, 1, 15 * np.pi / 180), 0.5)[0] < 1
    assert I.pair_interaction(E(0, 1, 2, 0), E(0, 0.5, 1, 30 * np.pi / 180), 0.5)[0] == 1


def test_pair_rotation_invariant():
    for p in PAIRS[[7, 8, 10, 15]]:
        np.testing.assert_allclose(pair_of(p, 0.7), pair_of(p, 0), rtol=2e-3)


def test_gap_is_shortest_distance():
    E = lambda s, z, b, c, t: dict(s=s, z=z, b=b, c=c, tilt=t)  # noqa: E731
    assert abs(I.pair_interaction(E(0, 0, 1, 2, 0), E(4.3, 0, 1, 2, 0), 0)[2] - 0.3) < 1e-3
    assert abs(I.pair_interaction(E(0, 0, 1, 2, np.pi / 2), E(2.3, 0, 1, 2, np.pi / 2), 0)[2] - 0.3) < 1e-3
    assert abs(I.pair_interaction(E(0, 0, 1, 2, 0), E(3, 0, 1, 2, 0), 0.4)[2] + 1) < 1e-9


def test_elongated_pores_differ_from_discs():
    a = np.sqrt(np.pi * 2)
    S = _S([a, a], [0, 4.2], [1e4, 1e4], [0, 0], a0=[a, a], ar0=[2, 2], tilt=[0, 0])
    tip = I.interaction_factor(S)[0]
    S['tilt'] = np.array([np.pi / 2, np.pi / 2])
    side = I.interaction_factor(S)[0]
    assert tip[0] > 1.10 and side[0] < 1.03


CLUSTERS = [([[0, 0, 0], [2.2, 0, 0], [-2.2, 0, 0]], 1.1793),
            ([[0, 0, 0], [2.2, 0, 0], [1.1, 1.9053, 0]], 1.2164),
            ([[0, 0, 0], [2.2, 0, 0], [-2.2, 0, 0], [0, 2.2, 0], [0, -2.2, 0]], 1.2318),
            ([[0, 0, 0], [2.2, 0, 0], [-1.5, 0, 0.5]], 1.2043),
            ([[0, 0, 0], [2.5, 0, 0], [-2.5, 0, 0]], 1.0661),
            ([[0, 0, 0], [2.5, 0, 0], [1.25, 2.1651, 0]], 1.0912),
            ([[0, 0, 0], [2.5, 0, 0], [-2.5, 0, 0], [0, 2.5, 0], [0, -2.5, 0]], 1.0970)]


def test_clusters_match_fe():
    for k, (X, ref) in enumerate(CLUSTERS):
        X = np.array(X, float); n = len(X)
        g = I.interaction_factor(_S(np.sqrt(np.pi) * np.ones(n), X[:, 0], 1e4 + X[:, 1], X[:, 2]))[0]
        assert abs(g[0] / ref - 1) < 0.03, 'cluster %d' % (k + 1)
    g2 = I.interaction_factor(_S(np.sqrt(np.pi) * np.ones(2), [0, 2.2], [1e4, 1e4], [0, 0]))[0]
    assert 1 + 4 * (g2[0] - 1) > 1.6


def test_neighbour_and_surface_match_fe():
    for lig, gap, ref in [(0.3, 0.2, 1.1894), (1.0, 0.2, 1.1718), (0.3, 0.5, 1.1063), (1.0, 0.5, 1.0660)]:
        z1 = 1 + lig
        g = I.interaction_factor(_S(np.sqrt(np.pi) * np.ones(2), [0, 0], [z1, z1 + 2 + gap], [0, 0]))[0]
        assert abs(g[0] / ref - 1) < 0.02


def test_cached_pair_terms():
    d = flpm.defect_set([0.05, 0.04, 0.06], [0.05, 0.08, 0.2], [0, 0.07, 0.1], Axial=[0, 0.01, 0.03],
                        Aspect=[1, 2, 1.5], Tilt=[0, 30, 80])
    S = flpm.prepare_state(d)
    g, info = I.interaction_factor(S)
    np.testing.assert_allclose(I.interaction_factor(S, info)[0], g, rtol=1e-12)
    assert info['pairs'] == 3


@pytest.fixture(scope='module')
def an():
    return flpm.material('Ti64-AN')


def _st(d, m):
    return flpm.fatigue_strength(d, m)['stress']


@pytest.mark.slow
def test_pair_passes_two_checks(an):
    a = 0.06; r = a / np.sqrt(np.pi)
    one = _st(flpm.defect_set(a, 1, 0), an)
    s = np.array([_st(flpm.defect_set([a, a], 1, [0, (2 + g) * r]), an) for g in (8, 1, 0.5, 0.2, 0.05)])
    touching = _st(flpm.defect_set([a, a], 1, [0, 2 * r]), an)
    assert abs(s[0] / one - 1) < 0.02
    assert np.all(np.diff(s[:3]) < 0)
    assert touching < 0.9 * one
    assert np.all(np.diff(s) <= 0.01 * one)
    assert np.all(s[3:] >= 0.97 * touching)
    assert abs(s[4] / touching - 1) < 0.03


@pytest.mark.slow
def test_subsurface_pore_passes_two_checks(an):
    a = 0.06; r = a / np.sqrt(np.pi)
    s = np.array([_st(flpm.defect_set(a, (1 + t) * r, 0), an) for t in (20, 1, 0.5, 0.1, 0.02)])
    deep = _st(flpm.defect_set(a, 5, 0), an)
    opn = _st(flpm.defect_set(a, r, 0), an)
    assert abs(s[0] / deep - 1) < 0.02
    assert np.all(np.diff(s[:3]) < 0)
    assert opn < 0.9 * deep
    # a crack through a thin ligament has Y = 0.72 (Ybreak): 0.65/0.72 of the open pore
    k = I.constants()
    np.testing.assert_allclose(s[3:], opn * k['Ysurface'] / k['Ybreak'], rtol=0.03)
    assert np.all(s[3:] < opn)
    np.testing.assert_allclose(np.r_[s, deep, opn], [455.72, 438.01, 414.54, 319.17, 320.90, 455.77, 356.03], rtol=2e-4)


@pytest.mark.slow
def test_stacked_pores_link_after_start(an):
    a = 0.06; r = a / np.sqrt(np.pi)
    flat = flpm.fatigue_strength(flpm.defect_set([a, a], 1, [0, 0.5 * r]), an)
    stack = flpm.fatigue_strength(flpm.defect_set([a, a], 1, [0, 0.5 * r], Axial=[0, r]), an)
    assert stack['onset'] > flat['onset']
    assert stack['stress'] >= flat['stress'] - 0.1
