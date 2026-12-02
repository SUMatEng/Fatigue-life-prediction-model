"""Additions of the refactor: R-curve length bracket, robust spliced fit, B1, severity."""
import numpy as np
import pytest
import flpm
from flpm import pores


def test_rcurve_length_choices():
    m = flpm.material('Ti64-AN')
    assert m['lRcurve'] is None                         # default: El Haddad
    assert flpm.material('Ti64-AN', lRcurve='measured')['lRcurve'] == 0.45
    assert flpm.material('Ti64-AN', lRcurve='el_haddad')['lRcurve'] is None
    assert flpm.material('Ti64-AN', lRcurve=None)['lRcurve'] is None
    assert flpm.material('AlSi10Mg-AB', lRcurve='measured')['lRcurve'] == 0.15
    assert flpm.with_rcurve(m, 0.03)['lRcurve'] == 0.03 and m['lRcurve'] is None
    L = flpm.rcurve_lengths(m, kt_fit=0.03)
    assert abs(L['el_haddad'] - 0.0765) < 1e-3          # 76.5 um (docs/MODEL.md)
    assert L['measured_low'] < L['measured'] < L['measured_high'] and L['kt_fit'] == 0.03
    assert abs(flpm.rcurve_length(flpm.with_rcurve(m, 'el_haddad')) - L['el_haddad'] * 1e-3) < 1e-15
    with pytest.raises(ValueError, match='flpm:material:lRcurve'):
        flpm.material('Ti64-AN', lRcurve='guess')
    with pytest.raises(ValueError, match='flpm:material:lRcurve'):
        flpm.material('Ti64-AN', lRcurve=-1)


def test_truncated_lognormal_does_not_cancel():
    # the spurious optimum of splicedSize.m: mu far below log(u), both CDFs round to 1
    b = np.array([0.06, 0.07]); u, t = 0.0538, 0.0748
    v = pores._log_trunc_logn(b, -7.33, 0.53, u, t)
    assert np.all(np.isfinite(v)) and np.all(v < 20)      # MATLAB's form gives about 708 per pore
    # away from the tail it equals the direct form
    from scipy import stats
    mu, sg = np.log(0.06), 0.3
    Z = stats.lognorm.cdf(t, sg, scale=np.exp(mu)) - stats.lognorm.cdf(u, sg, scale=np.exp(mu))
    np.testing.assert_allclose(pores._log_trunc_logn(b, mu, sg, u, t),
                               stats.lognorm.logpdf(b, sg, scale=np.exp(mu)) - np.log(Z), rtol=1e-12)


def test_spliced_fit_is_the_maximum():
    rs = np.random.default_rng(2)
    a = np.exp(np.log(0.03) + 0.4 * rs.standard_normal(400))
    a = np.concatenate([a, 0.06 + rs.exponential(0.01, 60)])
    f = flpm.spliced_size(a, np.median(a))
    assert f['logLik'] < 5 * a.size                     # no spurious spike
    assert np.median(a) < f['t'] < a.max()


@pytest.mark.slow
def test_b1_reported(ab_map):
    m = flpm.material('Ti64-AB')
    p = flpm.defect_population('volumetric', Size=flpm.makedist('Lognormal', mu=np.log(0.05), sigma=0.3),
                               Depth=flpm.makedist('Uniform', lower=0.03, upper=3), Count=20,
                               SizeBounds=(0.016, 0.24))
    W = flpm.weakest_link(p, m, SurfaceLength=20, Map=ab_map)
    assert W.quantile(0.01) < W.quantile(0.1) < W['median']
    P = flpm.fatigue_limit(m, Diameter=7, GaugeLength=10)
    assert P['B1']['range'] == m['dSigma_e'] and flpm.b1(P) == m['dSigma_e'] / 2
    assert 0.01 in list(P['quantiles']['probability'])


@pytest.mark.slow
def test_severity_descriptor():
    m = flpm.material('Ti64-AN')
    a = np.array([0.03, 0.1, 0.3])
    g = flpm.severity(a, mat=m, blend=None)
    s = flpm.severity(a, mat=m)
    assert np.all(np.diff(g) < 0)
    assert np.all(s < np.minimum(g, 1) + 1e-12) and np.all(s > 0)
    np.testing.assert_allclose(s, (1 + g ** -4.0) ** -0.25, rtol=1e-12)
    r = flpm.fatigue_strength(flpm.defect_set(0.1, 1.0, 0), m)['stress']
    assert abs(g[1] - r / m['dSigma_e']) < 1e-12
