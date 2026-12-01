import os
import sys
import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import flpm  # noqa: E402


def close(actual, expected, rtol=0.0, atol=0.0):
    a = np.asarray(actual, float); e = np.asarray(expected, float)
    assert a.shape == e.shape or a.size == e.size, (a.shape, e.shape)
    np.testing.assert_allclose(a.ravel(), e.ravel(), rtol=rtol, atol=atol)


def state(a, z, s=None):
    a = np.asarray(a, float).ravel(); n = a.size
    s = np.zeros(n) if s is None else np.asarray(s, float).ravel()
    return dict(a=a, z=np.asarray(z, float).ravel(), s=s, y=np.zeros(n), ext=np.zeros(n),
                id=np.arange(1, n + 1), dK=np.zeros(n))


@pytest.fixture
def ti64ab():
    return flpm.material('Ti64-AB')


@pytest.fixture(scope='session')
def ab_map():
    return flpm.arrest_map(flpm.material('Ti64-AB'), None, SizeRange=(0.015, 0.25), NumSizes=24)
