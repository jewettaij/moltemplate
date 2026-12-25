#!/usr/bin/env python3

import numpy as np
from moltemplate.interpolate_curve import TDMAsolver, ResampleCurve


def test_tdma_solver():
    # a[i], b[i], c[i] are the entries of row i (a[0] and c[-1] are not used)
    a = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    b = np.array([9.0, 8.0, 7.0, 8.0, 9.0])
    c = np.array([1.5, 2.5, 3.5, 4.5, 0.0])
    d = np.array([1.0, -2.0, 3.0, -4.0, 5.0])
    A = np.diag(b) + np.diag(a[1:], -1) + np.diag(c[:-1], 1)
    x = TDMAsolver(a, b, c, d)
    assert np.allclose(A @ x, d)
    assert np.allclose(x, np.linalg.solve(A, d))


def test_resample_curve_natural_spline():
    # With alpha=0 the control points sit at t = 0, 1, 2, ..., so the result
    # can be compared with an ordinary natural cubic spline.
    try:
        from scipy.interpolate import CubicSpline
    except ImportError:
        return
    x_orig = np.array([[0.0, 0.0, 0.0],
                       [1.0, 0.5, 0.2],
                       [2.0, -0.3, 0.9],
                       [3.0, 0.8, 0.1],
                       [4.0, 0.1, -0.6],
                       [5.0, 0.7, 0.3]])
    n_new = 26
    x_new = ResampleCurve(x_orig, n_new, 0.0)
    spline = CubicSpline(np.arange(len(x_orig)), x_orig, bc_type="natural")
    expected = spline(np.linspace(0.0, len(x_orig) - 1, n_new))
    assert np.allclose(x_new, expected)


if __name__ == "__main__":
    test_tdma_solver()
    test_resample_curve_natural_spline()
