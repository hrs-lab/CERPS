"""Regression tests for the 2026-11-30 first-principles audit.

These tests target defects that were found by independent derivation and
numerical checking, not by the repository's own test suite:

1. ``_trunc_normal`` collapsed to a point mass for targets far below the
   mode (phi=0.02, sd=0.3) because the bisection bracket could not contain
   the root and the rejection fallback overwrote every pending draw.
2. ``rates.rates`` used ``div_count + 1`` for senescence even though the
   simulator increments by ``1 - H_S(S)``; a cell that had just become
   stem-like at div_count=14 was killed at the next mitosis.
3. ``fisher_identifiability`` accepted a weight vector without specifying
   whether it was precision (1/sigma^2) or inverse std (1/sigma).  The two
   differ by a square and can change the reported rank.
"""

import numpy as np

from cerps.config import GRNConfig, RatesConfig
from cerps.epigenetics import _trunc_normal
from cerps.grn import GRN
from cerps.rates import rates
from cerps_idb import fisher_local as FL


def test_truncated_normal_has_nonzero_variance_in_far_tail():
    rng = np.random.default_rng(0)
    # phi=0.02 is far below the mode of N(mu, 0.3) on [0,1]; the old code
    # returned 0.02 for every draw (variance exactly zero).
    v = _trunc_normal(np.full(50000, 0.02), 0.3, rng)
    assert abs(v.mean() - 0.02) < 0.0015
    # exact variance of the mean-matched truncated law is ~3.97e-4
    assert 1.5e-4 < v.var() < 6.5e-4
    assert np.mean(v == 0.02) < 1e-3
    assert v.min() >= 0.0 and v.max() <= 1.0

    # central target: Var = 0.5*0.5/(1+? ) for N(0.5,0.5) truncated at 0/1
    # is 0.0728; this guards against over-correcting the mean.
    w = _trunc_normal(np.full(50000, 0.5), 0.5, rng)
    assert abs(w.mean() - 0.5) < 0.002
    assert 0.065 < w.var() < 0.080


def test_senescence_uses_the_actual_increment():
    grn = GRN(GRNConfig())
    cfg = RatesConfig(rate_mode="continuous")
    # stem-like: H_S ~ 1, so the simulator increments by (1-H_S) ~ 0.  A
    # counter already at 14.9 must NOT be flagged as senescent.
    x_sc = np.array([[2.0, 2.0]])
    _, _, _, _, sen_sc = rates(
        grn, x_sc, np.zeros_like(x_sc), cfg,
        div_count=np.array([14.9]), Q_soft=0.0)
    assert not bool(sen_sc[0])
    # TA-like: H_S ~ 0, increment ~1; 14 + 1 = 15 reaches max_div_ta.
    x_ta = np.array([[0.0, 0.0]])
    _, _, _, _, sen_ta = rates(
        grn, x_ta, np.zeros_like(x_ta), cfg,
        div_count=np.array([14.0]), Q_soft=0.0)
    assert bool(sen_ta[0])


class _LinearForward:
    """Two-parameter linear summary: y = [theta0, 2 theta1]."""

    param_names = ["a", "b"]
    block_names = ["y"]

    def __call__(self, theta, seed=None):
        theta = np.asarray(theta, float)
        return {"y": np.array([theta[0], 2.0 * theta[1]])}


def test_fisher_weight_is_precision_not_inverse_std():
    fm = _LinearForward()
    truth = np.array([0.0, 0.0])
    # J = diag(1, 2); with precision weights (1/4, 1/9) F = diag(1/4, 4/9).
    f_prec = FL.fisher_identifiability(
        fm, truth, weight=np.array([0.25, 1.0 / 9.0]))
    assert np.allclose(f_prec["fisher"], np.diag([0.25, 4.0 / 9.0]))
    # Passing inverse std (1/2, 1/3) with weight_is_std=True must square them.
    f_std = FL.fisher_identifiability(
        fm, truth, weight=np.array([0.5, 1.0 / 3.0]), weight_is_std=True)
    assert np.allclose(f_std["fisher"], f_prec["fisher"])
    # The old (wrong) interpretation treated 1/std as precision:
    # F = diag(1/2, 4/3), visibly different.
    f_old = FL.fisher_identifiability(
        fm, truth, weight=np.array([0.5, 1.0 / 3.0]))
    assert not np.allclose(f_old["fisher"], f_prec["fisher"])
