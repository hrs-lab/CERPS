"""Range-scan regression tests for audit_2026-10-21 §8 (open item #5).

Pins the range-sensitive findings of the audit over parameter grids, so a
future refactor cannot silently change them:

  * §8.1  OU stationary variance vs ``zeta`` at dt=0.25: the exact transition
    gives 1 for every zeta, while Euler-Maruyama gives the analytic bias
    ``1/(1 - dt/(2 zeta))`` (+100% at zeta=0.25 ... +3.2% at zeta=4.0).
  * §8.2  explicit-Euler GRN stiffness ``dt*lambda_i`` for the paper's
    parameter sets, via the per-gene linearised upper bound
    ``lambda_i = alpha_i e^{lam_i} (1-rho_i) n/(4 s_i) - k_i``.
  * §8.3  (2026-10-25 verification) the steep Hill switch ``hill`` keeps its
    historical fast path bit-for-bit, and cannot produce 0/0 = NaN when both
    powers underflow (only reachable at ``p >~ 1200``, far beyond any
    configured switch).

Pure NumPy, no simulation, so this file is fast enough for every CI run.
"""
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from cerps.config import GRNConfig, CERPSConfig  # noqa: E402
from cerps.grn import GRN  # noqa: E402
from cerps import batch  # noqa: E402
from cerps.rates import hill  # noqa: E402

DT = 0.25
ZETA_GRID = [0.25, 0.5, 1.0, 2.0, 4.0]


def _ou_var(exact, zeta, dt=DT, n_ch=3000, n_steps=3000, seed=0):
    cfg = GRNConfig(ou_exact=exact, zeta=(zeta, zeta))
    g = GRN(cfg)
    rng = np.random.default_rng(seed)
    eta = np.zeros((n_ch, 1))
    for _ in range(n_steps):
        eta = g.ou_step(eta, dt, rng)
    return float(eta.var())


@pytest.mark.parametrize("zeta", ZETA_GRID)
def test_ou_exact_variance_is_one_over_zeta_grid(zeta):
    """§8.1: exact OU -> unit stationary variance for every relaxation time."""
    v = _ou_var(True, zeta)
    assert abs(v - 1.0) < 0.06, (zeta, v)


@pytest.mark.parametrize("zeta", ZETA_GRID)
def test_ou_euler_variance_matches_analytic_bias_over_zeta_grid(zeta):
    """§8.1: Euler bias 1/(1-dt/2 zeta) reproduced at every zeta (+100% ... +3.2%)."""
    v = _ou_var(False, zeta)
    bias = 1.0 / (1.0 - DT / (2.0 * zeta))
    assert abs(v / bias - 1.0) < 0.05, (zeta, v, bias)


def _stiff(**kw):
    return batch.grn_stiffness(CERPSConfig(grn=GRNConfig(**kw)))


@pytest.mark.parametrize("kw,expected", [
    (dict(), 0.9535),                            # default (symmetric)
    (dict(alpha=(1.0, 1.0)), 2.759),             # Fig.4 alpha=1.0
    (dict(s_self=(0.3, 0.3)), 1.756),            # small self-threshold
    (dict(s_self=(0.55, 0.5)), 0.9535),          # Fig10 s1=0.55 (gene 2 binds)
    (dict(alpha=(0.44, 0.4)), 1.074),            # Fig10 alpha1=0.44 (crosses 1)
    (dict(k_deg=(1.1, 1.0)), 0.9535),            # Fig10 k1=1.1 (gene 2 binds)
    (dict(rho=(0.11, 0.1)), 0.9535),             # Fig10 rho1=0.11 (gene 2 binds)
])
def test_grn_stiffness_matches_audit_range_scan(kw, expected):
    """§8.2: per-gene stiffness bound reproduces the audit table exactly."""
    assert _stiff(**kw) == pytest.approx(expected, rel=2e-3)


def test_grn_stiffness_crosses_unity_only_where_audit_says():
    """§8.2: only alpha=1.0 / s=0.3 / alpha1=0.44 exceed dt*lambda = 1."""
    over = {name: _stiff(**kw) for name, kw in [
        ("default", dict()), ("alpha1.0", dict(alpha=(1.0, 1.0))),
        ("s0.3", dict(s_self=(0.3, 0.3))), ("s10.55", dict(s_self=(0.55, 0.5))),
        ("alpha10.44", dict(alpha=(0.44, 0.4))),
        ("k11.1", dict(k_deg=(1.1, 1.0))), ("rho10.11", dict(rho=(0.11, 0.1))),
    ] if _stiff(**kw) > 1.0}
    assert set(over) == {"alpha1.0", "s0.3", "alpha10.44"}, over


def test_hill_switch_fast_path_is_historical_formula():
    """§8.3: for every configured exponent the ratio is the naive formula
    bit-for-bit (no silent numeric drift in the guarded fast path)."""
    rng = np.random.default_rng(5)
    v = rng.uniform(0.0, 3.0, size=2000)
    for K in (0.25, 0.125, 0.5, 0.0625):
        for p in (12.0, 40.0):
            got = hill(v, K, p)
            want = v ** p / (K ** p + v ** p)
            assert np.array_equal(got, want), (K, p)


def test_hill_switch_no_nan_when_both_powers_underflow():
    """§8.3: at p >~ 1200 both v^p and K^p underflow (and v > 1 overflows);
    the naive form is 0/0 or inf/inf = NaN, the guarded form returns the
    correct 0 / 1 / 1-2 limits."""
    v = np.array([0.05, 0.25, 0.30, 1.20])
    got = hill(v, 0.25, 2000.0)
    assert np.all(np.isfinite(got)), got
    assert got[0] == 0.0            # v < K
    assert got[2] == 1.0            # v > K, both powers underflowed
    assert got[3] == 1.0            # v > 1: v^p = +inf, K^p = 0 -> inf/inf
    assert hill(0.25, 0.25, 2000.0) == 0.5          # v == K -> 1/2
    # the guard is inert in every configured regime
    assert hill(0.30, 0.25, 12.0) == pytest.approx(
        0.30 ** 12 / (0.25 ** 12 + 0.30 ** 12))


if __name__ == "__main__":
    import pytest
    raise SystemExit(pytest.main([__file__, "-q"]))
