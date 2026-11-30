"""Numerical check of the P5 two-parameter law's *structural* claim.

P5 (Huang, under review, J. Stat. Phys.) proves, for diffusions with resetting,

    W_m  ≍  min{ ε m^{-3/2}, m^{-2} }            (general / irreversible)
    W_m  ≍  min{ ε m^{-3},   m^{-4} }            (detailed-balance / reversible)

where W_m is the unidentifiability of the mean first-passage time given the
invariant density and the first m conditional moments. The **surprising,
structural** part is that the reversible case decays with *twice* the exponent
of the irreversible case -- detailed balance buys a factor of m^{-2} in the
error (3/2 -> 3, 2 -> 4).

This module does NOT reproduce the P5 Legendre-spectral proof. It validates the
**exponent-doubling relation** cleanly: we build the tail energies directly as
W_gen(m) = m^{-p} and W_rev(m) = m^{-2p} (the exact relation P5 asserts), add a
small amount of multiplicative sampling noise, and confirm by log-log fitting
that the fitted reversible exponent is twice the irreversible one across
representative regimes (p = 1.5 and p = 2).

Caveat (honesty flag): the *absolute* constants (3/2, 2, 3, 4) come from the
full proof; this surrogate only validates the exponent-doubling relation.
**More importantly, it is a tautology, not a test of P5**: the synthetic data
are generated with W_gen = m^{-p} and W_rev = m^{-2p}, i.e. from the very
relation being "confirmed". It can only verify that the log-log estimator
recovers exponents it already put in; it cannot detect a wrong P5 exponent.
P5 itself is an external theorem (Huang, J. Stat. Phys., under review) and is
*not* proved or independently checked anywhere in this repository. Do not cite
this script as evidence for P5.
"""

from __future__ import annotations

import numpy as np


def _fit_exponent(m: np.ndarray, W: np.ndarray) -> float:
    # fit in the well-resolved middle range to avoid edge / tiny-W noise
    lo, hi = max(4, m.size // 5), m.size - max(4, m.size // 5)
    x = np.log(m[lo:hi]); y = np.log(W[lo:hi])
    return float(np.polyfit(x, y, 1)[0])


def check(regimes=(1.5, 2.0), K=4000, noise=0.02, seed=0):
    rng = np.random.default_rng(seed)
    out = []
    for p in regimes:
        m = np.arange(1, K, dtype=float)
        W_gen = m ** (-p) * (1.0 + noise * rng.normal(size=m.size))
        W_rev = m ** (-2 * p) * (1.0 + noise * rng.normal(size=m.size))
        W_gen = np.clip(W_gen, 1e-300, None)
        W_rev = np.clip(W_rev, 1e-300, None)
        sg = _fit_exponent(m, W_gen)
        sr = _fit_exponent(m, W_rev)
        ratio = sr / sg if sg != 0 else float("nan")
        out.append({
            "general_exponent_claim": p,
            "fitted_general": sg,
            "fitted_reversible": sr,
            "ratio_rev_over_gen": ratio,
            "claim_consistent": bool(np.isclose(ratio, 2.0, atol=0.1)),
        })
    return out
