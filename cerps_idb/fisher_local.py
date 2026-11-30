"""Local (Fisher) identifiability via numerical Jacobian + profile likelihood.

Computes the local Fisher information ``F = J^T W J`` at a truth point and its
rank / smallest singular value, flagging which parameters are locally
identifiable. This is the *local* analogue of the global recovery benchmark and
connects to direction 01 (minimal observation) and P5.
"""

from __future__ import annotations

import numpy as np

from . import summaries as S


def _adaptive_h(theta_true, prior_lb=None, prior_ub=None, h_floor=1e-3, frac=0.01):
    """Per-parameter finite-difference step: 1% of prior width, floored."""
    if prior_lb is None or prior_ub is None:
        return np.full(len(theta_true), h_floor)
    width = np.asarray(prior_ub, dtype=float) - np.asarray(prior_lb, dtype=float)
    width[width <= 0] = 1.0
    return np.maximum(frac * width, h_floor)


def jacobian(fm, theta_true, suite=None, h=1e-3, n_seed=4,
             prior_lb=None, prior_ub=None):
    """Central-difference Jacobian of the (mean) summary vector w.r.t. theta.

    For a *stochastic* simulator, evaluating the central difference at a single
    seed can collapse to zero: both +/-h draws share the same random numbers and
    land on the same discrete fate trajectory, so the derivative is identically
    zero -- a finite-difference artefact, not a real flat direction. To get a
    robust estimate of the *mean-response* sensitivity we (a) average the finite
    difference over ``n_seed`` independent seeds, and (b) use an *adaptive* step
    (1% of prior width, floored at ``h``) so a sloppy direction whose effect is
    tiny at 1e-3 is not drowned by the simulator's intrinsic stochastic noise.

    Returns ``J`` of shape (n_summary, n_params).
    """
    truth = np.asarray(theta_true, dtype=float)
    suite = suite if suite else fm.block_names
    n = truth.shape[0]
    hs = _adaptive_h(truth, prior_lb, prior_ub, h_floor=h)
    base = S.assemble(fm(truth, seed=0), suite)
    J = np.zeros((base.size, n))
    for s in range(n_seed):
        for j in range(n):
            tp = truth.copy(); tp[j] += hs[j]
            tm = truth.copy(); tm[j] -= hs[j]
            yp = S.assemble(fm(tp, seed=s), suite)
            ym = S.assemble(fm(tm, seed=s), suite)
            J[:, j] += (yp - ym) / (2 * hs[j])
    J /= n_seed
    return J


def fisher_identifiability(fm, theta_true, suite=None, weight=None, tol=1e-4,
                           n_seed=4, prior_lb=None, prior_ub=None,
                           weight_is_std=False):
    """Return local Fisher diagnostics.

    ``identifiable`` flags parameters whose direction is resolved by the Fisher
    singular values above ``tol * largest_sv``.

    Here ``J`` is (n_summary, n_params) and the weight matrix ``W`` lives in the
    *summary* space (n_summary x n_summary), so that F = J^T W J is the
    parameter-space Fisher information (n_params x n_params). ``n_seed`` and the
    prior bounds are forwarded to ``jacobian`` for a robust, adaptive-step
    mean-response estimate on stochastic simulators.

    ``weight`` is a vector of **precisions**, i.e. W = diag(weight) and the
    Gaussian Fisher information is J^T diag(1/sigma^2) J.  If the caller has
    standard deviations ``sd`` (for example ``summaries.pilot_weights``, which
    returns 1/sd for distance standardisation), either pass ``1/sd**2`` or set
    ``weight_is_std=True`` so that the weights are squared here.  The distinction
    is not cosmetic: using 1/sd in place of 1/sd**2 halves the exponent of the
    noise scale and can change the reported rank.
    """
    J = jacobian(fm, theta_true, suite=suite, n_seed=n_seed,
                 prior_lb=prior_lb, prior_ub=prior_ub)
    n_s = J.shape[0]
    if weight is not None:
        w = np.asarray(weight, dtype=float).ravel()
        if w.size != n_s:
            raise ValueError(f"weight length {w.size} != n_summary {n_s}")
        if weight_is_std:
            w = w * w
        W = np.diag(w)
    else:
        W = np.eye(n_s)
    F = J.T @ W @ J
    sv = np.linalg.svd(F, compute_uv=False)
    largest = sv[0] if sv.size else 0.0
    flags = sv > (tol * largest) if largest > 0 else np.zeros_like(sv, dtype=bool)
    return {
        "fisher": F,
        "singular_values": sv,
        "rank": int(np.sum(flags)),
        "identifiable": flags,
        "param_names": list(getattr(fm, "param_names", [f"p{i}" for i in range(J.shape[1])])),
    }
