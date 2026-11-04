"""Synthetic ground-truth recovery benchmark (rejection ABC).

This is the benchmark the original CERPS ABC layer *never ran*: instead of
fitting real data (where failure is ambiguous between identifiability and
adequacy), we (1) pick a known truth ``theta_true``, (2) simulate to produce a
pseudo-observed summary, (3) run ABC, and (4) measure how well the posterior
recovers the truth. This converts "we cannot calibrate" into a *quantified*
recovery curve (coverage / bias / RMSE) -- the empirical face of Q1a.

A pluggable SBI backend (pyabc / sbi) is supported but optional; a built-in
rejection ABC (numpy only) is the default so the suite runs anywhere.
"""

from __future__ import annotations

import numpy as np

from . import summaries as S


def rejection_abc(fm, theta_true, prior_lb, prior_ub, n_sim=2000, eps=0.5,
                  obs_noise=0.02, seed=0, suite=None, weight=None):
    """Minimal rejection ABC.

    Returns ``(accepted_thetas, y_obs, dists)``. ``y_obs`` is the pseudo-observed
    summary at ``theta_true`` plus Gaussian noise; ``accepted`` are the prior
    draws whose simulated summary landed within ``eps`` (standardised distance)
    of ``y_obs``.
    """
    rng = np.random.default_rng(seed)
    lb = np.asarray(prior_lb, dtype=float)
    ub = np.asarray(prior_ub, dtype=float)
    truth = np.asarray(theta_true, dtype=float)

    blocks_true = fm(truth, seed=seed)
    y_obs = S.assemble(blocks_true, suite if suite else fm.block_names)
    y_obs = y_obs + rng.normal(0.0, obs_noise, size=y_obs.shape)

    accepted = []
    all_dists = []
    for i in range(n_sim):
        th = lb + (ub - lb) * rng.random(truth.shape[0])
        y = S.assemble(fm(th, seed=seed + i + 1), suite if suite else fm.block_names)
        d = S.weighted_distance(y, y_obs, weight)
        all_dists.append(d)
        if d <= eps:
            accepted.append(th)
    accepted = np.array(accepted) if accepted else np.zeros((0, truth.shape[0]))
    return accepted, y_obs, np.array(all_dists)


def recovery_benchmark(fm, theta_true, prior_lb, prior_ub, n_sim=2000, eps=0.5,
                       radius=0.15, seed=0, suite=None, weight=None, obs_noise=0.02):
    """Run rejection ABC and return recovery diagnostics.

    If ``weight`` is None a pilot standardisation (``pilot_weights``) is computed
    from prior draws so distances are in robust empirical-std units. ``obs_noise``
    is Gaussian noise added to the pseudo-observed summary (set 0 for a model
    that is already stochastic, e.g. the real CERPS simulator).
    """
    if weight is None:
        weight = S.pilot_weights(fm, prior_lb, prior_ub, suite=suite, seed=seed)
    accepted, y_obs, dists = rejection_abc(
        fm, theta_true, prior_lb, prior_ub, n_sim=n_sim, eps=eps,
        seed=seed, suite=suite, weight=weight, obs_noise=obs_noise)
    cov = S.coverage(accepted, theta_true, radius)
    bias, rmse = S.recovery_bias_rmse(accepted, theta_true)
    return {
        "n_sim": n_sim,
        "eps": eps,
        "n_accepted": int(accepted.shape[0]),
        "acceptance_rate": float(accepted.shape[0]) / n_sim,
        "coverage_at_radius": cov,
        "bias": bias,
        "rmse": rmse,
        "y_obs_norm": float(np.linalg.norm(y_obs)),
        "dist_median": float(np.median(dists)) if dists.size else float("nan"),
        "pilot_weight_norm": float(np.linalg.norm(weight)) if weight is not None else None,
    }
