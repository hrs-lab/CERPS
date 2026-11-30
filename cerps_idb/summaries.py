"""Summary assembly, distances, and identifiability metrics.

All benchmarks share the convention: a forward model returns a *block dict*
``{block_name: 1-D array}``. A *suite* is an ordered list of block names. The
concatenated summary vector for a suite is what the inference engine sees.
"""

from __future__ import annotations

import numpy as np


def assemble(blocks: dict, suite: list) -> np.ndarray:
    """Concatenate the blocks named in ``suite`` into one summary vector."""
    parts = []
    for name in suite:
        if name in blocks and np.asarray(blocks[name]).size > 0:
            parts.append(np.asarray(blocks[name], dtype=float).ravel())
    if not parts:
        return np.zeros(0)
    return np.concatenate(parts)


def pilot_weights(fm, prior_lb, prior_ub, suite: list | None = None,
                  n_pilot: int = 300, seed: int = 0) -> np.ndarray | None:
    """Empirical per-component inverse-std weights from prior draws.

    Returns a weight vector ``w = 1/sd`` so that the standardised distance is
    expressed in units of combined empirical standard deviations. This is
    appropriate for :func:`weighted_distance`, but **not** by itself a Fisher
    precision: the Gaussian Fisher information requires ``1/sd**2``.  Pass
    ``fisher_local.fisher_identifiability(..., weight=w, weight_is_std=True)``
    (or square ``w`` explicitly) when using these weights as precisions.
    """
    rng = np.random.default_rng(seed)
    lb = np.asarray(prior_lb, dtype=float)
    ub = np.asarray(prior_ub, dtype=float)
    suite = suite or fm.block_names
    rows = []
    for k in range(n_pilot):
        th = lb + (ub - lb) * rng.random(lb.shape[0])
        y = assemble(fm(th, seed=seed + k + 1), suite)
        if y.size:
            rows.append(y)
    if len(rows) < 2:
        return None
    mat = np.vstack(rows)
    std = mat.std(axis=0)
    std[std == 0] = 1.0
    return 1.0 / std


def weighted_distance(y1: np.ndarray, y2: np.ndarray, w: np.ndarray | None = None) -> float:
    """Scale-robust Euclidean distance between two summary vectors.

    When ``w`` is None the per-component scale is the larger absolute magnitude
    of the two vectors (so a well-matched component does NOT explode the
    distance, unlike a 2-point std). ``w`` may also be an explicit per-component
    weight vector (summary space).
    """
    y1 = np.asarray(y1, dtype=float).ravel()
    y2 = np.asarray(y2, dtype=float).ravel()
    if y1.size == 0 or y2.size == 0:
        return np.inf
    d = y1 - y2
    if w is None:
        scale = np.maximum(np.abs(y1), np.abs(y2))
        scale[scale == 0] = 1.0
        d = d / scale
    else:
        w = np.asarray(w, dtype=float).ravel()
        if w.shape != d.shape:
            # Weight dimension does not match the summary dimension for this
            # suite (e.g. a global 12-dim weight applied to a 3-dim subset).
            # Fall back to scale-based normalisation rather than crashing; this
            # keeps the distance a sensible, scale-robust metric.
            scale = np.maximum(np.abs(y1), np.abs(y2))
            scale[scale == 0] = 1.0
            d = d / scale
        else:
            d = d * w
    return float(np.sqrt(np.sum(d * d)))


def coverage(posterior_thetas: np.ndarray, theta_true: np.ndarray, radius: float) -> float:
    """Fraction of posterior samples within ``radius`` (L2) of the truth."""
    pts = np.atleast_2d(posterior_thetas)
    if pts.shape[0] == 0:
        return 0.0
    dist = np.linalg.norm(pts - np.asarray(theta_true, dtype=float), axis=1)
    return float(np.mean(dist <= radius))


def recovery_bias_rmse(posterior_thetas: np.ndarray, theta_true: np.ndarray):
    """Mean bias vector and RMSE of the posterior mean relative to truth."""
    pts = np.atleast_2d(posterior_thetas)
    if pts.shape[0] == 0:
        return np.full(np.asarray(theta_true, dtype=float).shape, np.nan), np.nan
    mu = pts.mean(axis=0)
    bias = mu - np.asarray(theta_true, dtype=float)
    rmse = float(np.sqrt(np.mean(bias * bias)))
    return bias, rmse
