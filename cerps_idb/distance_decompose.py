"""Identifiability-gap vs adequacy-gap decomposition (the ``g`` constant, Q1c).

Motivation: the original CERPS ABC failed against Paul 2015 (pop3 ε=4.171,
acceptance 0, 10-particle edge-collapsed posterior; see ``calibration-report``
§2). But §2.2 shows the failure is *adequacy-dominated* (Klf1:Cebpa model 6.53
vs data 1.50), not pure non-identifiability. This module makes that decomposition
a *reusable, quantified* object.

Given a forward model, a truth ``y_obs``, and a prior grid of ``theta`` samples:

* ``d_adeq``  = min_theta || f(theta) - y_obs ||   (best achievable fit; large => model cannot fit)
* ``d_id``    = spread (per-param std, normalised by prior width) of the thetas
                that achieve a near-best fit (||f-y_obs|| <= (1+delta)*d_adeq)
* ``g``       = d_id' / (d_id' + d_adeq),  d_id' = mean normalised theta-spread

Interpretation: ``g -> 0`` => failure is adequacy-dominated (the real CERPS case);
``g -> 1`` => failure is identifiability-dominated. Reporting ``g`` honestly is
exactly the discipline the flagship program demands (see 纲领 §8 red line 1).

**Audit caveat (2026-11-30): ``g`` is a heuristic, not a structural constant.**
``d_adeq`` is a best-fit residual in summary space; ``d_id_prime`` is a
parameter-space spread normalised by prior width.  They are different kinds of
dimensionless number, and their sum is not invariant under rescaling the
summary weights, changing the grid resolution, or changing ``delta``.  A
perfect synthetic model evaluated on a random grid can return ``g = 0`` with
``n_near = 1`` merely because no second grid point falls within
``(1+delta) d_adeq``; that is grid resolution, not "adequacy domination".
Do not use ``g`` as a theorem or as a headline quantity.  Use a profile-
likelihood confidence-volume ratio (with a calibrated chi-square threshold)
when a scale-invariant decomposition is required.
"""

from __future__ import annotations

import numpy as np

from . import summaries as S


def decompose(fm, y_obs, prior_lb, prior_ub, n_grid=4000, delta=0.1,
              seed=0, weight=None, suite=None):
    rng = np.random.default_rng(seed)
    lb = np.asarray(prior_lb, dtype=float)
    ub = np.asarray(prior_ub, dtype=float)
    prior_width = (ub - lb)
    prior_width[prior_width == 0] = 1.0
    n = lb.shape[0]
    if weight is None:
        weight = S.pilot_weights(fm, prior_lb, prior_ub, suite=suite, seed=seed)

    thetas = lb + (ub - lb) * rng.random((n_grid, n))
    dists = np.array([
        S.weighted_distance(
            S.assemble(fm(th, seed=seed + i), suite if suite else fm.block_names),
            y_obs, weight)
        for i, th in enumerate(thetas)
    ])

    d_adeq = float(np.min(dists))
    thr = (1.0 + delta) * d_adeq
    near = thetas[dists <= thr]
    if near.shape[0] == 0:
        near = thetas[np.argmin(dists)].reshape(1, -1)
    spread = near.std(axis=0) / prior_width          # normalised per-param spread
    d_id_prime = float(np.mean(spread))
    g = d_id_prime / (d_id_prime + d_adeq) if (d_id_prime + d_adeq) > 0 else 0.0
    return {
        "d_adeq": d_adeq,
        "d_id_prime": d_id_prime,
        "g": g,
        "n_near": int(near.shape[0]),
        "near_std_norm": spread,
        "param_names": list(getattr(fm, "param_names", [f"p{i}" for i in range(n)])),
    }
