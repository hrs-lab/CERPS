"""Minimal sufficient observable-set sweep (the ``O_min`` object, Q1b).

Given an ordered list of *growing* observable suites (e.g. static -> +lineage ->
+timeseries -> +spatial), measure at each step whether the model becomes
identifiable, and report the first suite that closes the gap: ``O_min``.

Identifiability at a suite is judged by the local Fisher rank (number of resolved
parameter directions) and, when a truth + prior are supplied, by the recovery
RMSE from a small rejection ABC. The first suite where the Fisher rank equals the
parameter dimension (and RMSE below tolerance) is declared ``O_min``.
"""

from __future__ import annotations

import numpy as np

from . import fisher_local as FL
from . import abc_recover as AR
from . import summaries as S


def _suite_weight(fm, suite, prior_lb, prior_ub, seed, weight, cache):
    """Return a weight vector whose length matches the summary dim of ``suite``.

    Reuse the caller-supplied global ``weight`` when its length already matches;
    otherwise compute (and cache) a per-suite pilot weight. The probe point is
    the prior mid-point, which the forward model accepts.
    """
    key = tuple(suite)
    if key in cache:
        return cache[key]
    probe = (np.asarray(prior_lb, dtype=float) + np.asarray(prior_ub, dtype=float)) / 2.0
    dim = len(S.assemble(fm(probe), suite))
    if weight is not None and len(weight) == dim:
        w_suite = weight
    else:
        w_suite = S.pilot_weights(fm, prior_lb, prior_ub, suite=suite,
                                  n_pilot=200, seed=seed)
    cache[key] = w_suite
    return w_suite


def sweep(fm, suites, theta_true=None, prior_lb=None, prior_ub=None,
          fisher_tol=1e-4, rmse_tol=0.15, n_sim=800, eps=0.5, seed=0, weight=None):
    results = []
    if weight is None and prior_lb is not None:
        weight = S.pilot_weights(fm, prior_lb, prior_ub, seed=seed)
    _wcache: dict = {}
    for suite in suites:
        row = {"suite": list(suite)}
        fish = FL.fisher_identifiability(fm, theta_true if theta_true is not None
                                        else _arbitrary(fm), suite=suite,
                                        tol=fisher_tol,
                                        prior_lb=prior_lb, prior_ub=prior_ub)
        row["fisher_rank"] = fish["rank"]
        row["n_params"] = len(fish["param_names"])
        row["identifiable_by_fisher"] = fish["rank"] == len(fish["param_names"])
        if theta_true is not None and prior_lb is not None and prior_ub is not None:
            w_suite = _suite_weight(fm, suite, prior_lb, prior_ub, seed,
                                    weight, _wcache)
            rec = AR.recovery_benchmark(
                fm, theta_true, prior_lb, prior_ub, n_sim=n_sim, eps=eps,
                seed=seed, suite=suite, weight=w_suite,
                obs_noise=getattr(fm, "obs_noise", 0.02))
            row["rmse"] = rec["rmse"]
            row["coverage"] = rec["coverage_at_radius"]
            row["recovery_ok"] = bool(rec["rmse"] is not None
                                     and rec["rmse"] < rmse_tol
                                     and rec["n_accepted"] > 0)
        else:
            row["recovery_ok"] = None
        results.append(row)
    # first suite that is both Fisher-identified and (if available) recovery-OK
    o_min = None
    for r in results:
        ok = r["identifiable_by_fisher"] and (r["recovery_ok"] in (True, None))
        r["is_O_min"] = bool(ok and o_min is None)
        if r["is_O_min"]:
            o_min = r["suite"]
    return {"suites": results, "O_min": o_min}


def _arbitrary(fm):
    """A neutral truth (all ones) for Fisher-only sweeps."""
    return np.ones(getattr(fm, "dim", 3))
