"""CLI orchestrator for the CERPS identifiability benchmark.

Usage (synthetic toy, runs in seconds, no numba):
    python -m cerps_idb.run_benchmark --model synthetic all

Real CERPS forward model over the in-repo ``cerps`` package (pure numpy, NO
numba required -- runs from the CERPS repo root):
    python -m cerps_idb.run_benchmark --model cerps all
"""

from __future__ import annotations

if __package__ in (None, ""):
    raise SystemExit(
        "This module uses package-relative imports. Run it from the "
        "repository root as: python -m cerps_idb.run_benchmark"
    )

import argparse
import json
import sys

import numpy as np

from . import forward as F
from . import abc_recover as AR
from . import distance_decompose as DD
from . import minimal_observation as MO
from . import fisher_local as FL
from . import p5_toycheck as P5


def _forward(model: str):
    if model == "synthetic":
        return F.SyntheticForwardModel()
    if model == "cerps":
        return F.CerpsForwardModel()
    raise SystemExit(f"unknown model {model!r}")


def _priors(fm):
    """Pull truth / prior bounds from the forward model when available."""
    t = getattr(fm, "truth", None)
    lb = getattr(fm, "prior_lb", None)
    ub = getattr(fm, "prior_ub", None)
    if t is None:
        t = np.array([1.0, 0.5, 0.2])
    if lb is None:
        lb = np.array([0.0, 0.0, 0.0])
    if ub is None:
        ub = np.array([2.0, 1.0, 1.0])
    return np.asarray(t, float), np.asarray(lb, float), np.asarray(ub, float)


def cmd_recover(fm, args):
    t, lb, ub = _priors(fm)
    return AR.recovery_benchmark(fm, t, lb, ub, n_sim=args.nsim, eps=args.eps,
                                 seed=args.seed, obs_noise=getattr(fm, "obs_noise", 0.02))


def cmd_decompose(fm, args):
    # build a pseudo-observed summary from a truth, then decompose
    t, lb, ub = _priors(fm)
    blocks = fm(t, seed=args.seed)
    y_obs = np.concatenate(
        [np.asarray(blocks[b], float).ravel()
         for b in fm.block_names if np.asarray(blocks[b]).size])
    return DD.decompose(fm, y_obs, lb, ub, n_grid=args.ngrid, seed=args.seed)


def cmd_minimal(fm, args):
    suites = [["static"], ["static", "lineage"],
              ["static", "lineage", "timeseries"],
              ["static", "lineage", "timeseries", "spatial"]]
    t, lb, ub = _priors(fm)
    return MO.sweep(fm, suites, theta_true=t, prior_lb=lb, prior_ub=ub,
                    n_sim=args.nsim, eps=args.eps, seed=args.seed)


def cmd_fisher(fm, args):
    t, lb, ub = _priors(fm)
    return FL.fisher_identifiability(fm, t)


def cmd_p5check(fm, args):
    return P5.check(regimes=(1.5, 2.0), K=args.K, seed=args.seed)


_DISPATCH = {
    "recover": cmd_recover, "decompose": cmd_decompose, "minimal": cmd_minimal,
    "fisher": cmd_fisher, "p5check": cmd_p5check,
}


def main(argv=None):
    ap = argparse.ArgumentParser(description="CERPS identifiability benchmark")
    ap.add_argument("--model", choices=["synthetic", "cerps"], default="synthetic")
    ap.add_argument("command", choices=list(_DISPATCH) + ["all"])
    ap.add_argument("--nsim", type=int, default=1500)
    ap.add_argument("--ngrid", type=int, default=3000)
    ap.add_argument("--eps", type=float, default=0.5)
    ap.add_argument("--K", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--truth", type=float, nargs="*", default=None)
    args = ap.parse_args(argv)

    fm = _forward(args.model)
    if args.command == "all":
        report = {}
        for name in _DISPATCH:
            if name == "p5check":
                report[name] = _DISPATCH[name](fm, args)
            else:
                report[name] = _DISPATCH[name](fm, args)
        print(json.dumps(report, indent=2, default=str))
        return report
    result = _DISPATCH[args.command](fm, args)
    print(json.dumps(result, indent=2, default=str))
    return result


if __name__ == "__main__":
    main()
