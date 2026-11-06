"""Driver: full identifiability benchmark on the REAL in-repo CERPS model.

Runs the five sub-benchmarks end-to-end over ``CerpsForwardModel`` (the verified
real forward model), threads a single pilot weight vector so distances are in
empirical-std units, and writes a JSON artefact to ``results_real.json``.

Run (from the CERPS repo root):
    python -u -m cerps_idb.run_real

Wall-clock: ~10-15 min (pure numpy, no numba; the in-repo ``cerps`` package is
already pure-python). Output is flushed line-by-line so a long background run is
observable.
"""

from __future__ import annotations

if __package__ in (None, ""):
    raise SystemExit(
        "This module uses package-relative imports. Run it from the "
        "repository root as: python -m cerps_idb.run_real"
    )

import json
import os
import time

import numpy as np

from . import forward as F
from . import summaries as S
from . import abc_recover as AR
from . import distance_decompose as DD
from . import minimal_observation as MO
from . import fisher_local as FL
from . import p5_toycheck as P5

EPS = 0.3          # in pilot-std units (eps=0.3 ~ within 0.3 std of y_obs)
N_SIM = 600        # recovery draws
N_GRID = 800       # decompose grid
N_SIM_MIN = 300    # per-suite recovery in the minimal-observation sweep
N_PILOT = 200
SEED = 0
RESULT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "results_real.json")


def _t() -> float:
    return time.time()


def main() -> dict:
    fm = F.CerpsForwardModel()
    t, lb, ub = fm.truth, fm.prior_lb, fm.prior_ub
    suite = fm.block_names
    print(f"[init] params={fm.param_names} truth={t.tolist()} prior=({lb.tolist()},{ub.tolist()})", flush=True)

    t0 = _t()
    w = S.pilot_weights(fm, lb, ub, suite=suite, n_pilot=N_PILOT, seed=SEED)
    print(f"[pilot] done in {_t()-t0:.1f}s; weight_norm={float(np.linalg.norm(w)):.3f}", flush=True)

    report: dict = {}

    # --- recovery ---------------------------------------------------------
    t0 = _t()
    report["recover"] = AR.recovery_benchmark(
        fm, t, lb, ub, n_sim=N_SIM, eps=EPS, seed=SEED, obs_noise=0.0, weight=w)
    print(f"[recover] n_accepted={report['recover']['n_accepted']} "
          f"rmse={report['recover']['rmse']:.4f} cov={report['recover']['coverage_at_radius']:.2f} "
          f"({_t()-t0:.1f}s)", flush=True)

    # --- fisher (with singular values for sloppiness diagnostics) ---------
    t0 = _t()
    fish = FL.fisher_identifiability(fm, t, n_seed=6, prior_lb=lb, prior_ub=ub)
    report["fisher"] = {
        "rank": fish["rank"],
        "n_params": len(fish["param_names"]),
        "identifiable": fish["identifiable"],
        "singular_values": [float(x) for x in fish["singular_values"]],
        "param_names": fish["param_names"],
    }
    print(f"[fisher] rank={fish['rank']}/{len(fish['param_names'])} "
          f"sv={[round(x,4) for x in fish['singular_values']]} ({_t()-t0:.1f}s)", flush=True)

    # --- decompose (empirical g) -----------------------------------------
    t0 = _t()
    blocks = fm(t, seed=SEED)
    y_obs = S.assemble(blocks, suite)
    report["decompose"] = DD.decompose(fm, y_obs, lb, ub, n_grid=N_GRID, seed=SEED, weight=w)
    print(f"[decompose] g={report['decompose']['g']:.4f} "
          f"d_adeq={report['decompose']['d_adeq']:.4f} "
          f"d_id'={report['decompose']['d_id_prime']:.4f} "
          f"n_near={report['decompose']['n_near']} ({_t()-t0:.1f}s)", flush=True)

    # --- minimal observation (O_min) -------------------------------------
    # NOTE: CerpsForwardModel (the real CERPS forward model) only produces the
    # blocks {static, lineage, inheritance}.  'timeseries'/'spatial' are
    # intentionally NOT produced by a single endpoint run (see forward.py
    # docstring), so they are excluded here.  The inheritance block is the
    # m0-specific observation whose addition is the decisive test of P5
    # prediction P1/P2 (does O_min require lineage+inheritance?).
    t0 = _t()
    suites = [["static"],
              ["static", "lineage"],
              ["static", "lineage", "inheritance"]]
    report["minimal"] = MO.sweep(fm, suites, theta_true=t, prior_lb=lb, prior_ub=ub,
                                 n_sim=N_SIM_MIN, eps=EPS, seed=SEED, weight=w)
    print(f"[minimal] O_min={report['minimal']['O_min']} ({_t()-t0:.1f}s)", flush=True)
    for r in report["minimal"]["suites"]:
        print(f"    suite={r['suite']} fish_rank={r['fisher_rank']} "
              f"recovery_ok={r['recovery_ok']}", flush=True)

    # --- P5 toy law check (structural claim, independent of CERPS) --------
    t0 = _t()
    report["p5check"] = P5.check(regimes=(1.5, 2.0), K=2000, seed=SEED)
    print(f"[p5check] done ({_t()-t0:.1f}s)", flush=True)

    with open(RESULT_PATH, "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    print(f"[DONE] wrote {RESULT_PATH}", flush=True)
    return report


if __name__ == "__main__":
    main()
