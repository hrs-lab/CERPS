"""Focused minimal-observation Fisher-rank sweep for the REAL CERPS model.

Closes the P5-extension draft loop (prediction P1/P2): does adding the
*inheritance* block to {static, lineage} raise the local Fisher rank to 3
(i.e. resolve epi.m0)?

This script ONLY computes the per-suite local Fisher rank + singular values
(the identifiability signal that matters).  It deliberately SKIPS the ABC
recovery leg of MO.sweep, because that leg is contaminated by the ABC
threshold mismatch (eps=0.3 << single-realisation noise ~2.5, so
n_accepted=0 always -> recovery_ok=False -> O_min gate is meaningless).
See RESULTS_real.md §0/§3 for that caveat.

Run (from CERPS repo root):
    python -u -m cerps_idb.run_minimal_fisher

Writes cerps_idb/minimal_fisher.json (per-suite rank + singular values).
"""
from __future__ import annotations

if __package__ in (None, ""):
    raise SystemExit(
        "This module uses package-relative imports. Run it from the "
        "repository root as: python -m cerps_idb.run_minimal_fisher"
    )

import json
import os
import time

import numpy as np

from . import forward as F
from . import fisher_local as FL
from . import summaries as S

SEED = 0
RESULT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "minimal_fisher.json")

SUITES = [
    ["static"],
    ["static", "lineage"],
    ["static", "lineage", "inheritance"],
]


def main() -> dict:
    fm = F.CerpsForwardModel()
    t, lb, ub = fm.truth, fm.prior_lb, fm.prior_ub
    print(f"[init] params={fm.param_names} truth={t.tolist()}", flush=True)

    report: dict = {"truth": t.tolist(),
                    "suites": [],
                    "note": "Fisher-rank only; ABC recovery leg omitted "
                            "(eps mismatch -> n_accepted=0 -> O_min gate "
                            "meaningless; see RESULTS_real.md §3)."}

    for suite in SUITES:
        t0 = time.time()
        fish = FL.fisher_identifiability(
            fm, t, suite=suite, n_seed=6, prior_lb=lb, prior_ub=ub)
        sv = [float(x) for x in fish["singular_values"]]
        rank = int(fish["rank"])
        full = bool(rank == len(fish["param_names"]))
        row = {
            "suite": list(suite),
            "fisher_rank": rank,
            "n_params": len(fish["param_names"]),
            "identifiable_by_fisher": full,
            "singular_values": sv,
            "sv_ratio_max_min": float(max(sv) / max(min(sv), 1e-30)),
        }
        report["suites"].append(row)
        print(f"  suite={row['suite']} rank={rank}/{len(fish['param_names'])} "
              f"sv={[f'{x:.3e}' for x in sv]} ({time.time()-t0:.1f}s)",
              flush=True)

    # O_min-by-Fisher (ignoring the broken ABC gate): first suite with full rank
    o_min_fisher = None
    for r in report["suites"]:
        if r["identifiable_by_fisher"] and o_min_fisher is None:
            o_min_fisher = r["suite"]
    report["O_min_by_fisher"] = o_min_fisher
    print(f"[DONE] O_min_by_fisher={o_min_fisher}", flush=True)

    with open(RESULT_PATH, "w") as fh:
        json.dump(report, fh, indent=2)
    print(f"[DONE] wrote {RESULT_PATH}", flush=True)
    return report


if __name__ == "__main__":
    main()
