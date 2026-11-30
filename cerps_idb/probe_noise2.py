"""Path-1 decisive closure test (fixed pilot cost).

Decisive questions:
  Q1. Does the inheritance block ALONE identify m0?  -> suite=['inheritance']
      (beta0 should be ~absent there, so its huge leverage cannot mask m0)
  Q2. With proper scale normalization (pilot weights at n_mc=1, reflecting the
      natural data scale), does the COMBINED protocol resolve m0?
      -> weighted Fisher on full suite at n_mc=64.
  Q3. Self-normalized rank per suite (tol relative to that suite's own largest
      sv) to separate *structural* rank from the beta0-dominated conditioning.

Writes cerps_idb/probe_noise2.json.
"""
import json
import os
import time

import numpy as np

from cerps_idb import forward as F
from cerps_idb import fisher_local as FL
from cerps_idb import summaries as S

N_MC = 64
base = np.array([0.04, 4.0, 60.0])
fm = F.CerpsForwardModel(n_mc=N_MC)
lb, ub = fm.prior_lb, fm.prior_ub
out = {"n_mc": N_MC}

# pilot weights at n_mc=1 (scale estimate only; noise is fine and appropriate)
fm1 = F.CerpsForwardModel(n_mc=1)
t0 = time.time()
w = S.pilot_weights(fm1, lb, ub, suite=fm.block_names, n_pilot=200, seed=0)
out["pilot_weight_norm"] = float(np.linalg.norm(w))
print(f"[pilot] weights (n_mc=1, n_pilot=200) norm={out['pilot_weight_norm']:.2f} "
      f"({time.time()-t0:.1f}s)", flush=True)


def rank_self(f):
    sv = np.array(f["singular_values"])
    largest = sv[0] if sv.size else 0.0
    flags = sv > (1e-4 * largest) if largest > 0 else np.zeros_like(sv, bool)
    return int(np.sum(flags)), [bool(x) for x in flags]


# Q1: inheritance block alone
print("[Q1] suite=['inheritance'] (unweighted) ...", flush=True)
t0 = time.time()
fI = FL.fisher_identifiability(fm, base, suite=["inheritance"], n_seed=1,
                              prior_lb=lb, prior_ub=ub, weight=None)
rs, fl = rank_self(fI)
out["inheritance_alone"] = {
    "sv": [float(x) for x in fI["singular_values"]],
    "global_rank_tol1e4_vs_beta0": fI["rank"],
    "self_rank": rs, "self_flags": fl,
    "seconds": round(time.time() - t0, 1),
}
print(f"    sv={[round(x,5) for x in fI['singular_values']]} "
      f"self_rank={rs} ({time.time()-t0:.1f}s)", flush=True)

# Q2: weighted full suite (proper scale normalization)
print("[Q2] weighted full suite (n_mc=64) ...", flush=True)
t0 = time.time()
fW = FL.fisher_identifiability(fm, base, suite=fm.block_names, n_seed=1,
                              prior_lb=lb, prior_ub=ub, weight=w,
                              weight_is_std=True)
rs, fl = rank_self(fW)
out["weighted_full"] = {
    "sv": [float(x) for x in fW["singular_values"]],
    "global_rank_tol1e4_vs_beta0": fW["rank"],
    "self_rank": rs, "self_flags": fl,
    "seconds": round(time.time() - t0, 1),
}
print(f"    sv={[round(x,4) for x in fW['singular_values']]} "
      f"self_rank={rs} ({time.time()-t0:.1f}s)", flush=True)

# Q3: self-normalized rank for the three cumulative suites
print("[Q3] self-normalized rank per cumulative suite ...", flush=True)
out["self_rank_by_suite"] = {}
for suite in [["static"], ["static", "lineage"],
              ["static", "lineage", "inheritance"]]:
    t0 = time.time()
    f = FL.fisher_identifiability(fm, base, suite=suite, n_seed=1,
                                 prior_lb=lb, prior_ub=ub, weight=None)
    rs, fl = rank_self(f)
    out["self_rank_by_suite"][",".join(suite)] = {
        "sv": [float(x) for x in f["singular_values"]],
        "self_rank": rs, "self_flags": fl,
        "seconds": round(time.time() - t0, 1),
    }
    print(f"    {suite}: self_rank={rs} sv={[round(x,4) for x in f['singular_values']]} "
          f"({time.time()-t0:.1f}s)", flush=True)

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "probe_noise2.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print("WROTE cerps_idb/probe_noise2.json", flush=True)
