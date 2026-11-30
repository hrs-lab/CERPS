"""Path-1 noise-reduction validation.

Goal: confirm whether the epigenetic-inheritance block makes epi.m0 locally
identifiable (so that O_min can close, rank -> 3) once the Monte-Carlo noise
floor on the inheritance-variance estimator is suppressed by averaging n_mc
independent replicates into each y_obs.

Outputs probe_noise.json next to this script (see RESULTS_noise_reduction.md).
"""
import json
import os
import time

import numpy as np

from cerps_idb import forward as F
from cerps_idb import fisher_local as FL

N_MC = 64
base = np.array([0.04, 4.0, 60.0])

out = {}

# (A) single-run noise floor on inherit_std[0] (the variance estimator)
print("[A] single-run noise floor on inherit_std[0] ...", flush=True)
fm1 = F.CerpsForwardModel(n_mc=1)
t0 = time.time()
vals = np.array([fm1(base, seed=s)["inheritance"][0] for s in range(16)])
sigma_single = float(vals.std(ddof=1))
out["sigma_single_inherit_std0"] = sigma_single
out["mean_inherit_std0"] = float(vals.mean())
print(f"    mean={vals.mean():.5f} std={sigma_single:.5f}  ({time.time()-t0:.1f}s)",
      flush=True)

# (B) decisive per-suite Fisher at n_mc=N_MC, W=I (clean, each component equal)
fm = F.CerpsForwardModel(n_mc=N_MC)
lb, ub = fm.prior_lb, fm.prior_ub
out["n_mc"] = N_MC
out["suites"] = {}
print(f"[B] per-suite Fisher (n_mc={N_MC}, W=I, n_seed=1) ...", flush=True)
for suite in [["static"], ["static", "lineage"],
              ["static", "lineage", "inheritance"]]:
    t0 = time.time()
    f = FL.fisher_identifiability(fm, base, suite=suite, n_seed=1,
                                  prior_lb=lb, prior_ub=ub, weight=None)
    sv = [float(x) for x in f["singular_values"]]
    out["suites"][",".join(suite)] = {
        "rank": f["rank"],
        "sv": sv,
        "flags": [bool(x) for x in f["identifiable"]],
        "seconds": round(time.time() - t0, 1),
    }
    print(f"    suite {suite}: rank={f['rank']} sv={[round(x,4) for x in sv]} "
          f"({time.time()-t0:.1f}s)", flush=True)

# (C) measured m0 local signal at n_mc=N_MC (should be ~0.0008 from 1/sqrt scaling)
lo = base.copy(); lo[2] -= 0.9
hi = base.copy(); hi[2] += 0.9
vlo = fm(lo, seed=0)["inheritance"][0]
vhi = fm(hi, seed=0)["inheritance"][0]
out["m0_signal_measured"] = abs(float(vhi - vlo))
out["m0_signal_predicted"] = None  # filled below
print(f"[C] m0 signal (n_mc={N_MC}): m0=59.1->{vlo:.5f}, m0=60.9->{vhi:.5f}, "
      f"diff={abs(vhi-vlo):.5f}", flush=True)
print(f"    predicted noise floor at n_mc={N_MC}: {sigma_single/np.sqrt(N_MC):.6f}",
      flush=True)
out["predicted_noise_floor"] = sigma_single / np.sqrt(N_MC)

# (D) secondary: weighted Fisher on the full suite (does noise reduction also fix
#     the earlier weighted-trap rank=1? report but do not gate on it)
t0 = time.time()
from cerps_idb import summaries as S
w = S.pilot_weights(fm, lb, ub, suite=fm.block_names, n_pilot=200, seed=0)
fW = FL.fisher_identifiability(fm, base, suite=fm.block_names, n_seed=1,
                               prior_lb=lb, prior_ub=ub, weight=w,
                               weight_is_std=True)
out["weighted_full_suite"] = {
    "rank": fW["rank"],
    "sv": [float(x) for x in fW["singular_values"]],
    "flags": [bool(x) for x in fW["identifiable"]],
    "seconds": round(time.time() - t0, 1),
}
print(f"[D] weighted full suite: rank={fW['rank']} "
      f"sv={[round(x,4) for x in fW['singular_values']]} "
      f"({time.time()-t0:.1f}s)", flush=True)

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "probe_noise.json"), "w") as fh:
    json.dump(out, fh, indent=2)
print("WROTE cerps_idb/probe_noise.json", flush=True)
