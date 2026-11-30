#!/usr/bin/env python3
"""Independent 120-replicate Fisher spectrum for the CERPS idb model.

This script deliberately does NOT call the repository verifier.  It builds the
16-dimensional summary directly, estimates the mean and covariance from 120
independent simulator runs at the truth, forms the central-difference Jacobian
with common random numbers (20 seed pairs), and reports the spectrum under
four weightings.

Output: ``verification/fisher_replicates.json``.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from cerps_idb import summaries as S  # noqa: E402
from cerps_idb.forward import CerpsForwardModel  # noqa: E402

N_REP = 120
N_J = 20
SUITE = ["static", "lineage", "inheritance"]
OUT = ROOT / "verification" / "fisher_replicates.json"


def summary(theta, seed):
    return S.assemble(fm(theta, seed=int(seed)), SUITE)


def spectrum(name, F):
    sv = np.linalg.svd(F, compute_uv=False)
    rank = int(np.sum(sv > 1e-4 * sv[0]))
    return {
        "name": name,
        "singular_values": [float(x) for x in sv],
        "rank_rel_1e-4": rank,
        "rank_abs_1e-4": int(np.sum(sv > 1e-4)),
        "condition": float(sv[0] / max(sv[-1], 1e-300)),
    }


t0 = time.time()
fm = CerpsForwardModel(n_mc=1, max_time=200, n_init=60, seed=3)
truth = np.array([0.04, 4.0, 60.0])
lb, ub = fm.prior_lb, fm.prior_ub

Y = np.array([summary(truth, s) for s in range(N_REP)])
mu = Y.mean(axis=0)
Sigma = np.cov(Y, rowvar=False)
sd = np.sqrt(np.diag(Sigma))

# Central differences with common random numbers for the +h and -h points.
hs = np.maximum(0.01 * (ub - lb), 1e-3)
J = np.zeros((len(mu), 3))
for k in range(3):
    for s in range(N_J):
        tp = truth.copy()
        tm = truth.copy()
        tp[k] += hs[k]
        tm[k] -= hs[k]
        J[:, k] += (summary(tp, s) - summary(tm, s)) / (2.0 * hs[k])
    J[:, k] /= N_J

Si = np.linalg.pinv(Sigma, rcond=1e-10)
results = {
    "n_rep": N_REP,
    "n_jacobian_seed_pairs": N_J,
    "n_summary": int(len(mu)),
    "suite": SUITE,
    "truth": truth.tolist(),
    "prior_lb": lb.tolist(),
    "prior_ub": ub.tolist(),
    "step_sizes": hs.tolist(),
    "summary_mean": mu.tolist(),
    "summary_sd": sd.tolist(),
    "jacobian": J.tolist(),
    "spectra": [
        spectrum("unweighted", J.T @ J),
        spectrum("diag(1/sd) [old half-weight]", J.T @ np.diag(1.0 / sd) @ J),
        spectrum("diag(1/sd^2) [correct diagonal Fisher]", J.T @ np.diag(1.0 / sd**2) @ J),
        spectrum("full Sigma^-1 [pinv]", J.T @ Si @ J),
    ],
    "elapsed_seconds": round(time.time() - t0, 2),
    "note": (
        "m0 is practically sloppy at n_mc=1/200 h, not structurally "
        "unidentifiable: its Fisher direction is non-zero and grows with n_mc. "
        "Integer rank depends on weighting and threshold; see "
        "docs/verification_2026-11-30.md section 3."
    ),
}
OUT.write_text(json.dumps(results, indent=2) + "\n")
print(json.dumps({k: results[k] for k in ("n_rep", "n_summary", "spectra", "elapsed_seconds")}, indent=2))
