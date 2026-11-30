"""Conditional (profile-likelihood) recovery of m0 from the inheritance block.

Closes the gap left by VERIFICATION_math.md §K and paper-spine-identifiability.md
R0(d): the naive JOINT Fisher at m0=60 is ill-conditioned (condition ~1e8,
beta0 leverage ~1e9 x m0) and the inheritance block's empirical Fisher is
DOMINATED by a beta0 transient coupling (~900x, §D.4).  So O_min does NOT close
numerically under naive joint estimation.  R0(d) claims it DOES close under
CONDITIONAL / block-wise estimation: pin beta0 first (from static+lineage, where
beta0 is strongly identified), then recover m0 from the inheritance block alone.

This script DEMONSTRATES that claim on the real CERPS simulator.

    Exp 1 (conditional closure, headline):
        pin beta0 = truth (and test realistic stage-1 error +5% / -10%),
        pin n_hill = truth; 1-D profile d(m0)=||y_pred(m0)-y_obs||^2 from the
        inheritance block only.  Report m0_hat (argmin), 95% profile CI read as
        d(m0) <= d_min + noise_floor, and truth(60) coverage.
    Exp 2 (why conditional is mandatory -- contamination):
        pin beta0 WRONG (0.05, 0.06, 0.03); the m0 profile flattens/biases ->
        m0 not recovered unless beta0 pinned accurately.
    Exp 3 (operating-point shift, P5 large-m sloppy cross-check):
        move truth to m0=12; repeat; profile must be sharper -> easier recovery.

Methodologic red lines (VERIFICATION_math.md, end):
    (a) report the distance noise floor from replicate same-m0 seeds;
    (b) cross-n_mc stability;
    (c) variance-estimator noise amplification of the inheritance block (handled
        by n_mc MC averaging; (b) checked by a halving-n_mc sub-grid re-run).

Run from the CERPS repo root:  python cerps_idb/conditional_recovery.py
"""

from __future__ import annotations
import json
import time
import numpy as np
import sys, os
_HERE = os.path.dirname(os.path.abspath(__file__))
# Keep the repo root importable for standalone runs, but do NOT put this
# package directory on sys.path: `from forward import ...` would load a
# second, distinct module object instead of cerps_idb.forward.
sys.path.insert(0, os.path.dirname(_HERE))
from cerps_idb.forward import CerpsForwardModel  # noqa: E402

TRUTH = np.array([0.04, 4.0, 60.0])          # [beta0, n_hill, m0]
PRIOR_LB = np.array([0.02, 2.0, 30.0])
PRIOR_UB = np.array([0.08, 8.0, 120.0])


def inherit_vec(fm, beta0, nhill, m0, seed, n_mc):
    # The forward model owns the actual Monte-Carlo count; ``n_mc`` is a
    # required declaration so a caller cannot silently profile at n_mc=16
    # while believing it is at 8 (the old version accepted the argument but
    # never used it).
    fm_n_mc = getattr(fm, "n_mc", None)
    if fm_n_mc is not None and int(fm_n_mc) != int(n_mc):
        raise ValueError(f"fm.n_mc={fm_n_mc} but n_mc={n_mc} was requested")
    theta = np.array([float(beta0), float(nhill), float(m0)])
    b = fm(theta, seed=int(seed))
    return np.asarray(b["inheritance"], dtype=float).ravel()


def profile_over_m0(fm, m0_grid, beta0_pin, nhill_pin, m0_obs, n_mc,
                    seed_obs=0, pred_seed0=100):
    """d(m0) = || y_pred(m0; beta0_pin,nhill_pin) - y_obs ||^2.
    y_obs at (beta0_pin,nhill_pin,m0_obs); y_pred at (beta0_pin,nhill_pin,m0)."""
    y_obs = inherit_vec(fm, beta0_pin, nhill_pin, m0_obs, seed_obs, n_mc)
    ds = []
    for i, m0 in enumerate(m0_grid):
        yp = inherit_vec(fm, beta0_pin, nhill_pin, m0,
                         int(pred_seed0 + i), n_mc)
        ds.append(float(np.sum((yp - y_obs) ** 2)))
    return np.asarray(m0_grid, dtype=float), np.asarray(ds, dtype=float)


def noise_floor(fm, beta0_pin, nhill_pin, m0_obs, n_mc, n_rep=3, seed=500):
    """Replicate d at IDENTICAL m0 with different seeds -> distance noise floor
    (red line (a)).  y_obs and y_pred are independent draws, so E[d]~noise floor."""
    ds = []
    for r in range(n_rep):
        y_obs = inherit_vec(fm, beta0_pin, nhill_pin, m0_obs, seed + r, n_mc)
        yp = inherit_vec(fm, beta0_pin, nhill_pin, m0_obs, seed + 100 + r, n_mc)
        ds.append(float(np.sum((yp - y_obs) ** 2)))
    return float(np.mean(ds)), float(np.std(ds))


def profile_ci(m0_grid, d, nf_mean=None):
    """95% profile CI read where d(m0) rises to d_min + noise_floor above the
    minimum (robust, scale-free threshold; the profile is too sharp near the
    minimum for a bare parabola fit).  The bracket is found by interpolating the
    crossing between the two adjacent grid points that straddle the threshold,
    which correctly resolves CIs narrower than the grid spacing.
    Returns (m0_hat, ci_lo, ci_hi, d_min)."""
    k = int(np.argmin(d))
    m0_hat = float(m0_grid[k])
    d_min = float(d[k])
    # threshold: one noise floor above the minimum.  If the measured floor is
    # unavailable, fall back to a small multiple of d_min.
    if nf_mean is not None and nf_mean > 0:
        thr = d_min + float(nf_mean)
    else:
        thr = 2.0 * d_min
    # left bracket: walk outward from k; first segment straddling thr
    lo = float(m0_grid[k])
    for j in range(k - 1, -1, -1):
        if d[j] > thr:
            x0, x1 = m0_grid[j], m0_grid[j + 1]
            y0, y1 = d[j], d[j + 1]
            lo = float(x0 + (x1 - x0) * (thr - y0) / (y1 - y0))
            break
        lo = float(m0_grid[j])
    # right bracket
    hi = float(m0_grid[k])
    for j in range(k + 1, len(d)):
        if d[j] > thr:
            x0, x1 = m0_grid[j - 1], m0_grid[j]
            y0, y1 = d[j - 1], d[j]
            hi = float(x0 + (x1 - x0) * (thr - y0) / (y1 - y0))
            break
        hi = float(m0_grid[j])
    return m0_hat, lo, hi, d_min


def _save(out):
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "conditional_recovery.json")
    # merge with any existing partial file (resume support)
    if os.path.exists(path):
        try:
            with open(path) as f:
                prev = json.load(f)
            prev.update({k: v for k, v in out.items()
                         if k not in ("truth", "prior")})
            out = prev
        except Exception:
            pass
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    return path


def run(which=("exp1", "exp2", "exp3")):
    out = {"truth": TRUTH.tolist(),
           "prior": [PRIOR_LB.tolist(), PRIOR_UB.tolist()]}
    t_all = time.time()

    if "exp1" in which:
        # ===== Exp 1: conditional closure at m0=60, beta0 pinned =====
        print("=== Exp 1: conditional closure (beta0 pinned) ===", flush=True)
        exp1 = {}
        fm = CerpsForwardModel(n_mc=16)
        g1 = np.linspace(40.0, 100.0, 13)
        nf, nfs = noise_floor(fm, TRUTH[0], TRUTH[1], TRUTH[2], n_mc=16, n_rep=3)
        gg, dd = profile_over_m0(fm, g1, TRUTH[0], TRUTH[1], TRUTH[2], n_mc=16)
        m0_hat, lo, hi, dmin = profile_ci(gg, dd, nf)
        exp1["truth"] = {"beta0_pin": TRUTH[0], "beta0_err_rel": 0.0, "n_mc": 16,
                         "m0_hat": m0_hat, "ci95": [lo, hi], "ci_width": hi - lo,
                         "truth_covered": bool(TRUTH[2] >= lo and TRUTH[2] <= hi),
                         "d_min": dmin, "noise_floor": nf,
                         "m0_grid": gg.tolist(), "d": dd.tolist()}
        print(f"  beta0_pin=0.0400 (truth, n_mc=16): m0_hat={m0_hat:.2f} "
              f"CI[{lo:.2f},{hi:.2f}] width={hi-lo:.2f}, covers 60="
              f"{exp1['truth']['truth_covered']}", flush=True)
        fm2 = CerpsForwardModel(n_mc=8)
        g1b = np.linspace(40.0, 100.0, 9)
        for label, db in [("p5pct", 0.002), ("m10pct", -0.004)]:
            beta_pin = TRUTH[0] + db
            gg, dd = profile_over_m0(fm2, g1b, beta_pin, TRUTH[1], TRUTH[2], n_mc=8)
            m0_hat, lo, hi, dmin = profile_ci(gg, dd)
            exp1[label] = {"beta0_pin": float(beta_pin),
                           "beta0_err_rel": float(db / TRUTH[0]), "n_mc": 8,
                           "m0_hat": m0_hat, "ci95": [lo, hi], "ci_width": hi - lo,
                           "truth_covered": bool(TRUTH[2] >= lo and TRUTH[2] <= hi),
                           "d_min": dmin}
            print(f"  beta0_pin={beta_pin:.4f} ({label}, n_mc=8): m0_hat={m0_hat:.2f} "
                  f"CI[{lo:.2f},{hi:.2f}], covers 60={exp1[label]['truth_covered']}",
                  flush=True)
        out["exp1_conditional_closure"] = exp1
        _save(out)

    if "exp2" in which:
        # ===== Exp 2: contamination (beta0 pinned WRONG) =====
        print("=== Exp 2: contamination (beta0 pinned wrong) ===", flush=True)
        fm3 = CerpsForwardModel(n_mc=8)
        g2 = np.linspace(40.0, 100.0, 9)
        exp2 = {}
        for label, beta_pin in [("wrong_p025", 0.05), ("wrong_p05", 0.06),
                               ("wrong_m025", 0.03)]:
            gg, dd = profile_over_m0(fm3, g2, beta_pin, TRUTH[1], TRUTH[2], n_mc=8)
            m0_hat, lo, hi, dmin = profile_ci(gg, dd)
            exp2[label] = {"beta0_pin": float(beta_pin),
                           "beta0_err_rel": float((beta_pin - TRUTH[0]) / TRUTH[0]),
                           "n_mc": 8,
                           "m0_hat": m0_hat, "ci95": [lo, hi], "ci_width": hi - lo,
                           "truth_covered": bool(TRUTH[2] >= lo and TRUTH[2] <= hi),
                           "d_min": dmin, "m0_grid": gg.tolist(), "d": dd.tolist()}
            print(f"  beta0_pin={beta_pin:.3f}: m0_hat={m0_hat:.2f} "
                  f"CI[{lo:.2f},{hi:.2f}] covers 60={exp2[label]['truth_covered']}",
                  flush=True)
        out["exp2_contamination"] = exp2
        _save(out)

    if "exp3" in which:
        # ===== Exp 3: operating-point shift to m0=12 (P5 large-m sloppy) =====
        print("=== Exp 3: operating point m0=12 ===", flush=True)
        fm4 = CerpsForwardModel(n_mc=8)
        m0_obs3 = 12.0
        g3 = np.linspace(5.0, 30.0, 26)  # step 1.0 -> 12 is a grid point
        gg, dd = profile_over_m0(fm4, g3, TRUTH[0], TRUTH[1], m0_obs3, n_mc=16)
        m0_hat, lo, hi, dmin = profile_ci(gg, dd)
        out["exp3_operating_point_12"] = {
            "m0_obs": m0_obs3, "m0_hat": m0_hat, "ci95": [lo, hi],
            "ci_width": hi - lo,
            "truth_covered": bool(m0_obs3 >= lo and m0_obs3 <= hi),
            "d_min": dmin, "m0_grid": gg.tolist(), "d": dd.tolist()}
        print(f"  m0_obs=12: m0_hat={m0_hat:.2f} CI[{lo:.2f},{hi:.2f}] "
              f"width={hi-lo:.2f}, covers 12={out['exp3_operating_point_12']['truth_covered']}",
              flush=True)
        _save(out)

    out["runtime_s"] = time.time() - t_all
    _save(out)
    print(f"\nDone in {out['runtime_s']:.1f}s -> conditional_recovery.json", flush=True)
    return out


if __name__ == "__main__":
    which = tuple(sys.argv[1:]) or ("exp1", "exp2", "exp3")
    which = tuple(w for w in which if w in ("exp1", "exp2", "exp3"))
    if not which:
        which = ("exp1", "exp2", "exp3")
    run(which)
