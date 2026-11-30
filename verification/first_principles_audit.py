#!/usr/bin/env python3
"""Independent first-principles audit of the CERPS mathematical claims.

This script deliberately does **not** call the repository's own verifiers
(``cerps_idb.verify_all``, ``run_minimal_fisher``, ...).  It re-derives each
claim from the defining equations and checks it by at least two independent
routes (symbolic/quadrature + Monte Carlo, or analytic + finite difference).

Run from the repository root:

    python verification/first_principles_audit.py

It writes ``verification/results.json`` and prints a compact table.
"""

from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import beta as beta_dist
from scipy.stats import binom, truncnorm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from cerps.config import DivisionConfig, GRNConfig, RatesConfig, SpaceConfig  # noqa: E402
from cerps.division import partition  # noqa: E402
from cerps.epigenetics import _trunc_normal, phi_map  # noqa: E402
from cerps.grn import GRN  # noqa: E402
from cerps.rates import rates  # noqa: E402
from cerps.spatial import Space  # noqa: E402

RNG = np.random.default_rng(20261130)
OUT = {}


def section(name):
    print(f"\n[{name}]", flush=True)


def record(key, value):
    OUT[key] = value
    print(f"  {key}: {value}", flush=True)


# ---------------------------------------------------------------------------
# A. OU Euler-Maruyama stationary variance
# ---------------------------------------------------------------------------
section("A. OU Euler stationary variance")
DT = 0.25


def ou_euler_var(zeta, n_chain=12000, n_step=3000, burn=500):
    a = 1.0 - DT / zeta
    q = np.sqrt(2.0 * DT / zeta)
    eta = np.zeros(n_chain)
    for _ in range(burn):
        eta = a * eta + q * RNG.standard_normal(n_chain)
    for _ in range(n_step):
        eta = a * eta + q * RNG.standard_normal(n_chain)
    return float(eta.var(ddof=1))


def ou_exact_var(zeta, n_chain=12000, n_step=3000, burn=500):
    a = np.exp(-DT / zeta)
    q = np.sqrt(1.0 - np.exp(-2.0 * DT / zeta))
    eta = np.zeros(n_chain)
    for _ in range(burn):
        eta = a * eta + q * RNG.standard_normal(n_chain)
    for _ in range(n_step):
        eta = a * eta + q * RNG.standard_normal(n_chain)
    return float(eta.var(ddof=1))


for zeta in (1.0, 0.25):
    theory = 1.0 / (1.0 - DT / (2.0 * zeta))
    mc = ou_euler_var(zeta)
    exact_mc = ou_exact_var(zeta)
    record(f"ou_euler_zeta_{zeta}", {
        "theory": theory, "mc": mc,
        "rel_error": abs(mc - theory) / theory,
        "exact_scheme_mc": exact_mc,
        "exact_scheme_rel_error": abs(exact_mc - 1.0),
    })

# ---------------------------------------------------------------------------
# B. Epigenetic relaxation: rate and fixed point
# ---------------------------------------------------------------------------
section("B. Epigenetic ODE rate / fixed point")
W0 = E0 = 0.01
W1 = E1 = 0.06


def epi_rate(act):
    return W0 + W1 * act + E0 + E1 * (1.0 - act)


def epi_fixed(act):
    return (W0 + W1 * act) / epi_rate(act)


for act in (0.0, 1.0):
    lam = epi_rate(act)
    ust = epi_fixed(act)
    # finite-difference check of du/dt = lambda*(ust - u)
    u = 0.37
    du = (W0 + W1 * act) * (1.0 - u) - (E0 + E1 * (1.0 - act)) * u
    record(f"epi_act_{act}", {
        "lambda": lam, "u_star": ust,
        "du_at_u_0.37": du,
        "lambda_times_gap": lam * (ust - u),
        "identity_error": abs(du - lam * (ust - u)),
    })

# ---------------------------------------------------------------------------
# C. Beta kernel moments and cpg moment matching
# ---------------------------------------------------------------------------
section("C. Beta / cpg moments")
PHI = 0.4
M0 = 60.0
a, b = M0 * PHI, M0 * (1.0 - PHI)
mean_quad = quad(lambda x: x * beta_dist.pdf(x, a, b), 0, 1, epsabs=1e-12)[0]
var_quad = quad(lambda x: (x - PHI) ** 2 * beta_dist.pdf(x, a, b), 0, 1,
                epsabs=1e-12)[0]
mean_formula = a / (a + b)
var_formula = PHI * (1.0 - PHI) / (M0 + 1.0)
# Monte Carlo from the actual numpy generator
mc = RNG.beta(a, b, size=200000)
record("beta_moments", {
    "mean_formula": mean_formula, "mean_quad": mean_quad,
    "mean_mc": float(mc.mean()),
    "var_formula": var_formula, "var_quad": var_quad,
    "var_mc": float(mc.var(ddof=1)),
})
# cpg moment kernel: M = m0 + 1, per-site probability phi -> Binomial(M, phi)/M
M_CPG = int(M0 + 1)
cpg = RNG.binomial(M_CPG, PHI, size=200000) / M_CPG
skew_beta = float(beta_dist.stats(a, b, moments="s"))
skew_binom = float(binom.stats(M_CPG, PHI, moments="s"))
record("cpg_vs_beta", {
    "mean_cpg": float(cpg.mean()), "var_cpg": float(cpg.var(ddof=1)),
    "var_theory": PHI * (1.0 - PHI) / M_CPG,
    "skew_beta": skew_beta, "skew_binomial": skew_binom,
})

# ---------------------------------------------------------------------------
# D. Mechanistic cpg fixed point vs beta fixed point
# ---------------------------------------------------------------------------
section("D. Mechanistic cpg fixed point")
P_M, P_D = 0.88, 0.02
fixed_affine = P_D / (1.0 - P_M + P_D)
cfg_epi = __import__("cerps.config", fromlist=["EpiConfig"]).EpiConfig()
fixed_beta = brentq(lambda v: float(phi_map(np.array([v]), cfg_epi)[0]) - v,
                    0.0, 1.0, xtol=1e-14)
record("mechanistic_fixed_point", {
    "affine": fixed_affine, "beta": float(fixed_beta),
    "relative_difference": abs(fixed_affine - fixed_beta) / fixed_beta,
    "documented_0.143_vs_0.132": [fixed_affine, float(fixed_beta)],
})

# ---------------------------------------------------------------------------
# E. Truncated normal in the far tail
# ---------------------------------------------------------------------------
section("E. Truncated normal tail")
for target, sd in ((0.02, 0.3), (0.5, 0.5), (0.98, 0.3)):
    v = _trunc_normal(np.full(100000, target), sd, RNG)
    record(f"trunc_normal_{target}_{sd}", {
        "mean": float(v.mean()), "var": float(v.var(ddof=1)),
        "min": float(v.min()), "max": float(v.max()),
        "fraction_at_target": float(np.mean(v == target)),
    })

# ---------------------------------------------------------------------------
# F. Binomial partitioning moments and alpha=0 rounding bias
# ---------------------------------------------------------------------------
section("F. Partitioning")
X = 0.5
V = 200.0
N = int(round(V * X))


def partition_moments(alpha, f=0.5, n_draws=200000):
    cfg = DivisionConfig(partition="binomial", volume=V, asymmetry=f,
                         alpha=alpha)
    x = np.full((n_draws, 1), X)
    d1, _ = partition(x, cfg, RNG)
    return float(d1.mean()), float(d1.var(ddof=1)), float(d1[0, 0])


for alpha in (0.0, 1.0, 2.0):
    mean, var, first = partition_moments(alpha)
    theory_var = alpha * X * (1.0 - 0.5) / (0.5 * V)
    record(f"partition_alpha_{alpha}", {
        "mean": mean, "var": var, "first_draw": first,
        "theory_var": theory_var,
    })
# f=0.3: daughter-1 variance is asymmetric
mean3, var3, first3 = partition_moments(1.0, f=0.3)
record("partition_f_0.3_alpha_1", {
    "mean": mean3, "var": var3, "first_draw": first3,
    "theory_var": 1.0 * X * (1.0 - 0.3) / (0.3 * V),
})

# alpha=0 is deterministic *rounding*, not E[x]=x: for f=0.123 the only
# draw is round(0.123*100)/(0.123*200)=12/24.6=0.4878.
cfg0 = DivisionConfig(partition="binomial", volume=V, asymmetry=0.123,
                      alpha=0.0)
d1_0, _ = partition(np.full((1, 1), X), cfg0, RNG)
record("partition_alpha_0_rounding_f_0.123", {
    "first_draw": float(d1_0[0, 0]),
    "E_x_target": X,
    "relative_bias": float(d1_0[0, 0] / X - 1.0),
})

# ---------------------------------------------------------------------------
# G. G=2 product vs legacy ODE; product vs additive with b_base != 1
# ---------------------------------------------------------------------------
section("G. GRN composition")
grn = GRN(GRNConfig())
x = np.array([[1.2, 0.3]])
u = np.array([[0.4, 0.2]])
eta = np.zeros_like(x)


def hand_legacy(x, u, eta):
    cfg = grn.cfg
    def hplus(z, s):
        return z ** cfg.n_hill / (s ** cfg.n_hill + z ** cfg.n_hill)

    def hminus(z, s):
        return s ** cfg.n_hill / (s ** cfg.n_hill + z ** cfg.n_hill)

    act = np.array([hplus(x[0, i], cfg.s_self[i]) for i in range(2)])
    a = np.array([cfg.alpha[i] * np.exp(cfg.lam[i] * u[0, i]
                 + cfg.sigma[i] * eta[0, i]
                 - 0.5 * cfg.sigma[i] ** 2) for i in range(2)])
    prod = a * (np.array(cfg.rho) + (1.0 - np.array(cfg.rho)) * act)
    prod[0] += 1.0 * hminus(x[0, 1], cfg.s_self[1])
    prod[1] += 1.0 * hminus(x[0, 0], cfg.s_self[0])
    return prod - np.array(cfg.k_deg) * x[0]


dx_hand = hand_legacy(x, u, eta)
dx_step = (grn.step(x, u, eta, 1.0) - x)[0]
record("g2_product_vs_legacy", {
    "max_abs_error": float(np.max(np.abs(dx_hand - dx_step))),
})

g_add = GRN(GRNConfig(regulation="additive", b_base=2.0))
g_prod = GRN(GRNConfig(regulation="product", b_base=2.0))
dx_add = (g_add.step(x, u, eta, 1.0) - x)[0]
dx_prod = (g_prod.step(x, u, eta, 1.0) - x)[0]
record("product_vs_additive_b_base_2", {
    "max_abs_difference": float(np.max(np.abs(dx_add - dx_prod))),
})

# ---------------------------------------------------------------------------
# H. Boundary mismatch [0,3]^G
# ---------------------------------------------------------------------------
section("H. Boundary mismatch")
THR, NH = 0.5, 4.0


def hill_bound(z):
    return z ** NH / (THR ** NH + z ** NH)


def inv_hill(y):
    return THR * (y / (1.0 - y)) ** (1.0 / NH)


K2 = hill_bound(THR) ** 2
# G=2 analytic: one orientation is the band x2 in [invH(K/H(x1)), THR)
area_one = quad(lambda z: max(0.0, THR - inv_hill(K2 / hill_bound(z))),
                THR, 3.0, points=[THR], limit=200)[0]
frac2 = 2.0 * area_one / 9.0
record("boundary_G2_analytic", {"fraction": frac2})


def boundary_mc(G, n):
    z = RNG.uniform(0.0, 3.0, size=(n, G))
    h = z ** NH / (THR ** NH + z ** NH)
    cont = h.prod(axis=1) >= (THR ** NH / (THR ** NH + THR ** NH)) ** G
    legacy = (z > THR).all(axis=1)
    return float(np.mean(cont != legacy))


record("boundary_G3_mc", {"fraction": boundary_mc(3, 4_000_000)})
record("boundary_G4_mc", {"fraction": boundary_mc(4, 2_000_000)})

# ---------------------------------------------------------------------------
# I. Spatial: CFL sub-step count, trilinear exactness
# ---------------------------------------------------------------------------
section("I. Spatial discretisation")
D, HGRID, TAU = 25.0, 4.0, 0.25
cfl = D * TAU / HGRID ** 2
n_sub = max(1, int(np.ceil(cfl / (1.0 / 6.0) - 1e-12)))
record("cfl_substeps", {
    "cfl": cfl, "n_sub": n_sub,
    "sub_cfl": cfl / n_sub,
    "stable": cfl / n_sub <= 1.0 / 6.0 + 1e-12,
})
space = Space(SpaceConfig(paracrine=True, field_interp="linear"))
h = space.cfg.grid_h
ax = space._grid_origin + h * np.arange(space._grid_shape[0])
X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
space.field = 2.0 * X + 3.0 * Y + 4.0 * Z
pos = RNG.uniform(-space.R_dom * 0.8, space.R_dom * 0.8, size=(100, 3))
sample = space.sample(pos)
exact = 2.0 * pos[:, 0] + 3.0 * pos[:, 1] + 4.0 * pos[:, 2]
i0, i1, w0, w1 = space._tri(pos)
record("trilinear_linear_field", {
    "max_abs_error": float(np.max(np.abs(sample - exact))),
    "max_weights_sum_error": float(np.max(np.abs(w0 + w1 - 1.0))),
})

# ---------------------------------------------------------------------------
# J. Senescence boundary: stem-like at div_count=14.9 must survive
# ---------------------------------------------------------------------------
section("J. Senescence boundary")
g2 = GRN(GRNConfig())
cfg_r = RatesConfig(rate_mode="continuous")
_, _, _, _, sen_sc = rates(
    g2, np.array([[2.0, 2.0]]), np.zeros((1, 2)), cfg_r,
    div_count=np.array([14.9]), Q_soft=0.0)
_, _, _, _, sen_ta = rates(
    g2, np.array([[0.0, 0.0]]), np.zeros((1, 2)), cfg_r,
    div_count=np.array([14.0]), Q_soft=0.0)
record("senescence_boundary", {
    "stem_like_at_14.9_senesces": bool(sen_sc[0]),
    "ta_like_at_14.0_senesces": bool(sen_ta[0]),
})

# ---------------------------------------------------------------------------
# K. Fisher weight semantics (linear toy)
# ---------------------------------------------------------------------------
section("K. Fisher weight semantics")


class LinearForward:
    param_names = ["a", "b"]
    block_names = ["y"]

    def __call__(self, theta, seed=None):
        theta = np.asarray(theta, float)
        return {"y": np.array([theta[0], 2.0 * theta[1]])}


from cerps_idb import fisher_local as FL  # noqa: E402

fm = LinearForward()
truth = np.array([0.0, 0.0])
f_prec = FL.fisher_identifiability(fm, truth, weight=np.array([0.25, 1.0 / 9.0]))
f_std = FL.fisher_identifiability(fm, truth, weight=np.array([0.5, 1.0 / 3.0]),
                                  weight_is_std=True)
f_old = FL.fisher_identifiability(fm, truth, weight=np.array([0.5, 1.0 / 3.0]))
record("fisher_weight", {
    "precision_fisher": f_prec["fisher"].tolist(),
    "std_flag_fisher": f_std["fisher"].tolist(),
    "old_interpretation_fisher": f_old["fisher"].tolist(),
})

# ---------------------------------------------------------------------------
# L. g metric is grid-dependent (perfect synthetic model)
# ---------------------------------------------------------------------------
section("L. g metric grid artefact")
from cerps_idb import distance_decompose as DD  # noqa: E402
from cerps_idb.forward import SyntheticForwardModel  # noqa: E402
from cerps_idb.summaries import assemble  # noqa: E402

sfm = SyntheticForwardModel()
y_obs = assemble(sfm(np.array([0.3, 0.4, 0.5])), ["static"])
for n_grid in (100, 800, 4000):
    dec = DD.decompose(sfm, y_obs, np.zeros(3), np.ones(3),
                       n_grid=n_grid, delta=0.1, seed=0, suite=["static"])
    record(f"g_synthetic_n_grid_{n_grid}", {
        "g": dec["g"], "d_adeq": dec["d_adeq"],
        "d_id_prime": dec["d_id_prime"], "n_near": dec["n_near"],
    })

# ---------------------------------------------------------------------------
# M. P5 toy check is circular by construction
# ---------------------------------------------------------------------------
section("M. P5 circularity")
from cerps_idb import p5_toycheck as P5  # noqa: E402
res = P5.check(regimes=(1.5, 2.0), K=2000, seed=3)
record("p5_toycheck", {
    "rows": res,
    "note": "synthetic data are generated from W_gen=m^-p, W_rev=m^-2p; "
            "the fit can only recover the exponents it was given",
})

with open(os.path.join(ROOT, "verification", "results.json"), "w") as fh:
    json.dump(OUT, fh, indent=2, default=float)
print("\nWROTE verification/results.json", flush=True)
