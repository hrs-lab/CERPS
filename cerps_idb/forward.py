"""Forward models.

A forward model maps a parameter vector ``theta`` to a *dict* of named observable
blocks. Each block is a 1-D numpy array. The benchmark logic only ever sees this
block dict, so it is completely agnostic to whether the underlying simulator is
the real CERPS kernel or a synthetic toy.

Two implementations are provided:

* ``SyntheticForwardModel`` — a 3-parameter, structured-block toy. It is the
  default for smoke tests and demonstrates sloppiness / identifiability without
  any heavy compute (no numba).
* ``CerpsForwardModel`` — wraps the in-repo ``cerps`` package
  (``cerps.config.legacy_config`` + ``cerps.batch.run_one``) as the real
  forward model. Imported lazily so this module imports cleanly even if the
  simulator deps (numba) are absent.
"""

from __future__ import annotations

import numpy as np


class ForwardModel:
    """Protocol: ``theta`` (np.ndarray) -> ``dict[str, np.ndarray]`` of blocks."""

    param_names: list[str] = []
    block_names: list[str] = []

    def __call__(self, theta: np.ndarray, seed: int = 0) -> dict:
        raise NotImplementedError

    @property
    def dim(self) -> int:
        return len(self.param_names)


class SyntheticForwardModel(ForwardModel):
    """Structured-block toy for identifiability demos.

    theta = (a, b, c).
      block 'static'      = [a, b + c]            # static snapshot cannot split b,c
      block 'lineage'     = [b]                   # lineage barcode separates b
      block 'timeseries'  = [c]                   # time series separates c
      block 'spatial'     = [a*b, b*c, c*a]       # nonlinear closure (all at once)

    Consequences used by the benchmarks:
      * With only 'static', (b, c) are sloppy -> not identifiable (large d_id).
      * Adding 'lineage' identifies b; (b,c) now separable.
      * The 'spatial' block closes everything non-linearly.
    """

    param_names = ["a", "b", "c"]
    block_names = ["static", "lineage", "timeseries", "spatial"]

    def __call__(self, theta: np.ndarray, seed: int = 0) -> dict:
        a, b, c = float(theta[0]), float(theta[1]), float(theta[2])
        return {
            "static": np.array([a, b + c]),
            "lineage": np.array([b]),
            "timeseries": np.array([c]),
            "spatial": np.array([a * b, b * c, c * a]),
        }


class CerpsForwardModel(ForwardModel):
    """Real CERPS forward model over the in-repo ``cerps`` package.

    The in-repo ``cerps`` package is pure-Python/numpy (NO numba required), so
    this runs out of the box from the CERPS repo root. Parameters are addressed
    by dotted path through ``batch.set_path`` into the *verified* scalar fields of
    ``CERPSConfig`` (see cerps/config.py):

        rates.beta0  - stem-cell proliferation base rate
        grn.n_hill   - GRN Hill cooperativity (bistability sharpness)
        epi.m0       - beta division-inheritance kernel mean markable sites
                       (inheritance fidelity -- the Q3 "inheritance-kernel
                        identifiability" axis)

    Observable blocks (verified from ``batch.run_one`` output schema, with the
    epigenetic-inheritance statistics accumulated inside ``Simulator`` at every
    mitosis):
        'static'  = [SC_fraction, TA1_fraction, TA2_fraction]   (endpoint snapshot)
        'lineage' = flattened state-transition counts tran_{i,j} for i,j in
                    {0,1,3}  (the signature a lineage-barcode experiment yields)
        'inheritance' = per-gene [sqrt Var(daughter - phi(mother)),
                    sqrt Var(sister - sister)] -- the standard deviations of the
                    beta inheritance kernel.  Var[u] = phi(1-phi)/(m0+1) is
                    monotonic in epi.m0, so this block *contains* the m0 signal;
                    it is not, however, a clean m0-only observable in finite
                    samples: beta0 changes division timing and hence the residual
                    around phi(mother), and its Jacobian column can dominate the
                    m0 column by ~3 orders of magnitude.  Treat the block as
                    necessary but not sufficient; local Fisher on it alone is
                    beta0-dominated (see docs/verification_2026-11-30.md).

    'timeseries'/'spatial' blocks are intentionally left empty (not produced by
    a single endpoint run), so the minimal-observation sweep honestly shows what
    *is* and *is not* collected.
    """

    param_names = ["rates.beta0", "grn.n_hill", "epi.m0"]
    block_names = ["static", "lineage", "inheritance"]
    truth = np.array([0.04, 4.0, 60.0])
    prior_lb = np.array([0.02, 2.0, 30.0])
    prior_ub = np.array([0.08, 8.0, 120.0])
    obs_noise = 0.0  # the real simulator is already stochastic

    def __init__(self, max_time: float = 200.0, n_init: int = 60, seed: int = 3,
                 n_mc: int = 1):
        self.max_time = max_time
        self.n_init = n_init
        self.seed = seed
        # ``n_mc`` = number of independent simulator replicates averaged into a
        # single ``y_obs``.  This is the canonical Monte-Carlo variance-reduction
        # step: the inheritance-variance block is a *variance estimator* whose
        # Monte-Carlo noise floor scales as 1/sqrt(n_mc).  Averaging K replicates
        # suppresses that floor, which is exactly what is needed to let the tiny
        # local m0 signal (signal/noise ~ 0.14 at the truth) emerge.  Default 1
        # keeps the single-run behaviour for all existing callers.
        self.n_mc = int(max(1, n_mc))
        try:
            from cerps.config import legacy_config  # noqa: F401
            from cerps import batch                # noqa: F401
            self._have_cerps = True
        except Exception as exc:  # pragma: no cover
            self._have_cerps = False
            self._import_error = exc

    def __call__(self, theta: np.ndarray, seed: int = 0) -> dict:
        if not self._have_cerps:
            raise RuntimeError(
                "cerps package not importable; run from the CERPS repo root. "
                "Import error: %r" % (getattr(self, "_import_error", None),)
            )
        from cerps.config import legacy_config
        from cerps import batch

        cfg = legacy_config()
        for path, val in zip(self.param_names, np.asarray(theta, dtype=float)):
            cfg = batch.set_path(cfg, path, float(val))
        # top-level protocol fields (set_path requires 'section.field')
        cfg.max_time = self.max_time
        cfg.n_init = self.n_init
        # Record lineage transitions over the SECOND HALF of the run (the paper's
        # Table-3 protocol: rec_tran_from = 2000 of a 4000 h run = 0.5*max_time).
        # Setting this to max_time (the previous value) discarded every transition
        # and left the 'lineage' observable block empty -- which silently broke
        # the minimal-observation test. 0.5*max_time populates lineage AND avoids
        # the transient-transition warning.
        cfg.rec_tran_from = 0.5 * self.max_time

        if self.n_mc <= 1:
            res = batch.run_one(
                cfg, seed=int(seed if seed is not None else self.seed),
                tag="idb", keep_sim=True)
            return summaries_from_result(res)

        # --- Monte-Carlo averaged y_obs (variance reduction) -----------------
        acc: dict = {}
        for k in range(self.n_mc):
            res = batch.run_one(
                cfg, seed=int(seed + k) if seed is not None else int(self.seed + k),
                tag="idb", keep_sim=True)
            b = summaries_from_result(res)
            for key, val in b.items():
                acc.setdefault(key, []).append(np.asarray(val, dtype=float))
        out: dict = {}
        for key, lst in acc.items():
            non_empty = [x for x in lst if x.size > 0]
            if not non_empty:
                out[key] = np.array([])
            elif len(non_empty) == 1:
                out[key] = non_empty[0]
            else:
                out[key] = np.stack(non_empty, axis=0).mean(axis=0)
        return out


def summaries_from_result(res: dict) -> dict:
    """Extract observable blocks from a real CERPS ``run_one`` result (flat dict).

    Blocks:
      * ``static``  = [SC_fraction, TA1_fraction, TA2_fraction]
                      (ho_sc_frac, ho_ta1/ho_total, ho_ta2/ho_total)
      * ``lineage`` = flattened state-transition counts tran_{i,j} (sorted keys)
                      -- the signature a lineage-barcode experiment yields.

    Missing keys degrade to empties (benchmark treats empty as 'not collected').
    """
    out = {"static": np.array([]), "lineage": np.array([]),
           "inheritance": np.array([])}
    if not isinstance(res, dict):
        return out
    ho_total = float(np.asarray(res.get("ho_total", 0.0)).ravel()[0]) \
        if res.get("ho_total") is not None else 0.0
    sc = float(np.asarray(res.get("ho_sc", 0.0)).ravel()[0])
    ta1 = float(np.asarray(res.get("ho_ta1", 0.0)).ravel()[0])
    ta2 = float(np.asarray(res.get("ho_ta2", 0.0)).ravel()[0])
    sc_frac = float(np.asarray(res.get("ho_sc_frac",
                                      (sc / ho_total if ho_total > 0 else 0.0))).ravel()[0])
    if ho_total > 0:
        out["static"] = np.array([sc_frac, ta1 / ho_total, ta2 / ho_total])
    tran_keys = sorted(k for k in res if k.startswith("tran_"))
    if tran_keys:
        out["lineage"] = np.array(
            [float(np.asarray(res[k]).ravel()[0]) for k in tran_keys])
    # --- epigenetic-inheritance block (clean, fate-independent m0 observable) -
    sim = res.get("sim")
    if sim is not None and getattr(sim, "inherit_nevents", 0) > 0:
        nev = float(sim.inherit_nevents)
        invar = np.asarray(sim.inherit_var, float) / nev          # per gene
        isis = np.asarray(sim.inherit_sister, float) / (2.0 * nev)  # per gene
        out["inheritance"] = np.sqrt(np.concatenate([invar, isis]))
    else:
        G = int(np.asarray(getattr(sim, "G", 2)).ravel()[0]) \
            if sim is not None else 2
        out["inheritance"] = np.zeros(2 * G)
    return out
