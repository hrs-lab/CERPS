"""Smoke tests for cerps_idb (synthetic model only; no numba required)."""

import numpy as np
import pytest

from cerps_idb import forward as F
from cerps_idb import abc_recover as AR
from cerps_idb import distance_decompose as DD
from cerps_idb import minimal_observation as MO
from cerps_idb import fisher_local as FL
from cerps_idb import p5_toycheck as P5


def test_synthetic_recovery_runs():
    fm = F.SyntheticForwardModel()
    truth = [1.0, 0.5, 0.2]
    rep = AR.recovery_benchmark(fm, truth, (0, 0, 0), (2, 1, 1),
                                n_sim=400, eps=0.6, seed=1)
    assert rep["n_sim"] == 400
    # a non-trivial fraction should be accepted and recovery finite
    assert rep["n_accepted"] > 0
    assert np.isfinite(rep["rmse"])


def test_synthetic_minimal_identifies_O_min():
    fm = F.SyntheticForwardModel()
    suites = [["static"], ["static", "lineage"],
              ["static", "lineage", "timeseries"],
              ["static", "lineage", "timeseries", "spatial"]]
    res = MO.sweep(fm, suites, theta_true=[1.0, 0.5, 0.2],
                   prior_lb=(0, 0, 0), prior_ub=(2, 1, 1), n_sim=400, eps=0.6, seed=1)
    # static alone cannot separate b,c; adding lineage must close it
    assert res["O_min"] is not None
    assert "lineage" in res["O_min"]


def test_distance_decompose_runs():
    fm = F.SyntheticForwardModel()
    y_obs = np.concatenate([np.asarray(fm([1.0, 0.5, 0.2])[b]).ravel()
                            for b in fm.block_names])
    dec = DD.decompose(fm, y_obs, (0, 0, 0), (2, 1, 1), n_grid=500, seed=2)
    assert 0.0 <= dec["g"] <= 1.0
    assert dec["d_adeq"] >= 0.0


def test_p5_reversible_exponent_is_twice_general():
    out = P5.check(regimes=(1.5, 2.0), K=2000, seed=3)
    for row in out:
        assert row["claim_consistent"], row


def test_fisher_local_full_rank():
    fm = F.SyntheticForwardModel()
    fish = FL.fisher_identifiability(fm, [1.0, 0.5, 0.2])
    assert fish["rank"] == 3
