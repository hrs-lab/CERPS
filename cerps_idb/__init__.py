"""cerps_idb — CERPS Identifiability Benchmark.

Turns the CERPS calibration failure (ABC-SMC non-convergence, see
``docs/paper-workflow/calibration-report.md``) into a *reproducible* identifiability
program that supports the flagship big-question "An Observability Theory of Cell
Fate" (see 招牌大问题纲领_Q1_细胞命运可观测性理论.md).

Sub-modules
-----------
forward            forward-model protocol + synthetic toy + CERPS wrapper
summaries          summary-statistic extraction (real CERPS result -> vector)
abc_recover        synthetic ground-truth recovery benchmark (+ Fisher local)
distance_decompose identifiability-gap vs adequacy-gap decomposition (the ``g`` constant)
minimal_observation minimal sufficient observable-set sweep (the ``O_min`` object)
fisher_local       local Fisher / profile-likelihood identifiability
p5_toycheck        numerical check of the P5 two-parameter law exponents
run_benchmark      CLI orchestrator (subcommands: recover/decompose/minimal/fisher/p5check/all)

Design rule: the benchmark logic is *model-agnostic*. The default forward model is
a cheap synthetic toy so the whole suite runs in seconds without numba; swap in
``CerpsForwardModel`` for the real science.
"""

from . import forward, summaries, abc_recover, distance_decompose
from . import minimal_observation, fisher_local, p5_toycheck

__version__ = "0.1.0"
