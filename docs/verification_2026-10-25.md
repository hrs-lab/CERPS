# Second independent cross-verification of CERPS — 2026-10-25

**Scope.** A fresh, independent pass over the repository state at
`main@338f5f140c` (v1.2.1), written from scratch against
`docs/model_spec.md`.  No test helper, no archived number and no claim of
the 2026-10-23 report was reused as an input: every analytic claim was
re-derived, every documented number was re-read from the archived data,
and the repository's own state (working tree, branches, packaging) was
re-inspected.  Where a claim failed, the failure is recorded rather than
silently patched; three of the failures were in *this verifier*, not in
the code, and are documented as such below — the distinction matters.

**Environment.** Python 3.11.9 (Windows Store), numpy 2.3.1, scipy 1.16.0,
numba 0.65.0 (the pinned version), matplotlib 3.10.8, pytest 9.1.1,
Windows/x86-64.  Direct `github.com` git transport was unreachable for
large packs; the fetch used the configured `ghfast.top` proxy mirror.

---

## 1. What was verified, and how

| # | axis | method | verdict |
|---|---|---|---|
| 1 | test suite runs, counts are real | `pytest tests/` + all five harness files standalone + `--collect-only` | **confirmed** (71 pytest, 193 standalone) |
| 2 | analytic claims numerically true | 31 fresh recomputations, no repo helper reused | **31/31 passed** (after 3 verifier-side corrections, §2.2) |
| 3 | doc ↔ code consistency | every `docs/*.md` claim read against its implementing source | **1 stale claim found** (W2) |
| 4 | archived data ↔ README | Table 3, `cpp_vs_python.json`, `fig4_homeostasis.csv` re-read digit by digit | **all match** |
| 5 | portability & hygiene | grep for absolute paths, secrets, machine state in tracked files | **clean** (2 benign prose hits) |
| 6 | packaging / installability | `pyproject.toml` vs `requirements.txt` vs `cerps.__version__`; import from repo root | **consistent** (1.2.1 at the time) |
| 7 | repository state | branches, working tree, `.github/` writability with the PAT | **1 state/doc mismatch** (W2) |
| 8 | numeric robustness beyond the configured envelope | extreme-parameter probing of the shared primitives | **1 cliff found** (W1) |

---

## 2. Findings

### 2.1 Axis 1 — test counts

| command | result | repository claim | match |
|---|---|---|---|
| `python -m pytest tests/ -q` | **71 passed** | 69 (v1.2.1) | superseded by this pass (+2, see W1) |
| `python -m pytest tests/ --collect-only -q` | 13 + 12 + 19 + 18 + 7 = **69 collected at v1.2.1**; 13 + 12 + 19 + 20 + 7 = 71 after W1 | 69 | yes |
| `python tests/test_cerps.py` | **61 passed, 0 failed** | 61 | yes |
| `python tests/test_audit_fixes.py` | **93 passed, 0 failed** | 93 | yes |
| `python tests/test_audit_2026_10_21.py` | **19 passed** | 19 | yes |
| `python tests/test_audit_ranges.py` | **20 passed** (18 at v1.2.1) | 18 | +2 from W1 |
| `python tests/test_m2_generalisation.py` | **ALL M2 CHECKS PASSED** | "V1–V7" | yes |
| `python -m compileall` over `cerps cerps_sbi tests examples experiments reproduction` | exit 0 | — | yes |
| the four `examples/*.py` of the Quickstart | all exit 0 | — | yes |

### 2.2 Axis 2 — independent recomputation (31 checks)

Written from scratch; only the public API of `cerps/` was used.  Result:
**31/31 passed**.  The full script is the companion file
a one-off independent recomputation script (not archived in this repository;
described in §4); the highlights:

| id | claim | measured | verdict |
|---|---|---|---|
| C1 | E-M OU stationary variance `1/(1-dt/2z)` | 1.1422 vs 1.142857 (z=1); 2.0112 vs 2.0 (z=0.25) | pass |
| C1c | `ou_exact=True` variance exactly 1 | 1.0125 (20000 chains) | pass |
| C2 | beta kernel `E=phi`, `Var=phi(1-phi)/(1+m0)` at v=0.02/0.2/0.5 | all within 1 MC sd | pass |
| C3 | gaussian kernel truncated mean `= phi` (phi=0.0813, sd=0.30) | 0.08128 vs 0.08128 | pass |
| C4 | cpg(moment) `Var = phi(1-phi)/M`; M=61 matches beta | 0.002529 vs 0.002526 | pass |
| C5 | binomial partition mean/`sd=sqrt(x/V)`/molecule conservation | 0.50021 / 0.05002 / conserved | pass |
| C5b-d | alpha=0 deterministic; alpha=2 over-dispersed; asymmetric f=0.3 variance | as theory | pass |
| C6 | G=2 product GRN == hand-written Eq. (1), symmetric and `s_1=0.55` | **max abs err 0.0 (bitwise)** | pass |
| C7 | sharp limit p->inf == Table 1 cell-by-cell | max errs ~1e-17 (beta/kappa/tau) | pass |
| C8 | paracrine injected mass `= secretion*dt`; pure decay `exp(-kt)` | 0.875000 exact; 0.81832 vs 0.818731 | pass |
| C8c | FTCS honours the nominal D (3-D MSD `= 6DT`) | 150.0 vs 150.0 (a D clamped to 10.67 would give 64) | pass |
| C9 | overlap decays `exp(-dt/tau)`, `tau=-0.25/ln(1-relax)` | log-slope −0.650076 vs −0.650076; 1-step ratio 0.850000 | pass |
| C10 | sister_corr (beta copula): rho=0.6 -> 0.5962; rho=0 -> 0.0035 | as claimed | pass |
| C10b | sister_corr on cpg(moment) == theory `(Phi_2(z_q,z_q;rho)-q^2)/(q(1-q))` | 0.3926 vs 0.3926 | pass |
| C11 | default `dt*lambda = 0.953` | 0.953461 | pass |
| C12 | boundary mismatch of `[0,3]^G` | measured 6.22 / 12.83 / 19.02% (G=2 analytic; G=3/4 MC); the claimed 5.9/12.6/19.4% was a miscalculation (erratum 2026-11-30) | corrected |
| C13 | M2 `ProposalGRN.from_native` bit-exact vs native GRN | max abs err 0.0 | pass |
| C13b | `from_native` refuses `product` + `b_base != 1` | ValueError as documented | pass |

**Three checks failed on the first attempt — all three were verifier-side
errors, recorded here because the distinction is the point of an
independent pass:**

1. **C7 (sharp limit)** was first run over random off-diagonal cells and
   "failed" with tau error 2.0.  Cause: those cells sit in the box-vs-curve
   *disagreement* region quantified by C12 (6.22/12.83/19.02%), where the two
   classification rules are *defined* to differ — and cells within O(1/p)
   of `S = K` are not yet sharp at any finite p.  Corrected method: compare
   only cells classified identically by both rules, away from the boundary
   band, at p = 2000 (the repository's own test likewise uses interior
   points).  After the correction the max error is 1e-17.
2. **C8c** expected `<r^2> = 2DT` but measured 3x that — the verifier
   forgot the 3-D total is `6DT`.  The code was right (150.0 = 6·25·1
   exactly).
3. **C10b** expected the cpg(moment) sister correlation to equal the
   latent `rho = 0.6`; measured 0.3926.  The Gaussian copula acts *per
   site* on the marking uniform, so the induced sister correlation is
   `(Phi_2(z_q, z_q; rho) - q^2)/(q(1-q))` — derived here from scratch and
   confirmed by a direct Monte-Carlo of the site process (0.3920).  The
   code matches theory exactly; the *expectation* was wrong.  (The beta
   kernel, where the copula acts on the Beta uniform itself, does give
   corr = rho — C10.)

### 2.3 Axis 3 & 7 — the one stale claim (W2)

README's "Note on the CI file" asserted that `.github/workflows/tests.yml`
"exists in the working tree of this change".  It did not: the working tree
had no `.github/` directory at all, so the CI content survived only inside
`docs/verification_2026-10-23.md` §6.  The claim was a leftover of the
v1.2.1 change that prepared the file and then lost it.

A PAT probe (`POST /git/trees` with a `.github/` path) confirms GitHub's
workflow-injection protection is still in force for this token:
`403 Resource not accessible by personal access token`.  The workflow file
was therefore (re)created in the working tree from §6 (counts corrected to
71/193 at v1.2.2) for the owner to commit once; the README note now states the block
accurately instead of asserting a file that is not there.

### 2.4 Axis 4 — archived data vs README (all match)

* Table 3 (README vs `table3_transition_probabilities.txt` /
  `table3_reproduction.csv`): all nine digits match; "15.6 M recorded
  transitions" = 15,582,131; paper column matches.
* C++/Python comparison (`cpp_vs_python.json`, m2 = 0.8, 30 runs): C++
  7095.98 / 176.88, Python 7158.53 / 176.76 — README's 7096/176.9 vs
  7159/176.8 is the correct rounding; transition-matrix agreement
  max 0.137 pp < the claimed 0.3 pp.
* Fig. 4 homeostasis numbers match `fig4_homeostasis.csv`.

### 2.5 Axis 5 — portability & hygiene

> **Scope note (added 2026-11-06).** These conclusions describe the v1.2.1
> tree only.  v1.3.0 recovered `docs/audit_2026-10-21_model_and_xval.md`,
> which reintroduced machine-specific absolute paths into tracked files;
> they were redacted on 2026-11-06.

No secrets, no tokens, no files > 1 MB.  Two absolute-path-shaped strings
in tracked files, both benign prose: `CONTRIBUTING.md` (the word "token"
in the ruleset instructions) and `docs/paper-workflow/calibration-report.md`
(a quoted historical defect description `"/home/z/..."`).  The v1.2.1
portability fixes (`CERPS_SRC` env var, `CELLTYPE_CPP_DIR`) verified in
place.

### 2.6 Axis 6 — packaging

`pyproject.toml` (setuptools backend, `cerps` 1.2.1, GPL-3.0-or-later,
`[test,repro]` extras) is consistent with `requirements.txt` and with
`cerps.__version__`; `import cerps` works from the repository root.
`pytest.ini_options.testpaths = ["tests"]` matches the documented layout.

### 2.7 Axis 8 — the numeric cliff (W1)

Probing the shared primitives outside the configured envelope found one
real defect.  `rates.hill` evaluates

```
H_S(v) = v**p / (K**p + v**p)
```

naively.  At extreme exponents IEEE-754 gives the mathematically wrong
answer:

* `p >~ 1200` with `K <= 1`: both powers underflow to 0 → **0/0 = NaN**
  (e.g. `K = 0.25, p = 2000` — the sharp-limit regime a user exploring the
  `p -> inf` limit would naturally try);
* `v > 1` with large `p`: `v**p = +inf` while `K**p = 0` → **inf/inf = NaN**.

No configured code path reaches this (every switch uses `p <= 40`; the
default is 12, the tests use 12/40), so it is a reachability cliff rather
than a live defect.  Fixed by keeping the naive ratio as the fast path
(bit-identical to the historical formula — pinned by a new test over a
2000-point grid and four thresholds at p = 12 and 40) and falling back to
the algebraically equivalent `1/(1+(K/v)^p)` only when the denominator is
not finite and positive.  Two regression tests added to
`tests/test_audit_ranges.py` (§8.3): the fast path is the historical
formula bitwise, and the guarded path returns the correct 0 / 1 / 1-2
limits with no NaN and no warning at `p = 2000`.

---

## 3. Fixes applied (v1.2.2)

| id | fix | file(s) |
|---|---|---|
| W1 | `hill()` underflow/overflow guard; 2 regression tests | `cerps/rates.py`, `tests/test_audit_ranges.py` |
| W2 | workflow file recreated in the working tree; README note corrected to state the PAT block accurately | `.github/workflows/tests.yml` (untracked), `README.md` |
| W3 | `experiments/` and `results/` added to the repository layout | `README.md` |
| — | suite counts 191 -> 193 standalone, 69 -> 71 pytest, version 1.2.1 -> 1.2.2 | `README.md`, `CONTRIBUTING.md`, `docs/model_spec.md`, `docs/validation_report.md`, `cerps/__init__.py`, `pyproject.toml` |

Nothing that participates in the validated Table-3 baseline changed
numerically: the `hill()` fast path is bit-identical for every configured
exponent, and the legacy (Table-1) rate mode does not call `hill` at all.

---

## 4. What was *not* verified, and why

* **The paper's own Table 2/3 values** — transcribed from the published
  article; not re-derivable from this repository.
* **The C++ ground truth** — `cpp_vs_python.json` is an archived
  comparison; the C++ sources are not redistributed here.
* **Figure regeneration** — `run_batches.py` takes ~4 h; the archived
  figures/tables were read, not regenerated.  The four Quickstart
  *examples* were executed as smoke tests (all pass).
* **`cerps_sbi` end-to-end** — needs the external `CERPS_complete_package`
  kernel; its import guard was verified to fail loudly.
* **Branch ruleset** — still needs `Administration: write`; the
  single-branch state itself holds (only `main` exists).
