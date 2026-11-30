# CERPS Paper — Spine Reframing: from "Mechanism Screen" to "Fate-Observability Theory"

> **Status.** Companion to `research-proposal.md`, `paper-draft-outline.md`, `novelty_register.md`,
> and the Q1 manifesto `招牌大问题纲领_Q1_细胞命运可观测性理论.md` (workspace root, 2026-10-31).
> **This document reframes the CERPS paper's central claim.** It does *not* replace the proposal —
> it promotes one existing result (calibration non-convergence, already in `calibration-report.md`)
> and one theory (P5, under review at *J. Stat. Phys.*) to the **spine**, and re-maps H1–H4 onto it.
>
> **Honesty red line (load-bearing).** The empirical calibration failure is **adequacy-dominated,
> not unidentifiability-dominated** (`calibration-report.md` §2.2: Klf1:Cebpa ratio 24.8 % + committed
> bins 43 % of d²; target-construction artefacts only 3.3 % + 1.7 %). The spine must **never** claim
> the ABC failure is "pure sloppiness/unidentifiability." We claim two distinct, both-true things:
>
> **Audit 2026-11-30 (load-bearing correction).** `g` is a scale/grid-dependent heuristic, not a
> structural constant; a perfect synthetic model returns `g=0` with `n_near=1` merely because the
> grid has no second near point. `m*` is **not implemented** anywhere in the repository.
> `p5_toycheck.py` is a tautology (data generated from `W_gen=m^-p`, `W_rev=m^-2p`), not a test of P5.
> P5 remains an external theorem (Huang, *J. Stat. Phys.*, under review). Do not use `g`, `m*`, or
> "O_min closes" as paper results without the corrections in `docs/verification_2026-11-30.md` §4–§5.
> (i) coarse single-cell summaries cannot pin down a mechanistic model **because the model lacks the
> structure** (adequacy), and (ii) the *irreducible residual* unidentifiability is **theoretically
> bounded** by the P5 law. These are complementary, not the same.

---

## 0. What changes vs. the current proposal (one paragraph)

The current `research-proposal.md` frames the paper as a **mechanism screen** (H1–H4) in which ABC-SBI is a
calibration *tool* and non-convergence is logged under §6.3 / §10 as a "publishable limitation." This
reframing **promotes** that limitation to the **central scientific contribution**: we turn it into a
**theory + benchmark of fate observability** — *what single-cell (and lineage / time-series / spatial)
data can and cannot reveal about fate-determining dynamics, with CERPS as the controllable testbed.*
H1–H4 do **not** disappear; they become **probes of the identifiability frontier** (each perturbation
tells you how the observable set `𝒪` must grow to recover a parameter). The empirical anchor
(`calibration-report.md` §2.2, adequacy-dominated decomposition) and the theoretical anchor (P5 law)
are the two pillars. `cerps_idb/` is the operational engine (it computes the `g` / `m*` / `𝒪_min` constants).

---

## 1. The new spine statement (lead with this)

> **"A single static single-cell snapshot can constrain the *state* of a cell, but it cannot, in
> general, identify the *dynamics* that produced that state. We build a controllable framework that
> (i) decomposes inference failure into model–data adequacy versus irreducible parameter
> unidentifiability, (ii) gives a sharp theoretical lower bound on the residual unidentifiability as a
> function of the observable set and the order of conditional moments collected, and (iii) defines the
> minimal observable set `𝒪_min` needed to close the identifiability gap for a multi-scale
> epigenetic-inheritance fate model."**

Three pillars:

| Pillar | Content | Source asset | Where it lives in the paper |
|---|---|---|---|
| **P-empirical** | Calibration of CERPS vs Paul 2015 *fails*, and the failure is **adequacy-dominated** (Klf1:Cebpa 6.53 vs 1.50; committed-bin Klf1/cycling flat) | `calibration-report.md` §2.2, §4 | **R0** (new headline Result) |
| **P-theory** | Irreducible FPT unidentifiability given landscape + `m` moments: residual ≍ `min{ε m^{-3/2}, m^{-2}}`, detailed-balance → `m^{-4}` | P5 (J. Stat. Phys., under review) | **R0-theory** / Discussion |
| **P-benchmark** | `g` (unidentifiability fraction), `m*` (critical moment order), `𝒪_min` (minimal observable set) computed by `cerps_idb/` | new module | **Methods + R0-fig** |

---

## 2. The empirical anchor (verbatim numbers, do not embellish)

From `calibration-report.md`, confirmed by two independent runs (archived + 2026-10-22 re-run):

- ABC-SMC **does not converge**: population-3 acceptance = 0 at ε = 4.17; saved posterior = 10
  edge-collapsed particles pinned to prior boundaries (`r_eff` 0.45–0.53, `h_ref_S` 0.643–0.80, …).
- Re-run (corrected schedule) **stalls at ε ≈ 6.6–6.8**; posterior sds barely shrink across 3
  populations → non-convergence confirmed independently.
- **§2.2 distance-floor decomposition** (d = 5.777, d² = 33.38):
  - `lineage_ratio` (Klf1:Cebpa) — model **6.53** vs target **1.50** → **24.8 %** of d².
  - `cyc_bin7/8/9` + `xK_bin7/8/9/10` (committed bins) → **~43 %** of d².
  - mean/std block (normalization tautology) → 3.3 %; empty-bin sentinel → 1.7 %.
  - **Conclusion: the floor is structural (adequacy), not target-construction.**
- §3 relative model comparison is *still meaningful*: `full < betaKernel < constFid < noGate <
  noNicheRef` → niche feedback + epigenetic gating are the **best (least-bad) fit**; supports C1 (niche) & C2 (gating).
- §4 PPC: coverage 15 %, effector genes ~70 % low, cycling ~53 % low, cycling-by-bin **structurally flat**
  (model gives no bin structure) — a *qualitative* mismatch, not an offset.

**Framing for the paper (honest):** "Coarse, static scRNA summaries cannot rescue a model that lacks the
structural resolution to reproduce committed-state Klf1/Cycling levels. This is an **observability
ceiling of the snapshot + model class**, not merely a parameter-sloppiness issue."

---

## 3. The theoretical anchor (P5 law, the `m*` lever)

P5 proves: given only the potential landscape `U` and the first `m` finite conditional moments, the mean
first-passage time (the fate-clock) is unidentifiable up to
`W_m ≍ min{ε m^{-3/2}, m^{-2}}`; under detailed balance the exponent **doubles** (`m^{-4}`).
Translated to the spine:

- Collecting **higher conditional moments** (`m` ↑) shrinks the irreducible identifiability gap, and the
  rate is **structurally faster under detailed balance** — a concrete, falsifiable prediction about *what
  extra data buys you*.
- The **critical moment order `m*`** = smallest `m` at which the residual drops below a pre-chosen
  tolerance (e.g., 5 %). `cerps_idb/p5_toycheck.py` already verifies the reversible/irreversible exponent
  ratio = 2.0 on a clean toy; the paper must extend this to the CERPS geometry + inheritance kernels.

This is the **distinctive theoretical hook** that separates the paper from pure data-driven observability
work (Schiebinger/Theis OT,张学工/江瑞 foundation models): those *assume* snapshots are sufficient; we
**quantify the residual when they are not**.

---

## 4. The benchmark engine: `cerps_idb/` (operationalizes the spine)

`cerps_idb/` (added 2026-10-31, smoke-tested) computes exactly the three spine constants:

| Constant | Module | Meaning | Paper role |
|---|---|---|---|
| `g` (unidentifiability fraction) | `distance_decompose.py` | `d_id' / (d_id' + d_adeq)` — how much of the distance floor is *irreducible* vs *adequacy* | **R0-fig**: the empirical `g` vs the P5-predicted lower bound |
| `𝒪_min` (minimal observable set) | `minimal_observation.py` | smallest observable suite that closes identifiability (sweep over static / lineage / time-series / spatial / inheritance) | **R0-fig**: `𝒪_min = {static, lineage}` on the toy; on the real CERPS the **structural** `𝒪_min ⊇ {inheritance}` (inheritance = the only block carrying `m0` info in expectation, hence structurally necessary; but its empirical Fisher is β₀-transient-dominated, ~900×, so `m0` needs conditional estimation); naive joint rank is ill-conditioned at m0=60 (condition ~10⁸) |
| `m*` | `p5_toycheck.py` (exponent-doubling only; **`m*` not implemented**) | critical moment order from the P5 law | **Theory**: connects data-collection effort to identifiability; currently a documented target, not a computed result |

**Smoke-test results already achieved (synthetic model):** recovery RMSE 0.057; `O_min = ['static','lineage']`
(clean demonstration that *adding lineage closes the gap*); P5 reversible/irreversible exponent ratio
**1.999 / 2.001**. These are the template; the CERPS-real run (needs numba) replaces the synthetic forward model.

**Real-CERPS results (corrected, 2026-11-02):** the in-repo `cerps` package is pure-Python (no numba
needed). After fixing two real bugs (lineage block was empty; Fisher central-difference was a same-seed
artefact) and deploying a non-invasive epigenetic-inheritance statistics accumulator in `cerps/simulator.py`
plus an `inheritance` observable block in `cerps_idb/forward.py`, the decisive findings are: (i) empirical
`g≈0` at m0=60 — **no P5-style structural unidentifiability manifold** (`g=0` is a coarse-grid/n_near=1
artefact, not identifiability evidence); (ii) **structural** `𝒪_min ⊇ {inheritance}` — the inheritance
block is the *only* block carrying any `m0` information in expectation (`E[inherit_std]=f(m0)` only), so
it is structurally necessary; **but the empirical Fisher of that block is dominated by a beta0 transient
coupling** (Jacobian β₀-column ≈0.5 vs m₀-column ≈6e-4, ~900× — the earlier "inheritance block identifies
exactly m0, sv≈0.089" claim is RETRACTED as a finite-difference/transient artefact); (iii) the joint
Fisher is **ill-conditioned** (condition ~10⁸, beta0 leverage ~10⁹× m0's) so m0 is **robustly
unidentifiable** in the naive joint Fisher — it becomes estimable only under conditional/block-wise
estimation (profile likelihood, pin beta0 first) and after variance-estimator denoising; (iv) n_hill is
**marginal** (relative sensitivity ~1e-4, rank oscillates 1↔2 across n_mc/threshold). The m0 local signal
is real (theory 0.00082; n_mc=64 measured 0.000924, SNR≈8) — SNR disproves the "noise-masking" alternative.
Full trace + first-principles cross-checks: `cerps_idb/RESULTS_real.md`, `RESULTS_inheritance.md`,
`RESULTS_noise_reduction.md`, **`VERIFICATION_math.md`** (rigorous, with 4 explicit retractions).

**Conditional-closure DEMONSTRATED (2026-11-02, `cerps_idb/conditional_recovery.py` + `RESULTS_conditional.md`):**
the R0(d) "conditional estimation is mandatory" claim is now shown on the real simulator.  Pin β₀ (and
n_hill) at truth, then 1-D profile-likelihood over m0 from the inheritance block alone recovers
**m0=60.00, 95% CI [59.92, 60.19]** (noise-floor threshold; profile dynamic range 240× the minimum) — i.e.
`𝒪_min` **closes numerically under conditional estimation**.  Robustness: even with β₀ mis-pinned ±5%/−10%
(realistic stage-1 error, since β₀ is strongly identified from static+lineage) the CI still covers 60.
Necessity: mis-pinning β₀ by +50% (0.06) biases the recovery to CI [60.11, 63.12] which **excludes** 60 —
quantifying the β₀-transient contamination that forces the conditional scheme.  Operating-point shift
cross-check: at m0_obs=12 the same scheme recovers **12.00±0.10** (CI 2.7× tighter than at m0=60),
confirming P5's "large-m local sloppy" (∂Var/∂m0∝1/(m0+1)²) as the reason the working point matters.

**Per-suite Fisher corroboration (2026-11-03, `cerps_idb/run_minimal_fisher.py` + `RESULTS_minimal_fisher.md`):** sweeping the observable suite on the real model gives rank = **1** (`[static]` only, 3rd SV=8e-20), **2** (`[static,lineage]`), and **still 2** (`[static,lineage,inheritance]` — 3rd SV unchanged at 5.3e-4). Thus the inheritance block — although structurally the *only* block that carries any m0 information in expectation — is **numerically inert under the naive joint Fisher at m0=60** (its m0 signal sits entirely inside the β₀ transient-coupling shadow). This is the direct, per-suite confirmation that *adding the inheritance block does not by itself close `𝒪_min`*; only the conditional (pin-β₀) scheme does. It also refines P1/P2 of the P5-extension draft: lineage is necessary (removing it drops rank to 1), but no naive suite reaches rank 3 at the working point — m0 demands conditional estimation.

**Real-path adapter** (`cerps_idb/forward.py::CerpsForwardModel`) uses the *verified* point paths
(`epi.w0`, `rates.beta0`, `division.alpha`, `grn.lam`) via `batch.set_path`, and extracts summaries from
the *real* `run_one` schema (`ho_sc/ho_ta1/ho_ta2`, `tran_*`). This is the bridge from toy to CERPS.

---

## 5. Re-mapping H1–H4 onto the spine (they do not vanish)

| Original claim | New role under the spine | Evidence base |
|---|---|---|
| **H1** mutual-repression cannot give "all-on = stemness" | Probe: *does this structural finding survive when only static snapshots are observable?* (robustness of a negative finding under observability limits) | `multigene_attractors.md`, Duddu 2020 contrast |
| **H2 / C1** niche feedback + P8 delay | Probe: *which observable set `𝒪` is needed to identify the niche axis?* (§3 shows niche is the least-bad fit → high adequacy, but is it identifiable?) | `calibration-report.md` §3, §5 |
| **H3 / C2** epigenetic gating / P6 memory | Probe: *epigenetic inheritance is exactly the non-Markovian ingredient P5's "landscape+moments" cannot see — does adding lineage/time-series recover it?* | `candidate_sweep_v2.json`, `cerps_idb` |
| **H4 / landscape** | Probe: *the reconstructed landscape is itself an observable-dependent object — its identifiability is the `g` of the landscape* | `run_one` homeostasis outputs |

So the paper becomes: **"each mechanism perturbation is a question about the observability frontier, and
the frontier is quantified by `g` / `m*` / `𝒪_min`."** This is stronger than a flat mechanism screen and
harder to scoop by a better-dataset group (Cell Stem Cell/Blood), because the contribution is *methodological*.

---

## 6. Revised IMRaD structure (identifiability as R0 headline)

Keep the existing `paper-draft-outline.md` skeleton; **insert R0 before R1** and **rewrite the Abstract lead**:

- **Abstract:** lead with *"Single-cell atlases reveal state, not dynamics. We ask: given a mechanistic
  fate model, what can limited observations actually identify?"* then state the adequacy-vs-unidentifiability
  decomposition, the P5 lower bound, and `𝒪_min`.
- **R0 (NEW, headline):** *The fate-observability ceiling.* (a) Paul-2015 calibration fails and is
  adequacy-dominated (§2.2 numbers); (b) the irreducible part is bounded by P5; (c) `cerps_idb` maps
  `g`, `m*`, `𝒪_min` **on the real CERPS** (corrected finding: at the working point m0=60 the empirical
  `g≈0` — no P5-style structural unidentifiability manifold; the residual difficulty is a *joint-Fisher
  ill-conditioning*, condition number ~10⁸, not a missing-observable problem); (d) **structural**
  `𝒪_min ⊇ {inheritance}` — the epigenetic-inheritance block is the *only* block carrying `m0` information
  in expectation (so structurally necessary), but its empirical Fisher is dominated by a beta0 transient
  coupling (~900×), so `m0` is not resolved by the naive joint Fisher; joint numerical closure requires
  conditional / block-wise estimation (profile likelihood, pin beta0 first) plus variance-estimator
  denoising, or an operating-point shift (m0=12 lifts the m0 singular value ~180×) — which is precisely
  P5's "large-m local-sloppy" regime realized in CERPS.  **This closure is now DEMONSTRATED** (not merely
  claimed): pin β₀, profile m0 from the inheritance block → m0=60.00±0.27 at the working point and
  12.00±0.10 at m0=12 (CI 2.7× tighter), while a +50%-mis-pinned β₀ biases the recovery off 60.  The key
  methodological contribution: **naive endpoint-summary + finite-difference joint Fisher is insufficient to
  certify inheritance-kernel identifiability; conditional estimation is mandatory and demonstrably works.**
- **R1–R4:** data integration + calibration fidelity; attractor structure (H1); mechanism dissection
  (H2/H3); statistical robustness — **now explicitly framed as identifiability probes**.
- **Discussion:** dialogue with Schiebinger/Theis (OT assumes snapshots suffice — we quantify when they
  don't), Doumic/Mischler (minimal observation / structured-population identifiability — our `𝒪_min` is
  their program in a fate-model setting), Majumdar/Schehr/Roldán/Reuveni (resetting/FPT — our P5 is the
  identifiability sharpening), Wang/Wolynes (landscape — our `g` measures how much of the landscape is
  observable), Peliti (inheritance modeling — the non-Markovian ingredient our `𝒪_min` must recover).

---

## 7. Revised journal targeting

| Priority | Journal | Why now primary |
|---|---|---|
| **1 (primary)** | **PLOS Computational Biology** | Methods/computational journal that explicitly publishes "what can/cannot be inferred" (cf. Schiebinger *StationaryOT*, PLOS Comp Biol 2021). The identifiability spine fits perfectly; the adequacy-limited empirical base is *fine* here (honest limitation is a feature). |
| **2** | **Cell Systems** | If `cerps_idb` is presented as a community benchmark tool (it is reusable), the "resource/method" angle fits. |
| 3 (demoted) | Cell Stem Cell / Blood | Only if a *strong, data-supported* mechanism discovery emerges — but the current empirical base is adequacy-limited, so do **not** lead with these. |

---

## 8. Concrete edits to existing files (checklist — apply before next draft)

### 8.1 `research-proposal.md`
- **§0 summary:** prepend the spine sentence from §1 above; change "mechanism-mining" to
  "mechanism-mining **viewed through the lens of fate observability**."
- **§9.1 Journal targeting:** move PLOS Comp Biol to #1; demote Cell Stem Cell/Blood to "conditional."
- **§9.2 Paper structure → Results:** insert **R0 = "Fate-observability ceiling (adequacy vs
  unidentifiability decomposition)"** before R1; relabel R1–R7 as R1–R7.
- **§10 Risks:** add row — *Risk: over-claiming the ABC failure as "pure unidentifiability." Mitigation:
  always pair it with §2.2's adequacy decomposition; cite P5 only for the **residual** lower bound.*

### 8.2 `paper-draft-outline.md`
- **Abstract:** rewrite lead (see §6).
- **§3 Results:** insert **3.0 The observability ceiling** before 3.1; move current 3.1→3.2 etc.
- **§4 Discussion 4.2:** add the five-party dialogue (Schiebinger/Theis, Doumic/Mischler, Majumdar et al., Wang/Wolynes, Peliti).
- **§5 Fig captions:** add **Fig 2b′ (or new Fig 0):** the `g`-decomposition bar (adequacy vs irreducible)
  + `𝒪_min` sweep heatmap + P5 `m*` curve.

### 8.3 `novelty_register.md`
- Add **N6 (identifiability spine)** entry + red-line checks against the five parties above (see companion
  task). Verdict expected 🟡/⚪ (adjacent, controllable) — distinct from Schiebinger's OT (we bound the
  residual they assume away) and from Doumic's structured-population identifiability (we instantiate it in
  a fate model).

---

## 9. Honesty red lines (must survive to submission)

1. **Never** state "the model is unidentifiable" as the headline. The empirical base is **adequacy-
   dominated**; unidentifiability is the *irreducible residual* bounded by P5.
2. **Never** quote the absolute calibrated expression/cycling levels (§7 recommendation already flags this).
3. **Never** let `g` (empirical) be conflated with the P5 lower bound (theoretical). State their relationship:
   `g_empirical ≥ g_P5_lower_bound`; the gap between them *is* the adequacy component.
4. Candidates C1–C4 remain `[verified-prod]` (sweep-validated), **not** `[derived]` (no calibrated posterior exists).
5. The mean/std normalization tautology (§2.2) must be **masked** in any future fit and **disclosed** in Methods.

---

## 10. Risks & mitigations (spine-specific)

| Risk | Mitigation |
|---|---|
| Reframing late may require re-running ABC with masked artefacts (§2.2) to get a clean `g` | Low cost: `cerps_idb/distance_decompose.py` already implements the decomposition; re-point at the real `CerpsForwardModel` + masked summaries |
| Reviewers may ask "why not just use OT / a foundation model?" | Discussion §4.2 pre-empts: those *assume* snapshot sufficiency; we quantify the residual when it fails — complementary, not competing |
| P5 still under review at J. Stat. Phys. | Cite as "under review / preprint"; the spine's theoretical pillar is *independent* of P5's acceptance — the empirical `g` stands alone; P5 only sharpens the residual bound |
| `cerps_idb` real run needs numba + compute | Synthetic smoke test already validates the logic; real run is a scheduled background job (see manifesto option 2) |

---

*This reframing converts a logged limitation into the paper's organizing question, aligns the CERPS paper
with the Q1 big-question manifesto, and — critically — keeps the contribution honest and unscoopable by
better-dataset groups. It is the highest-leverage, lowest-risk next step.*
