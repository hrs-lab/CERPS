# Independent first-principles audit

`first_principles_audit.py` re-derives the CERPS mathematical claims from their
defining equations and checks each one by at least two independent routes.  It
does **not** import or run the repository's own verifiers (`verify_all`,
`run_minimal_fisher`, `conditional_recovery`, ...), so a bug in those verifiers
cannot validate itself.

Run from the repository root:

```bash
python verification/first_principles_audit.py
```

The script writes `verification/results.json` and prints a compact table.

## What is checked

| section | claim | independent routes |
|---|---|---|
| A | Euler–Maruyama OU stationary variance `1/(1-dt/(2ζ))`; exact scheme variance 1 | analytic + 42M-step Monte Carlo |
| B | epigenetic relaxation rate `w0+w1·act+e0+e1(1-act)` and fixed point | algebraic identity + finite difference |
| C | Beta kernel `E=φ`, `Var=φ(1-φ)/(m0+1)`; cpg moment kernel matches first two moments | quadrature + Monte Carlo; skewness comparison |
| D | mechanistic cpg fixed point `p_d/(1-p_m+p_d)` vs beta fixed point | closed form + root solve |
| E | truncated normal tail is not a point mass; mean/variance correct at φ=0.02 | 100k draws at three targets |
| F | binomial partitioning moments; `alpha=0` rounding bias at f=0.123 | 200k draws + closed form |
| G | G=2 product GRN equals the hand-written legacy ODE; product vs additive with `b_base=2` differs | direct step comparison |
| H | boundary mismatch `[0,3]^G`: G=2 analytic, G=3/4 Monte Carlo | quadrature + 4M/2M draws |
| I | CFL sub-step count; trilinear interpolation is exact for a linear field | closed form + grid field |
| J | senescence uses the actual `1-H_S` increment; stem-like cell at d=14.9 survives | direct `rates.rates` call |
| K | Fisher `weight` is precision (1/σ²), not 1/σ | linear toy with known Jacobian |
| L | `g` is grid-dependent: a perfect model can return g=0 because `n_near=1` | synthetic model at three grid sizes |
| M | `p5_toycheck` is circular (data generated from the law being "confirmed") | code inspection + fit output |

## Independent Fisher replicate spectrum

`fisher_replicates.py` builds the 16-dimensional summary without calling the repo
verifier, estimates `Sigma` from 120 independent runs, forms a common-random-number
central-difference Jacobian (20 seed pairs), and reports the spectrum under four
weightings.  Output: `verification/fisher_replicates.json`.

```bash
python verification/fisher_replicates.py
```

## Important caveats

* Section H uses a Monte Carlo estimate for G=3/4; the standard error at 4M
  draws is ~0.02 percentage points.
* Section L is a **counterexample**, not a passing test: `g=0` does not imply
  adequacy domination.  See `docs/verification_2026-11-30.md` §6.
* Section M is also a **negative** check: the P5 exponent-doubling relation is
  an external theorem (Huang, J. Stat. Phys., under review) and is not proved
  anywhere in this repository.  The toy script only validates its own
  log-log estimator.
