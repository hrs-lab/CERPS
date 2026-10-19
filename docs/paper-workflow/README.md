# Paper Workflow — CERPS + Public Data → High-Impact Paper

This folder collects the methodology documents for turning the **CERPS** general
cell-differentiation model and public biological datasets into a publishable,
high-impact paper. The documents are split into a **strategy layer** (research
process, causal logic, paper architecture) and a **tactics layer** (executable
shell/Python, API calls).

## Documents

| File | Layer | Content |
|---|---|---|
| `paper-workflow-playbook.md` | Strategy (7 stages) | The research workflow: how to combine CERPS + public data to produce a paper; DoD gates per stage; honest-boundary section. |
| `research-proposal.md` | Proposal | Design of the HSC-differentiation mechanism-mining study: scientific questions, H1–H4, data catalog, pipeline, statistics, milestones. |
| `execution-runbook.md` | Tactics (shell) | Directly executable commands/scripts (`00_env` … `08_run_all`) mapped to the real `hrs-lab/CERPS@main` API. |
| `adversarial-literature-review-protocol.md` | Stage-1 DoD gate | Search queries + exclusion checklist (personal red lines + CERPS/HSC domain priors) + novelty decision matrix. |
| `candidate-mechanism-selection-protocol.md` | Mechanism nomination | Closed primitive vocabulary P1–P8, data→primitive mapping, two-primitive composition, triple scoring, adversarial gate, AI-assistant role. |
| `paper-draft-outline.md` | IMRaD skeleton | Title candidates, Abstract, H1–H4, Methods, Results, Discussion, 7-figure captions, Supplementary, to-close list. |

## Core thesis

CERPS is a **controlled causal-inference sandbox**, not a black box. The paper's
novelty comes from **closing the tension** between "the phenomenon revealed by
data" and "the mechanistic explanation given by CERPS counterfactual
experiments". Data alone gives only correlation; model alone gives only
hypothesis — their coupling is the selling point.

## How to use

1. Start with `paper-workflow-playbook.md` for the seven-stage logic.
2. Before any novelty claim, run `adversarial-literature-review-protocol.md`.
3. To select which mechanisms to test, follow `candidate-mechanism-selection-protocol.md`.
4. For the HSC demonstration design, see `research-proposal.md`; for the writing skeleton, `paper-draft-outline.md`.
5. For execution, follow `execution-runbook.md`.

## Honest boundaries (must appear in the paper's Limitations)

- Semi-quantitative anchoring (anchor on `legacy_config()`); `u` is a single scalar per gene; continuous mode ≠ legacy (not a smooth substitute); no native parameter inversion (needs `cerps-sbi`); statistically reproducible, not bit-level reproducible.

---
*Chinese working versions of these documents live in the local WorkBuddy workspace; this folder is the English, repository-versioned copy.*
