# CERPS Candidate Mechanism Register — HSC Differentiation (real-data populated)

> **Companion.** Implements §8 of `candidate-mechanism-selection-protocol.md` with **real, citable public-dataset evidence** (this is the first data-backed candidate list; prior §8 was a placeholder). Read together with `novelty_register.md` (adversarial gate) and `adversarial-literature-review-protocol.md`.
>
> **Discipline reminder.** Mechanisms = combinations of primitives **P1–P8** (closed vocabulary, no free association). Single primitive = ablation control only; two-primitive interaction = main productive zone; ≥3 primitives require a dimensionality-reduction plan first. Every candidate below is falsifiable inside CERPS via a switchable parameter.
>
> **Status tags.** `[lit]` = established by cited literature; `[to-be-verified]` = must be confirmed by CERPS simulation after calibration.
>
> **Author.** Rongsheng Huang, School of Science, Jimei University, Xiamen 361021, China; hrs@jmu.edu.cn. NSFC 12401641.

---

## 1. Data → primitive nomination map (real datasets)

Each row is a *real* dataset whose published findings nominate specific CERPS primitives. Nomination is allowed **only** when a concrete observed phenomenon is cited (protocol §2).

| Dataset (accession) | Publication | Real observed phenomenon | Nominated primitive(s) | Evidence type |
|---|---|---|---|---|
| **GSE81682** | Nestorowa et al., *Blood* 2016 (PMID 27365425) | scRNA-seq of 1,656 mouse HSPCs; pseudotime trajectories for lymphoid / erythroid–megakaryocytic / granulocyte–macrophage branches; GM & EM branches share upregulation of **cell-cycle & oxidative-phosphorylation programs** | **P2** (cycle / temporal driver), **P5** (state), supports continuum | `[lit]` published abstract + GEO summary |
| **GSE89433** | Velten et al., *Nat Cell Biol* 2017 (PMID, doi:10.1038/ncb3493) | scRNA-seq of human HSPCs; **CLOUD-HSPCs** — lineage commitment is a *continuous* process, unilineage-restricted cells emerge from a continuum; **combinatorial gene-expression modules** | **P2**, **P5**, **P3** (division-coupled heterogeneity) | `[lit]` published abstract |
| **GSE53359** | Lara-Astiaso et al., *Science* 2014 (doi:10.1126/science.1256271) | scATAC-seq of mouse HSCs; chromatin-state dynamics; 48,415 enhancer regions, 17,035 lineage-specific *de novo*; enhancers open in undifferentiated states and close with maturation; authors state the process is **"more dynamic and flexible than previously thought"** | **P5** (epigenetic state), **P6** (memory / plasticity window) | `[lit]` published abstract |
| **GSE96772** | Buenrostro et al., *Cell* 2018 (PMID 29706549) | scATAC-seq of human hematopoiesis; **continuous regulatory landscape**; lineage-bias variation in multipotent states; GMP heterogeneity; explicitly frames results on a **Waddington landscape** | **P5**, **P6**, supports Fig 3 landscape framing | `[lit]` published abstract |
| **CARLIN** | Bowling et al., *Cell* 2020 (PMID 32413320) | CRISPR-barcoding of HSC clones; **intrinsic biases in fetal-liver HSC clone activity**; **clonal bottleneck** after injury; HSC clones preferentially localize along long bone (expansion potential **niche-influenced**) | **P3** (partitioning / inheritance), **P5** (state inheritance), **P1** (niche feedback) | `[lit]` published abstract |
| **RNA velocity** | La Manno et al., *Nature* 2018 (doi:10.1038/nature25915) | spliced/unspliced ODE model predicts future cell state; **explicitly assumes a Markovian process** ("cell fate depends only on the current state") | **P6** (non-Markovian memory directly challenges this assumption) | `[lit]` published method + reviews |

> **Active-primitive subset for HSC** = {P1, P2, P3, P5, P6}. P4 (quorum) and P7 (spatial coupling) are *not* directly nominated by the core datasets above and require spatial/CellPhoneDB evidence before promotion (see §5).

---

## 2. Candidate pool (§8 populated with real evidence)

Triple scoring: **Priority = 0.4·Novelty + 0.35·Data + 0.25·Falsifiability** (each 1–5). Novelty reflects residual gap after the adversarial gate in `novelty_register.md`.

### C1 — Niche feedback with delayed response  (P1 × P8)
- **Combination:** `rates.beta_SC = β0·θ/(θ+Q)` (P1) × `RatesConfig.delay_steps > 0` (P8).
- **Nomination basis (real):** GSE81682 pseudotime shows branch-specific temporal programs; Dray et al. 2021 (*Cell Stem Cell*, PMID 33823144) demonstrates a **9–12 day delayed dispersion effect** among neural stem cells — establishing delayed feedback as a real niche mechanism *in a different stem-cell system*. The HSC-specific delayed-niche-feedback instantiation is our novel angle.
- **Falsifiable H (H2):** *If* P8 delay in the niche-feedback loop drives HSC quiescence oscillation, *then* enabling `delay_steps>0` in CERPS anchored on `legacy_config()` yields a measurable phase lag / altered clone-size variance consistent with CARLIN clonal dynamics. `[to-be-verified]`
- **Scores:** Novelty 4 · Data 3 · Falsifiability 5 → **Priority 3.90**.

### C2 — Epigenetic inheritance + non-Markovian memory  (P5 × P6)
- **Combination:** `EpiConfig` (P5) × `MemoryConfig(enabled=True)` (P6).
- **Nomination basis (real):** GSE53359 & GSE96772 show chromatin is dynamically primed and "more flexible than thought" (P5/P6); 2024 *Trends Cell Biol.* review (PMID-per-CERPS-audit) shows epigenetic landscape differs between HSCs of distinct lineage bias *prior* to transcription (P5); RNA velocity (La Manno 2018) is explicitly Markovian — our P6 is the quantitative challenge to that assumption.
- **Falsifiable H (H3/H4):** *If* epigenetic state carries non-Markovian memory, *then* CERPS with `MemoryConfig.enabled=True` produces progeny-fate correlation exceeding what the current state alone predicts, matching within-clone correlation in CARLIN barcodes. `[to-be-verified]`
- **Scores:** Novelty 3 · Data 4 · Falsifiability 5 → **Priority 3.85**.

### C3 — Division partitioning + state inheritance  (P3 × P5)
- **Combination:** `DivisionConfig.alpha` (P3) × `epigenetics`+`div_count` (P5).
- **Nomination basis (real):** CARLIN (Bowling 2020) reveals intrinsic clone biases and a post-injury bottleneck (division-coupled history, P3); Wu & Tzanakakis 2012 (*PLoS One* 2012, PMID 23226362) quantify stochastic partitioning as ~17% of hESC NANOG noise (P3 foundation); GSE89433 shows division-coupled heterogeneity (P5).
- **Falsifiable H:** *If* partitioning noise at division is a significant fate-determining input, *then* varying `DivisionConfig.alpha` in CERPS shifts the SC-fraction / lineage-bias distribution beyond the mean-field expectation. `[to-be-verified]`
- **Scores:** Novelty 3 · Data 3 · Falsifiability 5 → **Priority 3.50**.

### C4 — Mutual-repression network (control / negative finding, not a mechanism candidate)
- **Combination:** G≥3 `GRNConfig` with all-repression `B` matrix (single / double primitive, used as ablation control).
- **Nomination basis (real):** GSE81682 & GSE89433 scRNA show diverse HSPC states; prior audit (`docs/multigene_attractors.md`) measured **single-on dominant ~93%, double-on tail ~7%, all-on only ~0.5–1%** under full mutual repression — *opposite* in distribution direction to Duddu 2020 (single-on ~60% / double-on ~36% / triple excluded).
- **Role:** **Refutes** the "all-on = stemness" metaphor (Boyer 2005-style mutual-activation core is instead implicated). Becomes a *negative/control finding* in Results, not a positive mechanism candidate.
- **Scores:** Novelty 4 · Data 5 · Falsifiability 5 → **Priority 4.60** (but excluded from the positive-candidate pool by design).

---

## 3. Priority ranking and gate status

| Rank | Candidate | Priority | Adversarial gate (`novelty_register.md`) | Decision |
|---|---|---|---|---|
| 1 | C4 (negative finding) | 4.60 | 🟡 controllable (quantitative refutation) | Results control / Discussion |
| 2 | C1 (P1×P8) | 3.90 | 🟡 adjacent (cite Dray 2021, draw boundary) | **Into Results** |
| 3 | C2 (P5×P6) | 3.85 | 🟡 adjacent (mechanism known, ours = quantitative) | **Into Results** |
| 4 | C3 (P3×P5) | 3.50 | 🟡 adjacent (coupling to HSC bias is the angle) | **Into Results** (provisional) |

No 🔴 (substantive scooping) or un-argued 🟠 entries were found → all four may enter the manuscript pending the simulation verification in §4.

---

## 4. Falsifiability / execution checklist (maps to Runbook)

- [ ] Calibrate on `legacy_config()` anchor using GSE81682/GSE89433 scRNA initial states + CARLIN clone fractions (Runbook `03_build_config` + `04_calibrate` via `cerps-sbi`).
- [ ] C1: `batch.sweep` over `rates.delay_steps ∈ {0,2,4,8}`, ≥8 seeds; measure quiescence-oscillation phase & clone-size variance; `health_check` confirms CFL/`dt` error ≪ effect.
- [ ] C2: toggle `MemoryConfig.enabled`, sweep `mem_couple`; compare progeny-fate correlation to CARLIN within-clone correlation.
- [ ] C3: sweep `DivisionConfig.alpha`; report SC-fraction shift + permutation necessity vs `alpha=1` (no partitioning).
- [ ] C4: full mutual-repression GRN; reproduce ~93% single-on / ~0.5–1% all-on; **correct `label==0` continuous-mode freeze artifact** before quoting all-on fraction.
- [ ] Every quantitative claim carries `[to-be-verified]` until the above sims are run and the hold-out 2-Wasserstein / PPC pass.

---

## 5. Out-of-scope primitives (require additional data before promotion)

- **P4 (quorum sensing)** and **P7 (spatial coupling):** not nominated by the core six datasets. Promote only after adding spatial-transcriptomics (Visium/Slide-seq) + CellPhoneDB/NicheNet ligand–receptor inference; otherwise keep as Discussion outlook, not Results.
- **P2 (cycle driver):** nominated via GSE81682 cell-cycle programs but modeled only as an external `a_tf` periodic term; treat as a covariate, not a standalone candidate.

---

## 6. Honest boundary (carried into the paper's Limitations)

- CERPS `u` is **one scalar per gene** — epigenetic claims stay at the "gene-activity layer"; molecular CpG/TF mechanisms need external validation.
- **Continuous mode ≠ legacy** — all mechanism comparisons use the same-family classification anchored on `legacy_config()`.
- CERPS is **semi-quantitative / mechanism-screening**, not a molecular-resolution predictor.
- **No native parameter inversion** — calibration depends on the external `cerps-sbi` wrapper.
- **Non-bit-level reproducibility** — record `numba`/`numpy` versions.
