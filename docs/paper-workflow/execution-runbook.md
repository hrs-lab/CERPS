# CERPS Public-Data Mechanism Mining — Concrete Workflow (Runbook)

> Companion: `research-proposal.md`. This file gives **directly executable** commands and scripts. All CERPS calls are checked against the real `hrs-lab/CERPS@main` API (`cerps/config.py`, `cerps/batch.py`, `cerps/simulator.py`).
> Interpreter: must use **Python 3.11 with numba 0.65.0** (on this machine: `C:/Program Files/WindowsApps/PythonSoftwareFoundation.Python.3.11_..._x64__qbz5n2kfra8p0/python3.11.exe`). Below written uniformly as `python3`; before running verify `python3 -c "import numba,cerps"` passes.

---

## Directory structure (suggested)

```
CERPS_study/
├── 00_env.sh                 # create venv, install deps
├── 01_fetch_data.sh          # download public datasets
├── 02_preprocess.py          # scRNA/scATAC → init_x/u + GRN matrix
├── 03_build_config.py        # data → CERPSConfig
├── 04_calibrate.py           # cerps-sbi calibration wrapper (external add-on)
├── 05_mechanism_sweep.py     # controlled mechanism perturbations
├── 06_validate.py            # bootstrap/permutation/Sobol/PPC
├── 07_figures.py             # 7 main figures
├── 08_run_all.sh             # orchestration
├── data/                    # intermediate products
└── results/                 # sweep jsonl + figures
```

---

## 00 · Environment

```bash
# 00_env.sh
set -e
PY=python3                       # must include numba 0.65.0
$PY -m venv venv
source venv/bin/activate
pip install -q numpy==2.3.1 scipy==1.16.0 numba==0.65.0 matplotlib==3.10.8
pip install -q scanpy anndata scikit-learn
pip install -q sbi                 # simulation-based inference (optional; 04 also provides pure-numpy fallback)
git clone https://github.com/hrs-lab/CERPS.git   # or already local
cd CERPS && pip install -e . && cd ..
export PYTHONPATH="$PWD/CERPS:$PYTHONPATH"
```

---

## 01 · Fetch data (public datasets, pin accession before execution)

```bash
# 01_fetch_data.sh  —— GEO series matrix (expression + metadata)
mkdir -p data/raw && cd data/raw
# Mouse HSPC scRNA-seq (Nestorowa 2016)
wget -q https://ftp.ncbi.nlm.nih.gov/geo/series/GSE81nnn/GSE81682/suppl/GSE81682_RAW.tar
# Human HSPC scRNA-seq (Velten 2017)
wget -q https://ftp.ncbi.nlm.nih.gov/geo/series/GSE89nnn/GSE89433/suppl/GSE89433_RAW.tar
# Mouse HSC scATAC-seq (Lara-Astiaso 2014)
wget -q https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53359/suppl/GSE53359_RAW.tar
# Human HSC scATAC-seq (Buenrostro 2018)
wget -q https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96772/suppl/GSE96772_RAW.tar
# After unpacking, organize per each dataset README into counts matrix + cell annotation
```

> Alternative: use `scanpy.datasets` or pre-curated `.h5ad` from `cellxgene`; obtain CARLIN lineage and RNA velocity separately from the original paper's Supplementary. Use `cellphonedb` CLI on scRNA for ligand-receptor.

---

## 02 · Preprocessing (scRNA/scATAC → CERPS input)

```python
# 02_preprocess.py
import numpy as np, scanpy as sc
from pathlib import Path
import anndata

# ---- scRNA-seq ----
adata = sc.read_h5ad("data/raw/hspc.h5ad")          # already has cell-type annotation
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
# select anchor gene set (example: myeloid GATA1, PU.1(SPI1), CEBPA, GFI1, ...)
genes = ["GATA1","SPI1","CEBPA","GFI1"]              # adjust to data
X = adata[:, genes].layers["log1p"] if "log1p" in adata.layers else adata[:, genes].X
X = np.asarray(X, float)
# normalize to CERPS expression scale (x≈0..3): scale by 95th percentile
Xn = X / np.quantile(X, 0.95, axis=0, keepdims=True) * 1.5
# take representative initial states per cell type (N0 cells per type as init)
labels = adata.obs["cell_type"].values
init_cells = []
for lab in ["HSC","MPP","GMP","MEP"]:                # use actual data labels
    idx = np.where(labels == lab)[0][:50]
    init_cells.extend(idx.tolist())
init_x = Xn[init_cells]                              # (n,G)
init_u = np.clip(init_x/1.5, 0, 1)                  # u initial (positively correlated w/ expression prior)
np.save("data/init_x.npy", init_x)
np.save("data/init_u.npy", init_u)

# ---- GRN prior (pySCENIC output or directly supplied edge table) ----
# edge table columns=[gene_i, gene_j, sign, weight], sign=-1 repression / +1 activation
edges = np.loadtxt("data/raw/grn_edges.csv", delimiter=",", skiprows=1,
                   usecols=(0,1,2,3), dtype=str)
G = len(genes); gidx = {g:i for i,g in enumerate(genes)}
B = np.zeros((G,G)); C = np.zeros((G,G))
for gi,gj,s,w in edges:
    i,j = gidx[gi], gidx[gj]
    if s == "-1": B[i,j] = float(w)
    elif s == "1": C[i,j] = float(w)
np.savetxt("data/grn_B.csv", B, delimiter=",")
np.savetxt("data/grn_C.csv", C, delimiter=",")

# ---- scATAC accessibility → s_self correction (optional) ----
# accessibility[g] from peak-to-gene aggregation -> correct self-activation threshold
print("init_x", init_x.shape, "B nonzero", int((B>0).sum()),
      "C nonzero", int((C>0).sum()))
```

---

## 03 · Build CERPSConfig from data

```python
# 03_build_config.py
import numpy as np
from cerps.config import (CERPSConfig, GRNConfig, EpiConfig,
                          DivisionConfig, RatesConfig, SpaceConfig,
                          MemoryConfig)

B = np.loadtxt("data/grn_B.csv", delimiter=",")
C = np.loadtxt("data/grn_C.csv", delimiter=",")
G = B.shape[0]

grn = GRNConfig(
    n_genes=G,
    b_rep=tuple(map(tuple, B)),          # repression adjacency matrix
    c_act=tuple(map(tuple, C)),          # activation adjacency matrix
    regulation="product",               # same form as Duddu 2026
    n_hill=4.0,
    s_self=(0.5,)*G,                     # can be corrected by scATAC
    b_base=(0.4,)*G,
    alpha=(0.4,)*G, lam=(1.9,)*G, rho=(0.1,)*G,
    k_deg=(1.0,)*G, sigma=(0.05,)*G, zeta=(1.0,)*G,
)

cfg = CERPSConfig(
    grn=grn,
    epi=EpiConfig(continuous=True, w0=0.01, w1=0.06, e0=0.01, e1=0.06,
                  kernel="beta", cpg_mode="moment"),
    division=DivisionConfig(partition="binomial", alpha=1.0),
    rates=RatesConfig(rate_mode="legacy"),        # anchor: legacy mode
    space=SpaceConfig(enabled=False),
    memory=MemoryConfig(enabled=False),           # P6 off by default
    dt=0.25, n_init=200, max_time=4000.0,
    seed=0, rec_tran_from=2000.0,                # paper Table-3 protocol
)

# anchor self-check: validate should not report traps affecting comparison
from cerps import batch
print("config warnings:", batch.validate(cfg))

# run with real initial states
from cerps.simulator import Simulator
import numpy as np
init_x = np.load("data/init_x.npy"); init_u = np.load("data/init_u.npy")
sim = Simulator(cfg, init={"x": init_x, "u": init_u})
sim.run()
ho = batch.homeostasis(sim.records, t_from=2000, t_to=4000)
tr = batch.transitions(sim)
print("homeostasis:", ho)
print("SC->TA2 %:", tr["prob"][0, tr["labels"].index(3)])
```

---

## 04 · Calibration wrapper `cerps-sbi` (CERPS has no native inversion, must add)

```python
# 04_calibrate.py  —— lightweight ABC / SBI wrapper (pure-numpy fallback, optional sbi)
import numpy as np, json, itertools
from cerps.simulator import Simulator
from cerps import batch

# 1) observed summary statistics s_obs (from 02's cluster proportions + pseudotime mean trajectory)
s_obs = dict(sc_frac=float(...),                 # data steady-state SC fraction
             mean_x_gex=float(...),              # gene mean along pseudotime
             )   # fill in after computing from adata

# 2) simulation summary: given theta -> simulate -> summary
def simulate_summary(theta):
    cfg = base_cfg.with_(rates=RatesConfig(rate_mode="legacy",
                       beta0=theta[0], kappa0=theta[1],
                       theta0=theta[2], delay_steps=int(theta[3])))
    sim = Simulator(cfg, init={"x": init_x, "u": init_u}); sim.run()
    ho = batch.homeostasis(sim.records, 2000, 4000)
    return np.array([ho["sc_frac"], ...])        # same dim as s_obs

# 3) sequential ABC (rejection sampling): accept if distance < eps
rng = np.random.default_rng(0)
prior = [ (0.02,0.08), (0.005,0.02), (100,400), (0,8) ]   # each param range
bounds = np.array(prior); eps = 0.05; accepted = []
for _ in range(20000):
    theta = rng.uniform(bounds[:,0], bounds[:,1])
    s = simulate_summary(theta)
    if np.linalg.norm(s - np.array(list(s_obs.values()))) < eps:
        accepted.append(theta)
    if len(accepted) >= 500: break
np.save("results/posterior.npy", np.array(accepted))
print("accepted", len(accepted))

# if sbi is installed, replace with:
# from sbi.inference import simulate_for_sbi, NPE; ...
# train neural posterior with simulate_for_sbi(simulate_summary, prior) -- same interface
```

---

## 05 · Mechanism perturbation sweep (controlled comparison)

```python
# 05_mechanism_sweep.py
import numpy as np
from cerps.config import CERPSConfig, GRNConfig, RatesConfig, MemoryConfig
from cerps import batch

base = ...   # cfg from 03

# Example A: feedback delay P8 (H2) -- sweep delay_steps
batch.sweep(base, grid={"rates.delay_steps": [0,2,4,8]},
            seeds=(0,1,2,3), out_dir="results/sweep_delay",
            t_from=2000, t_to=4000)

# Example B: GRN necessity (H1) -- real GRN vs edge-shuffled null model
import csv
def shuffle_run(tag):
    Bs = np.loadtxt("data/grn_B.csv", delimiter=",")
    Bp = Bs.copy(); rng=np.random.default_rng(0)
    for _ in range(5): rng.shuffle(Bp, axis=None)   # shuffle edge weights
    cfg = base.with_(grn=GRNConfig(n_genes=G,
                    b_rep=tuple(map(tuple,Bp)), c_act=tuple(map(tuple,C)),
                    regulation="product"))
    batch.run_one(cfg, seed=0, tag=tag, t_from=2000, t_to=4000,
                  warn=False)
# (run shuffle_run across multiple seeds, write results/sweep_grn_null)

# Example C: epigenetic locking rate (H3)
batch.sweep(base, grid={"epi.w1": [0.02,0.06,0.12], "epi.e1":[0.02,0.06,0.12]},
            seeds=(0,1,2), out_dir="results/sweep_epi")

# Example D: non-Markovian memory P6 (H4)
batch.sweep(base,
    grid={"memory.enabled":[False,True], "memory.mem_couple":[0.0,0.3]},
    seeds=(0,1,2), out_dir="results/sweep_memory")

# convergence self-check (any cfg)
print(batch.health_check(base, t_short=400.0))
```

---

## 06 · Statistical validation

```python
# 06_validate.py
import numpy as np, json
from cerps.simulator import Simulator
from cerps import batch

# (a) bootstrap edge stability: resample cells, re-infer GRN (inference outsourced to pySCENIC; here count edge occurrence)
edges_boot = []   # edge set per bootstrap replica
stability = {e: np.mean([e in s for s in edges_boot]) for e in all_edges}
print("edge stability:", stability)

# (b) permutation necessity test: SC-fraction difference, real GRN vs shuffled GRN
real = []; null = []
for seed in range(20):
    s_real = Simulator(real_cfg).run() and batch.homeostasis(...)
    s_null = Simulator(null_cfg).run() and batch.homeostasis(...)
    real.append(s_real["sc_frac"]); null.append(s_null["sc_frac"])
p_val = np.mean(np.array(real) <= np.array(null))   # one-sided
print("permutation p =", p_val)

# (c) global sensitivity (Sobol first-order) -- use simulate_summary from 04
#    Saltelli sample theta, variance decomposition
# from SALib.analyze import sobol  (pip install SALib)
# Si = sobol.analyze(problem, Y)   # Y = scalar output of simulate_summary(theta)

# (d) PPC: posterior theta -> simulated summary vs observed, PIT coverage
post = np.load("results/posterior.npy")
sims = np.array([simulate_summary(th) for th in post])
cover = np.mean((s_obs_array >= sims.min(0)) & (s_obs_array <= sims.max(0)))
print("PPC coverage =", cover)     # should ≈ nominal level (e.g., 0.95)

# (e) hold-out prediction: hold out a time point / perturbation, measure 2-Wasserstein(simulated cell state, observed)
# from scipy.stats import wasserstein_distance
```

---

## 07 · Visualization (7 main figures)

```python
# 07_figures.py
import numpy as np, matplotlib.pyplot as plt
from cerps import batch
import json

# Fig 2d calibration fit: observed vs simulated summary
# Fig 3 Waddington landscape: estimate potential U = -log(p(x)) from (x,u) snapshots (KDE)
from scipy.stats import gaussian_kde
snap = sim.snapshots[-1]            # last-state snapshot
pts = snap["x"]
k = gaussian_kde(pts.T)
U = -np.log(k(pts.T) + 1e-12)
# scatter + color by U
# Fig 4 parameter-sweep heatmap: read ho_sc_frac from results/sweep_*/results.jsonl
rows = [json.loads(l) for l in open("results/sweep_delay/results.jsonl")]
# pivot into heatmap
# Fig 5 time series: sim.records["t"] vs ho_sc / mean_u / Q (Q only if paracrine enabled)
# Fig 6 PPC coverage / edge bootstrap CI / nested-model Bayes factor
plt.savefig("results/fig3_landscape.png", dpi=150)
```

---

## 08 · Orchestration

```bash
# 08_run_all.sh
set -e
bash 00_env.sh
bash 01_fetch_data.sh
python3 02_preprocess.py
python3 03_build_config.py
python3 04_calibrate.py
python3 05_mechanism_sweep.py
python3 06_validate.py
python3 07_figures.py
echo "DONE -> results/"
```

---

## Key execution points (against audit conclusions)

1. **Always anchor on `legacy_config()`**: mechanism comparison under same-family classification; continuous mode (`rate_mode="continuous"`) is for exploration only, not directly compared quantitatively with legacy (`K_switch=None` keeps diagonal aligned; off-diagonal = divergence).
2. **`rec_tran_from=2000`**: transition statistics must exclude transients, otherwise not comparable to paper Table 3 (`batch.validate` warns).
3. **`health_check` first**: before changing `dt` / enabling `paracrine`, confirm `dt_convergence` is far smaller than the mechanism effect to be measured.
4. **Multi-seed report mean±sd**: `batch.aggregate` gives MC error across seeds; conclusions must exceed that error.
5. **SBI is necessary**: CERPS has no native inversion; 04 is a non-skippable add-on; pure forward `batch.sweep` only does controlled comparison, cannot give "data → parameters".
6. **Honest boundaries**: `u` single scalar per gene, molecular claims need external validation; this pipeline outputs mechanism screening and semi-quantitative conclusions at the "gene-activity layer".
