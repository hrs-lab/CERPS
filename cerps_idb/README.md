# cerps_idb — CERPS Identifiability Benchmark

把 CERPS 的标定失败（ABC-SMC 对 Paul 2015 不收敛，见
`docs/paper-workflow/calibration-report.md`）从"工程故障"重定义为可复跑的
**可辨识性程序**，服务于招牌大问题"细胞命运的可观测性理论"
（`招牌大问题纲领_Q1_细胞命运可观测性理论.md`，仓库外文档，未随本仓库分发）。

## 设计原则

基准逻辑对前向模型**完全不可知**。默认前向模型是轻量合成玩具
（`SyntheticForwardModel`，无需 numba，秒级跑通），用于验证整套逻辑；把前向
模型换成 `CerpsForwardModel`（封装本仓库 `cerps` 包的
`legacy_config()` + `batch.run_one()`）即可做真实科学。

## 子模块与三大常数

| 子模块 | 做什么 | 对应纲领常数 / 子题 |
|---|---|---|
| `abc_recover.py` | 合成真值恢复：取 `θ*`→模拟→ABC→测覆盖/偏差/RMSE | Q1a（理论约束"差多少"） |
| `fisher_local.py` | 局部 Fisher / 轮廓似然，判哪些参数局部可辨识 | 方向 01 / P5 的局部版 |
| `distance_decompose.py` | **不可辨识缺口 vs 充分性缺口**分解 | `g`（Q1c 常数）——你的 §2.2 已显示真实 CERPS 是充分性主导 |
| `minimal_observation.py` | 观测套件递增扫描，定位最小充分集 | `𝒪_min`（Q1b 对象） |
| `p5_toycheck.py` | 数值检验 P5 两参数律的"可逆性使指数翻倍"结构 claim | Q1a 的玩具但锐利原型 |
| `run_benchmark.py` | CLI 编排：`recover/decompose/minimal/fisher/p5check/all` | — |

## 快速开始（合成玩具，秒级）

```bash
cd /path/to/CERPS
python -m cerps_idb.run_benchmark --model synthetic all
```

## 真实 CERPS（需从仓库根目录、装好 numba）

```bash
python -m cerps_idb.run_benchmark --model cerps all
```

`CerpsForwardModel` 在调用时惰性 import `cerps`；若缺失会给出清晰报错，不会
静默失败。

## 与现有工作流的衔接

- `calibration-report.md` §2 的 ABC 失败 → 本模块的 `decompose` 把它**自动化、可复跑**，并产出 `g`。
- `research-proposal.md` 的 mechanism mining（H1–H4）→ 保留为生物层验证；主线叙事改为可观测性理论（见纲领 §9）。
- 真实 SBI 后端（`analysis/src/abc.py`，ABC-SMC）可在 `abc_recover.py` 中作为
  可选后端替换内置 rejection ABC。

## 诚实红线（沿用 novelty_register 红规）

- 绝不把 ABC 失败说成"纯不可辨识"——`decompose` 必须同时报 `d_adeq` 与 `d_id`，
  真实 CERPS 是充分性主导。
- `p5_toycheck` 只验证"指数翻倍"的**结构关系**，不宣称复现 P5 的精确常数。
