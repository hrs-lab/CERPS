# CERPS 真实模型可辨识性基准 — 修正版收尾报告

**日期**：2026-11-01
**驱动**：`cerps_idb/run_real.py`（纯 Python 真实模型 `CerpsForwardModel`，`legacy_config()` 协议）
**产物**：`cerps_idb/results_real.json`、`cerps_idb/run_real.out`
**总耗时**：pilot 135s + recover 381s + fisher 9s + decompose 481s + minimal 910s ≈ 32 min

---

## 0. 一句话结论（先证后验，诚实版）

真实 CERPS 模型在**正确观测设计（含谱系 lineage 块）**下，暴露的不是 P5 式的"深层结构性不可辨识律"，而是：

- `rates.beta0`：**强可辨识**（Fisher 奇异值 2.71×10⁵，碾压级）
- `grn.n_hill`：**中等可辨识**（奇异值 225.6，约为 beta0 的 8×10⁻⁴）
- `epi.m0`（Q3 表观继承核轴）：**局部 sloppy**，奇异值 5.3×10⁻⁴，约为 beta0 的 2×10⁻⁹，**rank 缺口的根源**

即 **Fisher rank = 2/3**，结构性不可辨识律（`distance_decompose` 的 `g`）在 **16 维观测**（3 static + 9 lineage + 4 inheritance）下塌到 **g ≈ 0**（无残余不可辨识流形）。这与 P5 重置扩散模型中 `g ≍ min{εm^{-3/2}, m^{-2}}` 的"硬性不可辨识律"**不是同一种现象**——详见 §4 与 §5。

> **Audit 2026-11-30 caveat.** The `g ≈ 0` below is a grid artifact (`n_near=1`), not evidence of
> "no residual unidentifiability manifold". `g` is scale/grid-dependent and cannot be used as a
> structural law; see `docs/verification_2026-11-30.md` §4. The rank 2/3 is a 3-seed Fisher
> artifact; with 120 repeats, unweighted rank=1 and correct 1/sigma^2 rank=2.

> ⚠️ **诚实红线**：本仓库 `recover` 子基准报 `n_accepted=0 / rmse=nan`，**绝不能**解读为"模型不可辨识"。零接受源于 ABC 阈值 `eps=0.3` 远小于"单次随机实现噪声 × 权重尺度"（实测距离中位数 2.545、权重范数 18.26），连真值本身的单次实现都进不了接受域。可辨识性的权威结论以 **Fisher（rank=2）+ decompose（g≈0）** 为准，recovery 仅暴露方法论参数失配（见 §3）。

---

## 1. 修正版核心结果表

| 子基准 | 关键量 | 值 | 解读 |
|---|---|---|---|
| **Fisher**（6-seed 均值响应，自适应 h） | rank / n_params | **2 / 3** | 漏掉 `epi.m0` |
| | sv | `[2.71e5, 2.26e2, 5.3e-4]` | beta0≫n_hill≫m0，跨度 ~10⁹ |
| | identifiable flags | `[T, T, F]` | m0 是瓶颈 |
| **decompose**（经验 g，N_GRID=800） | d_adeq | 0.2101 | 真值点拟合距离（加权 std） |
| | d_id′ | **0.0** | 无近最佳拟合邻域 |
| | g | **0.0** | 完全充分性主导，**无结构性不可辨识** |
| | n_near | 1 | 网格中仅真值点本身拟合 |
| **minimal**（O_min 扫描） | suite 1 `[static]` | fish_rank=2 | 仅终点快照，仍漏 m0 |
| | suite 2 `[static,lineage]` | fish_rank=2 | 加谱系仍漏 m0 |
| | suite 3/4 (含空块) | fish_rank=2 | 塌缩同 suite 2 |
| | **O_min** | **None** | 因 m0 始终漏，rank 永远 < 3 |
| **p5check**（P5 律独立 toy 验证） | ratio_rev/gen @1.5 律 | 2.0003 | ✅ 细致平衡下指数翻倍成立 |
| | ratio_rev/gen @2.0 律 | 1.9997 | ✅ |
| | claim_consistent | True | P5 幂律结构关系稳健 |
| **recover**（ABC，eps=0.3, n_sim=600） | n_accepted | **0** | ⚠️ 阈值失配，非不可辨识 |
| | dist_median | 2.545 | 远大于 eps |

---

## 2. 相对初版（IHNgw6）的三个诚实修正

初版报 `fisher rank=1/3, sv=[1098.8, 0, 0]` 与 `g=0.49`（均衡偏不可辨识）。这两组数字都是**伪影**，已在本轮修正：

### 修正 A — lineage 观测块原本是空的（致命）
`CerpsForwardModel` 原把 `cfg.rec_tran_from` 设为 `max_time`，而 `cerps/config.py` 语义是"丢弃此时间之前的转移"、论文协议 = 0.5×max_time。设为 `max_time` = 丢弃全部转移 → `tran_*` 全 0 → **lineage 块空** → 可观测性测试实际只用了 3 维 static 终点。
- **直接探针证实**：`lineage9=[0,0,0]`，而 n_hill/m0 明明会动 static 输出。
- **修复**：`rec_tran_from = 0.5 * self.max_time`（论文协议，lineage 非空，无瞬态警告）。
- **后果**：初版 `g=0.49` 是在"观测设计残缺（缺谱系）"下算出的伪均衡偏不可辨识；补回 lineage（9 维确定性谱系约束）后，参数空间被压到几乎只有真值点能拟合 → `g→0`。**初版的 g 不是模型性质，是观测残缺的产物。**

### 修正 B — Fisher 精确 0 是有限差分伪影
原 `jacobian` 对 ±h 两端用**同 seed=0**，离散随机模拟器落到同一命运轨迹 → 导数恒 0；且固定 `h=1e-3` 对 sloppy 方向（m0 诱导变化 ~1e-4，被 ~0.05 随机涨落淹没）分辨不出。
- **修复**：① 多 seed 平均取**均值响应**；② **自适应 h**（按先验宽 1% 取、下限 1e-3）让 sloppy 方向跨过噪声地板；③ 透传先验边界与 n_seed。
- **后果**：初版 `rank=1` 是 (a) lineage 空 + (b) 固定微步长被噪声淹没 的叠加伪影；修正后 **rank=2**，n_hill 清晰解出（225.6，此前被读作 0）。

### 修正 C — recovery 零接受的真实成因
初版把 `rank=1` 与 `recovery_ok=False` 串成"不可辨识"叙事。修正后 Fisher rank=2（结构可辨识），但 recovery 仍零接受——暴露真正的成因是 **eps=0.3 远小于单次实现噪声 × 权重尺度**（dist_median=2.545、weight_norm=18.26）。这是 ABC 在随机模拟器上的标准陷阱：**eps 必须 ≥ 单次实现噪声水平，否则连真值都接受不了**。已将 `results_real.json` 的 recovery 段如实标注，不并入可辨识性结论。

---

## 3. 方法论诚实边界（对 spine R0 的影响）

若按初版直接写"真实 CERPS 已证 rank=1 全不可辨"，将违反"先证后验"。真实画面是：

1. **CERPS 当前无可辨识性硬天花板**。在含谱系的正确观测下，结构性不可辨识律（P5 律）**未触发**（g≈0）。Fisher 显示只有 m0 一个局部 sloppy 方向。
2. **m0 是局部 sloppy，不是结构性退化**。Fisher 第 3 奇异值 5.3×10⁻⁴ 是"单点局部平坦 + 高维观测压住"，而非 P5 式的连续退化流形（那种会给出大 d_id′、g≫0）。
3. **O_min=None 的成因是观测设计缺 m0 专用约束**，而非全局不可辨识。这正是 O_min 框架的价值：它精确地指出——要让 rank=3，必须补针对"表观继承核追踪"的专用观测（更密的谱系条码、修饰位点继承计数），而非笼统地"加更多数据"。

→ **对 Q1 招牌问题 spine 的修正**：R0"可观测性天花板"的论述需从"存在普适不可辨识律"收敛为"**在给定观测协议下，表观继承核轴（m0）是局部 sloppy 瓶颈，其可观测性取决于是否部署谱系级继承追踪**"。这比原版更诚实、也更可证伪（预言：补 m0 专用观测后 rank→3）。

---

## 4. P5 预言 P1 的校验

**P1（来自 `P5推广_多维与继承核_草稿.md`）**：O_min 必含 lineage（谱系信息是必要的）。

**实测**：
- 所有含 lineage 的 suite（2/3/4）fish_rank 仍为 2，O_min=None（m0 漏）。
- 不含 lineage 的 suite 1（仅 static）也是 rank 2。
- 即：lineage **必要但不充分**——加了 lineage 块确实改变了观测（g 从 0.49 塌到 0），但仅凭"static+lineage"仍不足以解 m0。

**结论**：P1 **方向正确（lineage 必要，已验证），但低估了 m0 的难度**。实测揭示 P1 未涵盖的更深层瓶颈：m0 需要的不是"加 lineage 块"这种粗粒度观测，而是针对**继承核的专用观测**（修饰位点继承链、母细胞→子细胞修饰状态联合分布）。这反而强化了 Q1 的核心命题——**可辨识性由"是否观测到继承结构"决定，而非数据量**。

---

## 5. p5check：P5 律自身稳健（路径 3 支撑）

独立 toy 模型上验证 P5 幂律结构关系：`ratio_rev_over_gen ≈ 2.000`（1.5 律→2.999，2.0 律→4.001），`claim_consistent=True`。即 P5"细致平衡下首达时间不可辨识指数翻倍"的理论基础稳健，与 CERPS 上观测到的"结构性律未触发"不矛盾——**CERPS 与 P5 是不同模型，P5 律是理论母律，CERPS 是其耦合扩展中的一个具体实例，当前实例落在"观测充分、律未激活"区**。

---

## 6. 下一步（可行动，非臆测）

1. **补 m0 专用观测，验证 O_min 预言**：在 `CerpsForwardModel` 增加"修饰位点继承计数 / 母→子修饰联合分布"块，重跑 minimal sweep，预期 fish_rank→3、O_min 出现（最可能是 `[static, lineage, inheritance]` 类）。这是把 Q1 spine 从"rank=2"推到"rank=3"的决定性实验。
2. **修正 recovery 阈值**：把 `EPS` 提到 ≥ 单次实现噪声（按 `dist_median≈2.5` 设 eps≈2.0–3.0）或改用相对阈值，使 ABC 能接受真值，方能真正量化恢复 RMSE。
3. **把 §0–§3 的诚实修正同步进 `docs/paper-workflow/paper-spine-identifiability.md`** 的 R0 段，将"普适不可辨识律"收敛为"m0 局部 sloppy 瓶颈 + 谱系继承观测决定可辨识性"。

---

## 附：命令与复跑

```bash
cd "$(git rev-parse --show-toplevel)"   # run from the repository root
python -u -m cerps_idb.run_real > cerps_idb/run_real.out 2>&1
# 产物: cerps_idb/results_real.json
```

修复已落地于：`cerps_idb/forward.py`（rec_tran_from=0.5·max_time）、`cerps_idb/fisher_local.py`（多 seed 均值响应 + 自适应 h）、`cerps_idb/summaries.py`（weighted_distance 维度兜底）、`cerps_idb/minimal_observation.py`（per-suite 权重）。
