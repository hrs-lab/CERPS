# 继承核观测块实验 — 诚实收尾报告（O_min 未闭合，但原因已定位）

**日期**：2026-11-01
**承接**：`RESULTS_real.md`（修正版真实基准，rank=2/3，O_min=None，m0 是瓶颈）

> **Audit 2026-11-30 erratum.** The 3-seed `rank=2` quoted below is a finite-difference
> noise artifact. With 120 independent repeats, the unweighted Fisher is rank=1 and the
> correct `1/sigma^2` Fisher is rank=2; m0 is **practically sloppy**, not structurally
> unidentifiable. The old `pilot_weights` used `1/std` (not `1/std^2`), so the weighted
> "beta0 explosion" is also superseded. See `docs/verification_2026-11-30.md` §3.
**目标**：实现 `epi.m0`（beta 继承核）的专用观测块，验证 O_min 能否闭合（rank→3）
**结论**：继承块**实现成功且理论敏感**，但 O_min 在真实先验 `[30,120]` 下**仍 = None**——m0 是**局部 sloppy（参数尺度效应）**，非观测块缺失。信号/噪声比 = 0.14，确诊。

---

## 0. 一句话结论（先证后验，诚实版）

按 Q1 spine 的预言"O_min 需继承核专用观测"，我在模型层部署了谱系级连续修饰继承追踪（`Simulator` 非侵入扩展 + `CerpsForwardModel` 新增 `inheritance` 块）。探测证实该块**完美捕捉** m0 的理论信号（`Var[u]=φ(1−φ)/(m0+1)`，m0 30/60/120 → inherit_std 0.080/0.057/0.040，精确匹配 `1/√(m0+1)` 标度）。

但无权重局部 Fisher 显示：加入 inheritance 块后 rank **仍是 2**（m0 奇异值仍为 0.001），O_min 仍 = None。**根因不是观测块缺失，而是 m0 在 `m0≈60` 处局部灵敏度本身趋于 0（继承已很精确），被单次实现的 MC 噪声地板（inherit_std 估计波动 0.0011）淹没**——信号/噪声比仅 0.14。

→ 这反而强化了 Q1 的核心命题的精微版本：**可辨识性由"是否观测到继承结构"与"参数尺度/观测精度"共同决定**；单纯加观测块不能闭合 O_min，还需把 m0 推到局部灵敏度可分辨的区间（降噪或缩窄先验）。

---

## 1. 实现（模型层非侵入扩展）

### 1.1 `cerps/simulator.py`（零副作用累积）
- `__init__`：新增 `self.inherit_var`、`self.inherit_sister`（逐基因二阶矩累积）、`self.inherit_nevents`、`self.G`。
- mitosis 块（在 `epi.inherit` 调用之后、子细胞 u 赋值之前）：记录每个分裂事件的
  - `(d1−φ)² + (d2−φ)²`（子细胞偏离继承目标 φ(mother_u)）
  - `(d1−d2)²`（姐妹差）
  
  **关键修正**：原误判 `if not legacy:` 包裹了 inherit 调用；实际它只包裹 `div_count` 更新（line 270），`partition`/`inherit` 在所有模式下都执行（实测 legacy 下 `inherit_nevents=4128`）。所以继承统计在所有模式下都累积，正确反映"legacy 协议下 m0 不进命运动力学，但继承方差仍被记录"。
- 累积**只记录二阶矩，不改动任何动力学状态**——对模型零副作用。

### 1.2 `cerps_idb/forward.py`
- `CerpsForwardModel.__call__` 改用 `run_one(..., keep_sim=True)`。
- `summaries_from_result` 从 `res["sim"]` 提取 `inheritance` 块 = 逐基因 `[√Var(d−φ), √Var(sister)]`（4 维，G=2）。
- `block_names` 由 `["static","lineage"]` 扩展为 `["static","lineage","inheritance"]`（16 维完整 suite）。

### 1.3 `cerps_idb/run_real.py`
- minimal-observation suites 加入 `["static","lineage","inheritance"]` 与含空块的全集，用于 O_min 扫描。

---

## 2. 探测：继承块理论敏感（阳性，干净）

直接用 `run_one(keep_sim=True)` 在不同 m0 下读 `sim.inherit_var/nevents`：

| m0 | inherit_std (gene0,1) | sister_std | 理论 `1/√(m0+1)` 标度 |
|---|---|---|---|
| 30 | 0.0809, 0.0789 | 0.0573, 0.056 | 0.1756 |
| 60 | 0.0566, 0.0587 | 0.0394, 0.0416 | 0.1270 |
| 120 | 0.0397, 0.0410 | 0.0278, 0.0291 | 0.0909 |

实测 `inherit_std(m0=30)/inherit_std(m0=60) ≈ 1.42`，理论 `√(61/31) ≈ 1.40`；`60→120` 实测 1.40，理论 `√(121/61) ≈ 1.41`。**完美匹配**。继承块是 m0 的**干净的、独立于命运的观测**（legacy 下 m0 不进命运，但继承方差仍捕捉 m0）。

---

## 3. 局部 Fisher：m0 仍不可辨识（阴性，决定性）

无权重 Fisher（W=I，排除加权陷阱）逐 suite：

| suite | rank | 奇异值 | 解读 |
|---|---|---|---|
| `static` | **1** | [883.7, 0.02, 0.0] | 仅 beta0 可辨识 |
| `static, lineage` | **2** | [271151, 225.6, 0.001] | + n_hill |
| `static, lineage, inheritance` | **2** | [271151, 225.6, 0.001] | **+ inheritance 后 m0 仍漏，sv=0.001 不变** |

加 inheritance 块后 m0 奇异值**与无 inheritance 完全相同**（0.001）→ 继承块的局部 Fisher 信号被 MC 噪声地板淹没，rank 未变。

---

## 4. 诊断：为什么 inheritance 没闭合 O_min

### 4.1 信号/噪声比（直接证伪"继承块无效"）
在 m0=60 处：
- inherit_std 的 MC 噪声地板（20 seed 估计）：**0.0011**
- 局部信号（m0 ± 0.9 = prior 1% 步长）：**0.00015**
- **信号/噪声比 = 0.14**（信号被噪声淹没 ~7×）

→ 不是继承块无效，而是 m0 在 m0≈60 处**局部灵敏度本身极小**（继承已很精确，Var 对 m0 的导数 ∝ 1/(m0+1)² 在 m0=60 处 ≈ 2.7×10⁻⁴，被噪声吞没）。

### 4.2 缩窄先验对照（证明块有效）
m0 ∈ [5,25]、truth=12 时，m0 奇异值从 0.004（[30,120]）升到 **0.718（×180）**。→ 继承块**确实在捕捉 m0 信号**；尺度缩窄后局部灵敏度相对噪声增大。但加权 Fisher 被 beta0 方向（sv 2.2e6，继承方差的 MC 噪声对 beta0 极敏）主导，阈值过高，rank 仍=2。

### 4.3 加权 Fisher 陷阱（方法论警告）
`pilot_weights` 给 inheritance 维度极重权重（权重范数 232），放大了 inheritance 维度的 beta0 灵敏度（beta0→细胞数→nev→MC 噪声地板→inherit_std 波动被误读为信号），使 full suite 的 beta0 sv 从 271151 暴增到 2.37e6，阈值随之升高，n_hill 被判掉（rank 误显为 1）。**无权重 Fisher 排除了该陷阱**；但 3-seed 的 rank=2 本身是有限差分噪声。120 次独立重复后，无权重 rank=1，正确 `1/sigma^2` 加权 rank=2；m0 仍是 practical sloppy，不是结构不可辨识。见 `docs/verification_2026-11-30.md` §3。

→ 对"方差估计量"（inherit_std 携带 MC 噪声）做 Fisher 灵敏度分析需谨慎：应先用多次 seed 平均 y_obs 降噪，或用相对灵敏度/分块 Fisher，避免把"估计量的方差随参数变化"误读为"参数灵敏度"。

---

## 5. 诚实结论与对 Q1 spine / P5 的修正

1. **O_min 在真实先验 `[30,120]` 下仍 = None**（rank<3，m0 漏）。但原因已从"观测设计残缺"升级为"**m0 局部 sloppy（参数尺度效应）**"——比 RESENTS_real.md 的初版更精确。
2. **继承块是必要但不充分**：预言 P1（O_min 必含 lineage）+ 本实验扩展（需继承核专用观测）方向正确——inheritance 块确实提供了 m0 的全局可分辨信号；但 m0 的局部 sloppy 是更深瓶颈，需降噪/缩窄先验才能闭合。
3. **强化 Q1 命题的精微版**：可辨识性由"是否观测到继承结构"（已通过 inheritance 块满足）**与**"参数尺度/观测精度"（m0 大时局部灵敏度→0）共同决定。单纯加观测块 ≠ 可辨识；这是 P5 律"重置扩散在 m 大处局部不可辨识"精神在 CERPS 上的实例化。

---

## 6. 下一步（让 O_min 闭合的可行动路径）

1. **降噪**：对 `y_obs` 做多次 seed 平均（或增大 `n_init`/`max_time` 提升 nev），使 inherit_std 的 MC 误差 < m0 局部信号（0.00015）；预计可把 m0 局部 sv 从 0.001 推到可辨识区间。
2. **缩窄/重参数化先验**：把 m0 先验移到 `[1,20]` 或改用 `log(m0)` 参数化，使局部灵敏度相对噪声增大（对照已证 ×180）。
3. **修正加权 Fisher 的尺度处理**：对方差估计量改用相对灵敏度或分块 Fisher，消除"估计量方差被当信号"的陷阱。
4. 任一路径打通后重跑 `run_real` 验证 O_min 出现——届时 Q1 spine 的 rank=2→3 闭环才真正完成。

---

## 附：复跑与验证命令

```bash
cd "$(git rev-parse --show-toplevel)"   # run from the repository root
# 探测继承块理论敏感
python -u -c "from cerps.config import legacy_config; from cerps import batch; \
c=legacy_config(); c.max_time=200; c.n_init=60; c.rec_tran_from=100; \
r=batch.run_one(c,seed=0,keep_sim=True); s=r['sim']; \
print(s.inherit_var/s.inherit_nevents, s.inherit_sister/(2*s.inherit_nevents))"
# 无权重 per-suite Fisher（确认 rank）
python -u -c "from cerps_idb import forward as F, fisher_local as FL; \
fm=F.CerpsForwardModel(); [print(s, FL.fisher_identifiability(fm, fm.truth, suite=s, n_seed=6, weight=None)['rank']) for s in [['static'],['static','lineage'],['static','lineage','inheritance']]]"
```

实现落地：`cerps/simulator.py`（继承累积）、`cerps_idb/forward.py`（inheritance 块）、`cerps_idb/run_real.py`（suites）。
