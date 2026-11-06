# CERPS 最小可观测量 O_min —— per-suite Fisher rank 闭环报告（P5 推广稿预言检验）

**日期**：2026-11-03
**动机**：闭合 `P5推广_多维与继承核_草稿.md` §4 的预言检验闭环（该草稿为仓库外文档，
未随本仓库分发）。原 `results_real.json` 的 `minimal` 段是 **2026-11-01** 跑的，当时 `forward.py` 尚未把 `inheritance` 块加进 `CerpsForwardModel`、且 `run_real.py` 的 suites 仍引用当时已不存在的 `timeseries`/`spatial` 块——故该段**过时且含无效套件**。本文用当前代码（`forward.py` 含 `inheritance` 块）重跑 per-suite Fisher，给 P5 预言 P1/P2/P3 一个**诚实的 Empirical 裁定**。
**脚本**：`cerps_idb/run_minimal_fisher.py`（只算 per-suite 局部 Fisher rank + 奇异值，跳过 ABC 恢复腿）
**产物**：`cerps_idb/minimal_fisher.json`，并已合并进 `cerps_idb/results_real.json` 的 `minimal` 段（替换 stale 段，保留 `recover/fisher/decompose/p5check` 原有有效段）。

---

## 0. 方法论红线（为何跳过 ABC 腿）

`minimal_observation.MO.sweep` 的 `O_min` 判定是

```
ok = identifiable_by_fisher AND (recovery_ok in (True, None))
```

而 `recovery_ok` 由拒绝采样 ABC 决定，其阈值 `eps=0.3` **远小于单次随机实现噪声**（实测距离中位数 2.545、权重范数 18.26）→ `n_accepted` **恒为 0** → `recovery_ok` **恒为 False** → `O_min` 被这个与可辨识性无关的 bug **恒置为 None**（见 `RESULTS_real.md` §0/§3）。因此 `O_min` 不是干净的可辨识性结论，本文以 **per-suite Fisher rank** 作为唯一可信的可辨识性信号，并显式标注 `O_min_by_fisher`（仅看 Fisher rank 时的 O_min）。

---

## 1. 结果表（真实 CERPS，truth=[0.04, 4.0, 60.0]，m0=60 工作点）

| 观测套件 | Fisher rank | 奇异值（SV） | 第三 SV（m0 方向） |
|---|---|---|---|
| `[static]`（仅终点快照） | **1 / 3** | [8.84e+02, 2.01e-02, 8.06e-20] | 8.06e-20（完全塌） |
| `[static, lineage]` | **2 / 3** | [2.71e+05, 2.26e+02, 5.30e-04] | 5.30e-04 |
| `[static, lineage, inheritance]` | **2 / 3** | [2.71e+05, 2.26e+02, 5.30e-04] | 5.30e-04 |

- `O_min_by_fisher = None`：没有任何 naive 套件在 m0=60 达到 rank 3。
- **最关键的数值事实**：从 `[static, lineage]` 到 `[static, lineage, inheritance]`，**Fisher SVs 与 rank 毫厘不差**（第三 SV 5.298e-04 → 5.301e-04）。继承块在 m0=60 的 naive 联合下对 m0 的解析度贡献 **为零（在数值 rank 阈值内不可见）**。

---

## 2. 对 P5 预言的裁定（诚实版）

### P1（O_min 必含 lineage / 谱系信息必要）——**支持，但更尖锐**
- `[static]` 单独 rank=1（只解出 β₀；n_hill、m0 全塌，第三 SV=8e-20）→ **无谱系必失败**，P1 的"谱系必要"被强支持。
- 但"含 lineage"并不充分：`[static, lineage]` 仅 rank=2。
- 更尖锐的结论：**在 m0=60，没有任何 naive 套件（含 inheritance）达到 rank 3**。m0 方向的 SV 恒为 ~5e-4——这是**局部 sloppy + β₀ 转瞬耦合压制**，而非"缺某块观测"。

### P2（beta 核 m=2 闭合 FPT）——**朴素版证伪，条件化版成立**
- 朴素宣言"提供 2 个继承矩 → naive 联合 Fisher 解出 m0"**被本数据反证**：inheritance 块提供了二阶继承矩，但 naive 联合 Fisher 的 m0 SV 仍停在 5e-4，rank 不升。
- 根因（VERIFICATION §D.4 定量）：inheritance 块的经验 Fisher 被 β₀ 转瞬耦合主导（β₀ 列 ≈900× m0 列）；m0 的微小信号淹没在 β₀ 的杠杆阴影里。
- **条件化版本成立**：`conditional_recovery.py` 演示"先钉死 β₀、再对继承块 profile m0" → `m0=60.00±0.27`（真值入 CI）。即 P2 的正确表述是：**beta 核二阶矩在条件化（钉 β₀）估计下闭合 m0，而非 naive 联合估计下**。

### P3（高维恶化，§2.3 猜想）——**本实验不直接覆盖，条件化工作的 m0=12 交叉检验提供旁证**
- P3 是"状态空间维数 d 升高 → 残余不可辨识度上升"的猜想（式 (3)），需要**合成高维对照**（不同 d 的 toy）才能检验；本真实 CERPS 扫描是固定 d=1 表观轴，不构成 P3 检验。
- 但 `conditional_recovery.py` 的 **Exp 3（m0=12）** 显示 CI 比 m0=60 收窄 ~2.7×，正面印证 P5"大 m 局部 sloppy"（∂Var/∂m0∝1/(m0+1)²）——这是 §2.3 的"工作点依赖"侧，而非"维数依赖"侧。**P3 仍标记为 `[猜想]`，须在合成高维 toy 上单独检验（未做）。**

---

## 3. 与条件化恢复工作（任务 15–17）的统一叙事

| 现象 | naive 联合 Fisher（本文） | 条件化估计（conditional_recovery.py） |
|---|---|---|
| `[static,lineage,inheritance]` rank | 2（m0 漏） | — |
| m0 恢复 | 不可（SV 5e-4，β₀ 阴影） | **60.00±0.27**（钉 β₀ 后） |
| 结论 | 缺 m0 专用约束 → 但补 inheritance 也不够（被 β₀ 压） | 须**条件化/分块** + 方差估计去噪 |

→ **统一命题**：CERPS 在 m0=60 的不可辨识性是 **"β₀ 杠杆阴影下的局部 sloppy"**，不是 P5 式的结构性不可辨识流形（后者会在 decompose 给 g≫0、d_id′≫0；实测 g≈0）。继承块是 m0 的唯一结构载体，但 naive 联合估计无法利用其二阶矩——**必须先钉 β₀（条件化）**。这正是 paper-spine R0(d) 的方法学主张，现被 per-suite Fisher 与条件化恢复**双重实证**。

---

## 4. 对 P5 草稿的回写动作（待执行）

- **§4 P1**：由"O_min 必含 lineage"细化为"无 lineage 必 rank=1；但 m0=60 下无 naive 套件达 rank 3，m0 须条件化"。
- **§4 P2**：由"beta 核 m=2 闭合"改为"beta 核二阶矩在**条件化**估计下闭合 m0（naive 联合被 β₀ 阴影压制，本文已证）"。
- **§6 严格性清单**：`[待证]` P1–P3 中，P1/P2 升为 `[已检验—条件化修正]`；P3 维持 `[猜想]`（需合成高维 toy）。
- **§0/§4 的"results_real.json（待生成）"**：现已生成且含 inheritance 套件（2026-11-03 合并版），闭环成立。

---

## 5. 复跑命令

```bash
cd <CERPS repo root>
python -u -m cerps_idb.run_minimal_fisher        # per-suite Fisher rank（本文）
# 或修好的全量（仅当需重验 recover/fisher/decompose/p5check 时）：
python -u -m cerps_idb.run_real > cerps_idb/run_real.out 2>&1   # 已修 suites（去无效 timeseries/spatial）
```

> ⚠️ `run_real.py` 的 `minimal` 段依赖 `MO.sweep` 的 `O_min` gate，该 gate 被 ABC eps 失配污染（`recovery_ok` 恒 False）；若未来要其 `O_min` 有意义，须先把 `EPS` 提到 ≥ 单次实现噪声（≈2.0–3.0）或改用相对阈值（见 `RESULTS_real.md` §6 ②）。本文以 per-suite Fisher rank 绕过该缺陷。
