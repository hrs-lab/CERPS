# 待本人裁定事项的证据链（2026-11-06）

**范围声明**：本文件只做只读取证，记录"文档声明 / 代码实现 / 归档数据"三方的可核验事实与候选解释。**不修改任何数学公式、模型代码、默认参数或论文结论**。两项均需由仓库所有者裁定后再决定是否改动。

---

## A. `a_tf_i` 在 GRN 方程中的位置

### 事实

| 来源 | 位置 | 写法 | 语义 |
|---|---|---|---|
| `docs/model_spec.md` | 式 (1)，第 29 行 | `+ a_tf_i`（与 `+ b_i PROD...`、`+ p_i c(r)` 并列的**独立加项**） | 独立加项 |
| `cerps/grn.py` | docstring 第 21 行 | `+ a_tf_i + paracrine_i` | 独立加项 |
| `cerps/h_general.py` | docstring 第 332 行 | `+ a_tf_i` | 独立加项 |

与上述三处**不一致**的是全部四处可执行实现：

| 实现 | 位置 | 实际代码 | 语义 |
|---|---|---|---|
| C++ 忠实移植引擎 | `reproduction/hsl2024/numba_sim.py:187` | `a1 = alpha1 * np.exp(...) + a_tf` | 加进 `a` |
| 独立 NumPy 参考引擎 | `reproduction/hsl2024/reference_sim.py:104-107` | `a[:,0] = ... + p.a_tf`，随后 `f1 = a[:,0] * (rho1 + (1-rho1)*H+) + ...` | 加进 `a`，再整体乘 basal ratio |
| 本仓库权威 GRN | `cerps/grn.py:100-104` | `a = alpha*exp(...) + a_tf`；`prod = a * (rho + (1-rho)*act)` | 同上 |
| proposal GRN | `cerps/h_general.py:341-344` | `a = alpha_v*exp(z) + a_tf_v` | 同上 |
| 回归测试 | `tests/test_audit_fixes.py:52` | `a1 = p.alpha1*np.exp(...) + p.a_tf` | 同上，测试亦按"加进 `a`"编写 |

即 `a_tf_i` 实际是 **basal production `a_i(u_i, eta_i)` 的一个加性组成**，其整体再乘 `(rho_i + (1-rho_i) H+(x_i))`；并非与交叉项并列的独立加项。

### 证据强度与倾向

- 两套独立仿真引擎（numba / NumPy）、本仓库两套 GRN 实现、以及回归测试**五处一致**，且与"镜像 C++ 协议"的设计前提一致。
- 因此最可能的解释是 **`docs/model_spec.md` 式 (1) 与两处 docstring 的表述笔误**（补写 `a_tf` 时放错了层级），而非实现偏差。
- 但 `docs/verification_2026-10-23.md:86` 记录了"§1 omitted `a_tf`"这一历史修正，不排除当时是**有意按独立加项定义式 (1)**，而实现未跟随。此点需本人确认。

### 待裁定的两个选项

1. **仅修文档**（倾向）：把式 (1) 改写为
   `a_i(u_i, eta_i) := alpha_i exp(lambda_i u_i + sigma_i eta_i - sigma_i^2/2) + a_tf_i`，
   并把 `a_tf_i` 从独立加项列表中移除；同步两处模块 docstring。代码零改动，不影响任何已验证数值与图 11/12。
2. **改实现**：若式 (1) 才是定义，则需把 `a_tf` 移出 `a`、作为独立加项加到 `prod`。这会改变 `rho != 1` 时重编程 TF 的作用强度，**可能改变图 11/12 的结论**，必须重跑全部相关验证后才能考虑。

> 本次未执行任一选项。

---

## B. `candidate_sweep_v2.json` 的运行规模与耗时

### 归档数据实测（`results/candidate_sweep_v2.json`）

| 字段 | 值 |
|---|---|
| `config.T` | 4000.0 |
| `config.n_init` | 600 |
| `config.seeds` | `[3, 11, 21]` |
| `config.snapshot_at` | 0.95 |
| `elapsed_s` | **2146.3** |
| `aggregate` 分组 | `baseline`(1), `C1`(4), `C2`(3), `C3`(3), `C4`(3) |

### 文档中的四处不同声明

| 位置 | run 数 | 耗时 | 备注 |
|---|---|---|---|
| `docs/paper-workflow/candidate_register.md:80` | 39 | 1636 s | 直接归给归档 v2 JSON |
| `docs/paper-workflow/candidate_register.md:87` | 39 | — | 同上 |
| `docs/paper-workflow/candidate_register.md:89` | 39 | **2637.6 s** | 第三个耗时数字 |
| `docs/paper-workflow/candidate_register.md:144` | 39 | 1636 s | 注明"v2 first pass" |
| `docs/paper-workflow/candidate_register.md:148` | **48**（累计） | **2146 s** | 注明"C1-posterior follow-up" |
| `docs/paper-workflow/calibration-report.md:218,280` | 48 | — | — |
| `docs/paper-workflow/calibration-report.md:257,264` | 39 | 1636 s | — |

### 候选解释（与归档数据自洽）

`candidate_register.md:144-148` 给出的两阶段叙述是最自洽的解释：

1. **第一阶段**（2026-10-22 上午）：39 runs / 1636 s，产出中间版 v2；
2. **第二阶段**（补 C1-posterior）：追加 9 runs，累计 48 runs / 2146 s，**覆盖写成归档 `candidate_sweep_v2.json`**（`elapsed_s = 2146.3` 与 2146 s 吻合）。

据此：
- `:80`、`:87`、`calibration-report.md:257/264` 把 39 runs / 1636 s 直接归给**当前归档文件**是不准确的，应指第一阶段中间结果；
- `calibration-report.md:218/280` 的 48 runs 与 `:148` 一致，对应当前归档文件；
- `:89` 的 "Wall clock 2637.6 s" 无法由上述任一阶段解释，需核查是否为另一台机器、含后处理、或早期草稿遗留。

### 待本人裁定

- 论文 Methods 应报告 **48 runs / 2146 s**（对应归档 JSON），还是分两阶段分别报告？
- `:89` 的 2637.6 s 来源是什么？
- 是否把 `:80`、`:87`、`calibration-report.md:257/264` 的措辞改为"第一阶段 39 runs；归档为累计 48 runs"？

> 本次未改动任何数字、论文表述或归档 JSON。

---

## 附：其余待裁定项的当前状态

见 `CERPS_核验与整合报告_2026-11-06.md` §8（M1、M3、M4、M6–M12）。本轮只新增证据，未推进任一结论。
