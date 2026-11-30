# CERPS 模型合理性与交叉验证准确性核验报告

**核验日期**：2026-10-21
**被核验对象**：`github.com/hrs-lab/CERPS`，HEAD = `c3babfa`
（"docs: add paper-workflow methodology set, cerps_sbi adapter and
verification sweep"）
**核验环境**：Windows，Python 3.13.14，numpy 2.4.6，scipy 1.18.1，
numba 0.65.0，matplotlib 3.11.2（按 `requirements.txt` 钉住的 numba 版本）
**核验方式**：源码逐行审阅 + 三引擎协议比对 + 独立数值重跑（非调用仓库
自身测试）

---

## 0. 结论摘要

| 维度 | 判定 | 说明 |
|---|---|---|
| 数学模型（legacy / 论文复现部分） | ✅ **合理且忠实** | GRN 精确退化为论文式 (1)；事件协议、分类规则、速率表、分裂计数与 C++ 协议逐行一致 |
| 模型（CERPS 扩展部分） | 🟠 **基本合理，有 2 处需修** | `act` 定义与规范不符且偏离自身引用文献；continuous 模式衰老计数器存在 dt 依赖 |
| 交叉验证（Table 3） | ✅ **真实可复现** | 独立重跑 30 runs：与论文最大差 **0.039 pp**，与仓库归档值最大差 0.087 pp |
| 交叉验证（双引擎） | ✅ **统计一致** | numba vs NumPy reference：total 1.17%、SC 1.92%、转移矩阵 ≤0.66 pp，均在 MC 误差内 |
| 交叉验证（vs 原始 C++） | 🔴 **不可复核** | 脚本硬编码开发机 Linux 路径，C++ 输出未入库，只剩成品 JSON |
| 可复现性基础设施 | 🔴 **断裂** | 全部原始 `.npz` 被 `.gitignore` 排除，`table3.py` 与所有绘图脚本现状态下只能报 "data missing" |
| 工程/可移植性 | 🔴 **阻断级** | `cerps_sbi` 与本仓 `cerps` 包命名空间**双向互斥**，且依赖硬编码的个人绝对路径 |

**一句话**：模型的数学核心与论文复现是可信的、经我独立重跑确认的；
问题集中在**证据链的可复核性**和**扩展模块的工程卫生**上，而非
legacy 复现本身。

---

## 1. 已实跑的核验（可直接复核）

| 项目 | 命令/脚本 | 结果 |
|---|---|---|
| 主测试套件 | `python tests/test_cerps.py` | **46 passed, 0 failed**（README 记 46 ✓；`validation_report.md` 记 37 ✗ 过时） |
| 审计回归套件 | `python tests/test_audit_fixes.py` | **93 passed, 0 failed**（README 与审计日志均记 82 ✗ 过时） |
| 示例脚本 | `python examples/example_legacy_reproduction.py` | 通过（7629 细胞，SC 168 / TA1 3876 / TA2 3585） |
| Table 3 独立重跑 | `audit/verify_table3.py` | 见 §2.1 |
| 双引擎对比 | `audit/verify_B1.py` | 见 §2.2 |
| 离散化/窗口口径 | `audit/verify_A.py`、`verify_C.py` | 见 §3 |
| dt 一致性（M3） | `audit/verify_E.py` | 见 §3.2 M3（端到端差 21%） |
| 命名空间冲突 | `audit/verify_D.py` | 见 §5.1 |

`audit/verify_B2.py`（CERPS vs numba 的 SC 行对比 + 2000 h 规模的 dt
收敛）在 continuous 模式 dt=0.125 下耗时过长（34 min 未完成）已终止，
其两个目的分别由 `verify_E.py`（dt 收敛，更小规模）与
`tests/test_audit_fixes.py::test_legacy_matches_hsl2024`（CERPS vs hsl2024，
<0.6 pp）+ 本报告 §3.1 第 3 条的逐行协议比对达成。

---

## 2. 交叉验证准确性核验

### 2.1 Table 3 —— 独立重跑，核心声称成立 ✅

完全按 `docs/protocol_notes.md` 的协议从零重跑：30 runs、4000 h、
σ=0.05、m2=0.8、`rec_tran_from=8000` 步、seed=100。

| mother→daughter | 论文 | 仓库归档 | **本次独立重跑** | \|重跑−论文\| |
|---|---|---|---|---|
| SC→SC | 73.9402 | 73.9885 | **73.9016** | 0.039 |
| SC→TA1 | 12.9889 | 12.9919 | **13.0082** | 0.019 |
| SC→TA2 | 13.0709 | 13.0197 | **13.0901** | 0.019 |
| TA1→TA1 | 99.9955 | 99.9955 | **99.9951** | 0.0004 |
| TA2→TA2 | 99.9952 | 99.9953 | **99.9951** | 0.0001 |

* 记录转移事件 15 679 044 次（仓库归档称 15 582 131，同量级）。
* 与论文最大差 **0.0386 pp**；与仓库归档值最大差 0.0869 pp —— 落在仓库
  自报的引擎间涨落（≤0.14 pp）之内。
* 稳态计数（t≥2000 h）：total 7203（归档 7159）、SC 176.4（176.8）、
  TA1 3490（3496）、TA2 3537（3486）。

**判定**：README 与 `validation_report.md` 关于表 3 的声称**真实、可复现**。
`requirements.txt` 钉住 `numba==0.65.0` 的做法在本机验证有效。

### 2.2 双引擎（numba vs NumPy reference）—— 统计一致 ✅

6 runs × 3000 h，窗口 t∈[1500, 3000] h：

| 统计量 | numba | reference | 相对差 |
|---|---|---|---|
| total | 7160.4 | 7077.3 | 1.17% |
| SC | 174.8 | 171.5 | 1.92% |
| TA1 | 3415.1 | 3478.3 | 1.82% |
| TA2 | 3570.6 | 3427.5 | 4.17% |
| 转移矩阵最大差 | | | **0.656 pp** |

判据：numba 引擎**内部** SC→SC 的 per-run 标准差为 0.284 pp（6 runs），
故 6-run 均值的标准误 ≈0.116 pp；实测两引擎 SC→SC 仅差 0.073 pp，
**在 MC 误差内**。转移矩阵最大差出现在 SC→TA1/TA2（0.66 pp），其来源见
§2.4 的对称性破缺，而非引擎差异。

### 2.3 与原始 C++ 的对比 —— 无法独立复核 🔴

* `reproduction/scripts/validate_against_cpp.py` 将 C++ 输出目录硬编码为
  `/home/z/my-project/original_repo/Cell-type transition/output`（Linux 开发机）。
  在本机该路径不存在，脚本产出的 `n_cpp_runs=0` 且不进行任何比较。
* C++ 的 `.sys`/`.tran` 输出未随仓库分发（README 明确"not redistributed"）。
* 因此 `results/tables/cpp_vs_python.json` 中"C++ vs Python 差 0.14 pp"
  的结论**在本仓库内无法复核**，只能作为已归档的声明接受。

**建议（P0）**：把 `CPP_DIR` 改为命令行参数/环境变量；把 C++ 的原始输出
（或至少其摘要）作为附件或 Git-LFS 归档入库，否则这条最有份量的验证
证据在投稿/审稿环节无法出示。

### 2.4 TA1 / TA2 的比较是弱证据 🟠

在完全对称的参数下（α₁=α₂=0.4、s₁=s₂、b₁=b₂），TA1 与 TA2 两个亚群
**由每一次运行的随机涨落决定谁占优**，不是确定性分岔。实测的三次独立
分割：

| 来源 | TA1 | TA2 | TA 总量 |
|---|---|---|---|
| 本次 Table 3 重跑 | 3490 | 3537 | 7027 |
| 仓库归档 | 3496 | 3486 | 6982 |
| 双引擎–numba | 3415 | 3571 | 6986 |
| 双引擎–reference | 3478 | 3428 | 6906 |

* TA1/TA2 的**分割方向各不相同**（差 1.5%–4.4%），而 **TA 总量一致到
  1.2% 以内**。
* 含义：`validation_report.md` 用 "TA1 3470 vs 3496、TA2 3449 vs 3486"
  的接近来支撑引擎一致性，实际上这个量的噪声**远大于**引擎差异——它
  既不能证伪也不能证实。真正有效的判据是 **total、SC 计数、转移矩阵**。

**建议（P1）**：交叉验证改用 (a) TA 总量、(b) |TA1−TA2|/(TA1+TA2) 的
分布、或 (c) 把 TA1/TA2 合并为 TA 后比较；若必须分开报告，须给出该量的
run-to-run 标准差而非仅 30-run 均值。

### 2.5 统计窗口的两处口径瑕疵 🟡

* **off-by-one（影响可忽略）**：`analysis.py` 取 `from_step=8000`
  （0-based），对应 `.sys` 1-based 第 8001 行；其注释称"rows 8000:end
  (1-based)"，严格对应应为 7999。实测 `rec_tran_from` 取 8000 与 8001 时
  转移事件数差 0.02%、SC→SC 差 0.003 pp —— 可忽略，但注释与代码应统一。
* **静默降级（潜伏缺陷）** 🟠：`homeostasis_stats` 在窗口为空时
  （`n_steps ≤ 8000`）**静默回退到最后一行**，即返回一个瞬时快照而非时间
  平均，且无任何警告。实测：n_steps=8000、默认 from_step=8000 时返回
  第 7999 行的值。目前 `job_fig4`（8000 步）未被此路径命中
  （`fig45_population.py` 自己用 `ts[-2000:]`，即最后 500 h 平均），
  但该陷阱对任何短任务都会触发。

---

## 3. 模型合理性核验

### 3.1 已核验正确的部分 ✅

1. **GRN 精确退化为论文式 (1)**。交叉抑制项使用**源基因**自身阈值 s_j
   （`S_rep[i,j] = s[j]`），我复核了 `grn.step` 的张量索引
   （`Hn[i,j]` 的第 2 维是源基因 j，`prod over axis=2` 是作用于基因 i），
   符号与论文 `dx₁/dt = … + b₁ s₂ⁿ/(s₂ⁿ+x₂ⁿ) − k₁x₁` 完全一致。
   测试在 s₁≠s₂、n=2、a_tf 等 9 组参数下 err < 1e-9。
2. **三稳态吸引子** (1.038,1.038)、(2.029,0.109)、(0.109,2.029) 与论文一致。
3. **事件协议三引擎一致**：我逐行比对 `numba_sim.run_simulation`、
   `reference_sim.simulate_reference`、`cerps.simulator.Simulator`，在
   以下关键点上完全一致：表型仅在静息期（stage 0/3）重评、Q 定义为全
   体细胞中的 SC 计数且先于命运判定、β_SC=β₀/(1+Q/θ)、分裂计数在有丝
   分裂时递增且静息 SC 归零、转移事件在进入增殖后一步记录（此时表型
   已冻结，故三口径等价）。
4. **表观遗传不动点** v\*=0.1325（φ(v\*)=v\*，m2=0.8）：解析核对通过。
5. **核矩正交性**：beta / gaussian / cpg(moment) 共享条件均值 φ(v)；
   gaussian 用二分求解截断前均值、拒绝采样，实测在 σ_g∈{0.045,0.15,0.30}、
   v∈{0.02,0.5,0.98} 下均值误差 <5e-3 —— 实现思路正确。
6. **二项分配的方差**：代码 `Var = x(1−f)/(fV)`。我在 f=0.5/0.25/0.1
   下实测 0.005001 / 0.014961 / 0.044977，与代码公式
   0.005 / 0.015 / 0.045 吻合 —— **代码正确**。
7. **连续速率的陡峭极限**（p=40）回归论文表 1（β、κ、τ 逐项）。

### 3.2 需要修正的问题

#### M1 🟠 外在噪声（OU）离散化使有效噪声幅度高于名义值

`η_{n+1} = η_n(1−dt/ζ) + √(2dt/ζ)·N(0,1)` 的平稳方差为

> Var = 1/(1 − dt/(2ζ))

实测（dt=0.25, ζ=1）：**1.1403**（理论 1.1429，+14.0%）；dt=0.125 时
+6.3%；dt=0.05 时 +2.4%。即 σ=0.05 的实际有效值是 **0.0535**。

* 这是**忠实复现**原 C++ 的 Euler–Maruyama 格式（`protocol_notes.md`
  明确说明），所以**不是复现错误**——表 3 能对齐恰恰因为两端共享此偏差。
* 但作为"通用框架"，它意味着 **σ 的名义值与有效值不等，且随 dt 改变**，
  直接影响一切噪声相关结论（Fig. 3 的 σ=0.15/0.25 涌现阈值、Fig. 8 的
  σ 扫描）。
* 精确方案（成本相同）：`η_{n+1} = e^{−dt/ζ}η_n + √(1−e^{−2dt/ζ})·N(0,1)`，
  平稳方差恒为 1（实测 0.99749）。

**建议（P2）**：加一个 `ou_scheme={"em","exact"}` 开关，默认 `"em"` 以
保持与归档数据一致，并**在文档显著位置写明"有效 σ = σ/√(1−dt/2ζ)"**。

#### M2 🟠 GRN→表观遗传耦合的 `act` 定义：代码与规范不符，且偏离自身引用

`model_spec.md` §2a 定义 `act_i = ρ_i + (1−ρ_i)H⁺(x_i)`；
`simulator.py` 实际传入的是 `grn.activation_levels(x)`，即**纯 H⁺(x_i)**。

低表达时二者相差三个数量级（实测 x=0.05：H⁺=1.0e−4 vs
ρ+(1−ρ)H⁺=0.1001），导致 continuous 模式下 u 的固定点
`u\* = w/(w+e)`：

| | act=0（基因关闭）时 u\* |
|---|---|
| 代码（H⁺） | **0.125** |
| 规范（ρ+(1−ρ)H⁺） | **0.200** |

哪个对？代码所引的 Berry, Dean & Howard 2017 的论点是"擦除速率正比于
**转录速率** f"，而转录速率是含基础表达的总表达率 ∝ a·(ρ+(1−ρ)H⁺)。
据此**规范的形式反而更贴合其自身引用**，代码偏离了该文献。

**建议（P1）**：明确并统一这一定义；最稳妥是加开关
`epi.act_form ∈ {"hill","total_rate"}`，把两种都实现，并在文档中说明
差别，避免审稿时被指"与所引文献不一致"。

#### M3 🟠 continuous 模式的衰老计数器衰减是 dt 依赖的（实测端到端差 21%）

`simulator.py`：`self.div_count[resting_now] *= (1.0 - HSr[resting_now])`
**每步**执行，未乘 dt。因此每 0.25 h 保留比例为 `1−HS`，而 dt 减半后
变成 `(1−HS)²`：

| HS | dt=0.25（1 步） | dt=0.125（2 步，同为 0.25 h） |
|---|---|---|
| 0.05 | 0.95000 | 0.90250 |
| 0.25 | 0.75000 | 0.56250 |
| 0.50 | 0.50000 | 0.25000 |
| 0.90 | 0.10000 | 0.01000 |

即衰减速率 = −ln(1−HS)/dt **随 dt 改变**——与 `Space.relax` 曾有的、
已在 v1.1.0 修好的"每步固定比例"是同一类缺陷（后者已改为 `1−exp(−dt/τ)`）。

端到端实测（continuous 模式，60 细胞，400 h，2 seeds）：

| | dt=0.25 | dt=0.125 | 相对变化 |
|---|---|---|---|
| total | 1894.5 | 1493.3 | **−21.2%** |
| SC | 111.9 | 92.9 | −17.0% |
| TA1 | 851.1 | 672.8 | −21.0% |
| TA2 | 931.5 | 727.6 | −21.9% |

对照——legacy 模式（整数计数器，不受此缺陷影响）：total 1306.1 → 1225.4
（−6.2%），SC 93.6 → 86.1（−8.0%）。这 6% 是前向 Euler + OU 离散化共享
的 O(dt) 误差；continuous 模式在此基础上**多出约 15 个百分点**，正是 M3
的贡献。

**结论**：continuous 模式的稳态计数在 dt 减半下变化 >20%，该模式下任何
定量结论在使用前都必须做 dt 收敛检验（`batch.health_check` 会报这个数，
但它是用**同一 seed、不同随机流**比较 dt 与 dt/2，见下条）。

**建议（P1）**：改为 `div_count *= exp(-HS*dt/tau_reset)`（或
`*= (1 - HS*dt/tau_reset)`），使衰减具有明确的物理时间尺度。

##### 附带：`batch.health_check` 的 dt 检验混入了蒙特卡洛噪声 🟡

`health_check` 用 `run_one(replace(cfg, max_time=t_short), seed=seed)` 与
`run_one(replace(cfg, max_time=t_short, dt=cfg.dt/2), seed=seed)` 比较。
两者 dt 不同 → **随机数消耗序列不同** → 是两次不同的随机实现。报告出的
"dt 收敛性"因此 = 离散化误差 ⊕ MC 误差，无法分离。README 称它用来
"把机制效应与离散化效应区分开"，但在当前实现下这个用途是受限的。

**建议**：改用 (a) 同一 seed 下多 seed 平均后比较，或 (b) 固定随机流
（预生成并复用），或 (c) 报告 MC 基线（同 dt、不同 seed 的差异）作为对照。

#### M4 🟡 两个子细胞共享母细胞的 η（同胞噪声完全相关）

`Simulator` 在分裂时对两个子细胞赋同一个 `eta`（`eta=eta[idx].copy()`）。
这是忠实 C++ 的行为（`numba_sim`: `E1[j]=E1[mi]`），但意味着同胞细胞在
分裂后 η 完全相同，直到 OU 以 ζ=1 h 去相关——而 TA 细胞周期仅 τ=2 h。
对任何"姐妹细胞相关性"类分析会有实质影响。

**建议（P2）**：提供 `inherit_eta ∈ {"copy","resample"}` 开关。

#### M5 🟡 cpg 内核的默认值不满足其自身声明的匹配条件

`cpg_sites` 默认 60，而 `m0=60`；文档与 `batch.validate` 都声明"方差匹配
需 `cpg_sites = m0+1`"，即 61。**默认配置下只有均值匹配、方差不匹配**
（60 vs 61，约 1.7% 的方差差）。`validate()` 会警告，但默认值本身应直接
取 61，否则"开箱即用的受控比较"不成立。

### 3.3 文档与代码不同步（系统性）🟠

`docs/model_spec.md` 滞后于 v1.1.0 的修复（README 已更新，规范文档没有）：

| 位置 | 文档写 | 代码实际 |
|---|---|---|
| §2b gaussian | "truncated-**folded** to [0,1]" | 保均值的截断正态（二分+拒绝采样） |
| §2b cpg | 只描述 mechanistic（p_maintain/p_denovo） | 默认 `cpg_mode="moment"` |
| §3 方差 | `Var = x/(4Vf(1−f))` | `x(1−f)/(fV)`（仅 f=1/2 时二者相同） |
| §4b | "default p=12, **K=0.5**" | `K_switch=None` → 自动推导为 0.25（G=2） |
| §4b κ | `kappa0(1+H_S(1−S))` | `hill(1−S, **1−K**, p)`（互补阈值，v1.1.0 修复） |
| §6 场 | "FTCS, **clamped** to the stability limit" | 子步进，不再 clamp（v1.1.0 修复） |
| §6 力学 | `dr = relax * overlap` per step | 指数松弛 `1−exp(−dt/τ)` |
| §8 | "37 tests" | 46 |
| §2a 时标 | "10–100 h" | 默认参数下 1/(w0+e0+w1) = **12.5 h**（erratum 2026-11-30：旧值 7.14 h 重复计入了 w1；act=1 时 e1(1−act)=0） |

对投稿而言这是实质风险：**规范文档是审稿人对照代码的第一份材料**。
建议把 §2b/§4b/§6/§8 与 v1.1.0 对齐。

---

## 4. 可复现性基础设施 🔴

* `reproduction/results/data/*.npz` 被 `.gitignore` 排除 → **入库时没有
  任何原始模拟数据**。`table3.py`、`fig*.py`、`merge_reference.py`
  在当前克隆状态下只能打印 "base.npz missing" / "skip (data missing)"；
  `results/figures/` 与 `results/tables/` 全是归档成品。
* 因此除表 3（我重跑，15 分钟）外，图 2–13 的**每一个数值都必须重跑
  `run_batches.py`（README 称约 4 小时）才能复核**。

**建议（P0）**：至少将 `base.npz`（Table 3 与图 5/8/9/12/13 的公共锚点）
以 Git-LFS 或 release 附件归档；否则"fully validated"的声明缺少可出示的
原始数据。

---

## 5. 工程与可移植性

### 5.1 `cerps_sbi` 与本仓 `cerps` 包命名空间双向互斥 🔴

`cerps_sbi/__init__.py` 执行 `from cerps import run_cerps, CERPS_DEFAULTS`，
而它要找的 `cerps` 是**仓库外的** `cerps_model/src/cerps.py`；本仓库根
目录下又有一个同名包 `cerps/`。实测四种导入顺序：

| 顺序 | 结果 |
|---|---|
| 只 `import cerps_sbi` | ✅ 成功，但 `cerps` 被绑定到 `C:/Users/<name>/Downloads/CERPS_complete_package/cerps_model/src/cerps.py` |
| 先 `import cerps`（本仓）再 `import cerps_sbi` | ❌ `ImportError: cannot import name 'run_cerps' from 'cerps'` |
| 先 `import cerps_sbi` 再 `from cerps import batch` | ❌ `ImportError: cannot import name 'batch' from 'cerps'` |
| 只用本仓 `cerps` | ✅ 正常 |

即：**两者不能在同一进程中共存，且行为由导入顺序决定**——这是隐蔽的
命名空间污染，任何 `import cerps_sbi` 的脚本都会在无意间遮蔽或被遮蔽。

### 5.2 硬编码个人绝对路径 🟠

`cerps_sbi/__init__.py` 的候选路径含
`"C:/Users/<name>/Downloads/CERPS_complete_package/cerps_model/src"`，
且该内核不在仓库内。本机之所以能导入，纯粹因为该个人路径恰好存在——
**换一台机器必然失败**。

**建议（P0，二者合并处理）**：把 `cerps_sbi` 重命名为顶层模块
（如 `sbi_adapter/`），用 `importlib.util.spec_from_file_location`
从 `CERPS_SRC` 显式加载内核**到一个唯一模块名**（如 `cerps_kernel`），
去掉绝对路径硬编码，并在找不到内核时抛出带明确指引的错误而非落到
`sys.path` 污染。

---

## 6. 修复优先级

| 级别 | 项目 | 动作 |
|---|---|---|
| **P0** | §5.1 / §5.2 | 解除 `cerps_sbi` 命名空间冲突；去硬编码路径 |
| **P0** | §2.3 / §4 | `CPP_DIR` 参数化；归档 `base.npz`（LFS/附件），使交叉验证可出示原始数据 |
| **P1** | §3.2 M2 | 统一 `act` 定义（加开关并说明与 Berry 2017 的关系） |
| **P1** | §3.2 M3 | continuous 衰老衰减改为 dt 一致 |
| **P1** | §2.4 | 交叉验证改用 TA 总量 / |TA1−TA2| 判据，并报告 run-to-run 标准差 |
| **P1** | §2.5 | `homeostasis_stats` 空窗口应报警而非静默取最后一行 |
| **P2** | §3.3 | 同步 `model_spec.md` 与 v1.1.0（9 处） |
| **P2** | §3.2 M1 | 加 `ou_scheme` 开关并在文档标注有效 σ |
| **P2** | §3.2 M4 / M5 | η 继承开关；`cpg_sites` 默认改 61 |
| **P2** | §2.5 / §3.2 M7 | 窗口 off-by-one；`division.py` docstring 方差公式补 1/V |

---

## 7. 核验脚本清单

均位于 `C:/Users/<name>/WorkBuddy/2026-10-21-06-29-19/audit/`（仓库外，
不污染被核验对象）：

| 脚本 | 内容 | 产出 |
|---|---|---|
| `verify_A.py` | OU 离散化偏差、精确方案对照、引擎测速、窗口口径 | 控制台 |
| `verify_B1.py` | numba vs reference 双引擎统计对比 | `verify_B1.json` |
| `verify_B2.py` | CERPS vs numba、dt 收敛、种子基线 | `verify_B2.json` |
| `verify_C.py` | 方差公式、`act` 定义、时标、静默 fallback、导入路径 | 控制台 |
| `verify_D.py` | 命名空间冲突四例 | 控制台 |
| `verify_table3.py` | Table 3 协议独立重跑 | `table3_rerun.json` |
