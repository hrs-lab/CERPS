# CERPS 第一性原理独立核验与学术增量评估

**日期**：2026-11-30  
**对象**：`https://github.com/hrs-lab/CERPS`，`main` @ `b8d7b48`（2026-11-06）  
**方法**：以代码中实际执行的方程为公理，不依赖仓库自带 verifier、不依赖文献结论；每条数学claim先独立推导，再用至少两条不同数值/符号路径交叉验证。文献只用于优先权与增量比较，不用于判定数学真假。

---

## 0. 结论摘要

1. **模型核心方程是良定义的，大部分闭式结论正确**：OU 稳态方差、Beta 核前两阶矩、cpg 矩匹配、分裂方差、G=2 product 与 legacy ODE 的恒等、CFL 子步进、三线性插值、单对 overlap 指数衰减，均通过独立复算。
2. **发现 3 个确定性错误**：
   - 表观连续动力学的松弛率被写成 `0.14 /h`（7.1 h）；正确值是 **`0.08 /h`（12.5 h）**。`0.14 = w0+w1+e0+e1` 把不可能同时最大化的写/擦速率相加；任意 `act` 下 `λ = w0+e0+e1 = 0.08`。
   - 边界失配被写成 `5.9/12.6/19.4%`；正确值是 **`6.22/12.83/19.02%`**（G=2 解析积分；G=3/4 Monte Carlo）。
   - Fisher 权重把 `1/std` 当作 `1/std²`；`VERIFICATION_math.md` 甚至明确写了 `weight=1/std ⇒ W=diag(1/σ²)`，这是错的。`1/std` 只是 `1/σ`，正确 Fisher 需要 `1/σ²`。
3. **发现 2 个真实代码缺陷**：
   - `epigenetics._trunc_normal` 在远尾目标（φ=0.02, σ=0.3）下二分区间不包含根，拒绝采样耗尽后把全部样本填成目标值，方差塌为 0。
   - `rates.rates` 用 `div_count + 1` 判衰老，而模拟器实际增量是 `1 - H_S(S)`；一个刚变成 SC、`div_count=14.9` 的细胞会被误杀。已修正并用回归测试锁定。
4. **“rank=2 / m0 结构性不可辨识”不是稳健结论**：
   - 3-seed 的 `sv=[271151,225.6,5.3e-4]` 是有限差分噪声；120 次独立重复估计 J 与 Σ 后，无权重 `sv=[1.05e6,2.04,4.3e-4]`（相对阈值 rank=1），`diag(1/σ)` 得 `[4.06e5,3.89,7.3e-3]`（rank=1），`diag(1/σ²)` 得 `[4.12e5,105,0.356]`（rank=2），full `Σ^{-1}` 得 `[2.68e5,67.6,0.68]`（rank=2）。**同一个数据集，按权重/阈值不同可得到 rank=1、2、3**。
   - m0 不是结构不可辨识：第三个奇异值非零，且随 `n_mc` 放大；在 m0=60 的当前先验/样本量下它是 **practical sloppy**，不是硬天花板。
   - inheritance 块不是“clean m0 observable”：β0 列约为 m0 列的 900 倍，主导右奇异向量是 β0；它提供 m0 信号，但有限样本 Fisher 被 β0 转瞬耦合主导。
5. **旗舰指标 `g` 不成立**：`g=0` 既可表示“唯一拟合点”，也可表示“近邻集只有一个网格点”。一个完全自洽的合成模型在随机网格上就返回 `g=0, n_near=1, d_adeq=0.0368`；`verify_all` 自己的 `F_g_metric` 也是 `g=0, d_adeq=1.08, n_near=1, truth_self_dist=0`。这是网格/种子伪影，不是“adequacy-dominated”证据。
6. **P5 定律在仓库内没有被证明或独立检验**：`p5_toycheck.py` 先用 `W_gen=m^{-p}, W_rev=m^{-2p}` 生成数据，再拟合这两个指数，属于同义反复；`m*` 临界阶在代码中根本没有实现。P5 只能作为外部定理引用，不能作为本仓库的结果。
7. **idb 基准的 200 h 观测窗处于瞬态**：`CerpsForwardModel.max_time=200`，而 `legacy_config` 的论文协议是 4000 h（记录 2000–4000 h）。200 h 的单 seed 在 dt=0.25 vs 0.05 下 TA1/TA2 为 0.558/0.244 vs 0.302/0.519；400 h、6 seeds 才收敛到约 1 sd。**当前可辨识性结论是在非稳态窗口得到的，不能直接外推到论文的稳态 regime。**
8. **学术增量**：作为“六轴框架 + 负结果 + 可辨识性警示”是中等方法学贡献，适合 J Theor Biol / Bull Math Biol / PLoS Comput Biol / Math Biosci 级别；作为顶刊理论论文，当前增量不足。核心缺口是：P5 未证明、g 指标无效、O_min 未闭合、真实数据 ABC 自认不收敛。

---

## 1. 审计方法与仓库状态

### 1.1 Git / 分支事实

- GitHub API：`default_branch=main`，`branches=['main']`，`tags=[]`。
- 本地 `git clone --mirror` 只有 `refs/heads/main`；因此“把所有分支合并到一个 main”在本次操作前是 **no-op**：没有第二个分支可合。
- token 具 `admin/push` 权限，但 fine-grained PAT 无 `administration` 权限，branch protection API 返回 **403**；同时无 `workflow` scope，GitHub 拒绝包含 `.github/workflows/` 的推送。因此无法用 API 强制“禁止新分支”，也无法自动安装 CI guard。本次保留 `BRANCHING.md` + `docs/ci/enforce-single-branch.yml` 模板，主 enforcement 是网页端 ruleset 的 **Restrict creations**；CI guard 需由有 `workflow` scope 的维护者手动安装。
- 新 commit 作者统一为 `hrs-lab <77771845+hrs-lab@users.noreply.github.com>`；不重写历史作者，避免改变已有 SHA。

### 1.2 核验协议

对每条 claim：

1. 从代码实际执行的方程写出定义式；
2. 独立推导闭式解（不用仓库的结论）；
3. 至少一条独立数值路径（符号积分 / 高精度求根 / Monte Carlo / 有限差分）复算；
4. 回到代码路径确认实现与公式一致；
5. 给出 `pass / corrected / fail / not-established` 的裁定。

**不使用**仓库的 `verify_all`、`run_minimal_fisher`、`conditional_recovery` 作为真值来源；它们只作为“被审计对象”。独立脚本：`verification/first_principles_audit.py`，结果：`verification/results.json`。

---

## 2. 基础数学逐条核验

### 2.1 OU 过程的 Euler–Maruyama 稳态方差

代码离散式：

\[
\eta_{n+1}=a\eta_n+q\xi_n,\qquad
a=1-\frac{\Delta t}{\zeta},\qquad
q=\sqrt{\frac{2\Delta t}{\zeta}}.
\]

平稳方差满足 \(V=a^2V+q^2\)，故

\[
V=\frac{q^2}{1-a^2}
=\frac{2\Delta t/\zeta}{1-(1-\Delta t/\zeta)^2}
=\frac{2\Delta t/\zeta}{(\Delta t/\zeta)(2-\Delta t/\zeta)}
=\frac{1}{1-\Delta t/(2\zeta)}.
\]

- \(\zeta=1,\Delta t=0.25\)：\(V=1/(1-0.125)=8/7=1.142857\)，相对精确解 +14.2857%；
- \(\zeta=0.25\)：\(V=1/(1-0.5)=2\)，+100%。

独立 MC（12,000 条链 × 3,500 步，burn 500）：\(\zeta=1\) 得 1.143125（相对误差 2.3e-4）；\(\zeta=0.25\) 得 1.99804（相对误差 9.8e-4）。精确一步转移的 MC 为 1.00149 / 1.00411，围绕 1。

**裁定：pass。** 文档中“+14.3% at ζ=1, +100% at ζ=0.25”正确。

---

### 2.2 表观连续动力学：松弛率与不动点

代码：

\[
\dot u=W(1-u)-Eu,\qquad
W=w_0+w_1a,\qquad E=e_0+e_1(1-a).
\]

改写：

\[
\dot u=W-(W+E)u=\lambda\,(u^*-u),
\qquad
\lambda=W+E,\qquad
u^*=\frac{W}{W+E}.
\]

默认 \(w_0=e_0=0.01,\ w_1=e_1=0.06\)。

- \(a=0\)：\(W=0.01,\ E=0.07,\ \lambda=0.08,\ u^*=0.125\)；
- \(a=1\)：\(W=0.07,\ E=0.01,\ \lambda=0.08,\ u^*=0.875\)。

因此 \(\lambda\) **恒为 0.08 /h（12.5 h）**，不是 0.14 /h（7.1 h）。`0.14` 来自 \(w_0+w_1+e_0+e_1\)，它要求写入与擦除同时取最大值；但在 \(a=1\) 时擦除项 \(e_1(1-a)=0\)，在 \(a=0\) 时写入项 \(w_1a=0\)，二者不可能同时最大。

数值恒等式检查（\(u=0.37\)）：\(a=0\) 时 `du=-0.0196`，`λ(u*-u)=-0.0196`，误差 3.5e-18；\(a=1\) 时 `du=0.0404`，一致。

**裁定：文档 fail，代码 pass。** 正确值 `0.08 /h`、`12.5 h`。已在 `docs/model_spec.md`、`docs/verification_2026-10-23.md`、`docs/audit_2026-10-21_model_and_xval.md` 修正并标注 erratum。

> 附注：连续 ODE 的不动点 \(u^*\in[0.125,0.875]\)，而 division kernel 的 \(\phi(v)\) 默认域约 \([0.08,0.72]\)。二者不是同一个平衡态；`continuous=True` 时 u 在每个细胞周期被 ODE 拉高、分裂时被核拉低，形成锯齿。文档没有声称二者平衡一致，但做“controlled comparison”时应明确这是非平衡耦合，而不是同一稳态。

---

### 2.3 Beta 继承核的前两阶矩

\[
u\sim\mathrm{Beta}(a,b),\qquad a=m_0\phi,\quad b=m_0(1-\phi).
\]

\[
E[u]=\frac{a}{a+b}=\phi,
\]

\[
\mathrm{Var}[u]=\frac{ab}{(a+b)^2(a+b+1)}
=\frac{m_0^2\phi(1-\phi)}{m_0^2(m_0+1)}
=\frac{\phi(1-\phi)}{m_0+1}.
\]

取 \(\phi=0.4,m_0=60\)：公式 0.003934426；数值积分 0.003934426；200k MC 0.003938613。均值 0.4 / 0.3999999999999997 / 0.4000226。

**裁定：pass。**

### 2.4 cpg moment 核：前两阶匹配，但不是同一个分布

`cpg_mode="moment"` 令每个位点独立以 \(\phi\) 标记，\(M=m_0+1\)：

\[
U=\frac1M\sum_{j=1}^M B_j,\qquad B_j\sim\mathrm{Bern}(\phi),
\]

\[
E[U]=\phi,\qquad
\mathrm{Var}[U]=\frac{\phi(1-\phi)}{M}
=\frac{\phi(1-\phi)}{m_0+1}.
\]

因此前两阶矩与 Beta 核完全一致。但分布不同：\(\phi=0.4,M=61\) 时 Beta 偏度 0.1029，二项分布偏度 0.0523。**“moment-matched”只保证均值和方差，不保证似然/高阶矩等价。** 若用高阶 summary 做 Fisher，两者会给出不同的信息矩阵。文档的“matches in both moments”正确；若有“controlled noise-only variant”的更强表述，应限定为“前两阶”。

**裁定：前两阶 pass；分布等价 not-established。**

### 2.5 mechanistic cpg 的不动点

mechanistic 单代均值映射：

\[
v'=p_m v+p_d(1-v),
\]

不动点：

\[
v^*=\frac{p_d}{1-p_m+p_d}
=\frac{0.02}{1-0.88+0.02}
=\frac{0.02}{0.14}
=0.142857.
\]

Beta 核的 \(\phi(v)=v\) 数值根（默认 \(m_1=0.08,m_2=0.8,m_3=2,m_4=2\)）：

\[
v^*_\beta=0.13247548775420526.
\]

相对差 \(0.142857/0.132475-1=7.84\%\)。文档写“0.143 vs 0.132”“7%”是近似；准确说 **7.8%**。

**裁定：公式 pass；7% 应改为 7.8%。**

---

### 2.6 截断正态：远尾点质量缺陷

目标：在 \([0,1]\) 上找一个截断正态，使其均值等于 \(\phi(v)\)。设预截断均值 \(\mu\)、标准差 \(\sigma\)，标准化边界 \(\alpha=(0-\mu)/\sigma,\ \beta=(1-\mu)/\sigma\)。则

\[
E[X\mid 0<X<1]
=\mu+\sigma\frac{\varphi(\alpha)-\varphi(\beta)}
{\Phi(\beta)-\Phi(\alpha)}.
\]

该映射对 \(\mu\) 单调递增，目标在 \((0,1)\) 内时根存在。

- \(\phi=0.02,\sigma=0.3\)：根 \(\mu\approx-4.46017\)，截断方差 \(\approx3.9652\times10^{-4}\)（标准差 0.0199），不是 0；
- 旧代码把二分下界设为 \(0-12\sigma=-3.6\)。在该点截断均值约 0.027，已经 **高于** 目标 0.02，根不在区间内；二分单调向右跑，拒绝采样 200 轮后 fallback 把全部 pending 样本写成 0.02。实测 200k 样本全部等于 0.02，方差为 0。
- 新实现用 `scipy.stats.truncnorm` 的稳定 Mills ratio / 反 CDF，100k 样本：均值 0.020028，方差 3.9937e-4，无点质量；\(\phi=0.5,\sigma=0.5\) 均值 0.49912、方差 0.072945；\(\phi=0.98,\sigma=0.3\) 均值 0.97996、方差 3.9973e-4。

**裁定：旧实现 fail（真实缺陷）；新实现 pass。** 回归测试 `tests/test_audit_2026_11_30.py::test_truncated_normal_has_nonzero_variance_in_far_tail`。

---

### 2.7 分裂分配：均值/方差与 rounding 边界

计数模型 \(n=\mathrm{round}(Vx)\)， daughter 1 得 \(n_1\sim\mathrm{Bin}(n,f)\)，浓度 \(x_1=n_1/(fV)\)。

在 **未取整** 的 \(n=Vx\) 下：

\[
E[x_1]=\frac{nf}{fV}=x,\qquad
\mathrm{Var}[x_1]=\frac{nf(1-f)}{(fV)^2}
=\frac{x(1-f)}{fV}.
\]

alpha>1 的 beta-binomial 只把方差乘以 \(\alpha\)，均值不变：

\[
\mathrm{Var}=\alpha\frac{x(1-f)}{fV}.
\]

MC（200k）：

| alpha | 均值 | 方差 | 理论方差 |
|---|---|---|---|
| 1 | 0.499806 | 0.0025131 | 0.0025 |
| 2 | 0.500001 | 0.0050178 | 0.005 |
| 1, f=0.3 | 0.500299 | 0.0058309 | 0.0058333 |

但代码实际有 `round(Vx)` 和 `alpha=0` 的确定性 rounding：

- \(f=0.123,\ n=100\)：\(n_1=\mathrm{round}(12.3)=12\)，\(x_1=12/(0.123\times200)=0.487805\)，相对偏差 **-2.44%**。
- 即使 alpha=1，\(E[x_1]=n/(fV)\)，只有当 \(Vx\) 为整数时才严格等于 x。

**裁定：理想计数模型 pass；文档“E[x]=x 无条件成立”需要加 rounding 限定。** 已在 `docs/model_spec.md` 加限定。

---

### 2.8 G=2 product GRN 与 legacy ODE 的恒等

legacy（full mutual repression，\(B_{12}=B_{21}=1\)，\(b_i=1\)）：

\[
\dot x_1=a_1(\rho_1+(1-\rho_1)H_+(x_1))+H_-(x_2)-k_1x_1,
\]

\[
\dot x_2=a_2(\rho_2+(1-\rho_2)H_+(x_2))+H_-(x_1)-k_2x_2.
\]

product 形式：

\[
b_i\prod_{j\ne i}H_-(x_j)^{B_{ij}}.
\]

当 G=2 且两条off-diagonal边都存在、\(b_i=1\) 时，每行只有一个 \(j\ne i\)，乘积退化为 \(H_-(x_{\text{other}})\)，与 legacy 逐项相同。独立直接比较（`GRN.step` vs 手写 Euler）最大绝对误差 **0.0**。

但“G=2 就严格全等”有三重条件：

1. **两条 off-diagonal 边都必须是 1（full mutual repression）**。若某条边 \(B_{ij}=0\)，product 的空乘积为 1，项为 \(b_i\cdot1\)；additive 为 0，二者不同。
2. **\(b_i=1\)**。若 `b_base=2`，product 含 \(b_i\)，additive 不含；实测差 **0.8853**。
3. additive 形式本身不乘 \(b_i\)。

**裁定：默认 full-B + b=1 下 pass；文档的无条件“G=2 全等”应改为“G=2、full mutual repression、b_base=1”。** 已在 `docs/model_spec.md` 与 `docs/mechanisms.md` 修正。

---

### 2.9 边界失配：6.22 / 12.83 / 19.02%

legacy SC：所有 \(x_i>\theta=0.5\)。continuous SC：

\[
\prod_i H_+(x_i)\ge K=\prod_i H_+(\theta)=(0.5)^G.
\]

G=2 的失配区（一个方向）：

\[
x_1>\theta,\quad x_2<\theta,\quad H(x_1)H(x_2)\ge0.25,
\]

即

\[
x_2\ge H^{-1}\!\left(\frac{0.25}{H(x_1)}\right),
\]

单方向面积

\[
A=\int_{\theta}^{3}\max\left(0,\ \theta-H^{-1}\!\left(\frac{K}{H(x)}\right)\right)dx,
\]

失配比例

\[
\frac{2A}{3^2}=0.0622203.
\]

G=3 用 4M/8M、G=4 用 2M/4M Monte Carlo：**12.83–12.86% / 19.00–19.04%**（SE 0.012–0.017% / 0.020–0.028%）。仓库旧值 5.9/12.6/19.4% 是错的；`docs/verification_2026-10-25.md` 自己测到 6.23/12.83/19.05，却把它标成“pass”对照旧 claim，这是自相矛盾的。

**裁定：旧数字 fail；正确值 6.22/12.83–12.86/19.00–19.04%。** 已在代码 docstring、model_spec、README、verification 文档修正。

---

### 2.10 空间模块

**CFL 子步进**：

\[
\mathrm{Fo}=\frac{D\Delta t}{h^2}=\frac{25\times0.25}{4^2}=0.390625,
\]

\[
n_{\rm sub}=\left\lceil\frac{\mathrm{Fo}}{1/6}\right\rceil
=\lceil2.34375\rceil=3,\qquad
\mathrm{Fo}_{\rm sub}=0.130208\le1/6.
\]

正确，且不是“clamp D”，而是保持名义 D 子步进。

**MSD**：5 h 实测 749.7，理论 \(6Dt=6\times25\times5=750\)，误差 0.04%。

**三线性插值**：线性场 \(f=2x+3y+4z\)，最大误差 \(5.7\times10^{-14}\)；权重和误差 0。正确。

**单对 overlap**：两球沿连线各推开 \(\frac12(1-e^{-\Delta t/\tau})\,\mathrm{overlap}\)，新 overlap = 旧 overlap \(\times e^{-\Delta t/\tau}\)，精确。多对同时接触时位移叠加，不是严格解；文档“overlap decays exponentially”应限定单对/弱重叠。

**paracrine 纯 decay**：代码是显式 Euler

\[
c\leftarrow c(1-k\,\Delta t_{\rm sub}),
\]

不是 \(e^{-k\Delta t}\)。\(k=0.02,t=10\) 得 0.818594 vs 0.818731（0.017%）；\(k=0.5\) 得 0.6001 vs 0.6065（1%）。`verification_2026-10-25` 的 C8 把它标成“pass”，应改为“一阶近似，误差 O(kΔt)”。

**裁定：CFL/MSD/trilinear/单对 overlap pass；decay 是近似，不是精确指数。**

---

### 2.11 数值稳定性：`dt*λ` 与 prior 上界

默认 `n_hill=4, dt=0.25` 的线性化刚度 `dt*λ≈0.95346`，稳定。但：

- `n_hill=5`：`dt*λ≈1.254>1`，进入振荡区；
- `n_hill=8`：`dt*λ≈2.157>2`，**显式 Euler 不稳定**。

idb 的 prior 上界是 `n_hill=8`，ABC/ Fisher 会采样到不稳定区。`verify_all` 运行时大量打印 `stiffness>1` 警告。校准失败不能全部归因于“模型 inadequacy”；其中一部分是数值不稳定。建议把 `dt` 降到 0.125 或把 prior 上界降到 6，并重跑校准。

**裁定：默认参数 pass；prior 上界 8 的数值稳定性 fail。**

---

### 2.12 连续衰老的边界

legacy：`senesce = (div_int+1 >= max_div_ta) & (label != 0)`，SC 标签 0 明确豁免。

continuous 旧代码：

\[
\text{senesce}=(\text{div\_count}+1\ge \text{max\_div\_ta}),
\]

但模拟器实际增量是

\[
\text{div\_count}\leftarrow \text{div\_count}+(1-H_S(S)).
\]

当 SC 的 \(H_S\approx1\) 时增量≈0。一个 `div_count=14.9` 的 SC 会被 `14.9+1>=15` 误判为衰老并死亡；legacy 不会。这是“sharp-limit 与 legacy 等价”在边界上的真实反例。

修正：

\[
\text{senesce}=(\text{div\_count}+(1-H_S(S))\ge \text{max\_div\_ta}).
\]

回归测试：SC at 14.9 -> False；TA at 14.0 -> True。

**裁定：旧代码 fail；修正后 pass。**

---

### 2.13 时间步收敛与 200 h 瞬态

`CerpsForwardModel.max_time=200`，而 `legacy_config.max_time=4000`，论文 Table-3 协议记录 2000–4000 h。idb 只跑了论文时长的 **5%**。

- T=200，单 seed，dt=0.25 vs 0.05：TA1/TA2 = 0.558/0.244 vs 0.302/0.519；差异巨大。
- T=400，6 seeds，dt=0.25/0.125/0.0625：SC 均值 0.0556/0.0593/0.0651，差异约 1 sd，才基本收敛。

因此：

1. idb 的 Fisher/ABC 结果是在 **瞬态窗口** 得到的，不能直接代表论文稳态；
2. 默认 dt=0.25 有 O(dt) 偏差；T=200 时偏差更大；
3. “rank=2 / m0 不可辨识”的结论可能部分来自短窗口，而不是模型结构。

**裁定：把 200 h 结果外推到 4000 h regime 是 not-established。** 这是本次审计最重要的方法学问题之一。

---

## 3. 可辨识性 / Fisher 核验

### 3.1 Fisher 的定义与权重语义

高斯 summary 模型 \(y\sim N(\mu(\theta),\Sigma)\)：

\[
\ell=-\frac12(y-\mu)^T\Sigma^{-1}(y-\mu)+c,
\]

\[
\partial_i\ell=(\partial_i\mu)^T\Sigma^{-1}(y-\mu),
\]

\[
I_{ij}=E[\partial_i\ell\,\partial_j\ell]
=(\partial_i\mu)^T\Sigma^{-1}(\partial_j\mu),
\]

即

\[
I=J^T\Sigma^{-1}J.
\]

若 \(\Sigma\) 对角，\(W=\mathrm{diag}(1/\sigma_k^2)\)。**`weight=1/std` 不是 Fisher**：它给出 \(W=\mathrm{diag}(1/\sigma)\)，指数少一次平方。`VERIFICATION_math.md` 第 120 行写“`weight=1/std ⇒ W=diag(1/σ_k²)`”是明确错误；`fisher_local.py` 的旧实现也按 1/σ 使用。

本次修正：

- `fisher_identifiability(..., weight=..., weight_is_std=True)` 会先把 `1/σ` 平方；
- `pilot_weights` 文档明确它返回 `1/σ`，只适合距离标准化，不适合直接当 Fisher 精度；
- `probe_noise*.py` 改为 `weight_is_std=True`。

### 3.2 120 次独立重复的 Fisher 谱

独立做法：固定 truth，跑 120 个不同 seed 的 16 维 summary，估计均值 \(\hat\mu\) 与协方差 \(\hat\Sigma\)，用同一组中心差分 J（common random numbers）构造 \(F=J^T W J\)。可复现脚本：`verification/fisher_replicates.py`；输出 `verification/fisher_replicates.json`（本次实测 71.7 s）。

| 加权 | 奇异值 | 相对阈值 rank | 绝对 1e-4 rank |
|---|---|---|---|
| 无权重 \(W=I\) | `[1.0507e6, 2.0376, 4.3169e-4]` | 1 | 3 |
| `diag(1/σ)`（旧“加权”） | `[4.0641e5, 3.8906, 7.3277e-3]` | 1 | 3 |
| `diag(1/σ²)`（正确对角 Fisher） | `[4.1202e5, 105.12, 0.3558]` | 2 | 3 |
| full `Σ^{-1}`（pinv） | `[2.6793e5, 67.61, 0.6803]` | 2 | 3 |

**同一个数据集可得到 rank=1、2、3**，取决于权重和阈值。整数 rank 不是稳健事实。

- 无权重/1σ 下第二奇异值 2.04/3.89，低于相对阈值 105/40.6，n_hill 被判掉；
- 正确 1/σ² 下第二奇异值 105，高于阈值 41.2，n_hill 保住；
- 第三奇异值 0.356/0.680，低于阈值 41/26.8，m0 仍判掉；
- 绝对阈值 1e-4 下所有三个都“可辨识”，包括 m0。

因此“rank=2、n_hill 可辨识、m0 不可辨识”不是三条独立的结构事实，而是 **权重×阈值×种子数** 的联合产物。

### 3.3 3-seed archive 的 rank=2 是噪声

仓库 archive：

\[
\mathrm{sv}=[271151.42,\ 225.578,\ 5.2977\times10^{-4}],
\]

这是 3 个 seed 的平均 J。20 seed 后第二奇异值塌到 2.04（无权重），120 次重复后仍是 2.04。3-seed 的 225.6 是有限差分噪声，不能支撑“n_hill 可辨识”。

### 3.4 m0：practical sloppy，不是 structural unidentifiable

- 理论信号：\(\partial \mathrm{Var}/\partial m_0=-\phi(1-\phi)/(m_0+1)^2\)；在 \(m_0=60,\phi\approx0.4\) 处约 \(-5.06\times10^{-5}\)。对 inherit_std 的差分信号约 \(8.2\times10^{-4}\)。
- 单次实现的 inherit_std 噪声约 \(1.1\times10^{-3}\)，per-run SNR≈0.25；n_mc 平均后 SNR 按 \(\sqrt{n_{mc}}\) 增长。
- 120 次重复的 J 中 m0 列约 \(10^{-3}\)，不是 0；第三 Fisher 奇异值 0.356（正确对角）也不是 0。
- 因此 m0 在当前 n_mc/先验/200 h 窗口下是 **practical sloppy**；增加 n_mc、缩窄先验或换工作点可以让第三个方向越过阈值。`O_min=None` 是有限样本/未加权/短窗口的联合伪影，不是“硬结构天花板”。

### 3.5 inheritance 块不是 clean m0 observable

- inheritance-only 的 J 中 β0 列范数约 0.34–0.54，m0 列约 \(5.7\times10^{-4}\)–\(6.7\times10^{-4}\)；β0 约为 m0 的 **900 倍**。
- 主导右奇异向量是 β0 轴（约 `[-1, 0.002, 0]`），不是 m0。
- 独立 120 次重复的 inheritance-only Fisher：无权重 `[0.0270, 3.19e-5, 4.68e-8]`，1/σ² `[2.03e4, 21.69, 0.0298]`；第三方向仍低于相对阈值。
- 结论：inheritance 块 **包含** m0 信号（必要），但 **不充分**，更不是“clean、fate-independent、唯一识别 m0”。`forward.py` 旧 docstring 的“clean observable that makes m0 identifiable”已撤回。

### 3.6 conditional recovery：条件化成立，但不等于 O_min 闭合

`conditional_recovery.py` 钉死 β0、n_hill，仅对 inheritance block 做 1-D m0 profile：

- m0=60：`60.00 ± 0.27`，真值入 CI；
- m0=12：profile 更尖，恢复更容易；
- β0 钉错（0.05/0.06/0.03）时 profile 偏/平，说明条件化必须准确。

这部分是真实的、可复现的正面结果。但：

1. 它是 **conditional profile**，不是 joint \(O_{\min}\)。把 β0、n_hill 钉死等于改变了可辨识性对象；不能据此宣称原联合问题的 \(O_{\min}\) 闭合。
2. `profile_ci` 的阈值是 `d_min + noise_floor`，其中 `noise_floor=E||ε1-ε2||²=2Σσ²`；对 4 个等方差分量、1 个参数，χ² 95% 阈值约 `3.84×2σ²=7.68σ²`，而 `noise_floor=8σ²`，数值上接近，所以可视为 **近似 95%**，但不是严格 χ² 校准；且 `noise_floor` 只由 3 次重复估计，噪声大。
3. `truth_covered` 是单次 y_obs 的覆盖，不是重复覆盖率；要称 95% CI 需多次 pseudo-obs 的 coverage study。
4. `n_mc` 参数旧版未实际使用（fm 自己的 n_mc 说了算）；已改为显式一致性检查。

**裁定：conditional recovery 正面结果 pass（限定为 conditional）；“O_min 数值闭合” fail。**

### 3.7 `verify_all` 的 Jacobian/Hessian “通过”不成立

`verify_all` 自己报告：

- `jac_consistency_rel` 0.25–1.10（25%–110%）；
- `hess_check_rel` 0.51–3.53（51%–353%）。

这些不是“通过”，而是“有限差分 J 未收敛、Hessian 路径不可靠”的警告。用这样的 J 算出的 Fisher 奇异值本身带 O(50%–100%) 不确定性；整数 rank 不能当锐利事实。

`verify_all` 的 F 段还显示：

\[
g=0,\quad d_{adeq}=1.0802,\quad d_{id}'=0,\quad n_{near}=1,\quad
\text{truth\_self\_dist}=0.
\]

同一 seed 的 self-distance=0 是“seed 未变”的伪影（文档已承认），但 JSON 仍把 0 写进结果。这个 `g=0` 正是“近邻集只有一个点”的网格伪影。

---

## 4. g 指标：为什么不能作为“结构性不可辨识律”

定义：

\[
d_{adeq}=\min_\theta\|f(\theta)-y_{obs}\|,\qquad
d_{id}'=\text{near set 的归一化参数 spread},
\]

\[
g=\frac{d_{id}'}{d_{id}'+d_{adeq}}.
\]

问题不是“公式不好看”，而是它在四个层面不成立：

1. **尺度依赖**。把 summary 权重整体乘 \(c\)，\(d_{adeq}\to c\,d_{adeq}\)，而 \(d_{id}'\) 不变（参数空间 spread 与 summary 权重无关），\(g\) 改变。权重不是物理量，g 也不是。
2. **网格依赖**。near set 定义为 \(\|f-y\|\le(1+\delta)d_{adeq}\)。当 \(d_{adeq}\) 本身是网格间距时，随机网格上可能只有 1 个 near 点，\(d_{id}'=0\)，\(g=0\)。这不是“adequacy-dominated”，是“网格太粗”。
3. **完美模型反例**。合成模型 \(y=f(\theta)\) 完全自洽，truth=(0.3,0.4,0.5)，随机网格：
   - n_grid=100：`g=0, d_adeq=0.1993, n_near=1`；
   - n_grid=800：`g=0, d_adeq=0.0368, n_near=1`；
   - n_grid=4000：`g=0, d_adeq=0.0368, n_near=1`。
   一个完美模型被判成“adequacy-dominated”，这是指标本身的反例。
4. **语义歧义**。\(g=0\) 既可表示“唯一拟合点”（可辨识），也可表示“没有第二个 near 点”（网格粗）；\(g=1\) 需要 \(d_{adeq}=0\) 且 \(d_{id}'>0\)，即模型精确且完全不可辨识。两种极端都不能从 g 反推结构。

`verify_all` 的真实数据段 \(g=0, d_{adeq}=1.08, n_{near}=1\) 正是第 2/3 类伪影；把它解释成“残余不可辨识流形塌缩”是错误的。

**建议**：撤销 `g` 作为 headline；改为报告 \(d_{adeq}\) 与参数 profile 的置信体积，用 χ² 阈值和连续优化（而不是随机网格 near set）。若必须保留 g，只能标为 heuristic，并同时报告 `n_near`、网格尺寸、权重范数、δ 敏感性。

---

## 5. P5、m* 与 O_min

### 5.1 P5 在仓库内没有被证明或独立检验

`p5_toycheck.py` 的流程是：

1. 令 \(W_{gen}(m)=m^{-p}\)；
2. 令 \(W_{rev}(m)=m^{-2p}\)；
3. 加 2% 噪声；
4. 做 log-log 拟合，得到斜率 \(-p\) 与 \(-2p\)；
5. 断言比值 2。

这不是对 P5 的检验，而是 **用 P5 生成数据再回收 P5 的指数**。它能验证“log-log 估计器能恢复已知指数”，不能验证“真实系统的 W_m 服从这个指数”。脚本自己的 docstring 已承认“does NOT reproduce the P5 Legendre-spectral proof”，但没有明确说“这是同义反复”。本次已在 docstring 加“tautology, not a test”。

P5 是外部定理（Huang, J. Stat. Phys., under review）。在 CERPS 论文中只能作为 **引用定理**，不能作为“本仓库验证过的结果”。若要用它做 theoretical anchor，必须给出可检验的 \(W_m\) 定义、谱算子、数值实现；当前仓库没有。

### 5.2 m* 没有实现

README、paper-spine、paper-draft-outline 都宣称 `cerps_idb` 计算 `m*`（critical moment order）。全仓库搜索 `m*` / `m_star` / `mstar`：只有文档宣称，**没有任何函数、类、脚本或结果**。`p5_toycheck` 只拟合指数，不计算 m*。

**裁定：m* not-implemented。** README 已改为“not implemented”。

### 5.3 O_min 未闭合

- `minimal_fisher.json`：full suite Fisher rank=2（相对阈值），`O_min_by_fisher=None`。
- `minimal_observation.sweep` 的 O_min gate 还依赖拒绝 ABC；`RESULTS_minimal_fisher.md` 自己承认 `eps=0.3` 远小于单次噪声，`n_accepted` 恒为 0，`recovery_ok` 恒 False，O_min 被 gate 污染。
- `RESULTS_conditional.md` 把“钉死 β0 后的 m0 profile”称为“O_min 数值闭合”；这是 **conditional O_min**，不是原联合 O_min。
- 在 m0=60、n_mc=1、200 h 窗口下，没有任何 naive suite 达到 rank=3；`static+lineage+inheritance` 的第三方向仍低于相对阈值。

**裁定：joint O_min 未闭合；conditional profile 是另一个对象。** 如果论文要保留 O_min，必须区分：

\[
O_{\min}^{\text{joint}}=\arg\min_{\mathcal S}\{|S|:\ \operatorname{rank} I_{\text{joint}}(S)=3\},
\]

与

\[
O_{\min}^{\text{cond}}(\beta_0,n_{hill})
=\arg\min_{\mathcal S}\{|S|:\ \operatorname{rank} I_{m_0\mid\beta_0,n_{hill}}(S)=1\}.
\]

前者是 None；后者在 inheritance 块上成立。

---

## 6. 其他文档/数据错误

| 位置 | 旧表述 | 事实 | 处理 |
|---|---|---|---|
| `docs/model_spec.md:73` | `0.14 /h`, 7.1 h | `0.08 /h`, 12.5 h | 已改 |
| `cerps/rates.py` docstring | 5.9/12.6/19.4% | 6.22/12.83/19.02% | 已改 |
| `docs/model_spec.md:163` | 5.9/12.6/19.4% | 6.22/12.83/19.02% | 已改 |
| `README.md:305` | 5.9/12.6/19.4% | 6.22/12.83/19.02% | 已改 |
| `docs/verification_2026-10-23.md` | 5.9/12.6/19.4%, 0.14/7.1 h | 同上 | 已改 + erratum |
| `docs/verification_2026-10-25.md` C12 | 5.9/12.6/19.4% “pass” | 6.23/12.83/19.05 measured；旧 claim 错 | 已改 |
| `docs/audit_2026-10-21_model_and_xval.md` | 7.14 h | 12.5 h | 已改 + erratum |
| `cerps_idb/RESULTS_real.md:18` | “12 维观测” | full suite = 3 static + 9 lineage + 4 inheritance = **16 维** | 已改 |
| `cerps_idb/forward.py` inheritance docstring | “clean m0 observable” | β0-dominated; necessary not sufficient | 已改 |
| `cerps_idb/VERIFICATION_math.md` D.1 | `weight=1/std ⇒ W=diag(1/σ²)` | 1/std 是 1/σ；正确 1/σ² | 已改 + 120-rep supplement |
| `cerps_idb/RESULTS_noise_reduction.md` | “inheritance 块是 m0 专属、必要、充分观测” | 必要但不充分；β0 主导 | 报告撤回 |
| `docs/mechanisms.md` | G=2 两式严格全等 | 需 full-B + b_base=1 | 已改 |
| `docs/model_spec.md` product | “identical for B_ij in {0,1}, G=2” | 还需 full-B + b_base=1 | 已改 |
| `docs/model_spec.md` partition | `E[x]=x` 无条件 | 需 n=Vx 未取整；alpha=0 rounding 有偏 | 已加限定 |
| `README.md` `cerps_idb` 段 | 计算 g/m*/O_min | g heuristic；m* 未实现；O_min 仅条件化 | 已改 |

### 6.1 ABC / 真实数据校准

`docs/paper-workflow/calibration-report.md` 自认：

- 非收敛；
- 10-particle edge-collapsed posterior；
- PPC coverage 15%；
- effector 低 70%，cycling 低 53%；
- 3-gene 结果未收敛；
- C3 是 null，C4 是负结果。

这些不是“验证成功”，是“校准失败报告”。失败原因至少有三层：

1. prior `n_hill` 上界 8 包含 `dtλ>2` 的不稳定区；
2. `g` 指标把网格伪影解释成 adequacy；
3. 200 h 瞬态窗口与论文 4000 h regime 不一致。

因此“真实数据 ABC 支持 CERPS”不能作为论文的正面结果；只能作为“负结果 + 可辨识性警示”。

---

## 7. 本次修复与新增验证

### 7.1 代码修复

| 文件 | 修复 |
|---|---|
| `cerps/epigenetics.py` | `_trunc_normal` 改为 `scipy.stats.truncnorm` 稳定反 CDF；`_trunc_mean` 稳定 Mills ratio；远尾目标按 unique 值二分 |
| `cerps/rates.py` | senescence 改为 `div_count + (1-HS) >= max`；boundary docstring 数字修正 |
| `cerps_idb/fisher_local.py` | `weight` 明确为 precision；新增 `weight_is_std=True` 平方开关；docstring 说明 1/σ vs 1/σ² |
| `cerps_idb/summaries.py` | `pilot_weights` 文档明确返回 1/σ，不是 Fisher precision |
| `cerps_idb/probe_noise.py`, `probe_noise2.py` | 加权 Fisher 改为 `weight_is_std=True` |
| `cerps_idb/forward.py` | inheritance 块 docstring 撤回“clean m0 observable” |
| `cerps_idb/distance_decompose.py` | `g` 加 heuristic/网格伪影警示 |
| `cerps_idb/p5_toycheck.py` | 加“同义反复，不是 P5 检验”警示 |
| `cerps_idb/conditional_recovery.py` | `n_mc` 参数与实际 fm.n_mc 一致性检查 |

### 7.2 新增测试

`tests/test_audit_2026_11_30.py`：

- `test_truncated_normal_has_nonzero_variance_in_far_tail`；
- `test_senescence_uses_the_actual_increment`；
- `test_fisher_weight_is_precision_not_inverse_std`。

全量 pytest：**79 passed**（原 76 + 3）。

### 7.3 独立审计脚本

`verification/first_principles_audit.py` 覆盖 A–M 十三节，不调用仓库 verifier；输出 `verification/results.json`。关键值：

- OU：1.143125 vs 1.142857；1.99804 vs 2；
- 表观 λ=0.08；
- Beta var 0.0039344；
- mechanistic 0.142857 vs 0.132475（7.84%）；
- 截断正态 φ=.02：均值 0.020028，方差 3.9937e-4；
- 分裂 alpha=0 f=.123：0.487805（-2.44%）；
- G=2 product vs legacy：0.0；
- b_base=2 product vs additive：0.8853；
- 边界：6.222/12.83–12.86/19.00–19.04%；
- CFL n_sub=3；
- 三线性误差 5.7e-14；
- senescence 边界 False/True；
- Fisher 权重语义正确；
- g 完美模型 g=0, n_near=1；
- P5 拟合比值 2.0（但同义反复）。

---

## 8. 学术增量评估（摘要）

详细文献矩阵见 `docs/literature_review_2026-11-30.md`。这里只给结论。

### 8.1 组件级 novelty

| CERPS 组件 | 最近先例 | 增量判断 |
|---|---|---|
| 连续胞内表观 ODE + GRN 耦合 | Berry/Dean/Howard 2017；Miyamoto/Furusawa/Kaneko 2015 | 低；是简单弛豫耦合 |
| Beta 继承核 | Huang & Lei 2018；Huang/Situ/Lei 2024 | 不是新机制；作者自身工作 |
| G 基因 product/additive GRN | Duddu 2020；RACIPE 2018 | 中等；G=2 退化，G≥3 product 单高主导是已知现象 |
| 连续速率/soft stemness | Lei 2014/2020 | 低；框架已有 |
| 3D 空间 + paracrine | Osborne 2017；PhysiCell/PhysiBoSS | 中等集成贡献 |
| 观测设计 → m0 可辨识性 | Weinreb 2018；Wang et al. 2024；Raue 2009；Wieland 2021 | **潜在最高**，但被 g/O_min/P5 的缺陷拖累 |
| 真实数据校准 | Paul 2015 等 | 负结果；非正面验证 |

### 8.2 核心命题评估

1. **“单 snapshot 不可推断 dynamics”**：与 Weinreb et al. PNAS 2018 的概念高度重叠；不是新命题。
2. **“三时间点才可恢复 network dynamics”**：Wang et al. npj Syst Biol Appl 2024 已给出；CERPS 若只做“静态+lineage+inheritance”而没有三时间点，理论上弱于该文。
3. **“division-coupled epigenetic inheritance 的参数 m0 可辨识性”**：这是 CERPS 相对 Weinreb/Wang 的差异化点；但当前结果是“practical sloppy + conditional recovery”，尚不能构成一般定理。
4. **“g 是结构性不可辨识律”**：不成立；g 是网格/尺度依赖的 heuristic。
5. **“P5 是理论 anchor”**：P5 是外部定理，仓库内未证明；m* 未实现。
6. **“真实数据 ABC 失败是 adequacy-dominated”**：g 不能支持这个结论；且 200 h 瞬态 + prior 不稳定区使失败原因不纯。

### 8.3 期刊定位建议

**当前版本**：

- 作为“六轴框架 + 负结果 + 可辨识性警示”：适合 **J Theor Biol / Bull Math Biol / PLoS Comput Biol / Math Biosci / BMC Bioinformatics**。
- 不适合 PNAS / Nature Methods / Nature Computational Science / Cell Systems 的“理论突破”定位；核心理论三件套（g、O_min、P5）都没有闭合。

**若要冲更高刊，需要至少一项**：

1. **定理级结果**：给出 division-coupled inheritance 参数 \(m_0\) 的 sample complexity / minimax lower bound。例如在只观测 snapshot + lineage 的方案下，估计 \(m_0\) 的方差下界随 \(m_0\)、细胞数、lineage 深度的 scaling；证明“何时可辨识、需要多少细胞”。这是把当前负结果升级为理论的唯一路径。
2. **替换 g**：用 profile-likelihood 置信体积/χ² 阈值的尺度不变分解；给出可证明的辨识—adequacy 分解。
3. **闭合 O_min**：在联合 Fisher 下证明最小观测集，或明确给出“条件化 O_min”与“联合 O_min”的定理关系。
4. **真实数据可复现的收敛推断**：ABC-SMC 收敛、PPC 覆盖≥90%、多基因非负结果；否则只能作为负结果论文。
5. **P5 自包含证明或明确引用**：若 P5 是另文 under review，本文只能引用；不能把 toycheck 当验证。

---

## 9. 最终裁定

| # | claim | 裁定 | 证据 |
|---|---|---|---|
| 1 | OU Euler 稳态方差 \(1/(1-dt/(2ζ))\) | pass | 解析 + MC |
| 2 | exact OU 稳态方差 1 | pass | MC 1.0015/1.0041 |
| 3 | 表观松弛率 0.14 /h, 7.1 h | **fail** | 正确 0.08 /h, 12.5 h |
| 4 | 表观不动点 \(W/(W+E)\) | pass | 恒等式误差 3e-18 |
| 5 | Beta \(E=\phi, Var=\phi(1-\phi)/(m0+1)\) | pass | 积分 + MC |
| 6 | cpg moment 前两阶匹配 Beta | pass | 解析 + MC |
| 7 | cpg 与 Beta 分布等价 | **not-established** | 偏度 .103 vs .052 |
| 8 | mechanistic 不动点 0.143 vs 0.132 | pass | 0.142857 vs 0.132475；7.84% |
| 9 | 截断正态均值精确、方差非零 | 旧 **fail**，新 pass | 旧 200k 全 .02；新 var 3.99e-4 |
| 10 | 分裂 \(E=x, Var=\alpha x(1-f)/(fV)\) | 理想 pass；alpha=0 rounding 有偏 | 0.487805 vs 0.5 |
| 11 | G=2 product = legacy ODE | full-B + b=1 pass | max err 0.0 |
| 12 | G=2 product = additive | 仅 full-B + b=1 pass；b_base=2 fail | diff 0.8853 |
| 13 | 边界失配 5.9/12.6/19.4% | **fail** | 6.22/12.83–12.86/19.00–19.04% |
| 14 | CFL 子步进保持名义 D | pass | n_sub=3, Fo_sub=.1302 |
| 15 | 3D MSD = 6Dt | pass | 749.7 vs 750 |
| 16 | 三线性插值 | pass | 5.7e-14 |
| 17 | 单对 overlap 指数衰减 | pass | 解析 |
| 18 | paracrine 纯 decay = exp(-kt) | **fail（精确）** | Euler 一阶；k=.5 误差 1% |
| 19 | 默认 dtλ=.953 稳定 | pass | 线性化 |
| 20 | n_hill=8, dtλ=2.157 | **fail（不稳定）** | 显式 Euler |
| 21 | 连续衰老与 legacy 等价 | 旧 **fail**，新 pass | SC 14.9 误杀 |
| 22 | 200 h idb 代表稳态 | **not-established** | T=200 瞬态，T=400 收敛 |
| 23 | Fisher \(I=J^T\Sigma^{-1}J\) | pass | 高斯似然推导 |
| 24 | `weight=1/std` 等于 1/σ² | **fail** | 1/σ vs 1/σ² |
| 25 | rank=2 稳健 | **fail** | rank 1/2/3 随权重/阈值 |
| 26 | m0 结构性不可辨识 | **fail（过度断言）** | 第三 SV 非零，practical sloppy |
| 27 | inheritance 是 clean m0 observable | **fail** | β0 主导 900× |
| 28 | O_min 联合闭合 | **fail** | full rank=2, O_min=None |
| 29 | 条件化 m0 恢复 | pass（conditional） | 60.00±0.27 |
| 30 | g 是结构性不可辨识律 | **fail** | 完美模型 g=0, n_near=1 |
| 31 | p5_toycheck 验证 P5 | **fail（同义反复）** | 数据由 P5 生成 |
| 32 | m* 已实现 | **fail** | 全仓库无实现 |
| 33 | 12 维观测 | **fail** | 16 维 |
| 34 | verify_all J/Hessian “通过” | **fail** | 25–110% / 51–353% |
| 35 | 真实数据 ABC 收敛 | **fail** | 自认 non-convergent, PPC 15% |
| 36 | 3-gene 结果收敛 | **fail** | 自认未收敛 |
| 37 | C3/C4 正面结果 | **fail** | C3 null, C4 negative |

**一句话总结**：CERPS 的“方程层”大体正确，但“结论层”有多处把近似、有限样本伪影、外部定理和未实现概念写成了已证事实。当前最需要撤回/降级的是 **g 指标、rank=2/m0 结构不可辨识、O_min 闭合、P5 验证、m* 已实现** 五项；最需要补做的是 **4000 h regime 的 Fisher/ABC、正确的 1/σ² Fisher、条件化 coverage 研究、以及一个可证明的 sample-complexity 定理**。

---

## 附录：复现命令

```bash
python -m pytest tests/ -q
python verification/first_principles_audit.py
python -m cerps_idb.verify_all          # 仓库自带，仅作对照
python -m cerps_idb.run_minimal_fisher
python -m cerps_idb.conditional_recovery
```

独立结果在 `verification/results.json`；仓库自带结果在 `cerps_idb/*.json`。两者不一致处，以本文 §2–§5 的独立推导与复算为准。
