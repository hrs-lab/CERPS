# CERPS 全面文献调研与学术增量评估（2026-11-30）

**目的**：把 CERPS 的每个组件放到最近邻工作中比较，判断“哪些是已有机制、哪些是集成贡献、哪些是真正可发表的新意”。本文只做优先权与增量判断，不用文献证明数学真假；数学裁定见 `docs/verification_2026-11-30.md`。

---

## 1. 结论先行

CERPS 是一个 **六轴整合框架**：连续表观动力学、Beta/cpg 继承核、G 基因 GRN、连续速率、3D 空间、paracrine/记忆/延迟。它的工程完整性和“负结果诚实度”高于多数同类模拟器；但：

- **机制层**：Beta 继承核、表观-分裂耦合、连续 stemness 速率都来自作者自身/Lei 学派及更早文献，不是新机制。
- **集成层**：G 基因、空间、paracrine、P6/P8 的整合是中等贡献，但每一轴都有成熟先例。
- **理论层**：真正可能的新意是“观测设计 → 继承参数 m0 可辨识性”的 benchmark；但 `g` 指标不成立、`O_min` 未联合闭合、P5 未在仓库内证明、`m*` 未实现，且与 Weinreb 2018 / 三时间点 2024 的概念高度重叠。
- **实证层**：真实数据 ABC 自认不收敛、PPC 覆盖 15%、3-gene 未收敛、C3 null、C4 negative；这是“负结果”，不是“验证成功”。

**定位建议**：当前版本适合 **J Theor Biol / Bull Math Biol / PLoS Comput Biol / Math Biosci / BMC Bioinformatics** 的“框架 + 负结果 + 可辨识性警示”论文；不适合 PNAS / Nature Methods / Nature Computational Science / Cell Systems 的“理论突破”定位。

---

## 2. 最近邻文献（按组件）

### 2.1 表观遗传继承与细胞类型转换

- **Huang, R. & Lei, J. (2018).** *Cell-type switches induced by stochastic histone modification inheritance.* bioRxiv 419481.  
  直接前身：Beta 分布的组蛋白修饰继承 + 细胞类型切换。CERPS 的 Beta 核不是新机制。
- **Huang, R., Situ, Q. & Lei, J. (2024).** *Dynamics of cell type transition mediated by epigenetic modifications.* J. Theor. Biol. 577:111664（bioRxiv v2 2023）。  
  CERPS 的 baseline；2-gene、离散 Table-1、division-coupled inheritance 均来自此文。
- **Dodd, I. B., Micheelsen, M. A., Sneppen, K. & Thon, G. (2007).** *Theoretical analysis of epigenetic cell memory by nucleosome modification.* Cell 129:813–822.  
  协同组蛋白修饰记忆的经典模型；CERPS 连续 ODE 的机制背景。
- **Probst, A. V., Dunleavy, E. & Almouzni, G. (2009).** *Epigenetic inheritance during the cell cycle.* Nat. Rev. Mol. Cell Biol. 10:192–206.  
  半保守继承、reader-writer 复建；cpg 机制核的背景。
- **Angel, A., Song, J., Dean, C. & Howard, M. (2011).** *A Polycomb-based switch underlying quantitative epigenetic memory.* Nature 476.  
  Polycomb 开关的定量记忆；与 Beta 继承核的“均值 + 噪声”思想相邻。
- **Ng, K. K. et al. (2018).** *A stochastic epigenetic switch controls the dynamics of T-cell lineage commitment.* eLife 7:e37851.  
  随机表观开关控制命运；CERPS 的“表观状态影响 fate”有直接生物先例。
- **Ashwin, S. S. & Sasai, M. (2015).** *Effects of collective histone state dynamics on epigenetic landscape and kinetics of cell reprogramming.* Sci. Rep. 5:16746.  
  集体组蛋白状态动力学；连续表观 ODE 的先例。
- **Przybilla, J., Rohlf, T., Loeffler, M. & Galle, J. (2014).** *H3K27me3...* Aging Cell.  
  组蛋白修饰继承的随机模型；与 Beta 核相邻。
- **Newar, K., Fanchon, E. & Jost, D. (2021).** *H3K27...* bioRxiv.  
  组蛋白修饰继承的定量模型；说明“继承核 + 噪声”不是 CERPS 独有。

**增量判断**：低。CERPS 的连续 ODE 是简单弛豫；Beta 核是作者 2018/2024 工作的延续。若论文把“Beta 继承核”写成新机制，会被直接指出优先权。

### 2.2 Waddington 景观、GRN 与多基因吸引子

- **Wang, J., Zhang, K., Xu, L. & Wang, E. (2011).** *The geometry of the Waddington landscape...* PNAS.  
  GRN 吸引子 = 细胞类型的景观框架。
- **Bhattacharya, S., Zhang, Q. & Andersen, M. E. (2011).** *A formal approach to the Waddington landscape...* BMC Syst. Biol.  
  景观的形式化。
- **Li, C. & Wang, J. (2013).** *Landscape and flux...* J. R. Soc. Interface.  
  非平衡景观与通量。
- **Huang, S. (2012).** *The molecular and mathematical basis of Waddington's epigenetic landscape.* Phys. Biol. 9:045002.  
  景观与 GRN 的综述性基础。
- **Duddu, A. S., Haiti, S., Jhunjhunwala, S. & Jolly, M. K. (2020).** *Multistability in cellular differentiation enabled by a network of three mutually repressing master regulators.* bioRxiv 2020.05.14.089805.  
  三互抑 master regulators：单阳 ~60%、双阳 ~36%、三阳 ~4%。CERPS 的 G=3 product 单高主导与此一致，不是新发现。
- **Huang, Z. et al. (2018).** *RACIPE: a computational tool for modeling gene regulatory circuits using randomization.* BMC Syst. Biol. 12:74.  
  随机参数集成、多稳态统计；CERPS 的多基因扫描应与此对比，而不是只报一个 93% 单高。
- **Wu, F. et al. (2017).** *A synthetic quadrastable gene network.* eLife 6:e23702.  
  工程化多稳态网络；G>2 的可实现性。
- **Moris, N., Pina, C. & Arias, A. M. (2016).** *Transition states in epigenetic landscapes.* Nat. Rev. Genet.  
  景观中的过渡态。
- **Rand, D. A. et al. (2021).** *Geometry of gene regulatory dynamics.* PNAS 118:e2109729118.  
  GRN 动力学的几何框架。

**增量判断**：中等偏低。product/additive 的 G=2 退化是已知的；G≥3 的“product → 单高主导”与 Duddu 2020 / RACIPE 的结论同向。CERPS 的增量在于“把多基因与分裂继承/空间耦合”，而不是发现新的多稳态规律。

### 2.3 分裂噪声与表达分配

- **Huh, D. & Paulsson, J. (2011).** *Non-genetic heterogeneity from stochastic partitioning at cell division.* Nat. Genet. 43:95–100.  
  分裂分配噪声 ~1/n；CERPS binomial partition 的直接依据。
- **Soltani, M., Vargas-Garcia, C. A. & Singh, A. (2016).** *Effects of cell-cycle-dependent expression on noise...*  
  分配噪声强度 alpha 的参数化；CERPS 的 alpha 公式与之相邻。
- **Landgraf, D., Okumus, B., Lee, J., Raj, A. & Khetrapal, V. (2012).** *Segregation of molecules at cell division...* PLoS Biol.  
  蛋白分配的定量证据。
- **Wu, J. & Tzanakakis, E. S. (2012).** *Stochastic partitioning...* PLoS One.  
  干细胞分裂噪声 ~17% NANOG；CERPS 的“分裂噪声影响命运”有先例。

**增量判断**：低。binomial/beta-binomial 是标准工具；CERPS 的贡献是把它放进个体模型并与表观继承耦合。

### 2.4 连续速率、stemness 与群体动力学

- **Lei, J., Levin, S. A. & Nie, Q. (2014).** *Mathematical model of adult stem cell regeneration with cross-talk between genetic and epigenetic regulation.* PNAS 111:E880–E887.  
  连续状态 + 群体动力学的直接祖先。
- **Lei, J. (2020).** *A general mathematical framework for understanding the behavior of heterogeneous stem cell regeneration.* J. Theor. Biol. 492:110196.  
  phenotype-structured 群体模型；CERPS 连续速率的理论祖先。
- **Lei, J. (2020).** *Evolutionary dynamics of cancer...* Sci. China Math. 63:411–424.  
  表观状态-速率-群体的耦合。
- **Stiehl, T. & Marciniak-Czochra, A. (2011, 2012).** 连续成熟度结构的干细胞模型。  
  连续速率模式的先例。
- **Bernard, S., Belair, J. & Mackey, M. C. (2003).** *Cyclical neutropenia...* Bull. Math. Biol.  
  Hill 型速率调制的生理建模先例。

**增量判断**：低。CERPS 的 soft stemness / 连续速率是 Lei 学派框架的工程化，不是新理论。

### 2.5 空间、力学与 paracrine

- **Osborne, J. M. et al. (2017).** *Comparing individual-based approaches to modelling the self-organisation of multicellular tissues.* PLoS Comput. Biol. 13:e1005387.  
  centre-based / off-lattice 模型的系统比较；CERPS 空间模块的参照。
- **Ghaffarizadeh, A. et al. (2018).** *PhysiCell: an open-source physics-based cell simulator.* Bioinformatics.  
  agent-based + 场 + 细胞内模型的标准架构。
- **Letort, G. et al. (2019).** *PhysiBoSS: a multi-scale agent-based modelling framework...* Bioinformatics 35:1188.  
  Boolean 细胞内模型 + 连续场；CERPS paracrine 的参照。
- **Zimmermann, J., Camley, B. A., Rappel, W.-J. & Levine, H. (2016).** *Contact inhibition of locomotion...* PNAS 113:E61.  
  接触抑制的定量机制；CERPS 密度依赖 beta 的生物学依据。
- **Germano, G. et al. (2023).** *Free and interfacial boundaries in individual-based models...*  
  接触抑制周期的边界处理。

**增量判断**：中等。把 3D 力学、接触抑制、paracrine 与表观继承/GRN 放进同一个个体模型，是工程集成贡献；单看每个模块都有成熟实现。

### 2.6 可辨识性、sloppiness 与 profile likelihood

- **Raue, A., Kreutz, C., Maiwald, T., Bachmann, J., Schilling, M., Klingmüller, U. & Timmer, J. (2009).** *Structural and practical identifiability analysis of partially observed dynamical models by exploiting the profile likelihood.* Bioinformatics 25:1923–1929.  
  profile likelihood 的标准参考；CERPS 的 conditional_recovery 应严格按此做 χ² 阈值与 coverage。
- **Chis, O.-T., Banga, J. R. & Balsa-Canto, E. (2014).** *Sloppy models can be identifiable.* arXiv:1403.1417.  
  sloppiness 与 practical identifiability 不是同一件事；CERPS 的“rank=2 / m0 不可辨识”需要区分两者。
- **Wieland, F.-G. et al. (2021).** *On structural and practical identifiability.* Curr. Opin. Syst. Biol.  
  结构/实践可辨识性的概念澄清。
- **Browning, A. P. et al. (2021).** *Identifiability of stochastic differential equation models...* J. R. Soc. Interface.  
  SDE 模型的可辨识性；CERPS 是随机个体模型，不能只用 deterministic Fisher。
- **Kreutz, C. (2018).** *An easy and efficient approach for testing identifiability.* Bioinformatics 34:1913.  
  可辨识性检验的实用方法。
- **Simpson, M. J. & Maclaren, O. J. (2024).** *Making predictions using poorly identified mathematical models.* Bull. Math. Biol. 86:80.  
  弱可辨识模型的预测风险；与 CERPS 的“m0 sloppy”直接相关。
- **Jagadeesan, P., Raman, K. & Tangirala, A. K. (2023).** *Sloppiness: fundamental study, new formalism and its application in model assessment.* PLoS One 18:e0282609.  
  sloppiness 的定量框架。

**增量判断**：CERPS 的 Fisher 实现本身不新；真正可发表的是“继承核参数的可辨识性边界”，但必须用正确的 1/σ² Fisher、profile likelihood 与 coverage，而不是 g 指标。

### 2.7 单细胞 snapshot、lineage tracing 与 trajectory inference

- **Weinreb, C., Wolock, S., Tusi, B. K., Solovovsky, M. & Klein, A. M. (2018).** *Fundamental limits on dynamic inference from single-cell snapshots.* PNAS 115:E2467.  
  单 snapshot 不能一般地推断 dynamics；CERPS 的“snapshot 不够”命题与此高度重叠。
- **Wang, S., Alradhawi, M. A., Lauffenburger, D. A. & Sontag, E. D. (2024).** *Recovering biomolecular network dynamics from single-cell omics data requires three time points.* npj Syst. Biol. Appl. 10.  
  三时间点才可恢复网络动力学；CERPS 若只有 static+lineage+inheritance，理论定位弱于该文。
- **Weinreb, C., Rodriguez-Fraticelli, A., Camargo, F. & Klein, A. M. (2020).** *Lineage tracing on transcriptional landscapes links state to fate during differentiation.* Science.  
  lineage barcode + transcriptional state；CERPS lineage block 的实验对应。
- **Forrow, A. & Schiebinger, G. (2021).** *LineageOT is a unified framework for lineage tracing and trajectory inference.* Nat. Commun. 12.  
  lineage tracing + optimal transport 的统一框架。
- **Lange, M. et al. (2023).** *Mapping lineage-traced cells across time points with moslin.* bioRxiv.  
  多时间点 lineage-traced 细胞匹配。
- **Weiler, P. et al. (2024).** *CellRank 2: unified fate mapping in multiview single-cell data.* Nat. Methods.  
  fate mapping 的多视图统一。
- **Lavenant, H. et al. (2021).** *Toward a mathematical theory of trajectory inference.*  
  trajectory inference 的理论边界。
- **Gorin, G., Vastola, J. J. & Pachter, L. (2023).** *Studying stochastic systems biology of the cell with single-cell genomics data.* Cell Systems.  
  单细胞随机系统生物学的推断框架。

**增量判断**：这是 CERPS 最可能的新意所在，但当前没有超过 Weinreb 2018 / Wang 2024 的概念层级。要形成差异化，必须把“division-coupled epigenetic inheritance”作为一个 **有结构的隐变量**，给出可辨识性定理/样本复杂度，而不是再报一个模拟器上的 Fisher rank。

### 2.8 ABC 与 misspecification

- **Frazier, D. T., Robert, C. P. & Rousseau, J. (2020).** *Model misspecification in approximate Bayesian computation: consequences and diagnostics.* J. R. Stat. Soc. B 82:421–444.  
  ABC 在 misspecification 下的行为；CERPS 的“ABC 失败 = adequacy”必须用这套诊断，而不是 g。
- **Frazier, D. T., Martin, G. M., Robert, C. P. & Rousseau, J. (2018).** *Asymptotic properties of approximate Bayesian computation.* Biometrika.  
  ABC 渐近理论。
- **Schälte, Y. & Hasenauer, J. (2020).** *Efficient exact inference for dynamical systems with noisy measurements using sequential ABC.* Bioinformatics 36:i551.  
  ABC-SMC 的收敛实现；CERPS 的 10-particle edge collapse 是反例。
- **Sunnåker, M. et al. (2013).** *Approximate Bayesian computation.* PLoS Comput. Biol.  
  ABC 的入门与诊断。

**增量判断**：CERPS 的 ABC 负结果本身不构成方法学贡献；若要把“失败诊断”写成贡献，需要与 Frazier 2020 的 misspecification 诊断对齐，并证明是模型 inadequacy 而不是数值/先验/短窗口问题。

### 2.9 真实数据与 HSC 命运

- **Paul, F. et al. (2015).** *Transcriptional heterogeneity and lineage commitment in myeloid progenitors.* Cell 163.  
  Klf1/Cebpa 等 HSC 髓系命运数据；CERPS 真实数据校准的对象。
- **Hoppe, P. S. et al. (2016).** *Early myeloid lineage choice is not initiated by random PU.1 to GATA1 protein ratios.* Nature 535:299–302.  
  “命运不由快速蛋白比触发、需多代”的关键实验；CERPS 的 division-coupled 表观继承动机。
- **Dray, E. et al. (2021).** *...* Cell Stem Cell.  
  神经干细胞 delayed dispersion；P8 延迟反馈的生物学旁证（不同系统）。

**增量判断**：真实数据部分是负结果；若不能收敛，不能作为“CERPS 被数据支持”的证据。

---

## 3. 组件级对比矩阵

| 维度 | CERPS | 最近邻 | CERPS 增量 | 风险 |
|---|---|---|---|---|
| 表观连续动力学 | 活动依赖写/擦 ODE | Dodd 2007; Berry 2017; Miyamoto 2015; Ashwin 2015 | 与 GRN/分裂耦合的工程实现 | 机制简单，易被说“已知” |
| 继承核 | Beta(m0φ,m0(1-φ)) | Huang & Lei 2018; Huang/Situ/Lei 2024 | 多核（gaussian/cpg/deterministic）+ 矩匹配 | Beta 核不是新机制 |
| cpg 机制 | 半保守 + de novo | Jones 2009; Moore 2013; Probst 2009 | 显式位点核 + moment 模式 | 与 Beta 只前两阶匹配 |
| 分裂噪声 | binomial / beta-binomial | Huh & Paulsson 2011; Soltani 2016 | 与表观继承同细胞耦合 | 标准工具 |
| GRN | G 基因 product/additive | Duddu 2020; RACIPE 2018; Wu 2017 | G≥3 + 分裂/空间耦合 | G=2 退化，G≥3 已知单高 |
| 连续速率 | soft stemness + Hill | Lei 2014/2020 | 工程化、sharp-limit | 理论祖先明确 |
| 空间 | 3D off-lattice + contact + paracrine | Osborne 2017; PhysiCell 2018; PhysiBoSS 2019 | 与表观/GRN 同模型 | 每个模块都有成熟实现 |
| 观测设计 | static/lineage/inheritance + Fisher | Weinreb 2018; Wang 2024; Raue 2009 | 把 inheritance 作为 m0 观测块 | g/O_min/P5 未闭合 |
| 真实数据 | ABC 校准 Paul 2015 | Frazier 2020; Schälte 2020 | 负结果 + 诊断 | 自认不收敛 |

---

## 4. 学术增量：五个判据

### 4.1 新机制？

**否。** Beta 继承核来自 Huang & Lei 2018 / Huang/Situ/Lei 2024；连续表观 ODE 是简单弛豫；连续速率来自 Lei 2014/2020；分裂噪声来自 Huh & Paulsson 2011。CERPS 没有提出新的分子机制。

### 4.2 新理论？

**部分，但未完成。** 可能的新理论是“division-coupled inheritance 参数 m0 的可辨识性边界”。当前只有：
- 局部 Fisher 数值（rank 不稳定）；
- conditional profile（钉死 β0/n_hill 后 m0 可恢复）；
- g 指标（不成立）；
- P5 引用（未证明）。
这还不是定理。要成为理论，需要：

\[
\text{样本复杂度：估计 } m_0 \text{ 需要多少细胞/谱系深度/时间点？}
\]

例如：在只观测 daughter-pair 的继承方差、且 β0/n_hill 有误差时，给出 \(m_0\) 估计的 minimax 下界与可达上界；证明在什么条件下 \(m_0\) 是 practical identifiable，什么条件下不是。这是把负结果升级为理论的唯一路径。

### 4.3 新计算/工程？

**是，中等。** 六轴整合、pure-Python/numpy 引擎、C++/Python 对照、空间/paracrine/记忆/延迟、idb 基准，都是可复用的工程贡献。`docs/validation_report.md` 的 C++ vs Python 对照、Table 3 归档、79 pytest，说明工程质量不错。

### 4.4 新实证？

**否，当前是负结果。** 真实数据 ABC 自认 non-convergent、PPC 15%、3-gene 未收敛、C3 null、C4 negative。负结果可以发表，但不能支撑“CERPS 被数据验证”的正面 claim。

### 4.5 新观测设计？

**潜在是，但被指标拖累。** “static + lineage + inheritance”作为最小观测集的思路有价值；但：
- `O_min` 联合未闭合；
- inheritance 块被 β0 主导；
- 200 h 瞬态窗口；
- 与 Weinreb 2018 / Wang 2024 的概念重叠。

如果能把“继承块观测”做成 **实验可操作的 lineage barcode + 修饰位点计数**，并给出 sample complexity，这会是一个真正的实验设计贡献。

---

## 5. 期刊定位与改写建议

### 5.1 当前版本

**推荐**：J Theor Biol / Bull Math Biol / PLoS Comput Biol / Math Biosci / BMC Bioinformatics。

**卖点**：完整可复现的六轴框架 + 诚实的负结果 + 可辨识性警示。  
**避免**：把 g/O_min/P5 写成“理论三件套”；把 ABC 失败写成“adequacy-dominated”而不修 g；把 200 h 结果外推到 4000 h。

### 5.2 冲更高刊的最小改写

1. **删掉/降级 g**：改为 profile-likelihood 置信体积 + χ² 阈值；报告 `d_adeq`、`n_near`、网格/权重敏感性。
2. **把 O_min 写成条件化对象**：明确 joint O_min 未闭合；conditional O_min 在 inheritance 块上成立；不要混用。
3. **P5 只引用**：如果 P5 是另文 under review，本文只作为外部定理引用；删掉 p5_toycheck 的“验证”叙事；实现 m* 或删掉。
4. **4000 h regime 重跑**：至少 T=1000/4000 的 Fisher/ABC；否则 idb 结论只是短窗口。
5. **真实数据收敛**：ABC-SMC 收敛、PPC≥90%、多基因非负结果；否则明确写“负结果”。
6. **加一个定理**：m0 的 sample complexity / minimax 下界；这是顶刊最缺的。

### 5.3 可证伪性

CERPS 的核心命题若要是科学命题，应能被以下结果证伪：

- 在 4000 h、足够细胞数、正确 1/σ² Fisher 下，m0 的第三奇异值仍随 n_mc 不增长 -> 结构不可辨识；
- 在真实 lineage barcode 数据中，inheritance 块的 m0 信号被 β0 完全淹没且条件化也无法恢复 -> 观测设计无效；
- 三时间点数据加入后，m0 仍不可辨识 -> CERPS 的“division-coupled inheritance”不是可推断对象。

当前仓库没有做这些判决性实验；这是论文最大的逻辑缺口。

---

## 6. 参考文献（可点击）

**表观/继承**

- Huang & Lei 2018: https://www.biorxiv.org/content/biorxiv/early/2018/09/17/419481.full.pdf
- Huang, Situ & Lei 2024: https://www.biorxiv.org/content/10.1101/2023.04.22.537948v2.full.pdf
- Ng et al. 2018: https://pmc.ncbi.nlm.nih.gov/articles/PMC6245732/pdf/elife-37851.pdf
- Ashwin & Sasai 2015: https://www.nature.com/articles/srep16746.pdf
- Dodd 2007: https://doi.org/10.1016/j.cell.2007.04.027
- Probst 2009: https://doi.org/10.1038/nrm2646

**GRN/多基因**

- Duddu et al. 2020: https://www.biorxiv.org/content/10.1101/2020.05.14.089805v1.full.pdf
- Duddu et al. 2024 four-node: https://www.nature.com/articles/s41540-024-00433-6.pdf
- Rand et al. 2021: https://doi.org/10.1073/pnas.2109729118
- Huang 2012: https://doi.org/10.1088/1478-3975/9/4/045002

**Lei 学派/连续速率**

- Lei, Levin & Nie 2014: https://www.pnas.org/doi/pdf/10.1073/pnas.1324267111
- Lei 2020: https://arxiv.org/pdf/1903.11448.pdf
- Lei 2023 review: https://arxiv.org/pdf/2309.08064

**分裂噪声**

- Huh & Paulsson 2011: https://doi.org/10.1038/ng.729
- Soltani et al. 2016: https://doi.org/10.1016/j.cels.2016.07.006

**空间/ABM**

- Osborne et al. 2017: https://doi.org/10.1371/journal.pcbi.1005387
- PhysiCell 2018: https://doi.org/10.1093/bioinformatics/bty378
- PhysiBoSS 2019: https://doi.org/10.1093/bioinformatics/bty1188
- Zimmermann et al. 2016: https://doi.org/10.1073/pnas.1516072113

**可辨识性**

- Raue et al. 2009: https://academic.oup.com/bioinformatics/article-pdf/25/15/1923/16889623/btp358.pdf
- Chis et al. 2014: https://arxiv.org/pdf/1403.1417v1.pdf
- Kreutz 2018: https://academic.oup.com/bioinformatics/article-pdf/34/11/1913/48937746/bioinformatics_34_11_1913.pdf
- Simpson & Maclaren 2024: https://link.springer.com/content/pdf/10.1007/s11538-024-01294-0.pdf
- Jagadeesan et al. 2023: https://pmc.ncbi.nlm.nih.gov/articles/PMC9994762/pdf/pone.0282609.pdf

**单细胞/lineage**

- Weinreb et al. 2018: https://www.pnas.org/content/pnas/115/10/E2467.full.pdf
- Wang et al. 2024: https://www.nature.com/articles/s41540-024-00424-7.pdf
- Weinreb et al. 2020: https://www.biorxiv.org/content/10.1101/467886v2.full.pdf
- Forrow & Schiebinger 2021: https://www.nature.com/articles/s41467-021-25133-1.pdf
- moslin 2023: https://www.biorxiv.org/content/biorxiv/early/2023/04/17/2023.04.14.536867.full.pdf
- CellRank 2 2024: https://www.nature.com/articles/s41592-024-02303-9.pdf

**ABC**

- Frazier et al. 2020: https://academic.oup.com/jrsssb/article-pdf/82/2/421/49321168/jrsssb_82_2_421.pdf
- Schälte & Hasenauer 2020: https://academic.oup.com/bioinformatics/article-pdf/36/Supplement_1/i551/56702234/bioinformatics_36_supplement1_i551.pdf

**真实数据**

- Paul et al. 2015: https://doi.org/10.1016/j.cell.2015.11.013
- Hoppe et al. 2016: https://doi.org/10.1038/nature18603
