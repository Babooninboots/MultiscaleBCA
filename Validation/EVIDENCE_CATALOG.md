# Master BCA Simulation Evidence Catalog (`Validation/`)

本索引将全部 9 个主题板块所需的 BCA 模拟验证证据，一一映射至已运行完毕并归档的报告、CSV 数据表与 300-DPI 出版级图表（总计 **13 个专题目录、17 份 Markdown 报告、48 份 CSV 数据表、214 张 PNG 图表**；所有原生 C++20 门控测试 `8/8 PASS`）。

---

## 1. 全套专题目录总览

| 编号 | 目录名 | 报告入口 | CSV 数 | PNG 数 | 核心物理与工程验证内容 |
| :---: | :--- | :--- | :---: | :---: | :--- |
| **1** | `fp_matrix_benchmark/` | [FP_Benchmark_Report.md](fp_matrix_benchmark/FP_Benchmark_Report.md) | 3 | 26 | **Suite A**：8 金属（Fe, W, Mo, Ta, V, Cu, Ni, Ti）× 2 重叠模式 × 10 能量（$1\text{ keV}\text{--}1\text{ MeV}$），160 单元对标 NRT / arc-dpa / MD（中位绝对误差 `7.07%` vs NRT/MD `3.63×`） |
| **2** | `depth_spatial_benchmark/` | [Depth_Benchmark_Report.md](depth_spatial_benchmark/Depth_Benchmark_Report.md) | 3 | 16 | **Suite A**：5 核心金属（Fe, W, Cu, Ni, Ti）× 2 模式 × 6 能量（$10\text{--}1000\text{ keV}$），60 单元自由表面深度剖面、子域分布与 PRAL 对照（中位误差 `15.64%`） |
| **3** | `rcs_md_calibration/` | [rcs_ki_master_summary.md](rcs_md_calibration/rcs_ki_master_summary.md) | 1 | 12 | **Suite A**：来自 `KiCalculation` 的 9 金属（BCC: Fe, W, Mo, Ta, V；FCC: Cu, Ni, Pt, Au）LAMMPS+OVITO 单 FP Wigner-Seitz 标定汇总与单元素拟合曲线 |
| **4** | `accumulation_500keV_5metals_5temps_v2/` | [Accumulation_Benchmark_Report.md](accumulation_500keV_5metals_5temps_v2/Accumulation_Benchmark_Report.md) | 4 | 22 | **已有核心套件**：`500 keV` 5 金属 × 5 温窗（`300 K`, `0.50–0.70 Tm`）+ Fe/W 多晶，35/35 单元 & 700/700 切片守恒 PASS，BCC/FCC/HCP 环谱与 Stage V/3D 演化 |
| **5** | `surface_lowE_1e15_Fe_W/` | [Surface_Evolution_Benchmark_Report.md](surface_lowE_1e15_Fe_W/Surface_Evolution_Benchmark_Report.md) | 6 | 23 | **已有核心套件**：低能高注量（Fe `6 keV`, W `13.5 keV`, $10^{15}\text{ ions/cm}^2$）单晶/多晶动态表面演化、20 帧拼图、Phase 4B 晶粒溶解与 12/12 双重体积守恒 PASS |
| **6** | `surface_cryo_multiflux_150Ed_Fe_W_300A/` | [Surface_Evolution_Benchmark_Report.md](surface_cryo_multiflux_150Ed_Fe_W_300A/Surface_Evolution_Benchmark_Report.md) | 6 | 96 | **已有核心套件**：`10 K–0.70 Tm` × 三通量（$10^{13}, 10^{15}, 10^{19}$）单晶/多晶 Fe & W 84 单元多通量表面与累积基准 |
| **7** | `silicon_phase4_full/` | [Silicon_Benchmark_Report.md](silicon_phase4_full/Silicon_Benchmark_Report.md) | 3 | 3 | **已有核心套件**：`B/P/As -> a-Si` SRIM-2013 射程与 `<110>/<100>` 沟道、18 单元 $T_c(\dot{\Phi})$ 相图（$R^2=0.9996$）、`2 keV Ar -> Si` Orchard 粘性流开/关与 $10^{-10}\text{ \AA}^3$ 体积守恒 |
| **8** | `silicon_phaseH5_he_bubbles/` | [Silicon_Benchmark_Report.md](silicon_phaseH5_he_bubbles/Silicon_Benchmark_Report.md) | 2 | 1 | **已有核心套件**：`0.1–40 keV He -> a-Si` SRIM 对照、`0.5–2 keV` 浅层起泡、`10 keV` 退火与线性 TDS 升温（7/7 宿主/氦/表面三重守恒 PASS） |
| **9** | `silicon_viz_showcase/` | *(5 张 3D 出版级展示图)* | 0 | 5 | **已有核心套件**：解耦四层 3D 可视化（`caseA/B/C` 四联图 + `he_0p5/1keV` 压力着色 3D 氦泡图） |
| **10** | `polycrystal_cumulative_reports/` | [scale90nm_100vs500keV_report.md](polycrystal_cumulative_reports/scale90nm_100vs500keV_report.md) | 0 | 0 | **已有参考报告**：多晶 90 nm 缩放与 `100 vs 500 keV` 历史对比文档（4 份 `.md`） |
| **11** | `suite_b_physics/` | [Suite_B_Physics_Report.md](suite_b_physics/Suite_B_Physics_Report.md) | 5 | 3 | **Suite B**：低能 `He -> Metals`（100 eV W 零弹道空位自捕获/陷阱突变 + 2200 K TDS、500 eV Poly Fe 晶界透镜泡、`Ti(0001)` vs `Ti(10-10)` / `W(111)` 各向异性环冲出）、Fe/W/Cu/Si 等时退火电阻率恢复、Si $T_d$ 手性极图 / `B -> c-Si` 动态退沟道 / `900 K SPER` / $d_{\text{NN}}$ SRV 重标度 |
| **12** | `suite_c1_core_and_polycrystal/` | [Suite_C1_Core_and_Polycrystal_Report.md](suite_c1_core_and_polycrystal/Suite_C1_Core_and_Polycrystal_Report.md) | 8 | 4 | **Suite C1**：OpenMP 1–12 线程强扩展、`--seed 42` 逐比特复现、5 模式耗时与 RSS 剖析、GM-32 vs MAGIC 精度、低能溅射角分布、Oen-Robinson $w_{\text{loc}}$ 扫描、Debye-Waller 热退沟道、热峰 300/900 K 扩张、4 种重叠门控、无体素多晶 `10–500 nm` 恒定 `~24 MB`（相对密集体素 $>10^6\times$ 压缩）、$C^1$ $S_{\text{GB}}(\Delta\theta)$ 与 Phase 4B 混合位移重烘焙 |
| **13** | `suite_c2_kinetics_and_surface/` | [Suite_C2_Kinetics_and_Surface_Report.md](suite_c2_kinetics_and_surface/Suite_C2_Kinetics_and_Surface_Report.md) | 7 | 3 | **Suite C2**：侧向 PBC vs 开放域“海绵效应”、开放表面 vs 闭合壁、evol-mode 0/1/2 温扫、FCC `--sfe`（20/45/125/166）四态分支、斜入射 BH 2D FFT PSD 各向异性、77 K 下坡漏斗、ES 丘 vs Mullins 非单调 $R_q(T)$、950 K 多晶晶界热沟槽、Orchard 精确 vs 薄层 $k^4$ 色散、Carnahan-Starling 极点保护、**8/8 原生 C++20 门控测试全 PASS**、20 eV–2 MeV 适用边界诊断 |

---

## 2. 按大纲章节（Sections 1–9）快速定位证据

- **Section 1（引言与系统总览）**：`suite_c1_core_and_polycrystal/figures/figC1_1_performance_and_scaling.png`、`c1_1_openmp_scaling.csv`、`c1_1_module_profiling.csv`
- **Section 2（原子弹道碰撞核）**：`suite_c1_core_and_polycrystal/figures/figC1_2_ballistic_kernel_ablations.png`、`depth_spatial_benchmark/Depth_Benchmark_Report.md`、`silicon_phase4_full/figures/figSi1_channeling_and_srim.png`、`suite_b_physics/figures/figB3_silicon_extended.png`
- **Section 3（伪 MD 热峰与核心-壳层形貌）**：`fp_matrix_benchmark/FP_Benchmark_Report.md`、`suite_c1_core_and_polycrystal/figures/figC1_3_thermal_spike_and_overlap.png`、`rcs_md_calibration/rcs_ki_master_summary.png`
- **Section 4（无体素解析多晶与晶界协同演化）**：`suite_c1_core_and_polycrystal/figures/figC1_4_voxel_free_polycrystal.png`、`accumulation_500keV_5metals_5temps_v2/figures/figA6_poly_vs_single_fe_w.png`、`surface_lowE_1e15_Fe_W/Surface_Evolution_Benchmark_Report.md`
- **Section 5（高剂量累积、正交化动力学与 BCC/FCC/HCP 位错网络）**：`accumulation_500keV_5metals_5temps_v2/Accumulation_Benchmark_Report.md`、`suite_c2_kinetics_and_surface/figures/figC2_1_kinetics_and_sfe_ablations.png`、`suite_b_physics/figures/figB2_isochronal_resistivity_recovery.png`
- **Section 6（2D 动态表面高度场与谱方法 PDE）**：`surface_lowE_1e15_Fe_W/figures/figS1_surface_morphology_evolution.png`、`surface_cryo_multiflux_150Ed_Fe_W_300A/Surface_Evolution_Benchmark_Report.md`、`suite_c2_kinetics_and_surface/figures/figC2_2_surface_pde_ablations.png`、`silicon_phase4_full/figures/figSi3_surface_swelling_orchard.png`
- **Section 7（共价硅非晶化与惰性气体氦泡动力学）**：`silicon_phase4_full/figures/figSi2_tc_phase_diagram.png`、`silicon_phaseH5_he_bubbles/figures/figSi4_he_bubbles_and_tds.png`、`suite_b_physics/figures/figB1_he_metals_suite.png`、`suite_b_physics/figures/figB3_silicon_extended.png`、`suite_c2_kinetics_and_surface/figures/figC2_3_eos_and_applicability_boundary.png`
- **Section 8（守恒审计、MD 标定、五套件验证与解耦 3D 可视化）**：`suite_c2_kinetics_and_surface/c2_3_cpp20_test_scorecard.csv`（8/8 C++20 门控 PASS）、`rcs_md_calibration/`、`silicon_viz_showcase/`、全套 5 大基准报告
- **Section 9（适用边界与未来路线图）**：`suite_c2_kinetics_and_surface/figures/figC2_3_eos_and_applicability_boundary.png`（Panel c）、`suite_c1_core_and_polycrystal/c1_1_openmp_scaling.csv`、`c1_1_module_profiling.csv`

---

## 3. 对应的 CLI 验证主题归档

上述所有报告、CSV 数据表与图表均已归档在本 `Validation/` 目录下，涵盖物理基准验证（Suite B）、核心算法与多晶消融（Suite C1）、动力学与表面演化消融（Suite C2）及五大核心验证专题。
