# HANDOFF — 新机器（装有 LS-DYNA）继续这个项目

> 如果原会话因为路径不同无法恢复，**把本文件全文粘贴到新会话**，或者直接对新 agent 说：
> “读取 `HANDOFF.md`，按里面的顺序继续；LS-DYNA 已安装。”

## 1. 先读这四个文件（按顺序）

1. `PROJECT.md` — 角色、铁律、符号约定、H1–H6、阶段闸门。
2. `logs/RUNLOG.md` — 已跑过的命令、结果、哈希、闸门状态。
3. `theory/validation.md` — V1–V6 哪些过、哪些没过。
4. `review/self_review.md` — 当前稿的致命/重要/次要问题。

然后看 `analysis/findings.md` 和 `paper/main.pdf`。

## 2. 当前状态（截至 2026-12-01）

- Stage 0、Stage 1：**PASS**。
- Stage 2：**PARTIAL**。V1/V4/V6 过；V2/V3/V5 未过。
  - `solver1d/event.py`（S1）367 例，最大相对误差 `1.08e-9`，能量闭合 `7.9e-11`。
  - `solver1d/lagrangian.py`（S2）在恒速激波测试中单元塌缩，**没有结果被采用**。
  - `solver1d/ba.py`（BA 三区域双激波）能量闭合 3–12%，**没有用于定量结论**。
- Stage 3：**迁移完成，求解器可用，接触未通**。
  - 新机 LS-DYNA R13（`C:\LS-DYNA R13.00\...\ls-dyna_smp_d_R13.0_365_x64.exe`）可正常求解，
    16 核 / 64 GB；LaTeX **仍未安装**。
  - `fe/geom.py`（Voronoi 几何）与 `fe/model.py`（完整 deck 生成器）已写好，等质量标定
    到 299.99996 kg/m³，均匀算例 5 583 单元、50 000 循环、330 s（8 核）跑完，
    初始动能精确等于 1.125 kJ。
  - **卡点**：接触不产生力（冲头穿透试件，动能、内能、滑移能全程不变，`rcforc` 全零）。
    已排 5 种接触写法均无效。细节与下一步见 `fe/FE_STATUS.md`。
  - 因此**没有任何 FE 结果**，论文标题仍不得恢复 “mesoscale validation”。
- Stage 4/5：部分完成。`paper/main.pdf` 是 22 页 Part I 草稿，标题已改为
  “...closed-form thresholds and an event-driven 1D solution”，因为原稿没有 FE 验证。
- Stage 6：`review/self_review.md` 已列出致命项。

## 3. 不要做的事

- 不要编造 FE 结果、网格数、种子数或能量闭合。
- 不要把 BA 三区域模型当作已验证模型；它现在只用于推导和代码骨架。
- 不要把 `E_d = 3 GPa` 当作标定值；它只是一个 placeholder。
- 不要在 FE 结果出来之前恢复原标题里的 “mesoscale validation”。
- 不要把 1D 的 `Fi_max` 直接和 FE 的总峰值比较；先分清
  `Fi_max_shock`（到墙前）和 `Fi_max_total`（含致密化），`solver1d/sweep.py` 里有这个拆分。

## 4. 第一件事：环境审计（先做，不跑算例）

```powershell
# LS-DYNA
Get-Command lsdyna -ErrorAction SilentlyContinue
where.exe lsdyna
Get-ChildItem "C:\Program Files\ANSYS Inc" -Recurse -Filter lsdyna*.exe -ErrorAction SilentlyContinue |
  Select-Object -First 10 FullName

# Python（用 DSH 自带运行时；确认 numpy/scipy/sympy/matplotlib）
python -c "import numpy, scipy, sympy, matplotlib; print(numpy.__version__, scipy.__version__, sympy.__version__)"

# LaTeX（TinyTeX 或 MiKTeX）
pdflatex --version
```

把求解器路径、版本、许可证、CPU 核数、可用内存写进 `logs/RUNLOG.md`。
如果 `lsdyna` 不在 PATH，记录绝对路径，并在 `fe/` 的脚本里用变量传给求解器。

## 5. 第二件事：把 `fe/validation_matrix.csv` 变成 LS-DYNA 算例

当前 `fe/README.md` 是求解器无关的计划；矩阵有 14 个点：

- 2 个 layer-1 arrest（FE13/FE14）
- 3 个 interface arrest（FE01/FE02/FE04）
- 9 个 wall（其余）
- 每个点 AB、BA、U 三种顺序，3 个随机种子

建议先写一个 `fe/make_lsdyna_deck.py`，生成：

- 2D Voronoi 蜂窝（规则度 0.6–0.8，Lloyd 松弛，3 个 seed），或先用规则六边形做控制；
- 两层，层厚/密度按 `fe/validation_matrix.csv` 的 `rho_soft/rho_hard/h_soft/h_hard`；
- 壁厚由目标相对密度反算：`rho/rho_s = t * sum(wall lengths) / area`；
- 梁/壳单元，每壁 ≥5 个单元；
- `*MAT_PLASTIC_KINEMATIC`（或 `*MAT_024`）铝壁材料，`E=70 GPa, nu=0.33, sigma_y=250 MPa, E_t=1 GPa`；
- 刚性冲击质量 `M = mu * 0.30 kg`，初速 `V0`；
- 远端刚性墙；
- `*CONTACT_AUTOMATIC_SINGLE_SURFACE`（摩擦 0 与 0.2 各一版）；
- 无质量缩放；输出 `GLSTAT`、`MATSUM`、`SLEOUT`、接触力/墙反力；
- 能量闭合 <3%，沙漏能 <5% IE。

先用一个均匀算例跑通，再跑矩阵。每个算例的记录写到
`data/raw/fe/<case>/<order>_<seed>/`，汇总到 `data/processed/fe_summary.csv`。

## 6. 第三件事：回填论文

FE 结果出来后按这个顺序改：

1. **1D–FE 对比表**：`Fi_max_shock`、`Ft_max_shock`、`xa` 逐点相对误差。
2. **C6 适用范围图**：`(D/d, V0/V*, mu)` 空间中误差 <10% 的区域；
   需要补 `D/d = 10/20/30` 的算例。
3. **BA 远端峰值**：用 FE 判断双激波拓扑（前沿 2 向前还是向后），
   再决定 `solver1d/ba.py` 是否可用。
4. **`E_d` 标定**：从致密化段提取，替换 `core.E_D` 和论文 Eq. (28) 的 placeholder。
5. **滤波敏感性**：`1,2,5,10 × fe`，`fe=ce/H`，检查排序是否被滤波反转。
6. **恢复标题**：`...closed-form thresholds, event-driven 1D solution and mesoscale validation`。
7. 重跑 `review/self_review.md`，致命项必须清零。

## 7. 验收口径

- 网格收敛：两套最细网格峰值差 <2%。
- 种子：3 个 seed 的均值 ± 标准差。
- 能量闭合 <3%；沙漏能 <5% IE。
- 1D–FE 对比表逐点给相对误差；失败点也报告，不筛选。
- 每个数字都能追溯到 `data/` 和 `logs/RUNLOG.md`。

## 8. 快速自检命令

```powershell
python theory/check_t1_t2.py
python theory/check_t4_t6.py
python theory/validate_s1.py
python solver1d/sweep.py
python paper/make_macros.py
cd paper; pdflatex main; bibtex main; pdflatex main; pdflatex main
```

如果这些命令都过，说明项目本身没有在迁移中损坏；接着做 FE。
