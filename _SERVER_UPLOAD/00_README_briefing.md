# 00 — README + briefing for the server-side Claude

Upload this whole folder. Paste the prompt below to the server Claude. Everything it needs is here.

## Bundle manifest
- `SERVER_MD_PACKAGE_QMARKER_LEADS.md` — the full spec. Part 1 = MD protocol (identical to the
  previous quercetin/kaempferol run, only the leads change). Part 2 = figure rendering spec +
  house style + data formats + deliverables.
- `SERVER_fig8_template.py` — the canonical Figure 8 plotting script (self-contained; its docstring
  lists every input file and format). Reuse it; do not re-invent the layout.
- `starting_structures/` — the AutoDock Vina docked poses for the 4 MD complexes
  (`<RECEPTOR>__<LEAD>_out.pdbqt`, multi-model; use MODEL 1 = rank-1 pose), with each pose's
  docking box and score in the matching `*_conf.txt` / `*_log.txt`.
- `receptors/` — prepared receptors: ELANE (5A0C), CTSG (1CGH).
- `ligands/` — prepared ligands: nodakenin, paeoniflorin.
- `protocol_reference/` — the prior run's MD command/protocol notes, for an exact match.

## Prompt to paste to the server Claude

你好。这是颈痛颗粒(Jingtong Granules)/ 神经根型颈椎病(CSR)项目 MD 分析的【续跑】。

背景：上一轮你已用如下协议跑过 quercetin/kaempferol × ELANE/CTSG 的 100-ns MD + MM-GBSA：
AMBER ff14SB(蛋白)/ GAFF2+AM1-BCC(配体, tleap 建模) → TIP3P 截断八面体 12 Å + 0.15 M NaCl
(Joung–Cheatham) → 转 GROMACS 2024.5(GPU) → EM→NVT 100ps→NPT 100ps(重原子限制 1000 kJ/mol/nm²)
→ 100 ns 单轨迹；2fs/LINCS、PME 1.0nm、V-rescale 310K、Parrinello–Rahman 1bar、每 10ps 存帧；
MM-GBSA(MMPBSA.py, igb=5, 0.15M 盐, 末 50ns ~250 帧, 25 块, 无熵项, 残基分解)。

为什么续跑：新拿到该方剂的 UHPLC-Q-Exactive Orbitrap MS 质谱文献，证明 quercetin/kaempferol 并非实测
成分；现把 leads 换成【质谱验证的质量标志物】：紫花前胡苷 Nodakenin、芍药苷 Paeoniflorin。

任务（严格按本文件夹两份说明执行，不要改协议）：
1. 跑 4 个复合物：Nodakenin–ELANE(5A0C)、Nodakenin–CTSG(1CGH)、Paeoniflorin–ELANE、Paeoniflorin–CTSG。
2. 起始结构直接用 starting_structures/ 里对应的 `*_out.pdbqt` 的 MODEL 1（rank-1 位姿）放进 receptors/
   里对应受体；不要重新对接或重建。
3. 出图：用 SERVER_fig8_template.py 出 Fig8（把复合物名、ZOOM 键、per-residue 的 lead 文件、催化残基
   高亮换成新复合物 / ELANE·CTSG 真实催化 His-Ser），并出 4 张 PyMOL 结合模式图，风格匹配上一轮。

回传：Fig8 的 PNG+PDF、4 张结合模式 PNG、数据 CSV（MD_MMGBSA_summary / MD_ligand_stability /
每复合物 per-residue / RMSD·Rg·SASA 时间序列），以及每个复合物【是否留在催化口袋 + ΔG±SD】一句话。

诚信红线：单轨迹、MM-GBSA 无熵 = 相对排名而非绝对亲和力；两个新 leads 是糖苷、比旧的大，若有配体
脱出口袋请【如实报告】，不要美化或隐藏——脱袋是真实可报的结果。

开始前请先通读 SERVER_MD_PACKAGE_QMARKER_LEADS.md 与 SERVER_fig8_template.py，如对任何参数或步骤有
疑问，先列出来问我，确认无误再开跑。
