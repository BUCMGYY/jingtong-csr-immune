# 手动跑 MD + MM-GBSA(参考命令;直接复用你 AKT1/MMP9 那套 GROMACS 脚本,只换输入)

目标复合物(主打):**quercetin × ELANE、kaempferol × ELANE**(干净丝氨酸酶);次选 × CTSG。
每复合物 100 ns × 3 重复。配体起始构象 = 对接产物 poses/ 里的最优 pose。

> 你 OMICS 那套 AKT1/MMP9 的 MD/MM-GBSA 脚本能直接套用——把**受体**换成 `receptor_ELANE_5A0C.pdb`、**配体**换成 quercetin/kaempferol 的最优对接 pose 即可。下面是标准命令序列,供对照。

## 0. 配体参数化(GAFF)
```bash
# 从对接最优 pose 取配体 -> 加氢 -> GAFF 参数 (acpype 封装 antechamber)
obabel poses/ELANE__quercetin.pdbqt -O lig.mol2 -p 7.4
acpype -i lig.mol2 -b LIG -c gas      # 产出 LIG_GMX.itp / LIG_GMX.gro
```

## 1. 蛋白拓扑 + 组装
```bash
gmx pdb2gmx -f receptor_ELANE_5A0C.pdb -o prot.gro -ff amber99sb-ildn -water tip3p -ignh
# 合并蛋白+配体到 complex.gro;在 topol.top 里 #include LIG_GMX.itp 并加 "LIG 1"
gmx editconf -f complex.gro -o box.gro -bt dodecahedron -d 1.0
gmx solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol.top
gmx grompp -f ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 2
echo SOL | gmx genion -s ions.tpr -o ions.gro -p topol.top -neutral -conc 0.15
```

## 2. EM → NVT → NPT → 产程(100 ns)
```bash
gmx grompp -f em.mdp   -c ions.gro -p topol.top -o em.tpr   && gmx mdrun -v -deffnm em
gmx grompp -f nvt.mdp  -c em.gro   -r em.gro -p topol.top -o nvt.tpr && gmx mdrun -deffnm nvt
gmx grompp -f npt.mdp  -c nvt.gro  -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr && gmx mdrun -deffnm npt
gmx grompp -f md.mdp   -c npt.gro  -t npt.cpt -p topol.top -o md_rep1.tpr        && gmx mdrun -deffnm md_rep1   # 100 ns
# rep2/rep3:换不同初始速度种子(md.mdp 里 gen-seed=-1 或不同值)重复
```
mdp 参数沿用你 AKT1 那套(amber99sb-ildn/TIP3P、PME、LINCS、2 fs、300 K、1 bar、100 ns)。

## 3. 分析
```bash
gmx rms     -s md_rep1.tpr -f md_rep1.xtc -o rmsd.xvg   # 骨架 RMSD
gmx rmsf    -s md_rep1.tpr -f md_rep1.xtc -o rmsf.xvg -res
gmx gyrate  -s md_rep1.tpr -f md_rep1.xtc -o gyrate.xvg
gmx sasa    -s md_rep1.tpr -f md_rep1.xtc -o sasa.xvg
gmx hbond   -s md_rep1.tpr -f md_rep1.xtc -num hbond.xvg   # 蛋白-配体氢键
# FEL: gmx sham 用两个 PC 或 RMSD/Rg
```

## 4. MM-GBSA(逐残基)
```bash
# gmx_MMPBSA(你之前用的),GB igb=5,逐残基分解
gmx_MMPBSA -O -i mmpbsa.in -cs md_rep1.tpr -ci index.ndx -cg <受体组> <配体组> \
           -ct md_rep1.xtc -cp topol.top -o FINAL_RESULTS.dat -do per_residue.dat
```
mmpbsa.in 用 GB(igb=5)、startframe/endframe 取产程平衡段、interval 抽帧;沿用你 AKT1 的配置。

## 要回传给电脑端(我拼 Fig7/8)
- `docking_affinity_matrix.csv`(run_docking.py 产出)
- 每复合物 3 重复的 `FINAL_RESULTS.dat`(ΔG_bind)→ 汇成 `MD_MMGBSA_summary.csv`
- `per_residue.dat`(热点残基)→ `MD_binding_residues.csv`
- rmsd/rmsf/gyrate/sasa/hbond 的 xvg(或你画好的图)

## 约束(写文用)
ARG1 含双 Mn **不做 MD**(仅对接);MPO 做 MD 需先给血红素补参数(MCPB.py),不想麻烦就 MPO 只保留对接。**主线 MD = quercetin/kaempferol × ELANE(+ CTSG)足矣。**
</content>
