# 对接 / MD 输入包 — 服务器端协议(M6/M7)

CSR 免疫再平衡论文(v3)。靶点 = CSR 中**升高、可成药的中性粒颗粒效应蛋白**,与已投 OMICS 稿(AKT1/MMP9)不重叠。配体主打**槲皮素、山奈酚**(抑弹性蛋白酶/MPO 有真实文献)。

## 文件
- `receptor_<GENE>_<PDB>.pdb` — 已清洗受体(主链 + MPO 保留血红素 HEM;已去水/离子/缓冲)
- `docking_boxes.csv` — 每个靶的活性口袋盒中心(center_x/y/z)与尺寸(size_x/y/z,Å)
- `ligands_smiles.csv` — 43 个颈痛颗粒成分 + SMILES(`lead=True` 为槲皮素/山奈酚)

## 盒子(已自动定位到共晶配体/血红素)
| 靶 | PDB | 盒中心 (x,y,z) | 盒尺寸 | 角色 |
|---|---|---|---|---|
| **ELANE** | 5A0C | (20.5, 11.5, 11.3) | 26.7×22×23.9 | **MD 主打**(丝氨酸酶,干净) |
| **MPO** | 3F9P(链C) | (−47.5, −2.8, −13.5) | 28.7×26.8×25.2 | 对接 +(可选 MD,需血红素参数) |
| **CTSG** | 1CGH | (12.8, 42.0, 3.2) | 22×28.8×25.1 | MD 次选(丝氨酸酶) |
| ARG1 | 3KV2 | (25.0, −12.4, −4.6) | 22×23.4×22 | **仅对接**(双 Mn,跳 MD) |
| PRTN3 | 1FUJ | — | — | ⚠️ apo,**盒需手动定到催化 Ser195**(次要靶,可选) |

## 对接(AutoDock Vina,复用你现成管线)
1. 受体准备:`prepare_receptor4.py`(加极性氢 + Gasteiger 电荷)→ pdbqt。MPO 保留 HEM。
2. 配体准备:`ligands_smiles.csv` 的 SMILES → 3D(OpenBabel `--gen3d`)→ 加氢/电荷 → pdbqt。
3. Vina:用 `docking_boxes.csv` 的 center/size;`exhaustiveness=16`,每配体 9 构象。
4. 对照:把各 PDB 的共晶配体(ELANE=JJV、CTSG=1ZG、ARG1=NNH)再对接,RMSD<2Å 验证盒子。
5. 产出对接亲和力矩阵:`ligands × {ELANE,MPO,CTSG,ARG1,(PRTN3)}`。

## MD + MM-GBSA(GPU 服务器,复用你 100ns×3 管线)
- **主打:槲皮素 / 山奈酚 × ELANE**(丝氨酸酶,无金属,最干净);**次选 × CTSG**。
- 各复合物 100ns × 3 重复;amber99sb-ildn / TIP3P / 0.15M NaCl / PME / LINCS;NVT→NPT→产程。
- 分析:RMSD/RMSF/Rg/SASA/氢键占有率/FEL;**MM-GBSA(igb=5)+ 逐残基分解**;热点对到催化口袋(His-Asp-Ser)。
- MPO 若做 MD:需补血红素力场参数(antechamber/MCPB);ARG1 不做 MD(金属)。

## 诚实说明(写进文中)
- 这些颗粒酶**多半不在 TCMSP/Swiss 的网络药理预测靶里**(见 M5),所以对接是**直接的结合假说检验**,不是网络预测的确认——如实写。
- 槲皮素-弹性蛋白酶/MPO 引真文献;勿称"特异性抑制剂",写多靶 poly-pharmacology。
</content>
