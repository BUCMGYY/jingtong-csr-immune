# Server analysis package — re-grounded MD on MS-validated quality markers

## Why this run
The MD lead compounds are being changed from quercetin / kaempferol (database-predicted
only; NOT detected by UHPLC-Q-Exactive Orbitrap MS of Jingtong Granules) to **MS-validated
quality markers** (Li Chen et al., Chin J Hosp Pharm 2025;45(16):1840-1850). Of the seven
validated Q-markers, the two that are already in our 43-compound docking matrix AND dock
strongly into the granule-enzyme catalytic pockets are **nodakenin** and **paeoniflorin** —
both bind as well as or better than the old leads.

## New MD leads — existing docking affinities (kcal/mol; ELANE = PDB 5A0C, CTSG = 1CGH)
| Lead (MS Q-marker) | ELANE | CTSG | MPO (qualitative) |
|---|---|---|---|
| Nodakenin (紫花前胡苷)     | -8.03 | -8.48 | -8.59 |
| Paeoniflorin (芍药苷)      | -7.56 | -8.37 | -7.88 |
| (old, to be retired) quercetin   | -6.84 | -8.42 | -7.53 |
| (old, to be retired) kaempferol  | -6.82 | -8.18 | -7.44 |

## RUN: 4 complexes (same scope as the previous quercetin/kaempferol run)
1. Nodakenin – ELANE (5A0C)
2. Nodakenin – CTSG (1CGH)
3. Paeoniflorin – ELANE (5A0C)
4. Paeoniflorin – CTSG (1CGH)

## Starting structures — INCLUDED IN THIS BUNDLE (do not re-dock or rebuild)
The exact validated MD starting complexes are provided:
- `starting_structures/ELANE__nodakenin_out.pdbqt`, `CTSG__nodakenin_out.pdbqt`,
  `ELANE__paeoniflorin_out.pdbqt`, `CTSG__paeoniflorin_out.pdbqt` — AutoDock Vina docked poses,
  multi-model; **use MODEL 1 (rank-1 pose)** of each.
- `receptors/receptor_ELANE_5A0C.pdb`, `receptors/receptor_CTSG_1CGH.pdb` — prepared receptors.
- `ligands/nodakenin.pdbqt`, `ligands/paeoniflorin.pdbqt` — prepared ligands.
- Each `*_conf.txt` / `*_log.txt` in `starting_structures/` holds that pose's docking box and Vina score.
Build each MD system by placing MODEL 1 of the corresponding `*_out.pdbqt` into its receptor.

## Protocol — IDENTICAL to the previous MD run (do not change anything)
- Parameterization: AMBER ff14SB (protein), GAFF2 + AM1-BCC (ligand), built in tleap.
- Solvation: TIP3P truncated-octahedron, 12 Å buffer; neutralize and add 0.15 M NaCl
  (Joung–Cheatham ion parameters).
- Engine: convert AMBER topology to GROMACS 2024.5, run on GPU.
- EM (steepest descent) → NVT 100 ps → NPT 100 ps (heavy-atom position restraint
  1000 kJ mol⁻¹ nm⁻²) → 100 ns unrestrained production. SINGLE trajectory per complex
  (as before; frame-wise SD, not triplicate).
- 2 fs time step / LINCS on H-bonded atoms; PME electrostatics (1.0 nm real-space cutoff);
  V-rescale thermostat 310 K; Parrinello–Rahman barostat 1 bar; save coordinates every 10 ps.
- MM-GBSA: MMPBSA.py, igb = 5, 0.15 M salt, last 50 ns (~250 frames), 25 parallel
  frame-blocks, mean ± SD across frames, NO entropy term; per-residue decomposition over
  binding-site residues. Check convergence by first- vs second-half consistency.

## Results to send back (per complex) — needed to finalize Figure 8 + Results 3.8
1. Backbone RMSD (nm); is it stationary?
2. Ligand RMSD + protein–ligand minimum distance — **did the ligand stay in the catalytic
   pocket?** Report honestly if any dissociated (these two leads are glycosides, bulkier than
   the old aglycone leads; a dissociation is a real, reportable result, not a failure to hide).
3. Protein–ligand hydrogen-bond occupancy (mean per frame).
4. Radius of gyration, SASA — stationary?
5. MM-GBSA ΔG_bind ± SD (kcal/mol); first- vs second-half ΔG.
6. Per-residue decomposition: top favorable residues, especially catalytic His/Ser and the
   S1-pocket residues.
7. One binding-mode render per complex (as in 04_figures previously).

## Optional, only if you also want to strengthen the docking layer
If easy, also dock the remaining MS Q-markers not yet in our matrix — Notoginsenoside R1,
Puerarin, Magnoflorine, Ligustilide, Tetrahydropalmatine — against ELANE/CTSG/MPO with the
same Vina settings, so the docking figure can be fully MS-grounded. Not required for the MD.

---

# PART 2 — FIGURES TO RENDER ON THE SERVER (deliver publication-ready, for download)

The corresponding author wants finished, download-ready figures, not just raw numbers.
Render the two figure assets below to publication standard and return PNG + PDF + the
underlying data CSVs (the CSVs let us re-verify and re-typeset locally if needed).

## House style — MATCH EXACTLY (this is a Wiley / Rapid Commun Mass Spectrom submission)
- Font: Arial throughout. 300 dpi. White background. Vector PDF + PNG. `pdf.fonttype 42`.
- Bold uppercase panel letters A, B, C, … (top-left of each panel).
- Okabe-Ito colour-blind-safe palette. The existing Fig 8 used: energy-component bars
  #2E5E8C / #6FA0C8 / #D98C3F / #9AA7B2; per-residue catalytic residues green #009E73,
  other residues grey #999999.
- **CANONICAL TEMPLATE — reuse our script, do not re-invent the layout:**
  `SERVER_fig8_template.py` is **included in this package**. It is self-contained and its
  docstring lists the EXACT input files and formats it reads (MD_MMGBSA_summary.csv,
  MD_ligand_stability.csv, per-complex rmsd_backbone.xvg / mindist_prot_lig.xvg,
  FINAL_DECOMP_MMGBSA.csv, and four binding-mode PNGs). To reuse it: regenerate those input
  files for the NEW complexes in the SAME format, then in the script swap (1) the four
  complex names from {ELANE,CTSG}×{quercetin,kaempferol} to {ELANE,CTSG}×{nodakenin,paeoniflorin};
  (2) the ZOOM dictionary keys; (3) the per-residue "lead" decomposition file to the strongest
  new complex (e.g. ELANE_nodakenin); and (4) the highlighted catalytic residues to the TRUE
  catalytic His/Ser of ELANE (5A0C) and CTSG (1CGH). Keep panel letters, palette, and titles.

## Figure 8 — MD + MM-GBSA composite (the four new complexes)
Panels (same as the current Fig 8):
- A: MM-GBSA ΔG_bind bars for the 4 complexes (nodakenin-ELANE, nodakenin-CTSG,
  paeoniflorin-ELANE, paeoniflorin-CTSG) with ±SD error bars.
- B: backbone RMSD vs time, one trace per complex.
- C: ligand pocket retention — ligand RMSD and protein–ligand minimum distance; show the
  "stayed in pocket" status **only if true**; if a ligand dissociates, depict it honestly.
- D: MM-GBSA energy components per complex (ΔEvdw, ΔEele, ΔGGB, ΔGSA).
- E: per-residue decomposition for the strongest complex (likely nodakenin-ELANE);
  highlight catalytic His/Ser and the S1-pocket residues in green.
- F–I: the four binding-mode renders (see below).

## Binding-mode renders (panels F–I) — PyMOL, match the previous 04_figures style
For each of the 4 complexes: receptor as cartoon + semi-transparent molecular surface;
ligand as element-coloured sticks; catalytic-triad residues (His/Ser/Asp) as sticks and
labelled; white background; oriented into the catalytic pocket; ray-traced, ≥1600×1600 px.
Save one PNG per complex (same naming convention as before, e.g. `ELANE_nodakenin_fig1_binding_mode.png`).

## Data CSVs to return alongside the figures (exact columns)
1. `MD_MMGBSA_summary.csv`: complex, dG_total, SD, dEvdw, dEele, dGGB, dGSA, dG_firsthalf, dG_secondhalf
2. `MD_ligand_stability.csv`: complex, backbone_rmsd_nm, ligand_rmsd_nm, min_dist_nm, hbond_mean, Rg_nm, SASA_nm2, stayed_in_pocket
3. `MD_per_residue_<complex>.csv` per complex: residue, energy_kcal_per_mol
4. time series for RMSD / Rg / SASA (the .xvg files are fine)

## Deliverables to send back for download
- `Fig8_md_mmgbsa.png` and `.pdf` (publication-ready, house style above)
- the 4 binding-mode PNGs
- the 4 CSV/data files above
- a one-line honesty note per complex: did the ligand stay in the pocket, and the ΔG ± SD

If anything about the house style is ambiguous, follow `fig8_md_mmgbsa.py` exactly rather
than guessing; that script is the single source of truth for the figure design.
