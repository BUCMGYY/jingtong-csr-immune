"""
fig8_md_mmgbsa.py  -  Manuscript Figure 8: 100-ns MD + MM-GBSA of the four lead
flavonoid x neutrophil-granule-serine-protease complexes.

Complexes (flavonoid x protease):
    ELANE_quercetin (LEAD), ELANE_kaempferol, CTSG_quercetin, CTSG_kaempferol.

Honest framing: single 100-ns trajectory per complex (triplicate-pooled production),
computational only. MM-GBSA reported WITHOUT an entropy term, so DeltaG values are
relative engagement energies / a ranking, not absolute affinities.

Reads ONLY (no recomputation, no invented data):
  - MM-GBSA DeltaG summary (all 4):
      O:\\JingTong_CSR_immune\\JingTong_CSR\\03_analysis\\MD_MMGBSA_summary.csv
  - Ligand pocket-stability summary (all 4; values are nm despite "_A" headers):
      O:\\JingTong_CSR_immune\\JingTong_CSR\\03_analysis\\MD_ligand_stability.csv
  - Per-complex GROMACS .xvg trajectories:
      O:\\JingTong_CSR_immune\\JingTong_CSR\\02_md\\<COMPLEX>\\04_analysis\\
        rmsd_backbone.xvg  (time already in ns; RMSD nm)
        mindist_prot_lig.xvg (time ps -> ns; distance nm)
  - Per-residue MM-GBSA decomposition for the lead ELANE_quercetin:
      ...\\ELANE_quercetin\\04_analysis\\FINAL_DECOMP_MMGBSA.csv
  - FOUR pre-rendered PyMOL binding-mode PNGs (embedded as a 2x2 grid in panel F),
    one per complex, each labelled in its complex colour:
      O:\\JingTong_CSR_immune\\JingTong_CSR\\04_figures\\ELANE_quercetin_fig1_binding_mode.png
      O:\\JingTong_CSR_immune\\JingTong_CSR\\04_figures\\ELANE_kaempferol_fig1_binding_mode.png
      O:\\JingTong_CSR_immune\\JingTong_CSR\\04_figures\\CTSG_quercetin_fig1_binding_mode.png
      O:\\JingTong_CSR_immune\\JingTong_CSR\\04_figures\\CTSG_kaempferol_fig1_binding_mode.png

Panels (each in its OWN, fully separated GridSpec cell -- no overlap):
  A  MM-GBSA DeltaG_bind per complex (mean +/- SD).
  B  Backbone RMSD vs time (ns), all 4 overlaid -> structural stability.
  C  Protein-ligand minimum distance vs time, all 4 -> all ligands stayed in pocket.
  D  Grouped MM-GBSA energy-component breakdown (vdW / EEL / polar-solv / nonpolar).
  E  Per-residue MM-GBSA decomposition for the lead (top favourable residues);
     catalytic His41 / Ser173-region highlighted in the green accent.
  F  Binding modes of ALL FOUR complexes (2x2 grid), each PyMOL render undistorted
     (imshow, equal aspect, axis off) with a bold complex label in its panel colour.

House style: Arial, Okabe-Ito colour-blind-safe palette, despined thin axes,
bold uppercase panel letters, 300 dpi PNG + vector PDF (pdf.fonttype 42),
white facecolor, full journal-page width.

Run with EXACTLY:
  O:\\HLJDD_STING_CP_AD_reproduction\\.venv_sc\\Scripts\\python.exe O:\\JingTong_CSR_immune\\scripts\\figs\\fig8_md_mmgbsa.py
"""
import os
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# ----------------------------------------------------------------- house style
plt.rcParams.update({
    "font.family": "Arial",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 300,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
    "font.size": 8,
    # Render ALL mathtext ($\Delta G_{\mathrm{bind}}$, $^{-1}$, subscripts) in
    # Arial. matplotlib's default math fontset is DejaVu Sans, so without a
    # custom mapping every Greek / subscript / superscript / \mathrm{} silently
    # falls back to DejaVu -> a mixed-typeface figure with DejaVu fonts embedded
    # in the PDF. A "custom" fontset mapping each math style to Arial keeps the
    # whole figure single-typeface (variables stay italic per convention).
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.sf": "Arial",
    "mathtext.cal": "Arial",
    "mathtext.tt": "Arial",
})

# --------------------------------------------------------------------- palette
# Okabe-Ito colour-blind-safe. Two ELANE complexes WARM, two CTSG complexes COOL,
# kept identical across panels A/B/C/D and the shared legend.
COL = {
    "ELANE_quercetin":  "#D55E00",   # vermillion  (LEAD)
    "ELANE_kaempferol": "#E69F00",   # orange
    "CTSG_quercetin":   "#0072B2",   # blue
    "CTSG_kaempferol":  "#56B4E9",   # sky blue
}
LABEL = {
    "ELANE_quercetin":  "ELANE–quercetin",
    "ELANE_kaempferol": "ELANE–kaempferol",
    "CTSG_quercetin":   "CTSG–quercetin",
    "CTSG_kaempferol":  "CTSG–kaempferol",
}
SHORT = {
    "ELANE_quercetin":  "EL–Q",
    "ELANE_kaempferol": "EL–K",
    "CTSG_quercetin":   "CG–Q",
    "CTSG_kaempferol":  "CG–K",
}
ORDER = ["ELANE_quercetin", "ELANE_kaempferol", "CTSG_quercetin", "CTSG_kaempferol"]

C_ACCENT = "#009E73"   # green -> catalytic-residue highlight (His41 / Ser173 region)
C_BAR    = "#999999"   # house neutral grey for non-catalytic decomposition bars
C_TEXT   = "#222222"
C_GRID   = "0.88"

# ------------------------------------------------------------------ data paths
ROOT   = r"O:\JingTong_CSR_immune"
ANALY  = os.path.join(ROOT, "JingTong_CSR", "03_analysis")
MD     = os.path.join(ROOT, "JingTong_CSR", "02_md")
MMGBSA_CSV  = os.path.join(ANALY, "MD_MMGBSA_summary.csv")
STABLE_CSV  = os.path.join(ANALY, "MD_ligand_stability.csv")
DECOMP_CSV  = os.path.join(MD, "ELANE_quercetin", "04_analysis", "FINAL_DECOMP_MMGBSA.csv")
FIGDIR      = os.path.join(ROOT, "JingTong_CSR", "04_figures")
# one server-rendered PyMOL binding-mode PNG per complex (2x2 grid in panel F)
BIND_PNG = {
    "ELANE_quercetin":  os.path.join(FIGDIR, "ELANE_quercetin_fig1_binding_mode.png"),
    "ELANE_kaempferol": os.path.join(FIGDIR, "ELANE_kaempferol_fig1_binding_mode.png"),
    "CTSG_quercetin":   os.path.join(FIGDIR, "CTSG_quercetin_fig1_binding_mode.png"),
    "CTSG_kaempferol":  os.path.join(FIGDIR, "CTSG_kaempferol_fig1_binding_mode.png"),
}
OUT_DIR = os.path.join(ROOT, "results", "figures")
OUT_PNG = os.path.join(OUT_DIR, "Fig8_md_mmgbsa.png")
OUT_PDF = os.path.join(OUT_DIR, "Fig8_md_mmgbsa.pdf")


# ------------------------------------------------------------------- xvg reader
def read_xvg(path):
    """Return (col0, col1) as float arrays, skipping @/# header lines."""
    t, v = [], []
    with open(path, "r") as fh:
        for line in fh:
            s = line.strip()
            if not s or s[0] in "@#":
                continue
            parts = s.split()
            try:
                t.append(float(parts[0]))
                v.append(float(parts[1]))
            except (ValueError, IndexError):
                continue
    return np.asarray(t), np.asarray(v)


def smooth(y, win=51):
    """Light rolling-mean for legibility (raw line drawn faint underneath)."""
    if win < 3 or y.size < win:
        return y
    k = np.ones(win) / win
    return np.convolve(y, k, mode="same")


def panel_letter(ax, letter, dx=-0.16, dy=1.10):
    """Bold uppercase panel letter, placed in axes coords clear of the data.
    Stashes the Text artist on the axes (``_panel_letter_artist``) so the binding
    row can MEASURE letter "D"'s figure-x and align letter "F" to it."""
    t = ax.text(dx, dy, letter, transform=ax.transAxes,
                fontsize=12.5, fontweight="bold", va="top", ha="left", color="black")
    ax._panel_letter_artist = t
    return t


def normalize_render(path, out_side=1600, content_thr=240, zoom=1.0):
    """Normalize a PyMOL binding-mode PNG so the VISIBLE MOLECULE (the content the
    reader actually compares) is placed IDENTICALLY across F/G/H/I.

    Earlier this cropped a square window centred on the tan pocket. That kept the
    pocket scale uniform but left each crop a DIFFERENT, ASYMMETRIC amount of white
    margin (e.g. one render had 0.106 of blank space on its left, another 0.000),
    so the visible molecules looked indented by different amounts and the leftmost
    one no longer lined up with panel D's left spine. The author compares the
    VISIBLE CONTENT, not the invisible image box -- so we normalize on content:

      1. find the tight bounding box of all non-white (scene) pixels,
      2. crop the source to exactly that content bbox,
      3. scale the content so its WIDTH fills the whole ``out_side`` square
         (aspect preserved -- every render here is wider than tall, w/h 1.05-1.30,
         so width is the binding constraint and the molecule stays inside),
      4. centre it vertically and white-pad top/bottom to a square.

    Consequences that make the row provably aligned:
      * content LEFT margin == 0 and content RIGHT margin == 0 for EVERY panel, so
        the visible molecule of the leftmost panel (F) starts exactly at its image
        box's left edge -> which equals the GridSpec left (0.085) == panel D's left
        spine (requirement 1), and the four molecules span their boxes identically
        so, with evenly distributed boxes, the visible content is evenly
        distributed too (requirement 2);
      * the molecules share one apparent horizontal scale and one vertical centre
        line (a single baseline).
    Returns an (out_side x out_side x 3) uint8 array.
    """
    im = Image.open(path).convert("RGB")
    a = np.asarray(im)
    H, W = a.shape[:2]

    # tight bounding box of the visible (non-white) scene content
    nonwhite = a.min(axis=2) < content_thr
    if not nonwhite.any():                          # fully blank -> return as-is
        out = Image.fromarray(a).resize((out_side, out_side), Image.LANCZOS)
        return np.asarray(out)
    cols = np.where(nonwhite.any(axis=0))[0]
    rows = np.where(nonwhite.any(axis=1))[0]
    x0, x1 = int(cols.min()), int(cols.max())
    y0, y1 = int(rows.min()), int(rows.max())
    content = a[y0:y1 + 1, x0:x1 + 1]               # crop to exact content bbox
    ch, cw = content.shape[:2]

    # scale content so its WIDTH fills out_side * zoom (zoom>1 enlarges the visible
    # molecule; overflow is centre-cropped below, so the content still fills the box
    # edge-to-edge -> left margin stays 0 and the box alignment/distribution is
    # unchanged; only the molecule itself appears `zoom`x larger).
    new_w = max(1, int(round(out_side * zoom)))
    new_h = max(1, int(round(ch * new_w / float(cw))))
    scaled = np.asarray(
        Image.fromarray(content).resize((new_w, new_h), Image.LANCZOS))

    # centre the scaled content on an out_side white square, cropping any overflow
    canvas = np.full((out_side, out_side, 3), 255, dtype=np.uint8)
    dy = (out_side - new_h) // 2
    dx = (out_side - new_w) // 2
    sy0, sx0 = max(0, -dy), max(0, -dx)
    dy0, dx0 = max(0, dy), max(0, dx)
    h = min(new_h - sy0, out_side - dy0)
    w = min(new_w - sx0, out_side - dx0)
    canvas[dy0:dy0 + h, dx0:dx0 + w] = scaled[sy0:sy0 + h, sx0:sx0 + w]
    return canvas


# =============================================================================
def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    # ---- load summary tables -------------------------------------------------
    mg = pd.read_csv(MMGBSA_CSV).set_index("Complex")
    st = pd.read_csv(STABLE_CSV).set_index("Complex")

    # ---- load trajectories (backbone RMSD ns/nm ; min P-L distance ps->ns/nm)-
    rmsd_bb, mindist = {}, {}
    last50_bb = {}
    for c in ORDER:
        ad = os.path.join(MD, c, "04_analysis")
        t_r, v_r = read_xvg(os.path.join(ad, "rmsd_backbone.xvg"))   # t already ns
        rmsd_bb[c] = (t_r, v_r)
        last50_bb[c] = float(np.mean(v_r[t_r >= 50.0]))              # last-50 ns mean
        t_m, v_m = read_xvg(os.path.join(ad, "mindist_prot_lig.xvg"))
        mindist[c] = (t_m / 1000.0, v_m)                            # ps -> ns

    x = np.arange(len(ORDER))

    # =========================================================================
    #  LAYOUT  (reworked: panel F now holds ALL FOUR binding modes)
    #  Full journal-page width (7.2 in). Four data rows + one image row, each
    #  element owning its own physical band so nothing overlaps / squashes.
    #    Row 0 : shared 4-complex legend (its own axis-backed band)
    #    Row 1 : A | B | C            (3 equal columns -> data panels)
    #    Row 2 : D | E                (components ~41% / per-residue ~59%)
    #    Row 3 : F section title strip ("Binding modes ...")  [thin]
    #    Row 4 : F = 2x2 grid of the four PyMOL binding-mode renders, each
    #            undistorted (imshow equal aspect, axis off) + bold colour label.
    #  The four 4:3 renders need real room, so the image block gets a tall row
    #  and the figure grows to 10.6 in; the 2x2 grid keeps each render large
    #  and legible at full-page width.
    # =========================================================================
    FIG_W, FIG_H = 7.2, 7.8
    fig = plt.figure(figsize=(FIG_W, FIG_H))

    # Two DATA rows via a GridSpec (A|B|C, then D|E) occupy the UPPER part of the
    # page; the shared 4-complex legend sits just above row 1. The four binding-
    # mode panels (F,G,H,I) are placed below as explicit, equal-size SQUARE axes
    # in one horizontal row, spanning the SAME left/right margins as the data
    # panels. A generous vertical gap separates the D/E data row from the binding
    # row so panel E's x-label and panel D's legend never touch the F/G/H/I row.
    outer = gridspec.GridSpec(
        2, 1, figure=fig,
        height_ratios=[1.0, 1.0],
        hspace=0.40,
        left=0.085, right=0.975, top=0.875, bottom=0.388,
    )

    gs_top = outer[0].subgridspec(1, 3, wspace=0.52)
    axA = fig.add_subplot(gs_top[0, 0])
    axB = fig.add_subplot(gs_top[0, 1])
    axC = fig.add_subplot(gs_top[0, 2])

    gs_mid = outer[1].subgridspec(1, 2, width_ratios=[1.0, 1.42], wspace=0.42)
    axD = fig.add_subplot(gs_mid[0, 0])
    axE = fig.add_subplot(gs_mid[0, 1])

    # Four binding-mode panels F,G,H,I: explicit equal SQUARE boxes in one
    # horizontal row, RIGHT edge pinned to R (== panel E's right spine) and the
    # whole row shifted LEFT so the leftmost panel's LETTER "F" lands at the SAME
    # figure-x as panel-letter "D" (requirement 1 -- a clean A/D/F left-letter
    # column). The four images move left with the row. Because the right edge is
    # fixed at R, shifting the left edge changes the panel width PW (and thus the
    # square panel height PH), so the inter-row vertical gap must be re-equalized
    # too -- both Lb and BY are SOLVED BY MEASUREMENT below (not eyeballed), after
    # the data panels A-E are fully drawn. Constants only here:
    R, GAP = 0.975, 0.018
    LETTER_DX = -0.02            # letter-F anchor in axF[0].transAxes x (its left edge)
    # axF / PW / PH / Lb / BY are computed and the axes created AFTER A-E are drawn
    # (see "BINDING-ROW PLACEMENT" block just before the F/G/H/I loop).

    # =====================================================================  A
    # MM-GBSA DeltaG_bind (mean +/- SD) bars.
    dG  = np.array([mg.loc[c, "deltaG_GB"] for c in ORDER])
    dGsd = np.array([mg.loc[c, "deltaG_SD"] for c in ORDER])
    bar_cols = [COL[c] for c in ORDER]

    axA.bar(x, dG, width=0.70, color=bar_cols, edgecolor="white",
            linewidth=0.6, zorder=3)
    axA.errorbar(x, dG, yerr=dGsd, fmt="none", ecolor="0.25", elinewidth=0.9,
                 capsize=3, capthick=0.9, zorder=4)
    # value labels above the error-bar caps (clear of bars/whiskers)
    for xi, (g, sd, c) in enumerate(zip(dG, dGsd, ORDER)):
        axA.text(xi, g - sd - 0.8, f"{g:.1f}", ha="center", va="top",
                 fontsize=7.0, color=COL[c], fontweight="bold")
    axA.axhline(0, color="0.5", lw=0.8, zorder=2)
    axA.set_ylabel(r"$\Delta G_{\mathrm{bind}}$ (kcal mol$^{-1}$)", fontsize=9)
    axA.set_xticks(x)
    axA.set_xticklabels([SHORT[c] for c in ORDER], fontsize=7.5)
    axA.set_ylim(-42, 4)
    axA.tick_params(axis="both", labelsize=7.5, length=3, width=0.8)
    axA.set_title("MM-GBSA binding free energy", fontsize=9, pad=7, color=C_TEXT)
    panel_letter(axA, "A")

    # =====================================================================  B
    # Backbone RMSD vs time, all 4 overlaid.
    for c in ORDER:
        t, v = rmsd_bb[c]
        axB.plot(t, v, color=COL[c], lw=0.35, alpha=0.30, zorder=2)
        axB.plot(t, smooth(v, 75), color=COL[c], lw=1.3, zorder=3)
    axB.set_xlim(0, 100)
    axB.set_ylim(0, 0.22)
    axB.set_xlabel("Time (ns)", fontsize=8.5)
    axB.set_ylabel("Backbone RMSD (nm)", fontsize=8.5)
    axB.tick_params(axis="both", labelsize=7.5, length=3, width=0.8)
    axB.grid(axis="y", color=C_GRID, lw=0.5, zorder=0)
    axB.set_axisbelow(True)
    axB.set_title("Backbone stability", fontsize=9, pad=7, color=C_TEXT)
    panel_letter(axB, "B")

    # =====================================================================  C
    # Protein-ligand minimum distance vs time, all 4 -> stayed in pocket.
    for c in ORDER:
        t, v = mindist[c]
        axC.plot(t, v, color=COL[c], lw=0.35, alpha=0.28, zorder=2)
        axC.plot(t, smooth(v, 75), color=COL[c], lw=1.3, zorder=3)
    axC.set_xlim(0, 100)
    axC.set_ylim(0, 0.55)
    axC.set_xlabel("Time (ns)", fontsize=8.5)
    axC.set_ylabel("Protein–ligand min. distance (nm)", fontsize=8.5)
    axC.tick_params(axis="both", labelsize=7.5, length=3, width=0.8)
    axC.grid(axis="y", color=C_GRID, lw=0.5, zorder=0)
    axC.set_axisbelow(True)
    axC.set_title("Ligand pocket retention", fontsize=9, pad=7, color=C_TEXT)
    axC.text(0.5, 0.95,
             "all 4 ligands stayed in the\ncatalytic pocket (100 ns)",
             transform=axC.transAxes, ha="center", va="top", fontsize=6.8,
             color=C_ACCENT, fontweight="bold")
    panel_letter(axC, "C")

    # =====================================================================  D
    # Grouped MM-GBSA energy-component breakdown (its OWN full subplot now).
    comps = [("deltaE_VDW",     "vdW",        "#2E5E8C"),
             ("deltaE_EEL",     "EEL",        "#6FA0C8"),
             ("deltaG_GBsolv",  "polar solv", "#D98C3F"),
             ("deltaG_nonpolar","nonpolar",   "#9AA7B2")]
    cw = 0.20
    for ci, (col_name, _, ccol) in enumerate(comps):
        vals = np.array([mg.loc[c, col_name] for c in ORDER])
        sds  = np.array([mg.loc[c, col_name + "_SD"] for c in ORDER])
        axD.bar(x + (ci - 1.5) * cw, vals, width=cw, color=ccol,
                edgecolor="white", linewidth=0.3, zorder=3,
                yerr=sds, error_kw=dict(elinewidth=0.6, ecolor="0.4", capsize=0))
    axD.axhline(0, color="0.5", lw=0.8, zorder=2)
    axD.set_xticks(x)
    axD.set_xticklabels([SHORT[c] for c in ORDER], fontsize=7.5)
    axD.tick_params(axis="both", labelsize=7.5, length=3, width=0.8)
    axD.set_ylabel(r"Energy (kcal mol$^{-1}$)", fontsize=8.5)
    axD.set_title("MM-GBSA energy components", fontsize=9, pad=7, color=C_TEXT)
    axD.grid(axis="y", color=C_GRID, lw=0.5, zorder=0)
    axD.set_axisbelow(True)
    comp_handles = [Patch(fc=c, ec="white", label=lab) for (_, lab, c) in comps]
    legD = axD.legend(handles=comp_handles, loc="lower center", ncol=2, frameon=False,
               fontsize=6.6, handlelength=1.1, handletextpad=0.4,
               columnspacing=1.1, labelspacing=0.35)
    panel_letter(axD, "D")

    # =====================================================================  E
    # Per-residue MM-GBSA decomposition for the LEAD ELANE-quercetin.
    dec = pd.read_csv(DECOMP_CSV)
    dec["resname"] = dec["residue"].str.extract(r"([A-Z]+)")
    dec["resnum"]  = dec["residue"].str.extract(r"(\d+)").astype(int)
    # exclude the ligand row itself (QUE 219) and keep favourable protein residues
    prot = dec[dec["resname"] != "QUE"].copy()
    top = prot.nsmallest(10, "total_mean").iloc[::-1]      # most favourable at top

    # catalytic-triad residues of the serine protease to highlight (His41, Ser173 region)
    CATALYTIC = {("HIE", 41), ("SER", 173)}

    def disp_name(rn, num):
        pretty = {"HIE": "His", "HID": "His", "HIP": "His", "CYX": "Cys"}
        three = pretty.get(rn, rn.capitalize())
        return f"{three}{num}"

    ypos = np.arange(len(top))
    vals = top["total_mean"].values
    sds  = top["total_sd"].values
    cols, labels = [], []
    for _, r in top.iterrows():
        key = (r["resname"], int(r["resnum"]))
        cols.append(C_ACCENT if key in CATALYTIC else C_BAR)
        labels.append(disp_name(r["resname"], int(r["resnum"])))

    axE.barh(ypos, vals, color=cols, edgecolor="white", linewidth=0.5,
             height=0.66, zorder=3,
             xerr=sds, error_kw=dict(elinewidth=0.7, ecolor="0.35", capsize=2))
    for yi, vv in zip(ypos, vals):
        axE.text(vv - 0.05, yi, f"{vv:.2f}", ha="right", va="center",
                 fontsize=6.3, color="white", fontweight="bold")
    axE.set_yticks(ypos)
    axE.set_yticklabels(labels, fontsize=7.5)
    axE.set_ylim(-0.7, len(top) - 0.3)
    axE.set_xlim(min(vals) - 0.95, 0.25)
    axE.axvline(0, color="0.5", lw=0.8, zorder=2)
    axE.set_xlabel(r"Per-residue $\Delta G$ (kcal mol$^{-1}$)", fontsize=8.5)
    axE.tick_params(axis="both", labelsize=7.5, length=3, width=0.8)
    axE.set_title("Per-residue decomposition · lead ELANE–quercetin",
                  fontsize=9, pad=7, color=C_TEXT, loc="center")
    axE.grid(axis="x", color=C_GRID, lw=0.5, zorder=0)
    axE.set_axisbelow(True)
    dleg = [Patch(fc=C_ACCENT, ec="white", label="catalytic-triad residue"),
            Patch(fc=C_BAR, ec="white", label="other pocket residue")]
    legE = axE.legend(handles=dleg, loc="lower left", frameon=False, fontsize=6.6,
               handlelength=1.0, handletextpad=0.4, bbox_to_anchor=(0.02, 0.02))
    panel_letter(axE, "E", dx=-0.135)

    # ==========================================================  BINDING-ROW PLACEMENT
    # Solve the binding-row geometry from MEASURED artist positions so the two
    # author requirements are GUARANTEED, not eyeballed:
    #   (Lb) the leftmost binding panel's LETTER "F" sits at the SAME figure-x as
    #        panel-letter "D" (clean A/D/F left-letter column);
    #   (BY) the inter-row vertical gap (D/E <-> binding) equals the (A/B/C <-> D/E)
    #        gap, re-equalized for the new (wider) panel height.
    # The data panels A-E are fully drawn at this point, so their letters / labels
    # have stable rendered bounding boxes to measure against.
    BIND_TITLE_FS = 9.0          # complex-title fontsize (was 7.6) -> matches A-E titles
    fig.canvas.draw()
    _rnd = fig.canvas.get_renderer()
    _inv = fig.transFigure.inverted()

    def _fb(artist):
        bb = artist.get_window_extent(renderer=_rnd)
        (x0, y0) = _inv.transform((bb.x0, bb.y0))
        (x1, y1) = _inv.transform((bb.x1, bb.y1))
        return x0, y0, x1, y1

    # --- target x = letter "D" left edge -------------------------------------
    D_letter_x0 = _fb(axD._panel_letter_artist)[0]

    # --- solve Lb so letter F (anchored at Lb + LETTER_DX*PW) == D_letter_x0 ---
    #   PW = (R - Lb - 3*GAP)/4  ->  Lb + LETTER_DX*(R - Lb - 3*GAP)/4 = D_letter_x0
    _k = LETTER_DX / 4.0
    Lb = (D_letter_x0 - _k * (R - 3 * GAP)) / (1.0 + _k)
    PW = (R - Lb - 3 * GAP) / 4.0
    PH = PW * (FIG_W / FIG_H)                 # square box in figure fraction

    # --- measure the UPPER gap (A/B/C bottom <-> D/E top) and the D/E bottom ---
    def _y0(a): return _fb(a)[1]
    def _y1(a): return _fb(a)[3]

    _abc_low = []
    for axx in (axA, axB, axC):
        lab = axx.xaxis.get_label()
        if lab.get_text():
            _abc_low.append(_y0(lab))
        for tl in axx.get_xticklabels():
            if tl.get_text():
                _abc_low.append(_y0(tl))
    abc_bottom = min(_abc_low)
    de_top = max(_y1(axD.title), _y1(axE.title))
    gap_upper = abc_bottom - de_top

    _de_low = [_y0(axE.xaxis.get_label()), _y0(axD.xaxis.get_label()), _y0(legD)]
    for axx in (axD, axE):
        for tl in axx.get_xticklabels():
            if tl.get_text():
                _de_low.append(_y0(tl))
    de_bottom = min(_de_low)

    # --- solve BY so gap_lower == gap_upper ----------------------------------
    # The binding-row top (highest of letters/titles, at axes-y 1.05 + glyph height)
    # is BY + PH*1.05 + h_text. h_text is ~constant; measure it with ONE provisional
    # placement, then correct BY exactly (BY->fghi_top is a 1:1 translation).
    h_text = (12.5 / 72.0) / FIG_H            # 12.5pt letter cap height in fig-fraction (est.)
    BY = de_bottom - gap_upper - PH * 1.05 - h_text
    axF = [fig.add_axes([Lb + i * (PW + GAP), BY, PW, PH]) for i in range(4)]

    # ================================================================  F G H I
    # Binding modes of all four complexes in a single horizontal row (1x4), each
    # its OWN panel lettered F, G, H, I (in sequence). Each PyMOL render embedded
    # undistorted (equal aspect, axis off) with a bold colour-coded complex label.
    bind_order = ["ELANE_quercetin", "ELANE_kaempferol", "CTSG_quercetin", "CTSG_kaempferol"]
    bind_letters = ["F", "G", "H", "I"]
    # F (ELANE-quercetin) and H (CTSG-quercetin) render with a smaller pocket than
    # G/I, so enlarge their visible molecule by 10% (box position/size & alignment
    # unchanged; the extra is centre-cropped).
    ZOOM = {"ELANE_quercetin": 1.10, "CTSG_quercetin": 1.10}
    bind_titles, bind_letter_txt, bind_imgs = [], [], []
    for i, key in enumerate(bind_order):
        ax = axF[i]
        path = BIND_PNG[key]
        if os.path.exists(path):
            img = normalize_render(path, zoom=ZOOM.get(key, 1.0))  # F/H pockets +10%
            ax.imshow(img, aspect="equal")          # square img fills the square box exactly
            bind_imgs.append((ax, img))             # kept for visible-content measurement
        else:
            ax.text(0.5, 0.5, "render not\navailable",
                    transform=ax.transAxes, ha="center", va="center",
                    fontsize=8, color="0.5")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        # panel letter (F/G/H/I) at the top-left, in the headroom above the image;
        # placed in FIGURE coords at the panel's own left edge so every letter
        # (including I) renders fully and none collide with a neighbour's title.
        # complex title TIGHT above the image (matching the spacing of panels A-E);
        # the panel letter sits just above-left of the title.
        # letter and title share ONE baseline so "F" is level (平齐) with its title
        # "ELANE–quercetin" (and likewise G/H/I), matching the A–E letter+title line.
        t_title = ax.text(0.5, 1.05, LABEL[key], transform=ax.transAxes,
                ha="center", va="baseline", fontsize=BIND_TITLE_FS, fontweight="bold",
                color=COL[key])                     # complex title (no "(lead)" tag)
        t_letter = ax.text(LETTER_DX, 1.05, bind_letters[i], transform=ax.transAxes,
                ha="left", va="baseline", fontsize=12.5, fontweight="bold",
                color="black")
        bind_titles.append(t_title)
        bind_letter_txt.append(t_letter)

    # -------------------------------------------- EXACT BY correction (req 3)
    # h_text above was an estimate; now MEASURE the real binding-row top (highest
    # of the F/G/H/I letters + complex titles) and shift the whole row vertically
    # by the residual so gap_lower == gap_upper exactly (BY -> fghi_top is a 1:1
    # translation, so a single measured correction is exact). The letters/titles
    # are in axes coords, so they move WITH their axes when we re-set positions.
    fig.canvas.draw()
    _rnd = fig.canvas.get_renderer()
    _inv = fig.transFigure.inverted()
    def _y1m(a):
        bb = a.get_window_extent(renderer=_rnd)
        return _inv.transform((bb.x1, bb.y1))[1]
    fghi_top = max([_y1m(t) for t in bind_letter_txt] + [_y1m(t) for t in bind_titles])
    gap_lower_now = de_bottom - fghi_top
    # want gap_lower == gap_upper; raising BY lowers gap_lower 1:1
    dBY = gap_lower_now - gap_upper
    if abs(dBY) > 1e-4:
        BY = BY + dBY
        for ax in axF:
            p = ax.get_position()
            ax.set_position([p.x0, BY, p.width, p.height])

    # ----------------------------------------------- shared complex legend
    # Just above the top data row (small gap), centred over the content block.
    leg_handles = [Line2D([0], [0], color=COL[c], lw=2.6, label=LABEL[c])
                   for c in ORDER]
    shared_leg = fig.legend(handles=leg_handles, loc="upper center", ncol=4, frameon=False,
               fontsize=8, handlelength=1.7, handletextpad=0.5,
               columnspacing=1.9, bbox_to_anchor=(0.53, 0.955))

    # ----------------------------------------------- alignment measurement (opt)
    # Render once and MEASURE the three author-required alignments directly off the
    # drawn artists, in FIGURE-FRACTION coords (the same coordinate system the
    # add_axes / GridSpec positions live in). Gated by env FIG8_MEASURE so normal
    # runs are unaffected. The verdicts here are what guarantee the figure -- we do
    # not eyeball. (1) F visible-content left == panel D left spine; (2) the three
    # gaps between adjacent F/G/H/I visible content are equal; (3) the A/B/C<->D/E
    # rendered-content gap equals the D/E<->F/G/H/I rendered-content gap.
    if os.environ.get("FIG8_MEASURE"):
        fig.canvas.draw()
        rnd = fig.canvas.get_renderer()
        inv = fig.transFigure.inverted()

        def fb(artist):
            """figure-fraction (x0,y0,x1,y1) bbox of any drawn artist."""
            bb = artist.get_window_extent(renderer=rnd)
            (x0, y0) = inv.transform((bb.x0, bb.y0))
            (x1, y1) = inv.transform((bb.x1, bb.y1))
            return x0, y0, x1, y1

        def x0_of(a): return fb(a)[0]
        def y0_of(a): return fb(a)[1]
        def x1_of(a): return fb(a)[2]
        def y1_of(a): return fb(a)[3]

        def content_x_fig(ax, img):
            """(left,right) figure-fraction x of the VISIBLE (non-white) content of
            an imshow'd array, mapped through the axes' data->figure transform."""
            nonwhite = img.min(axis=2) < 240
            cols = np.where(nonwhite.any(axis=0))[0]
            cx0, cx1 = float(cols.min()), float(cols.max()) + 1.0  # px edges in data
            # imshow with default extent: data x runs -0.5 .. W-0.5
            p_left = ax.transData.transform((cx0 - 0.5, 0))
            p_right = ax.transData.transform((cx1 - 0.5, 0))
            return inv.transform(p_left)[0], inv.transform(p_right)[0]

        # ============ REQUIREMENT 1 : letter "F" x  ==  letter "D" x ============
        # The author wants the panel LETTERS aligned (a clean A/D/F left column),
        # NOT the axes spines. Measure the two Text artists' left edges (x0).
        D_letter_x = x0_of(axD._panel_letter_artist)         # letter "D" left edge
        F_letter_x = x0_of(bind_letter_txt[0])               # letter "F" left edge
        A_letter_x = x0_of(axA._panel_letter_artist)         # letter "A" (for reference)
        F_ax, F_img = bind_imgs[0]
        F_box_left = F_ax.get_position().x0                  # F image-box left
        F_content_left, _ = content_x_fig(F_ax, F_img)
        print("\n==============  ALIGNMENT MEASUREMENT (figure-fraction)  ==============")
        print("[REQ 1  panel-letter 'F' x  ==  panel-letter 'D' x]")
        print(f"  letter A x = {A_letter_x:.4f}  (reference, top of column)")
        print(f"  letter D x = {D_letter_x:.4f}")
        print(f"  letter F x = {F_letter_x:.4f}")
        print(f"  (F image-box left = {F_box_left:.4f}; F content left = {F_content_left:.4f})")
        d1 = F_letter_x - D_letter_x
        print(f"  --> delta(F_letter - D_letter) = {d1:+.4f}   "
              f"{'PASS' if abs(d1) <= 0.003 else 'FAIL'}")

        # ============ REQUIREMENT 2 : equal F|G|H|I content gaps ===============
        edges = []   # (left, right) visible-content x of each binding panel
        for ax, img in bind_imgs:
            edges.append(content_x_fig(ax, img))
        gaps_h = [edges[i + 1][0] - edges[i][1] for i in range(len(edges) - 1)]
        box_gaps = []
        for i in range(len(bind_imgs) - 1):
            box_gaps.append(bind_imgs[i + 1][0].get_position().x0
                            - bind_imgs[i][0].get_position().x1)
        print("[REQ 2  even horizontal distribution of F|G|H|I visible content]")
        for i, (l, r) in enumerate(edges):
            print(f"   {bind_letters[i]}: content x [{l:.4f}, {r:.4f}]  "
                  f"box x [{bind_imgs[i][0].get_position().x0:.4f}, "
                  f"{bind_imgs[i][0].get_position().x1:.4f}]")
        print(f"  content gaps F|G, G|H, H|I = "
              f"{gaps_h[0]:.4f}, {gaps_h[1]:.4f}, {gaps_h[2]:.4f}  "
              f"(spread {max(gaps_h) - min(gaps_h):.4f})")
        print(f"  box     gaps F|G, G|H, H|I = "
              f"{box_gaps[0]:.4f}, {box_gaps[1]:.4f}, {box_gaps[2]:.4f}  "
              f"(spread {max(box_gaps) - min(box_gaps):.4f})")
        print(f"  span: F content-left {edges[0][0]:.4f} -> I content-right "
              f"{edges[-1][1]:.4f}  (E right spine = {axE.get_position().x1:.4f})")
        d2 = max(gaps_h) - min(gaps_h)
        print(f"  --> content-gap spread = {d2:.4f}   "
              f"{'PASS' if d2 <= 0.004 else 'FAIL'}")

        # ============ REQUIREMENT 3 : equal inter-row vertical gaps =============
        # Rendered-content extents of each block: lowest drawn element of the upper
        # block -> highest drawn element of the lower block.
        # ABC block bottom = lowest of A/B/C xlabels + xtick labels.
        abc_low = {}
        for nm, axx in (("A", axA), ("B", axB), ("C", axC)):
            lab = axx.xaxis.get_label()
            if lab.get_text():
                abc_low[f"{nm}_xlabel"] = y0_of(lab)
            for k, tl in enumerate(axx.get_xticklabels()):
                if tl.get_text():
                    abc_low[f"{nm}_xtick{k}"] = y0_of(tl)
        abc_bottom = min(abc_low.values()); abc_bottom_src = min(abc_low, key=abc_low.get)

        # DE block top = highest of D/E titles ; DE block bottom = lowest drawn elt.
        de_hi = {"D_title": y1_of(axD.title), "E_title": y1_of(axE.title)}
        de_top = max(de_hi.values()); de_top_src = max(de_hi, key=de_hi.get)
        de_low = {}
        de_low["E_xlabel"] = y0_of(axE.xaxis.get_label())
        de_low["D_xlabel"] = y0_of(axD.xaxis.get_label())
        de_low["D_legend"] = y0_of(legD)
        for nm, axx in (("D", axD), ("E", axE)):
            for k, tl in enumerate(axx.get_xticklabels()):
                if tl.get_text():
                    de_low[f"{nm}_xtick{k}"] = y0_of(tl)
        de_bottom = min(de_low.values()); de_bottom_src = min(de_low, key=de_low.get)

        # FGHI block top = highest of F/G/H/I letters + complex titles.
        fghi_hi = {}
        for i, t in enumerate(bind_letter_txt):
            fghi_hi[f"letter_{bind_letters[i]}"] = y1_of(t)
        for i, t in enumerate(bind_titles):
            fghi_hi[f"title_{bind_letters[i]}"] = y1_of(t)
        fghi_top = max(fghi_hi.values()); fghi_top_src = max(fghi_hi, key=fghi_hi.get)

        gap_upper = abc_bottom - de_top      # A/B/C  <->  D/E
        gap_lower = de_bottom - fghi_top     # D/E    <->  F/G/H/I
        print("[REQ 3  inter-row vertical gaps equal]")
        print(f"  ABC block bottom = {abc_bottom:.4f}  ({abc_bottom_src})")
        print(f"  DE  block top    = {de_top:.4f}  ({de_top_src})")
        print(f"    --> GAP_upper (ABC<->DE) = {gap_upper:+.4f}")
        print(f"  DE  block bottom = {de_bottom:.4f}  ({de_bottom_src})")
        print(f"  FGHI block top   = {fghi_top:.4f}  ({fghi_top_src})")
        print(f"    --> GAP_lower (DE<->FGHI) = {gap_lower:+.4f}")
        d3 = gap_lower - gap_upper
        print(f"  --> delta(GAP_lower - GAP_upper) = {d3:+.4f}   "
              f"{'PASS' if abs(d3) <= 0.005 else 'FAIL'}")
        print("======================================================================\n")

    # ---------------------------------------------------------------- save out
    fig.savefig(OUT_PNG, bbox_inches="tight", facecolor="white", dpi=300)
    fig.savefig(OUT_PDF, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    # ------------------------------------------------- verification echo block
    print("Saved:", OUT_PNG)
    print("Saved:", OUT_PDF)
    print("\n[A] MM-GBSA DeltaG_bind (kcal/mol, mean +/- SD):")
    for c in ORDER:
        print(f"    {LABEL[c]:18s} {mg.loc[c,'deltaG_GB']:7.2f} +/- "
              f"{mg.loc[c,'deltaG_SD']:.2f}")
    print("\n[B] Backbone RMSD last-50ns mean (nm):")
    for c in ORDER:
        print(f"    {LABEL[c]:18s} {last50_bb[c]:.3f}")
    print("\n[C] Pocket retention / min P-L distance (nm):")
    for c in ORDER:
        print(f"    {LABEL[c]:18s} stayed={st.loc[c,'Stayed_in_Pocket']}  "
              f"mean_mindist={st.loc[c,'Mean_MinDist_A']:.2f}  "
              f"lig_RMSD={st.loc[c,'Mean_Ligand_RMSD_A']:.2f}")
    print("\n[E] Lead per-residue top favourable (kcal/mol):")
    for _, r in top.iloc[::-1].iterrows():
        print(f"    {r['residue']:9s} {r['total_mean']:7.2f}")
    print("\n[F] binding-mode PNGs embedded (2x2 grid):")
    for c in ORDER:
        print(f"    {LABEL[c]:18s} {'OK' if os.path.exists(BIND_PNG[c]) else 'MISSING'}"
              f"  ({BIND_PNG[c]})")


if __name__ == "__main__":
    main()
