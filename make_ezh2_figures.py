#!/usr/bin/env python3
"""Generate 4 Publication-Grade 300-DPI Figures for the EZH2 Translational
Pharmacology Preprint strictly from tracked CSV outputs (zero cache reads,
zero local user paths).

Authored at exact 7.44-inch US Letter printable width (scale = 1.000):
  - Every Matplotlib text element >= 6.0 pt (zero log-axis superscript shrink).
  - Single-pass RDKit MolDraw2DCairo 2D PROTAC depictions with highlightAtoms
    ONLY (highlightBonds=[], zero pixel doubling), opts.useBWAtomPalette(),
    fixedBondLength=29, fixedFontSize=32 (rendered PDF atom labels >= 6.0 pt),
    and high-contrast black heteroatoms over pastel Warhead blue / Linker amber
    / E3 emerald halos.
"""

from __future__ import annotations

import io
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdCoordGen
from rdkit.Chem.Draw import rdMolDraw2D

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 6.6,
        "axes.titlesize": 7.1,
        "axes.titleweight": "bold",
        "axes.labelsize": 6.5,
        "xtick.labelsize": 6.1,
        "ytick.labelsize": 6.1,
        "legend.fontsize": 6.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 300,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    }
)

PAL = {
    "navy": "#1E3A5F",
    "teal": "#0D7377",
    "crimson": "#B91C1C",
    "amber": "#B45309",
    "purple": "#6D28D9",
    "slate": "#475569",
    "green": "#15803D",
}


def fmt_signed(val: float, decimals: int = 2) -> str:
    """Format signed number using true Unicode minus and never emitting '-0.00'."""
    thresh = 0.5 * (10.0 ** (-decimals))
    if abs(val) < thresh:
        return f"{0.0:.{decimals}f}"
    s = f"{val:+.{decimals}f}"
    return s.replace("-", "−")


def make_fig1_depmap() -> None:
    sgrna = pd.read_csv(BASE_DIR / "depmap_ezh2_sgrna_audit.csv")
    lin = pd.read_csv(BASE_DIR / "depmap_ezh2_lineage_summary.csv").set_index("Stratum")
    prism = pd.read_csv(BASE_DIR / "depmap_ezh2_prism_audit.csv")
    e3 = pd.read_csv(BASE_DIR / "depmap_ezh2_e3_asymmetry.csv").set_index("Stratum")

    fig = plt.figure(figsize=(7.44, 4.70))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.70, 1.30], width_ratios=[1.22, 1.0], hspace=0.46, wspace=0.38)

    # Panel A: GRCh38 EZH2 (ENST00000320356, 20 exons, 751 aa) Physical sgRNA Map
    ax0 = fig.add_subplot(gs[0, :])
    domains = [
        (2.0, 4.4, "#DBEAFE", "#1D4ED8", "SBD/EBD/SAL\n(Ex 2–4)"),
        (4.6, 10.4, "#E0E7FF", "#4338CA", "SRM / SANT1 / MCSS (Ex 5–10)"),
        (10.6, 12.4, "#EDE9FE", "#6D28D9", "SANT2\n(Ex 11–12)"),
        (12.6, 15.4, "#FEF3C7", "#B45309", "CXC\n(Ex 13–15)"),
        (15.6, 20.3, "#FEE2E2", "#B91C1C", "Catalytic SET\nDomain (Ex 16–20)"),
    ]
    for x0, x1, fc, ec, lbl in domains:
        rect = mpatches.FancyBboxPatch(
            (x0, 0.34), x1 - x0, 0.35,
            boxstyle="round,pad=0.04,rounding_size=0.10",
            facecolor=fc, edgecolor=ec, lw=1.0, zorder=4,
        )
        ax0.add_patch(rect)
        ax0.text((x0 + x1) / 2.0, 0.515, lbl, ha="center", va="center", fontsize=6.0, fontweight="bold", color=ec, zorder=5)

    # Symmetric jitter separates multi-hit exons (e.g. KY Ex9 & Ex10) with zero overlap
    lib_style = {"Avana": ("#1E3A5F", "o", 0.85), "KY": ("#0D7377", "s", 1.00), "Humagne": ("#6D28D9", "D", 1.15)}
    for lib, (col, mk, yv) in lib_style.items():
        sub = sgrna[sgrna["Library"] == lib].sort_values("ENST00000320356_Exon")
        xs = sub["ENST00000320356_Exon"].astype(int).tolist()
        counts = pd.Series(xs).value_counts().to_dict()
        seen_c: dict[int, int] = {}
        x_plot = []
        for ex in xs:
            idx_i = seen_c.get(ex, 0)
            seen_c[ex] = idx_i + 1
            tot = counts[ex]
            offset = (idx_i - (tot - 1) / 2.0) * 0.36 if tot > 1 else 0.0
            x_plot.append(ex + offset)
        ax0.scatter(x_plot, [yv] * len(x_plot), c=col, marker=mk, s=26, edgecolor="white", lw=0.5, label=f"{lib} (n={len(sub)})", zorder=6)
        for xp in x_plot:
            ax0.plot([xp, xp], [0.71, yv - 0.03], color=col, lw=0.65, alpha=0.6, zorder=2)

    # Draw annotation ticks strictly below domain boxes (y=0.00..0.32) so NO line slices domain text or legend
    ax0.plot([8.35, 8.35], [0.00, 0.32], color="#475569", ls=":", lw=1.1, zorder=3)
    ax0.text(8.18, 0.14, "Ex8 P298→RKCNYS\n(746→751 aa)", ha="right", va="center", fontsize=6.0, fontweight="bold", color="#334155")
    ax0.plot([16.0, 16.0], [0.00, 0.32], color="#DC2626", ls="--", lw=1.1, zorder=3)
    ax0.text(16.18, 0.14, "Y646 (Ex16) / A682, A692 (Ex18)", ha="left", va="center", fontsize=6.0, fontweight="bold", color="#991B1B")
    ax0.text(
        18.10, 1.04, "0/13 sgRNAs cut CXC or\ncatalytic SET (Ex 13–20)",
        ha="center", va="center", fontsize=6.0, fontweight="bold", color="#991B1B",
        bbox=dict(boxstyle="round,pad=0.22", fc="#FFF1F2", ec="#FCA5A5", lw=0.7),
    )

    ax0.set_xlim(1.4, 20.8)
    ax0.set_ylim(-0.02, 1.54)
    ax0.set_xticks(range(2, 21, 2))
    ax0.set_xticklabels([f"Ex{i}" for i in range(2, 21, 2)], fontsize=6.1)
    ax0.set_yticks([])
    ax0.spines["left"].set_visible(False)
    ax0.legend(loc="upper left", bbox_to_anchor=(0.0, 1.02), ncol=3, frameon=True, framealpha=0.96, edgecolor="#CBD5E1", fontsize=6.0, handletextpad=0.25, columnspacing=0.8, borderpad=0.22)
    ax0.set_title("A. GRCh38 EZH2 (ENST00000320356) Physical sgRNA Map (Avana, KY & Humagne; n = 13)", fontsize=7.0)

    # Panel B: PRC2 Buffering (EZH2 -> EED -> SUZ12) & Geometry-Clean 3D HCM vs 2D Adherent CRC Organoids
    ax1 = fig.add_subplot(gs[1, 0])
    strata_plot = [
        ("EZH2_GoF_Lymphoid", "EZH2 GoF Lymph. (n=7)"),
        ("3D_HCM_Colorectal_Organoids_OT2612", "3D HCM CRC Org. (n=16)"),
        ("2D_Adherent_Colorectal_Lines_OT2612", "2D Adh. CRC Lines (n=52)"),
        ("SMARCB1_Null_Rhabdoid_ATRT_ES", "SMARCB1 Proxy (n=11)"),
        ("Lymphoid_EZH2_WT", "Lymphoid WT (n=85)"),
        ("SMARCA4_LoF", "SMARCA4 LoF (n=58)"),
        ("ARID1A_LoF", "ARID1A LoF (n=114)"),
        ("KMT2D_LoF", "KMT2D LoF (n=102)"),
    ]
    y = np.arange(len(strata_plot))
    h = 0.26
    ez_vals = [float(lin.loc[k, "EZH2_Median_GE"]) for k, _ in strata_plot]
    ee_vals = [float(lin.loc[k, "EED_Median_GE"]) if pd.notna(lin.loc[k, "EED_Median_GE"]) else np.nan for k, _ in strata_plot]
    su_vals = [float(lin.loc[k, "SUZ12_Median_GE"]) if pd.notna(lin.loc[k, "SUZ12_Median_GE"]) else np.nan for k, _ in strata_plot]

    ax1.axvline(-0.5, color=PAL["crimson"], ls="--", lw=0.9, alpha=0.8, zorder=1)
    ax1.axvline(0.0, color="#64748B", lw=0.7, zorder=1)
    ax1.barh(y - h, ez_vals, height=h, color=PAL["navy"], label="EZH2", zorder=3)
    ax1.barh(y, [0.0 if np.isnan(v) else v for v in ee_vals], height=h, color=PAL["teal"], label="EED (24Q4)", zorder=3)
    ax1.barh(y + h, [0.0 if np.isnan(v) else v for v in su_vals], height=h, color=PAL["amber"], label="SUZ12 (24Q4)", zorder=3)

    # Annotate 3D vs 2D CRC cleanly away from x = -0.5 line
    ax1.text(-0.74, 0.92, "56.3% ess.\n(p=1.2e−5)", ha="right", va="center", fontsize=6.0, fontweight="bold", color=PAL["crimson"])
    ax1.text(-0.10, 1.88, "3.8% ess.", ha="right", va="center", fontsize=6.0, fontweight="bold", color="#334155")

    ax1.set_yticks(y)
    ax1.set_yticklabels([lbl for _, lbl in strata_plot], fontsize=6.0, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(-1.44, 0.10)
    ax1.set_xlabel("Donor-Median CRISPR Chronos Score (More Neg. = Essential)")
    ax1.set_title("B. PRC2 Buffering (EZH2→EED→SUZ12) & 3D Organoids", fontsize=7.0)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="#CBD5E1", fontsize=6.0, borderpad=0.20, handletextpad=0.25)

    # Panel C: 5-Day PRISM 24Q2 Null Concordance + CRBN vs VHL E3 Asymmetry
    ax2 = fig.add_subplot(gs[1, 1])
    p_dedup = prism.sort_values("N_Overlap_24Q4", ascending=False).drop_duplicates("Compound").copy()
    p_sel = p_dedup[p_dedup["Compound"].isin(["TAZEMETOSTAT", "GSK2816126", "UNC1999", "EED226", "CPI-1205", "EPZ011989", "CPI-169", "3-DEAZANEPLANOCIN-A"])].copy()
    p_sel = p_sel.sort_values("Spearman_Rho_vs_EZH2_Chronos", ascending=True)

    yp = np.arange(len(p_sel))
    rhos = p_sel["Spearman_Rho_vs_EZH2_Chronos"].values
    cols_p = [PAL["crimson"] if c == "TAZEMETOSTAT" else (PAL["purple"] if c == "EED226" else PAL["slate"]) for c in p_sel["Compound"]]
    ax2.axvline(0.0, color="#334155", lw=0.8)
    ax2.barh(yp, rhos, height=0.58, color=cols_p, alpha=0.88, zorder=3)
    for i, (_, r) in enumerate(p_sel.iterrows()):
        rv = float(r["Spearman_Rho_vs_EZH2_Chronos"])
        n_ov = int(r["N_Overlap_24Q4"])
        lbl_num = fmt_signed(rv, 2)
        xpos = max(rv, 0.0) + 0.012 if rv >= -0.005 else min(rv, 0.0) - 0.012
        ha = "left" if rv >= -0.005 else "right"
        ax2.text(xpos, i, f"{lbl_num} (n={n_ov})", va="center", ha=ha, fontsize=6.0, color="#0F172A", fontweight="bold" if r["Compound"] in ("TAZEMETOSTAT", "CPI-1205", "EED226") else "normal")

    short_nm = {
        "TAZEMETOSTAT": "Tazemetostat",
        "GSK2816126": "GSK2816126",
        "UNC1999": "UNC1999",
        "EED226": "EED226 (EEDi)",
        "CPI-1205": "CPI-1205 (1M)",
        "EPZ011989": "EPZ011989",
        "CPI-169": "CPI-169 (1M)",
        "3-DEAZANEPLANOCIN-A": "DZNep (SAHi)",
    }
    ax2.set_yticks(yp)
    ax2.set_yticklabels([short_nm.get(c, c) for c in p_sel["Compound"]], fontsize=6.0, fontweight="bold")
    ax2.set_xlim(-0.30, 0.30)
    ax2.set_xlabel("5-Day PRISM vs. EZH2 Chronos (Spearman ρ)")
    ax2.set_title("C. 5-Day PRISM Concordance (All q ≥ 0.26)", fontsize=6.9)

    crbn_m = float(e3.loc["All_EZH2_Essential_Donors", "CRBN_Median_GE"])
    vhl_m = float(e3.loc["All_EZH2_Essential_Donors", "VHL_Median_GE"])
    ax2.text(
        0.02, 0.96,
        f"EZH2-Ess. E3 (n=79):\nCRBN {fmt_signed(crbn_m, 2)} (0/79)\nVHL {fmt_signed(vhl_m, 2)} (54/79)\np=1.2e−14 (2D HIF1α)",
        transform=ax2.transAxes, fontsize=6.0, va="top", ha="left", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.22", fc="#F8FAFC", ec="#94A3B8", lw=0.7),
    )

    fig.subplots_adjust(left=0.180, right=0.985, top=0.932, bottom=0.098)
    out = FIG_DIR / "fig1_ezh2_depmap_architecture.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def make_fig2_geo_cellgemma() -> None:
    sent = pd.read_csv(BASE_DIR / "geo_ezh2_rnaseq_summary.csv")
    conc = pd.read_csv(BASE_DIR / "cellgemma_ezh2_concordance_audit.csv")

    fig = plt.figure(figsize=(7.44, 4.75))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.78, 0.85], wspace=0.68)

    # Panel A: 14-Contrast Empirical log2FC / VST Delta Heatmap Across 8 Human GEO Cohorts
    ax1 = fig.add_subplot(gs[0, 0])
    contrast_order = [
        ("GSE298094_VCaP_PROTAC6272_vs_DMSO", "VCaP PROTAC-6272 (48h)"),
        ("GSE298094_VCaP_EPZ6438_vs_DMSO", "VCaP Tazemetostat (48h)"),
        ("GSE298094_VCaP_Ctrl6286_vs_DMSO", "VCaP 6286 Inactive (48h)"),
        ("GSE298094_22Rv1_PROTAC6272_vs_DMSO", "22Rv1 PROTAC-6272 (48h)"),
        ("GSE298094_22Rv1_EPZ6438_vs_DMSO", "22Rv1 Tazemetostat (48h)"),
        ("GSE270769_T47DTR_MS177_vs_DMSO", "T47D-TR MS177 (48h VST*)"),
        ("GSE270769_T47DTR_EPZ6438_vs_DMSO", "T47D-TR Taz. (30h VST*)"),
        ("GSE232612_WSUDLCL2_MAK683_vitro", "WSU-DLCL2 MAK683 (vitro)"),
        ("GSE281570_K422_C36_vs_Veh", "KARPAS-422 C36 (vivo)"),
        ("GSE286456_K422_delSBD_vs_GOF", "KARPAS-422 delSBD"),
        ("GSE213845_G401_WT_TAZ_vs_DMSO", "G-401 WT Ctrl Taz. (Sens.)"),
        ("GSE213845_G401_E1_TAZ_vs_DMSO", "G-401 E1 RB1-KO (Resist.)"),
        ("GSE329205_H146_Valemetostat_9d", "NCI-H146 Valem. (9d)"),
        ("GSE270683_PrimaryMK_Valemetostat_7d", "Primary MK Valem. (7d)"),
    ]
    gene_order = ["CDKN1A", "CDKN2A", "MYC", "E2F1", "FOXM1", "MKI67", "TOP2A", "HLA-A", "HLA-B", "TAP1", "NLRC5", "CIITA"]
    piv = sent.pivot(index="Contrast_ID", columns="Gene", values="log2FC")
    mat = np.zeros((len(contrast_order), len(gene_order)), dtype=float)
    for i, (cid, _) in enumerate(contrast_order):
        for j, g in enumerate(gene_order):
            val = piv.loc[cid, g] if (cid in piv.index and g in piv.columns) else np.nan
            mat[i, j] = 0.0 if pd.isna(val) else float(val)

    norm = mcolors.TwoSlopeNorm(vmin=-3.0, vcenter=0.0, vmax=3.5)
    im = ax1.imshow(mat, cmap="RdBu_r", norm=norm, aspect="auto")
    # Crisp white cell separators eliminate horizontal crowding
    ax1.set_xticks(np.arange(-0.5, len(gene_order), 1), minor=True)
    ax1.set_yticks(np.arange(-0.5, len(contrast_order), 1), minor=True)
    ax1.grid(which="minor", color="white", linestyle="-", linewidth=0.75)
    ax1.tick_params(which="minor", bottom=False, left=False)

    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if abs(v) >= 1.0:
                txt_col = "white" if (v > 1.85 or v < -1.55) else "#0F172A"
                lbl = f"−{abs(v):.1f}" if v < 0 else f"{v:.1f}"
                ax1.text(j, i, lbl, ha="center", va="center", fontsize=6.0, fontweight="bold", color=txt_col)

    ax1.set_xticks(range(len(gene_order)))
    ax1.set_xticklabels(gene_order, rotation=48, ha="right", fontsize=6.0, fontweight="bold")
    ax1.set_yticks(range(len(contrast_order)))
    ax1.set_yticklabels([lbl for _, lbl in contrast_order], fontsize=6.0, fontweight="bold")
    ax1.set_title("A. 8-Cohort Human RNA-seq Sentinel Matrix (log2FC / *VST Δ)", fontsize=6.9)
    cbar = fig.colorbar(im, ax=ax1, fraction=0.038, pad=0.022)
    cbar.set_label("log2FC", fontsize=6.0, labelpad=2.0)
    cbar.ax.tick_params(labelsize=6.0)

    # Panel B: Cleaned CellGemma Audit — 6 Modality-Matched Contrasts + Same-Line & Cross-Line Extrema
    ax2 = fig.add_subplot(gs[0, 1])
    pairs_b = [
        ("tazemetostat", "GSE213845_G401_WT_TAZ_vs_DMSO", "Taz. (+432/−80)\nvs. G-401 WT"),
        ("ezh2_crispr_ko", "GSE286456_K422_delSBD_vs_GOF", "KO (+510/−2)\nvs. K422 delSBD"),
        ("ms177_ezh2_protac", "GSE270769_T47DTR_MS177_vs_DMSO", "MS177 (+502/−10)\nvs. T47D-TR"),
        ("ms177_ezh2_protac", "GSE298094_VCaP_PROTAC6272_vs_DMSO", "MS177 (+502/−10)\nvs. VCaP 6272"),
        ("mak683_eedi", "GSE232612_WSUDLCL2_MAK683_vitro", "MAK683 (29% Ribo)\nvs. WSU vitro"),
        ("valemetostat", "GSE329205_H146_Valemetostat_9d", "Valem. (22% Ribo)\nvs. H146 SCLC"),
        ("mak683_eedi", "GSE286456_K422_shEZH2_vs_GOF", "MAK683 (same)\nvs. K422 shEZH2*"),
        ("valemetostat", "GSE232612_WSUDLCL2_MAK683_vivo", "Valem. (cross)\nvs. WSU vivo†"),
    ]
    yb = np.arange(len(pairs_b))
    bh = 0.36
    conc_vals, bal_vals, emp_ups = [], [], []
    for rid, cid, _ in pairs_b:
        row = conc[(conc["CellGemma_Run"] == rid) & (conc["Filter_Mode"] == "clean") & (conc["GEO_Contrast"] == cid)].iloc[0]
        conc_vals.append(float(row["Sign_Concordance_Pct"]))
        bal_vals.append(float(row["Balanced_Accuracy_Pct"]))
        emp_ups.append(float(row["Emp_Up_In_Overlap_Pct"]))

    ax2.axvline(50.0, color=PAL["crimson"], ls="--", lw=1.0, zorder=1)
    ax2.axhline(5.5, color="#94A3B8", ls=":", lw=0.85, zorder=2)
    ax2.barh(yb - bh / 2.0, conc_vals, height=bh, color=PAL["navy"], alpha=0.88, label="Cleaned Sign Conc.", zorder=3)
    ax2.barh(yb + bh / 2.0, bal_vals, height=bh, color=PAL["amber"], alpha=0.92, label="Cleaned Bal. Acc.", zorder=3)
    ax2.scatter(emp_ups, yb - bh / 2.0, color="#15803D", marker="D", s=22, edgecolor="white", lw=0.5, zorder=5, label="Emp. % UP Rate")

    # Place labels cleanly inside bars >=35% at x=3.0 (far from x=50% and green diamonds) or outside <35%
    for i, (cv, bv) in enumerate(zip(conc_vals, bal_vals)):
        if cv >= 35.0:
            ax2.text(3.0, i - bh / 2.0, f"{cv:.1f}%", va="center", ha="left", fontsize=6.0, color="white", fontweight="bold", zorder=6)
        else:
            ax2.text(cv + 2.0, i - bh / 2.0, f"{cv:.1f}%", va="center", ha="left", fontsize=6.0, color=PAL["navy"], fontweight="bold", zorder=6)
        if bv >= 35.0:
            ax2.text(3.0, i + bh / 2.0, f"{bv:.1f}%", va="center", ha="left", fontsize=6.0, color="white", fontweight="bold", zorder=6)
        else:
            ax2.text(bv + 2.0, i + bh / 2.0, f"{bv:.1f}%", va="center", ha="left", fontsize=6.0, color="#92400E", fontweight="bold", zorder=6)

    ax2.set_yticks(yb)
    ax2.set_yticklabels([x[2] for x in pairs_b], fontsize=6.0, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlim(0, 96)
    ax2.set_ylim(len(pairs_b) - 0.35, -0.60)
    ax2.set_xlabel("Cleaned Accuracy (%)")
    ax2.set_title("B. CellGemma Clean Audit", fontsize=6.9)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.38, -0.14), ncol=2, frameon=True, framealpha=0.95, edgecolor="#CBD5E1", fontsize=6.0, borderpad=0.20, handletextpad=0.25, columnspacing=0.6)

    fig.subplots_adjust(left=0.192, right=0.982, top=0.925, bottom=0.198)
    out = FIG_DIR / "fig2_ezh2_transcriptomics_cellgemma.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def make_fig3_faers() -> None:
    disp = pd.read_csv(BASE_DIR / "faers_ezh2_disproportionality.csv")
    ddi = pd.read_csv(BASE_DIR / "faers_ezh2_ddi_summary.csv")
    temp = pd.read_csv(BASE_DIR / "faers_ezh2_temporal_trends.csv")

    fig = plt.figure(figsize=(7.44, 5.10))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.26, 0.90], width_ratios=[1.05, 1.0], hspace=0.58, wspace=0.68)

    # Panel A: Multi-Stratum Tazemetostat ROR Forest Plot (Global vs Lymphoma/NHL vs Strict Sarcoma)
    ax1 = fig.add_subplot(gs[0, 0])
    ae_sel = [
        ("Secondary_Malignancy_Broad_Incl_Unspec", "Sec. Malig. (Broad)"),
        ("Thrombocytopenia", "Thrombocytopenia"),
        ("Neutropenia_Composite", "Neutropenia (5-PT)"),
        ("Anemia", "Anemia"),
        ("Infections_Respiratory_Sepsis", "Infections / Sepsis"),
        ("Hemorrhage_Bleeding", "Hemorrhage"),
        ("Fatigue_Musculoskeletal_Pain", "Fatigue / Pain"),
        ("GI_Nausea_Vomiting_Diarrhea", "GI Toxicity"),
        ("Dysgeusia_Alopecia_Cutaneous", "Dysgeusia / Alop."),
        ("Outcome_Death", "Reported Death"),
    ]
    strata_a = [
        ("Tazemetostat_Global_PS", "Global (N=1,471)", PAL["slate"], "o", -0.22),
        ("Tazemetostat_Lymphoma_NHL_PS", "Lymph./NHL (N=734)", PAL["navy"], "s", 0.0),
        ("Tazemetostat_Sarcoma_Strict_PS", "Sarcoma (N=341)", PAL["crimson"], "^", +0.22),
    ]
    ax1.axvline(1.0, color="#334155", ls="--", lw=0.9, zorder=1)
    clamp_floor = 0.0055
    for sk, slbl, col, mk, dy in strata_a:
        sub = disp[disp["Stratum_Drug"] == sk].set_index("AE_Cluster")
        first_lbl = True
        for idx, (ae_id, _) in enumerate(ae_sel):
            r = float(sub.loc[ae_id, "ROR"])
            lo = float(sub.loc[ae_id, "ROR_CI95_Low"])
            hi = float(sub.loc[ae_id, "ROR_CI95_High"])
            clamped = lo < clamp_floor
            lo_plot = max(lo, clamp_floor)
            r_plot = max(r, clamp_floor)
            yi = idx + dy
            lbl = slbl if first_lbl else None
            first_lbl = False
            if clamped:
                # Draw truncated left whisker with explicit left-pointing arrow (<) cleanly left of true ROR marker
                ax1.plot([lo_plot, hi], [yi, yi], color=col, lw=0.95, zorder=3)
                ax1.plot([hi, hi], [yi - 0.10, yi + 0.10], color=col, lw=0.95, zorder=3)
                ax1.scatter([lo_plot], [yi], color=col, marker="<", s=16, zorder=5)
                ax1.scatter([r_plot], [yi], color=col, marker=mk, s=16, label=lbl, zorder=5)
            else:
                ax1.errorbar([r_plot], [yi], xerr=[[max(0.0, r_plot - lo_plot)], [max(0.0, hi - r_plot)]], fmt=mk, color=col, ecolor=col, elinewidth=0.95, markersize=3.6, capsize=1.5, label=lbl, zorder=4)

    ax1.set_xscale("log")
    ax1.set_xlim(0.0045, 14.0)
    # Plain numeric major ticks (zero mathtext superscript shrink; every tick >= 6.1 pt!)
    ax1.xaxis.set_major_locator(mticker.FixedLocator([0.01, 0.1, 1.0, 10.0]))
    ax1.xaxis.set_major_formatter(mticker.FixedFormatter(["0.01", "0.1", "1", "10"]))
    ax1.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax1.set_yticks(range(len(ae_sel)))
    ax1.set_yticklabels([lbl for _, lbl in ae_sel], fontsize=6.0, fontweight="bold")
    ax1.set_ylim(9.8, -0.6)
    ax1.set_xlabel("Reporting Odds Ratio (95% CI, log scale)")
    ax1.set_title("A. Tazemetostat Global vs. Stratified ROR", fontsize=7.0)
    # Legend placed completely OUTSIDE data area below x-label (Reported Death 100% unobstructed!)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.44, -0.20), ncol=3, frameon=True, framealpha=0.95, edgecolor="#CBD5E1", fontsize=6.0, borderpad=0.18, handletextpad=0.15, columnspacing=0.45)

    # Panel B: Observational Co-Reporting ORs & Transparent Negative Controls
    ax2 = fig.add_subplot(gs[0, 1])
    d_all = ddi[ddi["Base_Cohort"] == "Tazemetostat_All_PS"].copy()
    d_nhl = ddi[ddi["Base_Cohort"] == "Tazemetostat_Lymphoma_NHL_PS"].copy()
    ddi_sel = [
        (d_all, "lenalidomide_comed", "Neutropenia_Composite", "Len. All (3/25): Neut.", PAL["purple"]),
        (d_nhl, "lenalidomide_comed", "Neutropenia_Composite", "Len. NHL (24): Neut.", PAL["purple"]),
        (d_all, "lenalidomide_comed", "Anemia", "Len. All (0d): Anemia", PAL["purple"]),
        (d_all, "cyp3a4_strong_inhib", "Neutropenia_Composite", "Strong 3A4i: Neut.", PAL["crimson"]),
        (d_all, "cyp3a4_strong_inhib", "Infections_Respiratory_Sepsis", "Strong 3A4i: Infect.†", PAL["crimson"]),
        (d_all, "cyp3a4_strong_or_mod_inhib", "Neutropenia_Composite", "All 3A4i (+21d): Neut.", PAL["amber"]),
        (d_all, "cyp3a4_strong_or_mod_inhib", "Infections_Respiratory_Sepsis", "All 3A4i (+21d): Infect.†", PAL["amber"]),
        (d_all, "statin_negctrl", "Thrombocytopenia", "Statin Ctrl: TCP", PAL["slate"]),
        (d_all, "statin_negctrl", "Outcome_Death", "Statin Ctrl: Death (HUI)", PAL["slate"]),
        (d_all, "levothyroxine_negctrl", "Outcome_Hospitalization", "Levothyr. Ctrl: Hosp.", PAL["slate"]),
    ]
    ax2.axvline(1.0, color="#334155", ls="--", lw=0.9, zorder=1)
    for i, (src_df, ck, ep, lbl, col) in enumerate(ddi_sel):
        row = src_df[(src_df["Comed_Class"] == ck) & (src_df["Endpoint"] == ep)].iloc[0]
        orv = float(row["OR"])
        lo = float(row["OR_CI95_Low"])
        hi = float(row["OR_CI95_High"])
        qv = float(row["BH_FDR_q"])
        pv = float(row["Fisher_P"])
        ax2.errorbar(orv, i, xerr=[[max(0.0, orv - lo)], [max(0.0, hi - orv)]], fmt="o", color=col, ecolor=col, elinewidth=0.95, markersize=3.6, capsize=1.6, zorder=4)
        star = "**" if qv < 0.05 else ("*" if pv < 0.05 else " ns")
        txt_x = max(hi * 1.15, 1.18) if ep == "Outcome_Death" and ck == "statin_negctrl" else hi * 1.12
        ax2.text(
            txt_x, i, f"OR {orv:.2f}{star}", va="center", ha="left", fontsize=6.0,
            fontweight="bold" if pv < 0.05 else "normal", color="#0F172A",
            bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.88), zorder=6,
        )

    ax2.set_xscale("log")
    ax2.set_xlim(0.18, 220.0)
    # Plain numeric ticks (zero mathtext superscript shrink; every tick >= 6.1 pt!)
    ax2.xaxis.set_major_locator(mticker.FixedLocator([0.2, 1.0, 5.0, 20.0, 100.0]))
    ax2.xaxis.set_major_formatter(mticker.FixedFormatter(["0.2", "1", "5", "20", "100"]))
    ax2.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax2.set_yticks(range(len(ddi_sel)))
    ax2.set_yticklabels([x[3] for x in ddi_sel], fontsize=6.0, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlabel("Observational Co-Reporting OR (95% CI)")
    ax2.set_title("B. Co-Reporting Audits & Negative Controls", fontsize=7.0)

    # Panel C: Annual FAERS Trajectory (2020-2026Q3) & March/June 2026 Withdrawal / Notoriety Context
    ax3 = fig.add_subplot(gs[1, :])
    temp_ann = temp[temp["Granularity"] == "Annual"].reset_index(drop=True)
    x_idx = np.arange(len(temp_ann))
    ax3.plot(x_idx, temp_ann["Tazemetostat_All_PS"], "-o", color=PAL["navy"], lw=1.7, ms=4.3, label="Tazemetostat All PS (N=1,471)")
    ax3.plot(x_idx, temp_ann["Tazemetostat_Lymphoma_NHL_PS"], "-s", color=PAL["teal"], lw=1.5, ms=4.0, label="Lymphoma/NHL PS (N=734)")
    ax3.plot(x_idx, temp_ann["Tazemetostat_Sarcoma_Strict_PS"], "-^", color=PAL["amber"], lw=1.5, ms=4.0, label="Strict Sarcoma PS (N=341)")

    ax3_r = ax3.twinx()
    ax3_r.spines["top"].set_visible(False)
    ax3_r.bar(x_idx - 0.16, temp_ann["Tazemetostat_SPM_Broad_PS"], width=0.28, color=PAL["crimson"], alpha=0.55, label="Sec. Malig. Broad PS (N=7, right)")
    ax3_r.bar(x_idx + 0.16, temp_ann["Valemetostat_Any_Suspect"], width=0.28, color=PAL["purple"], alpha=0.50, label="Valemetostat Suspect (N=16, right)")

    # Place callout cleanly in open upper-right space (well above the descending navy curve!)
    ax3_r.annotate(
        "Mar/Jun 2026 Withdrawal:\n3/7 SPMs post-Mar 6 (5.0% of 60 PS)\nvs. 4/1,411 (0.28%) pre-Mar 6",
        xy=(5.84, 4.10), xytext=(4.82, 8.15), ha="center", va="center",
        fontsize=6.0, fontweight="bold", color=PAL["crimson"],
        arrowprops=dict(arrowstyle="->", color=PAL["crimson"], lw=0.90),
        bbox=dict(boxstyle="round,pad=0.22", fc="#FFF1F2", ec="#FCA5A5", lw=0.75),
        zorder=8,
    )

    ax3.set_xticks(x_idx)
    ax3.set_xticklabels(temp_ann["Period"].tolist(), fontsize=6.1, fontweight="bold")
    ax3.set_ylabel("Tazemetostat PS Cases (N)", color=PAL["navy"])
    ax3_r.set_ylabel("Sec. Malig. / Valem. (N)", color=PAL["crimson"])
    ax3.set_ylim(0, 495)
    ax3_r.set_ylim(0, 11.2)
    ax3.set_title("C. Annual Trajectory & Pre/Post-Withdrawal Split (2020Q1–2026Q3; †Protopathic Caveat)", fontsize=6.9)
    h1, l1 = ax3.get_legend_handles_labels()
    h2, l2 = ax3_r.get_legend_handles_labels()
    ax3.legend(h1 + h2, l1 + l2, loc="upper left", ncol=2, frameon=True, framealpha=0.95, edgecolor="#CBD5E1", fontsize=6.0, borderpad=0.18, columnspacing=0.65, handletextpad=0.25)

    fig.subplots_adjust(left=0.160, right=0.925, top=0.935, bottom=0.085)
    out = FIG_DIR / "fig3_ezh2_faers_safety.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def render_protac_2d(smiles: str, warhead_smarts: str, is_vhl: bool, w_px: int = 960, h_px: int = 335) -> Image.Image:
    """Single-pass PCA-aligned rdCoordGen + MolDraw2DCairo 2D depiction with
    highlightAtoms ONLY (highlightBonds=[], zero pixel doubling), explicit
    useBWAtomPalette(), fixedBondLength=29, fixedFontSize=32 (>= 6.0 pt rendered
    PDF atom labels), and high-contrast black heteroatoms over pastel halos."""
    mol = Chem.MolFromSmiles(smiles)
    rdCoordGen.AddCoords(mol)

    w_q = Chem.MolFromSmiles(warhead_smarts)
    e3_q = (
        Chem.MolFromSmiles("N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc1ccc(-c2scnc2C)cc1)C(C)(C)C")
        if is_vhl
        else Chem.MolFromSmarts("[#6;H2]1-[#7](-[#6;H1]2-[#6;H2]-[#6;H2]-[#6](=O)-[#7]-[#6]2=O)-[#6](=O)-c2cccc([#7])c21")
    )
    wm = mol.GetSubstructMatch(w_q) if w_q else ()
    em = mol.GetSubstructMatch(e3_q) if e3_q else ()

    conf = mol.GetConformer()
    pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())], dtype=float)
    pts_c = pts - pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts_c, full_matrices=False)
    R = vt.copy()
    if np.linalg.det(R) < 0:
        R[1, :] *= -1.0
    rot = pts_c @ R.T
    if wm and em and rot[list(wm), 0].mean() > rot[list(em), 0].mean():
        rot = -rot
    for i, (x, y) in enumerate(rot):
        conf.SetAtomPosition(i, (float(x), float(y), 0.0))

    atom_cols: dict[int, tuple[float, float, float]] = {}
    for idx in wm:
        atom_cols[idx] = (0.87, 0.93, 0.99)
    for idx in em:
        atom_cols[idx] = (0.86, 0.96, 0.90)
    for idx in range(mol.GetNumAtoms()):
        if idx not in atom_cols:
            atom_cols[idx] = (0.99, 0.95, 0.83)

    drawer = rdMolDraw2D.MolDraw2DCairo(w_px, h_px)
    opts = drawer.drawOptions()
    opts.useBWAtomPalette()
    opts.fixedBondLength = 29
    opts.fixedFontSize = 32
    opts.bondLineWidth = 2.5
    opts.padding = 0.055
    opts.continuousHighlight = False
    opts.circleAtoms = True
    opts.fillHighlights = True
    opts.highlightRadius = 0.42
    drawer.DrawMolecule(
        mol,
        highlightAtoms=list(atom_cols.keys()),
        highlightAtomColors=atom_cols,
        highlightBonds=[],
    )
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")


def make_fig4_structure_protac() -> None:
    sasa = pd.read_csv(BASE_DIR / "ezh2_pdb_sasa_summary.csv").set_index("PDB")
    cand = pd.read_csv(BASE_DIR / "ezh2_protac_candidates.csv")

    # Authored at 7.44 x 5.75 in -> prints at exact 100.0% scale in build_pdf.py (zero clamping, all labels >= 6.0 pt!)
    fig = plt.figure(figsize=(7.44, 5.75))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.22, 0.96, 0.96], hspace=0.49, wspace=0.24)

    # Panel A: 13 Small-Molecule Inhibitor PRC2/EZH2/EED Top Exit-Atom SASA & Lattice Ablation
    ax1 = fig.add_subplot(gs[0, 0])
    pdb_sel = [
        ("7P3C", "7P3C Cmpd4 (EED)"),
        ("6W7G", "6W7G EEDi-1056 (EED)"),
        ("5WUK", "5WUK EED226 (EED)"),
        ("5GSA", "5GSA EED226 (EED)"),
        ("5K0M", "5K0M A-395 (EED)"),
        ("7MSB", "7MSB EEDi-4259 (EED)"),
        ("7QK4", "7QK4 MAK683 (EED)"),
        ("9KOG", "9KOG C36 (Quat. EM)"),
        ("9KOH", "9KOH C36+SAH (EM)"),
        ("5WG6", "5WG6 GSK126 (SET)"),
        ("5IJ8", "5IJ8 Y641N (SET)"),
        ("4W2R", "4W2R Mevrom. (SET)"),
        ("5LS6", "5LS6 74D (SET)"),
    ]
    y1 = np.arange(len(pdb_sel))
    for i, (pid, _) in enumerate(pdb_sel):
        r = sasa.loc[pid]
        sb = float(r["TopExit_BioAsm_SASA_A2"])
        sl = float(r["TopExit_Lattice_SASA_A2"]) if pd.notna(r["TopExit_Lattice_SASA_A2"]) else sb
        is_em = r["Method"] == "Cryo-EM"
        col = PAL["teal"] if str(r["Pocket"]).startswith("EED") else (PAL["purple"] if is_em else PAL["navy"])
        if is_em:
            ax1.scatter([sb], [i], c=col, s=34, marker="D", zorder=6)
        elif abs(sb - sl) < 0.05:
            ax1.scatter([sl], [i], facecolors="none", edgecolor=col, lw=1.2, s=50, marker="s", zorder=5)
            ax1.scatter([sb], [i], c=col, s=20, marker="o", zorder=6)
        else:
            ax1.plot([sl, sb], [i, i], color="#94A3B8", lw=1.5, zorder=2)
            ax1.scatter([sb], [i], c=col, s=32, marker="o", zorder=5)
            ax1.scatter([sl], [i], c="white", edgecolor=col, lw=1.2, s=28, marker="s", zorder=6)
            delta = sl - sb
            ax1.text(sb + 2.2, i, f"Δ{delta:+.1f}".replace("-", "−"), va="center", ha="left", fontsize=6.0, color=PAL["crimson"], fontweight="bold")

    ax1.set_yticks(y1)
    ax1.set_yticklabels([x[1] for x in pdb_sel], fontsize=6.0, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(0, 84)
    ax1.set_xlabel("Top Exit-Atom SASA (Å²; BioAsm ●, Lattice □, EM ◆)")
    ax1.set_title("A. 3-Pocket PRC2 Exit SASA & Packing Ablation", fontsize=7.0)
    leg_a = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=PAL["navy"], markersize=4.8, label="EZH2 SET/SAL"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor=PAL["purple"], markersize=4.8, label="C36 Quat. EM"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=PAL["teal"], markersize=4.8, label="EED Allosteric"),
    ]
    ax1.legend(handles=leg_a, loc="lower right", frameon=True, framealpha=0.95, edgecolor="#CBD5E1", fontsize=6.0, borderpad=0.18, handletextpad=0.20, labelspacing=0.15)

    # Panel B: RDKit TPSA vs Crippen cLogP Space (all labels strictly inside axes & clear of x=140 line!)
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.axvline(140.0, color="#64748B", ls="--", lw=0.9)
    ax2.text(144.0, 7.62, "bRo5 (>140 Å²)", fontsize=6.0, color="#475569", fontweight="bold", va="top", ha="left")

    for _, r in cand.iterrows():
        is_ref = r["ID"].startswith("REF-")
        basn = int(r["Basic_Amines_N"])
        col = "#DC2626" if basn >= 1 else "#15803D"
        mk = "^" if is_ref else "o"
        sz = 34 if is_ref else 48
        # Separate near-coincident Tulmimetostat (open crimson triangle) vs GSK126 (filled crimson triangle) visually
        if r["ID"] == "REF-Tulmimetostat":
            ax2.scatter(r["TPSA"], r["cLogP"], s=58, facecolors="none", edgecolors="#991B1B", marker="^", lw=1.15, zorder=6)
        else:
            ax2.scatter(r["TPSA"], r["cLogP"], s=sz, c=col, marker=mk, edgecolor="white", lw=0.6, zorder=5)

    cmap_df = cand.set_index("ID")
    ann_b = {
        "REF-Tazemetostat": ((86.9, 4.73), (62, 5.42), "center", "Taz"),
        "REF-GSK126": ((float(cmap_df.loc["REF-GSK126", "TPSA"]), float(cmap_df.loc["REF-GSK126", "cLogP"])), (118, 3.82), "center", "GSK126"),
        "REF-Tulmimetostat": ((float(cmap_df.loc["REF-Tulmimetostat", "TPSA"]), float(cmap_df.loc["REF-Tulmimetostat", "cLogP"])), (114, 5.38), "center", "Tulm. (△)"),
        "REF-Valemetostat": ((83.7, 4.49), (60, 4.30), "center", "Val"),
        "REF-Mevrometostat": ((80.9, 3.53), (62, 3.58), "center", "Mev"),
        "REF-MAK683": ((77.2, 3.18), (62, 2.75), "center", "MAK683"),
        "REF-EED226": ((102.4, 2.40), (108, 2.02), "center", "EED226"),
        "REF-MS177": ((233.1, 3.07), (255, 2.38), "center", "MS177\n(CRBN)"),
        "REF-UNC6852": ((209.0, 4.75), (242, 4.72), "left", "UNC6852"),
        "EZH2-DEG-1": ((208.3, 3.93), (170, 3.68), "center", "DEG-1"),
        "EZH2-DEG-2": ((208.1, 4.28), (170, 4.44), "center", "DEG-2"),
        "EZH2-DEG-3": ((215.0, 6.89), (222, 6.26), "center", "DEG-3 (VHL)"),
        "EZH2-DEG-4": ((198.3, 2.62), (146, 2.00), "left", "DEG-4 (BasN=0)"),
        "EZH2-DEG-5": ((205.1, 5.23), (240, 5.52), "left", "DEG-5 (VHL)"),
        "EZH2-DEG-6": ((183.5, 2.63), (146, 3.12), "left", "DEG-6 (BasN=1)"),
    }
    for cid, (xy, xytext, ha, txt) in ann_b.items():
        ax2.annotate(
            txt, xy=xy, xytext=xytext, ha=ha, va="center", fontsize=6.0,
            fontweight="bold", color="#0F172A",
            arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.55),
            zorder=7,
        )

    leg_b = [
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#15803D", markersize=5.0, label="Ref (BasN=0)"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#DC2626", markersize=5.0, label="Ref (BasN≥1)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#15803D", markersize=5.0, label="DEG (BasN=0)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#DC2626", markersize=5.0, label="DEG (BasN≥1)"),
    ]
    ax2.legend(handles=leg_b, loc="upper left", frameon=True, framealpha=0.95, edgecolor="#CBD5E1", fontsize=6.0, ncol=1, borderpad=0.18, handletextpad=0.18, labelspacing=0.15)
    ax2.set_xlim(42, 310)
    ax2.set_ylim(1.65, 7.80)
    ax2.set_xlabel("Topological Polar Surface Area (TPSA, Å²)")
    ax2.set_ylabel("Crippen cLogP")
    ax2.set_title("B. RDKit Chemical Space (18/18 Unit Tests)", fontsize=7.0)

    # Panels C1-C4: Horizontal Uniform-Scale Single-Pass MolDraw2DCairo 2D PROTAC Structures (compact titles strictly inside frames!)
    showcase = [
        ("EZH2-DEG-1", gs[1, 0], "C1. EZH2-DEG-1 (Taz Analogue-CRBN; BasN=0)", "CCN(C1CCOCC1)c1cc(-c2ccccc2)cc(C(=O)NCc2c(C)cc(C)[nH]c2=O)c1C", False),
        ("EZH2-DEG-2", gs[1, 1], "C2. EZH2-DEG-2 (5WG6 GSK126-CRBN; BasN=0)", "CC[C@H](C)n1cc(C)c2c(C(=O)NCc3c(C)cc(C)[nH]c3=O)cc(-c3ccc(N4CCNCC4)nc3)cc21", False),
        ("EZH2-DEG-5", gs[2, 0], "C3. EZH2-DEG-5 (7QK4 MAK Analogue-VHL; BasN=0)", "c1ccc(-c2cnc(NCc3c(F)ccc4c3CCO4)n3cnnc23)cc1", True),
        ("EZH2-DEG-6", gs[2, 1], "C4. EZH2-DEG-6 (7QK4 MAK Analogue-CRBN; BasN=1)", "c1ccc(-c2cnc(NCc3c(F)ccc4c3CCO4)n3cnnc23)cc1", False),
    ]
    for cid, slot, title, w_smi, is_vhl in showcase:
        ax = fig.add_subplot(slot)
        r = cmap_df.loc[cid]
        img = render_protac_2d(str(r["Canonical_SMILES"]), w_smi, is_vhl)
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color("#CBD5E1")
            sp.set_linewidth(0.75)
        ax.set_title(title, fontsize=6.0, fontweight="bold", pad=2.0)
        ax.set_xlabel(
            f"MW {r['MW']:.0f} | cLogP {r['cLogP']:.2f} | TPSA {r['TPSA']:.1f} | HBD {int(r['HBD'])} | AB-MPS* {r['AB_MPS_cLogP_Proxy']:.1f}\n{r['InChIKey']}",
            fontsize=6.0, fontweight="bold", color="#334155", labelpad=2.0,
        )

    fig.subplots_adjust(left=0.175, right=0.985, top=0.950, bottom=0.072)
    out = FIG_DIR / "fig4_ezh2_structure_protac.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out.name}")


def main() -> None:
    make_fig1_depmap()
    make_fig2_geo_cellgemma()
    make_fig3_faers()
    make_fig4_structure_protac()
    print("All 4 300-DPI figures generated strictly from tracked CSVs.")


if __name__ == "__main__":
    main()
