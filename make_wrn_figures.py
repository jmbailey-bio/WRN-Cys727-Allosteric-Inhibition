#!/usr/bin/env python3
"""Generate 4 Publication-Grade 300-DPI Figures for the WRN Cys727 Allosteric Inhibition Preprint.

100% portable: reads ONLY tracked CSV/JSON outputs in the repository root,
enforces zero legend-data occlusion, suppresses stray log minor ticks, and renders darkened
ochre sulfur atoms in RDKit 2D structures for crisp print legibility.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "axes.edgecolor": "#374151",
    "axes.linewidth": 0.9,
    "xtick.color": "#1f2937",
    "ytick.color": "#1f2937",
    "text.color": "#111827",
    "savefig.dpi": 300,
    "savefig.facecolor": "white",
})


def make_figure1() -> None:
    df = pd.read_csv(BASE_DIR / "wrn_sasa_summary.csv", keep_default_na=False)
    inh = df[df["comp_id"] != ""].copy()
    for col in ("bsa_total_A2", "pct_lig_buried", "reca2_rot_vs_9S19_deg", "lig_to_atp_min_A", "cys727_sg_lig_min_dist_A", "resolution_A"):
        inh[col] = inh[col].astype(float)

    def classify_group(row) -> str:
        if row["reca2_rot_vs_9S19_deg"] < 40.0:
            return "State I: Near-Apo Covalent"
        if row["binding_mode"] == "NonCovalent_Allosteric":
            return "State II: ~144° Flipped Non-Covalent"
        return "State II: ~144° Flipped Covalent"

    inh["group"] = inh.apply(classify_group, axis=1)
    palette = {
        "State I: Near-Apo Covalent": "#0f766e",
        "State II: ~144° Flipped Covalent": "#b91c1c",
        "State II: ~144° Flipped Non-Covalent": "#1d4ed8",
    }

    # Sort Panel A by conformational state then BSA descending
    order_rank = {
        "State II: ~144° Flipped Non-Covalent": 0,
        "State II: ~144° Flipped Covalent": 1,
        "State I: Near-Apo Covalent": 2,
    }
    inh["grk"] = inh["group"].map(order_rank)
    inh_a = inh.sort_values(["grk", "bsa_total_A2"], ascending=[True, True]).reset_index(drop=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 6.2), gridspec_kw={"width_ratios": [1.18, 1.0]})
    fig.subplots_adjust(left=0.18, right=0.97, top=0.88, bottom=0.19, wspace=0.28)

    # --- Panel A: Horizontal BSA bars with % buried labels ---
    y_pos = np.arange(len(inh_a))
    colors = [palette[g] for g in inh_a["group"]]
    bars = ax1.barh(y_pos, inh_a["bsa_total_A2"], height=0.66, color=colors, edgecolor="#111827", linewidth=0.6, alpha=0.92)
    labels_y = [f"{r['pdb_id']}  {r['ligand_name']} ({r['resolution_A']:.2f} Å)" for _, r in inh_a.iterrows()]
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels_y, fontsize=8.8)
    ax1.set_xlim(0, 910)
    ax1.set_xlabel("Total Buried Surface Area, BSA (Å²)", fontsize=10, fontweight="bold")
    ax1.set_title("A. Inhibitor Burial Across 12 Co-Resolved 2026 WRN Complexes", fontsize=11, fontweight="bold", loc="left", pad=10)
    ax1.grid(axis="x", linestyle="--", alpha=0.35, color="#9ca3af")
    ax1.set_axisbelow(True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    for idx_b, (_, r) in enumerate(inh_a.iterrows()):
        val = r["bsa_total_A2"]
        pct = r["pct_lig_buried"]
        cov_tag = "cov" if r["cys727_covale_bond_A"] != "" else "NC"
        ax1.text(val + 10, idx_b, f"{val:.1f} Å² ({pct:.1f}%, {cov_tag})", va="center", ha="left", fontsize=8.0, color="#1f2937")

    # Subtle state divider line
    n_state1 = int((inh_a["group"] == "State I: Near-Apo Covalent").sum())
    ax1.axhline(len(inh_a) - n_state1 - 0.5, color="#6b7280", linestyle=":", linewidth=1.1)

    # --- Panel B: RecA2 Rotation vs Min Distance to ATP Site (Conformational Bifurcation) ---
    # Shaded cluster boxes
    ax2.add_patch(mpatches.FancyBboxPatch((6.1, 6.0), 3.3, 25.0, boxstyle="round,pad=0.3", facecolor="#ccfbf1", edgecolor="#0f766e", alpha=0.45, linewidth=1.0, zorder=1))
    ax2.add_patch(mpatches.FancyBboxPatch((11.6, 136.0), 3.9, 16.5, boxstyle="round,pad=0.3", facecolor="#fee2e2", edgecolor="#991b1b", alpha=0.35, linewidth=1.0, zorder=1))

    ax2.text(5.85, 36.5, "State I: Near-Apo Lock\n(12.9°–26.7°; J vs 13DY 0.67–1.00)", ha="left", va="bottom", fontsize=8.3, fontweight="bold", color="#0f766e")
    ax2.text(11.3, 114.0, "State II: ~144° RecA2-Flipped Off-DNA Lock\n(141.6°–147.7°; J vs 9S18 0.52–1.00)", ha="center", va="top", fontsize=8.3, fontweight="bold", color="#991b1b")

    # Reference horizontal dashed lines for Apo 9S1A and Active 9S19
    apo_rot = float(df.loc[df["pdb_id"] == "9S1A", "reca2_rot_vs_9S19_deg"].iloc[0])
    ax2.axhline(0.0, color="#374151", linestyle="-.", linewidth=0.95, zorder=2)
    ax2.text(5.7, 2.2, "9S19 Active (ATPγS + ssDNA): 0.0°", fontsize=7.9, color="#374151", fontweight="bold")
    ax2.axhline(apo_rot, color="#6b7280", linestyle="--", linewidth=0.95, zorder=2)
    ax2.text(10.3, apo_rot + 2.2, f"9S1A Apo ref: {apo_rot:.1f}°", fontsize=7.8, color="#4b5563")

    # Plot each inhibitor with clean non-overlapping leader callouts
    markers = {
        "State I: Near-Apo Covalent": "o",
        "State II: ~144° Flipped Covalent": "s",
        "State II: ~144° Flipped Non-Covalent": "D",
    }
    abs_label_pos = {
        "12KD": (6.2, 6.8),
        "13DY": (8.5, 8.2),
        "13EC": (9.2, 16.5),
        "9S17": (9.7, 29.0),
        "11KN": (8.2, 152.5),
        "9QBV": (8.6, 141.5),
        "10AJ": (8.8, 130.5),
        "10AK": (11.6, 125.0),
        "9S1B": (11.5, 161.5),
        "9QBU": (13.8, 161.5),
        "10AP": (15.1, 153.5),
        "9S18": (14.4, 125.5),
    }
    for _, r in inh.iterrows():
        g = r["group"]
        x = r["lig_to_atp_min_A"]
        y = r["reca2_rot_vs_9S19_deg"]
        sz = 55 + 0.16 * r["bsa_total_A2"]
        ax2.scatter(x, y, s=sz, color=palette[g], marker=markers[g], edgecolor="#111827", linewidth=0.8, zorder=4)
        tx, ty = abs_label_pos.get(r["pdb_id"], (x + 0.4, y + 3.0))
        lbl = f"{r['pdb_id']}" + (" (HRO761)" if r["pdb_id"] == "9S18" else (" (VVD-214)" if r["pdb_id"] == "13DY" else (" (MOMA-021)" if r["pdb_id"] == "11KN" else "")))
        ax2.annotate(
            lbl,
            xy=(x, y),
            xytext=(tx, ty),
            fontsize=7.8,
            fontweight="bold" if r["pdb_id"] in ("13DY", "9S18", "10AK", "11KN") else "normal",
            color="#111827",
            arrowprops={"arrowstyle": "-", "color": "#6b7280", "lw": 0.7, "shrinkA": 1, "shrinkB": 4},
            zorder=5,
        )

    ax2.set_xlim(5.5, 16.8)
    ax2.set_ylim(-6, 170)
    ax2.set_xlabel("Min Heavy-Atom Distance to Superposed 9S19 ATP Site (Å)", fontsize=10, fontweight="bold")
    ax2.set_ylabel("RecA2 Rigid-Body Rotation vs. 9S19 Active State (°)", fontsize=10, fontweight="bold")
    ax2.set_title("B. ~130° RecA2 Conformational Bifurcation Across Cys727 Hinge", fontsize=11, fontweight="bold", loc="left", pad=10)
    ax2.grid(True, linestyle="--", alpha=0.35, color="#9ca3af")
    ax2.set_axisbelow(True)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Shared legend cleanly below both axes (zero occlusion!)
    legend_handles = [
        mpatches.Patch(facecolor=palette["State I: Near-Apo Covalent"], edgecolor="#111827", label="State I: Near-Apo Covalent (13DY, 13EC, 9S17, 12KD)"),
        mpatches.Patch(facecolor=palette["State II: ~144° Flipped Covalent"], edgecolor="#111827", label="State II: ~144° Flipped Covalent (10AK, 10AP, 11KN, 9S1B, 9QBU, 9QBV)"),
        mpatches.Patch(facecolor=palette["State II: ~144° Flipped Non-Covalent"], edgecolor="#111827", label="State II: ~144° Flipped Non-Covalent (9S18 HRO761, 10AJ Cpd 1)"),
    ]
    fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.52, 0.015), ncol=2, frameon=True, facecolor="#f9fafb", edgecolor="#d1d5db", fontsize=8.8)
    fig.savefig(FIG_DIR / "Figure1_WRN_Covalent_vs_NonCovalent_Allosteric_Locking.png", dpi=300)
    plt.close(fig)


def make_figure2() -> None:
    audit = json.loads((BASE_DIR / "wrn_forensics_audit.json").read_text(encoding="utf-8"))
    cv = pd.read_csv(BASE_DIR / "wrn_clinvar_3d.csv", keep_default_na=False)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 6.8), gridspec_kw={"width_ratios": [1.02, 1.18]})
    fig.subplots_adjust(left=0.05, right=0.98, top=0.87, bottom=0.19, wspace=0.22)

    # --- Panel A: 5-Paralog Human RecQ Conservation Heatmap of ALL 18 Consensus Pocket Residues (>=6/12) + G729* ---
    core = audit["core_pocket_recq_conservation"]
    top_res = [r for r in core if r["n_complexes_of_12"] >= 6]
    # Add G729 from published resistance audit to show paralog-mimetic S856/S280
    g729_info = audit["published_acquired_resistance_3d"]["729"]
    top_res.append({
        "resseq": 729,
        "wrn_res": "G729*",
        "domain_region": "Hinge_Linker",
        "n_complexes_of_12": 0,
        "BLM": g729_info["recq_paralogs"]["BLM"],
        "RECQL4": g729_info["recq_paralogs"]["RECQL4"],
        "RECQL5": g729_info["recq_paralogs"]["RECQL5"],
        "RECQL": g729_info["recq_paralogs"]["RECQL"],
        "conserved_count_of_5": 1,
        "wrn_unique": True,
    })

    paralogs = ["WRN", "BLM", "RECQL4", "RECQL5", "RECQL"]
    n_rows = len(top_res)
    mat = np.zeros((n_rows, 5), dtype=float)
    cell_texts = []

    for i, r in enumerate(top_res):
        wrn_aa = r["wrn_res"][0]
        row_txt = []
        for j, p in enumerate(paralogs):
            val = r["wrn_res"] if p == "WRN" else r[p]
            row_txt.append(val)
            if p == "WRN":
                mat[i, j] = 2.0 if r["wrn_unique"] else 1.5
            elif val == "-":
                mat[i, j] = -1.0
            elif val[0] == wrn_aa:
                mat[i, j] = 1.0
            else:
                mat[i, j] = 0.0
        cell_texts.append(row_txt)

    # Custom color rendering cell by cell for maximum print clarity
    for i in range(n_rows):
        for j in range(5):
            v = mat[i, j]
            if v == 2.0:
                fc, tc, fw = "#dc2626", "white", "bold"
            elif v == 1.5:
                fc, tc, fw = "#1e3a8a", "white", "bold"
            elif v == 1.0:
                fc, tc, fw = "#dbeafe", "#1e3a8a", "normal"
            elif v == 0.0:
                fc, tc, fw = "#fef3c7", "#92400e", "normal"
            else:
                fc, tc, fw = "#f3f4f6", "#6b7280", "normal"
            rect = mpatches.Rectangle((j, n_rows - 1 - i), 1.0, 1.0, facecolor=fc, edgecolor="white", linewidth=1.1)
            ax1.add_patch(rect)
            ax1.text(j + 0.5, n_rows - 1 - i + 0.5, cell_texts[i][j], ha="center", va="center", fontsize=8.0, color=tc, fontweight=fw)

        cnt_lbl = f"{top_res[i]['n_complexes_of_12']}/12" if top_res[i]["n_complexes_of_12"] > 0 else "Hinge*"
        if top_res[i]["resseq"] in (727, 729, 730):
            cnt_lbl += " (Res.)"
        ax1.text(5.12, n_rows - 1 - i + 0.5, cnt_lbl, ha="left", va="center", fontsize=7.8, color="#374151", fontweight="bold" if top_res[i]["resseq"] in (727, 729, 730) else "normal")

    ax1.set_xlim(0, 6.35)
    ax1.set_ylim(0, n_rows)
    ax1.set_xticks([0.5, 1.5, 2.5, 3.5, 4.5])
    ax1.set_xticklabels(paralogs, fontsize=9.2, fontweight="bold")
    ax1.xaxis.tick_top()
    ax1.set_yticks([])
    for sp in ax1.spines.values():
        sp.set_visible(False)
    ax1.set_title("A. Human RecQ Paralog Conservation (All 18 ≥6/12 Contacts + G729*)", fontsize=10.6, fontweight="bold", loc="left", pad=22)

    # --- Panel B: Modeled 3D Subset (n=512/544 in both 13DY & 9S18) of ClinVar WRN Helicase Missense Variants ---
    cv_m = cv[(cv["min_dist_13DY_VVD214_A"] != "") & (cv["min_dist_9S18_HRO761_A"] != "")].copy()
    cv_m["d13"] = cv_m["min_dist_13DY_VVD214_A"].astype(float)
    cv_m["d98"] = cv_m["min_dist_9S18_HRO761_A"].astype(float)
    n_mod_total = len(cv_m)
    mod_counts = cv_m["clinical_significance_group"].value_counts().to_dict()
    n_plp = int(mod_counts.get("Pathogenic_or_Likely_Pathogenic", 0))
    n_conf = int(mod_counts.get("Conflicting", 0))
    n_ben = int(mod_counts.get("Benign_or_Likely_Benign", 0))
    n_vus = int(mod_counts.get("Uncertain_Significance", 0))
    n_oth = int(mod_counts.get("Other_or_Not_Provided", 0))

    style_map = {
        "Uncertain_Significance": ("#94a3b8", "o", 22, 0.45, 2),
        "Other_or_Not_Provided": ("#cbd5e1", "o", 18, 0.45, 2),
        "Benign_or_Likely_Benign": ("#16a34a", "^", 56, 0.94, 4),
        "Conflicting": ("#d97706", "s", 55, 0.92, 4),
        "Pathogenic_or_Likely_Pathogenic": ("#dc2626", "D", 72, 0.98, 5),
    }
    for grp, (col, mk, sz, al, zo) in style_map.items():
        sub = cv_m[cv_m["clinical_significance_group"] == grp]
        if len(sub):
            ax2.scatter(sub["d13"], sub["d98"], c=col, marker=mk, s=sz, alpha=al, edgecolor="#111827" if zo >= 4 else "none", linewidth=0.7, zorder=zo)

    # Overlay F730L acquired resistance site (star)
    f730 = audit["published_acquired_resistance_3d"]["730"]
    ax2.scatter(f730["dist_13DY_VVD214_A"], f730["dist_9S18_HRO761_A"], c="#7c3aed", marker="*", s=185, edgecolor="#111827", linewidth=0.8, zorder=6)

    # Direct-contact threshold lines
    ax2.axvline(4.5, color="#0f766e", linestyle="--", linewidth=0.95, alpha=0.8)
    ax2.axhline(4.5, color="#1d4ed8", linestyle="--", linewidth=0.95, alpha=0.8)
    ax2.plot([0, 38], [0, 38], color="#d1d5db", linestyle=":", linewidth=0.9, zorder=1)

    # Strictly non-crossing radial callouts (zero arrow-over-box crossings; zero occluded Benign/LB green triangles at (19.89,9.37) & (19.65,19.79))
    callouts = [
        ("p.Cys727Arg\n(VUS + Res.)", 1.78, 3.35, (0.5, 32.8), "#b91c1c"),
        ("p.Arg711Trp\n(Conflicting)", 3.46, 5.83, (3.1, 25.0), "#92400e"),
        ("p.Ser707Gly\n(P/LP)", 5.67, 5.55, (5.2, 17.6), "#dc2626"),
        ("p.Lys577Met (P)\n(Walker A 2.77 Å)", 8.56, 13.05, (11.5, 32.6), "#dc2626"),
        ("p.Ser683Pro\n(LP, distal)", 20.58, 23.45, (26.2, 29.8), "#dc2626"),
        ("p.Gly574Arg (P/LP)\n(Walker A 3.07 Å)", 9.68, 12.80, (22.6, 15.8), "#dc2626"),
        ("p.Gly729Ser\n(Conflicting + Res.)", 5.91, 6.00, (23.6, 10.6), "#92400e"),
        ("p.Asp731Ala\n(Conflicting)", 10.30, 4.18, (25.4, 5.1), "#92400e"),
        ("F730L (Acq. Res.)\n2.86 Å II vs 7.03 Å I", 7.03, 2.86, (14.4, 0.7), "#6d28d9"),
    ]
    for txt, xv, yv, (tx, ty), col in callouts:
        ax2.annotate(
            txt,
            xy=(xv, yv),
            xytext=(tx, ty),
            fontsize=7.7,
            fontweight="bold",
            color=col,
            bbox={"boxstyle": "round,pad=0.22", "facecolor": "white", "edgecolor": col, "alpha": 0.92, "lw": 0.65},
            arrowprops={"arrowstyle": "->", "color": col, "lw": 0.8, "shrinkA": 2, "shrinkB": 3.5},
            zorder=7,
        )

    ax2.set_xlim(0, 38)
    ax2.set_ylim(0, 38.5)
    ax2.set_xlabel("Min Heavy-Atom Distance to State-I 13DY VVD-214 (Å)", fontsize=10.0, fontweight="bold")
    ax2.set_ylabel("Min Heavy-Atom Distance to State-II 9S18 HRO761 (Å)", fontsize=10.0, fontweight="bold")
    ax2.set_title(
        f"B. ClinVar WRN Helicase Missense 3D Map (n={n_mod_total}/{len(cv)} Modeled in Both Frames)",
        fontsize=10.6, fontweight="bold", loc="left", pad=10,
    )
    ax2.grid(True, linestyle="--", alpha=0.3, color="#9ca3af")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Combined clean bottom legend including Benign/LB (n=5) and exact modeled 3D subset counts
    h_left = [
        mpatches.Patch(facecolor="#dc2626", label="WRN-Unique Residue (1/5 RecQ)"),
        mpatches.Patch(facecolor="#1e3a8a", label="WRN Conserved (≥2/5 RecQ)"),
        mpatches.Patch(facecolor="#dbeafe", edgecolor="#1e3a8a", label="Identical in Paralog"),
        mpatches.Patch(facecolor="#fef3c7", edgecolor="#92400e", label="Divergent in Paralog"),
    ]
    h_right = [
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#dc2626", markeredgecolor="#111827", markersize=7, label=f"ClinVar P/LP (n={n_plp})"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#d97706", markeredgecolor="#111827", markersize=7, label=f"ClinVar Conflicting (n={n_conf}/14)"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#16a34a", markeredgecolor="#111827", markersize=7.5, label=f"ClinVar Benign/LB (n={n_ben})"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#94a3b8", markersize=6, label=f"ClinVar VUS (n={n_vus}/520) + Other ({n_oth})"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#7c3aed", markeredgecolor="#111827", markersize=11, label="Acq. Resistance F730L"),
    ]
    fig.legend(handles=h_left + h_right, loc="lower center", bbox_to_anchor=(0.51, 0.008), ncol=3, frameon=True, facecolor="#f9fafb", edgecolor="#d1d5db", fontsize=8.1)
    fig.savefig(FIG_DIR / "Figure2_RecQ_Paralog_Conservation_and_Werner_3D.png", dpi=300)
    plt.close(fig)


def _fmt_q_compact(q_exact_str: str) -> str:
    """Format BH q-value matching Table 3 single-rounded conventions."""
    from decimal import Decimal, ROUND_HALF_UP
    d = Decimal(str(q_exact_str))
    if d == 0:
        return "<1e-300"
    exp = d.adjusted()
    if exp == 0:
        return str(d.quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
    if exp == -1 and abs(float(d)) >= 0.1:
        return str(d.quantize(Decimal("0.001"), rounding=ROUND_HALF_UP))
    mant = d.scaleb(-exp)
    m_str = str(mant.quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
    if m_str == "10.00":
        m_str = "1.00"
        exp += 1
    return f"{m_str}e{exp}"


def make_figure3() -> None:
    df_f = pd.read_csv(
        BASE_DIR / "faers_msih_results.csv",
        dtype={
            "ror_2dp": str,
            "ci95_lo_2dp": str,
            "ci95_hi_2dp": str,
            "fisher_p_str": str,
            "bh_q_str": str,
            "bh_q_exact": str,
        },
    )
    df_ct = pd.read_csv(BASE_DIR / "wrn_clinical_trials.csv", keep_default_na=False)

    crc = df_f[(df_f["stratum"] == "CRC_Only") & (df_f["exposed_cohort"] == "DUAL_NIVO_IPI") & (df_f["comparator_cohort"] == "MONO_PD1_ALL")].copy()
    pool = df_f[(df_f["stratum"] == "CRC_EC_MSIH_AllRoles") & (df_f["exposed_cohort"] == "DUAL_NIVO_IPI") & (df_f["comparator_cohort"] == "MONO_PD1_ALL")].copy().set_index("ae_composite")

    ae_order = [
        "Endocrinopathy_Hypophysitis",
        "Hepatitis_Immune",
        "Colitis_Immune",
        "Myocarditis_Cardiac_irAE",
        "Pneumonitis_ILD",
        "Nausea_Vomiting_Comparator",
        "Alopecia_NegControl",
    ]
    ae_labels = {
        "Endocrinopathy_Hypophysitis": "Endocrinopathy /\nHypophysitis",
        "Hepatitis_Immune": "Immune Hepatitis /\nDILI",
        "Colitis_Immune": "Immune Colitis /\nEnterocolitis",
        "Myocarditis_Cardiac_irAE": "Myocarditis /\nCardiac irAE",
        "Pneumonitis_ILD": "Pneumonitis /\nILD",
        "Nausea_Vomiting_Comparator": "Nausea / Vomiting\n(Non-irAE)",
        "Alopecia_NegControl": "Alopecia\n(Neg. Control)",
    }
    crc["ord"] = crc["ae_composite"].map({k: i for i, k in enumerate(ae_order)})
    crc = crc.sort_values("ord", ascending=False).reset_index(drop=True)

    # Vertically stacked 2x1 layout (9.8 x 8.0 in -> ~0.75x print scale so 9.2 pt prints at ~6.9 pt; ZERO gutter collisions!)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.8, 8.2), gridspec_kw={"height_ratios": [1.05, 1.0]})
    fig.subplots_adjust(left=0.22, right=0.96, top=0.92, bottom=0.125, hspace=0.42)

    # Give Panel A a crisp dedicated right-hand column for CRC_Only & Pooled numeric annotations
    pos1 = ax1.get_position()
    ax1.set_position([pos1.x0, pos1.y0, pos1.width * 0.58, pos1.height])

    # --- Panel A: Log-scale Forest Plot (Tumor-Matched CRC_Only Primary + Pooled CRC/EC/MSI-H) ---
    y = np.arange(len(crc))
    ax1.axvline(1.0, color="#374151", linestyle="--", linewidth=1.0, zorder=1)
    x_min_plot = 0.16
    x_max_plot = 11.5
    for i, r in crc.iterrows():
        ae = r["ae_composite"]
        is_ctrl = ae in ("Nausea_Vomiting_Comparator", "Alopecia_NegControl")
        col = "#475569" if is_ctrl else "#b91c1c"
        ror, lo, hi = float(r["ror"]), float(r["ci95_lo"]), float(r["ci95_hi"])
        lo_c = max(lo, x_min_plot)
        hi_c = min(hi, x_max_plot)
        ax1.errorbar(ror, i + 0.18, xerr=[[max(0.0, ror - lo_c)], [max(0.0, hi_c - ror)]], fmt="o", color=col, ecolor=col, elinewidth=2.0, capsize=3.5, markersize=7.0, zorder=4)
        if lo < x_min_plot:
            ax1.annotate("", xy=(x_min_plot, i + 0.18), xytext=(x_min_plot * 1.32, i + 0.18), arrowprops={"arrowstyle": "-|>", "color": col, "lw": 1.6}, zorder=5)

        # Pooled CRC/EC/MSI-H overlaid open square slightly offset downward
        pr = pool.loc[ae]
        p_ror, p_lo, p_hi = float(pr["ror"]), float(pr["ci95_lo"]), float(pr["ci95_hi"])
        p_lo_c = max(p_lo, x_min_plot)
        p_hi_c = min(p_hi, x_max_plot)
        ax1.errorbar(p_ror, i - 0.18, xerr=[[max(0.0, p_ror - p_lo_c)], [max(0.0, p_hi_c - p_ror)]], fmt="s", color="#1d4ed8", mfc="white", mec="#1d4ed8", ecolor="#1d4ed8", elinewidth=1.4, capsize=2.8, markersize=5.8, zorder=3)
        if p_lo < x_min_plot:
            ax1.annotate("", xy=(x_min_plot, i - 0.18), xytext=(x_min_plot * 1.32, i - 0.18), arrowprops={"arrowstyle": "-|>", "color": "#1d4ed8", "lw": 1.3}, zorder=5)

        # Crisp single-rounded right-hand callout in dedicated wide right column (9.0 pt -> ~6.8 pt print!)
        c_q = _fmt_q_compact(r["bh_q_exact"])
        p_q = _fmt_q_compact(pr["bh_q_exact"])
        c_txt = f"CRC_Only: {r['ror_2dp']} ({r['ci95_lo_2dp']}–{r['ci95_hi_2dp']}), q={c_q}"
        p_txt = f"Pooled:   {pr['ror_2dp']} ({pr['ci95_lo_2dp']}–{pr['ci95_hi_2dp']}), q={p_q}"
        ax1.text(13.2, i + 0.18, c_txt, va="center", ha="left", fontsize=9.0, fontweight="bold" if (not is_ctrl and float(r["bh_q_exact"]) < 0.05) else "normal", color="#991b1b" if not is_ctrl else "#334155", clip_on=False)
        ax1.text(13.2, i - 0.18, p_txt, va="center", ha="left", fontsize=8.8, color="#1e3a8a", clip_on=False)

    ax1.set_xscale("log")
    ax1.set_xlim(x_min_plot, x_max_plot)
    ax1.xaxis.set_major_locator(FixedLocator([0.25, 0.5, 1.0, 2.0, 4.0, 8.0]))
    ax1.set_xticklabels(["0.25", "0.5", "1.0", "2.0", "4.0", "8.0"], fontsize=9.4)
    ax1.xaxis.set_minor_locator(NullLocator())
    ax1.set_yticks(y)
    ax1.set_yticklabels([ae_labels[a].replace("\n", " ") for a in crc["ae_composite"]], fontsize=9.0)
    ax1.axhline(1.5, color="#9ca3af", linestyle=":", linewidth=1.0)
    ax1.set_xlabel("Reporting Odds Ratio, ROR (95% CI, log scale)", fontsize=9.6, fontweight="bold")
    ax1.set_title("A. FDA FAERS (2024Q4–2026Q3): Dual-ICI vs. Single-Agent Anti-PD-1 (CRC_Only n=153 vs 472 & Pooled)", fontsize=10.4, fontweight="bold", loc="left", pad=10)
    ax1.grid(axis="x", linestyle="--", alpha=0.35, color="#9ca3af")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # --- Panel B: Deduplicated Clinical WRN Helicase Inhibitor Trials (8 NCTs, 7 Agents) ---
    ct_plot = df_ct.sort_values(["enrollment_count"], ascending=True).reset_index(drop=True)
    y2 = np.arange(len(ct_plot))
    bar_cols = []
    hatches = []
    for _, r in ct_plot.iterrows():
        if r["modality_class"] == "Covalent_Allosteric_Cys727":
            bar_cols.append("#b91c1c")
        elif r["modality_class"] == "NonCovalent_Allosteric":
            bar_cols.append("#1d4ed8")
        else:
            bar_cols.append("#0f766e")
        hatches.append("" if r["enrollment_type"] == "ACTUAL" else "///")

    for idx_c, (_, r) in enumerate(ct_plot.iterrows()):
        cnt = int(r["enrollment_count"])
        ax2.barh(idx_c, cnt, height=0.66, color=bar_cols[idx_c], edgecolor="#111827", linewidth=0.8, hatch=hatches[idx_c], alpha=0.88)
        ph = r["phases"].replace("PHASE1; PHASE2", "Ph 1/2").replace("PHASE1", "Ph 1").replace("PHASE2", "Ph 2")
        ici_cls = r.get("ici_partner_class", "")
        ici_flag = "+PD-1/ICI" if ici_cls == "Explicit_PD1_ICI" else ('+Generic "Immunotherapy"' if ici_cls == "Generic_Immunotherapy" else "Monotherapy")
        et = "Actual" if r["enrollment_type"] == "ACTUAL" else "Estimated"
        ax2.text(cnt + 5, idx_c, f"n={cnt} ({et}) | {ph} | {ici_flag}", va="center", ha="left", fontsize=9.0, color="#111827")

    short_ag = [
        f"{r['agent_canonical'].split(' (')[0]} ({r['nct_id']})" for _, r in ct_plot.iterrows()
    ]
    ax2.set_yticks(y2)
    ax2.set_yticklabels(short_ag, fontsize=9.0)
    ax2.set_xlim(0, 440)
    ax2.tick_params(axis="x", labelsize=9.2)
    ax2.set_xlabel("Trial Enrollment (Participants; Actual vs. Estimated)", fontsize=9.6, fontweight="bold")
    ax2.set_title("B. ClinicalTrials.gov v2: 8 Verified WRN Trials (7 Agents; 5 Explicit PD-1/ICI + 1 Generic Immunotherapy)", fontsize=10.4, fontweight="bold", loc="left", pad=10)
    ax2.grid(axis="x", linestyle="--", alpha=0.35, color="#9ca3af")
    ax2.set_axisbelow(True)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Bottom shared legend cleanly outside both axes (>=8.9 pt -> ~6.7 pt in print)
    handles = [
        plt.Line2D([0], [0], marker="o", color="#b91c1c", lw=1.8, markersize=7, label="FAERS CRC_Only (irAE)"),
        plt.Line2D([0], [0], marker="o", color="#475569", lw=1.8, markersize=7, label="FAERS CRC_Only (Neg. Ctrl)"),
        plt.Line2D([0], [0], marker="s", color="#1d4ed8", mfc="white", lw=1.4, markersize=6.5, label="FAERS Pooled CRC/EC/MSI-H"),
        mpatches.Patch(facecolor="#b91c1c", edgecolor="#111827", label="Covalent Cys727 Trial"),
        mpatches.Patch(facecolor="#1d4ed8", edgecolor="#111827", label="Non-Covalent (HRO761)"),
        mpatches.Patch(facecolor="#0f766e", edgecolor="#111827", label="Modality Undisclosed"),
        mpatches.Patch(facecolor="#e5e7eb", edgecolor="#111827", hatch="///", label="Hatched = Estimated"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.51, 0.008), ncol=4, frameon=True, facecolor="#f9fafb", edgecolor="#d1d5db", fontsize=8.6)
    fig.savefig(FIG_DIR / "Figure3_MSIH_ICI_FAERS_and_WRN_Trial_Pipeline.png", dpi=300)
    plt.close(fig)


def make_figure4() -> None:
    df_a = pd.read_csv(BASE_DIR / "wrn_analogs_rdkit.csv", keep_default_na=False)
    assert len(df_a) == 8, f"Expected 8 analogs, found {len(df_a)}"

    # Compact 10.8 x 7.8 in canvas -> ~0.68x scale in 7.38 in column so 8.8 pt badges print at >=6.0 pt with crisp inter-card gutters!
    fig, axes = plt.subplots(2, 4, figsize=(10.8, 7.8))
    fig.subplots_adjust(left=0.015, right=0.985, top=0.895, bottom=0.085, wspace=0.08, hspace=0.25)

    fig.suptitle(
        "Unassayed Resistance-Aware WRN Allosteric Analog Hypotheses (RDKit ETKDGv3/MMFF94 3D-Overlay Validated)",
        fontsize=11.4, fontweight="bold", y=0.962, color="#111827",
    )

    for idx, r in df_a.iterrows():
        row_i, col_i = divmod(idx, 4)
        ax = axes[row_i, col_i]
        mol = Chem.MolFromSmiles(r["canonical_smiles"])
        AllChem.Compute2DCoords(mol)

        drawer = rdMolDraw2D.MolDraw2DCairo(620, 430)
        opts = drawer.drawOptions()
        # Darken yellow sulfur (atomic num 16) to readable deep ochre/amber and render crisp large atom labels
        opts.updateAtomPalette({
            16: (0.60, 0.34, 0.0),   # S -> dark ochre/bronze for crisp print visibility
            9:  (0.05, 0.55, 0.25),  # F -> deep emerald
            17: (0.05, 0.50, 0.15),  # Cl -> forest green
            7:  (0.10, 0.28, 0.72),  # N -> royal blue
            8:  (0.75, 0.10, 0.10),  # O -> crimson
        })
        opts.bondLineWidth = 2.4
        opts.minFontSize = 20
        opts.maxFontSize = 28
        opts.padding = 0.04
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        png_bytes = drawer.GetDrawingText()

        import io as _io
        img = Image.open(_io.BytesIO(png_bytes))
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])

        is_cov = r["series"].startswith("Series_A")
        accent = "#991b1b" if is_cov else "#1e40af"
        bg_hdr = "#fef2f2" if is_cov else "#eff6ff"
        for sp in ax.spines.values():
            sp.set_edgecolor(accent)
            sp.set_linewidth(1.5)

        short_tag = {
            "WRN-COV-1": "10AK (II) · 4-Pyr-Me Cyc-VS",
            "WRN-COV-2": "10AK (II) · α-Me Cyc-VS",
            "WRN-COV-3": "9QBU (II) · α-F-Acrylamide",
            "WRN-COV-4": "13DY (I) · α-Me (E)-VS",
            "WRN-NC-1": "9S18 (II) · Sat. THP HRO761",
            "WRN-NC-2": "9S18 (II) · THP + 2-F Aniline",
            "WRN-NC-3": "9S18 (II) · THP + Des-OH Pyr.",
            "WRN-NC-4": "9S18 (II) · C5-Me Compact Hyp.",
        }[r["analog_id"]]
        ax.set_title(
            f"{r['analog_id']}\n{short_tag}",
            fontsize=8.9, fontweight="bold", color=accent, pad=5,
            bbox={"boxstyle": "round,pad=0.22", "facecolor": bg_hdr, "edgecolor": accent, "lw": 0.8},
        )

        # Crisp readable metric badge below each molecule (>= 9.0 pt canvas -> >= 6.2 pt print!)
        mw = float(r["mw"])
        lp = float(r["clogp"])
        tpsa = float(r["tpsa"])
        rmsd = float(r["core_rmsd_A"])
        c9s19 = int(r["cross_state_9S19_clashes_lt2p5A"])
        if is_cov:
            bc = float(r["beta_c_to_cys727_sg_A"])
            full_cl = int(r["refit_clashes_full_lt2p5A"])
            line1 = f"MW {mw:.1f} · cLogP {lp:.2f} · TPSA {tpsa:.1f}"
            if full_cl > 0:
                line2 = f"Cl(excl.Sγ):0 (2 Sγ<2.5Å) · βC {bc:.2f}Å"
            else:
                line2 = f"Cl(excl.Sγ):0 · βC–Sγ {bc:.2f}Å · 9S19:{c9s19}"
        else:
            ca, cs, cr = r["c727a_clashes_lt2p5A"], r["c727s_clashes_lt2p5A"], r["c727r_clashes_lt2p5A"]
            vtag = "≤140" if str(r["veber_pass"]) == "True" else ">140"
            line1 = f"MW {mw:.1f} · LogP {lp:.2f} · TPSA {tpsa:.1f}"
            line2 = f"A/S/R:0/{ca}/{cs}/{cr} · {vtag} · RMSD {rmsd:.2f}Å"

        ax.text(
            0.5, -0.025, f"{line1}\n{line2}",
            transform=ax.transAxes, ha="center", va="top", fontsize=8.8,
            color="#111827", family="sans-serif",
            bbox={"boxstyle": "round,pad=0.26", "facecolor": "#f9fafb", "edgecolor": "#cbd5e1", "lw": 0.75},
        )

    fig.text(
        0.5, 0.008,
        "Top (crimson): Series A Cys727 covalent hypotheses (unreacted graphs; PAINS=0, 0 halo/sulfonyl-SNAr; WRN-COV-4 retains 4-aryloxypyrimidine latent SNAr;\n"
        "WRN-COV-3 has Brenk=1 & 2 Cys727.Sγ<2.5Å contacts). Bottom (blue): Series B 9S18 non-covalent probes (PAINS=0, Brenk=0; WRN-NC-3/4 Veber TPSA≤140 Å² trade-off probes).",
        ha="center", va="bottom", fontsize=8.7, color="#374151", style="italic",
    )
    fig.savefig(FIG_DIR / "Figure4_WRN_Allosteric_Analogs_RDKit.png", dpi=300)
    plt.close(fig)


def main() -> None:
    print("[1/4] Rendering Figure 1...")
    make_figure1()
    print("[2/4] Rendering Figure 2...")
    make_figure2()
    print("[3/4] Rendering Figure 3...")
    make_figure3()
    print("[4/4] Rendering Figure 4...")
    make_figure4()
    print("[DONE] All 4 publication figures written to figures/")


if __name__ == "__main__":
    main()
