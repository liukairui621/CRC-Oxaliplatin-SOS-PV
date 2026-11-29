#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Render zero-watermark pure-vector Graphical Abstract (`multiomics_atlas` mode, FIG v2.0)
using `bio_schematic_composer.py` v2.0 + `ga_mini_panel_primitives.py` v2.0 + RDKit 2D
chemical structure of Oxaliplatin + 100% dynamic real-data vector mini-plots from
`TRUTH_CARD.tsv` and `plot_data/` (zero synthetic mock numbers).
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import os
import pathlib
import sys
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR / "lib"))
import bio_schematic_composer as bsc  # noqa: E402
import ga_mini_panel_primitives as mpp  # noqa: E402


def load_truth_card(proj_dir: pathlib.Path) -> Dict[str, Dict[str, str]]:
    out: Dict[str, Dict[str, str]] = {}
    with (proj_dir / "TRUTH_CARD.tsv").open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            kv: Dict[str, str] = {}
            for item in row["Exact_Value"].split(";"):
                item = item.strip()
                if "=" in item:
                    k, v = item.split("=", 1)
                    kv[k.strip()] = v.strip()
            out[row["Var_ID"]] = kv
    return out


def load_indicator_range(proj_dir: pathlib.Path) -> tuple[int, int]:
    released_scopes = {
        "FAERS_nonJP",
        "FAERS_US",
        "FAERS_nonJP_complete_age_sex",
        "JADER_202610",
        "JADER_complete_age_sex",
        "JADER_2018_and_later",
    }
    counts: List[int] = []
    for fn in ("FAERS_balance_plot_data.tsv", "JADER_balance_plot_data.tsv"):
        p = proj_dir / "plot_data" / "Gate3_5" / fn
        with p.open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row["scope"] in released_scopes and row.get("PS_covariate_columns_n", "").isdigit():
                    counts.append(int(row["PS_covariate_columns_n"]))
    return min(counts), max(counts)


def install_project_mini_plots(proj_dir: pathlib.Path, tc: Dict[str, Dict[str, str]]) -> None:
    """Extend `mpp.render_mini_plot_svg` with 100% real-data project vector mini-plots."""
    orig_render = mpp.render_mini_plot_svg

    def custom_render(
        kind: str,
        x: float,
        y: float,
        w: float,
        h: float,
        uid: str = "mp",
        params: Dict[str, object] | None = None,
    ) -> str:
        fw, fh = max(1.5, w / 80.0), max(1.2, h / 80.0)

        if kind == "crc_host_liver_box":
            pat_rows = list(csv.DictReader((proj_dir / "plot_data/Gate2/GSE32384_patient_level_plot_data.tsv").open("r", encoding="utf-8"), delimiter="\t"))
            g0 = [float(r["SOS_Capillarization_8G_exposed_N19"]) for r in pat_rows if r["group"] == "Grade0"]
            g3 = [float(r["SOS_Capillarization_8G_exposed_N19"]) for r in pat_rows if r["group"] == "Grade3"]
            g_val = float(tc["S2-022"]["g"])
            fig, ax = plt.subplots(figsize=(fw, fh))
            bp = ax.boxplot([g0, g3], widths=0.46, patch_artist=True, showfliers=False)
            for patch, col in zip(bp["boxes"], ["#93C5FD", "#FCA5A5"]):
                patch.set_facecolor(col)
                patch.set_edgecolor("#1E293B")
                patch.set_linewidth(0.8)
            for med in bp["medians"]:
                med.set_color("#0F172A")
                med.set_linewidth(1.1)
            rng = np.random.default_rng(42)
            ax.scatter(rng.normal(1.0, 0.06, len(g0)), g0, s=11, c="#1F5A8A", zorder=3)
            ax.scatter(rng.normal(2.0, 0.06, len(g3)), g3, s=11, c="#B83B2B", zorder=3)
            ax.axhline(0.0, ls="--", lw=0.7, c="#94A3B8")
            ax.set_xticks([1, 2])
            ax.set_xticklabels(["G0", "G3"], fontsize=5.8, fontweight="bold")
            ax.set_ylabel("8G z", fontsize=5.8, labelpad=1.2)
            ax.set_title(f"g={g_val:.2f}", fontsize=6.0, fontweight="bold", pad=2, color="#991B1B")
            ax.tick_params(labelsize=5.0, length=1.8, pad=1)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            return mpp._fig_to_svg_fragment(fig, x, y, w, h, uid=uid)

        if kind == "crc_hlica_umap":
            with gzip.open(proj_dir / "plot_data/Gate2/HLiCA_native_UMAP_binned_plot_data.tsv.gz", "rt", encoding="utf-8") as gz:
                u_rows = list(csv.DictReader(gz, delimiter="\t"))
            fig, ax = plt.subplots(figsize=(fw, fh))
            cmap_bed = {
                "Periportal LSEC": "#0F766E",
                "Central Venous LSEC": "#2DD4BF",
                "Hepatic Artery": "#B83B2B",
                "Portal Vein": "#E07A5F",
            }
            xs = np.array([float(r["UMAP_1"]) for r in u_rows])
            ys = np.array([float(r["UMAP_2"]) for r in u_rows])
            cs = [cmap_bed.get(r["author_cell_type"], "#6D28D9") for r in u_rows]
            ax.scatter(xs, ys, s=4.2, c=cs, alpha=0.86, linewidths=0)
            ax.axis("off")
            x0, y0 = float(xs.min()), float(ys.min())
            dx, dy = float(xs.max() - xs.min()), float(ys.max() - ys.min())
            ax.annotate("", xy=(x0 + 0.25 * dx, y0), xytext=(x0, y0), arrowprops=dict(arrowstyle="->", lw=0.85, color="#0F172A"))
            ax.annotate("", xy=(x0, y0 + 0.25 * dy), xytext=(x0, y0), arrowprops=dict(arrowstyle="->", lw=0.85, color="#0F172A"))
            return mpp._fig_to_svg_fragment(fig, x, y, w, h, uid=uid)

        if kind == "crc_tumor_quadrant":
            q_rows = list(csv.DictReader((proj_dir / "plot_data/Gate3_5/B014_safety_quadrants_plot_data.tsv").open("r", encoding="utf-8"), delimiter="\t"))
            fig, ax = plt.subplots(figsize=(fw, fh))
            ax.axhline(0.0, ls="--", lw=0.75, c="#94A3B8")
            ax.axvline(0.0, ls="--", lw=0.75, c="#94A3B8")
            for r in q_rows:
                gx = float(r["hedges_g"])
                ly = float(r["log_or"])
                feat = r["feature"]
                is_8g = feat == "SOS_Capillarization_8G"
                col = "#B83B2B" if is_8g else ("#1F5A8A" if feat in {"CD34", "VWF", "PECAM1", "PLVAP", "TIE1", "ESM1", "FLT1", "THBS1"} else "#64748B")
                ax.scatter([gx], [ly], s=22 if is_8g else 9, c=col, alpha=0.9, zorder=4 if is_8g else 2)
            or_8g = float(tc["S5-042"]["OR"])
            ax.set_xlabel("Host g", fontsize=5.3, labelpad=0.6)
            ax.set_ylabel("Log aOR", fontsize=5.3, labelpad=0.8)
            ax.set_title(f"aOR={or_8g:.2f}", fontsize=5.8, fontweight="bold", pad=1.5, color="#1E293B")
            ax.tick_params(labelsize=4.6, length=1.5, pad=0.8)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            return mpp._fig_to_svg_fragment(fig, x, y + 2.0, w, h - 8.0, uid=uid)

        if kind == "crc_asmd_shift":
            f_bal = [r for r in csv.DictReader((proj_dir / "plot_data/Gate3_5/FAERS_balance_plot_data.tsv").open("r", encoding="utf-8"), delimiter="\t") if r["scope"] == "FAERS_nonJP"]
            order = ["bevacizumab", "ACEi_ARB", "statins", "antiplatelets"]
            lbls = ["Bev", "ACEi", "Statin", "Antipl."]
            fig, ax = plt.subplots(figsize=(fw, fh))
            ax.axvspan(0.0, 0.10, color="#CCFBF1", alpha=0.65)
            ax.axvline(0.10, ls="--", lw=0.8, c="#B83B2B")
            for idx, (dr, lb) in enumerate(zip(order, lbls)):
                row = next(r for r in f_bal if r["drug"] == dr)
                pre = float(row["preweight_max_ASMD"])
                post = float(row["postweight_max_ASMD"])
                yi = len(order) - 1 - idx
                ax.plot([pre, post], [yi, yi], color="#475569", lw=1.0)
                ax.scatter([pre], [yi], s=14, facecolors="white", edgecolors="#475569", lw=0.8, zorder=3)
                ax.scatter([post], [yi], s=16, color="#0F766E" if post < 0.10 else "#B83B2B", zorder=4)
            ax.set_yticks(range(len(order))[::-1])
            ax.set_yticklabels(lbls, fontsize=5.4, fontweight="bold")
            ax.set_xlabel("Max ASMD", fontsize=5.6, labelpad=1.2)
            ax.tick_params(labelsize=4.8, length=1.6, pad=1)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            return mpp._fig_to_svg_fragment(fig, x, y, w, h, uid=uid)

        if kind == "crc_pv_dotmatrix":
            # 3 key scopes x 3 endpoints real log2(aOR) mini dot-matrix
            vals = [
                # FAERS Non-JP: SOS/VOD, Vasc, DILI
                (0, 2, float(tc["S8-002-estimate"]["OR"])),
                (0, 1, float(tc["S8-006-estimate"]["OR"])),
                (0, 0, float(tc["S8-014-estimate"]["OR"])),
                # Full JADER: SOS/VOD, Vasc, PH
                (1, 2, float(tc["S9-018-estimate"]["OR"])),
                (1, 1, float(tc["S9-022-estimate"]["OR"])),
                (1, 0, float(tc["S9-026-estimate"]["OR"])),
                # JADER 2018+: SOS/VOD, Vasc, PH
                (2, 2, float(tc["S9-210-estimate"]["OR"])),
                (2, 1, float(tc["S9-214-estimate"]["OR"])),
                (2, 0, float(tc["S9-218-estimate"]["OR"])),
            ]
            fig, ax = plt.subplots(figsize=(fw, fh))
            for cx, ry, or_v in vals:
                l2 = math.log2(or_v)
                col = "#1D4ED8" if l2 < -0.35 else ("#DC2626" if l2 > 0.35 else "#93C5FD")
                sz = 26 + 38 * min(abs(l2), 1.2)
                ax.scatter([cx], [ry], s=sz, c=col, edgecolors="#0F172A", linewidths=0.6, zorder=3)
            ax.set_xticks([0, 1, 2])
            ax.set_xticklabels(["FAERS", "JADER", "18+"], fontsize=5.2, fontweight="bold")
            ax.set_yticks([0, 1, 2])
            ax.set_yticklabels(["Ctrl/PH", "Vasc", "SOS"], fontsize=5.2, fontweight="bold")
            ax.set_xlim(-0.55, 2.55)
            ax.set_ylim(-0.55, 2.55)
            ax.grid(True, lw=0.4, color="#E2E8F0")
            ax.tick_params(length=0, pad=1.5)
            return mpp._fig_to_svg_fragment(fig, x, y, w, h, uid=uid)

        return orig_render(kind, x, y, w, h, uid=uid, params=params)

    mpp.render_mini_plot_svg = custom_render  # type: ignore[assignment]


def build_multiomics_spec(proj_dir: pathlib.Path, tc: Dict[str, Dict[str, str]]) -> Dict[str, object]:
    min_ind, max_ind = load_indicator_range(proj_dir)
    c3_rows = list(csv.DictReader((proj_dir / "plot_data/Gate2/host_C3_plot_data.tsv").open("r", encoding="utf-8"), delimiter="\t"))
    p_cc_perm = next(
        float(r["p_diff_exact_two_sided"])
        for r in c3_rows
        if r["contrast"] == "grade3_vs_grade0" and r["target_score"] == "SOS_Capillarization_8G" and r["control_score"] == "CellCycle_Ctrl_4G"
    )

    n_host = int(float(tc["S1-002"]["N"]))
    g_host = float(tc["S2-022"]["g"])
    n_hlica_umap = int(float(tc["S1-008"]["N"]))
    n_hlica = int(float(tc["S1-009"]["N"]))
    n_facs = int(float(tc["S1-010"]["N"]))
    n_tum = int(float(tc["S1-013"]["N"]))
    n_folfox = int(float(tc["S1-015"]["N"]))
    or_8g = float(tc["S5-042"]["OR"])
    hw_8g = float(tc["S5-042"]["log_ci_halfwidth"])

    n_faers = int(float(tc["S1-021"]["N"]))
    n_jader = int(float(tc["S1-032"]["N"]))
    asmd_f = float(tc["S7-002"]["ASMD_after"])
    asmd_j = float(tc["S9-002"]["ASMD_after"])

    f_aor = float(tc["S8-002-estimate"]["OR"])
    f_dili = float(tc["S8-014-estimate"]["OR"])
    f_pair = float(tc["S8-194"]["OR"])
    j_aor = float(tc["S9-018-estimate"]["OR"])
    j18_aor = float(tc["S9-210-estimate"]["OR"])
    j_ph = float(tc["S9-026-estimate"]["OR"])

    oxaliplatin_smiles = "O=C1O[Pt]2(OC1=O)[NH2][C@@H]3CCCC[C@H]3[NH2]2"

    return {
        "title": "Cross-Registry Pharmacovigilance Diagnostics & Hypothesis-Generating Sinusoidal Transcriptomics",
        "rows": [
            [
                {
                    "header": "I. Oxaliplatin Sinusoidal Injury Context",
                    "header_color": "#143D66",
                    "width_weight": 1.18,
                    "row_h": 248.0,
                    "items": [
                        {
                            "type": "rdkit_mol",
                            "smiles": oxaliplatin_smiles,
                            "w_weight": 0.92,
                            "arrow_after": True,
                            "caption": "Oxaliplatin\nExposure",
                        },
                        {
                            "type": "icon_pair",
                            "icon_a": "liver",
                            "icon_b": "liver_fibrotic",
                            "w_weight": 1.15,
                            "arrow_after": True,
                            "caption": f"GSE32384 Liver\n(N = {n_host} Exposed)",
                        },
                        {
                            "type": "mini_plot",
                            "kind": "crc_host_liver_box",
                            "w_weight": 1.05,
                            "caption": f"8-Gene g = {g_host:.2f}\n(CC perm P = {p_cc_perm:.3f})",
                        },
                    ],
                },
                {
                    "header": "II. Endothelial Beds & 1st-Line Tumor Response",
                    "header_color": "#0F5A5E",
                    "width_weight": 1.32,
                    "row_h": 248.0,
                    "items": [
                        {
                            "type": "mini_plot",
                            "kind": "crc_hlica_umap",
                            "w_weight": 1.02,
                            "arrow_after": True,
                            "caption": f"HLiCA {n_hlica_umap}-Donor UMAP\n({n_hlica} Paired Beds)",
                        },
                        {
                            "type": "icon",
                            "icon": "flow_cytometer",
                            "w_weight": 0.78,
                            "arrow_after": True,
                            "caption": f"GSE39396 FACS\nCD31+ ECs (N = {n_facs})",
                        },
                        {
                            "type": "icon",
                            "icon": "colon",
                            "w_weight": 0.80,
                            "arrow_after": True,
                            "caption": f"GSE104645 mCRC\n(N = {n_tum}; FOLFOX {n_folfox})",
                        },
                        {
                            "type": "mini_plot",
                            "kind": "crc_tumor_quadrant",
                            "w_weight": 1.05,
                            "caption": f"8G aOR = {or_8g:.2f}\n(HW {hw_8g:.3f} > 0.40)",
                        },
                    ],
                },
            ],
            [
                {
                    "header": "III. Pre-Outcome Propensity & Balance Gate",
                    "header_color": "#1E3A8A",
                    "width_weight": 1.12,
                    "row_h": 248.0,
                    "items": [
                        {
                            "type": "icon",
                            "icon": "omics_db_cylinder",
                            "w_weight": 0.85,
                            "arrow_after": True,
                            "caption": f"FAERS ({n_faers:,})\n& JADER ({n_jader:,})",
                        },
                        {
                            "type": "icon",
                            "icon": "antibody",
                            "w_weight": 0.82,
                            "arrow_after": True,
                            "caption": f"Bevacizumab PS\n({min_ind}-{max_ind} Indicators)",
                        },
                        {
                            "type": "mini_plot",
                            "kind": "crc_asmd_shift",
                            "w_weight": 1.12,
                            "caption": f"Bev ASMD {asmd_f:.4f}/{asmd_j:.4f}\n3 Imbalanced; 2 Sign-Flips",
                        },
                    ],
                },
                {
                    "header": "IV. Specificity, Era Limits & Roadmap",
                    "header_color": "#7C2D12",
                    "width_weight": 1.38,
                    "row_h": 248.0,
                    "items": [
                        {
                            "type": "mini_plot",
                            "kind": "crc_pv_dotmatrix",
                            "w_weight": 1.08,
                            "arrow_after": True,
                            "caption": f"FAERS {f_aor:.2f}; JADER {j_aor:.2f}\n2018+ {j18_aor:.2f}; PH {j_ph:.2f}",
                        },
                        {
                            "type": "icon",
                            "icon": "vessel_endothelium",
                            "w_weight": 0.85,
                            "arrow_after": True,
                            "caption": f"Pooled DILI {f_dili:.2f}\n(Paired OR {f_pair:.2f})",
                        },
                        {
                            "type": "icon",
                            "icon": "petri_dish",
                            "w_weight": 0.85,
                            "caption": "Unlinked Cohorts ->\nHHSEC + CRC Roadmap",
                        },
                    ],
                },
            ],
        ],
    }


def main() -> int:
    proj_dir = pathlib.Path(
        sys.argv[1]
        if len(sys.argv) > 1
        else os.environ.get("CRC_SOS_PROJECT_DIR", str(SCRIPT_DIR.parent))
    )
    tc = load_truth_card(proj_dir)
    install_project_mini_plots(proj_dir, tc)
    out_prefix = proj_dir / "figures" / "Graphical_Abstract"
    res = bsc.render_multiomics_atlas(build_multiomics_spec(proj_dir, tc), out_prefix)
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
