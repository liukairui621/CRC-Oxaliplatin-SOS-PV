#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Render zero-watermark pure-code vector Graphical Abstract via portable bio_schematic_composer.py."""
from __future__ import annotations

import csv
import json
import os
import pathlib
import sys

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR / "lib"))
import bio_schematic_composer as bsc  # noqa: E402


def load_truth_card(proj_dir: pathlib.Path) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    with (proj_dir / "TRUTH_CARD.tsv").open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            kv: dict[str, str] = {}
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
    counts: list[int] = []
    for fn in ("FAERS_balance_plot_data.tsv", "JADER_balance_plot_data.tsv"):
        p = proj_dir / "plot_data" / "Gate3_5" / fn
        with p.open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row["scope"] in released_scopes and row.get("PS_covariate_columns_n", "").isdigit():
                    counts.append(int(row["PS_covariate_columns_n"]))
    return min(counts), max(counts)


def build_spec(proj_dir: pathlib.Path) -> dict:
    tc = load_truth_card(proj_dir)
    min_ind, max_ind = load_indicator_range(proj_dir)

    n_host = int(float(tc["S1-002"]["N"]))
    g_host = float(tc["S2-022"]["g"])
    n_hlica = int(float(tc["S1-009"]["N"]))
    n_facs = int(float(tc["S1-010"]["N"]))
    n_tum = int(float(tc["S1-013"]["N"]))
    n_folfox = int(float(tc["S1-015"]["N"]))
    or_8g = float(tc["S5-042"]["OR"])
    lo_8g = float(tc["S5-042"]["ci_low"])
    hi_8g = float(tc["S5-042"]["ci_high"])
    hw_8g = float(tc["S5-042"]["log_ci_halfwidth"])

    n_faers = int(float(tc["S1-021"]["N"]))
    n_jader = int(float(tc["S1-032"]["N"]))
    asmd_f = float(tc["S7-002"]["ASMD_after"])
    asmd_j = float(tc["S9-002"]["ASMD_after"])
    min_sup = min(
        float(tc[k]["support_fraction"])
        for k in ("S7-002", "S7-006", "S7-010", "S9-002", "S9-006")
    )

    f_aor = float(tc["S8-002-estimate"]["OR"])
    f_iptw = float(tc["S8-003"]["OR"])
    f_dili = float(tc["S8-014-estimate"]["OR"])
    f_pair = float(tc["S8-194"]["OR"])
    us_aor = float(tc["S8-066-estimate"]["OR"])
    j_aor = float(tc["S9-018-estimate"]["OR"])
    j18_aor = float(tc["S9-210-estimate"]["OR"])
    j_ph = float(tc["S9-026-estimate"]["OR"])

    return {
        "title": "Cross-Registry Pharmacovigilance Diagnostics & Hypothesis-Generating Sinusoidal Transcriptomics",
        "stages": [
            {
                "header": "I. Hypothesis-Generating Tissue Context",
                "cards": [
                    {
                        "icon": "liver",
                        "title": "Host Liver & Healthy Atlas",
                        "bullets": [
                            f"GSE32384 liver biopsies (N = {n_host})",
                            f"8-gene g = {g_host:.2f} in Grade 3 dilation",
                            f"HLiCA paired donor beds (N = {n_hlica})",
                            f"GSE39396 sorted CD31+ ECs (N = {n_facs})",
                        ],
                        "matrix_glyph": True,
                    },
                    {
                        "icon": "tumor_cell",
                        "title": "1st-Line Tumor Response",
                        "bullets": [
                            f"GSE104645 oxaliplatin mCRC (N = {n_tum})",
                            f"8-gene aOR = {or_8g:.2f} ({lo_8g:.2f}-{hi_8g:.2f})",
                            f"Log-OR half-width = {hw_8g:.3f} (> 0.40)",
                            f"Two-regimen FOLFOX subset (N = {n_folfox})",
                        ],
                    },
                ],
            },
            {
                "header": "II. Pre-Outcome Propensity Gate",
                "cards": [
                    {
                        "icon": "cohort_patients",
                        "title": "Two Deduplicated Registries",
                        "bullets": [
                            f"FAERS excluding Japan (N = {n_faers:,})",
                            f"Japanese JADER (N = {n_jader:,})",
                            f"{min_ind} to {max_ind} propensity design indicators",
                            "Separate within-registry deduplication",
                        ],
                    },
                    {
                        "icon": "antibody",
                        "title": "Balance vs Sparse Instability",
                        "bullets": [
                            f"Bevacizumab ASMD {asmd_f:.4f} & {asmd_j:.4f}",
                            f"Common-support overlap >= {min_sup * 100:.1f}%",
                            "3 sparse comparators failed balance",
                            "Statin & ACEi/ARB Firth-IPTW sign flip",
                        ],
                        "matrix_glyph": True,
                    },
                ],
            },
            {
                "header": "III. Specificity & Era Diagnostics",
                "cards": [
                    {
                        "icon": "vessel_endothelium",
                        "title": "Multi-Estimator SOS/VOD Signal",
                        "bullets": [
                            f"FAERS aOR = {f_aor:.2f}; IPTW = {f_iptw:.2f}",
                            "Crude ROR & Gamma-Poisson IC bounds",
                            f"Full JADER SOS/VOD aOR = {j_aor:.2f}",
                            "Complete-demographics persistence",
                        ],
                    },
                    {
                        "icon": "small_molecule",
                        "title": "Negative-Control & Era Limits",
                        "bullets": [
                            f"FAERS DILI aOR = {f_dili:.2f}; ratio = {f_pair:.2f}",
                            f"US subset SOS/VOD aOR = {us_aor:.2f}",
                            f"JADER 2018+ SOS/VOD aOR = {j18_aor:.2f}",
                            f"JADER portal HTN aOR = {j_ph:.2f}",
                        ],
                    },
                ],
            },
            {
                "header": "IV. Bounded Clinical Translation",
                "cards": [
                    {
                        "icon": "sequencer",
                        "title": "Interpretive Guardrails",
                        "bullets": [
                            "Unlinked tissue & safety registries",
                            "READUS-PV transparent reporting",
                            "Weigh bleeding & surgical washout",
                        ],
                    },
                    {
                        "icon": "intestine",
                        "title": "Falsifiable Validation Roadmap",
                        "bullets": [
                            "Prospective standardized pathology",
                            "HHSEC + HCT116/SW620 co-culture",
                            "Graded oxaliplatin & VEGF blockade",
                        ],
                    },
                ],
            },
        ],
    }


def main() -> int:
    proj_dir = pathlib.Path(
        sys.argv[1]
        if len(sys.argv) > 1
        else os.environ.get("CRC_SOS_PROJECT_DIR", str(SCRIPT_DIR.parent))
    )
    out_prefix = proj_dir / "figures" / "Graphical_Abstract"
    res = bsc.render_study_architecture(build_spec(proj_dir), out_prefix)
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
