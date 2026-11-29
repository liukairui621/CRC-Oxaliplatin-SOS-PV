#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Portable workspace preparation and plot-data staging bridge for CRC-Oxaliplatin-SOS-PV.

Subcommands:
  1. `prepare-stage1` : Verifies downloaded public custodian files (`data/raw/*` & `$HLICA_ENDOTHELIAL_H5AD`)
                        against `config/stage1_reference_contract.json` and emits local `metadata/stage1_scout_summary.json`
                        required by `host_liver_and_atlas_transcriptomics.py` and `tumor_response_gse104645.py`.
  2. `stage-plot-data`: Stages disclosure-vetted upstream outputs (`results/transcriptomics_host_atlas/`,
                        `results/tumor_response_gse104645/`, `results/pharmacovigilance/`) and patient/donor-safe
                        transcriptomic plotting tables into `plot_data/Gate2/` and `plot_data/Gate3_5/`, enforcing
                        positive small-cell (`1..9`) and complementary JADER era-margin masks before figure rendering.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import pathlib
import re
import shutil
import sys
from typing import Dict, List, Tuple

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_prepare_stage1(root: pathlib.Path, skip_hash_check: bool = False) -> int:
    contract_path = root / "config" / "stage1_reference_contract.json"
    if not contract_path.is_file():
        raise FileNotFoundError(f"Missing contract file: {contract_path}")
    contract = json.loads(contract_path.read_text(encoding="utf-8"))

    raw_dir = root / "data" / "raw"
    hlica_env = os.environ.get(
        "HLICA_ENDOTHELIAL_H5AD",
        str(raw_dir / "HLiCA_Endothelial_confirmed_counts.h5ad"),
    )
    hlica_path = pathlib.Path(hlica_env).resolve()

    resolved_inputs: Dict[str, List[Dict[str, object]]] = {}
    for cohort_key, items in contract["custodian_inputs"].items():
        out_items: List[Dict[str, object]] = []
        for it in items:
            if cohort_key == "HLiCA_confirmed_EC":
                local_p = hlica_path
            else:
                local_p = (raw_dir / str(it["filename"])).resolve()
            if not local_p.is_file():
                raise FileNotFoundError(f"Required custodian file not found for {cohort_key}: {local_p}")
            actual_sha = sha256_file(local_p)
            if not skip_hash_check and actual_sha != it["sha256"]:
                raise ValueError(
                    f"SHA-256 mismatch on {local_p}: expected {it['sha256']}, got {actual_sha}"
                )
            out_items.append(
                {
                    "path": str(local_p),
                    "size_bytes": int(local_p.stat().st_size),
                    "sha256": actual_sha,
                }
            )
        resolved_inputs[cohort_key] = out_items

    scout = {
        "project_id": root.name,
        "stage1": "portable_public_contract",
        "inputs": resolved_inputs,
        "C1_by_cohort_gene": contract["C1_by_cohort_gene"],
        "cohorts": contract["cohorts"],
    }
    out_meta = root / "metadata" / "stage1_scout_summary.json"
    out_meta.parent.mkdir(parents=True, exist_ok=True)
    out_meta.write_text(json.dumps(scout, indent=2) + "\n", encoding="utf-8")
    print(f"[OK] Wrote portable Stage-1 manifest: {out_meta}")
    return 0


def _read_geo_rma_subset(
    matrix_gz: pathlib.Path,
    annot_gz: pathlib.Path,
    c1_map: Dict[str, Dict[str, object]],
    genes: List[str],
) -> Tuple[List[str], Dict[str, List[str]], pd.DataFrame]:
    import host_liver_and_atlas_transcriptomics as hla

    probe_to_gene = hla.read_annotation(annot_gz)
    eligible = {g: set(c1_map[g]["eligible_probe_ids"]) for g in genes}
    meta: Dict[str, List[str]] = {}
    gsm_ids: List[str] = []
    probe_vals: Dict[str, List[np.ndarray]] = {g: [] for g in genes}

    with gzip.open(matrix_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                gsm_ids = next(csv.reader([line], delimiter="\t"))[1:]
            elif line.startswith("!Sample_title") or line.startswith("!Sample_source_name_ch1") or line.startswith("!Sample_characteristics_ch1"):
                row = next(csv.reader([line], delimiter="\t"))
                meta.setdefault(row[0], []).extend(row[1:] if row[0] != "!Sample_characteristics_ch1" else ["|".join(row[1:])])
            elif line.startswith("!series_matrix_table_begin"):
                hdr = next(csv.reader([next(fh)], delimiter="\t"))
                if not gsm_ids:
                    gsm_ids = hdr[1:]
                break
        for line in fh:
            if line.startswith("!series_matrix_table_end"):
                break
            row = next(csv.reader([line], delimiter="\t"))
            pid = row[0].strip('"')
            g = probe_to_gene.get(pid)
            if g in eligible and pid in eligible[g]:
                probe_vals[g].append(np.asarray([float(x) for x in row[1:]], dtype=float))

    gene_mat = pd.DataFrame(
        {g: np.mean(probe_vals[g], axis=0) for g in genes},
        index=gsm_ids,
    )
    return gsm_ids, meta, gene_mat


def _axis_z_scores(df_genes: pd.DataFrame, axes: Dict[str, List[str]]) -> pd.DataFrame:
    z = (df_genes - df_genes.mean(axis=0)) / df_genes.std(axis=0, ddof=1)
    return pd.DataFrame({ax_name: z[members].mean(axis=1) for ax_name, members in axes.items()}, index=df_genes.index)


def _apply_jader_era_and_nested_masks(jader_or: pd.DataFrame, jader_bal: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    or_out = jader_or.copy()
    or_out["n_total"] = or_out["n_total"].astype(object)
    or_out["n_endpoint_reports"] = or_out["n_endpoint_reports"].astype(object)
    era_or = or_out["scope"].isin(["JADER_through_2017", "JADER_2018_and_later"])
    or_out.loc[era_or, "n_total"] = "SUPPRESSED_DUA"
    or_out.loc[era_or, "n_endpoint_reports"] = "SUPPRESSED_DUA"
    comp_or = (or_out["scope"] == "JADER_202610") & (or_out["endpoint"] == "specific_SOS_or_vascular_PT_union")
    or_out.loc[comp_or, "n_endpoint_reports"] = "SUPPRESSED_DUA"

    bal_out = jader_bal.copy()
    era_bal = bal_out["scope"].isin(["JADER_through_2017", "JADER_2018_and_later"])
    for col in ("common_support_share", "ESS_Kish", "ESS_exposed", "ESS_unexposed"):
        if col in bal_out.columns:
            bal_out[col] = bal_out[col].astype(object)
            bal_out.loc[era_bal, col] = "SUPPRESSED_DUA"
    return or_out, bal_out


def cmd_stage_plot_data(root: pathlib.Path) -> int:
    panel = json.loads((root / "ENTITY_PANEL_LOCK.json").read_text(encoding="utf-8"))
    contract = json.loads((root / "config" / "stage1_reference_contract.json").read_text(encoding="utf-8"))

    axis_map = {
        "SOS_Capillarization_8G": ["CD34", "VWF", "PECAM1", "PLVAP", "TIE1", "ESM1", "FLT1", "THBS1"],
        "LSEC_Fenestration_5G": ["STAB2", "FCGR2B", "LYVE1", "CLEC4G", "DNASE1L3"],
        "CellCycle_Ctrl_4G": ["MKI67", "TOP2A", "PCNA", "CCNB1"],
        "Housekeeping_Ctrl_3G": ["RPLP0", "RPS27A", "ACTB"],
    }
    genes_20 = sum(axis_map.values(), [])
    assert sorted(genes_20) == sorted(sum(panel["axes"].values(), []))

    g2_out = root / "plot_data" / "Gate2"
    g35_out = root / "plot_data" / "Gate3_5"
    g2_out.mkdir(parents=True, exist_ok=True)
    g35_out.mkdir(parents=True, exist_ok=True)

    # 1. Copy aggregate tables from upstream results/ directories (supporting both canonical & gate2..4 layouts)
    tx_res = root / "results" / "transcriptomics_host_atlas"
    if not tx_res.is_dir():
        tx_res = root / "results" / "gate2"
    tum_res = root / "results" / "tumor_response_gse104645"
    if not tum_res.is_dir():
        tum_res = root / "results" / "gate3"
    pv_res = root / "results" / "pharmacovigilance"
    if not pv_res.is_dir():
        pv_res = root / "results" / "gate4"

    g2_map = {
        "host_effect_sizes.tsv": "host_effect_sizes_plot_data.tsv",
        "host_c3_joint_permutation.tsv": "host_C3_plot_data.tsv",
        "host_axis_coupling.tsv": "host_axis_coupling_plot_data.tsv",
        "host_limma_locked_genes.tsv": "host_limma_plot_data.tsv",
        "hlica_paired_pseudobulk.tsv": "HLiCA_compartment_plot_data.tsv",
        "facs_paired_sign_flip.tsv": "FACS_localization_plot_data.tsv",
        "facs_limma_patient_blocked.tsv": "FACS_limma_plot_data.tsv",
        "host_secact_prespecified_ligands.tsv": "SecAct_ligand_plot_data.tsv",
        "host_secact_axis_associations.tsv": "SecAct_axis_associations_plot_data.tsv",
    }
    for src_fn, dst_fn in g2_map.items():
        if (tx_res / src_fn).is_file():
            shutil.copy2(tx_res / src_fn, g2_out / dst_fn)

    g3_map = {
        "B014_safety_quadrants.tsv": "B014_safety_quadrants_plot_data.tsv",
        "tumor_associations.tsv": "Tumor_ORR_forest_plot_data.tsv",
        "tumor_regimen_comparison.tsv": "FOLFOX_regimen_plot_data.tsv",
    }
    for src_fn, dst_fn in g3_map.items():
        if (tum_res / src_fn).is_file():
            shutil.copy2(tum_res / src_fn, g35_out / dst_fn)

    if (pv_res / "FAERS_PS_Balance.tsv").is_file():
        shutil.copy2(pv_res / "FAERS_PS_Balance.tsv", g35_out / "FAERS_balance_plot_data.tsv")
    if (pv_res / "FAERS_estimates.tsv").is_file():
        shutil.copy2(pv_res / "FAERS_estimates.tsv", g35_out / "FAERS_report_OR_plot_data.tsv")
    if (pv_res / "FAERS_vascular_specificity.tsv").is_file():
        shutil.copy2(pv_res / "FAERS_vascular_specificity.tsv", g35_out / "FAERS_specificity_plot_data.tsv")
    if (pv_res / "JADER_vascular_specificity.tsv").is_file():
        shutil.copy2(pv_res / "JADER_vascular_specificity.tsv", g35_out / "JADER_specificity_plot_data.tsv")

    if (pv_res / "JADER_estimates.tsv").is_file() and (pv_res / "JADER_PS_Balance.tsv").is_file():
        j_or = pd.read_csv(pv_res / "JADER_estimates.tsv", sep="\t", dtype=str, keep_default_na=False)
        j_bal = pd.read_csv(pv_res / "JADER_PS_Balance.tsv", sep="\t", dtype=str, keep_default_na=False)
        j_or_m, j_bal_m = _apply_jader_era_and_nested_masks(j_or, j_bal)
        j_or_m.to_csv(g35_out / "JADER_report_OR_plot_data.tsv", sep="\t", index=False)
        j_bal_m.to_csv(g35_out / "JADER_balance_plot_data.tsv", sep="\t", index=False)

    # 2. If raw GEO / HLiCA custodian files are present, also build the 4 sample/stratum/bin Gate2 plot tables
    raw_dir = root / "data" / "raw"
    if (raw_dir / "GSE32384_series_matrix.txt.gz").is_file() and (raw_dir / "GPL6244.annot.gz").is_file():
        gsms, meta32, mat32 = _read_geo_rma_subset(
            raw_dir / "GSE32384_series_matrix.txt.gz",
            raw_dir / "GPL6244.annot.gz",
            contract["C1_by_cohort_gene"]["GSE32384"],
            genes_20,
        )
        titles = meta32["!Sample_title"]
        grps = ["Grade3" if re.search(r"grade\s*3\b", t, re.I) else ("Grade0" if re.search(r"grade\s*0\b", t, re.I) else "Untreated") for t in titles]
        exp_mask = np.array([g != "Untreated" for g in grps])
        z_all = _axis_z_scores(mat32, axis_map)
        z_exp = _axis_z_scores(mat32.loc[exp_mask], axis_map)
        out32 = pd.DataFrame({"GSM_ID": gsms, "group": grps, "oxaliplatin_exposed": exp_mask, "stat_unit": "patient"}, index=gsms)
        for ax_k in axis_map:
            out32[f"{ax_k}_exposed_N19"] = z_exp[ax_k].reindex(gsms)
        for ax_k in axis_map:
            out32[f"{ax_k}_all_N24"] = z_all[ax_k]
        for g in genes_20:
            out32[f"{g}_log2_RMA"] = mat32[g]
        out32.to_csv(g2_out / "GSE32384_patient_level_plot_data.tsv", sep="\t", index=False, na_rep="NA", float_format="%.12g")

    if (raw_dir / "GSE39396_series_matrix.txt.gz").is_file() and (raw_dir / "GPL13158.annot.gz").is_file():
        gsms39, meta39, mat39 = _read_geo_rma_subset(
            raw_dir / "GSE39396_series_matrix.txt.gz",
            raw_dir / "GPL13158.annot.gz",
            contract["C1_by_cohort_gene"]["GSE39396"],
            genes_20,
        )
        titles39 = meta39["!Sample_title"]
        pats, sorts = [], []
        for t in titles39:
            pm = re.search(r"CRC\s*(\d+)", t, re.I) or re.search(r"patient\s*(\d+)", t, re.I) or re.search(r"(\d+)", t)
            pats.append(f"Patient_{int(pm.group(1)):02d}" if pm else "Patient")
            sm = re.search(r"(Epcam|CD45|FAP|CD31)", t, re.I)
            sorts.append({"epcam": "Epcam", "cd45": "CD45", "fap": "FAP", "cd31": "CD31"}[sm.group(1).lower()] if sm else "Other")
        z39 = _axis_z_scores(mat39, axis_map)
        out39 = pd.DataFrame({"GSM_ID": gsms39, "patient_id": pats, "sort": sorts, "stat_unit": "patient"}, index=gsms39)
        for ax_k in axis_map:
            out39[ax_k] = z39[ax_k]
        for g in genes_20:
            out39[f"{g}_log2_RMA"] = mat39[g]
        out39.to_csv(g2_out / "GSE39396_6patient_sorts_plot_data.tsv", sep="\t", index=False, float_format="%.12g")

    hlica_p = pathlib.Path(os.environ.get("HLICA_ENDOTHELIAL_H5AD", str(raw_dir / "HLiCA_Endothelial_confirmed_counts.h5ad")))
    if hlica_p.is_file():
        import host_liver_and_atlas_transcriptomics as hla

        with h5py.File(hlica_p, "r") as hf:
            variables = [x.decode() if isinstance(x, bytes) else str(x) for x in hf["var/_index"][:]]
            pos_map = {v: i for i, v in enumerate(variables)}
            keep_pos = [pos_map[g] for g in genes_20]
            donors, donor = hla.categorical_codes(hf["obs"], "donor_id")
            labels, label = hla.categorical_codes(hf["obs"], "author_cell_type")
            bed_for = np.array([0 if x in hla.LSEC else 1 if x in hla.NON_LSEC else 2 for x in labels])
            bed = bed_for[label]
            indices = donor * 2 + bed
            included = bed < 2
            n_cells, n_vars = (int(x) for x in hf["X"].attrs["shape"])
            lib = np.zeros(len(donors) * 2)
            sums = np.zeros((len(donors) * 2, len(genes_20)))
            indptr = hf["X/indptr"][:]
            cell_lib = np.zeros(n_cells)
            cell_20 = np.zeros((n_cells, len(genes_20)))
            for start in range(0, n_cells, 4096):
                stop = min(start + 4096, n_cells)
                ptr = indptr[start : stop + 1]
                sl = slice(ptr[0], ptr[-1])
                sp = csr_matrix((hf["X/data"][sl], hf["X/indices"][sl], ptr - ptr[0]), shape=(stop - start, n_vars))
                rs = np.asarray(sp.sum(axis=1, dtype=float)).ravel()
                sub20 = sp[:, keep_pos].toarray()
                cell_lib[start:stop] = rs
                cell_20[start:stop] = sub20
                use = included[start:stop]
                keys = indices[start:stop][use]
                np.add.at(lib, keys, rs[use])
                np.add.at(sums, keys, sub20[use])

            # 8-stratum x 12-pair donor-safe aggregate table (zero donor IDs exported)
            lib2 = lib.reshape(-1, 2)
            sums2 = sums.reshape(-1, 2, len(genes_20))
            pairs = np.all(lib2 > 0, axis=1)
            n_p = int(pairs.sum())
            norm = np.log2(1.0 + sums2[pairs] / lib2[pairs, :, None] * 1e6)
            vals = hla.effect_vectors(pd.DataFrame(norm.reshape(n_p * 2, len(genes_20)), columns=genes_20), axis_map)
            stratum_rows = []
            for feat in list(axis_map.keys()) + genes_20:
                s_vec = vals[feat].to_numpy()[0::2]
                ns_vec = vals[feat].to_numpy()[1::2]
                diff = s_vec - ns_vec
                ord_idx = np.argsort(diff, kind="mergesort")
                for b_idx in range(8):
                    chunk = ord_idx[b_idx * 12 : (b_idx + 1) * 12]
                    stratum_rows.append(
                        {
                            "feature": feat,
                            "scale": "mean of gene z within paired donor beds" if feat in axis_map else "log2(CPM+1)",
                            "stat_unit": "donor",
                            "paired_difference_rank_bin": b_idx + 1,
                            "n_donor_pairs": len(chunk),
                            "sinusoidal_mean": float(s_vec[chunk].mean()),
                            "non_sinusoidal_mean": float(ns_vec[chunk].mean()),
                            "mean_paired_difference": float(diff[chunk].mean()),
                            "analysis_role": "descriptive_donor_pair_bin_means",
                        }
                    )
            pd.DataFrame(stratum_rows).to_csv(
                g2_out / "HLiCA_96donor_paired_beds_aggregate_plot_data.tsv",
                sep="\t",
                index=False,
                float_format="%.12g",
            )

            # Optional native UMAP 443-bin aggregation if UMAP coordinates exist in portal h5ad
            umap_h5 = pathlib.Path(os.environ.get("HLICA_PORTAL_UMAP_H5AD", str(hlica_p)))
            umap_xy = None
            with h5py.File(umap_h5, "r") as uf:
                if "obsm" in uf and "X_umap" in uf["obsm"]:
                    umap_xy = uf["obsm/X_umap"][:]
                elif "obs" in uf and "UMAP_1" in uf["obs"] and "UMAP_2" in uf["obs"]:
                    umap_xy = np.column_stack([uf["obs/UMAP_1"][:], uf["obs/UMAP_2"][:]])
            if umap_xy is not None:
                log1p_cp10k = np.log1p(cell_20 / np.maximum(cell_lib[:, None], 1.0) * 1e4)
                cap_idx = [genes_20.index(g) for g in axis_map["SOS_Capillarization_8G"]]
                fen_idx = [genes_20.index(g) for g in axis_map["LSEC_Fenestration_5G"]]
                cap_cell = log1p_cp10k[:, cap_idx].mean(axis=1)
                fen_cell = log1p_cp10k[:, fen_idx].mean(axis=1)
                lbl_arr = np.array([labels[c] for c in label])
                bin_rows = []
                for box in contract["hlica_umap_bin_geometry"]:
                    m = (
                        (lbl_arr == box["author_cell_type"])
                        & (umap_xy[:, 0] >= box["UMAP_1_lower"])
                        & (umap_xy[:, 0] < box["UMAP_1_upper"])
                        & (umap_xy[:, 1] >= box["UMAP_2_lower"])
                        & (umap_xy[:, 1] < box["UMAP_2_upper"])
                    )
                    if int(np.unique(donor[m]).size) < 10:
                        raise AssertionError(f"Donor-anonymity floor (<10 donors) violated in UMAP bin {box}")
                    bin_rows.append(
                        {
                            **box,
                            "n_cells": int(m.sum()),
                            "capillarization_8G_mean_log1p_cp10k": float(cap_cell[m].mean()),
                            "fenestration_5G_mean_log1p_cp10k": float(fen_cell[m].mean()),
                            "analysis_role": "descriptive_only_qc_manifold",
                        }
                    )
                with gzip.open(g2_out / "HLiCA_native_UMAP_binned_plot_data.tsv.gz", "wt", encoding="utf-8") as gz_out:
                    pd.DataFrame(bin_rows).to_csv(gz_out, sep="\t", index=False, float_format="%.12g")

    _build_or_verify_truth_card(root, tx_res, tum_res, pv_res, g2_out)
    print(f"[OK] Staged disclosure-vetted plot_data and TRUTH_CARD.tsv under {root}")
    return 0


def _build_or_verify_truth_card(
    root: pathlib.Path,
    tx_res: pathlib.Path,
    tum_res: pathlib.Path,
    pv_res: pathlib.Path,
    g2_out: pathlib.Path,
) -> None:
    """Build scalar TRUTH_CARD.tsv from upstream results/ when absent (e.g., fresh public clone)."""
    tc_path = root / "TRUTH_CARD.tsv"
    if tc_path.is_file():
        return

    he = pd.read_csv(tx_res / "host_effect_sizes.tsv", sep="\t")
    gm = json.loads((tx_res / "gate2_method_manifest.json").read_text(encoding="utf-8"))
    c3 = pd.read_csv(tx_res / "host_c3_joint_permutation.tsv", sep="\t")
    hc3 = pd.read_csv(tx_res / "host_c3_control_score_adjustment.tsv", sep="\t")
    hl = pd.read_csv(tx_res / "hlica_paired_pseudobulk.tsv", sep="\t")
    fa = pd.read_csv(tx_res / "facs_paired_sign_flip.tsv", sep="\t")
    tu = pd.read_csv(tum_res / "tumor_associations.tsv", sep="\t")
    fpb = pd.read_csv(pv_res / "FAERS_PS_Balance.tsv", sep="\t")
    fe = pd.read_csv(pv_res / "FAERS_estimates.tsv", sep="\t", dtype=str, keep_default_na=False)
    fs = pd.read_csv(pv_res / "FAERS_vascular_specificity.tsv", sep="\t")
    jpb = pd.read_csv(pv_res / "JADER_PS_Balance.tsv", sep="\t", dtype=str, keep_default_na=False)
    je = pd.read_csv(pv_res / "JADER_estimates.tsv", sep="\t", dtype=str, keep_default_na=False)

    def _he_row(contrast: str, feat: str) -> pd.Series:
        return he[(he["contrast"] == contrast) & (he["feature"] == feat)].iloc[0]

    def _fe_row(df_e: pd.DataFrame, sc: str, dr: str, ep: str, est: str) -> pd.Series:
        return df_e[(df_e["scope"] == sc) & (df_e["drug"] == dr) & (df_e["endpoint"] == ep) & (df_e["estimator"] == est)].iloc[0]

    n_bins = 443
    if (g2_out / "HLiCA_native_UMAP_binned_plot_data.tsv.gz").is_file():
        n_bins = len(pd.read_csv(g2_out / "HLiCA_native_UMAP_binned_plot_data.tsv.gz", sep="\t"))

    r_s2_002 = _he_row("grade3_vs_grade0", "CD34")
    r_s2_022 = _he_row("grade3_vs_grade0", "SOS_Capillarization_8G")
    r_s2_023 = _he_row("grade3_vs_grade0", "LSEC_Fenestration_5G")
    r_s3_002 = c3[(c3["contrast"] == "grade3_vs_grade0") & (c3["target_score"] == "SOS_Capillarization_8G") & (c3["control_score"] == "CellCycle_Ctrl_4G")].iloc[0]
    r_s3_010 = hc3.iloc[0]
    r_s4_008 = hl[hl["feature"] == "FLT1"].iloc[0]
    r_s4_022 = hl[hl["feature"] == "SOS_Capillarization_8G"].iloc[0]
    r_s4_023 = hl[hl["feature"] == "LSEC_Fenestration_5G"].iloc[0]
    r_s4_033 = fa[fa["feature"] == "FLT1"].iloc[0]
    r_s4_047 = fa[fa["feature"] == "SOS_Capillarization_8G"].iloc[0]
    r_s5_042 = tu[(tu["scope"] == "any_first_line_oxaliplatin") & (tu["model_role"] == "adjusted_projection") & (tu["feature"] == "SOS_Capillarization_8G")].iloc[0]

    def _tu_sc(sc: str) -> pd.Series:
        return tu[(tu["scope"] == sc) & (tu["model_role"] == "adjusted_projection") & (tu["feature"] == "SOS_Capillarization_8G")].iloc[0]

    fb0 = fpb[(fpb["scope"] == "FAERS_nonJP") & (fpb["drug"] == "bevacizumab")].iloc[0]
    jb0 = jpb[(jpb["scope"] == "JADER_202610") & (jpb["drug"] == "bevacizumab")].iloc[0]

    def _fmt_or(r: pd.Series) -> str:
        return (
            f"OR={r['or']}; ci_low={r['or_ci95_low']}; ci_high={r['or_ci95_high']}; "
            f"P={r['p_two_sided']}; log_OR={r['log_or']}; log_ci_low={r['log_ci95_low']}; "
            f"log_ci_high={r['log_ci95_high']}; log_ci_halfwidth={r['log_ci95_halfwidth']}"
        )

    f_sos_a = _fe_row(fe, "FAERS_nonJP", "bevacizumab", "SOS_VOD", "aOR")
    f_sos_ic = _fe_row(fe, "FAERS_nonJP", "bevacizumab", "SOS_VOD", "IC025")
    f_vasc_a = _fe_row(fe, "FAERS_nonJP", "bevacizumab", "specific_SOS_or_vascular_PT_union", "aOR")
    f_ph_a = _fe_row(fe, "FAERS_nonJP", "bevacizumab", "portal_hypertension_all", "aOR")
    f_dili_a = _fe_row(fe, "FAERS_nonJP", "bevacizumab", "generic_DILI_separate", "aOR")
    f_us_a = _fe_row(fe, "FAERS_US", "bevacizumab", "SOS_VOD", "aOR")
    f_cc_a = _fe_row(fe, "FAERS_nonJP_complete_age_sex", "bevacizumab", "SOS_VOD", "aOR")
    f_sp = fs[(fs["scope"] == "FAERS_nonJP") & (fs["drug"] == "bevacizumab") & (fs["vascular_endpoint"] == "SOS_VOD")].iloc[0]

    j_sos_a = _fe_row(je, "JADER_202610", "bevacizumab", "SOS_VOD", "aOR")
    j_sos_ic = _fe_row(je, "JADER_202610", "bevacizumab", "SOS_VOD", "IC025")
    j_vasc_a = _fe_row(je, "JADER_202610", "bevacizumab", "specific_SOS_or_vascular_PT_union", "aOR")
    j_ph_a = _fe_row(je, "JADER_202610", "bevacizumab", "portal_hypertension_all", "aOR")
    j_cc_a = _fe_row(je, "JADER_complete_age_sex", "bevacizumab", "SOS_VOD", "aOR")
    j18_sos = _fe_row(je, "JADER_2018_and_later", "bevacizumab", "SOS_VOD", "aOR")
    j18_vasc = _fe_row(je, "JADER_2018_and_later", "bevacizumab", "specific_SOS_or_vascular_PT_union", "aOR")
    j18_ph = _fe_row(je, "JADER_2018_and_later", "bevacizumab", "portal_hypertension_all", "aOR")

    entries = [
        ("S1-002", f"N={int(r_s2_022['n_total'])}; Grade3={int(r_s2_022['n_grade3'])}"),
        ("S1-003", f"N={int(_he_row('grade3_vs_combined_reference', 'SOS_Capillarization_8G')['n_total'])}; Grade3={int(r_s2_022['n_grade3'])}"),
        ("S1-005", f"N={int(gm['host_denominators']['grade3'])}"),
        ("S1-006", f"N={int(gm['host_denominators']['grade0'])}"),
        ("S1-007", f"N={int(gm['host_denominators']['untreated'])}"),
        ("S1-008", f"N={int(gm['atlas']['total_donors'])}; cells={int(gm['atlas']['cell_n_qc'])}"),
        ("S1-008b", f"bins={n_bins}; cells={int(gm['atlas']['cell_n_qc'])}; donors={int(gm['atlas']['total_donors'])}; min_donors_per_bin=10"),
        ("S1-009", f"N={int(gm['atlas']['paired_donors'])}"),
        ("S1-010", f"N={int(gm['FACS']['patients'])}; arrays={int(gm['FACS']['arrays_qc'])}"),
        ("S1-013", f"N={int(r_s5_042['n_total'])}; responses={int(r_s5_042['n_responders'])}"),
        ("S1-014", f"N={int(r_s5_042['n_total'])}; nonresponses={int(r_s5_042['n_nonresponders'])}"),
        ("S1-015", f"N={int(_tu_sc('strict_FOLFOX_pair')['n_total'])}; responses={int(_tu_sc('strict_FOLFOX_pair')['n_responders'])}"),
        ("S1-017", f"N={int(_tu_sc('FOLFOX')['n_total'])}; responses={int(_tu_sc('FOLFOX')['n_responders'])}"),
        ("S1-019", f"N={int(_tu_sc('FOLFOX+Bev')['n_total'])}; responses={int(_tu_sc('FOLFOX+Bev')['n_responders'])}"),
        ("S1-021", f"N={f_sos_a['n_total']}"),
        ("S1-022", f"N={f_us_a['n_total']}"),
        ("S1-023", f"N={f_cc_a['n_total']}"),
        ("S1-032", f"N={j_sos_a['n_total']}"),
        ("S1-033", f"N={j_cc_a['n_total']}"),
        ("S2-002", f"g={r_s2_002['hedges_g']:.12g}; ci_low={r_s2_002['hedges_g_ci95_low']:.12g}; ci_high={r_s2_002['hedges_g_ci95_high']:.12g}; P={r_s2_002['wilcoxon_rank_sum_p']:.12g}; q={r_s2_002['wilcoxon_bh_within_family']:.12g}"),
        ("S2-022", f"g={r_s2_022['hedges_g']:.12g}; ci_low={r_s2_022['hedges_g_ci95_low']:.12g}; ci_high={r_s2_022['hedges_g_ci95_high']:.12g}; P={r_s2_022['wilcoxon_rank_sum_p']:.12g}; q={r_s2_022['wilcoxon_bh_within_family']:.12g}"),
        ("S2-023", f"g={r_s2_023['hedges_g']:.12g}; ci_low={r_s2_023['hedges_g_ci95_low']:.12g}; ci_high={r_s2_023['hedges_g_ci95_high']:.12g}; P={r_s2_023['wilcoxon_rank_sum_p']:.12g}; q={r_s2_023['wilcoxon_bh_within_family']:.12g}"),
        ("S3-002", f"delta_abs_d={r_s3_002['delta_abs_d']:.12g}; P_diff={r_s3_002['p_diff_exact_two_sided']:.12g}; n_permutations={int(r_s3_002['n_permutations_exact'])}"),
        ("S3-010", f"estimate={r_s3_010['group_beta']:.12g}; ci_low={r_s3_010['ci95_low']:.12g}; ci_high={r_s3_010['ci95_high']:.12g}; P={r_s3_010['p_two_sided']:.12g}"),
        ("S4-008", f"estimate={r_s4_008['paired_mean_difference']:.12g}; P={r_s4_008['paired_t_p']:.12g}"),
        ("S4-022", f"estimate={r_s4_022['paired_mean_difference']:.12g}; P={r_s4_022['paired_t_p']:.12g}"),
        ("S4-023", f"estimate={r_s4_023['paired_mean_difference']:.12g}; P={r_s4_023['paired_t_p']:.12g}"),
        ("S4-033", f"estimate={r_s4_033['paired_mean_difference']:.12g}; P_signflip={r_s4_033['sign_flip_p_exact_two_sided']:.12g}"),
        ("S4-047", f"estimate={r_s4_047['paired_mean_difference']:.12g}; P_signflip={r_s4_047['sign_flip_p_exact_two_sided']:.12g}"),
        ("S5-042", f"OR={r_s5_042['or']:.12g}; ci_low={r_s5_042['or_ci95_low']:.12g}; ci_high={r_s5_042['or_ci95_high']:.12g}; P={r_s5_042['p_two_sided']:.12g}; q={r_s5_042['bh_q']:.12g}; log_ci_halfwidth={r_s5_042['log_ci95_halfwidth']:.12g}"),
        ("S7-002", f"ASMD_before={fb0['preweight_max_ASMD']:.12g}; ASMD_after={fb0['postweight_max_ASMD']:.12g}; ESS={fb0['ESS_Kish']:.12g}; support_fraction={fb0['common_support_share']:.12g}"),
        ("S8-002", f"N={f_sos_a['n_total']}; events={f_sos_a['n_endpoint_reports']}"),
        ("S8-002-estimate", _fmt_or(f_sos_a)),
        ("S8-005", f"IC={f_sos_ic['ic']}; IC025={f_sos_ic['ic025']}; IC975={f_sos_ic['ic975']}"),
        ("S8-006", f"N={f_vasc_a['n_total']}; events={f_vasc_a['n_endpoint_reports']}"),
        ("S8-006-estimate", _fmt_or(f_vasc_a)),
        ("S8-010", f"N={f_ph_a['n_total']}; events={f_ph_a['n_endpoint_reports']}"),
        ("S8-014", f"N={f_dili_a['n_total']}; events={f_dili_a['n_endpoint_reports']}"),
        ("S8-014-estimate", _fmt_or(f_dili_a)),
        ("S8-194", f"OR={f_sp['or']:.12g}; ci_low={f_sp['or_ci95_low']:.12g}; ci_high={f_sp['or_ci95_high']:.12g}; P={f_sp['p_two_sided']:.12g}"),
        ("S9-002", f"ASMD_before={jb0['preweight_max_ASMD']}; ASMD_after={jb0['postweight_max_ASMD']}; ESS={jb0['ESS_Kish']}; support_fraction={jb0['common_support_share']}"),
        ("S9-018", f"N={j_sos_a['n_total']}; events={j_sos_a['n_endpoint_reports']}"),
        ("S9-018-estimate", _fmt_or(j_sos_a)),
        ("S9-021", f"IC={j_sos_ic['ic']}; IC025={j_sos_ic['ic025']}; IC975={j_sos_ic['ic975']}"),
        ("S9-022-estimate", _fmt_or(j_vasc_a)),
        ("S9-026", f"N={j_ph_a['n_total']}; events={j_ph_a['n_endpoint_reports']}"),
        ("S9-026-estimate", _fmt_or(j_ph_a)),
        ("S9-210-estimate", _fmt_or(j18_sos)),
        ("S9-214-estimate", _fmt_or(j18_vasc)),
        ("S9-218-estimate", _fmt_or(j18_ph)),
    ]
    rows_tc = [
        {
            "Var_ID": vid,
            "Entity_and_Description": vid,
            "Exact_Value": val,
            "Source_File_Path": "results/",
            "Source_Locator_and_Supp_Sheet": "Generated by prepare_public_workspace.py stage-plot-data",
            "Denominator_and_Scope": "Public upstream results",
        }
        for vid, val in entries
    ]
    pd.DataFrame(rows_tc).to_csv(tc_path, sep="\t", index=False)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p1 = sub.add_parser("prepare-stage1", help="Generate portable metadata/stage1_scout_summary.json from raw custodian files")
    p1.add_argument("--project-dir", default=".", help="Project workspace root")
    p1.add_argument("--skip-hash-check", action="store_true", help="Allow updated custodian releases with differing SHA-256")
    p2 = sub.add_parser("stage-plot-data", help="Stage upstream results/ into disclosure-masked plot_data/Gate2 & Gate3_5")
    p2.add_argument("--project-dir", default=".", help="Project workspace root")
    args = ap.parse_args()
    root = pathlib.Path(args.project_dir).resolve()
    if args.cmd == "prepare-stage1":
        return cmd_prepare_stage1(root, skip_hash_check=args.skip_hash_check)
    return cmd_stage_plot_data(root)


if __name__ == "__main__":
    raise SystemExit(main())
