# CRC-Oxaliplatin-SOS-PV

Reproducible statistical modeling, propensity score diagnostics, negative-control specificity evaluation, and publication figure rendering code for:

> **Bevacizumab Co-Reporting and Oxaliplatin-Associated Hepatic Sinusoidal Injury: Cross-Registry Pharmacovigilance Diagnostics with Hypothesis-Generating Transcriptomics**  
> Weirun Chen, Yipei Huang, Kairui Liu, and Yaobin He*  
> Department of Abdominal Surgery, The Second Affiliated Hospital of Guangzhou University of Chinese Medicine, Guangzhou, P.R. China

---

## Repository Structure

- `config/meddra_and_drug_definitions.json` — Exact English and Japanese MedDRA Preferred Term lookup lists (exact SOS/VOD, vascular liver injury composite, portal hypertension, and general DILI negative control), drug stem regular expressions (oxaliplatin, bevacizumab, statins, ACEi/ARBs, antiplatelets, and ursodeoxycholic acid), and colorectal cancer indication filters.
- `config/gene_panels.json` — Pre-specified 20-gene HGNC transcriptomic panel definitions (8-gene continuous-endothelial capillarization score, 7-gene sensitivity subscore omitting `FLT1`, 5-gene LSEC fenestration score, 4-gene cell-cycle control panel, 3-gene housekeeping control panel, and 5 secreted vascular ligands).
- `scripts/pv_lexicon_and_quarters.py` — Quarterly FAERS archive scanner, case-version deduplication, and drug/indication/MedDRA term matchers.
- `scripts/pv_cohort_builder.py` — Within-registry exposure-cohort assembly for FAERS excluding Japanese and unspecified occurrence countries (`N = 22,663`) and Japanese JADER (`N = 12,539`) prior to opening reaction tables.
- `scripts/statistical_estimators.py` — Deterministic multivariable Firth Jeffreys-penalized logistic regression, maximum-likelihood logistic regression, design rank checks, and Benjamini–Hochberg multiplicity control.
- `scripts/firth_penalized_glm.R` — Reference `brglm2` mean-bias-reduced binomial regression helper.
- `scripts/pv_iptw_and_disproportionality.py` — Pre-outcome propensity score estimation (13 indicators in full cohorts and United States FAERS, 11 in complete age/sex subsets, and 12 in 2018-onward JADER), stabilized IPTW (`HC1` sandwich variance), crude ROR, fixed Gamma–Poisson shrinkage (`IC` / `IC025` / `IC975`), and within-report paired influence-function covariance tests against general DILI.
- `scripts/pv_disclosure_control.py` — Positive small-cell (`1..9`, preserving true/structural zeros `0`) and complementary marginal subgroup suppression for exported pharmacovigilance tables.
- `scripts/host_liver_and_atlas_transcriptomics.py` — Independent patient-level differential expression, exact noncentral *t* confidence intervals, simultaneous 92,378-allocation patient-label permutations (`GSE32384`), paired healthy donor endothelial pseudobulk contrasts (`HLiCA`, `N = 96`), and paired sorted tumor cell-fraction contrasts (`GSE39396`, `N = 6`).
- `scripts/limma_and_secact_inference.R` — Moderated *t*-tests (`limma`) and bulk secreted ligand signature activity inference (`SecAct`).
- `scripts/tumor_response_gse104645.py` — Multivariable logistic regression of first-line oxaliplatin tumor objective response (`GSE104645`, `N = 113` overall and `N = 97` two-regimen FOLFOX subset).
- `scripts/plot_Figure_1.R` .. `scripts/plot_Figure_4.R` — Modular R publication figure scripts (`ggplot2`, `patchwork`, `ComplexHeatmap`, `ggforce`, and vendored `scripts/lib/sci_pub_plot_primitives.R`).
- `scripts/render_graphical_abstract.py` — Pure-code vector `Graphical_Abstract.{svg,pdf,png}` generator (`scripts/lib/bio_schematic_composer.py` + CC0 vector icons in `scripts/assets/svg_bioicons/`).

---

## Public Data Provenance (Zero Restricted Data Redistributed)

In compliance with data custody and privacy terms, row-level records from FAERS, JADER, and HLiCA are **not** redistributed in this repository. Obtain raw public files directly from their custodians:

1. **FAERS (2013Q1–2026Q3, 55 quarterly archives)**: U.S. FDA Adverse Event Reporting System Quarterly Data Files (https://www.fda.gov/drugs/fda-adverse-event-monitoring-system-aems/faers-quarterly-data-files-documentation). Place archives under `$PV_DATA_ROOT/FAERS/`.
2. **JADER (October 2026 release)**: PMDA Japanese Adverse Drug Event Report database (https://www.pmda.go.jp/safety/info-services/drugs/adr-info/suspected-adr/0005.html). Place `pmdacasereport202610.zip` under `$PV_DATA_ROOT/JADER/`.
3. **NCBI Gene Expression Omnibus (GEO)**: Download series matrices and platform annotations for `GSE32384` (`GPL6244`), `GSE39396` (`GPL13158`), and `GSE104645` (`GPL6480`) from https://www.ncbi.nlm.nih.gov/geo/ into `data/raw/`.
4. **Human Liver Cell Atlas (HLiCA) endothelial dataset**: Download `HLiCA_Endothelial_confirmed_counts.h5ad` from curated portal project 1045 (https://www.celltype.info/project/1045) and set `HLICA_ENDOTHELIAL_H5AD`.

---

## Software Requirements

- **Python >= 3.10**: `numpy`, `pandas`, `scipy`, `scikit-learn`, `h5py`, `cairosvg` (or `rsvg-convert` for PNG/PDF vector conversion)
- **R >= 4.3**: `limma`, `SecAct`, `brglm2`, `ggplot2`, `patchwork`, `ComplexHeatmap`, `circlize`, `ggforce`, `ggrepel`, `ggdist`, `magick`, `scales`, `dplyr`, `tidyr`, `readr`

## Reproducing Analyses and Figures

### 1. Upstream Statistical & Disclosure-Control Pipeline
Run from a workspace populated with the raw custodian files listed above to generate disclosure-vetted tabular outputs under `results/` (matching the published `Supplementary_Tables.xlsx` workbook):

```bash
export PV_DATA_ROOT=/path/to/public_pv_archives
export HLICA_ENDOTHELIAL_H5AD=/path/to/HLiCA_Endothelial_confirmed_counts.h5ad

python3 scripts/host_liver_and_atlas_transcriptomics.py  # invokes limma_and_secact_inference.R via Rscript
python3 scripts/tumor_response_gse104645.py
python3 scripts/pv_iptw_and_disproportionality.py
python3 scripts/pv_disclosure_control.py
```

### 2. Figure & Graphical Abstract Rendering from a Prepared Project Workspace
The modular figure scripts read disclosure-vetted plotting tables under `$CRC_SOS_PROJECT_DIR/plot_data/` (`Gate2/` and `Gate3_5/`, exported from the upstream `results/` tables above) together with the scalar reference index `$CRC_SOS_PROJECT_DIR/TRUTH_CARD.tsv` (whose published entries correspond 1:1 to `Supplementary_Tables.xlsx`). Point `CRC_SOS_PROJECT_DIR` to the prepared project workspace root (rather than an empty clone directory lacking `plot_data/` and `TRUTH_CARD.tsv`):

```bash
export CRC_SOS_PROJECT_DIR=/path/to/prepared_project_workspace

Rscript scripts/plot_Figure_1.R "$CRC_SOS_PROJECT_DIR"
Rscript scripts/plot_Figure_2.R "$CRC_SOS_PROJECT_DIR"
Rscript scripts/plot_Figure_3.R "$CRC_SOS_PROJECT_DIR"
Rscript scripts/plot_Figure_4.R "$CRC_SOS_PROJECT_DIR"
python3 scripts/render_graphical_abstract.py "$CRC_SOS_PROJECT_DIR"
```

## License

Released under the MIT License (see `LICENSE`).
