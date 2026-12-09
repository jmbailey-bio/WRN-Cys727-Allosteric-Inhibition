# Conformational Bifurcation of the WRN Helicase Cys727 Allosteric Switch

Not yet passed internal AI review.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24933701.svg)](https://doi.org/10.5281/zenodo.24933701)
[![Source and artifact checks](https://github.com/jmbailey-bio/WRN-Cys727-Allosteric-Inhibition/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/WRN-Cys727-Allosteric-Inhibition/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Jacob M. Bailey · Independent Researcher · ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)  
**Zenodo Preprint DOI:** [10.5281/zenodo.24933701](https://doi.org/10.5281/zenodo.24933701)  
**Preprint:** [WRN_Cys727_Allosteric_Inhibition_Preprint.pdf](WRN_Cys727_Allosteric_Inhibition_Preprint.pdf) · [Markdown Source](WRN_Cys727_Allosteric_Inhibition_Preprint.md)

## Overview

This open-science repository contains all portable analysis scripts, live-fetched empirical CSV/JSON datasets, 300-DPI publication figures, and typeset preprint files for a multi-modal computational synthesis of human Werner syndrome RecQ helicase (WRN) allosteric inhibition across **14 crystal structures released in 2026 (1.37–3.22 Å)** from **four depositing structural biology teams spanning six discovery programs** (`MOMA Therapeutics` depositing `13DY` [Vividion/Roche VVD-214], `13EC`, `12KD`, `11KN`; `CHARM Therapeutics` depositing `9S1A`, `9S19`, `9S18` [Novartis HRO761], `9S17`, `9S1B` [GSK_WRN3]; `Nimbus Therapeutics` depositing `10AK`, `10AJ`, `10AP`; `GSK/SGC Frankfurt` depositing `9QBU`, `9QBV`).

### Key Quantitative Findings

1. **~130° RecA2 Conformational Bifurcation Across the Cys727 Hinge (`pdb_wrn_allosteric_sasa.py`):**
   * **State I — Near-Apo Lock (`13DY` VVD-214, `13EC` M0339, `9S17` Molecule 81, `12KD` Frag-1):** RecA2 rigid-body rotation `12.89–26.70°` vs. active-like `9S19` (`ATPγS+ssDNA`), BSA `313.72–453.99 Å²` (`83.02–91.56%` buried), pocket Jaccard `0.667–1.000` vs. `13DY` (`0.083–0.135` vs. `9S18`).
   * **State II — ~144° RecA2-Flipped Off-DNA Lock (`9S18` HRO761, `10AJ` Cpd 1, `10AK` 1.37 Å, `10AP`, `9S1B`, `11KN` MOMA-021, `9QBU`, `9QBV`):** Unifies both non-covalent and cyclic vinyl sulfone / elaborated acrylamide covalent inhibitors at `141.60–147.73°` RecA2 inversion (`40.14–44.37 Å` centroid shift), BSA `393.52–707.68 Å²` (`85.57–95.75%` buried), Jaccard `0.515–1.000` vs. `9S18`.
   * Validated via 960-point Shrake–Rupley SASA convergence (`+0.81 to +3.04 Å²`), split-occupancy `10AK` altloc-B sensitivity, and 4 two-copy ASU symmetry audits (including `9S1A` Cys727 SASA `82.83` vs. `45.64 Å²` and `9S17` `14.1°` RecA2 breathing).
2. **RecQ Paralog Uniqueness & 544-Variant ClinVar 3D Map (`wrn_clinvar_3d.csv`, `wrn_forensics_audit.json`):**
   * `Cys727` is strictly unique to WRN across all five human RecQ helicases (`BLM S854`, `RECQL4 G666`, `RECQL5 K217`, `RECQL T278`), alongside four additional WRN-unique consensus pocket contacts (`R711`, `D731`, `I852`, `T726` across all 18 `≥6/12` contacts).
   * Germline ClinVar variants include single-submitter unvalidated **`p.Cys727Arg` (`VCV002799461.3`)** and paralog-mimetic **`p.Gly729Ser` (`VCV001520427.7`)**; 3D geometry explains chemotype-selective acquired resistance at `L528S` (`3.43 Å` to `11KN` vs. `14.24–16.38 Å` from `9S18`/`10AK`; unmodeled in `13DY`/`9S19`) and `F730L` (`2.86–3.40 Å` to State II vs. `7.03 Å` distal from State I `13DY`).
3. **8-Quarter Official FDA CDER FAERS & DailyMed Label Audit (`faers_msih_ici_safety_analysis.py`):**
   * Across **2,893,356 FDA-deduplicated cases (`2024Q4–2026Q3`)**, tumor-matched colorectal-only (`CRC_Only`, `DUAL_NIVO_IPI n = 153` vs. single-agent anti-PD-1 `n = 472`) disproportionality shows FDR-significant reporting odds for **endocrinopathy/hypophysitis (`ROR 4.58 [2.28–9.20]`, BH `q = 1.45 × 10⁻⁴`)** and **immune hepatitis (`ROR 2.64 [1.33–5.23]`, BH `q = 2.84 × 10⁻²`)**, reinforced by the concomitant-partner-filtered `No_Lenvatinib_No_CarboPacli` stratum (`Hepatitis ROR 3.72`, `Colitis ROR 2.97`, `Endocrinopathy ROR 2.07`) and pooled CRC/endometrial/MSI-H hepatitis (`n = 5,959`; `ROR 3.72 [2.17–6.37]`, BH `q = 2.10 × 10⁻⁴`), with null non-irAE comparators (`Alopecia`, `Nausea/Vomiting`). *(Spontaneous FAERS disproportionality reflects relative reporting odds rather than clinical incidence or causal risk.)*
4. **Clinical Pipeline & Genetic Constraint (`clinical_genetics_wrn_audit.py`):**
   * **8 verified interventional WRN inhibitor trials** across 7 clinical agents (`RO7589831`, `HRO761`, `GSK4418959/IDE275`, `NDI-219216`, `MOMA-341`, `EIK1005`, `DES-1357`; 137 actual and 934 estimated participants; **5 explicit PD-1/ICI arms plus 1 generic "Immunotherapy" arm [`NCT06974110`, MOMA-341]**).
   * Live Open Targets Platform v4 gnomAD constraint across all 5 human RecQ helicases (`WRN` LOEUF `0.945`, `BLM 0.832`, `RECQL4 1.401`, `RECQL5 1.016`, `RECQL 1.169` vs. Lynch MMR `MLH1 0.528`, `MSH2 0.593`).
5. **Eight Unsynthesized, Unassayed Resistance-Aware Analog Hypotheses (`validate_wrn_analogs_rdkit.py`):**
   * **Series A (`WRN-COV-1..4`):** Cyclic vinyl sulfone (`10AK`), reactivity-modulated α-fluoroacrylamide (`9QBU`, `brenk_alerts = 1`, retaining 2 `Cys727.Sγ < 2.50 Å` contacts), and State-I `F730L`-sparing acyclic vinyl sulfone (`13DY`, inheriting VVD-214's `4-aryloxypyrimidine` latent S<sub>N</sub>Ar motif) matched pairs (`0` refit clashes excl. `Sγ`, `βC–Sγ 2.64–2.88 Å`, `PAINS = 0`, `0` halo/sulfonyl-S<sub>N</sub>Ar alerts).
   * **Series B (`WRN-NC-1..4`):** `Cys727`-independent `9S18` HRO761 probes (`WRN-NC-3`/`4` framed explicitly as Veber-TPSA `≤ 140 Å²` vs. H-bond/water-network affinity trade-off probes), achieving `0` clashes on `WT`, `C727A`, and `C727S` (`2–6` clashes on extended-rotamer `C727R`).

## Repository Structure & Reproducibility

All scripts use relative paths (`Path(__file__).resolve().parent`) and cache remote downloads under `.cache/` (gitignored). Reproduce the full pipeline with `uv` and Python 3.12:

```bash
uv run --python 3.12 --with rdkit --with numpy --with scipy --with pandas --with matplotlib --with pillow --with markdown --with pymupdf --with certifi --with requests pdb_wrn_allosteric_sasa.py
uv run --python 3.12 --with rdkit --with numpy --with scipy --with pandas --with certifi --with requests validate_wrn_analogs_rdkit.py
uv run --python 3.12 --with requests --with certifi clinical_genetics_wrn_audit.py
uv run --python 3.12 --with requests --with certifi faers_msih_ici_safety_analysis.py
uv run --python 3.12 --with rdkit --with numpy --with pandas --with matplotlib --with pillow make_wrn_figures.py
uv run --python 3.12 --with markdown --with pymupdf build_pdf.py
```

## Figures

* `figures/Figure1_WRN_Covalent_vs_NonCovalent_Allosteric_Locking.png`
* `figures/Figure2_RecQ_Paralog_Conservation_and_Werner_3D.png`
* `figures/Figure3_MSIH_ICI_FAERS_and_WRN_Trial_Pipeline.png`
* `figures/Figure4_WRN_Allosteric_Analogs_RDKit.png`

## Citation

See [CITATION.cff](CITATION.cff). Released under the [MIT License](LICENSE).
