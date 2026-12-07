#!/usr/bin/env python3
"""RDKit Physicochemical, IUPAC Ring-Graph, CIP Stereocenter, and 3D ETKDGv3/MMFF94 Kabsch
Overlay Validation of 12 Co-Resolved 2026 WRN Crystal Ligands (Adducts & Free Parents) and
8 Unsynthesized, Unassayed, Resistance-Aware Allosteric WRN Analog Hypotheses.

100% portable: zero hardcoded local user paths; reads cached RCSB files from .cache/.
"""

from __future__ import annotations

import csv
import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np
import requests
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, FilterCatalog, GraphDescriptors, QED, rdFMCS, rdMolDescriptors
from scipy.optimize import minimize

from pdb_wrn_allosteric_sasa import AA3_TO_1, kabsch, parse_atom_sites, rotation_angle_deg

RDLogger.DisableLog("rdApp.*")

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache"
PDB_DIR = CACHE_DIR / "pdb"
CHEMCOMP_DIR = CACHE_DIR / "chemcomp"
CHEMCOMP_DIR.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "jmbailey-bio-open-science/1.0"})

# Filter catalogs (PAINS + Brenk) + explicit SNAr SMARTS (hard electrophilic halo/sulfonylpyrimidines + latent aryloxypyrimidines)
_pains_params = FilterCatalog.FilterCatalogParams()
_pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
CAT_PAINS = FilterCatalog.FilterCatalog(_pains_params)

_brenk_params = FilterCatalog.FilterCatalogParams()
_brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
CAT_BRENK = FilterCatalog.FilterCatalog(_brenk_params)

SNAR_HALO_SULFONYL_SMARTS = [
    ("2-halopyrimidine", Chem.MolFromSmarts("[F,Cl,Br,I]c1ncccn1")),
    ("4-halopyrimidine", Chem.MolFromSmarts("[F,Cl,Br,I]c1ncncc1")),
    ("2-halopyridine", Chem.MolFromSmarts("[F,Cl,Br,I]c1ccccn1")),
    ("2-sulfonylpyrimidine", Chem.MolFromSmarts("[SX4](=O)(=O)c1ncccn1")),
    ("4-sulfonylpyrimidine", Chem.MolFromSmarts("[SX4](=O)(=O)c1ncncc1")),
]
SNAR_LATENT_ARYLOXY_SMARTS = [
    ("2-aryloxypyrimidine", Chem.MolFromSmarts("[O;X2]([c])c1ncccn1")),
    ("4-aryloxypyrimidine", Chem.MolFromSmarts("[O;X2]([c])c1ncncc1")),
]
BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*)]")

# 12 Co-resolved WRN ligands paired with their intact free reactive parent chemotypes
BENCHMARK_SPECS: list[dict[str, Any]] = [
    {
        "pdb_id": "13DY", "comp_id": "X1L", "name": "VVD-214 (RO7589831)", "class": "Covalent_Acyclic_VS",
        "free_parent_smiles": "CC(F)(F)c1ncc(C(=O)N[C@H](/C=C/S(C)(=O)=O)C2CC2)c(Oc2ccccc2)n1",
    },
    {
        "pdb_id": "13EC", "comp_id": "A1DFG", "name": "M0339", "class": "Covalent_Acyclic_VS",
        "free_parent_smiles": "CC(F)(F)c1ccc(C(=O)N[C@H](/C=C/S(C)(=O)=O)C2CC2)nc1Oc1ccccc1",
    },
    {
        "pdb_id": "12KD", "comp_id": "A1DCK", "name": "Frag-1", "class": "Covalent_Acrylamide",
        "free_parent_smiles": "C=CC(=O)N(c1ccccc1)c1ccc(Br)cc1",
    },
    {
        "pdb_id": "11KN", "comp_id": "A1DHG", "name": "MOMA-021", "class": "Covalent_Acrylamide",
        "free_parent_smiles": "C=CC(=O)N1CCc2nn(-c3ccc(C4CC4)cc3O)c3c2[C@H](C1)N(C(=O)c1cnc(C(F)(F)F)cc1N)CC3",
    },
    {
        "pdb_id": "9S1B", "comp_id": "A1JKU", "name": "GSK_WRN3", "class": "Covalent_Cyclic_VS",
        "free_parent_smiles": "O=C(N[C@H]1CS(=O)(=O)C=C1)c1cc(O)c(-c2ccccc2)[nH]c1=O",
    },
    {
        "pdb_id": "9S18", "comp_id": "YHC", "name": "HRO761", "class": "NonCovalent_Allosteric",
        "free_parent_smiles": None,  # Intact non-covalent drug
    },
    {
        "pdb_id": "9S17", "comp_id": "A1JKV", "name": "Molecule 81", "class": "Covalent_Acyclic_VS",
        "free_parent_smiles": "CC[C@@H]1CCN(C(=O)N[C@@H](C)/C=C/S(C)(=O)=O)[C@@H](c2ccccc2)C1",
    },
    {
        "pdb_id": "10AK", "comp_id": "A1C4L", "name": "Nimbus Cpd 4", "class": "Covalent_Cyclic_VS",
        "free_parent_smiles": "O=C(Cc1ccc(-n2cccc2)cc1)N(Cc1ccccc1)[C@H]1CS(=O)(=O)C=C1",
    },
    {
        "pdb_id": "10AJ", "comp_id": "A1C4J", "name": "Nimbus Cpd 1", "class": "NonCovalent_Allosteric",
        "free_parent_smiles": None,  # Intact non-covalent precursor
    },
    {
        "pdb_id": "10AP", "comp_id": "A1C4O", "name": "Nimbus Cpd 26", "class": "Covalent_Cyclic_VS",
        "free_parent_smiles": "CO[C@@H](C(=O)N(Cc1ccnc(C(C)(C)O)c1)[C@H]1CS(=O)(=O)C=C1)c1ccc(-c2ccc(F)c(F)c2)cc1F",
    },
    {
        "pdb_id": "9QBU", "comp_id": "A1I5L", "name": "GSK5819992 ((S)-27)", "class": "Covalent_Acrylamide",
        "free_parent_smiles": "C=CC(=O)N1CCN(C(=O)Cc2ccc(C(F)(F)F)cc2)C[C@H]1C(=O)N1CC2(CCC2)C1",
    },
    {
        "pdb_id": "9QBV", "comp_id": "A1I5F", "name": "GSK4766470 ((R)-11)", "class": "Covalent_Acrylamide",
        "free_parent_smiles": "C=CC(=O)N1CCN(C(=O)Cc2ccc(C(F)(F)F)cc2)C[C@H]1C",
    },
]

# 8 Unsynthesized, Unassayed, Resistance-Aware Allosteric WRN Analog Hypotheses
ANALOG_SPECS: list[dict[str, Any]] = [
    # Series A: Tunable Cys727 Covalent Allosteric Matched Pairs (10AK 1.37 A State-II & 13DY VVD-214 State-I)
    {
        "analog_id": "WRN-COV-1",
        "series": "Series_A_Covalent_Cys727",
        "template_pdb": "10AK",
        "template_chain": "A",
        "template_comp": "A1C4L",
        "conformational_state": "State_II_RecA2_Flipped",
        "chemotype_label": "(R)-Pyridin-4-ylmethyl cyclic vinyl sulfone (10AK polarity-matched hypothesis)",
        "warhead_type": "2,3-dihydrothiophene 1,1-dioxide (cyclic vinyl sulfone)",
        "smiles": "O=C(Cc1ccc(-n2cccc2)cc1)N(Cc1ccncc1)[C@H]1CS(=O)(=O)C=C1",
        "electrophile_beta_smarts": "[CH1]=[CH1]S(=O)(=O)",
        "electrophile_beta_idx_in_smarts": 0,
        "expected_heterocycles": ["1H-pyrrole", "pyridine", "2,3-dihydrothiophene-1,1-dioxide"],
        "design_intent": "Untested computational hypothesis: replace solvent-exposed N-benzyl (C13 SASA 21.89 A2) on 1.37 A 10AK with pyridin-4-ylmethyl to lower cLogP while preserving (R)-cyclic vinyl sulfone alignment to Cys727 SG.",
    },
    {
        "analog_id": "WRN-COV-2",
        "series": "Series_A_Covalent_Cys727",
        "template_pdb": "10AK",
        "template_chain": "A",
        "template_comp": "A1C4L",
        "conformational_state": "State_II_RecA2_Flipped",
        "chemotype_label": "(R)-5-Methyl cyclic vinyl sulfone + pyridin-4-ylmethyl (10AK attenuated-warhead hypothesis)",
        "warhead_type": "5-methyl-2,3-dihydrothiophene 1,1-dioxide (alpha-Me cyclic vinyl sulfone)",
        "smiles": "CC1=C[C@@H](N(Cc2ccncc2)C(=O)Cc2ccc(-n3cccc3)cc2)CS1(=O)=O",
        "electrophile_beta_smarts": "[CH1]=[C](C)S(=O)(=O)",
        "electrophile_beta_idx_in_smarts": 0,
        "expected_heterocycles": ["1H-pyrrole", "pyridine", "2,3-dihydrothiophene-1,1-dioxide"],
        "design_intent": "Untested computational hypothesis: alpha-methyl substitution on the 10AK cyclic vinyl sulfone to test steric/electronic thiol-reactivity tuning without perturbing beta-carbon trajectory toward Cys727 SG. Note: introduces a new alpha-stereocenter (potential diastereomeric adduct mixture) upon Cys727 conjugate addition.",
    },
    {
        "analog_id": "WRN-COV-3",
        "series": "Series_A_Covalent_Cys727",
        "template_pdb": "9QBU",
        "template_chain": "A",
        "template_comp": "A1I5L",
        "conformational_state": "State_II_RecA2_Flipped",
        "chemotype_label": "(S)-Azetidine-capped reactivity-modulated alpha-fluoroacrylamide piperazine (9QBU matched-pair hypothesis)",
        "warhead_type": "reactivity-modulated alpha-fluoroacrylamide",
        "smiles": "C=C(F)C(=O)N1CCN(C(=O)Cc2ccc(C(F)(F)F)cc2)C[C@H]1C(=O)N1CCC1",
        "electrophile_beta_smarts": "[CH2]=[C](F)C(=O)N",
        "electrophile_beta_idx_in_smarts": 0,
        "expected_heterocycles": ["piperazine", "azetidine"],
        "design_intent": "Untested computational hypothesis: replace GSK5819992 (9QBU, 2.10 A) unsubstituted acrylamide with reactivity-modulated alpha-fluoroacrylamide and compact spiro-heptane cap to azetidine (-22.07 Da, 449.47 -> 427.40 Da, lower cLogP) in State II. Transparently carries brenk_alerts=1 (Michael_acceptor_1) and retains 2 full-complex contacts <2.50 A against Cys727.SG (alpha-C 2.304 A, alpha-F 2.409 A, closer to the thiolate than electrophilic beta-C at 2.68 A), requiring acrylamide dihedral relaxation for productive Burgi-Dunitz attack.",
    },
    {
        "analog_id": "WRN-COV-4",
        "series": "Series_A_Covalent_Cys727",
        "template_pdb": "13DY",
        "template_chain": "AAA",
        "template_comp": "X1L",
        "conformational_state": "State_I_NearApo_F730L_Sparing",
        "chemotype_label": "(S,E)-Alpha-methyl vinyl sulfone VVD-214 pyrimidine-5-carboxamide (13DY State-I hypothesis)",
        "warhead_type": "(E)-alpha-methyl acyclic vinyl sulfone",
        "smiles": "CC(F)(F)c1ncc(C(=O)N[C@H](/C=C(C)/S(C)(=O)=O)C2CC2)c(Oc2ccccc2)n1",
        "electrophile_beta_smarts": "[CH1]=[C](C)S(=O)(=O)",
        "electrophile_beta_idx_in_smarts": 0,
        "expected_heterocycles": ["pyrimidine"],
        "design_intent": "Untested computational hypothesis: State-I near-apo (F730L-distal 7.03 A) VVD-214 (13DY) matched pair adding an alpha-methyl group to the (E)-vinyl sulfone warhead to probe thiol-reactivity tuning while retaining State-I conformational selectivity. Note: inherits VVD-214's 4-aryloxypyrimidine motif (latent SNAr-susceptible leaving group requiring thiol-stability testing) and introduces a new alpha-stereocenter (potential diastereomeric adduct mixture) upon Cys727 conjugate addition.",
    },
    # Series B: Cys727-Independent Non-Covalent Allosteric Hypotheses (9S18 HRO761 2.00 A State-II)
    {
        "analog_id": "WRN-NC-1",
        "series": "Series_B_NonCovalent_C727_Independent",
        "template_pdb": "9S18",
        "template_chain": "A",
        "template_comp": "YHC",
        "conformational_state": "State_II_RecA2_Flipped",
        "chemotype_label": "Saturated tetrahydro-2H-pyran-4-yl HRO761 analog (alkene-removed hypothesis)",
        "warhead_type": "Non-covalent allosteric",
        "smiles": "CCc1c(N2CCN(C(=O)c3ncnc(C)c3O)CC2)c(=O)n2nc(C3CCOCC3)nc2n1CC(=O)Nc1ccc(C(F)(F)F)cc1Cl",
        "electrophile_beta_smarts": "",
        "electrophile_beta_idx_in_smarts": -1,
        "expected_heterocycles": ["[1,2,4]triazolo[1,5-a]pyrimidin-7-one", "piperazine", "pyrimidine", "tetrahydro-2H-pyran"],
        "design_intent": "Untested computational hypothesis: saturate solvent-exposed 3,6-dihydro-2H-pyran olefin of HRO761 (O31 SASA 15.40 A2) to tetrahydro-2H-pyran-4-yl to remove alkene liability while preserving Cys727-independent State-II binding.",
    },
    {
        "analog_id": "WRN-NC-2",
        "series": "Series_B_NonCovalent_C727_Independent",
        "template_pdb": "9S18",
        "template_chain": "A",
        "template_comp": "YHC",
        "conformational_state": "State_II_RecA2_Flipped",
        "chemotype_label": "Tetrahydro-2H-pyran-4-yl + 2-fluoro-4-(trifluoromethyl)phenyl HRO761 analog",
        "warhead_type": "Non-covalent allosteric",
        "smiles": "CCc1c(N2CCN(C(=O)c3ncnc(C)c3O)CC2)c(=O)n2nc(C3CCOCC3)nc2n1CC(=O)Nc1ccc(C(F)(F)F)cc1F",
        "electrophile_beta_smarts": "",
        "electrophile_beta_idx_in_smarts": -1,
        "expected_heterocycles": ["[1,2,4]triazolo[1,5-a]pyrimidin-7-one", "piperazine", "pyrimidine", "tetrahydro-2H-pyran"],
        "design_intent": "Untested computational hypothesis: combine THP saturation with ortho-Cl to ortho-F aniline swap (-16.45 Da, -0.51 cLogP) to lower lipophilicity and test C727A/C727S steric invariance. Explicit trade-off: forfeits HRO761's crystallographic Cl23...F730.O (2.865 A) halogen-bond contact.",
    },
    {
        "analog_id": "WRN-NC-3",
        "series": "Series_B_NonCovalent_C727_Independent",
        "template_pdb": "9S18",
        "template_chain": "A",
        "template_comp": "YHC",
        "conformational_state": "State_II_RecA2_Flipped",
        "chemotype_label": "Tetrahydro-2H-pyran-4-yl + des-hydroxy 6-methylpyrimidine-4-carbonyl Veber-TPSA trade-off probe",
        "warhead_type": "Non-covalent allosteric",
        "smiles": "CCc1c(N2CCN(C(=O)c3cc(C)ncn3)CC2)c(=O)n2nc(C3CCOCC3)nc2n1CC(=O)Nc1ccc(C(F)(F)F)cc1Cl",
        "electrophile_beta_smarts": "",
        "electrophile_beta_idx_in_smarts": -1,
        "expected_heterocycles": ["[1,2,4]triazolo[1,5-a]pyrimidin-7-one", "piperazine", "pyrimidine", "tetrahydro-2H-pyran"],
        "design_intent": "Untested Veber-TPSA vs. affinity trade-off probe: remove 5-hydroxy on pyrimidine-4-carbonyl (O49 SASA 9.38 A2) plus THP saturation to bring TPSA below Veber 140 A2 ceiling (160.08 -> 139.85 A2) and reduce HBD (2 -> 1), deliberately sacrificing HRO761's direct 2.84 A O49...Gly827.N H-bond, two bridging crystallographic waters (HOH1191 2.86 A, HOH1151 2.95 A), and 3.00 A intramolecular O49...O41 amide H-bond (explaining 1.741 A overlay RMSD).",
    },
    {
        "analog_id": "WRN-NC-4",
        "series": "Series_B_NonCovalent_C727_Independent",
        "template_pdb": "9S18",
        "template_chain": "A",
        "template_comp": "YHC",
        "conformational_state": "State_II_RecA2_Flipped",
        "chemotype_label": "C5-Methyl + THP + 2-fluoro-4-CF3 + 6-methylpyrimidine-4-carbonyl compact Veber-TPSA trade-off probe",
        "warhead_type": "Non-covalent allosteric",
        "smiles": "Cc1c(N2CCN(C(=O)c3cc(C)ncn3)CC2)c(=O)n2nc(C3CCOCC3)nc2n1CC(=O)Nc1ccc(C(F)(F)F)cc1F",
        "electrophile_beta_smarts": "",
        "electrophile_beta_idx_in_smarts": -1,
        "expected_heterocycles": ["[1,2,4]triazolo[1,5-a]pyrimidin-7-one", "piperazine", "pyrimidine", "tetrahydro-2H-pyran"],
        "design_intent": "Untested Veber-TPSA vs. affinity trade-off probe: integrated MW/TPSA/cLogP reduction (-44.46 Da vs HRO761; TPSA 139.85 A2; cLogP 2.95) trimming C5-ethyl to C5-methyl alongside THP, 2-F aniline, and des-hydroxy pyrimidine for Cys727-independent allostery, deliberately sacrificing HRO761's direct 2.84 A O49...Gly827.N H-bond, two bridging waters (HOH1191 2.86 A, HOH1151 2.95 A), 3.00 A intramolecular O49...O41 H-bond, and Cl23...F730.O (2.865 A) halogen-bond contact.",
    },
]


def fetch_ccd(comp_id: str) -> dict[str, Any]:
    fp = CHEMCOMP_DIR / f"{comp_id}.json"
    if not fp.exists():
        time.sleep(0.12)
        r = SESSION.get(f"https://data.rcsb.org/rest/v1/core/chemcomp/{comp_id}", timeout=30)
        r.raise_for_status()
        fp.write_text(r.text, encoding="utf-8")
    return json.loads(fp.read_text(encoding="utf-8"))


def verify_ring_graph_iupac(mol: Chem.Mol) -> dict[str, Any]:
    """Programmatically verify ring sizes, aromaticity, and heteroatom counts directly from RDKit ring graph."""
    ri = mol.GetRingInfo()
    rings = []
    for atom_idxs in ri.AtomRings():
        syms = [mol.GetAtomWithIdx(i).GetSymbol() for i in atom_idxs]
        arom = all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in atom_idxs)
        rings.append({
            "size": len(atom_idxs),
            "aromatic": arom,
            "n_N": syms.count("N"),
            "n_O": syms.count("O"),
            "n_S": syms.count("S"),
        })
    snar_halo_sulf_hits = [label for label, pat in SNAR_HALO_SULFONYL_SMARTS if pat is not None and mol.HasSubstructMatch(pat)]
    snar_aryloxy_hits = [label for label, pat in SNAR_LATENT_ARYLOXY_SMARTS if pat is not None and mol.HasSubstructMatch(pat)]
    return {
        "rings": rings,
        "snar_halo_sulfonyl_alerts": snar_halo_sulf_hits,
        "snar_latent_aryloxy_alerts": snar_aryloxy_hits,
    }


def compute_rdkit_props(smiles: str) -> dict[str, Any]:
    mol_in = Chem.MolFromSmiles(smiles)
    if mol_in is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    can_smi = Chem.MolToSmiles(mol_in, isomericSmiles=True, canonical=True)
    # Re-parse canonical SMILES strictly BEFORE computing CIP stereocenters & descriptors
    mol = Chem.MolFromSmiles(can_smi)
    if mol is None:
        raise ValueError(f"Round-trip canonical SMILES failed: {can_smi}")
    can_rt = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    assert can_rt == can_smi, "Canonical SMILES round-trip mismatch"

    mw = round(float(Descriptors.MolWt(mol)), 2)
    clogp = round(float(Crippen.MolLogP(mol)), 2)
    tpsa = round(float(rdMolDescriptors.CalcTPSA(mol)), 2)
    hbd = int(rdMolDescriptors.CalcNumHBD(mol))
    hba = int(rdMolDescriptors.CalcNumHBA(mol))
    rotb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
    fsp3 = round(float(rdMolDescriptors.CalcFractionCSP3(mol)), 3)
    qed = round(float(QED.qed(mol)), 3)
    bertz = round(float(GraphDescriptors.BertzCT(mol)), 1)
    basic_n = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS)) if BASIC_AMINE_SMARTS else 0
    pains = len(CAT_PAINS.GetMatches(mol))
    brenk_matches = [m.GetDescription() for m in CAT_BRENK.GetMatches(mol)]
    lipinski_viol = int(mw > 500.0) + int(clogp > 5.0) + int(hbd > 5) + int(hba > 10)
    veber_pass = bool(tpsa <= 140.0 and rotb <= 10)
    cip = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    cip_str = ";".join(f"a{idx}:{cfg}" for idx, cfg in cip) if cip else "Achiral"
    ik = Chem.MolToInchiKey(mol)
    ring_audit = verify_ring_graph_iupac(mol)

    return {
        "mol": mol,
        "canonical_smiles": can_smi,
        "inchikey": ik,
        "mw": mw,
        "clogp": clogp,
        "tpsa": tpsa,
        "hbd": hbd,
        "hba": hba,
        "rotatable_bonds": rotb,
        "fsp3": fsp3,
        "qed": qed,
        "bertz_ct": bertz,
        "basic_amines": basic_n,
        "pains_alerts": pains,
        "brenk_alerts": len(brenk_matches),
        "brenk_descriptions": "; ".join(sorted(set(brenk_matches))) if brenk_matches else "None",
        "snar_halo_sulfonyl_alerts": len(ring_audit["snar_halo_sulfonyl_alerts"]),
        "snar_latent_aryloxy_alerts": len(ring_audit["snar_latent_aryloxy_alerts"]),
        "snar_latent_aryloxy_flags": "; ".join(ring_audit["snar_latent_aryloxy_alerts"]) if ring_audit["snar_latent_aryloxy_alerts"] else "None",
        "lipinski_violations": lipinski_viol,
        "veber_pass": veber_pass,
        "cip_stereocenters": cip_str,
        "ring_audit": ring_audit,
    }


def build_crystal_lig_mol(cif_path: Path, chain_id: str, comp_id: str, ccd_smiles: str) -> tuple[Chem.Mol, np.ndarray, list[dict[str, Any]]]:
    """Reconstruct crystal ligand RDKit Mol with exact crystal 3D coordinates using PDB bond distances + CCD template."""
    lines = cif_path.read_text(encoding="utf-8", errors="replace").splitlines()
    atoms, _ = parse_atom_sites(lines, alt_pref="A")
    prot_atoms = [a for a in atoms if a["group"] == "ATOM" and a["chain"] == chain_id and a["comp"] in AA3_TO_1]
    lig_atoms = [a for a in atoms if a["group"] == "HETATM" and a["chain"] == chain_id and a["comp"] == comp_id]

    rw = Chem.RWMol()
    for a in lig_atoms:
        at = Chem.Atom(a["el"].capitalize())
        at.SetProp("pdb_atom", a["atom"])
        rw.AddAtom(at)
    coords = np.array([[a["x"], a["y"], a["z"]] for a in lig_atoms], dtype=np.float64)
    # Infer connectivity by covalent radii sum + 0.45 A
    cov_r = {"C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "S": 1.05, "P": 1.07, "Cl": 1.02, "Br": 1.20, "I": 1.39}
    n = len(lig_atoms)
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(coords[i] - coords[j]))
            ri = cov_r.get(lig_atoms[i]["el"].capitalize(), 0.77)
            rj = cov_r.get(lig_atoms[j]["el"].capitalize(), 0.77)
            if 0.8 < d < ri + rj + 0.42:
                rw.AddBond(i, j, Chem.BondType.SINGLE)
    raw_mol = rw.GetMol()
    tpl = Chem.MolFromSmiles(ccd_smiles)
    mol_3d = AllChem.AssignBondOrdersFromTemplate(tpl, raw_mol)
    conf = Chem.Conformer(n)
    for i in range(n):
        conf.SetAtomPosition(i, coords[i].tolist())
    mol_3d.AddConformer(conf, assignId=True)
    Chem.SanitizeMol(mol_3d)
    return mol_3d, coords, prot_atoms


def build_rigid_mutants_9S18(prot_atoms: list[dict[str, Any]]) -> dict[str, np.ndarray]:
    """Build WT, C727A, C727S, and extended-rotamer C727R receptor coordinate arrays from 9S18."""
    wt_coords = np.array([[a["x"], a["y"], a["z"]] for a in prot_atoms], dtype=np.float64)
    c727_cb = np.array([[a["x"], a["y"], a["z"]] for a in prot_atoms if a["seq"] == 727 and a["atom"] == "CB"][0])
    c727_sg = np.array([[a["x"], a["y"], a["z"]] for a in prot_atoms if a["seq"] == 727 and a["atom"] == "SG"][0])
    c727_ca = np.array([[a["x"], a["y"], a["z"]] for a in prot_atoms if a["seq"] == 727 and a["atom"] == "CA"][0])

    # C727A: drop SG
    a_coords = np.array([[a["x"], a["y"], a["z"]] for a in prot_atoms if not (a["seq"] == 727 and a["atom"] == "SG")], dtype=np.float64)

    # C727S: place OG along CB->SG unit vector at 1.43 A from CB
    u_bs = (c727_sg - c727_cb) / np.linalg.norm(c727_sg - c727_cb)
    og_pos = c727_cb + 1.43 * u_bs
    s_coords = np.vstack([a_coords, og_pos[None, :]])

    # C727R: place canonical extended Arg side-chain atoms CG, CD, NE, CZ, NH1, NH2 protruding along CB->SG axis
    # Build orthonormal frame from CA->CB and CB->SG
    v1 = u_bs
    v_ca = (c727_cb - c727_ca) / np.linalg.norm(c727_cb - c727_ca)
    v2 = np.cross(v1, v_ca)
    v2 = v2 / np.linalg.norm(v2)
    v3 = np.cross(v1, v2)
    cg = c727_cb + 1.53 * v1
    cd = cg + 1.52 * (math.cos(math.radians(35.0)) * v1 + math.sin(math.radians(35.0)) * v3)
    ne = cd + 1.46 * v1
    cz = ne + 1.33 * (math.cos(math.radians(30.0)) * v1 - math.sin(math.radians(30.0)) * v3)
    nh1 = cz + 1.33 * (math.cos(math.radians(30.0)) * v1 + math.sin(math.radians(60.0)) * v3)
    nh2 = cz + 1.33 * (math.cos(math.radians(60.0)) * v1 - math.sin(math.radians(60.0)) * v3)
    r_coords = np.vstack([a_coords, np.vstack([cg, cd, ne, cz, nh1, nh2])])

    return {"WT": wt_coords, "C727A": a_coords, "C727S": s_coords, "C727R": r_coords}


def count_clashes(lig_coords: np.ndarray, rec_coords: np.ndarray, cutoff: float = 2.50, exclude_idx: set[int] | None = None) -> tuple[int, float]:
    """Count ligand heavy-atom pairs within cutoff of receptor heavy atoms (optionally excluding Cys727.SG for covalent pre-reactive geometry)."""
    if exclude_idx:
        mask = np.ones(len(rec_coords), dtype=bool)
        for ei in exclude_idx:
            mask[ei] = False
        rc = rec_coords[mask]
    else:
        rc = rec_coords
    d = np.linalg.norm(lig_coords[:, None, :] - rc[None, :, :], axis=2)
    min_d = float(np.min(d))
    # Count distinct severe protein-ligand heavy-atom pairs < cutoff
    n_pairs = int(np.sum(d < cutoff))
    return n_pairs, round(min_d, 3)


def bounded_rigid_refit(
    lig_coords: np.ndarray,
    rec_coords: np.ndarray,
    exclude_idx: set[int] | None = None,
    max_shift_A: float = 0.75,
    max_rot_deg: float = 10.0,
) -> tuple[np.ndarray, int, float, float, float]:
    """Bounded post-hoc rigid-body refit minimizing clashes < 2.50 A within <=0.75 A shift and <=10 deg rotation."""
    n0, md0 = count_clashes(lig_coords, rec_coords, cutoff=2.50, exclude_idx=exclude_idx)
    if n0 == 0:
        return lig_coords, 0, md0, 0.0, 0.0

    rc = np.delete(rec_coords, list(exclude_idx), axis=0) if exclude_idx else rec_coords
    cent = lig_coords.mean(axis=0)
    L0 = lig_coords - cent
    max_rot_rad = math.radians(max_rot_deg)

    def apply_x(x: np.ndarray) -> np.ndarray:
        tx, ty, tz, rx, ry, rz = x
        t = np.array([tx, ty, tz])
        tn = np.linalg.norm(t)
        if tn > max_shift_A:
            t = t * (max_shift_A / tn)
        ang = math.sqrt(rx * rx + ry * ry + rz * rz)
        if ang > max_rot_rad:
            scale = max_rot_rad / ang
            rx, ry, rz = rx * scale, ry * scale, rz * scale
            ang = max_rot_rad
        if ang > 1e-8:
            k = np.array([rx, ry, rz]) / ang
            K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
            R = np.eye(3) + math.sin(ang) * K + (1.0 - math.cos(ang)) * (K @ K)
        else:
            R = np.eye(3)
        return (L0 @ R.T) + cent + t

    def obj(x: np.ndarray) -> float:
        L = apply_x(x)
        d = np.linalg.norm(L[:, None, :] - rc[None, :, :], axis=2)
        pen = np.sum(np.maximum(0.0, 2.55 - d) ** 2)
        reg = 0.05 * float(np.sum(x[:3] ** 2) + np.sum(x[3:] ** 2))
        return float(pen) + reg

    res = minimize(obj, np.zeros(6), method="Powell", options={"maxiter": 250, "ftol": 1e-4})
    L_opt = apply_x(res.x)
    t_eff = L_opt.mean(axis=0) - cent
    R_eff, _, _ = kabsch(lig_coords, L_opt)
    shift_A = float(np.linalg.norm(t_eff))
    rot_deg = rotation_angle_deg(R_eff)
    n1, md1 = count_clashes(L_opt, rec_coords, cutoff=2.50, exclude_idx=exclude_idx)
    return L_opt, n1, md1, round(shift_A, 3), round(rot_deg, 2)


def main() -> None:
    print("[1/3] Computing RDKit benchmark descriptors (12 co-resolved WRN ligands: adducts + free parents)...")
    bench_rows = []
    ccd_cache: dict[str, dict[str, Any]] = {}
    for spec in BENCHMARK_SPECS:
        cid = spec["comp_id"]
        ccd = fetch_ccd(cid)
        ccd_cache[cid] = ccd
        bound_smi = ccd["rcsb_chem_comp_descriptor"]["SMILES_stereo"]

        # Bound adduct (or intact non-covalent)
        form_b = "NonCovalent_Intact" if spec["free_parent_smiles"] is None else "Bound_Covalent_Adduct"
        pb = compute_rdkit_props(bound_smi)
        bench_rows.append({
            "pdb_id": spec["pdb_id"],
            "comp_id": cid,
            "ligand_name": spec["name"],
            "binding_class": spec["class"],
            "graph_form": form_b,
            "mw": pb["mw"],
            "clogp": pb["clogp"],
            "tpsa": pb["tpsa"],
            "hbd": pb["hbd"],
            "hba": pb["hba"],
            "rotatable_bonds": pb["rotatable_bonds"],
            "fsp3": pb["fsp3"],
            "qed": pb["qed"],
            "bertz_ct": pb["bertz_ct"],
            "basic_amines": pb["basic_amines"],
            "pains_alerts": pb["pains_alerts"],
            "brenk_alerts": pb["brenk_alerts"],
            "brenk_descriptions": pb["brenk_descriptions"],
            "snar_halo_sulfonyl_alerts": pb["snar_halo_sulfonyl_alerts"],
            "snar_latent_aryloxy_alerts": pb["snar_latent_aryloxy_alerts"],
            "snar_latent_aryloxy_flags": pb["snar_latent_aryloxy_flags"],
            "lipinski_violations": pb["lipinski_violations"],
            "veber_pass": pb["veber_pass"],
            "cip_stereocenters": pb["cip_stereocenters"],
            "inchikey": pb["inchikey"],
            "canonical_smiles": pb["canonical_smiles"],
        })

        # Intact free reactive parent for covalent ligands
        if spec["free_parent_smiles"]:
            pf = compute_rdkit_props(spec["free_parent_smiles"])
            bench_rows.append({
                "pdb_id": spec["pdb_id"],
                "comp_id": cid,
                "ligand_name": f"{spec['name']} (free parent)",
                "binding_class": spec["class"],
                "graph_form": "Free_Reactive_Parent",
                "mw": pf["mw"],
                "clogp": pf["clogp"],
                "tpsa": pf["tpsa"],
                "hbd": pf["hbd"],
                "hba": pf["hba"],
                "rotatable_bonds": pf["rotatable_bonds"],
                "fsp3": pf["fsp3"],
                "qed": pf["qed"],
                "bertz_ct": pf["bertz_ct"],
                "basic_amines": pf["basic_amines"],
                "pains_alerts": pf["pains_alerts"],
                "brenk_alerts": pf["brenk_alerts"],
                "brenk_descriptions": pf["brenk_descriptions"],
                "snar_halo_sulfonyl_alerts": pf["snar_halo_sulfonyl_alerts"],
                "snar_latent_aryloxy_alerts": pf["snar_latent_aryloxy_alerts"],
                "snar_latent_aryloxy_flags": pf["snar_latent_aryloxy_flags"],
                "lipinski_violations": pf["lipinski_violations"],
                "veber_pass": pf["veber_pass"],
                "cip_stereocenters": pf["cip_stereocenters"],
                "inchikey": pf["inchikey"],
                "canonical_smiles": pf["canonical_smiles"],
            })

    with (BASE_DIR / "wrn_benchmarks_rdkit.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(bench_rows[0].keys()))
        w.writeheader()
        w.writerows(bench_rows)

    print("[2/3] Loading 3D crystal templates (10AK, 9QBU, 13DY, 9S18) & cross-state receptors (9S19, 9S1A)...")
    templates: dict[str, dict[str, Any]] = {}
    for pid, ch, cid in [("10AK", "A", "A1C4L"), ("9QBU", "A", "A1I5L"), ("13DY", "AAA", "X1L"), ("9S18", "A", "YHC")]:
        smi = ccd_cache[cid]["rcsb_chem_comp_descriptor"]["SMILES_stereo"]
        mol3d, lcoords, patoms = build_crystal_lig_mol(PDB_DIR / f"{pid}.cif", ch, cid, smi)
        pcoords = np.array([[a["x"], a["y"], a["z"]] for a in patoms], dtype=np.float64)
        sg_idxs = {i for i, a in enumerate(patoms) if a["seq"] == 727 and a["atom"] == "SG"}
        sg_coord = pcoords[next(iter(sg_idxs))]
        ca_map = {a["seq"]: np.array([a["x"], a["y"], a["z"]], dtype=np.float64) for a in patoms if a["atom"] == "CA"}
        templates[pid] = {
            "mol3d": mol3d,
            "lig_coords": lcoords,
            "prot_atoms": patoms,
            "prot_coords": pcoords,
            "sg_idxs": sg_idxs,
            "sg_coord": sg_coord,
            "ca_map": ca_map,
        }

    # Build 9S18 WT + C727A/C727S/C727R rigid mutant receptors
    mutants_9S18 = build_rigid_mutants_9S18(templates["9S18"]["prot_atoms"])

    # Load cross-state receptors 9S19 (active-like ATPgS+ssDNA) & 9S1A (apo) for cross-state clash audit
    cross_receptors: dict[str, dict[str, Any]] = {}
    for cpid in ("9S19", "9S1A"):
        lines = (PDB_DIR / f"{cpid}.cif").read_text(encoding="utf-8", errors="replace").splitlines()
        atoms, _ = parse_atom_sites(lines, alt_pref="A")
        patoms = [a for a in atoms if a["group"] == "ATOM" and a["chain"] == "A" and a["comp"] in AA3_TO_1]
        pcoords = np.array([[a["x"], a["y"], a["z"]] for a in patoms], dtype=np.float64)
        ca_map = {a["seq"]: np.array([a["x"], a["y"], a["z"]], dtype=np.float64) for a in patoms if a["atom"] == "CA"}
        cross_receptors[cpid] = {"prot_coords": pcoords, "ca_map": ca_map}

    # Precompute RecA1 Kabsch transforms from each template into 9S19 and 9S1A
    reca1_res_common = sorted(
        set(templates["10AK"]["ca_map"]) & set(templates["9QBU"]["ca_map"]) & set(templates["13DY"]["ca_map"])
        & set(templates["9S18"]["ca_map"]) & set(cross_receptors["9S19"]["ca_map"]) & set(cross_receptors["9S1A"]["ca_map"])
    )
    reca1_res = [r for r in reca1_res_common if 530 <= r <= 724]
    tpl_to_cross: dict[tuple[str, str], tuple[np.ndarray, np.ndarray]] = {}
    for tpid in ("10AK", "9QBU", "13DY", "9S18"):
        P_t = np.array([templates[tpid]["ca_map"][r] for r in reca1_res])
        for cpid in ("9S19", "9S1A"):
            Q_c = np.array([cross_receptors[cpid]["ca_map"][r] for r in reca1_res])
            R, t, _ = kabsch(P_t, Q_c)
            tpl_to_cross[(tpid, cpid)] = (R, t)

    print("[3/3] Running ETKDGv3 (200 conformers) + MMFF94 (eps=4.0 protein-interior dielectric) + Kabsch 3D superposition...")
    analog_rows = []
    audit_3d: dict[str, Any] = {
        "protocol": {
            "conformer_generator": "RDKit ETKDGv3 (numConfs=200, randomSeed=20261207, useSmallRingTorsions=True, pruneRmsThresh=0.25 for large 9S18 scaffolds)",
            "force_field": "MMFF94 (dielectric=4.0 protein-interior screening for flexible 9S18 macro-scaffolds; standard MMFF94 for compact Series A scaffolds; maxIters=400)",
            "clash_cutoff_A": 2.50,
            "covalent_clash_note": "Series A covalent hypotheses are evaluated as unreacted free-drug graphs (no covalent bond formed); severe clashes <2.50 A are reported both full-complex (all protein heavy atoms) and excluding Cys727.SG (pre-reactive nucleophilic approach), alongside exact electrophile beta-carbon to Cys727.SG distance.",
            "conformer_ranking_note": "Conformer selection ranks by clash count first ((clashes_excl_sg, valid_prereactive_betaC_le_4A, core_rmsd)), so '0 refit clashes' audits geometric feasibility rather than equilibrium Boltzmann conformer occupancy.",
            "refit_bounds": "max_shift <= 0.75 A, max_rot <= 10.0 deg",
            "reca1_cross_state_ca_count": len(reca1_res),
            "reca1_cross_state_note": "189 common RecA1 C-alpha residues (530-724) across the 6 template/cross-state structures (10AK, 9QBU, 13DY, 9S18, 9S19, 9S1A), versus 184 common RecA1 C-alpha residues across all 14 structures in pdb_wrn_allosteric_sasa.py.",
        },
        "analogs": {},
    }

    for spec in ANALOG_SPECS:
        aid = spec["analog_id"]
        tpid = spec["template_pdb"]
        tpl = templates[tpid]
        props = compute_rdkit_props(spec["smiles"])
        assert props["pains_alerts"] == 0, f"{aid} failed PAINS=0"
        assert props["snar_halo_sulfonyl_alerts"] == 0, f"{aid} triggered SNAr halo/sulfonylpyrimidine or halopyridine alert"

        mol_noh = props["mol"]
        # MCS match (strict element match + ring-matches-ring; also test relaxed-element sensitivity)
        mcs_strict = rdFMCS.FindMCS(
            [mol_noh, tpl["mol3d"]],
            atomCompare=rdFMCS.AtomCompare.CompareElements,
            bondCompare=rdFMCS.BondCompare.CompareAny,
            ringMatchesRingOnly=True,
            completeRingsOnly=False,
            timeout=10,
        )
        mcs_smarts_s = Chem.MolFromSmarts(mcs_strict.smartsString)
        q_match_s = list(mol_noh.GetSubstructMatch(mcs_smarts_s))
        t_match_s = list(tpl["mol3d"].GetSubstructMatch(mcs_smarts_s))

        mcs_relax = rdFMCS.FindMCS(
            [mol_noh, tpl["mol3d"]],
            atomCompare=rdFMCS.AtomCompare.CompareAny,
            bondCompare=rdFMCS.BondCompare.CompareAny,
            ringMatchesRingOnly=True,
            completeRingsOnly=False,
            timeout=10,
        )
        mcs_smarts_r = Chem.MolFromSmarts(mcs_relax.smartsString)
        q_match_r = list(mol_noh.GetSubstructMatch(mcs_smarts_r))
        t_match_r = list(tpl["mol3d"].GetSubstructMatch(mcs_smarts_r))
        mismatched_elements = [
            f"{mol_noh.GetAtomWithIdx(qi).GetSymbol()}{qi}->{tpl['mol3d'].GetAtomWithIdx(ti).GetSymbol()}{ti}"
            for qi, ti in zip(q_match_r, t_match_r)
            if mol_noh.GetAtomWithIdx(qi).GetSymbol() != tpl["mol3d"].GetAtomWithIdx(ti).GetSymbol()
        ]

        # Generate 200 unconstrained ETKDGv3 conformers + MMFF94 (eps=4.0 for flexible 9S18 scaffolds to avoid vacuum hairpin collapse)
        mol_h = Chem.AddHs(mol_noh)
        etkdg = AllChem.ETKDGv3()
        etkdg.randomSeed = 20261207
        etkdg.useSmallRingTorsions = True
        etkdg.numThreads = 0
        if tpid == "9S18":
            etkdg.pruneRmsThresh = 0.25
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=200, params=etkdg))
        if tpid == "9S18":
            mmff_props = AllChem.MMFFGetMoleculeProperties(mol_h)
            mmff_props.SetMMFFDielectricConstant(4.0)
            for cid_c in cids:
                ff = AllChem.MMFFGetMoleculeForceField(mol_h, mmff_props, confId=cid_c)
                if ff is not None:
                    ff.Minimize(maxIts=300)
        else:
            AllChem.MMFFOptimizeMoleculeConfs(mol_h, numThreads=0, maxIters=400)

        # Evaluate all conformers on strict-element MCS alignment AND relaxed-element MCS alignment
        n_heavy = mol_noh.GetNumAtoms()
        ref_pts_s = tpl["lig_coords"][t_match_s]
        ref_pts_r = tpl["lig_coords"][t_match_r]

        is_covalent = spec["series"].startswith("Series_A")
        excl_sg = tpl["sg_idxs"] if is_covalent else None

        # Choose primary alignment: strict-element MCS if >= 14 atoms, else relaxed MCS (disclosing any element mismatches)
        use_relax = len(q_match_s) < 14 and len(q_match_r) > len(q_match_s)
        q_primary = q_match_r if use_relax else q_match_s
        ref_primary = ref_pts_r if use_relax else ref_pts_s

        best_pose = None
        best_rmsd_only = 1e9
        best_pose_alt_subset = None

        # Identify electrophile beta carbon atom index in mol_noh for Series A
        beta_idx = -1
        if is_covalent and spec["electrophile_beta_smarts"]:
            bpat = Chem.MolFromSmarts(spec["electrophile_beta_smarts"])
            bm = mol_noh.GetSubstructMatch(bpat)
            if bm:
                beta_idx = bm[spec["electrophile_beta_idx_in_smarts"]]

        for cid_conf in cids:
            conf = mol_h.GetConformer(cid_conf)
            pts_all = np.array([list(conf.GetAtomPosition(i)) for i in range(n_heavy)], dtype=np.float64)
            R, t, core_rmsd = kabsch(pts_all[q_primary], ref_primary)
            aligned = pts_all @ R.T + t
            cl_full, md_full = count_clashes(aligned, tpl["prot_coords"], cutoff=2.50, exclude_idx=None)
            cl_nosg, md_nosg = count_clashes(aligned, tpl["prot_coords"], cutoff=2.50, exclude_idx=excl_sg)
            d_beta_sg = float(np.linalg.norm(aligned[beta_idx] - tpl["sg_coord"])) if beta_idx >= 0 else None

            # Rank conformer by (clashes_nosg, valid pre-reactive approach <= 4.0 A for covalent, core_rmsd)
            score_tuple = (cl_nosg, 0 if (not is_covalent or (d_beta_sg is not None and d_beta_sg <= 4.0)) else 1, round(core_rmsd, 4))
            if best_pose is None or score_tuple < best_pose["score_tuple"]:
                best_pose = {
                    "score_tuple": score_tuple,
                    "conf_id": cid_conf,
                    "core_rmsd_A": round(core_rmsd, 3),
                    "coords": aligned,
                    "direct_clashes_full": cl_full,
                    "direct_min_dist_full_A": md_full,
                    "direct_clashes_excl_sg": cl_nosg,
                    "direct_min_dist_excl_sg_A": md_nosg,
                    "beta_to_cys727_sg_A": round(d_beta_sg, 2) if d_beta_sg is not None else "",
                }
            if core_rmsd < best_rmsd_only:
                best_rmsd_only = core_rmsd

            # Alignment-subset sensitivity (alternate MCS subset)
            q_alt = q_match_s if use_relax else q_match_r
            ref_alt = ref_pts_s if use_relax else ref_pts_r
            Ra, ta, rmsd_a = kabsch(pts_all[q_alt], ref_alt)
            al_a = pts_all @ Ra.T + ta
            cla, _ = count_clashes(al_a, tpl["prot_coords"], cutoff=2.50, exclude_idx=excl_sg)
            st_a = (cla, round(rmsd_a, 4))
            if best_pose_alt_subset is None or st_a < best_pose_alt_subset["score_tuple"]:
                best_pose_alt_subset = {"score_tuple": st_a, "core_rmsd_A": round(rmsd_a, 3), "clashes_excl_sg": cla}

        assert best_pose is not None
        # Bounded post-hoc rigid-body refit
        refit_coords, rf_cl_nosg, rf_md_nosg, rf_shift, rf_rot = bounded_rigid_refit(
            best_pose["coords"], tpl["prot_coords"], exclude_idx=excl_sg, max_shift_A=0.75, max_rot_deg=10.0
        )
        rf_cl_full, rf_md_full = count_clashes(refit_coords, tpl["prot_coords"], cutoff=2.50, exclude_idx=None)
        rf_beta_sg = round(float(np.linalg.norm(refit_coords[beta_idx] - tpl["sg_coord"])), 2) if beta_idx >= 0 else ""
        sg_close_atoms = []
        if is_covalent:
            dists_sg = np.linalg.norm(refit_coords - tpl["sg_coord"][None, :], axis=1)
            for ai, dv in enumerate(dists_sg):
                if float(dv) < 2.50:
                    sg_close_atoms.append({
                        "atom_idx": ai,
                        "element": mol_noh.GetAtomWithIdx(ai).GetSymbol(),
                        "dist_to_cys727_sg_A": round(float(dv), 3),
                    })
            sg_close_atoms.sort(key=lambda x: x["dist_to_cys727_sg_A"])

        # Series B mutant resilience audit (WT, C727A, C727S, C727R)
        mut_audit = {}
        c727a_cl, c727s_cl, c727r_cl = "", "", ""
        if tpid == "9S18":
            for mlabel, mcoords in mutants_9S18.items():
                mc, mmd = count_clashes(refit_coords, mcoords, cutoff=2.50)
                mut_audit[mlabel] = {"clashes_lt2p5A": mc, "min_dist_A": mmd}
            c727a_cl = mut_audit["C727A"]["clashes_lt2p5A"]
            c727s_cl = mut_audit["C727S"]["clashes_lt2p5A"]
            c727r_cl = mut_audit["C727R"]["clashes_lt2p5A"]

        # Cross-state clash audit (superpose refit_coords into active 9S19 and apo 9S1A via RecA1 frame)
        R19, t19 = tpl_to_cross[(tpid, "9S19")]
        coords_in_9S19 = refit_coords @ R19.T + t19
        cl_9S19, md_9S19 = count_clashes(coords_in_9S19, cross_receptors["9S19"]["prot_coords"], cutoff=2.50)

        R1A, t1A = tpl_to_cross[(tpid, "9S1A")]
        coords_in_9S1A = refit_coords @ R1A.T + t1A
        cl_9S1A, md_9S1A = count_clashes(coords_in_9S1A, cross_receptors["9S1A"]["prot_coords"], cutoff=2.50)

        analog_rows.append({
            "analog_id": aid,
            "series": spec["series"],
            "template_pdb": tpid,
            "conformational_state": spec["conformational_state"],
            "chemotype_label": spec["chemotype_label"],
            "warhead_type": spec["warhead_type"],
            "mw": props["mw"],
            "clogp": props["clogp"],
            "tpsa": props["tpsa"],
            "hbd": props["hbd"],
            "hba": props["hba"],
            "rotatable_bonds": props["rotatable_bonds"],
            "fsp3": props["fsp3"],
            "qed": props["qed"],
            "pains_alerts": props["pains_alerts"],
            "brenk_alerts": props["brenk_alerts"],
            "snar_halo_sulfonyl_alerts": props["snar_halo_sulfonyl_alerts"],
            "snar_latent_aryloxy_flags": props["snar_latent_aryloxy_flags"],
            "veber_pass": props["veber_pass"],
            "cip_stereocenters": props["cip_stereocenters"],
            "mcs_atoms_primary": len(q_primary),
            "mcs_element_mismatches": len(mismatched_elements) if use_relax else 0,
            "core_rmsd_A": best_pose["core_rmsd_A"],
            "direct_clashes_full_lt2p5A": best_pose["direct_clashes_full"],
            "direct_clashes_excl_sg_lt2p5A": best_pose["direct_clashes_excl_sg"],
            "refit_clashes_full_lt2p5A": rf_cl_full,
            "refit_clashes_excl_sg_lt2p5A": rf_cl_nosg,
            "refit_shift_A": rf_shift,
            "refit_rot_deg": rf_rot,
            "beta_c_to_cys727_sg_A": rf_beta_sg,
            "c727a_clashes_lt2p5A": c727a_cl,
            "c727s_clashes_lt2p5A": c727s_cl,
            "c727r_clashes_lt2p5A": c727r_cl,
            "cross_state_9S19_clashes_lt2p5A": cl_9S19,
            "cross_state_9S1A_clashes_lt2p5A": cl_9S1A,
            "inchikey": props["inchikey"],
            "canonical_smiles": props["canonical_smiles"],
        })

        audit_3d["analogs"][aid] = {
            "design_intent": spec["design_intent"],
            "expected_heterocycles": spec["expected_heterocycles"],
            "rdkit_ring_graph_audit": props["ring_audit"],
            "brenk_descriptions": props["brenk_descriptions"],
            "mcs_strict_atoms": len(q_match_s),
            "mcs_relaxed_atoms": len(q_match_r),
            "mcs_relaxed_element_mismatches": mismatched_elements,
            "primary_alignment_mode": "relaxed_mcs" if use_relax else "strict_element_mcs",
            "best_core_rmsd_unconstrained_A": round(best_rmsd_only, 3),
            "direct_overlay": {
                "core_rmsd_A": best_pose["core_rmsd_A"],
                "clashes_full_lt2p5A": best_pose["direct_clashes_full"],
                "min_dist_full_A": best_pose["direct_min_dist_full_A"],
                "clashes_excl_sg_lt2p5A": best_pose["direct_clashes_excl_sg"],
                "min_dist_excl_sg_A": best_pose["direct_min_dist_excl_sg_A"],
                "beta_c_to_cys727_sg_A": best_pose["beta_to_cys727_sg_A"],
            },
            "bounded_refit": {
                "clashes_full_lt2p5A": rf_cl_full,
                "min_dist_full_A": rf_md_full,
                "clashes_excl_sg_lt2p5A": rf_cl_nosg,
                "min_dist_excl_sg_A": rf_md_nosg,
                "shift_A": rf_shift,
                "rot_deg": rf_rot,
                "beta_c_to_cys727_sg_A": rf_beta_sg,
                "cys727_sg_contacts_lt2p5A": sg_close_atoms,
            },
            "alignment_subset_sensitivity": best_pose_alt_subset,
            "rigid_mutant_9S18_audit": mut_audit,
            "cross_state_audit": {
                "active_9S19_clashes_lt2p5A": cl_9S19,
                "active_9S19_min_dist_A": md_9S19,
                "apo_9S1A_clashes_lt2p5A": cl_9S1A,
                "apo_9S1A_min_dist_A": md_9S1A,
            },
        }
        print(
            f"  {aid:10s} ({tpid}): MW={props['mw']:6.2f} cLogP={props['clogp']:4.2f} TPSA={props['tpsa']:6.2f} "
            f"MCS={len(q_primary)} RMSD={best_pose['core_rmsd_A']:.3f}A | dir_cl={best_pose['direct_clashes_full']}/{best_pose['direct_clashes_excl_sg']} "
            f"refit_cl={rf_cl_nosg} (shift={rf_shift}A) | bC-SG={rf_beta_sg} | 9S19_cl={cl_9S19} 9S1A_cl={cl_9S1A}"
            + (f" | C727A/S/R={c727a_cl}/{c727s_cl}/{c727r_cl}" if tpid == "9S18" else "")
        )

    # Also evaluate parent HRO761 (YHC) against WT/C727A/C727S/C727R in 9S18 for transparent baseline comparison
    yhc_coords = templates["9S18"]["lig_coords"]
    audit_3d["hro761_native_9S18_mutant_baseline"] = {
        mlabel: {"clashes_lt2p5A": count_clashes(yhc_coords, mcoords, 2.50)[0], "min_dist_A": count_clashes(yhc_coords, mcoords, 2.50)[1]}
        for mlabel, mcoords in mutants_9S18.items()
    }

    with (BASE_DIR / "wrn_analogs_rdkit.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(analog_rows[0].keys()))
        w.writeheader()
        w.writerows(analog_rows)

    (BASE_DIR / "wrn_rdkit_3d_audit.json").write_text(json.dumps(audit_3d, indent=2), encoding="utf-8")
    print("[DONE] Wrote wrn_benchmarks_rdkit.csv, wrn_analogs_rdkit.csv, wrn_rdkit_3d_audit.json")


if __name__ == "__main__":
    main()
