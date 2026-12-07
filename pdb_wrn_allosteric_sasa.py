#!/usr/bin/env python3
"""14-Structure 2026 Human WRN RecQ Helicase Structural Forensics, SASA, Hinge Kinematics,
5-Paralog RecQ Conservation, and Live ClinVar Werner Syndrome 3D Mapping.

100% portable: zero hardcoded local user paths; all remote downloads cached under .cache/.
"""

from __future__ import annotations

import csv
import json
import math
import re
import time
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import requests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache"
PDB_DIR = CACHE_DIR / "pdb"
META_DIR = CACHE_DIR / "rcsb_meta"
UNIPROT_DIR = CACHE_DIR / "uniprot"
CLINVAR_DIR = CACHE_DIR / "clinvar"
for _d in (PDB_DIR, META_DIR, UNIPROT_DIR, CLINVAR_DIR):
    _d.mkdir(parents=True, exist_ok=True)

USER_AGENT = "jmbailey-bio-open-science/1.0"
SESSION = requests.Session()
SESSION.headers.update({"User-Agent": USER_AGENT})

# 14 freshly released 2026 crystal structures of human WRN RecQ helicase (4 depositing teams spanning 6 discovery programs)
STRUCTURE_SPECS: list[dict[str, Any]] = [
    {"pdb_id": "13DY", "team": "Vividion/Roche; dep. MOMA", "ligand_name": "VVD-214 (RO7589831)", "comp_id": "X1L", "binding_mode": "Covalent_Acyclic_VS"},
    {"pdb_id": "13EC", "team": "MOMA Therapeutics", "ligand_name": "M0339", "comp_id": "A1DFG", "binding_mode": "Covalent_Acyclic_VS"},
    {"pdb_id": "12KD", "team": "MOMA Therapeutics", "ligand_name": "Frag-1", "comp_id": "A1DCK", "binding_mode": "Covalent_Acrylamide"},
    {"pdb_id": "11KN", "team": "MOMA Therapeutics", "ligand_name": "MOMA-021", "comp_id": "A1DHG", "binding_mode": "Covalent_Acrylamide"},
    {"pdb_id": "9S1B", "team": "GSK; dep. CHARM Therapeutics", "ligand_name": "GSK_WRN3", "comp_id": "A1JKU", "binding_mode": "Covalent_Cyclic_VS"},
    {"pdb_id": "9S18", "team": "Novartis; dep. CHARM Therapeutics", "ligand_name": "HRO761", "comp_id": "YHC", "binding_mode": "NonCovalent_Allosteric"},
    {"pdb_id": "9S17", "team": "CHARM Therapeutics", "ligand_name": "Molecule 81", "comp_id": "A1JKV", "binding_mode": "Covalent_Acyclic_VS"},
    {"pdb_id": "9S1A", "team": "CHARM Therapeutics", "ligand_name": "Apo (ligand-free)", "comp_id": "", "binding_mode": "Apo_Reference"},
    {"pdb_id": "9S19", "team": "CHARM Therapeutics", "ligand_name": "ATPγS + ssDNA", "comp_id": "", "binding_mode": "Active_ATPgS_ssDNA"},
    {"pdb_id": "10AK", "team": "Nimbus Therapeutics", "ligand_name": "Nimbus Cpd 4", "comp_id": "A1C4L", "binding_mode": "Covalent_Cyclic_VS"},
    {"pdb_id": "10AJ", "team": "Nimbus Therapeutics", "ligand_name": "Nimbus Cpd 1", "comp_id": "A1C4J", "binding_mode": "NonCovalent_Allosteric"},
    {"pdb_id": "10AP", "team": "Nimbus Therapeutics", "ligand_name": "Nimbus Cpd 26", "comp_id": "A1C4O", "binding_mode": "Covalent_Cyclic_VS"},
    {"pdb_id": "9QBU", "team": "GSK; dep. GSK/SGC Frankfurt", "ligand_name": "GSK5819992 ((S)-27)", "comp_id": "A1I5L", "binding_mode": "Covalent_Acrylamide"},
    {"pdb_id": "9QBV", "team": "GSK; dep. GSK/SGC Frankfurt", "ligand_name": "GSK4766470 ((R)-11)", "comp_id": "A1I5F", "binding_mode": "Covalent_Acrylamide"},
]

SOLVENT_AND_BUFFERS = {"HOH", "EDO", "SO4", "GOL", "DMS", "PEG", "FLC", "MLA", "MLI", "CL", "PO4", "ACT", "TRS", "MES"}
NUCLEOTIDE_COMPS = {"ADP", "ATP", "AGS", "ANP", "AMP"}
METAL_COMPS = {"ZN", "MG", "MN", "CA"}

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}
BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}

VDW_RADII = {
    "H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47,
    "P": 1.80, "S": 1.80, "CL": 1.75, "BR": 1.85, "I": 1.98,
    "B": 1.92, "SE": 1.90, "ZN": 1.39, "MG": 1.73,
}

# Published on-target resistance sites (Fowler et al. Mol Cancer Ther 2026 PMID:41656870; Zhang et al. Biophys Chem 2027 PMID:43077952)
KNOWN_RESISTANCE_SITES = {
    528: "L528S (Fowler et al. PMID:41656870; chemotype-selective)",
    727: "C727R (Fowler et al. PMID:41656870; covalent anchor)",
    729: "G729S (Zhang et al. PMID:43077952; HRO761 hinge resistance + ClinVar 1520427)",
    730: "F730L (Fowler et al. PMID:41656870 & Zhang et al. PMID:43077952; hinge)",
}

# Standard BLOSUM62 substitution matrix for RecQ paralog domain alignment
_BLOSUM62_ALPHABET = "ARNDCQEGHILKMFPSTWYV"
_BLOSUM62_ROWS = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4],
]
BLOSUM62 = {
    (a, b): _BLOSUM62_ROWS[i][j]
    for i, a in enumerate(_BLOSUM62_ALPHABET)
    for j, b in enumerate(_BLOSUM62_ALPHABET)
}


def fetch_cached_text(url: str, path: Path, sleep_s: float = 0.15) -> str:
    if path.exists():
        return path.read_text(encoding="utf-8", errors="replace")
    time.sleep(sleep_s)
    r = SESSION.get(url, timeout=60)
    r.raise_for_status()
    path.write_text(r.text, encoding="utf-8")
    return r.text


def download_pdb_and_meta(pdb_id: str) -> tuple[Path, dict[str, Any]]:
    cif_path = PDB_DIR / f"{pdb_id}.cif"
    fetch_cached_text(f"https://files.rcsb.org/download/{pdb_id}.cif", cif_path)
    meta_path = META_DIR / f"{pdb_id}.json"
    meta_txt = fetch_cached_text(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", meta_path)
    return cif_path, json.loads(meta_txt)


def _unquote_cif(val: str) -> str:
    """Strip strictly matching outer mmCIF quote pairs without stripping nucleotide primes (e.g., O3', C5')."""
    if len(val) >= 2 and val[0] == val[-1] and val[0] in ("'", '"'):
        return val[1:-1]
    return val


def parse_cif_category(lines: list[str], cat_name: str) -> list[dict[str, str]]:
    """Parse both single-row key-value and loop_ mmCIF categories."""
    i, n = 0, len(lines)
    prefix = cat_name + "."
    single_row: dict[str, str] = {}
    while i < n:
        st = lines[i].strip()
        if st == "loop_":
            i += 1
            cols = []
            while i < n and lines[i].strip().startswith("_"):
                cols.append(lines[i].strip())
                i += 1
            if cols and cols[0].startswith(prefix):
                rows: list[dict[str, str]] = []
                buf: list[str] = []
                while i < n:
                    line = lines[i]
                    s = line.strip()
                    if not s:
                        i += 1
                        continue
                    if s.startswith("#") or s.startswith("_") or s == "loop_" or s.startswith("data_"):
                        break
                    if line.startswith(";"):
                        val_lines = [line[1:]]
                        i += 1
                        while i < n and not lines[i].startswith(";"):
                            val_lines.append(lines[i])
                            i += 1
                        i += 1
                        buf.append("\n".join(val_lines).strip())
                    else:
                        toks = re.findall(r"'[^']*'|\"[^\"]*\"|\S+", line)
                        for t in toks:
                            if (t.startswith("'") and t.endswith("'")) or (t.startswith('"') and t.endswith('"')):
                                t = t[1:-1]
                            buf.append(t)
                        i += 1
                    while len(buf) >= len(cols):
                        rows.append(dict(zip(cols, buf[:len(cols)])))
                        buf = buf[len(cols):]
                return rows
        elif st.startswith(prefix):
            parts = st.split(None, 1)
            key = parts[0]
            if len(parts) == 2:
                val = _unquote_cif(parts[1].strip())
                i += 1
            else:
                i += 1
                if i < n and lines[i].startswith(";"):
                    val_lines = [lines[i][1:]]
                    i += 1
                    while i < n and not lines[i].startswith(";"):
                        val_lines.append(lines[i])
                        i += 1
                    i += 1
                    val = "\n".join(val_lines).strip()
                elif i < n:
                    val = _unquote_cif(lines[i].strip())
                    i += 1
                else:
                    val = ""
            single_row[key] = val
        else:
            i += 1
    return [single_row] if single_row else []


def parse_atom_sites(lines: list[str], alt_pref: str = "A") -> tuple[list[dict[str, Any]], dict[str, int]]:
    """Parse _atom_site for model 1, excluding H/D and occ<=0, collapsing altlocs deterministically."""
    i, n = 0, len(lines)
    raw_atoms: list[dict[str, Any]] = []
    stats = {"total_rows": 0, "skipped_model": 0, "skipped_hd": 0, "skipped_occ0": 0, "altloc_collapsed": 0}
    while i < n:
        if lines[i].strip() == "loop_":
            i += 1
            cols = []
            while i < n and lines[i].strip().startswith("_"):
                cols.append(lines[i].strip())
                i += 1
            if cols and cols[0].startswith("_atom_site."):
                idx = {c: k for k, c in enumerate(cols)}
                i_grp = idx["_atom_site.group_PDB"]
                i_atom = idx["_atom_site.label_atom_id"]
                i_alt = idx["_atom_site.label_alt_id"]
                i_comp = idx["_atom_site.auth_comp_id"]
                i_ch = idx["_atom_site.auth_asym_id"]
                i_seq = idx["_atom_site.auth_seq_id"]
                i_ins = idx.get("_atom_site.pdbx_PDB_ins_code", -1)
                i_x = idx["_atom_site.Cartn_x"]
                i_y = idx["_atom_site.Cartn_y"]
                i_z = idx["_atom_site.Cartn_z"]
                i_occ = idx["_atom_site.occupancy"]
                i_b = idx.get("_atom_site.B_iso_or_equiv", -1)
                i_el = idx["_atom_site.type_symbol"]
                i_mod = idx.get("_atom_site.pdbx_PDB_model_num", -1)
                while i < n:
                    line = lines[i]
                    s = line.strip()
                    if not s:
                        i += 1
                        continue
                    if s.startswith("#") or s.startswith("_") or s == "loop_" or s.startswith("data_"):
                        break
                    toks = re.findall(r"'[^']*'|\"[^\"]*\"|\S+", line)
                    if len(toks) >= len(cols):
                        stats["total_rows"] += 1
                        mod = toks[i_mod] if i_mod >= 0 else "1"
                        if mod != "1":
                            stats["skipped_model"] += 1
                            i += 1
                            continue
                        el = _unquote_cif(toks[i_el]).upper()
                        if el in ("H", "D"):
                            stats["skipped_hd"] += 1
                            i += 1
                            continue
                        occ = float(toks[i_occ])
                        if occ <= 0.0:
                            stats["skipped_occ0"] += 1
                            i += 1
                            continue
                        seq_s = toks[i_seq]
                        try:
                            seq_int = int(seq_s)
                        except ValueError:
                            seq_int = -99999
                        raw_atoms.append({
                            "group": toks[i_grp],
                            "atom": _unquote_cif(toks[i_atom]),
                            "alt": toks[i_alt],
                            "comp": _unquote_cif(toks[i_comp]),
                            "chain": _unquote_cif(toks[i_ch]),
                            "seq": seq_int,
                            "ins": "" if i_ins < 0 or toks[i_ins] in (".", "?") else toks[i_ins],
                            "x": float(toks[i_x]),
                            "y": float(toks[i_y]),
                            "z": float(toks[i_z]),
                            "occ": occ,
                            "bfac": float(toks[i_b]) if i_b >= 0 and toks[i_b] not in (".", "?") else 0.0,
                            "el": el,
                        })
                    i += 1
                break
        i += 1

    # Collapse altlocs: highest occupancy, tie-break '.'/'?' then alt_pref then lexical
    grouped: dict[tuple[str, str, int, str, str, str], list[dict[str, Any]]] = defaultdict(list)
    for a in raw_atoms:
        key = (a["group"], a["chain"], a["seq"], a["ins"], a["comp"], a["atom"])
        grouped[key].append(a)

    collapsed: list[dict[str, Any]] = []
    for _, cands in grouped.items():
        if len(cands) == 1:
            collapsed.append(cands[0])
        else:
            stats["altloc_collapsed"] += len(cands) - 1
            if alt_pref != "A":
                # Explicit override when auditing altloc B on equal-occupancy conformers
                pref_hits = [c for c in cands if c["alt"] == alt_pref]
                if pref_hits:
                    collapsed.append(pref_hits[0])
                    continue
            cands.sort(key=lambda c: (-c["occ"], 0 if c["alt"] in (".", "?") else (1 if c["alt"] == alt_pref else 2), c["alt"]))
            collapsed.append(cands[0])

    return collapsed, stats


def fibonacci_sphere(n_points: int = 160) -> np.ndarray:
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    idx = np.arange(n_points, dtype=np.float64)
    y = 1.0 - (idx / float(n_points - 1)) * 2.0
    r = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    theta = golden_angle * idx
    return np.column_stack([np.cos(theta) * r, y, np.sin(theta) * r])


def compute_sasa_vectorized(
    coords: np.ndarray,
    elements: list[str],
    target_indices: list[int] | None = None,
    probe_radius: float = 1.40,
    n_points: int = 160,
) -> dict[int, float]:
    """Exact vectorized Fibonacci-sphere Shrake–Rupley SASA (Bondi radii + 1.40 Å probe)."""
    if len(coords) == 0:
        return {}
    unit_pts = fibonacci_sphere(n_points)
    radii = np.array([VDW_RADII.get(el.upper(), 1.70) + probe_radius for el in elements], dtype=np.float64)
    r2 = radii * radii
    if target_indices is None:
        target_indices = list(range(len(coords)))

    results: dict[int, float] = {}
    for idx in target_indices:
        c0 = coords[idx]
        r0 = radii[idx]
        diffs = coords - c0
        dist2 = np.einsum("ij,ij->i", diffs, diffs)
        max_d = r0 + radii
        mask = (dist2 < max_d * max_d)
        mask[idx] = False
        nbr_idx = np.nonzero(mask)[0]
        if len(nbr_idx) == 0:
            results[idx] = float(4.0 * math.pi * r0 * r0)
            continue
        test_pts = c0 + r0 * unit_pts  # (P, 3)
        nbr_coords = coords[nbr_idx]   # (M, 3)
        nbr_r2 = r2[nbr_idx]           # (M,)
        # Squared distances (P, M)
        d = test_pts[:, None, :] - nbr_coords[None, :, :]
        d2 = np.einsum("ijk,ijk->ij", d, d)
        buried = np.any(d2 < nbr_r2[None, :], axis=1)
        exposed_frac = float(np.sum(~buried)) / float(n_points)
        results[idx] = float(4.0 * math.pi * r0 * r0 * exposed_frac)
    return results


def kabsch(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Find optimal rotation R and translation t such that P @ R.T + t ≈ Q."""
    pc = P.mean(axis=0)
    qc = Q.mean(axis=0)
    P0 = P - pc
    Q0 = Q - qc
    H = P0.T @ Q0
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0])
    R = Vt.T @ D @ U.T
    t = qc - R @ pc
    aligned = P @ R.T + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - Q) ** 2, axis=1))))
    return R, t, rmsd


def rotation_angle_deg(R: np.ndarray) -> float:
    tr = float(np.trace(R))
    cos_theta = max(-1.0, min(1.0, (tr - 1.0) / 2.0))
    return float(math.degrees(math.acos(cos_theta)))


def domain_region(resseq: int) -> str:
    if resseq <= 724:
        return "RecA1_D1"
    if resseq <= 748:
        return "Hinge_Linker"
    if resseq <= 899:
        return "RecA2_D2"
    return "Zn_Domain"


def needleman_wunsch(seq1: str, seq2: str, gap_open: int = -11, gap_ext: int = -1) -> tuple[str, str, int]:
    """Affine-gap Needleman-Wunsch alignment using BLOSUM62."""
    n, m = len(seq1), len(seq2)
    NEG = -10**9
    M = np.full((n + 1, m + 1), NEG, dtype=np.int32)
    Ix = np.full((n + 1, m + 1), NEG, dtype=np.int32)
    Iy = np.full((n + 1, m + 1), NEG, dtype=np.int32)
    tbM = np.zeros((n + 1, m + 1), dtype=np.int8)
    tbIx = np.zeros((n + 1, m + 1), dtype=np.int8)
    tbIy = np.zeros((n + 1, m + 1), dtype=np.int8)

    M[0, 0] = 0
    for i in range(1, n + 1):
        Ix[i, 0] = gap_open + (i - 1) * gap_ext
        tbIx[i, 0] = 1
    for j in range(1, m + 1):
        Iy[0, j] = gap_open + (j - 1) * gap_ext
        tbIy[0, j] = 2

    for i in range(1, n + 1):
        a = seq1[i - 1]
        for j in range(1, m + 1):
            b = seq2[j - 1]
            sub = BLOSUM62.get((a, b), -1)
            # M
            v0, v1, v2 = M[i - 1, j - 1], Ix[i - 1, j - 1], Iy[i - 1, j - 1]
            if v0 >= v1 and v0 >= v2:
                M[i, j] = v0 + sub
                tbM[i, j] = 0
            elif v1 >= v2:
                M[i, j] = v1 + sub
                tbM[i, j] = 1
            else:
                M[i, j] = v2 + sub
                tbM[i, j] = 2
            # Ix (gap in seq2)
            o1 = M[i - 1, j] + gap_open
            e1 = Ix[i - 1, j] + gap_ext
            if o1 >= e1:
                Ix[i, j] = o1
                tbIx[i, j] = 0
            else:
                Ix[i, j] = e1
                tbIx[i, j] = 1
            # Iy (gap in seq1)
            o2 = M[i, j - 1] + gap_open
            e2 = Iy[i, j - 1] + gap_ext
            if o2 >= e2:
                Iy[i, j] = o2
                tbIy[i, j] = 0
            else:
                Iy[i, j] = e2
                tbIy[i, j] = 2

    vals = [M[n, m], Ix[n, m], Iy[n, m]]
    state = int(np.argmax(vals))
    best_score = int(vals[state])
    a1, a2 = [], []
    i, j = n, m
    while i > 0 or j > 0:
        if state == 0:
            prev = int(tbM[i, j])
            a1.append(seq1[i - 1])
            a2.append(seq2[j - 1])
            i -= 1
            j -= 1
            state = prev
        elif state == 1:
            prev = int(tbIx[i, j])
            a1.append(seq1[i - 1])
            a2.append("-")
            i -= 1
            state = prev
        else:
            prev = int(tbIy[i, j])
            a1.append("-")
            a2.append(seq2[j - 1])
            j -= 1
            state = prev
    return "".join(reversed(a1)), "".join(reversed(a2)), best_score


def build_recq_paralog_conservation() -> tuple[dict[int, dict[str, str]], dict[str, Any]]:
    """Fetch live UniProt human RecQ helicase sequences and align helicase cores onto WRN Q14191."""
    uniprots = {
        "WRN": ("Q14191", 516, 949),
        "BLM": ("P54132", 635, 1065),
        "RECQL4": ("O94761", 448, 895),
        "RECQL5": ("O94762", 1, 445),
        "RECQL": ("P46063", 58, 492),
    }
    seqs: dict[str, str] = {}
    full_lens: dict[str, int] = {}
    for sym, (acc, s, e) in uniprots.items():
        txt = fetch_cached_text(f"https://rest.uniprot.org/uniprotkb/{acc}.json", UNIPROT_DIR / f"{acc}.json")
        d = json.loads(txt)
        full_seq = d["sequence"]["value"]
        full_lens[sym] = len(full_seq)
        seqs[sym] = full_seq[s - 1 : e]

    wrn_start = uniprots["WRN"][1]
    wrn_sub = seqs["WRN"]
    mapping: dict[int, dict[str, str]] = {wrn_start + k: {"WRN": f"{aa}{wrn_start + k}"} for k, aa in enumerate(wrn_sub)}
    aln_audit: dict[str, Any] = {"full_lengths": full_lens, "aligned_windows": {}, "motif_sanity_checks": {}}

    for sym in ("BLM", "RECQL4", "RECQL5", "RECQL"):
        p_start = uniprots[sym][1]
        a_wrn, a_par, score = needleman_wunsch(wrn_sub, seqs[sym])
        w_pos = wrn_start
        p_pos = p_start
        ident = 0
        aligned_len = 0
        for cw, cp in zip(a_wrn, a_par):
            if cw != "-":
                if cp != "-":
                    mapping[w_pos][sym] = f"{cp}{p_pos}"
                    aligned_len += 1
                    if cw == cp:
                        ident += 1
                    p_pos += 1
                else:
                    mapping[w_pos][sym] = "-"
                w_pos += 1
            else:
                if cp != "-":
                    p_pos += 1
        # Verify Walker A (WRN 571-578 GPTGGGKS) & Walker B (WRN 668-671 DEAH)
        walker_a = "".join(mapping[r][sym][0] for r in range(571, 579))
        walker_b = "".join(mapping[r][sym][0] for r in range(668, 672))
        c727_res = mapping[727][sym]
        aln_audit["aligned_windows"][sym] = {
            "uniprot": uniprots[sym][0],
            "window": f"{uniprots[sym][1]}-{uniprots[sym][2]}",
            "nw_score": score,
            "seq_identity_pct": round(100.0 * ident / max(1, aligned_len), 2),
        }
        aln_audit["motif_sanity_checks"][sym] = {
            "walker_A_WRN_571_578": walker_a,
            "walker_B_WRN_668_671": walker_b,
            "aligned_to_WRN_C727": c727_res,
            "aligned_to_WRN_G729": mapping[729][sym],
            "aligned_to_WRN_F730": mapping[730][sym],
        }
    aln_audit["motif_sanity_checks"]["WRN"] = {
        "walker_A_WRN_571_578": wrn_sub[571 - wrn_start : 579 - wrn_start],
        "walker_B_WRN_668_671": wrn_sub[668 - wrn_start : 672 - wrn_start],
        "aligned_to_WRN_C727": "C727",
        "aligned_to_WRN_G729": "G729",
        "aligned_to_WRN_F730": "F730",
    }
    return mapping, aln_audit


def fetch_clinvar_wrn_helicase() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Fetch ALL real ClinVar WRN missense variants (paginated) + versioned VCV XML for curated subset."""
    esearch_cache = CLINVAR_DIR / "wrn_missense_ids.json"
    if esearch_cache.exists():
        id_payload = json.loads(esearch_cache.read_text(encoding="utf-8"))
    else:
        all_ids: list[str] = []
        total = None
        retstart = 0
        while True:
            time.sleep(0.35)
            r = SESSION.get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                params={
                    "db": "clinvar",
                    "term": 'WRN[gene] AND "missense variant"[molecular consequence]',
                    "retstart": retstart,
                    "retmax": 1000,
                    "retmode": "json",
                },
                timeout=45,
            )
            r.raise_for_status()
            res = r.json()["esearchresult"]
            if total is None:
                total = int(res["count"])
            chunk = res["idlist"]
            all_ids.extend(chunk)
            retstart += len(chunk)
            if not chunk or retstart >= total:
                break
        id_payload = {"total_clinvar_wrn_missense": total, "ids": all_ids}
        esearch_cache.write_text(json.dumps(id_payload), encoding="utf-8")

    ids = id_payload["ids"]
    sum_cache = CLINVAR_DIR / "wrn_missense_esummaries.json"
    if sum_cache.exists():
        summaries = json.loads(sum_cache.read_text(encoding="utf-8"))
    else:
        summaries = {}
        for start in range(0, len(ids), 250):
            chunk = ids[start : start + 250]
            time.sleep(0.38)
            rs = SESSION.get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                params={"db": "clinvar", "id": ",".join(chunk), "retmode": "json"},
                timeout=60,
            )
            rs.raise_for_status()
            data = rs.json().get("result", {})
            for vid in chunk:
                if vid in data and isinstance(data[vid], dict):
                    summaries[vid] = data[vid]
        sum_cache.write_text(json.dumps(summaries), encoding="utf-8")

    AA3_INV = {
        "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
        "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
        "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
        "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    }

    helicase_variants: list[dict[str, Any]] = []
    sig_counts = Counter()
    for vid, rec in summaries.items():
        title = rec.get("title", "")
        m_tx = re.search(r"(NM_000553\.\d+)\(WRN\):(c\.[^\s(]+)\s*\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)", title)
        if not m_tx:
            continue
        tx, hgvs_c, wt3, pos_s, mut3 = m_tx.groups()
        pos = int(pos_s)
        if not (516 <= pos <= 949):
            continue
        gc = rec.get("germline_classification") or rec.get("clinical_significance") or {}
        raw_sig = str(gc.get("description", "")).strip()
        rev_status = str(gc.get("review_status", "")).strip()
        sig_counts[raw_sig or "Unspecified"] += 1

        low = raw_sig.lower()
        if "conflicting" in low:
            grp = "Conflicting"
        elif "pathogenic" in low:
            grp = "Pathogenic_or_Likely_Pathogenic"
        elif "benign" in low:
            grp = "Benign_or_Likely_Benign"
        elif "uncertain" in low:
            grp = "Uncertain_Significance"
        else:
            grp = "Other_or_Not_Provided"

        rsid = ""
        for vs in rec.get("variation_set", []):
            for xref in vs.get("variation_xrefs", []):
                if xref.get("db_source") == "dbSNP":
                    rsid = f"rs{xref.get('db_id')}"
                    break
            if rsid:
                break

        helicase_variants.append({
            "variation_id": str(vid),
            "accession": str(rec.get("accession", "")),
            "transcript": tx,
            "rsid": rsid,
            "hgvs_c": hgvs_c,
            "hgvs_p": f"p.{wt3}{pos}{mut3}",
            "resseq": pos,
            "wt_aa": AA3_INV.get(wt3, wt3),
            "mut_aa": AA3_INV.get(mut3, mut3),
            "clinical_significance_group": grp,
            "clinical_significance": raw_sig or "Not provided",
            "review_status": rev_status or "not provided",
            "domain_region": domain_region(pos),
        })

    audit = {
        "total_clinvar_wrn_missense_queried": id_payload["total_clinvar_wrn_missense"],
        "fetched_variation_ids": len(ids),
        "helicase_core_516_949_nm000553_missense": len(helicase_variants),
        "raw_significance_counts": dict(sig_counts),
        "group_counts": dict(Counter(v["clinical_significance_group"] for v in helicase_variants)),
    }
    return helicase_variants, audit


def fetch_clinvar_vcv_xml_verify(variation_ids: list[str]) -> dict[str, dict[str, str]]:
    """Fetch versioned ClinVar VCV XML for prioritized variants to verify accession.version & traits."""
    if not variation_ids:
        return {}
    xml_cache = CLINVAR_DIR / "wrn_prioritized_vcv.xml"
    if not xml_cache.exists():
        time.sleep(0.4)
        r = SESSION.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            params={"db": "clinvar", "rettype": "vcv", "is_variationid": "true", "id": ",".join(variation_ids)},
            timeout=60,
        )
        r.raise_for_status()
        xml_cache.write_text(r.text, encoding="utf-8")
    root = ET.fromstring(xml_cache.read_text(encoding="utf-8"))
    verified: dict[str, dict[str, str]] = {}
    for va in root.findall(".//VariationArchive"):
        vid = va.attrib.get("VariationID", "")
        acc = va.attrib.get("Accession", "")
        ver = va.attrib.get("Version", "")
        desc = va.findtext(".//Classifications/GermlineClassification/Description") or ""
        rev = va.findtext(".//Classifications/GermlineClassification/ReviewStatus") or ""
        traits = sorted({
            t.text.strip()
            for t in va.findall(".//Classifications/GermlineClassification/ConditionList/TraitSet/Trait/Name/ElementValue")
            if t.text and t.text.strip()
        })
        verified[vid] = {
            "vcv_accession_version": f"{acc}.{ver}" if acc and ver else acc,
            "xml_germline_classification": desc,
            "xml_review_status": rev,
            "xml_conditions": "; ".join(traits[:4]),
        }
    return verified


def analyze_single_chain(
    atoms: list[dict[str, Any]],
    chain_id: str,
    comp_id: str,
    covale_rows: list[dict[str, str]],
    n_points: int = 160,
) -> dict[str, Any]:
    """Compute SASA, ligand burial, Cys727 SASA, covalent distance, pocket contacts, and clashes for one chain."""
    prot_atoms = [a for a in atoms if a["group"] == "ATOM" and a["chain"] == chain_id and a["comp"] in AA3_TO_1]
    lig_atoms = [a for a in atoms if a["group"] == "HETATM" and a["chain"] == chain_id and comp_id and a["comp"] == comp_id]
    nuc_atoms = [a for a in atoms if a["group"] == "HETATM" and a["chain"] == chain_id and a["comp"] in NUCLEOTIDE_COMPS]
    metal_atoms = [a for a in atoms if a["group"] == "HETATM" and a["chain"] == chain_id and a["comp"] in METAL_COMPS]

    # Receptor atoms = protein + structural metals (e.g. ZN)
    rec_atoms = prot_atoms + metal_atoms
    rec_coords = np.array([[a["x"], a["y"], a["z"]] for a in rec_atoms], dtype=np.float64)
    rec_els = [a["el"] for a in rec_atoms]

    # Identify Cys727 indices in rec_atoms
    c727_idx = [k for k, a in enumerate(rec_atoms) if a["group"] == "ATOM" and a["seq"] == 727]
    c727_sg_idx = [k for k in c727_idx if rec_atoms[k]["atom"] == "SG"]

    # Apo receptor SASA (just Cys727 + all pocket atoms if needed; compute full rec_atoms for accurate total BSA)
    sasa_rec_apo_map = compute_sasa_vectorized(rec_coords, rec_els, n_points=n_points)
    sasa_rec_apo_total = sum(sasa_rec_apo_map.values())
    c727_apo_sasa = sum(sasa_rec_apo_map[k] for k in c727_idx)
    c727_sg_apo_sasa = sum(sasa_rec_apo_map[k] for k in c727_sg_idx)

    # Check _struct_conn covale links checking BOTH endpoints without assuming order
    covale_bond_A = None
    covale_lig_atom = ""
    for cn in covale_rows:
        if cn.get("_struct_conn.conn_type_id") != "covale":
            continue
        p1 = (
            cn.get("_struct_conn.ptnr1_auth_asym_id", ""),
            cn.get("_struct_conn.ptnr1_auth_comp_id", ""),
            cn.get("_struct_conn.ptnr1_auth_seq_id", ""),
            cn.get("_struct_conn.ptnr1_label_atom_id", ""),
        )
        p2 = (
            cn.get("_struct_conn.ptnr2_auth_asym_id", ""),
            cn.get("_struct_conn.ptnr2_auth_comp_id", ""),
            cn.get("_struct_conn.ptnr2_auth_seq_id", ""),
            cn.get("_struct_conn.ptnr2_label_atom_id", ""),
        )
        dval = cn.get("_struct_conn.pdbx_dist_value", "")
        if p1 == (chain_id, "CYS", "727", "SG") and p2[0] == chain_id and p2[1] == comp_id:
            if covale_bond_A is None:
                covale_bond_A = float(dval) if dval not in ("", ".", "?") else None
                covale_lig_atom = p2[3]
        elif p2 == (chain_id, "CYS", "727", "SG") and p1[0] == chain_id and p1[1] == comp_id:
            if covale_bond_A is None:
                covale_bond_A = float(dval) if dval not in ("", ".", "?") else None
                covale_lig_atom = p1[3]

    out: dict[str, Any] = {
        "prot_atoms": prot_atoms,
        "lig_atoms": lig_atoms,
        "nuc_atoms": nuc_atoms,
        "metal_atoms": metal_atoms,
        "cys727_apo_sasa_A2": round(c727_apo_sasa, 2),
        "cys727_sg_apo_sasa_A2": round(c727_sg_apo_sasa, 2),
        "cys727_holo_sasa_A2": round(c727_apo_sasa, 2),
        "cys727_sg_holo_sasa_A2": round(c727_sg_apo_sasa, 2),
        "cys727_covale_bond_A": round(covale_bond_A, 3) if covale_bond_A is not None else "",
        "cys727_covale_atom": covale_lig_atom,
        "cys727_sg_lig_min_dist_A": "",
        "lig_heavy_atoms": len(lig_atoms),
        "sasa_lig_free_A2": "",
        "sasa_lig_complex_A2": "",
        "bsa_total_A2": "",
        "delta_sasa_lig_A2": "",
        "delta_sasa_prot_A2": "",
        "pct_lig_buried": "",
        "pocket_contacts": [],
        "pocket_res_set": set(),
        "nonbonded_clashes_lt2A": 0,
        "clash_details": [],
        "native_lig_to_nuc_min_A": "",
        "native_lig_to_nuc_centroid_A": "",
        "bsa_with_nuc_diff_A2": 0.0,
    }

    if lig_atoms:
        lig_coords = np.array([[a["x"], a["y"], a["z"]] for a in lig_atoms], dtype=np.float64)
        lig_els = [a["el"] for a in lig_atoms]
        sasa_lig_free_map = compute_sasa_vectorized(lig_coords, lig_els, n_points=n_points)
        sasa_lig_free = sum(sasa_lig_free_map.values())

        comb_coords = np.vstack([rec_coords, lig_coords])
        comb_els = rec_els + lig_els
        n_rec = len(rec_atoms)
        # Only atoms within 9.0 A of ligand can change SASA on complexation; compute exact for all changed + lig
        d_rec_lig = np.linalg.norm(rec_coords[:, None, :] - lig_coords[None, :, :], axis=2)
        near_rec_idx = [int(i) for i in np.nonzero(np.min(d_rec_lig, axis=1) < 9.5)[0]]
        lig_comb_idx = list(range(n_rec, n_rec + len(lig_atoms)))
        sasa_comb_subset = compute_sasa_vectorized(comb_coords, comb_els, target_indices=near_rec_idx + lig_comb_idx, n_points=n_points)

        sasa_lig_complex = sum(sasa_comb_subset[k] for k in lig_comb_idx)
        delta_sasa_lig = sasa_lig_free - sasa_lig_complex
        delta_sasa_prot = sum(sasa_rec_apo_map[k] - sasa_comb_subset[k] for k in near_rec_idx)
        bsa_total = 0.5 * (delta_sasa_lig + delta_sasa_prot)
        pct_buried = 100.0 * delta_sasa_lig / sasa_lig_free if sasa_lig_free > 0 else 0.0

        c727_holo_sasa = sum(sasa_comb_subset.get(k, sasa_rec_apo_map[k]) for k in c727_idx)
        c727_sg_holo_sasa = sum(sasa_comb_subset.get(k, sasa_rec_apo_map[k]) for k in c727_sg_idx)

        # Verify nucleotide sensitivity if ADP/ATP co-bound
        if nuc_atoms:
            nuc_coords = np.array([[a["x"], a["y"], a["z"]] for a in nuc_atoms], dtype=np.float64)
            nuc_els = [a["el"] for a in nuc_atoms]
            d_ln = np.linalg.norm(lig_coords[:, None, :] - nuc_coords[None, :, :], axis=2)
            out["native_lig_to_nuc_min_A"] = round(float(np.min(d_ln)), 2)
            out["native_lig_to_nuc_centroid_A"] = round(float(np.linalg.norm(lig_coords.mean(axis=0) - nuc_coords.mean(axis=0))), 2)
            comb_with_nuc = np.vstack([comb_coords, nuc_coords])
            els_with_nuc = comb_els + nuc_els
            sasa_lig_nuc = sum(compute_sasa_vectorized(comb_with_nuc, els_with_nuc, target_indices=lig_comb_idx, n_points=n_points).values())
            out["bsa_with_nuc_diff_A2"] = round(abs(sasa_lig_complex - sasa_lig_nuc), 4)

        # Independent Euclidean min dist from Cys727.SG to ligand heavy atoms
        if c727_sg_idx:
            sg_coord = rec_coords[c727_sg_idx[0]]
            sg_dists = np.linalg.norm(lig_coords - sg_coord, axis=1)
            out["cys727_sg_lig_min_dist_A"] = round(float(np.min(sg_dists)), 3)

        # Per-residue pocket contacts (<= 4.5 A) & non-bonded clashes (< 2.0 A)
        prot_only_n = len(prot_atoms)
        res_to_idx: dict[int, list[int]] = defaultdict(list)
        for k in range(prot_only_n):
            res_to_idx[prot_atoms[k]["seq"]].append(k)

        contacts = []
        clashes = []
        for resseq, idxs in sorted(res_to_idx.items()):
            sub_d = d_rec_lig[idxs, :]
            min_flat = int(np.argmin(sub_d))
            r_loc, l_loc = divmod(min_flat, sub_d.shape[1])
            min_dist = float(sub_d[r_loc, l_loc])
            p_atom = prot_atoms[idxs[r_loc]]
            l_atom = lig_atoms[l_loc]
            if min_dist <= 4.5:
                d_sasa_res = sum(sasa_rec_apo_map[k] - sasa_comb_subset.get(k, sasa_rec_apo_map[k]) for k in idxs)
                contacts.append({
                    "resseq": resseq,
                    "resname": p_atom["comp"],
                    "aa1": AA3_TO_1.get(p_atom["comp"], "X"),
                    "domain_region": domain_region(resseq),
                    "min_dist_A": round(min_dist, 3),
                    "nearest_protein_atom": p_atom["atom"],
                    "nearest_lig_atom": l_atom["atom"],
                    "delta_sasa_A2": round(d_sasa_res, 2),
                    "is_covalent_site": bool(resseq == 727 and covale_bond_A is not None),
                })
            # Check all atom pairs for < 2.0 A non-bonded clashes (excluding the covalent CYS727.SG--covale_atom bond)
            for ri_local, k_prot in enumerate(idxs):
                for li_local in range(len(lig_atoms)):
                    dij = float(sub_d[ri_local, li_local])
                    if dij < 2.0:
                        pa = prot_atoms[k_prot]
                        la = lig_atoms[li_local]
                        if pa["seq"] == 727 and pa["atom"] == "SG" and covale_bond_A is not None and la["atom"] == covale_lig_atom:
                            continue
                        clashes.append({
                            "prot": f"{pa['comp']}{pa['seq']}.{pa['atom']}",
                            "lig": f"{la['comp']}.{la['atom']}",
                            "dist_A": round(dij, 3),
                        })

        out.update({
            "cys727_holo_sasa_A2": round(c727_holo_sasa, 2),
            "cys727_sg_holo_sasa_A2": round(c727_sg_holo_sasa, 2),
            "sasa_lig_free_A2": round(sasa_lig_free, 2),
            "sasa_lig_complex_A2": round(sasa_lig_complex, 2),
            "bsa_total_A2": round(bsa_total, 2),
            "delta_sasa_lig_A2": round(delta_sasa_lig, 2),
            "delta_sasa_prot_A2": round(delta_sasa_prot, 2),
            "pct_lig_buried": round(pct_buried, 2),
            "pocket_contacts": contacts,
            "pocket_res_set": {c["resseq"] for c in contacts},
            "nonbonded_clashes_lt2A": len(clashes),
            "clash_details": clashes,
        })

    return out


def main() -> None:
    print("[1/5] Downloading/parsing 14 WRN mmCIF structures & RCSB metadata...")
    recq_map, recq_audit = build_recq_paralog_conservation()
    wrn_uniprot_seq = json.loads((UNIPROT_DIR / "Q14191.json").read_text(encoding="utf-8"))["sequence"]["value"]

    parsed: dict[str, dict[str, Any]] = {}
    for spec in STRUCTURE_SPECS:
        pid = spec["pdb_id"]
        cif_path, meta = download_pdb_and_meta(pid)
        lines = cif_path.read_text(encoding="utf-8", errors="replace").splitlines()
        atoms, parse_stats = parse_atom_sites(lines, alt_pref="A")
        covale_rows = parse_cif_category(lines, "_struct_conn")
        ref_rows = parse_cif_category(lines, "_struct_ref_seq")
        dif_rows = parse_cif_category(lines, "_struct_ref_seq_dif")
        cit_rows = parse_cif_category(lines, "_citation")
        cit_authors = [r.get("_citation_author.name", "") for r in parse_cif_category(lines, "_citation_author")]

        # Identify protein chains
        prot_chains = sorted({a["chain"] for a in atoms if a["group"] == "ATOM" and a["comp"] in AA3_TO_1})
        primary_ch = prot_chains[0]

        # Sequence verification against UniProt Q14191 strictly within _struct_ref_seq aligned span
        aligned_beg, aligned_end = 1, len(wrn_uniprot_seq)
        for rr in ref_rows:
            if rr.get("_struct_ref_seq.pdbx_strand_id") == primary_ch and rr.get("_struct_ref_seq.pdbx_db_accession") == "Q14191":
                try:
                    aligned_beg = int(rr.get("_struct_ref_seq.db_align_beg", "1"))
                    aligned_end = int(rr.get("_struct_ref_seq.db_align_end", str(len(wrn_uniprot_seq))))
                except ValueError:
                    pass
                break

        modeled_res = {}
        for a in atoms:
            if a["group"] == "ATOM" and a["chain"] == primary_ch and a["atom"] == "CA" and a["comp"] in AA3_TO_1:
                modeled_res[a["seq"]] = AA3_TO_1[a["comp"]]
        modeled_mismatches = []
        modeled_tag_residues = []
        for pos, aa in sorted(modeled_res.items()):
            if aligned_beg <= pos <= aligned_end:
                if 1 <= pos <= len(wrn_uniprot_seq) and wrn_uniprot_seq[pos - 1] != aa:
                    modeled_mismatches.append(f"{wrn_uniprot_seq[pos - 1]}{pos}{aa}")
            else:
                modeled_tag_residues.append(f"{aa}{pos}")

        dif_non_tag = []
        dif_tags = []
        for d in dif_rows:
            det = str(d.get("_struct_ref_seq_dif.details", ""))
            entry_d = {
                "chain": d.get("_struct_ref_seq_dif.pdbx_pdb_strand_id", ""),
                "db_mon": d.get("_struct_ref_seq_dif.db_mon_id", ""),
                "seq_num": d.get("_struct_ref_seq_dif.pdbx_auth_seq_num", ""),
                "mon": d.get("_struct_ref_seq_dif.mon_id", ""),
                "details": det,
            }
            if any(k in det.lower() for k in ("expression tag", "cloning", "initiating")):
                dif_tags.append(entry_d)
            else:
                dif_non_tag.append(entry_d)

        # Primary chain SASA + contacts
        primary_analysis = analyze_single_chain(atoms, primary_ch, spec["comp_id"], covale_rows, n_points=160)

        # Multi-copy ASU analysis
        asu_chain_results = {primary_ch: primary_analysis}
        for ch in prot_chains[1:]:
            asu_chain_results[ch] = analyze_single_chain(atoms, ch, spec["comp_id"], covale_rows, n_points=160)

        # Build CA dictionary for primary chain (and other chains)
        ca_by_chain: dict[str, dict[int, np.ndarray]] = {}
        for ch in prot_chains:
            ca_by_chain[ch] = {
                a["seq"]: np.array([a["x"], a["y"], a["z"]], dtype=np.float64)
                for a in atoms
                if a["group"] == "ATOM" and a["chain"] == ch and a["atom"] == "CA" and a["comp"] in AA3_TO_1
            }

        res_list = meta.get("rcsb_entry_info", {}).get("resolution_combined", [])
        res_A = round(float(res_list[0]), 2) if res_list else 0.0
        rel_date = str(meta.get("rcsb_accession_info", {}).get("initial_release_date", ""))[:10]
        dep_date = str(meta.get("rcsb_accession_info", {}).get("deposit_date", ""))[:10]

        # Cofactors list (nucleotides + DNA + metals)
        cofactors = []
        nucs_present = sorted({a["comp"] for a in primary_analysis["nuc_atoms"]})
        cofactors.extend(nucs_present)
        dna_chains = sorted({a["chain"] for a in atoms if a["group"] == "ATOM" and a["comp"] in ("DA", "DT", "DG", "DC")})
        if dna_chains:
            cofactors.append("ssDNA")
        metals_present = sorted({a["comp"] for a in primary_analysis["metal_atoms"]})
        cofactors.extend(metals_present)

        parsed[pid] = {
            "spec": spec,
            "lines": lines,
            "atoms": atoms,
            "parse_stats": parse_stats,
            "covale_rows": covale_rows,
            "prot_chains": prot_chains,
            "primary_chain": primary_ch,
            "dna_chains": dna_chains,
            "ca_by_chain": ca_by_chain,
            "primary": primary_analysis,
            "asu": asu_chain_results,
            "resolution_A": res_A,
            "release_date": rel_date,
            "deposit_date": dep_date,
            "cofactors": ", ".join(cofactors) if cofactors else "None",
            "title": meta.get("struct", {}).get("title", ""),
            "citations": cit_rows,
            "citation_authors": cit_authors,
            "uniprot_spans": [
                {
                    "chain": r.get("_struct_ref_seq.pdbx_strand_id", ""),
                    "acc": r.get("_struct_ref_seq.pdbx_db_accession", ""),
                    "beg": r.get("_struct_ref_seq.db_align_beg", ""),
                    "end": r.get("_struct_ref_seq.db_align_end", ""),
                }
                for r in ref_rows
            ],
            "dif_tags_count": len(dif_tags),
            "modeled_tag_residues": modeled_tag_residues,
            "dif_non_tag": dif_non_tag,
            "modeled_mismatches_vs_Q14191": modeled_mismatches,
        }
        print(
            f"  {pid} ({spec['ligand_name']}): res={res_A:.2f} A, ch={primary_ch} (n={len(prot_chains)}), "
            f"cov={primary_analysis['cys727_covale_bond_A']}, BSA={primary_analysis['bsa_total_A2']}, "
            f"buried={primary_analysis['pct_lig_buried']}%, clashes<2A={primary_analysis['nonbonded_clashes_lt2A']}"
        )

    print("[2/5] Computing RecA1-aligned RecA2 hinge kinematics & ATP/ssDNA distances...")
    common_ca = sorted(set.intersection(*(set(parsed[s["pdb_id"]]["ca_by_chain"][parsed[s["pdb_id"]]["primary_chain"]].keys()) for s in STRUCTURE_SPECS)))
    reca1_ca = [r for r in common_ca if 530 <= r <= 724]
    reca2_ca = [r for r in common_ca if 749 <= r <= 899]
    reca2_plus_zn_ca = [r for r in common_ca if 749 <= r <= 939]

    # Reference frames: 9S19 (active-like ATPgS+ssDNA, chain A) and 9S1A (apo, chain A)
    ref_9S19_ca = parsed["9S19"]["ca_by_chain"]["A"]
    ref_9S1A_ca = parsed["9S1A"]["ca_by_chain"]["A"]
    P_ref19_r1 = np.array([ref_9S19_ca[r] for r in reca1_ca])
    P_ref19_r2 = np.array([ref_9S19_ca[r] for r in reca2_ca])
    P_ref19_r2zn = np.array([ref_9S19_ca[r] for r in reca2_plus_zn_ca])
    P_ref1A_r1 = np.array([ref_9S1A_ca[r] for r in reca1_ca])
    P_ref1A_r2 = np.array([ref_9S1A_ca[r] for r in reca2_ca])

    # Extract 9S19 chain A AGS and paired ssDNA (verify which DNA chain C vs D is closest to chain A)
    ags_9S19_coords = np.array([[a["x"], a["y"], a["z"]] for a in parsed["9S19"]["primary"]["nuc_atoms"]], dtype=np.float64)
    ags_9S19_centroid = ags_9S19_coords.mean(axis=0)
    protA_9S19_coords = np.array([[a["x"], a["y"], a["z"]] for a in parsed["9S19"]["primary"]["prot_atoms"]], dtype=np.float64)
    best_dna_chain = None
    best_dna_dist = 1e9
    dna_coords_by_ch = {}
    for dch in parsed["9S19"]["dna_chains"]:
        dc = np.array(
            [[a["x"], a["y"], a["z"]] for a in parsed["9S19"]["atoms"] if a["group"] == "ATOM" and a["chain"] == dch and a["comp"] in ("DA", "DT", "DG", "DC")],
            dtype=np.float64,
        )
        dna_coords_by_ch[dch] = dc
        md = float(np.min(np.linalg.norm(protA_9S19_coords[:, None, :] - dc[None, :, :], axis=2)))
        if md < best_dna_dist:
            best_dna_dist = md
            best_dna_chain = dch
    ssdna_9S19_coords = dna_coords_by_ch[best_dna_chain]

    # Precompute alignments and cross-frame distances
    kinematics: dict[str, dict[str, Any]] = {}
    aligned_lig_in_9S19: dict[str, np.ndarray] = {}
    for spec in STRUCTURE_SPECS:
        pid = spec["pdb_id"]
        ch = parsed[pid]["primary_chain"]
        ca = parsed[pid]["ca_by_chain"][ch]
        X_r1 = np.array([ca[r] for r in reca1_ca])
        X_r2 = np.array([ca[r] for r in reca2_ca])
        X_r2zn = np.array([ca[r] for r in reca2_plus_zn_ca])

        # Align X onto 9S19 RecA1
        R19, t19, r1_rmsd19 = kabsch(X_r1, P_ref19_r1)
        X_r2_in19 = X_r2 @ R19.T + t19
        X_r2zn_in19 = X_r2zn @ R19.T + t19
        R_hinge19, _, r2_int_rmsd19 = kabsch(P_ref19_r2, X_r2_in19)
        rot19_deg = rotation_angle_deg(R_hinge19)
        shift19_A = float(np.linalg.norm(X_r2_in19.mean(axis=0) - P_ref19_r2.mean(axis=0)))
        R_hinge19zn, _, _ = kabsch(P_ref19_r2zn, X_r2zn_in19)
        rot19zn_deg = rotation_angle_deg(R_hinge19zn)

        # Align X onto 9S1A (apo) RecA1
        R1A, t1A, r1_rmsd1A = kabsch(X_r1, P_ref1A_r1)
        X_r2_in1A = X_r2 @ R1A.T + t1A
        R_hinge1A, _, _ = kabsch(P_ref1A_r2, X_r2_in1A)
        rot1A_deg = rotation_angle_deg(R_hinge1A)
        shift1A_A = float(np.linalg.norm(X_r2_in1A.mean(axis=0) - P_ref1A_r2.mean(axis=0)))

        # Ligand distances to superposed 9S19 AGS & ssDNA
        lig_atoms = parsed[pid]["primary"]["lig_atoms"]
        lig_to_atp_cent = ""
        lig_to_atp_min = ""
        lig_to_dna_min = ""
        if lig_atoms:
            lc = np.array([[a["x"], a["y"], a["z"]] for a in lig_atoms], dtype=np.float64)
            lc_in19 = lc @ R19.T + t19
            aligned_lig_in_9S19[pid] = lc_in19
            lig_to_atp_cent = round(float(np.linalg.norm(lc_in19.mean(axis=0) - ags_9S19_centroid)), 2)
            lig_to_atp_min = round(float(np.min(np.linalg.norm(lc_in19[:, None, :] - ags_9S19_coords[None, :, :], axis=2))), 2)
            lig_to_dna_min = round(float(np.min(np.linalg.norm(lc_in19[:, None, :] - ssdna_9S19_coords[None, :, :], axis=2))), 2)

        kinematics[pid] = {
            "reca1_rmsd_vs_9S19_A": round(r1_rmsd19, 3),
            "reca2_internal_rmsd_vs_9S19_A": round(r2_int_rmsd19, 3),
            "reca2_rot_vs_9S19_deg": round(rot19_deg, 2),
            "reca2_plus_zn_rot_vs_9S19_deg": round(rot19zn_deg, 2),
            "reca2_centroid_shift_vs_9S19_A": round(shift19_A, 2),
            "reca1_rmsd_vs_9S1A_A": round(r1_rmsd1A, 3),
            "reca2_rot_vs_9S1A_deg": round(rot1A_deg, 2),
            "reca2_centroid_shift_vs_9S1A_A": round(shift1A_A, 2),
            "lig_to_atp_centroid_A": lig_to_atp_cent,
            "lig_to_atp_min_A": lig_to_atp_min,
            "lig_to_ssdna_min_A": lig_to_dna_min,
            "R_to_9S19": R19,
            "t_to_9S19": t19,
        }

    # Pocket Jaccard overlaps
    set_13DY = parsed["13DY"]["primary"]["pocket_res_set"]
    set_9S18 = parsed["9S18"]["primary"]["pocket_res_set"]
    inhibitor_pids = [s["pdb_id"] for s in STRUCTURE_SPECS if s["comp_id"]]
    jaccard_matrix: dict[str, dict[str, float]] = {}
    for p1 in inhibitor_pids:
        s1 = parsed[p1]["primary"]["pocket_res_set"]
        jaccard_matrix[p1] = {}
        for p2 in inhibitor_pids:
            s2 = parsed[p2]["primary"]["pocket_res_set"]
            jaccard_matrix[p1][p2] = round(len(s1 & s2) / max(1, len(s1 | s2)), 3)

    print("[3/5] Running 960-point SASA convergence, 10AK altloc-B, and multi-copy ASU symmetry audits...")
    conv_audit = {}
    for pid in ("10AK", "13DY", "9S18", "11KN", "10AP", "9QBU"):
        ch = parsed[pid]["primary_chain"]
        r160 = parsed[pid]["primary"]
        r960 = analyze_single_chain(parsed[pid]["atoms"], ch, parsed[pid]["spec"]["comp_id"], parsed[pid]["covale_rows"], n_points=960)
        conv_audit[pid] = {
            "sasa_lig_free_160": r160["sasa_lig_free_A2"],
            "sasa_lig_free_960": r960["sasa_lig_free_A2"],
            "delta_free_A2": round(r960["sasa_lig_free_A2"] - r160["sasa_lig_free_A2"], 2),
            "bsa_total_160": r160["bsa_total_A2"],
            "bsa_total_960": r960["bsa_total_A2"],
            "delta_bsa_A2": round(r960["bsa_total_A2"] - r160["bsa_total_A2"], 2),
            "pct_buried_160": r160["pct_lig_buried"],
            "pct_buried_960": r960["pct_lig_buried"],
            "delta_pct_buried_pp": round(r960["pct_lig_buried"] - r160["pct_lig_buried"], 2),
            "cys727_apo_160": r160["cys727_apo_sasa_A2"],
            "cys727_apo_960": r960["cys727_apo_sasa_A2"],
            "delta_cys727_apo_A2": round(r960["cys727_apo_sasa_A2"] - r160["cys727_apo_sasa_A2"], 2),
        }

    # 10AK altloc A vs B sensitivity
    atoms_10AK_B, _ = parse_atom_sites(parsed["10AK"]["lines"], alt_pref="B")
    res_10AK_B = analyze_single_chain(atoms_10AK_B, "A", "A1C4L", parsed["10AK"]["covale_rows"], n_points=160)
    altloc_10AK_audit = {
        "altloc_A_bsa_A2": parsed["10AK"]["primary"]["bsa_total_A2"],
        "altloc_B_bsa_A2": res_10AK_B["bsa_total_A2"],
        "altloc_A_pct_buried": parsed["10AK"]["primary"]["pct_lig_buried"],
        "altloc_B_pct_buried": res_10AK_B["pct_lig_buried"],
        "altloc_A_cys727_sg_min_A": parsed["10AK"]["primary"]["cys727_sg_lig_min_dist_A"],
        "altloc_B_cys727_sg_min_A": res_10AK_B["cys727_sg_lig_min_dist_A"],
        "altloc_A_clashes_lt2A": parsed["10AK"]["primary"]["nonbonded_clashes_lt2A"],
        "altloc_B_clashes_lt2A": res_10AK_B["nonbonded_clashes_lt2A"],
    }

    # Multi-copy ASU symmetry audit
    asu_audit = {}
    for spec in STRUCTURE_SPECS:
        pid = spec["pdb_id"]
        if len(parsed[pid]["prot_chains"]) > 1:
            chA, chB = parsed[pid]["prot_chains"][0], parsed[pid]["prot_chains"][1]
            aA, aB = parsed[pid]["asu"][chA], parsed[pid]["asu"][chB]
            caA, caB = parsed[pid]["ca_by_chain"][chA], parsed[pid]["ca_by_chain"][chB]
            common_ab = sorted(set(caA.keys()) & set(caB.keys()))
            _, _, ab_all_rmsd = kabsch(np.array([caA[r] for r in common_ab]), np.array([caB[r] for r in common_ab]))
            # RecA2 rot difference between chain A and chain B relative to 9S19
            r1_b = np.array([caB[r] for r in reca1_ca if r in caB])
            r1_19 = np.array([ref_9S19_ca[r] for r in reca1_ca if r in caB])
            r2_b = np.array([caB[r] for r in reca2_ca if r in caB])
            r2_19 = np.array([ref_9S19_ca[r] for r in reca2_ca if r in caB])
            Rb, tb, _ = kabsch(r1_b, r1_19)
            Rhb, _, _ = kabsch(r2_19, r2_b @ Rb.T + tb)
            rotB = round(rotation_angle_deg(Rhb), 2)
            asu_audit[pid] = {
                "chains": [chA, chB],
                "common_ca_count": len(common_ab),
                "chainA_vs_chainB_ca_rmsd_A": round(ab_all_rmsd, 3),
                "chainA_reca2_rot_vs_9S19_deg": kinematics[pid]["reca2_rot_vs_9S19_deg"],
                "chainB_reca2_rot_vs_9S19_deg": rotB,
                "chainA_cys727_apo_sasa_A2": aA["cys727_apo_sasa_A2"],
                "chainB_cys727_apo_sasa_A2": aB["cys727_apo_sasa_A2"],
                "chainA_bsa_total_A2": aA["bsa_total_A2"],
                "chainB_bsa_total_A2": aB["bsa_total_A2"],
                "chainA_pct_buried": aA["pct_lig_buried"],
                "chainB_pct_buried": aB["pct_lig_buried"],
                "chainA_covale_bond_A": aA["cys727_covale_bond_A"],
                "chainB_covale_bond_A": aB["cys727_covale_bond_A"],
            }

    print("[4/5] Writing wrn_sasa_summary.csv & wrn_pocket_contacts.csv...")
    summary_rows = []
    for spec in STRUCTURE_SPECS:
        pid = spec["pdb_id"]
        p = parsed[pid]
        pr = p["primary"]
        k = kinematics[pid]
        s_set = pr["pocket_res_set"]
        j13 = round(len(s_set & set_13DY) / max(1, len(s_set | set_13DY)), 3) if s_set else ""
        j9s = round(len(s_set & set_9S18) / max(1, len(s_set | set_9S18)), 3) if s_set else ""
        tag_detail = f"; modeled tag: {','.join(p['modeled_tag_residues'])}" if p["modeled_tag_residues"] else ""
        mut_note = (
            f"0 internal ({p['dif_tags_count']} N-term tag{tag_detail})"
            if not p["modeled_mismatches_vs_Q14191"] and not p["dif_non_tag"]
            else "; ".join(p["modeled_mismatches_vs_Q14191"] + [str(x) for x in p["dif_non_tag"]])
        )
        summary_rows.append({
            "pdb_id": pid,
            "team_program": spec["team"],
            "ligand_name": spec["ligand_name"],
            "comp_id": spec["comp_id"],
            "binding_mode": spec["binding_mode"],
            "resolution_A": f"{p['resolution_A']:.2f}",
            "release_date": p["release_date"],
            "primary_chain": p["primary_chain"],
            "asu_copies": len(p["prot_chains"]),
            "co_bound_cofactors": p["cofactors"],
            "cys727_covale_bond_A": pr["cys727_covale_bond_A"],
            "cys727_covale_atom": pr["cys727_covale_atom"],
            "cys727_sg_lig_min_dist_A": pr["cys727_sg_lig_min_dist_A"],
            "cys727_apo_sasa_A2": pr["cys727_apo_sasa_A2"],
            "cys727_holo_sasa_A2": pr["cys727_holo_sasa_A2"],
            "cys727_sg_apo_sasa_A2": pr["cys727_sg_apo_sasa_A2"],
            "cys727_sg_holo_sasa_A2": pr["cys727_sg_holo_sasa_A2"],
            "lig_heavy_atoms": pr["lig_heavy_atoms"] if spec["comp_id"] else "",
            "sasa_lig_free_A2": pr["sasa_lig_free_A2"],
            "sasa_lig_complex_A2": pr["sasa_lig_complex_A2"],
            "bsa_total_A2": pr["bsa_total_A2"],
            "pct_lig_buried": pr["pct_lig_buried"],
            "reca1_rmsd_vs_9S19_A": k["reca1_rmsd_vs_9S19_A"],
            "reca2_rot_vs_9S19_deg": k["reca2_rot_vs_9S19_deg"],
            "reca2_centroid_shift_vs_9S19_A": k["reca2_centroid_shift_vs_9S19_A"],
            "reca2_rot_vs_9S1A_deg": k["reca2_rot_vs_9S1A_deg"],
            "reca2_centroid_shift_vs_9S1A_A": k["reca2_centroid_shift_vs_9S1A_A"],
            "lig_to_atp_centroid_A": k["lig_to_atp_centroid_A"],
            "lig_to_atp_min_A": k["lig_to_atp_min_A"],
            "lig_to_ssdna_min_A": k["lig_to_ssdna_min_A"],
            "pocket_res_count_4p5A": len(s_set) if spec["comp_id"] else "",
            "jaccard_vs_13DY": j13,
            "jaccard_vs_9S18": j9s,
            "nonbonded_clashes_lt2A": pr["nonbonded_clashes_lt2A"],
            "construct_mutations_reported": mut_note,
        })

    with (BASE_DIR / "wrn_sasa_summary.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    contact_rows = []
    for spec in STRUCTURE_SPECS:
        pid = spec["pdb_id"]
        if not spec["comp_id"]:
            continue
        for c in parsed[pid]["primary"]["pocket_contacts"]:
            pos = c["resseq"]
            rm = recq_map.get(pos, {})
            wt1 = c["aa1"]
            blm = rm.get("BLM", "-")
            rq4 = rm.get("RECQL4", "-")
            rq5 = rm.get("RECQL5", "-")
            rql = rm.get("RECQL", "-")
            n_cons = 1 + sum(1 for x in (blm, rq4, rq5, rql) if x != "-" and x[0] == wt1)
            contact_rows.append({
                "pdb_id": pid,
                "ligand_name": spec["ligand_name"],
                "comp_id": spec["comp_id"],
                "binding_mode": spec["binding_mode"],
                "resseq": pos,
                "resname": c["resname"],
                "aa1": wt1,
                "domain_region": c["domain_region"],
                "min_dist_A": c["min_dist_A"],
                "nearest_protein_atom": c["nearest_protein_atom"],
                "nearest_lig_atom": c["nearest_lig_atom"],
                "delta_sasa_A2": c["delta_sasa_A2"],
                "is_covalent_site": c["is_covalent_site"],
                "BLM_aligned": blm,
                "RECQL4_aligned": rq4,
                "RECQL5_aligned": rq5,
                "RECQL_aligned": rql,
                "recq_conservation_frac": round(n_cons / 5.0, 2),
            })

    with (BASE_DIR / "wrn_pocket_contacts.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(contact_rows[0].keys()))
        w.writeheader()
        w.writerows(contact_rows)

    print("[5/5] Fetching live ClinVar WRN missense variants & computing exact 3D distances...")
    clinvar_vars, clinvar_audit = fetch_clinvar_wrn_helicase()

    def min_res_to_target(pid: str, resseq: int, target_coords: np.ndarray) -> tuple[Any, str, str]:
        ratoms = [a for a in parsed[pid]["primary"]["prot_atoms"] if a["seq"] == resseq]
        if not ratoms or len(target_coords) == 0:
            return "", "", "unmodeled"
        rc = np.array([[a["x"], a["y"], a["z"]] for a in ratoms], dtype=np.float64)
        d = np.linalg.norm(rc[:, None, :] - target_coords[None, :, :], axis=2)
        bi = int(np.argmin(np.min(d, axis=1)))
        md = float(np.min(d[bi]))
        aname = ratoms[bi]["atom"]
        ctype = ("backbone" if aname in BACKBONE_ATOMS else "sidechain") if md <= 6.0 else "distal"
        return round(md, 2), aname, ctype

    lig_10AK = np.array([[a["x"], a["y"], a["z"]] for a in parsed["10AK"]["primary"]["lig_atoms"]])
    lig_13DY = np.array([[a["x"], a["y"], a["z"]] for a in parsed["13DY"]["primary"]["lig_atoms"]])
    lig_9S18 = np.array([[a["x"], a["y"], a["z"]] for a in parsed["9S18"]["primary"]["lig_atoms"]])

    # Compute exact 3D distances for every ClinVar helicase missense variant
    enriched_cv = []
    for v in clinvar_vars:
        pos = v["resseq"]
        d10, a10, t10 = min_res_to_target("10AK", pos, lig_10AK)
        d13, a13, t13 = min_res_to_target("13DY", pos, lig_13DY)
        d98, a98, t98 = min_res_to_target("9S18", pos, lig_9S18)
        dags, _, _ = min_res_to_target("9S19", pos, ags_9S19_coords)
        ddna, _, _ = min_res_to_target("9S19", pos, ssdna_9S19_coords)
        allo_min = min([x for x in (d10, d13, d98) if x != ""], default=999.0)
        enriched_cv.append({
            **v,
            "min_dist_10AK_A1C4L_A": d10,
            "nearest_atom_10AK": a10,
            "contact_type_10AK": t10,
            "min_dist_13DY_VVD214_A": d13,
            "nearest_atom_13DY": a13,
            "contact_type_13DY": t13,
            "min_dist_9S18_HRO761_A": d98,
            "nearest_atom_9S18": a98,
            "contact_type_9S18": t98,
            "min_dist_9S19_AGS_A": dags,
            "min_dist_9S19_ssDNA_A": ddna,
            "nearest_allosteric_A": round(allo_min, 2) if allo_min < 999.0 else "",
            "overlap_known_resistance_site": KNOWN_RESISTANCE_SITES.get(pos, ""),
        })

    # Verify prioritized ClinVar variants via live versioned VCV XML (all P/LP, Conflicting, Benign/LB, and all <= 6.0 A from allosteric ligands or <= 4.5 A from ATP/ssDNA)
    prio_vids = [
        v["variation_id"]
        for v in enriched_cv
        if v["clinical_significance_group"] in ("Pathogenic_or_Likely_Pathogenic", "Conflicting", "Benign_or_Likely_Benign")
        or (v["nearest_allosteric_A"] != "" and float(v["nearest_allosteric_A"]) <= 6.0)
        or v["resseq"] in KNOWN_RESISTANCE_SITES
    ]
    vcv_xml_map = fetch_clinvar_vcv_xml_verify(prio_vids[:120])

    # Sort ClinVar table: P/LP first, Conflicting second, then by nearest allosteric distance, then position
    grp_rank = {
        "Pathogenic_or_Likely_Pathogenic": 0,
        "Conflicting": 1,
        "Uncertain_Significance": 2,
        "Benign_or_Likely_Benign": 3,
        "Other_or_Not_Provided": 4,
    }
    enriched_cv.sort(key=lambda x: (grp_rank.get(x["clinical_significance_group"], 5), float(x["nearest_allosteric_A"]) if x["nearest_allosteric_A"] != "" else 999.0, x["resseq"], x["variation_id"]))

    for v in enriched_cv:
        xm = vcv_xml_map.get(v["variation_id"], {})
        v["vcv_accession_version"] = xm.get("vcv_accession_version", v["accession"])
        v["xml_conditions"] = xm.get("xml_conditions", "")

    with (BASE_DIR / "wrn_clinvar_3d.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(enriched_cv[0].keys()))
        w.writeheader()
        w.writerows(enriched_cv)

    # Also compute exact 3D mapping of the 4 published acquired resistance sites (L528S, C727R, G729S, F730L)
    resistance_3d = {}
    lig_11KN = np.array([[a["x"], a["y"], a["z"]] for a in parsed["11KN"]["primary"]["lig_atoms"]])
    for pos, note in sorted(KNOWN_RESISTANCE_SITES.items()):
        d10, a10, t10 = min_res_to_target("10AK", pos, lig_10AK)
        d13, a13, t13 = min_res_to_target("13DY", pos, lig_13DY)
        d98, a98, t98 = min_res_to_target("9S18", pos, lig_9S18)
        d11, a11, t11 = min_res_to_target("11KN", pos, lig_11KN)
        dags, _, _ = min_res_to_target("9S19", pos, ags_9S19_coords)
        ddna, _, _ = min_res_to_target("9S19", pos, ssdna_9S19_coords)
        resistance_3d[str(pos)] = {
            "source": note,
            "domain_region": domain_region(pos),
            "recq_paralogs": recq_map.get(pos, {}),
            "dist_10AK_A1C4L_A": d10, "atom_10AK": a10, "type_10AK": t10,
            "dist_13DY_VVD214_A": d13, "atom_13DY": a13, "type_13DY": t13,
            "dist_9S18_HRO761_A": d98, "atom_9S18": a98, "type_9S18": t98,
            "dist_11KN_MOMA021_A": d11, "atom_11KN": a11, "type_11KN": t11,
            "dist_9S19_AGS_A": dags, "dist_9S19_ssDNA_A": ddna,
        }

    # Core consensus allosteric pocket residues (>= 6 of 12 inhibitor complexes) with full RecQ paralog identities
    res_freq = Counter(c["resseq"] for c in contact_rows)
    core_pocket_conservation = []
    for pos, cnt in sorted(res_freq.items(), key=lambda x: (-x[1], x[0])):
        if cnt >= 5 or pos in (528, 727, 729, 730):
            rm = recq_map.get(pos, {})
            wt1 = wrn_uniprot_seq[pos - 1]
            n_cons = 1 + sum(1 for sym in ("BLM", "RECQL4", "RECQL5", "RECQL") if rm.get(sym, "-") != "-" and rm[sym][0] == wt1)
            core_pocket_conservation.append({
                "resseq": pos,
                "wrn_res": f"{wt1}{pos}",
                "domain_region": domain_region(pos),
                "n_complexes_of_12": cnt,
                "BLM": rm.get("BLM", "-"),
                "RECQL4": rm.get("RECQL4", "-"),
                "RECQL5": rm.get("RECQL5", "-"),
                "RECQL": rm.get("RECQL", "-"),
                "conserved_count_of_5": n_cons,
                "wrn_unique": bool(n_cons == 1),
            })

    audit_payload = {
        "methodology": {
            "sasa_method": "Vectorized 160-point Fibonacci-sphere Shrake-Rupley (probe_radius=1.40 A, Bondi vdW radii)",
            "bsa_definition": "bsa_total_A2 = 0.5 * (delta_sasa_ligand + delta_sasa_protein); pct_lig_buried = 100 * delta_sasa_ligand / sasa_lig_free",
            "atom_filters": "Model 1 only; H/D excluded; occupancy <= 0 excluded; altloc collapsed (highest occupancy, tie-break '.'/'?' then 'A')",
            "reca1_alignment_ca_count": len(reca1_ca),
            "reca1_alignment_ca_range": f"{min(reca1_ca)}-{max(reca1_ca)}",
            "reca1_alignment_ca_residues": reca1_ca,
            "reca2_rigid_body_ca_count": len(reca2_ca),
            "reca2_rigid_body_ca_range": f"{min(reca2_ca)}-{max(reca2_ca)}",
            "reca2_plus_zn_ca_count": len(reca2_plus_zn_ca),
            "reference_active_state": f"9S19 chain A (AGS + paired ssDNA chain {best_dna_chain}, min prot-DNA dist {best_dna_dist:.2f} A)",
            "reference_apo_state": "9S1A chain A",
        },
        "structures_metadata": {
            pid: {
                "title": parsed[pid]["title"],
                "resolution_A": parsed[pid]["resolution_A"],
                "release_date": parsed[pid]["release_date"],
                "deposit_date": parsed[pid]["deposit_date"],
                "primary_chain": parsed[pid]["primary_chain"],
                "all_prot_chains": parsed[pid]["prot_chains"],
                "uniprot_spans": parsed[pid]["uniprot_spans"],
                "parse_stats": parsed[pid]["parse_stats"],
                "dif_tags_count": parsed[pid]["dif_tags_count"],
                "dif_non_tag": parsed[pid]["dif_non_tag"],
                "modeled_mismatches_vs_Q14191": parsed[pid]["modeled_mismatches_vs_Q14191"],
                "native_lig_to_nuc_min_A": parsed[pid]["primary"]["native_lig_to_nuc_min_A"],
                "native_lig_to_nuc_centroid_A": parsed[pid]["primary"]["native_lig_to_nuc_centroid_A"],
                "bsa_with_nuc_diff_A2": parsed[pid]["primary"]["bsa_with_nuc_diff_A2"],
                "nonbonded_clashes_lt2A": parsed[pid]["primary"]["nonbonded_clashes_lt2A"],
                "clash_details": parsed[pid]["primary"]["clash_details"],
                "reca2_internal_rmsd_vs_9S19_A": kinematics[pid]["reca2_internal_rmsd_vs_9S19_A"],
                "reca2_plus_zn_rot_vs_9S19_deg": kinematics[pid]["reca2_plus_zn_rot_vs_9S19_deg"],
                "citation_authors_first5": parsed[pid]["citation_authors"][:5],
                "citation_pmid": parsed[pid]["citations"][0].get("_citation.pdbx_database_id_PubMed", "") if parsed[pid]["citations"] else "",
                "citation_doi": parsed[pid]["citations"][0].get("_citation.pdbx_database_id_DOI", "") if parsed[pid]["citations"] else "",
            }
            for pid in [s["pdb_id"] for s in STRUCTURE_SPECS]
        },
        "sasa_960pt_convergence_audit": conv_audit,
        "altloc_10AK_sensitivity_audit": altloc_10AK_audit,
        "asu_multicopy_symmetry_audit": asu_audit,
        "pocket_jaccard_matrix": jaccard_matrix,
        "recq_paralog_conservation_audit": recq_audit,
        "core_pocket_recq_conservation": core_pocket_conservation,
        "published_acquired_resistance_3d": resistance_3d,
        "clinvar_helicase_census": {
            **clinvar_audit,
            "vcv_xml_verified_count": len(vcv_xml_map),
            "within_4p5A_of_allosteric_count": sum(1 for v in enriched_cv if v["nearest_allosteric_A"] != "" and float(v["nearest_allosteric_A"]) <= 4.5),
            "within_6p0A_of_allosteric_count": sum(1 for v in enriched_cv if v["nearest_allosteric_A"] != "" and float(v["nearest_allosteric_A"]) <= 6.0),
        },
    }
    (BASE_DIR / "wrn_forensics_audit.json").write_text(json.dumps(audit_payload, indent=2), encoding="utf-8")
    print("[DONE] Wrote wrn_sasa_summary.csv, wrn_pocket_contacts.csv, wrn_clinvar_3d.csv, wrn_forensics_audit.json")


if __name__ == "__main__":
    main()
