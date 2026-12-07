#!/usr/bin/env python3
"""Indication-Stratified Real-World FDA FAERS Pharmacovigilance of Immune Checkpoint Inhibitors
(Pembrolizumab, Nivolumab, Ipilimumab, Dostarlimab-gxly) in Colorectal / Endometrial / MSI-H
Cancer Strata + Live Official FDA SPL Label Lexical Audit (NIH/FDA DailyMed v2).

Data Provenance:
- Primary FAERS source: Official U.S. FDA CDER FAERS Quarterly ASCII Data Extracts
  (https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html; 8 consecutive quarters,
  2024Q4-2026Q3) with strict FDA-recommended caseid deduplication (retaining maximum caseversion),
  mutually exclusive patient-case drug exposure cohorts, exact MedDRA Preferred Term matching,
  and primary/secondary suspect (PS/SS) sensitivity analysis.
- Label audit source: Official NIH/FDA DailyMed SPL XML REST API v2 (https://dailymed.nlm.nih.gov).

100% portable: zero hardcoded local user paths; all downloads cached under .cache/.
"""

from __future__ import annotations

import csv
import io
import json
import math
import re
import time
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from decimal import Decimal, ROUND_HALF_UP, getcontext
from pathlib import Path
from typing import Any

import requests

getcontext().prec = 80

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers_ascii"
LABEL_DIR = BASE_DIR / ".cache" / "dailymed_labels"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
LABEL_DIR.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "jmbailey-bio-open-science/1.0"})

# Target 8 consecutive modern quarters spanning 2 full years (2024Q4 through 2026Q3)
TARGET_QUARTERS = [
    "2024Q4", "2025Q1", "2025Q2", "2025Q3",
    "2025Q4", "2026Q1", "2026Q2", "2026Q3",
]

# Exact Title-Case MedDRA Preferred Term composites (matched case-insensitively on exact PT string)
AE_COMPOSITES: dict[str, set[str]] = {
    "Colitis_Immune": {
        "Colitis",
        "Immune-mediated enterocolitis",
        "Autoimmune colitis",
        "Enterocolitis",
        "Colitis ulcerative",
        "Immune-mediated colitis",
    },
    "Pneumonitis_ILD": {
        "Pneumonitis",
        "Interstitial lung disease",
        "Immune-mediated lung disease",
        "Immune-mediated pneumonitis",
    },
    "Myocarditis_Cardiac_irAE": {
        "Myocarditis",
        "Immune-mediated myocarditis",
        "Autoimmune myocarditis",
        "Pericarditis",
        "Myopericarditis",
    },
    "Hepatitis_Immune": {
        "Immune-mediated hepatitis",
        "Autoimmune hepatitis",
        "Hepatitis",
        "Hepatotoxicity",
        "Drug-induced liver injury",
        "Immune-mediated hepatic disorder",
    },
    "Endocrinopathy_Hypophysitis": {
        "Hypophysitis",
        "Hypopituitarism",
        "Adrenal insufficiency",
        "Adrenal crisis",
        "Secondary adrenocortical insufficiency",
        "Hypothyroidism",
        "Hyperthyroidism",
        "Thyroiditis",
        "Autoimmune thyroiditis",
        "Immune-mediated endocrinopathy",
        "Immune-mediated hypothyroidism",
        "Immune-mediated adrenal insufficiency",
        "Type 1 diabetes mellitus",
    },
    "Nausea_Vomiting_Comparator": {
        "Nausea",
        "Vomiting",
    },
    "Alopecia_NegControl": {
        "Alopecia",
    },
}

AE_COMPOSITES_LOWER: dict[str, set[str]] = {k: {t.lower() for t in v} for k, v in AE_COMPOSITES.items()}

# Colorectal / Endometrial / MSI-H / dMMR cancer MedDRA indication PT classifiers (case-level matching; exact PT terms logged verbatim)
MSIH_CRC_EC_PAT = re.compile(
    r"(colorectal|colon\s+cancer|colon\s+neoplasm|colon\s+adenocarcinoma|rectal\s+cancer|rectal\s+adenocarcinoma|"
    r"rectal\s+neoplasm|rectosigmoid|large\s+intestine|endometrial|uterine\s+cancer|uterine\s+carcinoma|"
    r"uterine\s+adenocarcinoma|microsatellite\s+instability|mismatch\s+repair|lynch\s+syndrome|dmmr|msi-h)",
    re.I,
)
CRC_ONLY_PAT = re.compile(
    r"(colorectal|colon\s+cancer|colon\s+neoplasm|colon\s+adenocarcinoma|rectal\s+cancer|rectal\s+adenocarcinoma|"
    r"rectal\s+neoplasm|rectosigmoid|large\s+intestine|anorectal)",
    re.I,
)
ENDOMETRIAL_PAT = re.compile(
    r"(endometrial|uterine\s+cancer|uterine\s+carcinoma|uterine\s+adenocarcinoma)",
    re.I,
)
MSIH_CRC_EC_EXCLUDE = re.compile(r"(benign|polyp|screening|prophylaxis|diverticul|irritable|colitis|endometriosis|fibroid|leiomyoma|disorder|infection)", re.I)

# DailyMed SPL label targets (official FDA prescribing information)
LABEL_TARGETS = [
    ("PEMBROLIZUMAB", "KEYTRUDA", "pembrolizumab", "KEYTRUDA"),
    ("NIVOLUMAB", "OPDIVO", "nivolumab", "OPDIVO"),
    ("IPILIMUMAB", "YERVOY", "ipilimumab", "YERVOY"),
    ("DOSTARLIMAB-GXLY", "JEMPERLI", "dostarlimab", "JEMPERLI"),
]


def fetch_openfda_json_strict(url: str, timeout: int = 30) -> dict[str, Any]:
    """Portable OpenFDA JSON helper enforcing NOT_FOUND->0 vs RuntimeError on real API errors."""
    resp = SESSION.get(url, timeout=timeout)
    if resp.status_code == 404:
        try:
            body = resp.json()
            err = body.get("error", {}) if isinstance(body, dict) else {}
            if str(err.get("code", "")).upper() == "NOT_FOUND" and "no matches found" in str(err.get("message", "")).lower():
                return {"meta": {"results": {"total": 0}}, "results": [], "_openfda_not_found": True}
            raise RuntimeError(f"OpenFDA HTTP 404 ({err.get('code')}): {err.get('message')}")
        except RuntimeError:
            raise
        except Exception as exc:
            raise RuntimeError(f"OpenFDA HTTP 404 unparseable response: {resp.text[:200]}") from exc
    if resp.status_code != 200:
        raise RuntimeError(f"OpenFDA HTTP {resp.status_code}: {resp.text[:200]}")
    payload = resp.json()
    if "error" in payload:
        raise RuntimeError(f"OpenFDA API error: {payload['error']}")
    return payload


def discover_faers_zip_urls() -> dict[str, str]:
    idx_cache = CACHE_DIR / "fpd_qde_faers_index.html"
    if idx_cache.exists():
        html = idx_cache.read_text(encoding="utf-8", errors="replace")
    else:
        r = SESSION.get("https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html", timeout=45)
        r.raise_for_status()
        html = r.text
        idx_cache.write_text(html, encoding="utf-8")
    urls = re.findall(r"https://fis\.fda\.gov/content/Exports/faers_ascii_(\d{4}[qQ]\d)\.zip", html)
    mapping: dict[str, str] = {}
    for m in re.finditer(r"(https://fis\.fda\.gov/content/Exports/faers_ascii_(\d{4}[qQ]\d)\.zip)", html):
        full_u, qraw = m.group(1), m.group(2).upper()
        if qraw not in mapping:
            mapping[qraw] = full_u
    return mapping


def download_quarter_zip(qtr: str, url: str) -> Path:
    zp = CACHE_DIR / f"faers_ascii_{qtr}.zip"
    if zp.exists() and zp.stat().st_size > 1_000_000:
        return zp
    print(f"  Downloading official FDA FAERS {qtr} from {url} ...")
    time.sleep(0.3)
    with SESSION.get(url, stream=True, timeout=180) as r:
        r.raise_for_status()
        tmp = zp.with_suffix(".zip.part")
        with tmp.open("wb") as fh:
            for chunk in r.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    fh.write(chunk)
        tmp.rename(zp)
    return zp


def open_zip_table(zf: zipfile.ZipFile, prefix: str) -> io.TextIOWrapper:
    """Locate ASCII/<PREFIX>*.txt inside FDA FAERS quarterly zip."""
    candidates = [
        nm for nm in zf.namelist()
        if nm.lower().endswith(".txt") and Path(nm).name.upper().startswith(prefix.upper())
    ]
    if not candidates:
        raise FileNotFoundError(f"Missing {prefix}*.txt in {zf.filename}")
    return io.TextIOWrapper(zf.open(candidates[0], "r"), encoding="utf-8", errors="replace")


def classify_ici_drug(prod_ai: str, drugname: str) -> str | None:
    p = prod_ai.upper().strip()
    d = drugname.upper().strip()
    blob = f"{p} | {d}"
    if "PEMBROLIZUMAB" in blob or "KEYTRUDA" in d:
        return "PEMBROLIZUMAB"
    if "NIVOLUMAB" in blob or "OPDIVO" in d:
        return "NIVOLUMAB"
    if "IPILIMUMAB" in blob or "YERVOY" in d:
        return "IPILIMUMAB"
    if "DOSTARLIMAB" in blob or "JEMPERLI" in d:
        return "DOSTARLIMAB-GXLY"
    return None


def rhu_str(val: float | Decimal, nd: int = 2) -> str:
    """Single-step ROUND_HALF_UP formatter directly from unrounded float or Decimal (no double-rounding)."""
    q = Decimal("10") ** (-nd)
    d = val if isinstance(val, Decimal) else Decimal(repr(val))
    return str(d.quantize(q, rounding=ROUND_HALF_UP))


def exact_fisher_two_sided_decimal(a: int, b: int, c: int, d: int) -> tuple[Decimal, float, str]:
    """Exact two-sided Fisher exact test p-value via 80-digit Decimal recurrence (no underflow, full precision)."""
    r1 = a + b
    r2 = c + d
    c1 = a + c
    n = r1 + r2
    lo = max(0, c1 - r2)
    hi = min(r1, c1)
    if lo == hi:
        return Decimal(1), 1.0, "1.000e+00"

    mode = int((r1 + 1) * (c1 + 1) // (n + 2))
    mode = max(lo, min(hi, mode))

    # Compute exact Decimal probabilities relative to mode using exact integer recurrence:
    # P(x+1)/P(x) = ((r1 - x) * (c1 - x)) / ((x + 1) * (r2 - c1 + x + 1))
    probs: dict[int, Decimal] = {mode: Decimal(1)}
    cur = Decimal(1)
    for x in range(mode, hi):
        num = Decimal((r1 - x) * (c1 - x))
        den = Decimal((x + 1) * (r2 - c1 + x + 1))
        cur = cur * num / den
        probs[x + 1] = cur
    cur = Decimal(1)
    for x in range(mode, lo, -1):
        # P(x-1)/P(x) = (x * (r2 - c1 + x)) / ((r1 - x + 1) * (c1 - x + 1))
        num = Decimal(x * (r2 - c1 + x))
        den = Decimal((r1 - x + 1) * (c1 - x + 1))
        cur = cur * num / den
        probs[x - 1] = cur

    total_mass = sum(probs.values(), Decimal(0))
    p_obs = probs[a]
    tol = p_obs * Decimal("1.000000000001")
    tail_mass = sum((v for v in probs.values() if v <= tol), Decimal(0))
    p_dec = min(Decimal(1), tail_mass / total_mass)

    # Convert cleanly to float + exact scientific string
    if p_dec == 0:
        return Decimal("1e-300"), 0.0, "< 1e-300"
    p_str = f"{p_dec:.3e}"
    try:
        p_flt = float(p_dec)
    except OverflowError:
        p_flt = 0.0
    return p_dec, p_flt, p_str


def ror_woolf_ci95(a: int, b: int, c: int, d: int) -> tuple[float, float, float, bool]:
    """Full-precision Reporting Odds Ratio & 95% Wald/Woolf CI (Haldane +0.5 applied ONLY when any cell == 0)."""
    haldane = (a == 0 or b == 0 or c == 0 or d == 0)
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if haldane:
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.959963984540054 * se)
    hi = math.exp(math.log(ror) + 1.959963984540054 * se)
    return ror, lo, hi, haldane


def benjamini_hochberg(pvals: list[Decimal]) -> list[Decimal]:
    m = len(pvals)
    if m == 0:
        return []
    indexed = sorted(enumerate(pvals), key=lambda x: x[1])
    q_out = [Decimal(1)] * m
    running_min = Decimal(1)
    for rank_idx in range(m - 1, -1, -1):
        orig_i, pv = indexed[rank_idx]
        rank = rank_idx + 1
        q = min(Decimal(1), pv * Decimal(m) / Decimal(rank))
        running_min = min(running_min, q)
        q_out[orig_i] = running_min
    return q_out


def run_dailymed_label_audit() -> list[dict[str, Any]]:
    """Fetch official NIH/FDA DailyMed SPL XML prescribing information for all 4 ICI agents."""
    print("[2/2] Running live NIH/FDA DailyMed SPL XML prescribing-information lexical audit...")
    rows = []
    # LOINC section codes in FDA Structured Product Labeling (SPL)
    LOINC_SECTIONS = {
        "boxed_warning": "34066-1",
        "indications": "34067-9",
        "warnings_precautions": "43685-7",
        "adverse_reactions": "34084-4",
    }
    LEXICAL_CHECKS = {
        "mentions_msih_dmmr": re.compile(r"(microsatellite instability|MSI-H|mismatch repair deficient|dMMR)", re.I),
        "mentions_colitis_irae": re.compile(r"(immune-mediated colitis|colitis)", re.I),
        "mentions_pneumonitis_ild": re.compile(r"(immune-mediated pneumonitis|pneumonitis|interstitial lung disease)", re.I),
        "mentions_myocarditis": re.compile(r"(myocarditis|immune-mediated myocarditis)", re.I),
        "mentions_hepatitis_irae": re.compile(r"(immune-mediated hepatitis|autoimmune hepatitis|hepatotoxicity)", re.I),
        "mentions_endocrinopathy": re.compile(r"(hypophysitis|adrenal insufficiency|thyroiditis|hypothyroidism|endocrinopath)", re.I),
        "mentions_alopecia": re.compile(r"\balopecia\b", re.I),
    }

    for generic_name, brand_key, query_name, title_must_contain in LABEL_TARGETS:
        list_cache = LABEL_DIR / f"list_{query_name}.json"
        if list_cache.exists():
            spl_list = json.loads(list_cache.read_text(encoding="utf-8"))
        else:
            time.sleep(0.25)
            r = SESSION.get(
                "https://dailymed.nlm.nih.gov/dailymed/services/v2/spls.json",
                params={"drug_name": query_name, "pagesize": 25},
                timeout=30,
            )
            r.raise_for_status()
            spl_list = r.json().get("data", [])
            list_cache.write_text(json.dumps(spl_list), encoding="utf-8")

        # Prefer originator IV monotherapy label (exclude subcutaneous hyaluronidase co-formulations like QLEX/QVANTIG)
        chosen = None
        for item in spl_list:
            t_up = item.get("title", "").upper()
            if title_must_contain in t_up and "HYALURONIDASE" not in t_up and "QLEX" not in t_up and "QVANTIG" not in t_up and "OPDUALAG" not in t_up:
                chosen = item
                break
        if chosen is None and spl_list:
            chosen = spl_list[0]
        assert chosen is not None, f"No DailyMed SPL found for {generic_name}"

        setid = chosen["setid"]
        xml_cache = LABEL_DIR / f"spl_{setid}.xml"
        if xml_cache.exists():
            xml_txt = xml_cache.read_text(encoding="utf-8", errors="replace")
        else:
            time.sleep(0.25)
            rx = SESSION.get(f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{setid}.xml", timeout=45)
            rx.raise_for_status()
            xml_txt = rx.text
            xml_cache.write_text(xml_txt, encoding="utf-8")

        root = ET.fromstring(xml_txt)
        sec_texts: dict[str, str] = {k: "" for k in LOINC_SECTIONS}
        for sec in root.iter():
            if sec.tag.endswith("section"):
                code_el = None
                for child in sec:
                    if child.tag.endswith("code"):
                        code_el = child
                        break
                if code_el is not None:
                    code_val = code_el.attrib.get("code", "")
                    for sname, loinc in LOINC_SECTIONS.items():
                        if code_val == loinc:
                            txt = " ".join(" ".join(sec.itertext()).split())
                            # Normalize Unicode hyphens/non-breaking hyphens (e.g., U+2011) to ASCII '-' for exact lexical matching
                            txt = re.sub(r"[\u2010-\u2015\u2212]", "-", txt)
                            if len(txt) > len(sec_texts[sname]):
                                sec_texts[sname] = txt

        wp_txt = sec_texts["warnings_precautions"]
        full_label_txt = " ".join(sec_texts.values())
        row: dict[str, Any] = {
            "generic_name": generic_name,
            "brand_name": brand_key,
            "dailymed_setid": setid,
            "spl_version": chosen.get("spl_version", ""),
            "published_date": chosen.get("published_date", ""),
            "label_title": chosen.get("title", ""),
            "boxed_warning_chars": len(sec_texts["boxed_warning"]),
            "indications_chars": len(sec_texts["indications"]),
            "warnings_precautions_chars": len(wp_txt),
            "adverse_reactions_chars": len(sec_texts["adverse_reactions"]),
        }
        for cname, pat in LEXICAL_CHECKS.items():
            # Check Warnings & Precautions for safety risks; Indications for MSI-H/dMMR; Adverse Reactions for alopecia
            target_txt = sec_texts["indications"] if cname == "mentions_msih_dmmr" else (
                sec_texts["adverse_reactions"] if cname == "mentions_alopecia" else wp_txt
            )
            row[cname] = bool(pat.search(target_txt))
            row[f"{cname}_count"] = len(pat.findall(full_label_txt))
        rows.append(row)
        print(
            f"  {generic_name:17s} ({brand_key}): SPL v{row['spl_version']} ({row['published_date']}) | "
            f"WP={row['warnings_precautions_chars']} chars, Box={row['boxed_warning_chars']} chars, "
            f"MSI-H={row['mentions_msih_dmmr']}, Colitis={row['mentions_colitis_irae']}, Myocarditis={row['mentions_myocarditis']}"
        )
    return rows


def main() -> None:
    print("[1/2] Downloading & deduplicating 8 official FDA CDER FAERS quarterly ASCII files (2024Q4-2026Q3)...")
    url_map = discover_faers_zip_urls()
    qtr_paths: list[tuple[str, str, Path]] = []
    for qtr in TARGET_QUARTERS:
        if qtr not in url_map:
            raise RuntimeError(f"FDA FAERS quarter {qtr} not found in index ({sorted(url_map.keys())[-10:]})")
        zp = download_quarter_zip(qtr, url_map[qtr])
        qtr_paths.append((qtr, url_map[qtr], zp))

    # Pass 1: Global caseid deduplication across all 8 quarters (keep highest (caseversion, fda_dt, primaryid))
    best_by_caseid: dict[str, tuple[int, str, int, str]] = {}
    raw_demo_rows = 0
    per_quarter_demo_counts: dict[str, int] = {}

    for qtr, _, zp in qtr_paths:
        q_cnt = 0
        with zipfile.ZipFile(zp, "r") as zf:
            with open_zip_table(zf, "DEMO") as fh:
                reader = csv.DictReader(fh, delimiter="$")
                for row in reader:
                    raw_demo_rows += 1
                    q_cnt += 1
                    pid_s = (row.get("primaryid") or "").strip()
                    cid = (row.get("caseid") or "").strip()
                    if not pid_s or not cid:
                        continue
                    try:
                        cver = int((row.get("caseversion") or "0").strip() or "0")
                        pid_i = int(pid_s)
                    except ValueError:
                        continue
                    fdt = (row.get("fda_dt") or "").strip()
                    key = (cver, fdt, pid_i, qtr)
                    prev = best_by_caseid.get(cid)
                    if prev is None or key[:3] > prev[:3]:
                        best_by_caseid[cid] = key
        per_quarter_demo_counts[qtr] = q_cnt

    kept_pids_by_qtr: dict[str, set[str]] = defaultdict(set)
    for _, _, pid_i, qtr in best_by_caseid.values():
        kept_pids_by_qtr[qtr].add(str(pid_i))

    total_dedup_cases = len(best_by_caseid)
    print(f"  Global FAERS 2024Q4-2026Q3: {raw_demo_rows:,} raw DEMO records -> {total_dedup_cases:,} unique caseids (FDA deduplicated)")

    # Pass 2: Extract ICI drug exposure, concomitant partner flags, indications, and MedDRA reactions for kept deduplicated primaryids
    pid_drugs_all: dict[str, set[str]] = defaultdict(set)
    pid_drugs_psss: dict[str, set[str]] = defaultdict(set)
    pid_concom_partners: dict[str, set[str]] = defaultdict(set)
    pid_indications: dict[str, set[str]] = defaultdict(set)
    pid_ae_flags: dict[str, set[str]] = defaultdict(set)
    msih_indication_pt_counts: Counter[str] = Counter()
    all_ici_pids: set[str] = set()

    for qtr, _, zp in qtr_paths:
        kept = kept_pids_by_qtr[qtr]
        with zipfile.ZipFile(zp, "r") as zf:
            # 2a. DRUG table -> find all deduplicated cases with any of the 4 ICI agents
            q_ici_pids: set[str] = set()
            with open_zip_table(zf, "DRUG") as fh:
                reader = csv.DictReader(fh, delimiter="$")
                for row in reader:
                    pid = (row.get("primaryid") or "").strip()
                    if pid not in kept:
                        continue
                    ici = classify_ici_drug(row.get("prod_ai") or "", row.get("drugname") or "")
                    if ici:
                        pid_drugs_all[pid].add(ici)
                        q_ici_pids.add(pid)
                        all_ici_pids.add(pid)
                        role = (row.get("role_cod") or "").strip().upper()
                        if role in ("PS", "SS"):
                            pid_drugs_psss[pid].add(ici)

            # 2a-ii. Second pass over DRUG table strictly for q_ici_pids to capture concomitant lenvatinib / carboplatin / paclitaxel
            with open_zip_table(zf, "DRUG") as fh:
                reader = csv.DictReader(fh, delimiter="$")
                for row in reader:
                    pid = (row.get("primaryid") or "").strip()
                    if pid not in q_ici_pids:
                        continue
                    blob = f"{row.get('prod_ai') or ''} | {row.get('drugname') or ''}".upper()
                    if "LENVATINIB" in blob or "LENVIMA" in blob:
                        pid_concom_partners[pid].add("LENVATINIB")
                    if "CARBOPLATIN" in blob or "PARAPLATIN" in blob:
                        pid_concom_partners[pid].add("CARBOPLATIN")
                    if "PACLITAXEL" in blob or "TAXOL" in blob or "ABRAXANE" in blob:
                        pid_concom_partners[pid].add("PACLITAXEL")

            # 2b. INDI table -> record exact MedDRA indi_pt for ICI cases (case-level matching; indi_drug_seq not restricted)
            with open_zip_table(zf, "INDI") as fh:
                reader = csv.DictReader(fh, delimiter="$")
                for row in reader:
                    pid = (row.get("primaryid") or "").strip()
                    if pid not in q_ici_pids:
                        continue
                    ipt = (row.get("indi_pt") or "").strip()
                    if ipt:
                        pid_indications[pid].add(ipt)

            # 2c. REAC table -> match exact MedDRA Preferred Terms for ICI cases
            with open_zip_table(zf, "REAC") as fh:
                reader = csv.DictReader(fh, delimiter="$")
                for row in reader:
                    pid = (row.get("primaryid") or "").strip()
                    if pid not in q_ici_pids:
                        continue
                    pt_l = (row.get("pt") or "").strip().lower()
                    if not pt_l:
                        continue
                    for comp_name, pt_set in AE_COMPOSITES_LOWER.items():
                        if pt_l in pt_set:
                            pid_ae_flags[pid].add(comp_name)

    # Identify colorectal / endometrial / MSI-H cancer cases, strict CRC_Only stratum (CRC without EC), and no-lenvatinib/carboplatin/paclitaxel sensitivity stratum
    msih_crc_ec_pids: set[str] = set()
    crc_has_crc_pids: set[str] = set()
    crc_only_pids: set[str] = set()
    ec_has_ec_pids: set[str] = set()
    no_lenv_cp_pids: set[str] = set()
    for pid in all_ici_pids:
        matched_pts = []
        for ipt in pid_indications.get(pid, set()):
            if MSIH_CRC_EC_PAT.search(ipt) and not MSIH_CRC_EC_EXCLUDE.search(ipt):
                matched_pts.append(ipt)
        if matched_pts:
            msih_crc_ec_pids.add(pid)
            for mpt in matched_pts:
                msih_indication_pt_counts[mpt] += 1
            has_crc = any(CRC_ONLY_PAT.search(mpt) for mpt in matched_pts)
            has_ec = any(ENDOMETRIAL_PAT.search(mpt) for mpt in matched_pts)
            if has_crc:
                crc_has_crc_pids.add(pid)
            if has_ec:
                ec_has_ec_pids.add(pid)
            if has_crc and not has_ec:
                crc_only_pids.add(pid)
            if not (pid_concom_partners.get(pid, set()) & {"LENVATINIB", "CARBOPLATIN", "PACLITAXEL"}):
                no_lenv_cp_pids.add(pid)

    print(
        f"  Deduplicated ICI cases (all indications): {len(all_ici_pids):,} | "
        f"CRC/Endometrial/MSI-H: {len(msih_crc_ec_pids):,} | CRC_Only (excl. EC): {len(crc_only_pids):,} | "
        f"No_Lenvatinib_No_CarboPacli: {len(no_lenv_cp_pids):,}"
    )

    # Build mutually exclusive cohort membership helper
    def assign_cohort(drug_set: set[str]) -> str | None:
        has_p = "PEMBROLIZUMAB" in drug_set
        has_n = "NIVOLUMAB" in drug_set
        has_i = "IPILIMUMAB" in drug_set
        has_d = "DOSTARLIMAB-GXLY" in drug_set
        if has_n and has_i and not has_p and not has_d:
            return "DUAL_NIVO_IPI"
        if has_p and not has_n and not has_i and not has_d:
            return "MONO_PEMBRO"
        if has_n and not has_p and not has_i and not has_d:
            return "MONO_NIVO"
        if has_d and not has_p and not has_n and not has_i:
            return "MONO_DOSTAR"
        return None  # mixed/other combinations (e.g. ipi mono, pembro+ipi) excluded from pairwise clean cohorts

    def build_cohort_sets(pids: set[str], drug_map: dict[str, set[str]]) -> dict[str, set[str]]:
        cohorts: dict[str, set[str]] = defaultdict(set)
        for pid in pids:
            ds = drug_map.get(pid, set())
            c = assign_cohort(ds)
            if c:
                cohorts[c].add(pid)
        cohorts["MONO_PD1_ALL"] = cohorts["MONO_PEMBRO"] | cohorts["MONO_NIVO"] | cohorts["MONO_DOSTAR"]
        return cohorts

    cohorts_crc_all = build_cohort_sets(msih_crc_ec_pids, pid_drugs_all)
    cohorts_crc_only = build_cohort_sets(crc_only_pids, pid_drugs_all)
    cohorts_no_lenv_cp = build_cohort_sets(no_lenv_cp_pids, pid_drugs_all)
    cohorts_crc_psss = build_cohort_sets(msih_crc_ec_pids, pid_drugs_psss)
    cohorts_any_all = build_cohort_sets(all_ici_pids, pid_drugs_all)

    # Persist exact tumor-mix and concomitant partner proportions per cohort inside CRC_EC_MSIH_AllRoles
    cohort_confounding_profile: dict[str, dict[str, Any]] = {}
    for cname in ("DUAL_NIVO_IPI", "MONO_PEMBRO", "MONO_DOSTAR", "MONO_NIVO", "MONO_PD1_ALL"):
        pids = cohorts_crc_all[cname]
        n = max(1, len(pids))
        n_crc = sum(1 for p in pids if p in crc_has_crc_pids)
        n_crc_excl_ec = sum(1 for p in pids if p in crc_only_pids)
        n_ec = sum(1 for p in pids if p in ec_has_ec_pids)
        n_lenv = sum(1 for p in pids if "LENVATINIB" in pid_concom_partners.get(p, set()))
        n_cp_any = sum(1 for p in pids if bool(pid_concom_partners.get(p, set()) & {"CARBOPLATIN", "PACLITAXEL"}))
        n_cp_both = sum(1 for p in pids if {"CARBOPLATIN", "PACLITAXEL"} <= pid_concom_partners.get(p, set()))
        cohort_confounding_profile[cname] = {
            "n_total": len(pids),
            "n_crc_any": n_crc,
            "pct_crc_any": float(rhu_str(Decimal(100 * n_crc) / Decimal(n), 1)),
            "n_crc_only_excl_ec": n_crc_excl_ec,
            "pct_crc_only_excl_ec": float(rhu_str(Decimal(100 * n_crc_excl_ec) / Decimal(n), 1)),
            "n_endometrial_any": n_ec,
            "pct_endometrial_any": float(rhu_str(Decimal(100 * n_ec) / Decimal(n), 1)),
            "n_concom_lenvatinib": n_lenv,
            "pct_concom_lenvatinib": float(rhu_str(Decimal(100 * n_lenv) / Decimal(n), 1)),
            "n_concom_carbo_or_pacli": n_cp_any,
            "pct_concom_carbo_or_pacli": float(rhu_str(Decimal(100 * n_cp_any) / Decimal(n), 1)),
            "n_concom_carbo_and_pacli": n_cp_both,
            "pct_concom_carbo_and_pacli": float(rhu_str(Decimal(100 * n_cp_both) / Decimal(n), 1)),
        }

    print("  CRC/Endometrial/MSI-H mutually exclusive cohorts (all roles):", {k: len(v) for k, v in sorted(cohorts_crc_all.items())})
    print("  Tumor-matched CRC_Only cohorts (all roles):", {k: len(v) for k, v in sorted(cohorts_crc_only.items())})
    print("  No_Lenvatinib_No_CarboPacli sensitivity cohorts:", {k: len(v) for k, v in sorted(cohorts_no_lenv_cp.items())})
    print("  CRC/Endometrial/MSI-H mutually exclusive cohorts (PS/SS only):", {k: len(v) for k, v in sorted(cohorts_crc_psss.items())})

    # Contrast battery (including tumor-matched CRC_Only & No_Lenvatinib_No_CarboPacli sensitivity strata)
    CONTRAST_SPECS = [
        ("CRC_Only", cohorts_crc_only, "DUAL_NIVO_IPI", "MONO_PD1_ALL"),
        ("CRC_EC_MSIH_AllRoles", cohorts_crc_all, "DUAL_NIVO_IPI", "MONO_PD1_ALL"),
        ("CRC_EC_MSIH_AllRoles", cohorts_crc_all, "DUAL_NIVO_IPI", "MONO_PEMBRO"),
        ("CRC_EC_MSIH_AllRoles", cohorts_crc_all, "DUAL_NIVO_IPI", "MONO_NIVO"),
        ("CRC_EC_MSIH_AllRoles", cohorts_crc_all, "MONO_DOSTAR", "MONO_PEMBRO"),
        ("No_Lenvatinib_No_CarboPacli", cohorts_no_lenv_cp, "DUAL_NIVO_IPI", "MONO_PD1_ALL"),
        ("CRC_EC_MSIH_PS_SS_Sensitivity", cohorts_crc_psss, "DUAL_NIVO_IPI", "MONO_PD1_ALL"),
        ("All_Indications_Sensitivity", cohorts_any_all, "DUAL_NIVO_IPI", "MONO_PD1_ALL"),
    ]

    result_rows: list[dict[str, Any]] = []
    raw_p_decimals: list[Decimal] = []

    for stratum_name, cmap, exp_name, cmp_name in CONTRAST_SPECS:
        exp_pids = cmap[exp_name]
        cmp_pids = cmap[cmp_name]
        assert len(exp_pids & cmp_pids) == 0, f"Cohort overlap detected in {stratum_name}: {exp_name} vs {cmp_name}"
        n_exp = len(exp_pids)
        n_cmp = len(cmp_pids)

        for ae_name in AE_COMPOSITES:
            a = sum(1 for pid in exp_pids if ae_name in pid_ae_flags.get(pid, set()))
            b = n_exp - a
            c = sum(1 for pid in cmp_pids if ae_name in pid_ae_flags.get(pid, set()))
            d = n_cmp - c
            ror, ci_lo, ci_hi, haldane = ror_woolf_ci95(a, b, c, d)
            p_dec, p_flt, p_str = exact_fisher_two_sided_decimal(a, b, c, d)
            raw_p_decimals.append(p_dec)
            result_rows.append({
                "stratum": stratum_name,
                "exposed_cohort": exp_name,
                "comparator_cohort": cmp_name,
                "ae_composite": ae_name,
                "a_exp_event": a,
                "b_exp_nonevent": b,
                "n_exp_total": n_exp,
                "exp_pct": rhu_str(Decimal(100 * a) / Decimal(max(1, n_exp)), 2),
                "c_cmp_event": c,
                "d_cmp_nonevent": d,
                "n_cmp_total": n_cmp,
                "cmp_pct": rhu_str(Decimal(100 * c) / Decimal(max(1, n_cmp)), 2),
                "ror": round(ror, 6),
                "ci95_lo": round(ci_lo, 6),
                "ci95_hi": round(ci_hi, 6),
                "ror_2dp": rhu_str(ror, 2),
                "ci95_lo_2dp": rhu_str(ci_lo, 2),
                "ci95_hi_2dp": rhu_str(ci_hi, 2),
                "haldane_applied_ror_only": haldane,
                "fisher_p_exact": f"{p_dec:.10e}",
                "fisher_p_str": p_str,
                "bh_q_exact": "",
                "bh_q_str": "",
            })

    # Benjamini-Hochberg FDR q-values computed strictly from full-precision 80-digit Decimal p-values within each 7-AE contrast family
    for start in range(0, len(result_rows), len(AE_COMPOSITES)):
        block_p = raw_p_decimals[start : start + len(AE_COMPOSITES)]
        block_q = benjamini_hochberg(block_p)
        for offset, qv in enumerate(block_q):
            result_rows[start + offset]["bh_q_exact"] = f"{qv:.10e}"
            result_rows[start + offset]["bh_q_str"] = f"{qv:.3e}"

    with (BASE_DIR / "faers_msih_results.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(result_rows[0].keys()))
        w.writeheader()
        w.writerows(result_rows)

    label_rows = run_dailymed_label_audit()
    with (BASE_DIR / "faers_msih_label_audit.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(label_rows[0].keys()))
        w.writeheader()
        w.writerows(label_rows)

    audit_payload = {
        "data_source": "Official U.S. FDA CDER FAERS Quarterly ASCII Data Extracts (fis.fda.gov) + Official NIH/FDA DailyMed SPL XML v2",
        "quarters_included": TARGET_QUARTERS,
        "quarter_urls": {q: url_map[q] for q in TARGET_QUARTERS},
        "raw_demo_records_total": raw_demo_rows,
        "per_quarter_raw_demo_counts": per_quarter_demo_counts,
        "deduplicated_unique_caseids_total": total_dedup_cases,
        "duplicate_records_removed": raw_demo_rows - total_dedup_cases,
        "ici_deduplicated_cases_all_indications": len(all_ici_pids),
        "ici_deduplicated_cases_crc_ec_msih_stratum": len(msih_crc_ec_pids),
        "ici_deduplicated_cases_crc_only_stratum": len(crc_only_pids),
        "ici_deduplicated_cases_no_lenv_cp_stratum": len(no_lenv_cp_pids),
        "cohort_counts_crc_only_all_roles": {k: len(v) for k, v in sorted(cohorts_crc_only.items())},
        "cohort_counts_crc_ec_msih_all_roles": {k: len(v) for k, v in sorted(cohorts_crc_all.items())},
        "cohort_counts_no_lenv_cp_all_roles": {k: len(v) for k, v in sorted(cohorts_no_lenv_cp.items())},
        "cohort_counts_crc_ec_msih_ps_ss": {k: len(v) for k, v in sorted(cohorts_crc_psss.items())},
        "cohort_counts_all_indications": {k: len(v) for k, v in sorted(cohorts_any_all.items())},
        "cohort_tumor_and_concomitant_partner_profile_crc_ec_msih": cohort_confounding_profile,
        "exact_crc_ec_msih_indication_pt_subcounts": dict(msih_indication_pt_counts.most_common()),
        "ae_meddra_pt_composites": {k: sorted(v) for k, v in AE_COMPOSITES.items()},
        "methodological_caveats": (
            "Spontaneous pharmacovigilance disproportionality (ROR) measures relative reporting odds across deduplicated FAERS cases, "
            "NOT true clinical incidence, absolute risk, or causal effect size; subject to stimulated reporting, Weber effect, "
            "indication channeling, and absence of unexposed denominator populations. Indications are matched at the patient-case level "
            "(ignoring indi_drug_seq). Single-agent anti-PD-1 cohorts (MONO_PEMBRO, MONO_NIVO, MONO_DOSTAR, MONO_PD1_ALL) exclude CTLA-4 "
            "but allow non-ICI combination partners (e.g., lenvatinib in KEYNOTE-775 pMMR endometrial cancer and carboplatin/paclitaxel in RUBY), "
            "directly motivating the tumor-matched CRC_Only and No_Lenvatinib_No_CarboPacli sensitivity strata. Composite AE labels include "
            "both immune-qualified and general organ-specific MedDRA Preferred Terms (e.g., Colitis, Hepatitis, Hypothyroidism, Pneumonitis, Myocarditis)."
        ),
    }
    (BASE_DIR / "faers_msih_audit.json").write_text(json.dumps(audit_payload, indent=2), encoding="utf-8")

    for st_label in ("CRC_Only", "CRC_EC_MSIH_AllRoles", "No_Lenvatinib_No_CarboPacli"):
        print(f"\n=== {st_label}: DUAL_NIVO_IPI vs MONO_PD1_ALL ===")
        for r in result_rows:
            if r["stratum"] == st_label and r["exposed_cohort"] == "DUAL_NIVO_IPI" and r["comparator_cohort"] == "MONO_PD1_ALL":
                print(
                    f"  {r['ae_composite']:28s}: {r['a_exp_event']:4d}/{r['n_exp_total']} ({r['exp_pct']:>5s}%) vs "
                    f"{r['c_cmp_event']:4d}/{r['n_cmp_total']} ({r['cmp_pct']:>5s}%) | "
                    f"ROR={r['ror_2dp']} ({r['ci95_lo_2dp']}-{r['ci95_hi_2dp']}) [exact={r['ror']:.6f}] | p={r['fisher_p_str']} q={r['bh_q_str']}"
                )
    print("[DONE] Wrote faers_msih_results.csv, faers_msih_label_audit.csv, faers_msih_audit.json")


if __name__ == "__main__":
    main()
