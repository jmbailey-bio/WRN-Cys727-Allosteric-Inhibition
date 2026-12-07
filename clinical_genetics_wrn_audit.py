#!/usr/bin/env python3
"""Live ClinicalTrials.gov v2 WRN Helicase Inhibitor Pipeline Audit (Strict Intervention
Verification, False-Positive Exclusion Log, NCT Deduplication, Enrollment-Type Stratification)
and Live Open Targets Platform v4 Genetic Constraint Audit across All 5 Human RecQ Helicases
(WRN, BLM, RECQL4, RECQL5, RECQL) + Mismatch Repair Controls (MLH1, MSH2).

100% portable: zero hardcoded local user paths; remote responses cached under .cache/.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import time
from collections import Counter
from pathlib import Path
from typing import Any

import requests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "clinical_genetics"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "jmbailey-bio-open-science/1.0"})

CT_QUERIES = [
    "HRO761",
    "RO7589831",
    "VVD-133214",
    "VVD-214",
    "MOMA-341",
    "GSK4418959",
    "IDE275",
    "NDI-219216",
    "EIK1005",
    '"WRN helicase"',
    '"Werner helicase"',
    '"WRN inhibitor"',
    '"Werner syndrome" AND helicase',
]

# Known clinical WRN helicase inhibitor patterns for strict intervention verification
AGENT_PATTERNS: list[tuple[str, str, re.Pattern[str]]] = [
    ("RO7589831 (VVD-133214 / VVD-214)", "Covalent_Allosteric_Cys727", re.compile(r"\b(RO7589831|VVD[\-\s]?133214|VVD[\-\s]?214)\b", re.I)),
    ("HRO761", "NonCovalent_Allosteric", re.compile(r"\bHRO[\-\s]?761\b", re.I)),
    ("MOMA-341", "Covalent_Allosteric_Cys727", re.compile(r"\bMOMA[\-\s]?341\b", re.I)),
    ("GSK4418959 (IDE275)", "Clinical_WRN_Inhibitor", re.compile(r"\b(GSK[\-\s]?4418959|IDE[\-\s]?275)\b", re.I)),
    ("DES-1357", "Clinical_WRN_Inhibitor", re.compile(r"\bDES[\-\s]?1357\b", re.I)),
    ("BGB-58067 / Investigational WRN Inhibitor", "Clinical_WRN_Inhibitor", re.compile(r"\b(WRN[\-\s]?(helicase|inhibitor)|Werner[\-\s]+(syndrome\s+)?helicase\s+inhibitor|BG[\-\s]?58067|BGB[\-\s]?58067|HB00\d+|NKT\d+|TY[\-\s]?\d+|ISM\d+|STX[\-\s]?\d+|ATG[\-\s]?\d+|HLX\d+|SC[\-\s]?\d+)\b", re.I)),
]

GENES_OT = [
    ("WRN", "ENSG00000165392", "RecQ_Helicase_Target", "Werner syndrome (AR progeroid / cancer predisposition)"),
    ("BLM", "ENSG00000197299", "RecQ_Paralog", "Bloom syndrome (AR genome instability / cancer predisposition)"),
    ("RECQL4", "ENSG00000160957", "RecQ_Paralog", "Rothmund-Thomson / RAPADILINO / Baller-Gerold (AR)"),
    ("RECQL5", "ENSG00000108469", "RecQ_Paralog", "No established monogenic Mendelian syndrome"),
    ("RECQL", "ENSG00000004700", "RecQ_Paralog", "RECON syndrome (AR; rare)"),
    ("MLH1", "ENSG00000076242", "MMR_Control", "Lynch syndrome (AD) / CMMRD (AR)"),
    ("MSH2", "ENSG00000095002", "MMR_Control", "Lynch syndrome (AD) / CMMRD (AR)"),
]


def fetch_ctgov_query(term: str) -> list[dict[str, Any]]:
    key = hashlib.sha256(f"ctgov_v2:{term}".encode("utf-8")).hexdigest()[:20]
    cf = CACHE_DIR / f"ctgov_{key}.json"
    if cf.exists():
        return json.loads(cf.read_text(encoding="utf-8"))
    studies: list[dict[str, Any]] = []
    page_token = None
    while True:
        time.sleep(0.25)
        params: dict[str, Any] = {"query.term": term, "pageSize": 100}
        if page_token:
            params["pageToken"] = page_token
        r = SESSION.get("https://clinicaltrials.gov/api/v2/studies", params=params, timeout=45)
        r.raise_for_status()
        payload = r.json()
        studies.extend(payload.get("studies", []))
        page_token = payload.get("nextPageToken")
        if not page_token or len(studies) >= 500:
            break
    cf.write_text(json.dumps(studies), encoding="utf-8")
    return studies


def verify_wrn_intervention(study: dict[str, Any]) -> tuple[bool, str, str, str]:
    """Strictly verify whether a trial evaluates a therapeutic WRN helicase inhibitor."""
    ps = study.get("protocolSection", {})
    idm = ps.get("identificationModule", {})
    title = f"{idm.get('briefTitle', '')} {idm.get('officialTitle', '')}"
    arms = ps.get("armsInterventionsModule", {})
    interventions = arms.get("interventions", [])
    int_texts = []
    for iv in interventions:
        parts = [iv.get("name", ""), iv.get("description", ""), " ".join(iv.get("otherNames", []))]
        int_texts.append(" ".join(p for p in parts if p))
    int_blob = " | ".join(int_texts)
    full_blob = f"{int_blob} || {title}"

    # First check explicit known clinical WRN agents in interventions or title
    for canon, mod_cls, pat in AGENT_PATTERNS[:5]:
        if pat.search(int_blob) or pat.search(title):
            return True, canon, mod_cls, "Matched canonical WRN inhibitor identifier in interventions/title"

    # Check if an intervention explicitly describes itself as a WRN / Werner helicase inhibitor
    wrn_iv_re = re.compile(r"(WRN|Werner).{0,35}(helicase\s+inhibitor|inhibitor)|inhibitor\s+of\s+(WRN|Werner)", re.I)
    if wrn_iv_re.search(int_blob) or wrn_iv_re.search(title):
        # Extract primary drug intervention name
        drug_names = [iv.get("name", "") for iv in interventions if str(iv.get("type", "")).upper() == "DRUG"]
        # Filter out standard ICI/chemo partners to isolate the novel WRN agent name
        std_partners = {"pembrolizumab", "nivolumab", "ipilimumab", "atezolizumab", "dostarlimab", "irinotecan", "cetuximab", "bevacizumab", "fluorouracil", "oxaliplatin", "capecitabine", "leucovorin", "trifluridine", "tipiracil", "midazolam", "rabeprazole", "itraconazole", "rifampin", "famotidine", "omeprazole", "digoxin", "rosuvastatin", "metformin"}
        novel = [d for d in drug_names if not any(sp in d.lower() for sp in std_partners)]
        agent_label = novel[0] if novel else (drug_names[0] if drug_names else "Investigational WRN Inhibitor")
        return True, agent_label, "Clinical_WRN_Inhibitor", f"Explicit WRN helicase inhibitor intervention verified ({agent_label})"

    return False, "", "", f"Excluded: no therapeutic WRN helicase inhibitor verified in interventions ({', '.join(iv.get('name','') for iv in interventions[:4])})"


def run_ctgov_audit() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    raw_by_nct: dict[str, tuple[dict[str, Any], list[str]]] = {}
    raw_hits_total = 0
    for q in CT_QUERIES:
        studies = fetch_ctgov_query(q)
        raw_hits_total += len(studies)
        for st in studies:
            nct = st.get("protocolSection", {}).get("identificationModule", {}).get("nctId", "")
            if not nct:
                continue
            if nct not in raw_by_nct:
                raw_by_nct[nct] = (st, [q])
            else:
                raw_by_nct[nct][1].append(q)

    verified_rows: list[dict[str, Any]] = []
    excluded_log: list[dict[str, str]] = []

    for nct, (st, matched_qs) in sorted(raw_by_nct.items()):
        ok, agent, mod_cls, reason = verify_wrn_intervention(st)
        ps = st.get("protocolSection", {})
        idm = ps.get("identificationModule", {})
        stm = ps.get("statusModule", {})
        des = ps.get("designModule", {})
        elig = ps.get("eligibilityModule", {})
        spon = ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {})
        conds = ps.get("conditionsModule", {}).get("conditions", [])
        ivs = [iv.get("name", "") for iv in ps.get("armsInterventionsModule", {}).get("interventions", [])]

        if not ok:
            excluded_log.append({
                "nct_id": nct,
                "matched_queries": "; ".join(matched_qs),
                "brief_title": idm.get("briefTitle", ""),
                "reason": reason,
            })
            continue

        enr_info = des.get("enrollmentInfo", {}) or {}
        enr_cnt = enr_info.get("count")
        enr_type = str(enr_info.get("type", "")).strip().upper() or "UNSPECIFIED"
        phases = des.get("phases", [])
        hv = elig.get("healthyVolunteers")
        hv_str = "TRUE" if hv is True else ("FALSE" if hv is False else "")

        ivs_low = "; ".join(ivs[:6]).lower()
        if any(k in ivs_low for k in ("pembrolizumab", "nivolumab", "ipilimumab", "atezolizumab", "dostarlimab", "pd-1", "pd-l1")):
            ici_class = "Explicit_PD1_ICI"
            ici_label = "Yes (Pembrolizumab)" if "pembrolizumab" in ivs_low else "Yes (PD-1 inhibitor)"
        elif "immunotherapy" in ivs_low:
            ici_class = "Generic_Immunotherapy"
            ici_label = 'Generic "Immunotherapy"'
        else:
            ici_class = "None_Monotherapy"
            ici_label = "No"

        verified_rows.append({
            "nct_id": nct,
            "agent_canonical": agent,
            "modality_class": mod_cls,
            "sponsor": spon.get("name", ""),
            "phases": "; ".join(phases) if phases else "NA",
            "overall_status": stm.get("overallStatus", ""),
            "study_type": des.get("studyType", ""),
            "healthy_volunteers": hv_str,
            "enrollment_count": int(enr_cnt) if enr_cnt is not None else "",
            "enrollment_type": enr_type,
            "ici_partner_class": ici_class,
            "ici_partner_label": ici_label,
            "start_date": (stm.get("startDateStruct") or {}).get("date", ""),
            "primary_completion_date": (stm.get("primaryCompletionDateStruct") or {}).get("date", ""),
            "conditions": "; ".join(conds[:5]),
            "interventions": "; ".join(ivs[:6]),
            "matched_queries": "; ".join(matched_qs),
            "brief_title": idm.get("briefTitle", ""),
        })

    # Separate sums by enrollment_type
    enr_actual = sum(int(r["enrollment_count"]) for r in verified_rows if r["enrollment_count"] != "" and r["enrollment_type"] == "ACTUAL")
    enr_estimated = sum(int(r["enrollment_count"]) for r in verified_rows if r["enrollment_count"] != "" and r["enrollment_type"] == "ESTIMATED")
    enr_unspec = sum(int(r["enrollment_count"]) for r in verified_rows if r["enrollment_count"] != "" and r["enrollment_type"] not in ("ACTUAL", "ESTIMATED"))

    summary = {
        "queries_executed": CT_QUERIES,
        "raw_query_hits_total": raw_hits_total,
        "unique_nct_candidates_before_verification": len(raw_by_nct),
        "verified_unique_wrn_trials": len(verified_rows),
        "excluded_false_positives_count": len(excluded_log),
        "excluded_false_positives_log": excluded_log,
        "by_agent": dict(Counter(r["agent_canonical"] for r in verified_rows)),
        "by_status": dict(Counter(r["overall_status"] for r in verified_rows)),
        "by_phase": dict(Counter(r["phases"] for r in verified_rows)),
        "by_study_type": dict(Counter(r["study_type"] for r in verified_rows)),
        "by_ici_partner_class": dict(Counter(r["ici_partner_class"] for r in verified_rows)),
        "healthy_volunteer_trials_count": sum(1 for r in verified_rows if r["healthy_volunteers"] == "TRUE"),
        "enrollment_sums_by_type": {
            "ACTUAL": enr_actual,
            "ESTIMATED": enr_estimated,
            "UNSPECIFIED_ENROLLMENT_TYPE": enr_unspec,
            "COMBINED_REPORTED_TOTAL": enr_actual + enr_estimated + enr_unspec,
        },
        "enrollment_by_agent": {
            ag: {
                "n_trials": sum(1 for r in verified_rows if r["agent_canonical"] == ag),
                "ACTUAL": sum(int(r["enrollment_count"]) for r in verified_rows if r["agent_canonical"] == ag and r["enrollment_count"] != "" and r["enrollment_type"] == "ACTUAL"),
                "ESTIMATED": sum(int(r["enrollment_count"]) for r in verified_rows if r["agent_canonical"] == ag and r["enrollment_count"] != "" and r["enrollment_type"] == "ESTIMATED"),
                "UNSPECIFIED": sum(int(r["enrollment_count"]) for r in verified_rows if r["agent_canonical"] == ag and r["enrollment_count"] != "" and r["enrollment_type"] not in ("ACTUAL", "ESTIMATED")),
            }
            for ag in sorted({r["agent_canonical"] for r in verified_rows})
        },
    }
    return verified_rows, summary


def fetch_opentargets_gene(ensg: str) -> dict[str, Any]:
    cf = CACHE_DIR / f"ot_{ensg}.json"
    if cf.exists():
        return json.loads(cf.read_text(encoding="utf-8"))
    query = """
    query TargetAudit($ensemblId: String!) {
      target(ensemblId: $ensemblId) {
        id
        approvedSymbol
        approvedName
        biotype
        geneticConstraint {
          constraintType
          exp
          obs
          oe
          oeLower
          oeUpper
          score
          upperBin
          upperBin6
          upperRank
        }
        tractability {
          label
          modality
          value
        }
        safetyLiabilities {
          event
          eventId
          datasource
          effects {
            direction
            dosing
          }
        }
        drugAndClinicalCandidates {
          count
          rows {
            drug { id name maximumClinicalStage }
            maxClinicalStage
          }
        }
        associatedDiseases(page: { index: 0, size: 10 }) {
          count
          rows {
            score
            disease { id name }
          }
        }
      }
    }
    """
    time.sleep(0.2)
    r = SESSION.post(
        "https://api.platform.opentargets.org/api/v4/graphql",
        json={"query": query, "variables": {"ensemblId": ensg}},
        timeout=45,
    )
    r.raise_for_status()
    data = r.json()
    if "errors" in data:
        raise RuntimeError(f"Open Targets GraphQL error for {ensg}: {data['errors']}")
    cf.write_text(json.dumps(data), encoding="utf-8")
    return data


def run_opentargets_audit() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    rows = []
    full_summary: dict[str, Any] = {
        "source": "Open Targets Platform v4 GraphQL (live)",
        "lof_score_field_note": (
            "The Open Targets Platform v4 geneticConstraint(constraintType='lof').score field reports "
            "gnomAD's loss-of-function intolerance score (pLI proxy / constraint score)."
        ),
        "recessive_constraint_interpretation_note": (
            "gnomAD LOEUF and pLI quantify heterozygous loss-of-function selection against single-copy carriers. "
            "Autosomal-recessive DNA-repair syndromes (Werner/WRN, Bloom/BLM, Rothmund-Thomson/RECQL4) therefore "
            "typically display moderate-to-high heterozygous LOEUF despite severe biallelic progeroid and genome-instability phenotypes; "
            "conversely, autosomal-dominant Lynch syndrome genes (MLH1, MSH2) exhibit stronger heterozygous LOF depletion."
        ),
        "genes": {},
    }

    for sym, ensg, role, syndrome_note in GENES_OT:
        payload = fetch_opentargets_gene(ensg)
        t = payload.get("data", {}).get("target") or {}
        gc_map = {g["constraintType"]: g for g in (t.get("geneticConstraint") or [])}
        lof = gc_map.get("lof", {})
        mis = gc_map.get("mis", {})
        syn = gc_map.get("syn", {})

        def _fmt(v: Any, nd: int = 3) -> Any:
            if v is None:
                return ""
            if isinstance(v, float):
                return round(v, nd)
            return v

        sm_tract = [x["label"] for x in (t.get("tractability") or []) if x.get("modality") == "SM" and x.get("value") is True]
        safety = t.get("safetyLiabilities") or []
        kd = t.get("drugAndClinicalCandidates") or {}
        ad = t.get("associatedDiseases") or {}
        top_dis = [(r["disease"]["name"], round(float(r["score"]), 3)) for r in (ad.get("rows") or [])[:5]]

        row = {
            "gene_symbol": t.get("approvedSymbol", sym),
            "ensembl_id": ensg,
            "gene_role": role,
            "mendelian_syndrome": syndrome_note,
            "lof_oe": _fmt(lof.get("oe"), 3),
            "lof_oe_lower": _fmt(lof.get("oeLower"), 3),
            "lof_oe_upper_LOEUF": _fmt(lof.get("oeUpper"), 3),
            "lof_pLI": f"{lof['score']:.3e}" if isinstance(lof.get("score"), (int, float)) else "",
            "lof_obs": lof.get("obs") if lof.get("obs") is not None else "",
            "lof_exp": _fmt(lof.get("exp"), 1),
            "mis_oe": _fmt(mis.get("oe"), 3),
            "mis_z_score": _fmt(mis.get("score"), 3),
            "syn_z_score": _fmt(syn.get("score"), 3),
            "sm_tractability_flags": "; ".join(sm_tract),
            "safety_liabilities_count": len(safety),
            "known_drugs_count": kd.get("count", 0) if kd.get("count") is not None else "",
            "associated_diseases_count": ad.get("count", 0) if ad.get("count") is not None else "",
            "top_associated_disease": f"{top_dis[0][0]} ({top_dis[0][1]})" if top_dis else "",
        }
        rows.append(row)
        full_summary["genes"][sym] = {
            "ensembl_id": ensg,
            "approved_name": t.get("approvedName", ""),
            "genetic_constraint": gc_map,
            "sm_tractability_positive": sm_tract,
            "safety_liabilities": safety,
            "known_drugs_count": kd.get("count", 0),
            "known_drugs_sample": (kd.get("rows") or [])[:10],
            "top_associated_diseases": top_dis,
        }
    return rows, full_summary


def main() -> None:
    print("[1/2] Querying ClinicalTrials.gov v2 API for WRN helicase inhibitors...")
    ct_rows, ct_summary = run_ctgov_audit()
    with (BASE_DIR / "wrn_clinical_trials.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(ct_rows[0].keys()) if ct_rows else ["nct_id"])
        w.writeheader()
        w.writerows(ct_rows)
    (BASE_DIR / "wrn_clinical_trials_summary.json").write_text(json.dumps(ct_summary, indent=2), encoding="utf-8")
    print(
        f"  Verified {ct_summary['verified_unique_wrn_trials']} unique WRN trials "
        f"(excluded {ct_summary['excluded_false_positives_count']} false positives); "
        f"enrollment={ct_summary['enrollment_sums_by_type']}"
    )
    for r in ct_rows:
        print(f"    {r['nct_id']} | {r['agent_canonical']} | {r['phases']} | {r['overall_status']} | n={r['enrollment_count']} ({r['enrollment_type']}) | HV={r['healthy_volunteers']}")

    print("[2/2] Querying Open Targets Platform v4 GraphQL for 5 human RecQ helicases + MLH1/MSH2...")
    ot_rows, ot_summary = run_opentargets_audit()
    with (BASE_DIR / "wrn_opentargets_constraint.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(ot_rows[0].keys()))
        w.writeheader()
        w.writerows(ot_rows)
    (BASE_DIR / "wrn_opentargets_summary.json").write_text(json.dumps(ot_summary, indent=2), encoding="utf-8")
    for r in ot_rows:
        print(f"    {r['gene_symbol']:7s} ({r['ensembl_id']}): LOEUF={r['lof_oe_upper_LOEUF']} pLI={r['lof_pLI']} misZ={r['mis_z_score']} SM={r['sm_tractability_flags']} safety={r['safety_liabilities_count']} drugs={r['known_drugs_count']}")
    print("[DONE] Wrote wrn_clinical_trials.csv, wrn_clinical_trials_summary.json, wrn_opentargets_constraint.csv, wrn_opentargets_summary.json")


if __name__ == "__main__":
    main()
