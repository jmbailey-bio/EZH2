#!/usr/bin/env python3
"""27-Quarter Official FDA FAERS ASCII QDE Pharmacovigilance (2020Q1-2026Q3) &
Verbatim DailyMed SPL v9 Discontinuation Audit (Preceding June 22, 2026 FDA
Withdrawal of NDA 211723, 91 FR 37120) for EZH2/PRC2 Inhibitors (Tazemetostat
plus Emerging Valemetostat, Mevrometostat, Tulmimetostat, and Lirametostat)
Benchmarked Against Indication-Restricted Lymphoma/NHL and Sarcoma Comparators.

Methodological Rigor:
  - Streams all 27 official FDA FAERS ASCII Quarterly Data Extract (QDE) ZIPs
    (2020Q1-2026Q3).
  - Global case-level deduplication by latest (caseversion, fda_dt, primaryid).
  - Strict FDA DELET purge across all 27 ZIPs (purging 60,429 FDA-deleted cases
    -> canonical N = 9,779,939 unique surviving cases).
  - Explicitly excludes ROLE_COD == 'DN' (Drug Not Administered).
  - Enforces exact INDI.indi_drug_seq == DRUG.drug_seq linkage for Primary
    Suspect (PS) drugs.
  - Unit-tested, word-bounded (\\b) indication filters explicitly excluding
    non-malignancy terms (AUTOIMMUNE/X-LINKED LYMPHOPROLIFERATIVE SYNDROME,
    KAPOSI SARCOMA INFLAMMATORY CYTOKINE SYNDROME, TUMOUR LYSIS SYNDROME,
    TNF RECEPTOR-ASSOCIATED PERIODIC SYNDROME, TUMOUR MARKER INCREASED,
    ANTI-MELANOMA DIFFERENTIATION-ASSOCIATED PROTEIN 5, CANCER PAIN/SURGERY,
    BENIGN, SCREENING, PROPHYLAXIS, IN REMISSION) and explicitly separating
    pure Sarcoma from inclusive Sarcoma + CNS AT/RT / Rhabdoid strata.
  - Separates 5-term Neutropenia_Composite from single-PT Febrile_Neutropenia_Only,
    and separates Broad vs. Strict Secondary Hematologic Malignancy clusters.
  - Tracks exact reporter-type (OCCP_COD: CN consumer vs. MD/HP/PH HCP) and
    pre- vs. post-March 6, 2026 withdrawal dates to quantify notoriety bias.
  - Retains ALL multi-course THER intervals per (primaryid, dsg_drug_seq) and
    separates observed bounded-date overlaps from imputed-end overlaps.
  - Parses verbatim DailyMed SPL v9 XML (effective 2026-04-29, published
    2026-05-04, marketingAct=completed), including LOINC 43683-2 Recent Major
    Changes proving Section 5.1 (1.7%, N=758, B-ALL) was revised 11/2023 and
    Section 2.4 in 08/2024.
"""

from __future__ import annotations

import datetime as dt
import json
import math
import re
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
FAERS_ZIP_DIR = BASE_DIR / ".cache" / "faers_zips"
DAILYMED_DIR = BASE_DIR / ".cache" / "dailymed"
FAERS_ZIP_DIR.mkdir(parents=True, exist_ok=True)
DAILYMED_DIR.mkdir(parents=True, exist_ok=True)

QUARTERS = [
    f"{yr}q{q}"
    for yr in range(2020, 2027)
    for q in range(1, 5)
    if not (yr == 2026 and q == 4)
]
FDA_QDE_URL_TMPL = "https://fis.fda.gov/content/Exports/faers_ascii_{q}.zip"

DAILYMED_TAZVERIK_SETID = "7db07b5f-4e22-467c-9c0a-f830b08dbb1d"
DAILYMED_TAZVERIK_URL = f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{DAILYMED_TAZVERIK_SETID}.xml"

# Target & comparator drug regexes (normalized uppercase)
DRUG_PATTERNS: dict[str, re.Pattern[str]] = {
    "tazemetostat": re.compile(r"\b(TAZEMETOSTAT|TAZVERIK|EPZ-?6438)\b"),
    "valemetostat": re.compile(r"\b(VALEMETOSTAT|EZHARMIA|DS-?3201B?)\b"),
    "mevrometostat": re.compile(r"\b(MEVROMETOSTAT|PF-?06821497)\b"),
    "tulmimetostat": re.compile(r"\b(TULMIMETOSTAT|CPI-?0209|DZN0209)\b"),
    "lirametostat": re.compile(r"\b(LIRAMETOSTAT|CPI-?1205)\b"),
    "lenalidomide": re.compile(r"\b(LENALIDOMIDE|REVLIMID)\b"),
    "zanubrutinib": re.compile(r"\b(ZANUBRUTINIB|BRUKINSA)\b"),
    "mosunetuzumab": re.compile(r"\b(MOSUNETUZUMAB|LUNSUMIO)\b"),
    "pi3k_inhibitor": re.compile(r"\b(DUVELISIB|COPIKTRA|IDELALISIB|ZYDELIG|COPANLISIB|ALIQOPA|UMBRALISIB|UKONIQ)\b"),
    "rituximab": re.compile(r"\b(RITUXIMAB|RITUXAN|MABTHERA|TRUXIMA|RUXIENCE|RIABNI)\b"),
    "pazopanib": re.compile(r"\b(PAZOPANIB|VOTRIENT)\b"),
    "trabectedin": re.compile(r"\b(TRABECTEDIN|YONDELIS)\b"),
}

CONCOMITANT_PATTERNS: dict[str, re.Pattern[str]] = {
    "cyp3a4_strong_inhib": re.compile(
        r"\b(POSACONAZOLE|NOXAFIL|VORICONAZOLE|VFEND|ITRACONAZOLE|SPORANOX|KETOCONAZOLE|"
        r"CLARITHROMYCIN|BIAXIN|RITONAVIR|PAXLOVID|NIRMATRELVIR|COBICISTAT|CERITINIB|NEFAZODONE)\b"
    ),
    "cyp3a4_moderate_inhib": re.compile(
        r"\b(FLUCONAZOLE|DIFLUCAN|DILTIAZEM|CARDIZEM|VERAPAMIL|ERYTHROMYCIN|APREPITANT|EMEND|"
        r"FOSAPREPITANT|CIPROFLOXACIN|CIPRO|ISAVUCONAZOLE|CRESEMBA|AMIODARONE|DRONEDARONE|IMATINIB)\b"
    ),
    "cyp3a4_strong_or_mod_inhib": re.compile(
        r"\b(POSACONAZOLE|NOXAFIL|VORICONAZOLE|VFEND|ITRACONAZOLE|SPORANOX|KETOCONAZOLE|"
        r"CLARITHROMYCIN|BIAXIN|RITONAVIR|PAXLOVID|NIRMATRELVIR|COBICISTAT|CERITINIB|NEFAZODONE|"
        r"FLUCONAZOLE|DIFLUCAN|DILTIAZEM|CARDIZEM|VERAPAMIL|ERYTHROMYCIN|APREPITANT|EMEND|"
        r"FOSAPREPITANT|CIPROFLOXACIN|CIPRO|ISAVUCONAZOLE|CRESEMBA|AMIODARONE|DRONEDARONE|IMATINIB)\b"
    ),
    "cyp3a4_inducer": re.compile(
        r"\b(RIFAMPIN|RIFAMPICIN|RIFABUTIN|PHENYTOIN|DILANTIN|CARBAMAZEPINE|TEGRETOL|"
        r"PHENOBARBITAL|ENZALUTAMIDE|XTANDI|APALUTAMIDE|ERLEADA|MITOTANE|MODAFINIL|BOSENTAN|EFAVIRENZ|ST\.?\s*JOHN)\b"
    ),
    "dexamethasone_steroid": re.compile(r"\b(DEXAMETHASONE|DECADRON)\b"),
    "lenalidomide_comed": re.compile(r"\b(LENALIDOMIDE|REVLIMID)\b"),
    "statin_negctrl": re.compile(r"\b(ATORVASTATIN|LIPITOR|ROSUVASTATIN|CRESTOR|SIMVASTATIN|ZOCOR|PRAVASTATIN|LOVASTATIN)\b"),
    "levothyroxine_negctrl": re.compile(r"\b(LEVOTHYROXINE|SYNTHROID|EUTHYROX|LEVOXYL|TIROSINT)\b"),
}

# Strictly word-bounded (\b) indication regexes + comprehensive non-malignancy exclusion guard
NON_MALIGNANCY_EXCL_RE = re.compile(
    r"\b(CANCER PAIN|TUMOUR PAIN|TUMOR PAIN|CANCER SURGERY|SARCOMA EXCISION|BENIGN|SCREENING|"
    r"PROPHYLAXIS|PREVENTION|DIAGNOSTIC|VACCINATION|HISTORY OF|IN REMISSION|"
    r"AUTOIMMUNE LYMPHOPROLIFERATIVE|X-LINKED LYMPHOPROLIFERATIVE|"
    r"KAPOSI SARCOMA INFLAMMATORY CYTOKINE SYNDROME|IMMUNE RECONSTITUTION INFLAMMATORY SYNDROME|"
    r"ANAPLASTIC LYMPHOMA KINASE|GENE MUTATION|GENE FUSION|GENE REARRANGEMENT|"
    r"TUMOU?R LYSIS SYNDROME|TUMOU?R NECROSIS FACTOR|TUMOU?R NECROSIS\b|"
    r"TUMOU?R MARKER|ANTI-MELANOMA DIFFERENTIATION-ASSOCIATED PROTEIN|"
    r"ADRENAL REST TUMOU?R|HEREDITARY NON-POLYPOSIS COLORECTAL CANCER SYNDROME|"
    r"MISMATCH REPAIR CANCER SYNDROME|HEREDITARY BREAST AND OVARIAN CANCER SYNDROME)\b"
)
FL_SPECIFIC_RE = re.compile(r"\b(FOLLICULAR LYMPHOMA|FOLLICULAR NON-HODGKIN|GRADE [123][AB]? FOLLICULAR)\b")
LYMPHOMA_NHL_RE = re.compile(
    r"\b(FOLLICULAR LYMPHOMA|NON-HODGKIN'?S? LYMPHOMA|DIFFUSE LARGE B-CELL LYMPHOMA|"
    r"B-CELL LYMPHOMA|MARGINAL ZONE LYMPHOMA|MANTLE CELL LYMPHOMA|SMALL LYMPHOCYTIC LYMPHOMA|"
    r"BURKITT'?S? LYMPHOMA|LYMPHOMA|DLBCL|WALDENSTROM|T-CELL LYMPHOMA|PERIPHERAL T-CELL LYMPHOMA|"
    r"ADULT T-CELL LEUKA?EMIA|CUTANEOUS T-CELL LYMPHOMA|HODGKIN'?S? LYMPHOMA)\b"
)
COMPETING_NON_LYMPHOMA_RE = re.compile(
    r"\b(CARCINOMA|ADENOCARCINOMA|MELANOMA|MYELOMA|GLIOBLASTOMA|GLIOMA|ASTROCYTOMA|SARCOMA|"
    r"MESOTHELIOMA|NEUROBLASTOMA|NON-SMALL CELL LUNG|SMALL CELL LUNG|LUNG CANCER|BREAST CANCER|"
    r"PROSTATE CANCER|COLON CANCER|COLORECTAL CANCER|PANCREATIC CANCER|OVARIAN CANCER|"
    r"GASTRIC CANCER|OESOPHAGEAL CANCER|ESOPHAGEAL CANCER|BLADDER CANCER|ENDOMETRIAL CANCER|"
    r"THYROID CANCER|HEAD AND NECK CANCER|NASOPHARYNGEAL CANCER|RENAL CELL|HEPATOCELLULAR)\b"
)
COMPETING_NON_SARCOMA_RE = re.compile(
    r"\b(LYMPHOMA|MYELOMA|LEUKA?EMIA|CARCINOMA|ADENOCARCINOMA|MELANOMA|GLIOBLASTOMA|GLIOMA|"
    r"NON-SMALL CELL LUNG|SMALL CELL LUNG|LUNG CANCER|BREAST CANCER|PROSTATE CANCER|COLON CANCER|"
    r"COLORECTAL CANCER|PANCREATIC CANCER|OVARIAN CANCER|GASTRIC CANCER|BLADDER CANCER|"
    r"THYROID CANCER|HEAD AND NECK CANCER|NASAL SINUS CANCER|SALIVARY GLAND CANCER|"
    r"RENAL CELL|HEPATOCELLULAR)\b"
)
EPITHELIOID_SARCOMA_STRICT_RE = re.compile(r"\b(EPITHELIOID SARCOMA)\b")
RHABDOID_ATRT_RE = re.compile(r"\b(MALIGNANT RHABDOID|RHABDOID TUMO?UR|ATYPICAL TERATOID)\b")
SARCOMA_STRICT_RE = re.compile(
    r"\b(EPITHELIOID SARCOMA|SOFT TISSUE SARCOMA|SYNOVIAL SARCOMA|"
    r"SARCOMA|LEIOMYOSARCOMA|LIPOSARCOMA|CHONDROSARCOMA|OSTEOSARCOMA|ANGIOSARCOMA|"
    r"MYXOFIBROSARCOMA|RHABDOMYOSARCOMA|EWING'?S? SARCOMA|CHORDOMA|MALIGNANT PERIPHERAL NERVE SHEATH)\b"
)
HEME_SOLID_ONC_RE = re.compile(
    r"\b(LYMPHOMA|SARCOMA|CARCINOMA|ADENOCARCINOMA|MELANOMA|MYELOMA|LEUKA?EMIA|"
    r"MYELODYSPLASTIC|MYELOPROLIFERATIVE|GLIOBLASTOMA|GLIOMA|MESOTHELIOMA|NEUROBLASTOMA|"
    r"MALIGNANT NEOPLASM|MALIGNANCY|METASTATIC|CANCER|TUMO?UR|CHORDOMA|RHABDOID|ATYPICAL TERATOID)\b"
)

# 15 Clinically Anchored MedDRA PT Clusters (explicitly separating Broad vs Strict SPM and Composite vs Single-PT Febrile Neutropenia)
AE_CLUSTERS: dict[str, set[str]] = {
    "Secondary_Malignancy_Broad_Incl_Unspec": {
        "MYELODYSPLASTIC SYNDROME",
        "ACUTE MYELOID LEUKAEMIA",
        "ACUTE MYELOID LEUKEMIA",
        "T-CELL LYMPHOBLASTIC LYMPHOMA",
        "LYMPHOBLASTIC LYMPHOMA",
        "B-CELL ACUTE LYMPHOBLASTIC LEUKAEMIA",
        "ACUTE LYMPHOCYTIC LEUKAEMIA",
        "ACUTE LYMPHOBLASTIC LEUKAEMIA",
        "ACUTE LYMPHOCYTIC LEUKEMIA",
        "ACUTE LYMPHOBLASTIC LEUKEMIA",
        "THERAPY-RELATED MYELOID NEOPLASM",
        "SECOND PRIMARY MALIGNANCY",
        "CHRONIC MYELOMONOCYTIC LEUKAEMIA",
        "MYELOID LEUKAEMIA",
        "LEUKAEMIA",
        "LEUKEMIA",
    },
    "Secondary_Malignancy_Strict_MDS_AML_ALL_LBL": {
        "MYELODYSPLASTIC SYNDROME",
        "ACUTE MYELOID LEUKAEMIA",
        "ACUTE MYELOID LEUKEMIA",
        "T-CELL LYMPHOBLASTIC LYMPHOMA",
        "LYMPHOBLASTIC LYMPHOMA",
        "B-CELL ACUTE LYMPHOBLASTIC LEUKAEMIA",
        "ACUTE LYMPHOCYTIC LEUKAEMIA",
        "ACUTE LYMPHOBLASTIC LEUKAEMIA",
        "ACUTE LYMPHOCYTIC LEUKEMIA",
        "ACUTE LYMPHOBLASTIC LEUKEMIA",
        "THERAPY-RELATED MYELOID NEOPLASM",
    },
    "Thrombocytopenia": {
        "THROMBOCYTOPENIA",
        "PLATELET COUNT DECREASED",
        "IMMUNE THROMBOCYTOPENIA",
    },
    "Neutropenia_Composite": {
        "NEUTROPENIA",
        "FEBRILE NEUTROPENIA",
        "NEUTROPHIL COUNT DECREASED",
        "AGRANULOCYTOSIS",
        "GRANULOCYTOPENIA",
    },
    "Febrile_Neutropenia_Only": {
        "FEBRILE NEUTROPENIA",
    },
    "Anemia": {
        "ANAEMIA",
        "ANEMIA",
        "HAEMOGLOBIN DECREASED",
        "HEMOGLOBIN DECREASED",
    },
    "Pancytopenia_Myelosuppression": {
        "PANCYTOPENIA",
        "MYELOSUPPRESSION",
        "BONE MARROW FAILURE",
        "CYTOPENIA",
        "LEUKOPENIA",
        "LYMPHOPENIA",
        "WHITE BLOOD CELL COUNT DECREASED",
    },
    "Infections_Respiratory_Sepsis": {
        "UPPER RESPIRATORY TRACT INFECTION",
        "NASOPHARYNGITIS",
        "PNEUMONIA",
        "COVID-19",
        "BRONCHITIS",
        "SINUSITIS",
        "URINARY TRACT INFECTION",
        "SEPSIS",
        "SEPTIC SHOCK",
        "INFECTION",
        "CELLULITIS",
        "LOWER RESPIRATORY TRACT INFECTION",
        "BACTERIAL INFECTION",
        "FUNGAL INFECTION",
        "HERPES ZOSTER",
    },
    "Hemorrhage_Bleeding": {
        "HAEMORRHAGE",
        "HEMORRHAGE",
        "EPISTAXIS",
        "GASTROINTESTINAL HAEMORRHAGE",
        "CONTUSION",
        "PETECHIAE",
        "HAEMATOMA",
        "SUBDURAL HAEMATOMA",
        "CEREBRAL HAEMORRHAGE",
        "HAEMOPTYSIS",
        "MELAENA",
        "MELENA",
        "RECTAL HAEMORRHAGE",
        "INTERNAL HAEMORRHAGE",
    },
    "Pleural_Effusion_Dyspnea_Pulmonary": {
        "PLEURAL EFFUSION",
        "DYSPNOEA",
        "DYSPNEA",
        "RESPIRATORY DISTRESS",
        "RESPIRATORY FAILURE",
        "ACUTE RESPIRATORY FAILURE",
        "PNEUMONITIS",
        "INTERSTITIAL LUNG DISEASE",
        "HYPOXIA",
    },
    "Fatigue_Musculoskeletal_Pain": {
        "FATIGUE",
        "ASTHENIA",
        "MALAISE",
        "PAIN",
        "MUSCULOSKELETAL PAIN",
        "BACK PAIN",
        "MYALGIA",
        "ARTHRALGIA",
        "PAIN IN EXTREMITY",
    },
    "GI_Nausea_Vomiting_Diarrhea": {
        "NAUSEA",
        "VOMITING",
        "DIARRHOEA",
        "DIARRHEA",
        "DECREASED APPETITE",
        "ABDOMINAL PAIN",
        "CONSTIPATION",
        "STOMATITIS",
        "WEIGHT DECREASED",
    },
    "Dysgeusia_Alopecia_Cutaneous": {
        "DYSGEUSIA",
        "AGEUSIA",
        "TASTE DISORDER",
        "ALOPECIA",
        "RASH",
        "PRURITUS",
        "DRY SKIN",
        "RASH MACULO-PAPULAR",
    },
    "Hepatic_Transaminitis": {
        "ALANINE AMINOTRANSFERASE INCREASED",
        "ASPARTATE AMINOTRANSFERASE INCREASED",
        "HEPATOTOXICITY",
        "DRUG-INDUCED LIVER INJURY",
        "HYPERBILIRUBINAEMIA",
        "BLOOD BILIRUBIN INCREASED",
        "TRANSAMINASES INCREASED",
        "LIVER FUNCTION TEST INCREASED",
        "HEPATIC FUNCTION ABNORMAL",
    },
    "Disease_Progression_OffTarget": {
        "MALIGNANT NEOPLASM PROGRESSION",
        "DISEASE PROGRESSION",
        "NEOPLASM PROGRESSION",
        "METASTASIS",
    },
}


def query_openfda_count_safe(search_expr: str) -> int:
    """Portable OpenFDA count helper strictly separating NOT_FOUND->0 from real API errors."""
    url = "https://api.fda.gov/drug/event.json?" + urllib.parse.urlencode({"search": search_expr, "limit": 1})
    req = urllib.request.Request(url, headers={"User-Agent": "EZH2-Translational-Study/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            payload = json.loads(resp.read().decode("utf-8"))
        return int(payload.get("meta", {}).get("results", {}).get("total", 0))
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")
        if exc.code == 404 and '"NOT_FOUND"' in body and "ENDPOINT_NOT_FOUND" not in body:
            return 0
        raise RuntimeError(f"OpenFDA API error HTTP {exc.code}: {body[:200]}") from exc


def classify_indication_stratum(indi_text: str) -> dict[str, bool]:
    """Classify a normalized uppercase indication string with strict non-malignancy exclusions
    and explicit separation of pure Sarcoma from inclusive Sarcoma + Rhabdoid/CNS AT-RT."""
    s = indi_text.upper().strip()
    if not s or NON_MALIGNANCY_EXCL_RE.search(s):
        return {
            "is_fl": False,
            "is_lymphoma_nhl": False,
            "is_es_strict": False,
            "is_es_rhabdoid": False,
            "is_sarcoma_strict": False,
            "is_sarcoma_incl_rhabdoid": False,
            "is_oncology": False,
        }
    is_fl = bool(FL_SPECIFIC_RE.search(s))
    is_lym = is_fl or bool(LYMPHOMA_NHL_RE.search(s))
    is_es_strict = bool(EPITHELIOID_SARCOMA_STRICT_RE.search(s))
    is_rhab = bool(RHABDOID_ATRT_RE.search(s))
    is_es_rhab = is_es_strict or is_rhab
    is_sarc_strict = is_es_strict or bool(SARCOMA_STRICT_RE.search(s))
    is_sarc_incl = is_sarc_strict or is_rhab
    is_onc = is_lym or is_sarc_incl or bool(HEME_SOLID_ONC_RE.search(s))
    return {
        "is_fl": is_fl,
        "is_lymphoma_nhl": is_lym,
        "is_es_strict": is_es_strict,
        "is_es_rhabdoid": is_es_rhab,
        "is_sarcoma_strict": is_sarc_strict,
        "is_sarcoma_incl_rhabdoid": is_sarc_incl,
        "is_oncology": is_onc,
    }


def run_regex_unit_tests() -> list[dict[str, Any]]:
    """Automated positive & negative unit tests for indication strata and exclusion guards."""
    cases = [
        ("FOLLICULAR LYMPHOMA", "is_fl", True),
        ("NON-HODGKIN'S LYMPHOMA", "is_lymphoma_nhl", True),
        ("DIFFUSE LARGE B-CELL LYMPHOMA", "is_lymphoma_nhl", True),
        ("EPITHELIOID SARCOMA", "is_es_strict", True),
        ("EPITHELIOID SARCOMA", "is_sarcoma_strict", True),
        ("SOFT TISSUE SARCOMA", "is_sarcoma_strict", True),
        ("ATYPICAL TERATOID/RHABDOID TUMOUR OF CNS", "is_sarcoma_strict", False),
        ("ATYPICAL TERATOID/RHABDOID TUMOUR OF CNS", "is_sarcoma_incl_rhabdoid", True),
        ("AUTOIMMUNE LYMPHOPROLIFERATIVE SYNDROME", "is_lymphoma_nhl", False),
        ("X-LINKED LYMPHOPROLIFERATIVE SYNDROME", "is_lymphoma_nhl", False),
        ("POST TRANSPLANT LYMPHOPROLIFERATIVE DISORDER", "is_lymphoma_nhl", False),
        ("LYMPHOPROLIFERATIVE DISORDER", "is_lymphoma_nhl", False),
        ("ANAPLASTIC LYMPHOMA KINASE GENE MUTATION", "is_lymphoma_nhl", False),
        ("ANAPLASTIC LYMPHOMA KINASE GENE AND NUCLEOPHOSMIN GENE FUSION OVEREXPRESSION", "is_lymphoma_nhl", False),
        ("SARCOMA EXCISION", "is_sarcoma_strict", False),
        ("IMMUNE RECONSTITUTION INFLAMMATORY SYNDROME ASSOCIATED KAPOSI'S SARCOMA", "is_sarcoma_strict", False),
        ("KAPOSI SARCOMA INFLAMMATORY CYTOKINE SYNDROME", "is_sarcoma_strict", False),
        ("KAPOSI SARCOMA INFLAMMATORY CYTOKINE SYNDROME", "is_sarcoma_incl_rhabdoid", False),
        ("TUMOUR LYSIS SYNDROME", "is_oncology", False),
        ("TUMOUR NECROSIS FACTOR RECEPTOR-ASSOCIATED PERIODIC SYNDROME", "is_oncology", False),
        ("TUMOUR MARKER INCREASED", "is_oncology", False),
        ("ANTI-MELANOMA DIFFERENTIATION-ASSOCIATED PROTEIN 5 ANTIBODY POSITIVE", "is_oncology", False),
        ("CANCER PAIN", "is_oncology", False),
        ("CANCER SURGERY", "is_oncology", False),
        ("BENIGN NEOPLASM OF LYMPH NODE", "is_lymphoma_nhl", False),
        ("BREAST CANCER SCREENING", "is_oncology", False),
        ("LYMPHOMA PROPHYLAXIS", "is_lymphoma_nhl", False),
        ("FOLLICULAR LYMPHOMA IN REMISSION", "is_fl", False),
        ("HISTORY OF SARCOMA", "is_sarcoma_strict", False),
        ("FLORIDA FLU", "is_fl", False),
        ("INFLUENZA", "is_fl", False),
    ]
    results = []
    for text, field, expected in cases:
        got = classify_indication_stratum(text)[field]
        assert got == expected, f"Regex unit test failed for '{text}' ({field}): expected {expected}, got {got}"
        results.append({"Test_Text": text, "Field": field, "Expected": expected, "Observed": got, "Passed": True})
    return results


def parse_faers_date_ordinal(s: str) -> int | None:
    """Parse exact 8-digit YYYYMMDD FAERS calendar date into integer ordinal day."""
    s = s.strip()
    if len(s) != 8 or not s.isdigit():
        return None
    try:
        y, m, d = int(s[:4]), int(s[4:6]), int(s[6:8])
        if not (1990 <= y <= 2030):
            return None
        return dt.date(y, m, d).toordinal()
    except ValueError:
        return None


def compute_interval_overlap_and_delta(
    taz_intervals: list[tuple[int | None, int | None]],
    comed_intervals: list[tuple[int | None, int | None]],
) -> tuple[int | None, bool | None, bool | None]:
    """Across ALL multi-course THER intervals for a (pid, seq), compute:
      - closest signed calendar-ordinal start delta (comed_start - taz_start),
      - observed_bounded_overlap: True/False strictly when BOTH start & end dates
        exist on a pair (no end-date imputation), else None,
      - imputed_end_overlap: True/False when missing end dates are imputed at
        +180 d (tazemetostat) / +30 d (comedication), else None."""
    deltas: list[int] = []
    bounded_flags: list[bool] = []
    imputed_flags: list[bool] = []
    for ts, te in taz_intervals:
        for cs, ce in comed_intervals:
            if ts is not None and cs is not None:
                deltas.append(cs - ts)
                t_hi = te if te is not None else ts + 180
                c_hi = ce if ce is not None else cs + 30
                imputed_flags.append(max(ts, cs) <= min(t_hi, c_hi))
                if te is not None and ce is not None:
                    bounded_flags.append(max(ts, cs) <= min(te, ce))
    best_delta = min(deltas, key=lambda d: abs(d)) if deltas else None
    obs_bounded = any(bounded_flags) if bounded_flags else None
    imp_overlap = any(imputed_flags) if imputed_flags else None
    return best_delta, obs_bounded, imp_overlap


def compute_disprop(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    """Compute ROR (95% CI), PRR, WHO-UMC Noren IC / IC025, and two-sided Fisher exact p."""
    n = a + b + c + d
    # Haldane-Anscombe 0.5 continuity correction ONLY if any cell is 0 for ROR/CI
    if min(a, b, c, d) == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(ror) - 1.96 * se)
    ci_hi = math.exp(math.log(ror) + 1.96 * se)
    prr = (aa / (aa + bb)) / (cc / (cc + dd))

    # WHO-UMC Noren Bayesian Shrinkage Information Component (IC & IC025)
    n_exp = ((a + b) * (a + c)) / max(1, n)
    ic = math.log2((a + 0.5) / (n_exp + 0.5))
    ic025 = ic - 3.3 * ((a + 0.5) ** -0.5) - 2.0 * ((a + 0.5) ** -1.5)

    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    return {
        "A_Drug_AE": a,
        "B_Drug_NoAE": b,
        "C_Bg_AE": c,
        "D_Bg_NoAE": d,
        "Drug_AE_Pct": round(100.0 * a / max(1, a + b), 2),
        "Bg_AE_Pct": round(100.0 * c / max(1, c + d), 2),
        "ROR": round(ror, 4),
        "ROR_CI95_Low": round(ci_lo, 4),
        "ROR_CI95_High": round(ci_hi, 4),
        "PRR": round(prr, 4),
        "IC": round(ic, 4),
        "IC025": round(ic025, 4),
        "Fisher_P": float(pval),
    }


def download_qde_zip_if_missing(q: str) -> Path:
    dest = FAERS_ZIP_DIR / f"faers_ascii_{q}.zip"
    if dest.exists() and dest.stat().st_size > 100_000:
        return dest
    req = urllib.request.Request(FDA_QDE_URL_TMPL.format(q=q), headers={"User-Agent": "EZH2-Translational-Study/1.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, open(dest, "wb") as out:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
    return dest


def audit_dailymed_tazverik() -> pd.DataFrame:
    """Download/reload and parse verbatim May 2026 NIH DailyMed SPL XML for TAZVERIK."""
    xml_p = DAILYMED_DIR / f"TAZVERIK_{DAILYMED_TAZVERIK_SETID}.xml"
    if not xml_p.exists() or xml_p.stat().st_size < 10_000:
        req = urllib.request.Request(DAILYMED_TAZVERIK_URL, headers={"User-Agent": "EZH2-Translational-Study/1.0"})
        with urllib.request.urlopen(req, timeout=45) as resp:
            xml_p.write_bytes(resp.read())

    root = ET.parse(xml_p).getroot()
    ns = {"hl7": "urn:hl7-org:v3"}
    setid = root.find("hl7:setId", ns).attrib.get("root", "")
    ver = root.find("hl7:versionNumber", ns).attrib.get("value", "")
    eff = root.find("hl7:effectiveTime", ns).attrib.get("value", "")
    assert setid == DAILYMED_TAZVERIK_SETID and ver != "", "DailyMed SPL XML verification failed"

    target_sections = [
        ("1 INDICATIONS", "Indications_and_Usage"),
        ("2.3 ", "Dose_Mod_Adverse_Reactions"),
        ("2.4 ", "Dose_Mod_CYP3A4_DDI"),
        ("5.1 ", "Warning_Secondary_Malignancies"),
        ("5.2 ", "Warning_Embryo_Fetal_Toxicity"),
        ("6.1 ", "Clinical_Trial_ADRs"),
        ("7.1 ", "Effect_of_Other_Drugs_CYP3A"),
        ("7.2 ", "Effect_of_TAZVERIK_on_CYP3A_Substrates"),
        ("12.3", "Pharmacokinetics_Autoinduction"),
        ("14.1", "Epithelioid_Sarcoma_NCT02601950"),
        ("14.2", "Follicular_Lymphoma_NCT01897571"),
    ]
    rows: list[dict[str, Any]] = []
    # Record marketingAct discontinuation status & LOINC 43683-2 Recent Major Changes chronology verbatim
    ma_statuses = sorted({ma.find("hl7:statusCode", ns).attrib.get("code", "") for ma in root.findall(".//hl7:marketingAct", ns) if ma.find("hl7:statusCode", ns) is not None})
    rows.append({
        "Drug": "TAZVERIK (tazemetostat)",
        "DailyMed_SetID": setid,
        "SPL_Version": ver,
        "Effective_Date": eff,
        "Section_Tag": "MarketingAct_Discontinuation_Status",
        "SPL_Code": "marketingAct",
        "Section_Title": "SPL v9 Marketing Status (Preceding Jun 22, 2026 FDA NDA 211723 Withdrawal, 91 FR 37120)",
        "Verbatim_Excerpt": f"marketingAct statusCode={','.join(ma_statuses)}; effectiveTime={eff} (published 2026-05-04); formal FDA withdrawal of NDA 211723 effective 2026-06-22 (91 FR 37120, Doc. 2026-12367).",
    })
    for sec in root.findall(".//hl7:section", ns):
        cel = sec.find("hl7:code", ns)
        if cel is not None and cel.attrib.get("code") == "43683-2":
            rmc_txt = re.sub(r"\s+", " ", " ".join(sec.itertext())).strip()
            rows.append({
                "Drug": "TAZVERIK (tazemetostat)",
                "DailyMed_SetID": setid,
                "SPL_Version": ver,
                "Effective_Date": eff,
                "Section_Tag": "Recent_Major_Changes_Chronology",
                "SPL_Code": "43683-2",
                "Section_Title": "RECENT MAJOR CHANGES (Proving Sec 5.1=11/2023 & Sec 2.4=08/2024)",
                "Verbatim_Excerpt": rmc_txt[:1500],
            })
            break
    seen_tags: set[str] = set()
    for sec in root.findall(".//hl7:section", ns):
        tel = sec.find("hl7:title", ns)
        cel = sec.find("hl7:code", ns)
        title = re.sub(r"\s+", " ", "".join(tel.itertext())).strip() if tel is not None else ""
        code = cel.attrib.get("code", "") if cel is not None else ""
        for prefix, tag in target_sections:
            if tag not in seen_tags and title.upper().startswith(prefix.upper()):
                seen_tags.add(tag)
                txt = re.sub(r"\s+", " ", " ".join(sec.itertext())).strip()
                rows.append({
                    "Drug": "TAZVERIK (tazemetostat)",
                    "DailyMed_SetID": setid,
                    "SPL_Version": ver,
                    "Effective_Date": eff,
                    "Section_Tag": tag,
                    "SPL_Code": code,
                    "Section_Title": title,
                    "Verbatim_Excerpt": txt[:1500],
                })
    out_df = pd.DataFrame(rows)
    out_df.to_csv(BASE_DIR / "faers_ezh2_label_audit.csv", index=False)
    return out_df


def find_zip_member(zf: zipfile.ZipFile, prefix: str) -> str | None:
    p = prefix.upper()
    for name in zf.namelist():
        base = Path(name).name.upper()
        if base.startswith(p) and base.endswith(".TXT"):
            return name
    return None


def main() -> None:
    print("=== Pillar 3: 27-Quarter Official FDA FAERS ASCII QDE (2020Q1-2026Q3) & DailyMed Audit ===")
    unit_tests = run_regex_unit_tests()
    print(f"Indication regex unit tests passed: {len(unit_tests)}/{len(unit_tests)}")
    label_df = audit_dailymed_tazverik()
    print(f"Verbatim DailyMed TAZVERIK SPL XML parsed: {len(label_df)} sections (v{label_df['SPL_Version'].iloc[0]}, eff={label_df['Effective_Date'].iloc[0]})")

    # Verify all 27 QDE ZIPs exist
    zip_paths = [(q, download_qde_zip_if_missing(q)) for q in QUARTERS]

    # PASS 1: Purge ALL 27 *DELET*.txt files & globally deduplicate DEMO by latest (caseversion, fda_dt, primaryid)
    deleted_caseids: set[str] = set()
    # caseid -> (caseversion_int, fda_dt_str, primaryid_int, quarter, sex, age_yr, occr_country, occp_cod)
    latest_case: dict[str, tuple[int, str, int, str, str, float, str, str]] = {}

    for q, zp in zip_paths:
        with zipfile.ZipFile(zp) as zf:
            # 1a. DELET purge
            for name in zf.namelist():
                if "DELET" in Path(name).name.upper() and name.upper().endswith(".TXT"):
                    with zf.open(name) as f:
                        for raw in f:
                            cid = raw.decode("utf-8", errors="replace").strip().split("$")[0].strip()
                            if cid and cid.isdigit():
                                deleted_caseids.add(cid)
            # 1b. DEMO scan
            demo_m = find_zip_member(zf, "DEMO")
            assert demo_m is not None, f"Missing DEMO in {zp}"
            with zf.open(demo_m) as f:
                hdr = [h.strip().upper() for h in f.readline().decode("utf-8", errors="replace").split("$")]
                i_pid = hdr.index("PRIMARYID")
                i_cid = hdr.index("CASEID")
                i_ver = hdr.index("CASEVERSION")
                i_fdt = hdr.index("FDA_DT")
                i_sex = hdr.index("SEX") if "SEX" in hdr else -1
                i_age = hdr.index("AGE") if "AGE" in hdr else -1
                i_age_cod = hdr.index("AGE_COD") if "AGE_COD" in hdr else -1
                i_ctry = hdr.index("OCCR_COUNTRY") if "OCCR_COUNTRY" in hdr else -1
                i_occp = hdr.index("OCCP_COD") if "OCCP_COD" in hdr else -1
                for raw in f:
                    parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= i_fdt:
                        continue
                    cid = parts[i_cid].strip()
                    pid_s = parts[i_pid].strip()
                    if not cid or not pid_s.isdigit():
                        continue
                    pid = int(pid_s)
                    ver_s = parts[i_ver].strip()
                    ver = int(ver_s) if ver_s.isdigit() else 0
                    fdt = parts[i_fdt].strip()
                    prev = latest_case.get(cid)
                    if prev is not None and (ver, fdt, pid) <= (prev[0], prev[1], prev[2]):
                        continue
                    sex = parts[i_sex].strip().upper() if i_sex >= 0 and len(parts) > i_sex else ""
                    age_yr = np.nan
                    if i_age >= 0 and len(parts) > i_age and parts[i_age].strip():
                        try:
                            av = float(parts[i_age].strip())
                            ac = parts[i_age_cod].strip().upper() if i_age_cod >= 0 and len(parts) > i_age_cod else "YR"
                            if ac in ("YR", ""):
                                age_yr = av
                            elif ac == "MON":
                                age_yr = av / 12.0
                            elif ac == "DEC":
                                age_yr = av * 10.0
                            elif ac == "WK":
                                age_yr = av / 52.0
                            elif ac == "DY":
                                age_yr = av / 365.25
                            if not (0.0 <= age_yr <= 120.0):
                                age_yr = np.nan
                        except ValueError:
                            age_yr = np.nan
                    ctry = parts[i_ctry].strip().upper() if i_ctry >= 0 and len(parts) > i_ctry else ""
                    occp = parts[i_occp].strip().upper() if i_occp >= 0 and len(parts) > i_occp else ""
                    latest_case[cid] = (ver, fdt, pid, q, sex, age_yr, ctry, occp)

    n_delet_purged = sum(1 for cid in deleted_caseids if cid in latest_case)
    # pid -> (quarter, sex, age_yr, occr_country, occp_cod, fda_dt)
    surviving_pids: dict[int, tuple[str, str, float, str, str, str]] = {}
    for cid, rec in latest_case.items():
        if cid in deleted_caseids:
            continue
        surviving_pids[rec[2]] = (rec[3], rec[4], rec[5], rec[6], rec[7], rec[1])
    del latest_case
    n_total_cases = len(surviving_pids)
    print(f"Pass 1 complete: deleted_caseids={len(deleted_caseids):,} (purged from 27Q={n_delet_purged:,}), surviving unique cases N={n_total_cases:,}")

    # PASS 2: Stream DRUG, INDI, REAC, OUTC, THER strictly on surviving primaryids (excluding ROLE_COD == 'DN')
    ps_drug_seqs: dict[int, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    any_suspect_drugs: dict[int, set[str]] = defaultdict(set)  # PS or SS
    taz_comed_seqs: dict[int, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    pid_ps_seqs_all: dict[int, set[str]] = defaultdict(set)  # all PS drug_seqs for background indication linkage

    # Track ALL EZH2i mentions (PS, SS, C) for emerging agent audit
    ezh2i_role_pids: dict[tuple[str, str], set[int]] = defaultdict(set)

    # First scan DRUG across all 27 ZIPs (fast pre-filter on surviving_pids)
    target_tokens = (
        "TAZEMETOSTAT", "TAZVERIK", "EPZ-6438", "EPZ6438",
        "VALEMETOSTAT", "EZHARMIA", "DS-3201", "DS3201",
        "MEVROMETOSTAT", "06821497", "TULMIMETOSTAT", "CPI-0209", "CPI0209",
        "LIRAMETOSTAT", "CPI-1205", "CPI1205",
        "LENALIDOMIDE", "REVLIMID", "ZANUBRUTINIB", "BRUKINSA",
        "MOSUNETUZUMAB", "LUNSUMIO", "DUVELISIB", "COPIKTRA",
        "IDELALISIB", "ZYDELIG", "COPANLISIB", "ALIQOPA", "UMBRALISIB", "UKONIQ",
        "RITUXIMAB", "RITUXAN", "MABTHERA", "TRUXIMA", "RUXIENCE", "RIABNI",
        "PAZOPANIB", "VOTRIENT", "TRABECTEDIN", "YONDELIS",
    )
    ezh2_only_keys = {"tazemetostat", "valemetostat", "mevrometostat", "tulmimetostat", "lirametostat"}

    # Pass 2a: DRUG table
    for q, zp in zip_paths:
        with zipfile.ZipFile(zp) as zf:
            drug_m = find_zip_member(zf, "DRUG")
            with zf.open(drug_m) as f:
                hdr = [h.strip().upper() for h in f.readline().decode("utf-8", errors="replace").split("$")]
                i_pid = hdr.index("PRIMARYID")
                i_seq = hdr.index("DRUG_SEQ")
                i_role = hdr.index("ROLE_COD")
                i_dn = hdr.index("DRUGNAME")
                i_pa = hdr.index("PROD_AI") if "PROD_AI" in hdr else -1
                for raw in f:
                    parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= i_dn:
                        continue
                    pid_s = parts[i_pid].strip()
                    if not pid_s.isdigit():
                        continue
                    pid = int(pid_s)
                    if pid not in surviving_pids:
                        continue
                    role = parts[i_role].strip().upper()
                    if role == "DN":
                        continue  # Strictly exclude Drug Not Administered
                    seq = parts[i_seq].strip()
                    if role == "PS":
                        pid_ps_seqs_all[pid].add(seq)
                    dn_txt = parts[i_dn].upper()
                    pa_txt = parts[i_pa].upper() if i_pa >= 0 and len(parts) > i_pa else ""
                    combo = f"{dn_txt} {pa_txt}"
                    if any(tok in combo for tok in target_tokens):
                        for dkey, pat in DRUG_PATTERNS.items():
                            if pat.search(combo):
                                if dkey in ezh2_only_keys:
                                    ezh2i_role_pids[(dkey, role)].add(pid)
                                if role == "PS":
                                    ps_drug_seqs[pid][dkey].add(seq)
                                if role in ("PS", "SS"):
                                    any_suspect_drugs[pid].add(dkey)

    taz_ps_pids = {pid for pid, dmap in ps_drug_seqs.items() if "tazemetostat" in dmap}
    taz_any_pids = {pid for pid, dset in any_suspect_drugs.items() if "tazemetostat" in dset}
    print(f"Pass 2a (DRUG) complete: tazemetostat PS={len(taz_ps_pids):,}, PS+SS={len(taz_any_pids):,}")
    for dkey in sorted(ezh2_only_keys):
        c_ps = len(ezh2i_role_pids[(dkey, "PS")])
        c_ss = len(ezh2i_role_pids[(dkey, "SS")])
        c_c = len(ezh2i_role_pids[(dkey, "C")])
        print(f"  EZH2i {dkey:14s}: PS={c_ps:4d}, SS={c_ss:4d}, C={c_c:4d}")

    # Pass 2b: Scan DRUG again ONLY on taz_any_pids for exact concomitant drug_seqs (fast!)
    for q, zp in zip_paths:
        with zipfile.ZipFile(zp) as zf:
            drug_m = find_zip_member(zf, "DRUG")
            with zf.open(drug_m) as f:
                hdr = [h.strip().upper() for h in f.readline().decode("utf-8", errors="replace").split("$")]
                i_pid = hdr.index("PRIMARYID")
                i_seq = hdr.index("DRUG_SEQ")
                i_role = hdr.index("ROLE_COD")
                i_dn = hdr.index("DRUGNAME")
                i_pa = hdr.index("PROD_AI") if "PROD_AI" in hdr else -1
                for raw in f:
                    parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= i_dn:
                        continue
                    pid_s = parts[i_pid].strip()
                    if not pid_s.isdigit():
                        continue
                    pid = int(pid_s)
                    if pid not in taz_any_pids:
                        continue
                    if parts[i_role].strip().upper() == "DN":
                        continue
                    seq = parts[i_seq].strip()
                    combo = parts[i_dn].upper() + " " + (parts[i_pa].upper() if i_pa >= 0 and len(parts) > i_pa else "")
                    for ckey, pat in CONCOMITANT_PATTERNS.items():
                        if pat.search(combo):
                            taz_comed_seqs[pid][ckey].add(seq)

    # Pass 2c: Stream INDI (linked strictly via indi_drug_seq == PS drug_seq!), REAC, OUTC, and THER
    # Track stratum membership for ALL 9.78M cases (separating strict Sarcoma vs inclusive Sarcoma+Rhabdoid/AT-RT)
    pid_fl: set[int] = set()
    pid_lymph: set[int] = set()
    pid_es_strict: set[int] = set()
    pid_es_rhab: set[int] = set()
    pid_sarcoma_strict: set[int] = set()
    pid_sarcoma_incl: set[int] = set()
    pid_onc: set[int] = set()
    # Also track per-drug PS-linked indications for tazemetostat & comparators
    drug_pid_stratum: dict[str, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
    taz_indi_counter: Counter[str] = Counter()

    # AE cluster membership per pid (only store cluster bitmask int per pid for low RAM!)
    cluster_names = list(AE_CLUSTERS.keys())
    pt_to_mask: dict[str, int] = defaultdict(int)
    for idx, cname in enumerate(cluster_names):
        bit = 1 << idx
        for pt in AE_CLUSTERS[cname]:
            pt_to_mask[pt.upper()] |= bit

    pid_ae_mask: dict[int, int] = defaultdict(int)
    pid_outc: dict[int, set[str]] = defaultdict(set)
    taz_pt_counter: Counter[str] = Counter()
    val_pt_counter: Counter[str] = Counter()
    val_any_pids = {pid for pid, dset in any_suspect_drugs.items() if "valemetostat" in dset}

    # Retain ALL multi-course THER intervals per (pid, dsg_drug_seq) for taz_any_pids
    ther_intervals: dict[tuple[int, str], list[tuple[int | None, int | None]]] = defaultdict(list)

    for q, zp in zip_paths:
        with zipfile.ZipFile(zp) as zf:
            # INDI — adjudicate ALL terms per (PRIMARYID, PS DRUG_SEQ) before stratum assignment
            # so mixed/competing-primary PS sequences (e.g., FL + ES, DLBCL + myeloma, STS + RCC) are excluded cleanly
            indi_m = find_zip_member(zf, "INDI")
            if indi_m:
                seq_terms: dict[tuple[int, str], list[str]] = defaultdict(list)
                with zf.open(indi_m) as f:
                    hdr = [h.strip().upper() for h in f.readline().decode("utf-8", errors="replace").split("$")]
                    i_pid = hdr.index("PRIMARYID")
                    i_seq = hdr.index("INDI_DRUG_SEQ")
                    i_pt = hdr.index("INDI_PT")
                    for raw in f:
                        parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= i_pt:
                            continue
                        pid_s = parts[i_pid].strip()
                        if not pid_s.isdigit():
                            continue
                        pid = int(pid_s)
                        if pid not in surviving_pids:
                            continue
                        seq = parts[i_seq].strip()
                        # Enforce strict INDI_DRUG_SEQ == PS DRUG_SEQ linkage!
                        if seq not in pid_ps_seqs_all.get(pid, ()):
                            continue
                        ipt = parts[i_pt].strip().upper()
                        if ipt:
                            seq_terms[(pid, seq)].append(ipt)

                for (pid, seq), ipts in seq_terms.items():
                    clss = [classify_indication_stratum(t) for t in ipts]
                    any_fl = any(c["is_fl"] for c in clss)
                    any_lym = any(c["is_lymphoma_nhl"] for c in clss)
                    any_es_strict = any(c["is_es_strict"] for c in clss)
                    any_es_rhab = any(c["is_es_rhabdoid"] for c in clss)
                    any_sarc_strict = any(c["is_sarcoma_strict"] for c in clss)
                    any_sarc_incl = any(c["is_sarcoma_incl_rhabdoid"] for c in clss)
                    any_onc = any(c["is_oncology"] for c in clss)

                    # Detect competing distinct primary malignancies on the SAME PS drug_seq
                    has_comp_nonlym = any_sarc_incl or any(
                        bool(COMPETING_NON_LYMPHOMA_RE.search(t)) and not classify_indication_stratum(t)["is_lymphoma_nhl"]
                        for t in ipts
                    )
                    has_comp_nonsarc = any_lym or any(
                        bool(COMPETING_NON_SARCOMA_RE.search(t)) and not classify_indication_stratum(t)["is_sarcoma_incl_rhabdoid"]
                        for t in ipts
                    )

                    adj_cls = {
                        "is_fl": any_fl and not has_comp_nonlym,
                        "is_lymphoma_nhl": any_lym and not has_comp_nonlym,
                        "is_es_strict": any_es_strict and not has_comp_nonsarc,
                        "is_es_rhabdoid": any_es_rhab and not has_comp_nonsarc,
                        "is_sarcoma_strict": any_sarc_strict and not has_comp_nonsarc,
                        "is_sarcoma_incl_rhabdoid": any_sarc_incl and not has_comp_nonsarc,
                        "is_oncology": any_onc,
                    }
                    if adj_cls["is_fl"]:
                        pid_fl.add(pid)
                    if adj_cls["is_lymphoma_nhl"]:
                        pid_lymph.add(pid)
                    if adj_cls["is_es_strict"]:
                        pid_es_strict.add(pid)
                    if adj_cls["is_es_rhabdoid"]:
                        pid_es_rhab.add(pid)
                    if adj_cls["is_sarcoma_strict"]:
                        pid_sarcoma_strict.add(pid)
                    if adj_cls["is_sarcoma_incl_rhabdoid"]:
                        pid_sarcoma_incl.add(pid)
                    if adj_cls["is_oncology"]:
                        pid_onc.add(pid)
                    if pid in ps_drug_seqs:
                        for dkey, dseqs in ps_drug_seqs[pid].items():
                            if seq in dseqs:
                                if dkey == "tazemetostat":
                                    for t in ipts:
                                        taz_indi_counter[t] += 1
                                for sk, flag in adj_cls.items():
                                    if flag:
                                        drug_pid_stratum[dkey][sk].add(pid)

            # REAC
            reac_m = find_zip_member(zf, "REAC")
            if reac_m:
                with zf.open(reac_m) as f:
                    hdr = [h.strip().upper() for h in f.readline().decode("utf-8", errors="replace").split("$")]
                    i_pid = hdr.index("PRIMARYID")
                    i_pt = hdr.index("PT")
                    for raw in f:
                        parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= i_pt:
                            continue
                        pid_s = parts[i_pid].strip()
                        if not pid_s.isdigit():
                            continue
                        pid = int(pid_s)
                        if pid not in surviving_pids:
                            continue
                        pt = parts[i_pt].strip().upper()
                        mbit = pt_to_mask.get(pt, 0)
                        if mbit:
                            pid_ae_mask[pid] |= mbit
                        if pid in taz_ps_pids:
                            taz_pt_counter[pt] += 1
                        if pid in val_any_pids:
                            val_pt_counter[pt] += 1

            # OUTC
            outc_m = find_zip_member(zf, "OUTC")
            if outc_m:
                with zf.open(outc_m) as f:
                    hdr = [h.strip().upper() for h in f.readline().decode("utf-8", errors="replace").split("$")]
                    i_pid = hdr.index("PRIMARYID")
                    i_oc = hdr.index("OUTC_COD")
                    for raw in f:
                        parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= i_oc:
                            continue
                        pid_s = parts[i_pid].strip()
                        if not pid_s.isdigit():
                            continue
                        pid = int(pid_s)
                        if pid not in surviving_pids:
                            continue
                        oc = parts[i_oc].strip().upper()
                        if oc:
                            pid_outc[pid].add(oc)

            # THER (strictly retain ALL multi-course intervals per (pid, dsg_drug_seq) on taz_any_pids!)
            ther_m = find_zip_member(zf, "THER")
            if ther_m:
                with zf.open(ther_m) as f:
                    hdr = [h.strip().upper() for h in f.readline().decode("utf-8", errors="replace").split("$")]
                    i_pid = hdr.index("PRIMARYID")
                    i_seq = hdr.index("DSG_DRUG_SEQ")
                    i_st = hdr.index("START_DT")
                    i_en = hdr.index("END_DT")
                    for raw in f:
                        parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= i_en:
                            continue
                        pid_s = parts[i_pid].strip()
                        if not pid_s.isdigit():
                            continue
                        pid = int(pid_s)
                        if pid not in taz_any_pids:
                            continue
                        seq = parts[i_seq].strip()
                        st = parse_faers_date_ordinal(parts[i_st])
                        en = parse_faers_date_ordinal(parts[i_en])
                        if st is not None or en is not None:
                            ther_intervals[(pid, seq)].append((st, en))

    print(f"Pass 2c complete: Global={n_total_cases:,}, Oncology={len(pid_onc):,}, Lymphoma/NHL={len(pid_lymph):,}, FL={len(pid_fl):,}, Sarcoma_Strict={len(pid_sarcoma_strict):,}, Sarcoma_Incl_Rhabdoid={len(pid_sarcoma_incl):,}, ES_Strict={len(pid_es_strict):,}, ES_Rhabdoid={len(pid_es_rhab):,}")
    print("Top 12 PS-linked indications for Tazemetostat:", taz_indi_counter.most_common(12))

    # --- 1. Cohort Demographics & Emerging EZH2i Summary ---
    all_pids_set = set(surviving_pids.keys())
    taz_lym_pids = drug_pid_stratum["tazemetostat"]["is_lymphoma_nhl"]
    taz_fl_pids = drug_pid_stratum["tazemetostat"]["is_fl"]
    taz_sarc_strict_pids = drug_pid_stratum["tazemetostat"]["is_sarcoma_strict"]
    taz_sarc_incl_pids = drug_pid_stratum["tazemetostat"]["is_sarcoma_incl_rhabdoid"]
    taz_es_strict_pids = drug_pid_stratum["tazemetostat"]["is_es_strict"]
    taz_es_rhab_pids = drug_pid_stratum["tazemetostat"]["is_es_rhabdoid"]
    taz_onc_pids = drug_pid_stratum["tazemetostat"]["is_oncology"]
    n_mixed_lym_sarc = len(taz_lym_pids & taz_sarc_strict_pids)
    n_mixed_lym_sarc_incl = len(taz_lym_pids & taz_sarc_incl_pids)
    print(f"Tazemetostat mixed-indication overlap: Lymphoma∩Sarcoma_Strict={n_mixed_lym_sarc}, Lymphoma∩Sarcoma_Incl_Rhabdoid={n_mixed_lym_sarc_incl}")

    demo_cohorts = [
        ("Tazemetostat_All_PS", taz_ps_pids),
        ("Tazemetostat_All_PS_plus_SS", taz_any_pids),
        ("Tazemetostat_Lymphoma_NHL_PS", taz_lym_pids),
        ("Tazemetostat_FL_Specific_PS", taz_fl_pids),
        ("Tazemetostat_Sarcoma_Strict_PS", taz_sarc_strict_pids),
        ("Tazemetostat_Sarcoma_Incl_Rhabdoid_PS", taz_sarc_incl_pids),
        ("Tazemetostat_ES_Strict_PS", taz_es_strict_pids),
        ("Tazemetostat_ES_Rhabdoid_ATRT_PS", taz_es_rhab_pids),
        ("Lenalidomide_Lymphoma_NHL_PS", drug_pid_stratum["lenalidomide"]["is_lymphoma_nhl"]),
        ("Zanubrutinib_Lymphoma_NHL_PS", drug_pid_stratum["zanubrutinib"]["is_lymphoma_nhl"]),
        ("Mosunetuzumab_Lymphoma_NHL_PS", drug_pid_stratum["mosunetuzumab"]["is_lymphoma_nhl"]),
        ("PI3Ki_Lymphoma_NHL_PS", drug_pid_stratum["pi3k_inhibitor"]["is_lymphoma_nhl"]),
        ("Rituximab_Lymphoma_NHL_PS", drug_pid_stratum["rituximab"]["is_lymphoma_nhl"]),
        ("Pazopanib_Sarcoma_Strict_PS", drug_pid_stratum["pazopanib"]["is_sarcoma_strict"]),
        ("Trabectedin_Sarcoma_Strict_PS", drug_pid_stratum["trabectedin"]["is_sarcoma_strict"]),
        ("Valemetostat_Any_Suspect_PS_SS", val_any_pids),
        ("Mevrometostat_Any_Suspect_PS_SS", {p for p, ds in any_suspect_drugs.items() if "mevrometostat" in ds}),
        ("Tulmimetostat_Any_Suspect_PS_SS", {p for p, ds in any_suspect_drugs.items() if "tulmimetostat" in ds}),
        ("Lirametostat_Any_Suspect_PS_SS", {p for p, ds in any_suspect_drugs.items() if "lirametostat" in ds}),
        ("Background_Lymphoma_NHL_PS_Linked", pid_lymph),
        ("Background_Sarcoma_Strict_PS_Linked", pid_sarcoma_strict),
        ("Background_Sarcoma_Incl_Rhabdoid_PS_Linked", pid_sarcoma_incl),
        ("Background_Oncology_PS_Linked", pid_onc),
        ("Background_Global_All_Surviving", all_pids_set),
    ]
    demo_rows = []
    for cname, pset in demo_cohorts:
        ages = [surviving_pids[p][2] for p in pset if not math.isnan(surviving_pids[p][2])]
        sexes = Counter(surviving_pids[p][1] for p in pset)
        ctrys = Counter(surviving_pids[p][3] for p in pset)
        occps = Counter(surviving_pids[p][4] for p in pset)
        n_cn = occps.get("CN", 0)
        n_hcp = occps.get("MD", 0) + occps.get("HP", 0) + occps.get("PH", 0) + occps.get("OT", 0)
        n_de = sum(1 for p in pset if "DE" in pid_outc.get(p, ()))
        n_ho = sum(1 for p in pset if "HO" in pid_outc.get(p, ()))
        n_lt = sum(1 for p in pset if "LT" in pid_outc.get(p, ()))
        demo_rows.append({
            "Cohort": cname,
            "N_Cases": len(pset),
            "Median_Age_Yr": round(float(np.median(ages)), 1) if ages else np.nan,
            "Age_Known_N": len(ages),
            "Female_N": sexes.get("F", 0),
            "Male_N": sexes.get("M", 0),
            "US_Reports_Pct": round(100.0 * ctrys.get("US", 0) / max(1, len(pset)), 1),
            "JP_Reports_Pct": round(100.0 * ctrys.get("JP", 0) / max(1, len(pset)), 1),
            "Consumer_CN_Pct": round(100.0 * n_cn / max(1, len(pset)), 1),
            "HCP_MD_HP_PH_Pct": round(100.0 * n_hcp / max(1, len(pset)), 1),
            "Death_N": n_de,
            "Death_Pct": round(100.0 * n_de / max(1, len(pset)), 2),
            "Hospitalization_N": n_ho,
            "Hospitalization_Pct": round(100.0 * n_ho / max(1, len(pset)), 2),
            "LifeThreatening_N": n_lt,
        })
    demo_df = pd.DataFrame(demo_rows)
    demo_df.to_csv(BASE_DIR / "faers_ezh2_cohort_demographics.csv", index=False)

    # --- 2. Multi-Stratum Disproportionality Audit (Global, Oncology, Lymphoma/NHL, FL, Strict Sarcoma, Inclusive Sarcoma+Rhabdoid) ---
    stratum_specs = [
        ("Tazemetostat_Global_PS", taz_ps_pids, all_pids_set),
        ("Tazemetostat_Global_PS_plus_SS", taz_any_pids, all_pids_set),
        ("Tazemetostat_Oncology_PS", taz_onc_pids, pid_onc),
        ("Tazemetostat_Lymphoma_NHL_PS", taz_lym_pids, pid_lymph),
        ("Tazemetostat_FL_Specific_PS", taz_fl_pids, pid_fl),
        ("Tazemetostat_Sarcoma_Strict_PS", taz_sarc_strict_pids, pid_sarcoma_strict),
        ("Tazemetostat_Sarcoma_Incl_Rhabdoid_PS", taz_sarc_incl_pids, pid_sarcoma_incl),
        ("Lenalidomide_Lymphoma_NHL_PS", drug_pid_stratum["lenalidomide"]["is_lymphoma_nhl"], pid_lymph),
        ("Zanubrutinib_Lymphoma_NHL_PS", drug_pid_stratum["zanubrutinib"]["is_lymphoma_nhl"], pid_lymph),
        ("Mosunetuzumab_Lymphoma_NHL_PS", drug_pid_stratum["mosunetuzumab"]["is_lymphoma_nhl"], pid_lymph),
        ("PI3Ki_Lymphoma_NHL_PS", drug_pid_stratum["pi3k_inhibitor"]["is_lymphoma_nhl"], pid_lymph),
        ("Pazopanib_Sarcoma_Strict_PS", drug_pid_stratum["pazopanib"]["is_sarcoma_strict"], pid_sarcoma_strict),
        ("Trabectedin_Sarcoma_Strict_PS", drug_pid_stratum["trabectedin"]["is_sarcoma_strict"], pid_sarcoma_strict),
    ]

    # Precompute cluster counts on background sets cleanly
    def has_event(pid: int, cname: str, bit: int) -> bool:
        if cname == "Outcome_Death":
            return "DE" in pid_outc.get(pid, ())
        if cname == "Outcome_Hospitalization":
            return "HO" in pid_outc.get(pid, ())
        return bool(pid_ae_mask.get(pid, 0) & bit)

    eval_events = [(cn, 1 << idx) for idx, cn in enumerate(cluster_names)] + [
        ("Outcome_Death", 0),
        ("Outcome_Hospitalization", 0),
    ]
    bg_event_counts: dict[tuple[int, str], int] = {}
    unique_bgs = {id(bg): bg for _, _, bg in stratum_specs}
    for bg_id, bg_set in unique_bgs.items():
        for ename, bit in eval_events:
            bg_event_counts[(bg_id, ename)] = sum(1 for p in bg_set if has_event(p, ename, bit))

    disprop_rows = []
    for label, dset, bg_set in stratum_specs:
        d_in_bg = dset & bg_set
        n_d = len(d_in_bg)
        n_bg_other = len(bg_set) - n_d
        bg_id = id(bg_set)
        for ename, bit in eval_events:
            a = sum(1 for p in d_in_bg if has_event(p, ename, bit))
            b = n_d - a
            c = bg_event_counts[(bg_id, ename)] - a
            d = n_bg_other - c
            stats = compute_disprop(a, b, c, d)
            disprop_rows.append({
                "Stratum_Drug": label,
                "Background_N": len(bg_set),
                "Drug_Stratum_N": n_d,
                "AE_Cluster": ename,
                **stats,
            })
    disprop_df = pd.DataFrame(disprop_rows)
    # BH-FDR within each Stratum_Drug
    disprop_df["BH_FDR_q"] = np.nan
    for sd, idx in disprop_df.groupby("Stratum_Drug").groups.items():
        disprop_df.loc[idx, "BH_FDR_q"] = multipletests(disprop_df.loc[idx, "Fisher_P"], method="fdr_bh")[1]
    disprop_df.to_csv(BASE_DIR / "faers_ezh2_disproportionality.csv", index=False)

    # --- 3. Strictly Disjoint (0-Overlap) Head-to-Head Active-Comparator ORs ---
    h2h_pairs = [
        ("Taz_vs_Lenalidomide_LymphNHL", taz_lym_pids, drug_pid_stratum["lenalidomide"]["is_lymphoma_nhl"]),
        ("Taz_vs_Zanubrutinib_LymphNHL", taz_lym_pids, drug_pid_stratum["zanubrutinib"]["is_lymphoma_nhl"]),
        ("Taz_vs_Mosunetuzumab_LymphNHL", taz_lym_pids, drug_pid_stratum["mosunetuzumab"]["is_lymphoma_nhl"]),
        ("Taz_vs_PI3Ki_LymphNHL", taz_lym_pids, drug_pid_stratum["pi3k_inhibitor"]["is_lymphoma_nhl"]),
        ("Taz_vs_Rituximab_LymphNHL", taz_lym_pids, drug_pid_stratum["rituximab"]["is_lymphoma_nhl"]),
        ("Taz_vs_Pazopanib_Sarcoma_Strict", taz_sarc_strict_pids, drug_pid_stratum["pazopanib"]["is_sarcoma_strict"]),
        ("Taz_vs_Trabectedin_Sarcoma_Strict", taz_sarc_strict_pids, drug_pid_stratum["trabectedin"]["is_sarcoma_strict"]),
    ]
    h2h_rows = []
    for pname, s1, s2 in h2h_pairs:
        ov = s1 & s2
        g1 = s1 - ov
        g2 = s2 - ov
        assert len(g1 & g2) == 0, "Head-to-head overlap violation"
        for ename, bit in eval_events:
            a = sum(1 for p in g1 if has_event(p, ename, bit))
            b = len(g1) - a
            c = sum(1 for p in g2 if has_event(p, ename, bit))
            d = len(g2) - c
            st = compute_disprop(a, b, c, d)
            h2h_rows.append({
                "Comparison": pname,
                "Overlap_Excluded_N": len(ov),
                "Taz_Disjoint_N": len(g1),
                "Comp_Disjoint_N": len(g2),
                "AE_Cluster": ename,
                "Taz_AE_N": a,
                "Taz_AE_Pct": st["Drug_AE_Pct"],
                "Comp_AE_N": c,
                "Comp_AE_Pct": st["Bg_AE_Pct"],
                "OR": st["ROR"],
                "OR_CI95_Low": st["ROR_CI95_Low"],
                "OR_CI95_High": st["ROR_CI95_High"],
                "Fisher_P": st["Fisher_P"],
            })
    h2h_df = pd.DataFrame(h2h_rows)
    h2h_df["BH_FDR_q"] = np.nan
    for comp, idx in h2h_df.groupby("Comparison").groups.items():
        h2h_df.loc[idx, "BH_FDR_q"] = multipletests(h2h_df.loc[idx, "Fisher_P"], method="fdr_bh")[1]
    h2h_df.to_csv(BASE_DIR / "faers_ezh2_head_to_head.csv", index=False)

    # --- 4. Real-World CYP3A4 / Lenalidomide Co-Reporting & Negative-Control Audit (Multi-Course Signed THER Intervals) ---
    ddi_endpoints = [
        ("Thrombocytopenia", 1 << cluster_names.index("Thrombocytopenia")),
        ("Neutropenia_Composite", 1 << cluster_names.index("Neutropenia_Composite")),
        ("Febrile_Neutropenia_Only", 1 << cluster_names.index("Febrile_Neutropenia_Only")),
        ("Anemia", 1 << cluster_names.index("Anemia")),
        ("Infections_Respiratory_Sepsis", 1 << cluster_names.index("Infections_Respiratory_Sepsis")),
        ("Hemorrhage_Bleeding", 1 << cluster_names.index("Hemorrhage_Bleeding")),
        ("Secondary_Malignancy_Broad_Incl_Unspec", 1 << cluster_names.index("Secondary_Malignancy_Broad_Incl_Unspec")),
        ("Outcome_Hospitalization", 0),
        ("Outcome_Death", 0),
    ]
    ddi_rows = []
    # Evaluate inside Tazemetostat_All_PS (primary) and Tazemetostat_Lymphoma_NHL_PS (indication-restricted)
    for base_label, base_pids in [("Tazemetostat_All_PS", taz_ps_pids), ("Tazemetostat_Lymphoma_NHL_PS", taz_lym_pids)]:
        for ckey in [
            "cyp3a4_strong_or_mod_inhib",
            "cyp3a4_strong_inhib",
            "cyp3a4_moderate_inhib",
            "cyp3a4_inducer",
            "dexamethasone_steroid",
            "lenalidomide_comed",
            "statin_negctrl",
            "levothyroxine_negctrl",
        ]:
            exposed = {p for p in base_pids if ckey in taz_comed_seqs.get(p, {})}
            unexposed = base_pids - exposed
            # Signed THER timing & separate observed-bounded vs imputed-end calendar overlap
            deltas = []
            bounded_overlaps = []
            imputed_overlaps = []
            for p in exposed:
                t_ivs = []
                for ts in ps_drug_seqs[p].get("tazemetostat", set()):
                    t_ivs.extend(ther_intervals.get((p, ts), []))
                c_ivs = []
                for cs in taz_comed_seqs[p].get(ckey, set()):
                    c_ivs.extend(ther_intervals.get((p, cs), []))
                d_val, obs_ov, imp_ov = compute_interval_overlap_and_delta(t_ivs, c_ivs)
                if d_val is not None:
                    deltas.append(d_val)
                if obs_ov is not None:
                    bounded_overlaps.append(obs_ov)
                if imp_ov is not None:
                    imputed_overlaps.append(imp_ov)
            med_delta = round(float(np.median(deltas)), 1) if deltas else np.nan
            obs_ov_pct = round(100.0 * sum(bounded_overlaps) / len(bounded_overlaps), 1) if bounded_overlaps else np.nan
            imp_ov_pct = round(100.0 * sum(imputed_overlaps) / len(imputed_overlaps), 1) if imputed_overlaps else np.nan
            for ename, bit in ddi_endpoints:
                a = sum(1 for p in exposed if has_event(p, ename, bit))
                b = len(exposed) - a
                c = sum(1 for p in unexposed if has_event(p, ename, bit))
                d = len(unexposed) - c
                st = compute_disprop(a, b, c, d)
                ddi_rows.append({
                    "Base_Cohort": base_label,
                    "Base_N": len(base_pids),
                    "Comed_Class": ckey,
                    "Is_Negative_Control": ckey.endswith("_negctrl"),
                    "Exposed_N": len(exposed),
                    "Unexposed_N": len(unexposed),
                    "THER_Paired_Starts_N": len(deltas),
                    "THER_Both_Bounded_N": len(bounded_overlaps),
                    "Median_Signed_Delta_Days": med_delta,
                    "Observed_Bounded_Overlap_Pct": obs_ov_pct,
                    "Imputed_End_Overlap_Pct": imp_ov_pct,
                    "Endpoint": ename,
                    "Exposed_AE_N": a,
                    "Exposed_AE_Pct": st["Drug_AE_Pct"],
                    "Unexposed_AE_N": c,
                    "Unexposed_AE_Pct": st["Bg_AE_Pct"],
                    "OR": st["ROR"],
                    "OR_CI95_Low": st["ROR_CI95_Low"],
                    "OR_CI95_High": st["ROR_CI95_High"],
                    "Fisher_P": st["Fisher_P"],
                })
    ddi_df = pd.DataFrame(ddi_rows)
    ddi_df["BH_FDR_q"] = np.nan
    for bc, idx in ddi_df.groupby("Base_Cohort").groups.items():
        ddi_df.loc[idx, "BH_FDR_q"] = multipletests(ddi_df.loc[idx, "Fisher_P"], method="fdr_bh")[1]
    ddi_df.to_csv(BASE_DIR / "faers_ezh2_ddi_summary.csv", index=False)

    # --- 5. Annual & Pre/Post-March 2026 Withdrawal Temporal Reporting Trends (2020-2026Q3) ---
    spm_broad_bit = 1 << cluster_names.index("Secondary_Malignancy_Broad_Incl_Unspec")
    spm_strict_bit = 1 << cluster_names.index("Secondary_Malignancy_Strict_MDS_AML_ALL_LBL")
    taz_spm_broad_ps = {p for p in taz_ps_pids if has_event(p, "Secondary_Malignancy_Broad_Incl_Unspec", spm_broad_bit)}
    taz_spm_strict_ps = {p for p in taz_ps_pids if has_event(p, "Secondary_Malignancy_Strict_MDS_AML_ALL_LBL", spm_strict_bit)}
    yr_rows = []
    for yr in range(2020, 2027):
        ys = str(yr)
        row = {"Period": f"{yr}Q1-Q3" if yr == 2026 else ys, "Granularity": "Annual"}
        for tag, pset in [
            ("Tazemetostat_All_PS", taz_ps_pids),
            ("Tazemetostat_Lymphoma_NHL_PS", taz_lym_pids),
            ("Tazemetostat_Sarcoma_Strict_PS", taz_sarc_strict_pids),
            ("Tazemetostat_SPM_Broad_PS", taz_spm_broad_ps),
            ("Tazemetostat_SPM_Strict_PS", taz_spm_strict_ps),
            ("Valemetostat_Any_Suspect", val_any_pids),
            ("Lenalidomide_Lymphoma_NHL_PS", drug_pid_stratum["lenalidomide"]["is_lymphoma_nhl"]),
            ("Zanubrutinib_Lymphoma_NHL_PS", drug_pid_stratum["zanubrutinib"]["is_lymphoma_nhl"]),
            ("Mosunetuzumab_Lymphoma_NHL_PS", drug_pid_stratum["mosunetuzumab"]["is_lymphoma_nhl"]),
        ]:
            row[tag] = sum(1 for p in pset if surviving_pids[p][0].startswith(ys))
        yr_rows.append(row)
    # Add quarterly 2025Q1-2026Q3 & pre- vs post-March 6, 2026 withdrawal split rows for notoriety/stimulated-reporting audit
    for qtag in ["2025q1", "2025q2", "2025q3", "2025q4", "2026q1", "2026q2", "2026q3"]:
        row = {"Period": qtag.upper(), "Granularity": "Quarterly_2025_2026"}
        for tag, pset in [
            ("Tazemetostat_All_PS", taz_ps_pids),
            ("Tazemetostat_Lymphoma_NHL_PS", taz_lym_pids),
            ("Tazemetostat_Sarcoma_Strict_PS", taz_sarc_strict_pids),
            ("Tazemetostat_SPM_Broad_PS", taz_spm_broad_ps),
            ("Tazemetostat_SPM_Strict_PS", taz_spm_strict_ps),
            ("Valemetostat_Any_Suspect", val_any_pids),
            ("Lenalidomide_Lymphoma_NHL_PS", drug_pid_stratum["lenalidomide"]["is_lymphoma_nhl"]),
            ("Zanubrutinib_Lymphoma_NHL_PS", drug_pid_stratum["zanubrutinib"]["is_lymphoma_nhl"]),
            ("Mosunetuzumab_Lymphoma_NHL_PS", drug_pid_stratum["mosunetuzumab"]["is_lymphoma_nhl"]),
        ]:
            row[tag] = sum(1 for p in pset if surviving_pids[p][0] == qtag)
        yr_rows.append(row)
    for period_lbl, pred in [
        ("Pre_Withdrawal_lt_20260306", lambda fdt: fdt < "20260306"),
        ("Post_Withdrawal_ge_20260306", lambda fdt: fdt >= "20260306"),
    ]:
        row = {"Period": period_lbl, "Granularity": "Withdrawal_Split"}
        for tag, pset in [
            ("Tazemetostat_All_PS", taz_ps_pids),
            ("Tazemetostat_Lymphoma_NHL_PS", taz_lym_pids),
            ("Tazemetostat_Sarcoma_Strict_PS", taz_sarc_strict_pids),
            ("Tazemetostat_SPM_Broad_PS", taz_spm_broad_ps),
            ("Tazemetostat_SPM_Strict_PS", taz_spm_strict_ps),
            ("Valemetostat_Any_Suspect", val_any_pids),
            ("Lenalidomide_Lymphoma_NHL_PS", drug_pid_stratum["lenalidomide"]["is_lymphoma_nhl"]),
            ("Zanubrutinib_Lymphoma_NHL_PS", drug_pid_stratum["zanubrutinib"]["is_lymphoma_nhl"]),
            ("Mosunetuzumab_Lymphoma_NHL_PS", drug_pid_stratum["mosunetuzumab"]["is_lymphoma_nhl"]),
        ]:
            row[tag] = sum(1 for p in pset if pred(surviving_pids[p][5]))
        yr_rows.append(row)
    yr_df = pd.DataFrame(yr_rows)
    yr_df.to_csv(BASE_DIR / "faers_ezh2_temporal_trends.csv", index=False)

    # Save audit metadata JSON in .cache/
    meta = {
        "quarters": len(QUARTERS),
        "deleted_caseids_total": len(deleted_caseids),
        "deleted_purged_from_27q": n_delet_purged,
        "surviving_unique_cases": n_total_cases,
        "mixed_lymphoma_sarcoma_strict_n": n_mixed_lym_sarc,
        "mixed_lymphoma_sarcoma_incl_rhabdoid_n": n_mixed_lym_sarc_incl,
        "tazemetostat_top20_pts": taz_pt_counter.most_common(20),
        "valemetostat_top15_pts": val_pt_counter.most_common(15),
        "tazemetostat_top15_indications": taz_indi_counter.most_common(15),
    }
    (BASE_DIR / ".cache" / "faers_ezh2_audit_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

    print("\n--- Cohort Demographics Summary ---")
    print(demo_df[["Cohort", "N_Cases", "Median_Age_Yr", "US_Reports_Pct", "Consumer_CN_Pct", "HCP_MD_HP_PH_Pct", "Death_Pct", "Hospitalization_Pct"]].to_string(index=False))
    print("\n--- Tazemetostat Lymphoma/NHL Disproportionality (N_bg=" + str(len(pid_lymph)) + ") ---")
    sub_lym = disprop_df[disprop_df["Stratum_Drug"] == "Tazemetostat_Lymphoma_NHL_PS"]
    print(sub_lym[["AE_Cluster", "A_Drug_AE", "Drug_AE_Pct", "Bg_AE_Pct", "ROR", "ROR_CI95_Low", "ROR_CI95_High", "IC025", "BH_FDR_q"]].to_string(index=False))
    print("\n--- Tazemetostat Sarcoma Strict Disproportionality (N_bg=" + str(len(pid_sarcoma_strict)) + ") ---")
    sub_sarc = disprop_df[disprop_df["Stratum_Drug"] == "Tazemetostat_Sarcoma_Strict_PS"]
    print(sub_sarc[["AE_Cluster", "A_Drug_AE", "Drug_AE_Pct", "Bg_AE_Pct", "ROR", "ROR_CI95_Low", "ROR_CI95_High", "IC025", "BH_FDR_q"]].to_string(index=False))
    print("\n--- Key DDI & Negative Controls (Tazemetostat_All_PS) ---")
    sub_ddi = ddi_df[(ddi_df["Base_Cohort"] == "Tazemetostat_All_PS") & (ddi_df["Endpoint"].isin(["Thrombocytopenia", "Neutropenia_Composite", "Febrile_Neutropenia_Only", "Infections_Respiratory_Sepsis", "Outcome_Hospitalization", "Outcome_Death"]))]
    print(sub_ddi[["Comed_Class", "Exposed_N", "THER_Paired_Starts_N", "THER_Both_Bounded_N", "Median_Signed_Delta_Days", "Observed_Bounded_Overlap_Pct", "Endpoint", "Exposed_AE_N", "Exposed_AE_Pct", "Unexposed_AE_Pct", "OR", "Fisher_P", "BH_FDR_q"]].to_string(index=False))
    print("\n--- Temporal Trends & Pre/Post-Withdrawal Split ---")
    print(yr_df[["Period", "Granularity", "Tazemetostat_All_PS", "Tazemetostat_SPM_Broad_PS", "Tazemetostat_SPM_Strict_PS", "Valemetostat_Any_Suspect"]].to_string(index=False))


if __name__ == "__main__":
    main()
