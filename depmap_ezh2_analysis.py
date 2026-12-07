#!/usr/bin/env python3
"""Broad DepMap 24Q4, Open Targets Platform 26.12, and Broad PRISM 24Q2
Functional Genomics, 3D Organoid vs. 2D Lineage Stratification, SWI/SNF-PRC2
Synthetic Lethality, Guide-Level sgRNA Exon Mapping, and E3-Ligase Asymmetry
Audit for Human EZH2 (ENSG00000106462; UniProt Q15910-1 [746 aa] /
ENST00000320356 [NM_004456.5, 751 aa]).

Fully portable and 100% offline-reproducible once .cache/depmap/ is populated.
"""

from __future__ import annotations

import json
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, pearsonr, spearmanr, t as student_t, wilcoxon
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
OT_JSON = BASE_DIR / ".cache" / "opentargets_ezh2_full.json"

ENSEMBL_EZH2_URL = "https://rest.ensembl.org/lookup/id/ENSG00000106462?expand=1;content-type=application/json"

# Official Broad DepMap 24Q4 (Figshare 27993248) & PRISM 24Q2 (Figshare 25917643) URLs
DEPMAP_24Q4_FILES: dict[str, str] = {
    "Model.csv": "https://ndownloader.figshare.com/files/51065297",
    "CRISPRGeneEffect.csv": "https://ndownloader.figshare.com/files/51064667",
    "OmicsExpressionProteinCodingGenesTPMLogp1.csv": "https://ndownloader.figshare.com/files/51065489",
    "OmicsSomaticMutations.csv": "https://ndownloader.figshare.com/files/51065732",
    "AvanaGuideMap.csv": "https://ndownloader.figshare.com/files/51063575",
    "KYGuideMap.csv": "https://ndownloader.figshare.com/files/51065258",
    "HumagneGuideMap.csv": "https://ndownloader.figshare.com/files/51065234",
    "CRISPRInferredCommonEssentials.csv": "https://ndownloader.figshare.com/files/51064916",
    "Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv": "https://ndownloader.figshare.com/files/46675177",
    "Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv": "https://ndownloader.figshare.com/files/46675183",
}

PANEL_GENES: list[tuple[str, str]] = [
    ("EZH2", "PRC2 catalytic H3K27 methyltransferase"),
    ("EED", "PRC2 H3K27me3-reading WD40 allosteric subunit"),
    ("SUZ12", "PRC2 core structural scaffold subunit"),
    ("EZH1", "PRC2 catalytic paralog (compensates for EZH2)"),
    ("RBBP4", "PRC2 histone-binding WD40 subunit (common essential)"),
    ("RBBP7", "PRC2 histone-binding WD40 paralog"),
    ("AEBP2", "PRC2.2 cofactor stabilizing chromatin engagement"),
    ("JARID2", "PRC2.2 recruiter recognizing H2AK119ub1"),
    ("MTF2", "PRC2.1 PCL2 CpG-island targeting subunit"),
    ("PHF19", "PRC2.1 PCL3 H3K36me3-reading subunit"),
    ("EPOP", "PRC2.1 auxiliary regulatory subunit"),
    ("SMARCB1", "BAF/SWI-SNF core subunit (INI1; rhabdoid/ES tumor suppressor)"),
    ("SMARCA4", "BAF/SWI-SNF catalytic ATPase (BRG1)"),
    ("ARID1A", "cBAF DNA-binding tumor suppressor"),
    ("KDM6A", "H3K27 demethylase (UTX; opposes PRC2)"),
    ("CREBBP", "H3K27 acetyltransferase (CBP; mutated in FL/DLBCL)"),
    ("EP300", "H3K27 acetyltransferase paralog (p300)"),
    ("KMT2D", "H3K4 methyltransferase (MLL2; mutated in FL/DLBCL)"),
    ("BCL2", "Anti-apoptotic B-cell survival driver"),
    ("BCL6", "Germinal-center master transcriptional repressor"),
    ("MYC", "Oncogenic transcription factor (non-catalytic EZH2 partner)"),
    ("CDKN1A", "p21 CDK inhibitor repressed by PRC2"),
    ("CDKN2A", "p16/ARF tumor suppressor repressed by PRC2"),
    ("CRBN", "CRL4-CRBN E3 ligase substrate receptor"),
    ("VHL", "CRL2-VHL E3 ligase substrate receptor (2D-normoxia essential)"),
]

PRISM_EZH2_COMPOUNDS: list[tuple[str, str]] = [
    ("TAZEMETOSTAT", "SAM-competitive EZH2i (US NDA 211723 withdrawn Jun 2026)"),
    ("GSK2816126", "SAM-competitive EZH2i (Phase 1 IV)"),
    ("UNC1999", "Dual EZH1/EZH2 SAM-competitive inhibitor"),
    ("EPZ005687", "First-generation SAM-competitive EZH2i"),
    ("EPZ011989", "Second-generation SAM-competitive EZH2i"),
    ("CPI-1205", "Lirametostat (SAM-competitive EZH2i, Phase 1/2)"),
    ("CPI-360", "SAM-competitive EZH2i tool compound"),
    ("CPI-169", "SAM-competitive EZH2i tool compound"),
    ("GSK503", "SAM-competitive EZH2i tool compound"),
    ("EI1", "SAM-competitive EZH2i tool compound"),
    ("EED226", "Allosteric EED H3K27me3-pocket inhibitor"),
    ("3-DEAZANEPLANOCIN-A", "SAH hydrolase inhibitor (indirect PRC2 depletion)"),
]


def clean_zero(val: float, ndigits: int = 4) -> float:
    if pd.isna(val):
        return np.nan
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def download_if_missing(filename: str, url: str) -> Path:
    dest = CACHE_DIR / filename
    if dest.exists() and dest.stat().st_size > 100:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "EZH2-Translational-Study/1.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, open(dest, "wb") as out:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
    return dest


def load_ensembl_ezh2() -> dict[str, Any]:
    cache_path = CACHE_DIR / "ensembl_ezh2.json"
    if cache_path.exists() and cache_path.stat().st_size > 100:
        return json.loads(cache_path.read_text(encoding="utf-8"))
    req = urllib.request.Request(ENSEMBL_EZH2_URL, headers={"User-Agent": "EZH2-Translational-Study/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    cache_path.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return data


def load_opentargets_ezh2() -> pd.DataFrame:
    raw = json.loads(OT_JSON.read_text(encoding="utf-8"))
    dep_obj = raw.get("data", {}).get("target", {}).get("depMapEssentiality", {})
    dep_entries = dep_obj.get("rows", []) if isinstance(dep_obj, dict) else dep_obj
    seen: dict[str, dict[str, Any]] = {}
    for tb in dep_entries:
        tname = tb.get("tissueName", "")
        for s in tb.get("screens", []):
            mid = s.get("depmapId")
            if not mid or mid in seen:
                continue
            ge = s.get("geneEffect")
            ex = s.get("expression")
            seen[mid] = {
                "ModelID": mid,
                "OT_CellLineName": s.get("cellLineName", ""),
                "OT_Disease": s.get("diseaseFromSource", ""),
                "OT_Tissue": tname,
                "OT_26_12_GE": float(ge) if ge is not None else np.nan,
                "OT_26_12_Expr": float(ex) if ex is not None else np.nan,
            }
    return pd.DataFrame(list(seen.values()))


def find_col(columns: list[str], symbol: str) -> str | None:
    prefix = f"{symbol} ("
    for c in columns:
        if c.startswith(prefix):
            return c
    return None


def cliffs_delta(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) == 0 or len(y) == 0:
        return np.nan
    diff = x[:, None] - y[None, :]
    return float((np.sum(diff > 0) - np.sum(diff < 0)) / (len(x) * len(y)))


def classify_ezh2_exon_domain(exon_num: int | None) -> str:
    """Map ENST00000320356 (NM_004456.5, 751 aa, 20 exons) exons to EZH2 domains."""
    if exon_num is None:
        return "Intronic/Unmapped"
    if exon_num == 1:
        return "5_UTR"
    if exon_num == 2:
        return "N_Term_SBD"
    if exon_num == 3:
        return "EED_Binding_EBD_BAM"
    if exon_num == 4:
        return "BAM_SAL_Pocket"
    if 5 <= exon_num <= 7:
        return "SRM_SANT1_Domain"
    if 8 <= exon_num <= 10:
        return "SANT1_Linker_MCSS"
    if 11 <= exon_num <= 12:
        return "SANT2_Domain"
    if 13 <= exon_num <= 15:
        return "CXC_Zinc_Binding"
    return "Catalytic_SET_Domain"


def audit_sgrnas(ens: dict[str, Any]) -> pd.DataFrame:
    tr751 = next(t for t in ens["Transcript"] if t["id"] == "ENST00000320356")
    tl = tr751["Translation"]
    # Minus-strand transcript: 5' -> 3' is descending genomic start
    exons = sorted(tr751["Exon"], key=lambda e: e["start"], reverse=True)
    exon_meta: list[dict[str, Any]] = []
    cds_cum = 0
    for idx, ex in enumerate(exons, 1):
        cs = max(ex["start"], tl["start"])
        ce = min(ex["end"], tl["end"])
        clen = max(0, ce - cs + 1)
        aa_start = (cds_cum // 3) + 1 if clen > 0 else 0
        cds_cum += clen
        aa_end = min(751, (cds_cum + 2) // 3) if clen > 0 else 0
        exon_meta.append({
            "exon": idx,
            "start": ex["start"],
            "end": ex["end"],
            "aa_range_751": f"{aa_start}-{aa_end}" if clen > 0 else "UTR",
            "domain": classify_ezh2_exon_domain(idx),
        })

    def locate_cut(pos: int) -> dict[str, Any]:
        for em in exon_meta:
            if em["start"] <= pos <= em["end"]:
                return em
        return {"exon": None, "aa_range_751": "Intronic", "domain": "Intronic/Unmapped"}

    rows: list[dict[str, Any]] = []
    for lib, fname in [
        ("Avana", "AvanaGuideMap.csv"),
        ("KY", "KYGuideMap.csv"),
        ("Humagne", "HumagneGuideMap.csv"),
    ]:
        p = download_if_missing(fname, DEPMAP_24Q4_FILES[fname])
        df = pd.read_csv(p)
        sub = df[df["Gene"].astype(str).str.startswith("EZH2 (")].copy()
        for construct_idx, (_, r) in enumerate(sub.iterrows(), 1):
            for slot, sg_col, al_col in [
                ("guide1", "sgRNA", "GenomeAlignment"),
                ("guide2", "sgRNA2", "GenomeAlignment2"),
            ]:
                if sg_col not in sub.columns or pd.isna(r.get(al_col)):
                    continue
                al = str(r[al_col])
                parts = al.split("_")
                chrom = parts[0]
                pos = int(parts[1])
                strand = parts[2] if len(parts) > 2 else ""
                loc = locate_cut(pos)
                ex_num = loc["exon"]
                rows.append({
                    "Library": lib,
                    "Construct_Index": construct_idx,
                    "Guide_Slot": slot,
                    "sgRNA": str(r[sg_col]),
                    "GRCh38_Alignment": al,
                    "Chromosome": chrom,
                    "Cut_Position_GRCh38": pos,
                    "Cut_Strand": strand,
                    "ENST00000320356_Exon": ex_num,
                    "AA_Range_751aa": loc["aa_range_751"],
                    "EZH2_Domain": loc["domain"],
                    "Cuts_Catalytic_SET_Exons16_20": bool(ex_num is not None and ex_num >= 16),
                    "Cuts_CXC_or_SET_Exons13_20": bool(ex_num is not None and ex_num >= 13),
                    "UsedByChronos": bool(r.get("UsedByChronos", True)),
                    "nAlignments": int(r.get("nAlignments", 1)) if pd.notna(r.get("nAlignments")) else 1,
                })
    out = pd.DataFrame(rows).sort_values(["Library", "ENST00000320356_Exon", "Cut_Position_GRCh38"]).reset_index(drop=True)
    return out


def main() -> None:
    print("=== Pillar 1: Broad DepMap 24Q4, Open Targets 26.12 & PRISM 24Q2 EZH2 Audit ===")
    ens = load_ensembl_ezh2()
    ot_df = load_opentargets_ezh2()

    # 1. Guide-level sgRNA exon & domain mapping
    sgrna_df = audit_sgrnas(ens)
    sgrna_df.to_csv(BASE_DIR / "depmap_ezh2_sgrna_audit.csv", index=False)
    n_guides = len(sgrna_df)
    n_set = int(sgrna_df["Cuts_Catalytic_SET_Exons16_20"].sum())
    n_cxc_set = int(sgrna_df["Cuts_CXC_or_SET_Exons13_20"].sum())
    print(f"sgRNA audit: {n_guides} physical protospacers across Avana/KY/Humagne; SET cuts={n_set}/{n_guides}, CXC+SET cuts={n_cxc_set}/{n_guides}")

    # 2. Load DepMap 24Q4 primary tables
    mod_df = pd.read_csv(download_if_missing("Model.csv", DEPMAP_24Q4_FILES["Model.csv"]))
    ge_df = pd.read_csv(download_if_missing("CRISPRGeneEffect.csv", DEPMAP_24Q4_FILES["CRISPRGeneEffect.csv"]), index_col=0)
    expr_df = pd.read_csv(
        download_if_missing("OmicsExpressionProteinCodingGenesTPMLogp1.csv", DEPMAP_24Q4_FILES["OmicsExpressionProteinCodingGenesTPMLogp1.csv"]),
        index_col=0,
    )
    ce_df = pd.read_csv(download_if_missing("CRISPRInferredCommonEssentials.csv", DEPMAP_24Q4_FILES["CRISPRInferredCommonEssentials.csv"]))
    common_essentials = {str(x).split(" (")[0] for x in ce_df.iloc[:, 0].dropna()}

    # Cache filtered somatic mutations for panel genes (100% offline reproducible once written)
    panel_mut_cache = CACHE_DIR / "ezh2_panel_somatic_mutations.csv"
    mut_genes = {
        "EZH2", "EED", "SUZ12", "EZH1", "SMARCB1", "SMARCA4", "ARID1A", "PBRM1",
        "KDM6A", "CREBBP", "EP300", "KMT2D", "BAP1", "ATRX", "SETD2", "NSD2",
        "BCL2", "BCL6", "MYC", "TP53", "RB1", "CDKN2A",
    }
    if panel_mut_cache.exists() and panel_mut_cache.stat().st_size > 100:
        muts_df = pd.read_csv(panel_mut_cache)
    else:
        raw_muts = pd.read_csv(
            download_if_missing("OmicsSomaticMutations.csv", DEPMAP_24Q4_FILES["OmicsSomaticMutations.csv"]),
            usecols=["ModelID", "HugoSymbol", "ProteinChange", "VariantInfo", "LikelyLoF", "Hotspot", "VepImpact"],
            low_memory=False,
        )
        muts_df = raw_muts[raw_muts["HugoSymbol"].isin(mut_genes)].copy()
        muts_df.to_csv(panel_mut_cache, index=False)

    # Resolve key gene columns
    ge_cols = {g: find_col(list(ge_df.columns), g) for g, _ in PANEL_GENES}
    ex_cols = {g: find_col(list(expr_df.columns), g) for g in ["EZH2", "EED", "SUZ12", "EZH1", "SMARCB1", "SMARCA4", "ARID1A", "CRBN", "VHL", "CDKN2A"]}

    # Build unified model table (union of DepMap 24Q4 CRISPR + Open Targets 26.12)
    ge_sub = pd.DataFrame(index=ge_df.index)
    for g in ["EZH2", "EED", "SUZ12", "EZH1", "RBBP4", "CRBN", "VHL"]:
        if ge_cols.get(g):
            ge_sub[f"{g}_24Q4_GE"] = ge_df[ge_cols[g]]
    ge_sub.index.name = "ModelID"
    ge_sub = ge_sub.reset_index()

    ex_sub = pd.DataFrame(index=expr_df.index)
    for g, col in ex_cols.items():
        if col:
            ex_sub[f"{g}_Expr_Log2TPM1"] = expr_df[col]
    ex_sub.index.name = "ModelID"
    ex_sub = ex_sub.reset_index()

    base = pd.merge(ot_df, ge_sub, on="ModelID", how="outer")
    base = pd.merge(
        base,
        mod_df[[
            "ModelID", "PatientID", "CellLineName", "OncotreeLineage",
            "OncotreePrimaryDisease", "OncotreeSubtype", "GrowthPattern", "ModelType",
        ]],
        on="ModelID",
        how="left",
    )
    base = pd.merge(base, ex_sub, on="ModelID", how="left")

    # Reconcile display names, lineage, culture class, and donor cluster IDs
    base["Display_Name"] = base["CellLineName"].fillna(base["OT_CellLineName"]).fillna(base["ModelID"])
    base["Primary_Disease"] = base["OncotreePrimaryDisease"].fillna(base["OT_Disease"]).fillna("Unknown")
    base["Lineage"] = base["OncotreeLineage"].fillna(base["OT_Tissue"]).fillna("Unknown")
    base["Is_HCM_3D_Organoid"] = base["Display_Name"].astype(str).str.startswith("HCM-")
    base["In_DepMap_24Q4"] = base["EZH2_24Q4_GE"].notna()
    base["In_OT_26_12"] = base["OT_26_12_GE"].notna()
    base["Culture_Class"] = np.where(
        base["Is_HCM_3D_Organoid"],
        "3D_HCM_Organoid",
        np.where(
            base["GrowthPattern"] == "Dome",
            "3D_NonHCM_Dome_Organoid",
            np.where(
                base["GrowthPattern"].isin(["Adherent", "Suspension", "Mixed"]),
                "2D_" + base["GrowthPattern"].fillna(""),
                "Unknown_or_Post24Q4_NonHCM",
            ),
        ),
    )
    # Explicit donor deduplication separating Broad 24Q4 PatientID donors from post-24Q4 ModelID fallbacks
    has_pid = base["PatientID"].notna() & (base["PatientID"].astype(str).str.strip() != "")
    base["Donor_Cluster_ID"] = np.where(has_pid, base["PatientID"].astype(str), "FALLBACK_" + base["ModelID"].astype(str))
    base["Donor_Source"] = np.where(has_pid, "Broad_24Q4_PatientID", "Post_24Q4_ModelID_Fallback")

    # Annotate somatic chromatin mutations (751-aa NM_004456.5 DepMap numbering!)
    ezh2_gof_rows = muts_df[
        (muts_df["HugoSymbol"] == "EZH2")
        & muts_df["ProteinChange"].astype(str).str.contains(r"p\.(?:Y646|A682|A692)", regex=True, na=False)
    ]
    ezh2_gof_map = ezh2_gof_rows.groupby("ModelID")["ProteinChange"].apply(lambda s: ";".join(sorted(set(s)))).to_dict()
    base["EZH2_GoF_Mutation"] = base["ModelID"].map(ezh2_gof_map).fillna("")
    base["EZH2_GoF"] = base["EZH2_GoF_Mutation"] != ""

    # SMARCB1 LoF (truncating/splice mutation OR complete mRNA silencing < 1.0 log2(TPM+1))
    smarcb1_mut_ids = set(muts_df[(muts_df["HugoSymbol"] == "SMARCB1") & (muts_df["LikelyLoF"] == True)]["ModelID"])
    smarcb1_low_ids = set(ex_sub.loc[ex_sub["SMARCB1_Expr_Log2TPM1"] < 1.0, "ModelID"]) if "SMARCB1_Expr_Log2TPM1" in ex_sub.columns else set()
    base["SMARCB1_LoF_or_Null"] = base["ModelID"].isin(smarcb1_mut_ids | smarcb1_low_ids)
    for g in ["SMARCA4", "ARID1A", "KDM6A", "CREBBP", "KMT2D", "PBRM1", "BAP1"]:
        g_ids = set(muts_df[(muts_df["HugoSymbol"] == g) & (muts_df["LikelyLoF"] == True)]["ModelID"])
        base[f"{g}_LoF"] = base["ModelID"].isin(g_ids)

    # Save full merged model table (round a display copy only AFTER preserving unrounded base for donor stats!)
    base = base.sort_values(["OT_26_12_GE", "EZH2_24Q4_GE"], ascending=[True, True], na_position="last").reset_index(drop=True)
    base_out = base.copy()
    for col in [c for c in base_out.columns if c.endswith("_GE") or c.endswith("_Expr") or c.endswith("_Log2TPM1")]:
        base_out[col] = base_out[col].map(lambda v: clean_zero(v, 4))
    base_out.to_csv(BASE_DIR / "depmap_ezh2_models_summary.csv", index=False)

    # Report donor cluster audit
    n_ot = int(base["In_OT_26_12"].sum())
    n_24q4 = int(base["In_DepMap_24Q4"].sum())
    n_total_union = len(base)
    n_pid_donors_24q4 = int(base.loc[base["In_DepMap_24Q4"], "Donor_Cluster_ID"].nunique())
    n_pid_donors_ot = int(base.loc[base["In_OT_26_12"] & (base["Donor_Source"] == "Broad_24Q4_PatientID"), "Donor_Cluster_ID"].nunique())
    n_fb_ot = int(base.loc[base["In_OT_26_12"] & (base["Donor_Source"] == "Post_24Q4_ModelID_Fallback"), "Donor_Cluster_ID"].nunique())
    print(f"Models: Union={n_total_union}, OT_26_12={n_ot} (ess<-0.5: {(base['OT_26_12_GE']<-0.5).sum()}), DepMap_24Q4={n_24q4} (ess<-0.5: {(base['EZH2_24Q4_GE']<-0.5).sum()})")
    print(f"Donors: 24Q4 PatientID donors={n_pid_donors_24q4}; OT_26_12 clusters={n_pid_donors_ot} Broad PatientID + {n_fb_ot} Post-24Q4 ModelID fallback = {n_pid_donors_ot + n_fb_ot}")

    # 3. Donor-deduplicated stratification table (both DepMap 24Q4 chromatin/PRC2 and OT 26.12 2D vs 3D organoids)
    d24 = base[base["In_DepMap_24Q4"]].copy()
    # Donor collapse: take median Chronos per PatientID donor, OR-combine binary mutation flags
    donor_24 = (
        d24.groupby("Donor_Cluster_ID", as_index=False)
        .agg({
            "EZH2_24Q4_GE": "median",
            "EED_24Q4_GE": "median",
            "SUZ12_24Q4_GE": "median",
            "EZH1_24Q4_GE": "median",
            "CRBN_24Q4_GE": "median",
            "VHL_24Q4_GE": "median",
            "OncotreeLineage": lambda s: s.mode().iloc[0] if len(s.mode()) else "Unknown",
            "OncotreePrimaryDisease": lambda s: s.mode().iloc[0] if len(s.mode()) else "Unknown",
            "GrowthPattern": lambda s: s.mode().iloc[0] if len(s.mode()) else "Unknown",
            "EZH2_GoF": "max",
            "SMARCB1_LoF_or_Null": "max",
            "SMARCA4_LoF": "max",
            "ARID1A_LoF": "max",
            "KDM6A_LoF": "max",
            "CREBBP_LoF": "max",
            "KMT2D_LoF": "max",
            "ModelID": "count",
        })
        .rename(columns={"ModelID": "Models_In_Donor"})
    )

    strata_defs_24: list[tuple[str, str, pd.Series]] = [
        ("PanCancer_All_Donors", "DepMap_24Q4_Donor", pd.Series(True, index=donor_24.index)),
        ("EZH2_GoF_Lymphoid", "DepMap_24Q4_Donor", donor_24["EZH2_GoF"] & (donor_24["OncotreeLineage"] == "Lymphoid")),
        ("EZH2_GoF_NonLymphoid", "DepMap_24Q4_Donor", donor_24["EZH2_GoF"] & (donor_24["OncotreeLineage"] != "Lymphoid")),
        ("Lymphoid_EZH2_WT", "DepMap_24Q4_Donor", (~donor_24["EZH2_GoF"]) & (donor_24["OncotreeLineage"] == "Lymphoid")),
        ("SMARCB1_Null_Rhabdoid_ATRT_ES", "DepMap_24Q4_Donor", donor_24["SMARCB1_LoF_or_Null"] & donor_24["OncotreePrimaryDisease"].isin(["Rhabdoid Cancer", "Embryonal Tumor", "Epithelioid Sarcoma"])),
        ("SMARCB1_LoF_All_Lineages", "DepMap_24Q4_Donor", donor_24["SMARCB1_LoF_or_Null"]),
        ("SMARCA4_LoF", "DepMap_24Q4_Donor", donor_24["SMARCA4_LoF"]),
        ("ARID1A_LoF", "DepMap_24Q4_Donor", donor_24["ARID1A_LoF"]),
        ("KDM6A_LoF", "DepMap_24Q4_Donor", donor_24["KDM6A_LoF"]),
        ("CREBBP_LoF", "DepMap_24Q4_Donor", donor_24["CREBBP_LoF"]),
        ("KMT2D_LoF", "DepMap_24Q4_Donor", donor_24["KMT2D_LoF"]),
        ("Prostate_2D", "DepMap_24Q4_Donor", donor_24["OncotreeLineage"] == "Prostate"),
        ("SCLC_2D", "DepMap_24Q4_Donor", donor_24["OncotreePrimaryDisease"].astype(str).str.contains("Small Cell Lung", case=False, na=False)),
        ("CRC_2D_DepMap24Q4", "DepMap_24Q4_Donor", donor_24["OncotreePrimaryDisease"].astype(str).str.contains("Colorectal", case=False, na=False)),
        ("Suspension_2D_All", "DepMap_24Q4_Donor", donor_24["GrowthPattern"] == "Suspension"),
        ("Adherent_2D_All", "DepMap_24Q4_Donor", donor_24["GrowthPattern"] == "Adherent"),
    ]

    lin_rows: list[dict[str, Any]] = []
    for name, source, mask in strata_defs_24:
        sub = donor_24[mask]
        rest = donor_24[~mask]
        ez = sub["EZH2_24Q4_GE"].dropna().to_numpy()
        ez_r = rest["EZH2_24Q4_GE"].dropna().to_numpy()
        ee = sub["EED_24Q4_GE"].dropna().to_numpy()
        su = sub["SUZ12_24Q4_GE"].dropna().to_numpy()
        ez1 = sub["EZH1_24Q4_GE"].dropna().to_numpy()
        mw_p = float(mannwhitneyu(ez, ez_r, alternative="two-sided").pvalue) if len(ez) >= 2 and len(ez_r) >= 2 else np.nan
        fish_p = (
            float(fisher_exact([[int(np.sum(ez < -0.5)), int(np.sum(ez >= -0.5))], [int(np.sum(ez_r < -0.5)), int(np.sum(ez_r >= -0.5))]]).pvalue)
            if len(ez) >= 2 and len(ez_r) >= 2
            else np.nan
        )
        cd = cliffs_delta(ez, ez_r) if len(ez) >= 2 and len(ez_r) >= 2 else np.nan
        w_eed = float(wilcoxon(sub["EZH2_24Q4_GE"], sub["EED_24Q4_GE"]).pvalue) if len(sub) >= 6 else np.nan
        w_suz = float(wilcoxon(sub["EZH2_24Q4_GE"], sub["SUZ12_24Q4_GE"]).pvalue) if len(sub) >= 6 else np.nan
        lin_rows.append({
            "Stratum": name,
            "Dataset": source,
            "N_Donors_or_Models": len(sub),
            "EZH2_Median_GE": clean_zero(np.median(ez), 4) if len(ez) else np.nan,
            "EZH2_IQR_GE": clean_zero(np.percentile(ez, 75) - np.percentile(ez, 25), 4) if len(ez) else np.nan,
            "EZH2_Essential_N": int(np.sum(ez < -0.5)),
            "EZH2_Essential_Pct": clean_zero(100.0 * np.mean(ez < -0.5), 2) if len(ez) else np.nan,
            "EED_Median_GE": clean_zero(np.median(ee), 4) if len(ee) else np.nan,
            "EED_Essential_N": int(np.sum(ee < -0.5)),
            "SUZ12_Median_GE": clean_zero(np.median(su), 4) if len(su) else np.nan,
            "SUZ12_Essential_N": int(np.sum(su < -0.5)),
            "EZH1_Median_GE": clean_zero(np.median(ez1), 4) if len(ez1) else np.nan,
            "Cliffs_Delta_vs_Rest": clean_zero(cd, 4),
            "MW_P_vs_Rest": mw_p,
            "Fisher_P_EssRate_vs_Rest": fish_p,
            "Wilcoxon_P_EZH2_vs_EED": w_eed,
            "Wilcoxon_P_EZH2_vs_SUZ12": w_suz,
        })

    # Also record unrounded model-level Pan-Cancer sensitivity row (explicitly labeled DepMap_24Q4_Model)
    ez_m = d24["EZH2_24Q4_GE"].dropna().to_numpy()
    ee_m = d24["EED_24Q4_GE"].dropna().to_numpy()
    su_m = d24["SUZ12_24Q4_GE"].dropna().to_numpy()
    ez1_m = d24["EZH1_24Q4_GE"].dropna().to_numpy()
    lin_rows.append({
        "Stratum": "PanCancer_All_Models_Sensitivity",
        "Dataset": "DepMap_24Q4_Model",
        "N_Donors_or_Models": len(d24),
        "EZH2_Median_GE": clean_zero(np.median(ez_m), 4),
        "EZH2_IQR_GE": clean_zero(np.percentile(ez_m, 75) - np.percentile(ez_m, 25), 4),
        "EZH2_Essential_N": int(np.sum(ez_m < -0.5)),
        "EZH2_Essential_Pct": clean_zero(100.0 * np.mean(ez_m < -0.5), 2),
        "EED_Median_GE": clean_zero(np.median(ee_m), 4),
        "EED_Essential_N": int(np.sum(ee_m < -0.5)),
        "SUZ12_Median_GE": clean_zero(np.median(su_m), 4),
        "SUZ12_Essential_N": int(np.sum(su_m < -0.5)),
        "EZH1_Median_GE": clean_zero(np.median(ez1_m), 4),
        "Cliffs_Delta_vs_Rest": np.nan,
        "MW_P_vs_Rest": np.nan,
        "Fisher_P_EssRate_vs_Rest": np.nan,
        "Wilcoxon_P_EZH2_vs_EED": float(wilcoxon(d24["EZH2_24Q4_GE"], d24["EED_24Q4_GE"]).pvalue),
        "Wilcoxon_P_EZH2_vs_SUZ12": float(wilcoxon(d24["EZH2_24Q4_GE"], d24["SUZ12_24Q4_GE"]).pvalue),
    })

    # Add Open Targets 26.12 3D HCM Organoid vs strictly separated 2D culture comparisons
    # (explicitly excluding documented Dome organoids such as ACH-002839, Mixed, Unknown, and missing GrowthPattern from the 2D comparator!)
    ot_only = base[base["In_OT_26_12"]].copy()
    ot_donor = (
        ot_only.groupby("Donor_Cluster_ID", as_index=False)
        .agg({
            "OT_26_12_GE": "median",
            "Is_HCM_3D_Organoid": "max",
            "Primary_Disease": "first",
            "GrowthPattern": lambda s: s.mode().iloc[0] if len(s.dropna()) else "Missing",
            "Culture_Class": lambda s: s.mode().iloc[0] if len(s.dropna()) else "Unknown_or_Post24Q4_NonHCM",
        })
    )
    ot_crc = ot_donor[ot_donor["Primary_Disease"].astype(str).str.contains("Colorectal", case=False, na=False)]
    ot_2d_all = ot_donor[(~ot_donor["Is_HCM_3D_Organoid"]) & (ot_donor["GrowthPattern"].isin(["Adherent", "Suspension"]))]
    ot_dome_nonhcm = ot_donor[(~ot_donor["Is_HCM_3D_Organoid"]) & (ot_donor["GrowthPattern"] == "Dome")]
    ot_crc_2d_adh = ot_crc[(~ot_crc["Is_HCM_3D_Organoid"]) & (ot_crc["GrowthPattern"] == "Adherent")]
    for label, sub_ot, ref_ot in [
        ("3D_HCM_Organoids_All_OT2612", ot_donor[ot_donor["Is_HCM_3D_Organoid"]], ot_2d_all),
        ("2D_Known_Adherent_Suspension_All_OT2612", ot_2d_all, ot_donor[ot_donor["Is_HCM_3D_Organoid"]]),
        ("3D_NonHCM_Dome_Organoids_All_OT2612", ot_dome_nonhcm, ot_2d_all),
        ("NonHCM_All_Models_Sensitivity_OT2612", ot_donor[~ot_donor["Is_HCM_3D_Organoid"]], ot_donor[ot_donor["Is_HCM_3D_Organoid"]]),
        ("3D_HCM_Colorectal_Organoids_OT2612", ot_crc[ot_crc["Is_HCM_3D_Organoid"]], ot_crc_2d_adh),
        ("2D_Adherent_Colorectal_Lines_OT2612", ot_crc_2d_adh, ot_crc[ot_crc["Is_HCM_3D_Organoid"]]),
        ("NonHCM_Colorectal_All_Sensitivity_OT2612", ot_crc[~ot_crc["Is_HCM_3D_Organoid"]], ot_crc[ot_crc["Is_HCM_3D_Organoid"]]),
    ]:
        ez = sub_ot["OT_26_12_GE"].dropna().to_numpy()
        ez_r = ref_ot["OT_26_12_GE"].dropna().to_numpy()
        mw_p = float(mannwhitneyu(ez, ez_r, alternative="two-sided").pvalue)
        fish_p = float(fisher_exact([[int(np.sum(ez < -0.5)), int(np.sum(ez >= -0.5))], [int(np.sum(ez_r < -0.5)), int(np.sum(ez_r >= -0.5))]]).pvalue)
        cd = cliffs_delta(ez, ez_r)
        lin_rows.append({
            "Stratum": label,
            "Dataset": "OpenTargets_26_12_DonorCluster",
            "N_Donors_or_Models": len(sub_ot),
            "EZH2_Median_GE": clean_zero(np.median(ez), 4),
            "EZH2_IQR_GE": clean_zero(np.percentile(ez, 75) - np.percentile(ez, 25), 4),
            "EZH2_Essential_N": int(np.sum(ez < -0.5)),
            "EZH2_Essential_Pct": clean_zero(100.0 * np.mean(ez < -0.5), 2),
            "EED_Median_GE": np.nan,
            "EED_Essential_N": np.nan,
            "SUZ12_Median_GE": np.nan,
            "SUZ12_Essential_N": np.nan,
            "EZH1_Median_GE": np.nan,
            "Cliffs_Delta_vs_Rest": clean_zero(cd, 4),
            "MW_P_vs_Rest": mw_p,
            "Fisher_P_EssRate_vs_Rest": fish_p,
            "Wilcoxon_P_EZH2_vs_EED": np.nan,
            "Wilcoxon_P_EZH2_vs_SUZ12": np.nan,
        })

    lin_df = pd.DataFrame(lin_rows)
    valid_p = lin_df["MW_P_vs_Rest"].notna()
    lin_df.loc[valid_p, "BH_FDR_q_vs_Rest"] = multipletests(lin_df.loc[valid_p, "MW_P_vs_Rest"], method="fdr_bh")[1]
    lin_df.to_csv(BASE_DIR / "depmap_ezh2_lineage_summary.csv", index=False)

    # 4. PRISM 24Q2 5-day pharmacological concordance vs 21-day CRISPR Chronos
    comp_df = pd.read_csv(
        download_if_missing(
            "Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv",
            DEPMAP_24Q4_FILES["Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv"],
        )
    )
    prism_mat = pd.read_csv(
        download_if_missing(
            "Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv",
            DEPMAP_24Q4_FILES["Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv"],
        ),
        index_col=0,
    )
    ezh2_col = ge_cols["EZH2"]
    eed_col = ge_cols["EED"]
    susp_ids = set(mod_df.loc[mod_df["GrowthPattern"] == "Suspension", "ModelID"])
    lymph_ids = set(mod_df.loc[mod_df["OncotreeLineage"] == "Lymphoid", "ModelID"])
    ezh2_gof_ids = set(base.loc[base["EZH2_GoF"], "ModelID"])

    prism_rows: list[dict[str, Any]] = []
    for cname, role in PRISM_EZH2_COMPOUNDS:
        sub = comp_df[comp_df["Drug.Name"] == cname].drop_duplicates("IDs")
        for _, r in sub.iterrows():
            cid = r["IDs"]
            if cid not in prism_mat.index:
                continue
            s = prism_mat.loc[cid].dropna()
            common = s.index.intersection(ge_df.index)
            if len(common) < 20:
                continue
            y_viab = s.loc[common].to_numpy(dtype=float)
            x_ezh2 = ge_df.loc[common, ezh2_col].to_numpy(dtype=float)
            x_eed = ge_df.loc[common, eed_col].to_numpy(dtype=float)
            rho_ez, p_ez = spearmanr(y_viab, x_ezh2)
            rho_ee, p_ee = spearmanr(y_viab, x_eed)
            ess_mask = x_ezh2 < -0.5
            n_ess = int(np.sum(ess_mask))
            med_ess = float(np.median(y_viab[ess_mask])) if n_ess else np.nan
            med_non = float(np.median(y_viab[~ess_mask])) if (~ess_mask).sum() else np.nan
            mw_p = float(mannwhitneyu(y_viab[ess_mask], y_viab[~ess_mask]).pvalue) if n_ess >= 3 else np.nan
            n_susp = int(sum(m in susp_ids for m in common))
            n_lymph = int(sum(m in lymph_ids for m in common))
            n_gof = int(sum(m in ezh2_gof_ids for m in common))
            prism_rows.append({
                "Compound": cname,
                "BRD_ID": cid,
                "Screen": str(r.get("screen", "")),
                "Mechanism": role,
                "N_Overlap_24Q4": len(common),
                "N_EZH2_Essential": n_ess,
                "N_Suspension_Lines": n_susp,
                "N_Lymphoid_Lines": n_lymph,
                "N_EZH2_GoF_Lines": n_gof,
                "Spearman_Rho_vs_EZH2_Chronos": clean_zero(rho_ez, 4),
                "Spearman_P_vs_EZH2": p_ez,
                "Spearman_Rho_vs_EED_Chronos": clean_zero(rho_ee, 4),
                "Spearman_P_vs_EED": p_ee,
                "Median_Viab_EZH2_Ess": clean_zero(med_ess, 4),
                "Median_Viab_NonEss": clean_zero(med_non, 4),
                "MW_P_Ess_vs_NonEss": mw_p,
            })
    prism_df = pd.DataFrame(prism_rows)
    prism_df["BH_FDR_q_Spearman_EZH2"] = multipletests(prism_df["Spearman_P_vs_EZH2"], method="fdr_bh")[1]
    prism_df["BH_FDR_q_MW_Ess"] = multipletests(prism_df["MW_P_Ess_vs_NonEss"], method="fdr_bh")[1]
    prism_df.to_csv(BASE_DIR / "depmap_ezh2_prism_audit.csv", index=False)

    # 5. Genome-wide & curated PRC2 co-dependencies (pan-cancer + lymphoid-only)
    ez_vec = ge_df[ezh2_col].to_numpy(dtype=float)
    lymph_idx = ge_df.index.intersection(mod_df.loc[mod_df["OncotreeLineage"] == "Lymphoid", "ModelID"])
    ez_lym = ge_df.loc[lymph_idx, ezh2_col].to_numpy(dtype=float)

    # Fast vectorized Pearson & exact genome-wide BH-FDR across ALL complete non-EZH2 genes (zero selection bias!)
    X = ge_df.to_numpy(dtype=float)
    valid_cols = np.all(np.isfinite(X), axis=0)
    X_v = X[:, valid_cols]
    col_names = np.array(ge_df.columns)[valid_cols]
    ez_c = ez_vec - ez_vec.mean()
    X_c = X_v - X_v.mean(axis=0, keepdims=True)
    denom = np.sqrt(np.sum(ez_c ** 2) * np.sum(X_c ** 2, axis=0))
    r_all = np.where(denom > 0, (ez_c @ X_c) / denom, 0.0)
    n_pan = len(ez_vec)
    r_clip = np.clip(r_all, -0.999999999999, 0.999999999999)
    t_all = r_clip * np.sqrt((n_pan - 2.0) / np.maximum(1e-15, 1.0 - r_clip ** 2))
    p_all_gw = 2.0 * student_t.sf(np.abs(t_all), df=n_pan - 2)
    is_self = np.array([cn == ezh2_col for cn in col_names])
    p_all_gw[is_self] = 0.0
    # Compute genome-wide BH-FDR across all complete non-self genes (N = 17,087)
    gw_non_self = ~is_self
    n_gw_tested = int(np.sum(gw_non_self))
    q_all_gw = np.full(len(col_names), np.nan, dtype=float)
    q_all_gw[gw_non_self] = multipletests(p_all_gw[gw_non_self], method="fdr_bh")[1]
    q_all_gw[is_self] = 0.0
    gw_q_map = {col_names[i].split(" (")[0]: float(q_all_gw[i]) for i in range(len(col_names))}
    # Genome-wide rank among non-self genes
    order_all = np.argsort(-r_all)
    gw_rank_map: dict[str, int] = {}
    rk = 0
    for idx_i in order_all:
        sym_i = col_names[idx_i].split(" (")[0]
        if sym_i == "EZH2":
            gw_rank_map[sym_i] = 0
        else:
            rk += 1
            gw_rank_map[sym_i] = rk

    # Same genome-wide BH-FDR inside Lymphoid models
    X_lym = ge_df.loc[lymph_idx].to_numpy(dtype=float)
    valid_lym = np.all(np.isfinite(X_lym), axis=0)
    Xl_v = X_lym[:, valid_lym]
    col_names_l = np.array(ge_df.columns)[valid_lym]
    ezl_c = ez_lym - ez_lym.mean()
    Xl_c = Xl_v - Xl_v.mean(axis=0, keepdims=True)
    denom_l = np.sqrt(np.sum(ezl_c ** 2) * np.sum(Xl_c ** 2, axis=0))
    rl_all = np.where(denom_l > 0, (ezl_c @ Xl_c) / denom_l, 0.0)
    n_lym = len(ez_lym)
    rl_clip = np.clip(rl_all, -0.999999999999, 0.999999999999)
    tl_all = rl_clip * np.sqrt((n_lym - 2.0) / np.maximum(1e-15, 1.0 - rl_clip ** 2))
    pl_all_gw = 2.0 * student_t.sf(np.abs(tl_all), df=n_lym - 2)
    is_self_l = np.array([cn == ezh2_col for cn in col_names_l])
    ql_all_gw = np.full(len(col_names_l), np.nan, dtype=float)
    ql_all_gw[~is_self_l] = multipletests(pl_all_gw[~is_self_l], method="fdr_bh")[1]
    ql_all_gw[is_self_l] = 0.0
    gw_ql_map = {col_names_l[i].split(" (")[0]: float(ql_all_gw[i]) for i in range(len(col_names_l))}

    top_idx = order_all[:30]
    selected_syms = [col_names[i].split(" (")[0] for i in top_idx]
    for g, _ in PANEL_GENES:
        if g not in selected_syms:
            selected_syms.append(g)

    role_map = dict(PANEL_GENES)
    codep_rows: list[dict[str, Any]] = []
    for sym in selected_syms:
        col = find_col(list(ge_df.columns), sym)
        if not col:
            continue
        v_pan = ge_df[col].to_numpy(dtype=float)
        mask = np.isfinite(ez_vec) & np.isfinite(v_pan)
        pr_pan, pp_pan = pearsonr(ez_vec[mask], v_pan[mask])
        sr_pan, sp_pan = spearmanr(ez_vec[mask], v_pan[mask])

        v_lym = ge_df.loc[lymph_idx, col].to_numpy(dtype=float)
        mask_l = np.isfinite(ez_lym) & np.isfinite(v_lym)
        pr_lym, pp_lym = pearsonr(ez_lym[mask_l], v_lym[mask_l])
        sr_lym, sp_lym = spearmanr(ez_lym[mask_l], v_lym[mask_l])
        codep_rows.append({
            "Gene": sym,
            "PanCancer_GenomeWide_Rank": gw_rank_map.get(sym, np.nan),
            "Category": role_map.get(sym, "Genome_Wide_Top30_CoDep"),
            "Is_Common_Essential": sym in common_essentials,
            "GenomeWide_Genes_Tested": n_gw_tested,
            "PanCancer_N": int(mask.sum()),
            "PanCancer_Pearson_r": clean_zero(pr_pan, 4),
            "PanCancer_Pearson_p": pp_pan,
            "PanCancer_BH_FDR_q": gw_q_map.get(sym, np.nan),
            "PanCancer_Spearman_rho": clean_zero(sr_pan, 4),
            "Lymphoid_N": int(mask_l.sum()),
            "Lymphoid_Pearson_r": clean_zero(pr_lym, 4),
            "Lymphoid_Pearson_p": pp_lym,
            "Lymphoid_BH_FDR_q": gw_ql_map.get(sym, np.nan),
            "Lymphoid_Spearman_rho": clean_zero(sr_lym, 4),
            "PanCancer_Median_GE": clean_zero(np.median(v_pan[mask]), 4),
            "PanCancer_Essential_N": int(np.sum(v_pan[mask] < -0.5)),
        })
    codep_df = pd.DataFrame(codep_rows)
    codep_df = codep_df.sort_values("PanCancer_Pearson_r", ascending=False).reset_index(drop=True)
    codep_df.to_csv(BASE_DIR / "depmap_ezh2_codependencies.csv", index=False)

    # 6. E3 Ligase Asymmetry (CRBN vs VHL, donor-deduplicated) + expression check
    e3_strata = [
        ("All_EZH2_Essential_Donors", donor_24[donor_24["EZH2_24Q4_GE"] < -0.5]),
        ("Lymphoid_EZH2_Essential", donor_24[(donor_24["EZH2_24Q4_GE"] < -0.5) & (donor_24["OncotreeLineage"] == "Lymphoid")]),
        ("Lymphoid_All_Donors", donor_24[donor_24["OncotreeLineage"] == "Lymphoid"]),
        ("Rhabdoid_ATRT_ES_SMARCB1_Null", donor_24[donor_24["SMARCB1_LoF_or_Null"] & donor_24["OncotreePrimaryDisease"].isin(["Rhabdoid Cancer", "Embryonal Tumor", "Epithelioid Sarcoma"])]),
        ("Prostate_Donors", donor_24[donor_24["OncotreeLineage"] == "Prostate"]),
        ("PanCancer_All_Donors", donor_24),
    ]
    e3_rows: list[dict[str, Any]] = []
    for label, sub in e3_strata:
        crbn = sub["CRBN_24Q4_GE"].dropna().to_numpy()
        vhl = sub["VHL_24Q4_GE"].dropna().to_numpy()
        wp = float(wilcoxon(crbn, vhl).pvalue) if len(crbn) >= 5 else np.nan
        e3_rows.append({
            "Stratum": label,
            "N_Donors": len(sub),
            "CRBN_Median_GE": clean_zero(np.median(crbn), 4),
            "CRBN_Essential_N": int(np.sum(crbn < -0.5)),
            "CRBN_Essential_Pct": clean_zero(100.0 * np.mean(crbn < -0.5), 2),
            "VHL_Median_GE": clean_zero(np.median(vhl), 4),
            "VHL_Essential_N": int(np.sum(vhl < -0.5)),
            "VHL_Essential_Pct": clean_zero(100.0 * np.mean(vhl < -0.5), 2),
            "Paired_Wilcoxon_P": wp,
            "Caveat": "VHL is a 2D-normoxia HIF1a-stabilization common essential (CRISPRInferredCommonEssentials=True); evaluate both CRBN and VHL scaffolds.",
        })
    e3_df = pd.DataFrame(e3_rows)
    e3_df.to_csv(BASE_DIR / "depmap_ezh2_e3_asymmetry.csv", index=False)

    # 7. EZH1 paralog expression buffering correlation summary
    common_ge_ex = ge_df.index.intersection(expr_df.index)
    gap_eed = ge_df.loc[common_ge_ex, ezh2_col] - ge_df.loc[common_ge_ex, eed_col]
    ezh1_ex = expr_df.loc[common_ge_ex, ex_cols["EZH1"]]
    ezh2_ex = expr_df.loc[common_ge_ex, ex_cols["EZH2"]]
    eed_ess_idx = common_ge_ex[ge_df.loc[common_ge_ex, eed_col] < -0.5]
    expr_rows = [
        ("EZH2_mRNA_vs_EZH2_Chronos_All", len(common_ge_ex), *spearmanr(ezh2_ex, ge_df.loc[common_ge_ex, ezh2_col])),
        ("EZH1_mRNA_vs_EZH2_Chronos_All", len(common_ge_ex), *spearmanr(ezh1_ex, ge_df.loc[common_ge_ex, ezh2_col])),
        ("EZH1_mRNA_vs_EZH2_minus_EED_Gap_All", len(common_ge_ex), *spearmanr(ezh1_ex, gap_eed)),
        ("EZH1_mRNA_vs_EZH2_minus_EED_Gap_EED_Ess", len(eed_ess_idx), *spearmanr(expr_df.loc[eed_ess_idx, ex_cols["EZH1"]], gap_eed.loc[eed_ess_idx])),
    ]
    expr_corr_df = pd.DataFrame(
        [{"Test": t, "N_Models": n, "Spearman_rho": clean_zero(r, 4), "Spearman_p": p} for t, n, r, p in expr_rows]
    )
    expr_corr_df.to_csv(BASE_DIR / "depmap_ezh2_expression_correlation.csv", index=False)

    print("\n--- Top 10 EZH2 Pan-Cancer Co-Dependencies ---")
    print(codep_df[["Gene", "PanCancer_Pearson_r", "PanCancer_BH_FDR_q", "Lymphoid_Pearson_r", "PanCancer_Essential_N"]].head(10).to_string(index=False))
    print("\n--- Lineage & 3D Organoid Stratification Summary ---")
    print(lin_df[["Stratum", "N_Donors_or_Models", "EZH2_Median_GE", "EZH2_Essential_N", "EZH2_Essential_Pct", "EED_Median_GE", "SUZ12_Median_GE", "MW_P_vs_Rest"]].to_string(index=False))
    print("\n--- PRISM 24Q2 5-Day Viability Audit (All 12 Compounds) ---")
    print(prism_df[["Compound", "Screen", "N_Overlap_24Q4", "N_EZH2_Essential", "N_Suspension_Lines", "Spearman_Rho_vs_EZH2_Chronos", "BH_FDR_q_Spearman_EZH2", "MW_P_Ess_vs_NonEss"]].to_string(index=False))
    print("\n--- E3 Ligase Asymmetry ---")
    print(e3_df[["Stratum", "N_Donors", "CRBN_Median_GE", "CRBN_Essential_N", "VHL_Median_GE", "VHL_Essential_N", "Paired_Wilcoxon_P"]].to_string(index=False))


if __name__ == "__main__":
    main()
