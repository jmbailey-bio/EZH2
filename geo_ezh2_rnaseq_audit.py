#!/usr/bin/env python3
"""Eight-Cohort Human EZH2/PRC2 Bulk RNA-seq Atlas (19 Contrasts, 91 Unique
Analyzed Profiles) & Verbatim Empirical Calibration of Five Zero-Shot
CellGemma Perturbation Runs in KARPAS-422 (EZH2-Y646N) DLBCL.

Primary human NCBI GEO bulk RNA-seq cohorts uniformly reanalyzed:
  1. GSE281570 (PMID: 42314051): KARPAS-422 (EZH2-Y646N) DLBCL xenografts
     treated with allosteric EZH2/PRC2 inhibitor C36 vs vehicle (raw counts, n=6).
  2. GSE286456 (PMID: 41663271): KARPAS-422 (EZH2-Y646N) DLBCL genetic
     shEZH2 knockdown and delta-SBD vs EZH2-GOF rescue (Subread raw counts, n=9).
  3. GSE232612 (PMID: 38229201): WSU-DLCL2 (EZH2-Y646F) DLBCL treated with
     allosteric EED inhibitor MAK683 vs DMSO in vitro & in vivo (FPKM, n=12).
  4. GSE213845 (PMID: 38315003): G-401 (SMARCB1-null rhabdoid) treated with
     tazemetostat vs DMSO in safe-harbor WT control and engineered biallelic
     RB1-knockout tazemetostat-resistant clones E1/F2 (DESeq2 peak-normalized
     counts, n=18).
  5. GSE298094 (PMID: 41501210): VCaP and 22Rv1 CRPC prostate cancer (48h, 1 uM)
     head-to-head EZH2-VHL PROTAC-6272 vs VHL-inactive control 6286 vs catalytic
     tazemetostat (EPZ-6438) vs DMSO (integer raw counts, n=24).
  6. GSE270769 (PMID: 39112519): T47D-TR breast cancer EZH2-CRBN PROTAC MS177
     vs inactive CRBN-control MS177N1 (48h, 0.125% DMSO) and separate catalytic
     EPZ-6438 (30h, 0.05% DMSO) contrasts (contrast-specific DESeq2 VST
     matrices; mean VST deltas, not literal raw log2FC; n=10 unique profiles).
  7. GSE329205 (PMID: 41659399, bioRxiv Jan 2026): NCI-H146 SCLC treated with
     dual EZH1/2 inhibitor valemetostat (2.5 uM, 9d) vs vehicle (STAR-Salmon
     raw counts, n=6).
  8. GSE270683 (Daiichi Sankyo, submitted 2024 / released Jun 2026): Primary
     healthy-donor marrow CD34+-derived human megakaryocytes (n=3 paired donors)
     treated with valemetostat (1 uM, 7d) vs DMSO (RSEM expected counts, n=6).

Methodological Rigor:
  - For EVERY raw-count cohort, 100% of raw deposited reads (including unmapped
    or unnamed features) are summed into the full-library CPM denominator BEFORE
    gene-symbol mapping or expression filtering (mean CPM >= 1.0).
  - Pre-logged VSD matrices (GSE270769) are verified for scale to avoid double-log.
  - Both panel-level BH-FDR (q_panel) and genome-wide BH-FDR (q_global) are
    reported explicitly and separately.
  - All five verbatim archived CellGemma runs are audited for sign-collapse,
    ribosomal (+RPL/+RPS) inflation, prompt echoing, malformed tokens, same-run
    opposing-sign conflicts, and BH-FDR empirical sign concordance before and
    after stripping ribosomal + prompt-echo tokens.
"""

from __future__ import annotations

import gzip
import json
import re
import tarfile
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact, hypergeom, ttest_ind, ttest_rel
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
GEO_DIR = BASE_DIR / ".cache" / "geo"
DEPMAP_DIR = BASE_DIR / ".cache" / "depmap"
GEO_DIR.mkdir(parents=True, exist_ok=True)
CG_JSON = BASE_DIR / "cellgemma_ezh2_predictions.json"

GEO_URLS: dict[str, str] = {
    "GSE281570_DEG_TH-V.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281570/suppl/GSE281570_DEG_TH-V.csv.gz",
    "GSE286456_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE286nnn/GSE286456/suppl/GSE286456_RAW.tar",
    "GSE232612_WSU-vitro-FPKM.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232612/suppl/GSE232612_WSU-vitro-FPKM.csv.gz",
    "GSE232612_WSU-vivo-FPKM.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE232nnn/GSE232612/suppl/GSE232612_WSU-vivo-FPKM.csv.gz",
    "GSE213845_Table_DESeq2_AllNormalizedCounts_PeakNorm.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213845/suppl/GSE213845_Table_DESeq2_AllNormalizedCounts_PeakNorm.txt.gz",
    "GSE298094_MR647_MR658_raw_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE298nnn/GSE298094/suppl/GSE298094_MR647_MR658_raw_counts.csv.gz",
    "GSE298094_MR667_MR678_raw_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE298nnn/GSE298094/suppl/GSE298094_MR667_MR678_raw_counts.csv.gz",
    "GSE270769_T47DTR_MS177_vs_DMSO_DGEcount_vsdDESeq.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270769/suppl/GSE270769_T47DTR_MS177_vs_DMSO_DGEcount_vsdDESeq.tsv.gz",
    "GSE270769_T47DTR_MS177N1_vs_DMSO_DGEcount_vsdDESeq.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270769/suppl/GSE270769_T47DTR_MS177N1_vs_DMSO_DGEcount_vsdDESeq.tsv.gz",
    "GSE270769_T47DTR_EPZ6438_vs_DMSO_DGEcount_vsdDESeq.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270769/suppl/GSE270769_T47DTR_EPZ6438_vs_DMSO_DGEcount_vsdDESeq.tsv.gz",
    "GSE329205_H146_STAR_salmon_gene_counts.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE329nnn/GSE329205/suppl/GSE329205_H146_STAR_salmon_gene_counts.tsv.gz",
    "GSE270683_RAW.tar": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270683/suppl/GSE270683_RAW.tar",
}

SENTINEL_GENES: list[str] = [
    "EZH2", "EED", "SUZ12", "EZH1",
    "CDKN1A", "CDKN2A", "TXNIP", "PRDM1", "IRF4", "BCL6", "BCL2",
    "MYC", "E2F1", "FOXM1", "MKI67", "TOP2A", "CCND2",
    "HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "NLRC5", "CIITA",
    "STAT1", "IRF1", "CXCL10", "ISG15",
    "AR", "KLK3", "PF4", "PPBP",
    "RPL13A", "RPS27",
]

RIBO_RE = re.compile(r"^(RPL|RPS|MRPL|MRPS)\d*[A-Z0-9]*$")


def clean_zero(val: float, ndigits: int = 4) -> float:
    if pd.isna(val):
        return np.nan
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def download_geo_if_missing(fname: str) -> Path:
    dest = GEO_DIR / fname
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    req = urllib.request.Request(GEO_URLS[fname], headers={"User-Agent": "EZH2-Translational-Study/1.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, open(dest, "wb") as out:
        out.write(resp.read())
    return dest


def load_entrez_to_symbol() -> dict[str, str]:
    """Build or reload cached human Entrez->Symbol mapping without runtime network calls."""
    cache_p = GEO_DIR / "entrez_to_symbol_cache.json"
    if cache_p.exists() and cache_p.stat().st_size > 1000:
        return json.loads(cache_p.read_text(encoding="utf-8"))
    mapping: dict[str, str] = {}
    for fn in ["CRISPRGeneEffect.csv", "OmicsExpressionProteinCodingGenesTPMLogp1.csv"]:
        p = DEPMAP_DIR / fn
        if p.exists():
            cols = pd.read_csv(p, nrows=0).columns[1:]
            for c in cols:
                if " (" in c and c.endswith(")"):
                    sym, eid = c[:-1].rsplit(" (", 1)
                    mapping[eid.strip()] = sym.strip()
    cache_p.write_text(json.dumps(mapping, sort_keys=True), encoding="utf-8")
    return mapping


def raw_counts_to_log2_cpm_and_mean_cpm(counts_df: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    """Sum 100% of raw deposited reads BEFORE symbol mapping or expression filtering."""
    mat = counts_df.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    lib_sizes = mat.sum(axis=0).replace(0.0, np.nan)
    cpm = mat.div(lib_sizes, axis=1) * 1e6
    log2_cpm = np.log2(cpm + 1.0)
    mean_cpm = cpm.mean(axis=1)
    return log2_cpm, mean_cpm


def dedup_by_symbol(
    log2_df: pd.DataFrame,
    symbols: pd.Series,
    linear_mean: pd.Series | None = None,
) -> tuple[pd.DataFrame, pd.Series]:
    """Deterministically deduplicate gene symbols by highest mean abundance."""
    work = log2_df.copy()
    work.insert(0, "_SYM", symbols.astype(str).str.strip())
    work["_LIN"] = linear_mean.to_numpy(dtype=float) if linear_mean is not None else (2.0 ** log2_df.mean(axis=1).to_numpy(dtype=float) - 1.0)
    work = work[(work["_SYM"] != "") & (work["_SYM"] != "nan") & (work["_SYM"] != "None")]
    work = work.sort_values(["_SYM", "_LIN"], ascending=[True, False]).drop_duplicates("_SYM", keep="first")
    lin_out = work.set_index("_SYM")["_LIN"]
    mat_out = work.set_index("_SYM").drop(columns=["_LIN"])
    mat_out.index.name = "Gene"
    return mat_out, lin_out


def run_de_contrast(
    log2_df: pd.DataFrame,
    linear_mean: pd.Series,
    treated_cols: list[str],
    control_cols: list[str],
    min_linear_mean: float = 1.0,
    is_vsd: bool = False,
    paired: bool = False,
) -> pd.DataFrame:
    """Compute log2FC, two-sided Welch (or paired) t-test, and genome-wide BH-FDR."""
    t_mat = log2_df[treated_cols].to_numpy(dtype=np.float64)
    c_mat = log2_df[control_cols].to_numpy(dtype=np.float64)
    mean_t = np.mean(t_mat, axis=1)
    mean_c = np.mean(c_mat, axis=1)
    lfc = mean_t - mean_c

    if is_vsd:
        expr_mask = np.isfinite(mean_t) & np.isfinite(mean_c)
    else:
        sub_lin = linear_mean.reindex(log2_df.index).to_numpy(dtype=np.float64)
        expr_mask = np.isfinite(sub_lin) & (sub_lin >= min_linear_mean)

    # Compute p-values on expressed genes
    pvals = np.full(len(log2_df), np.nan, dtype=np.float64)
    idx_exp = np.where(expr_mask)[0]
    if paired:
        _, p_sub = ttest_rel(t_mat[idx_exp], c_mat[idx_exp], axis=1, nan_policy="omit")
    else:
        _, p_sub = ttest_ind(t_mat[idx_exp], c_mat[idx_exp], axis=1, equal_var=False, nan_policy="omit")
    p_sub = np.where(np.isfinite(p_sub), p_sub, 1.0)
    pvals[idx_exp] = p_sub

    q_global = np.full(len(log2_df), np.nan, dtype=np.float64)
    if len(idx_exp) > 0:
        q_global[idx_exp] = multipletests(p_sub, method="fdr_bh")[1]

    out = pd.DataFrame({
        "Gene": log2_df.index.astype(str),
        "Mean_Treated_Log2": mean_t,
        "Mean_Control_Log2": mean_c,
        "Mean_Linear_Abundance": linear_mean.reindex(log2_df.index).to_numpy(dtype=np.float64),
        "Expressed_Filter_Pass": expr_mask,
        "log2FC": lfc,
        "p_value": pvals,
        "q_global": q_global,
    }).set_index("Gene")
    return out


def parse_cellgemma_runs() -> tuple[pd.DataFrame, dict[str, dict[str, Any]]]:
    cg = json.loads(CG_JSON.read_text(encoding="utf-8"))
    qc_rows: list[dict[str, Any]] = []
    parsed: dict[str, dict[str, Any]] = {}

    for run in cg["runs"]:
        rid = run["run_id"]
        src_set = {str(g).strip().upper() for g in run.get("source_genes", [])}
        raw_lines = [ln.strip() for ln in run["raw_output"].splitlines() if ln.strip()]
        tok_line = raw_lines[-1]
        toks = tok_line.split()

        pos_seq: list[str] = []
        neg_seq: list[str] = []
        malformed: list[str] = []
        first_sign: dict[str, int] = {}
        conflicts: set[str] = set()

        for tok in toks:
            if tok.startswith("+") and len(tok) > 1:
                g = tok[1:].upper()
                pos_seq.append(g)
                if g in first_sign and first_sign[g] != 1:
                    conflicts.add(g)
                elif g not in first_sign:
                    first_sign[g] = 1
            elif tok.startswith("-") and len(tok) > 1:
                g = tok[1:].upper()
                neg_seq.append(g)
                if g in first_sign and first_sign[g] != -1:
                    conflicts.add(g)
                elif g not in first_sign:
                    first_sign[g] = -1
            else:
                malformed.append(tok)

        top50 = toks[:50]
        ribo_top50_pos = sum(1 for t in top50 if t.startswith("+") and bool(RIBO_RE.match(t[1:].upper())))
        ribo_all_pos = sum(1 for g in pos_seq if bool(RIBO_RE.match(g)))
        ribo_uniq_pos = sum(1 for g in set(pos_seq) if bool(RIBO_RE.match(g)))
        ribo_all_neg = sum(1 for g in neg_seq if bool(RIBO_RE.match(g)))
        echo_all = sum(1 for t in toks if len(t) > 1 and t[1:].upper() in src_set)
        pos_frac = len(pos_seq) / max(1, len(pos_seq) + len(neg_seq))

        # Deduplicated directional call maps: Raw (conflict-excluded), NoRibo, NoRibo+NoEcho
        raw_map = {g: s for g, s in first_sign.items() if g not in conflicts}
        noribo_map = {g: s for g, s in raw_map.items() if not bool(RIBO_RE.match(g))}
        clean_map = {g: s for g, s in noribo_map.items() if g not in src_set}

        if pos_frac >= 0.80 or pos_frac <= 0.20:
            pathology = "Severe_Positive_Sign_Collapse"
        elif ribo_uniq_pos >= 25:
            pathology = "Ribosomal_Attractor_Up_Inflation"
        else:
            pathology = "Balanced"

        qc_rows.append({
            "Run_ID": rid,
            "Perturbation": run["perturbation"],
            "Total_Tokens": len(toks),
            "Positive_Tokens": len(pos_seq),
            "Negative_Tokens": len(neg_seq),
            "Positive_Fraction": clean_zero(pos_frac, 4),
            "Malformed_Tokens": len(malformed),
            "Unique_Positive": len(set(pos_seq)),
            "Unique_Negative": len(set(neg_seq)),
            "Opposing_Sign_Conflicts": len(conflicts),
            "Top50_Positive_Ribosomal": ribo_top50_pos,
            "All_Positive_Ribosomal": ribo_all_pos,
            "Unique_Positive_Ribosomal": ribo_uniq_pos,
            "Unique_Positive_Ribosomal_Pct": clean_zero(100.0 * ribo_uniq_pos / max(1, len(set(pos_seq))), 2),
            "All_Negative_Ribosomal": ribo_all_neg,
            "Source_Prompt_Echo_Tokens": echo_all,
            "Clean_Deconflicted_Genes": len(clean_map),
            "Primary_Pathology": pathology,
        })
        parsed[rid] = {
            "raw": raw_map,
            "noribo": noribo_map,
            "clean": clean_map,
        }
    return pd.DataFrame(qc_rows), parsed


def main() -> None:
    print("=== Pillar 2: 8-Cohort Human EZH2/PRC2 Bulk RNA-seq Atlas & CellGemma Audit ===")
    entrez2sym = load_entrez_to_symbol()

    # Load GENCODE Ensembl->Symbol dictionary from GSE329205 (62,703 features, offline reproducible)
    g329_p = download_geo_if_missing("GSE329205_H146_STAR_salmon_gene_counts.tsv.gz")
    df329_raw = pd.read_csv(g329_p, sep="\t")
    ens2sym = dict(zip(df329_raw["gene_id"].astype(str).str.split(".").str[0], df329_raw["gene_name"].astype(str)))

    contrasts: list[dict[str, Any]] = []
    de_tables: dict[str, pd.DataFrame] = {}

    def register_contrast(
        cid: str,
        gse: str,
        pmid: str,
        model: str,
        modality: str,
        arm: str,
        scale_note: str,
        n_treat: int,
        n_ctrl: int,
        raw_total_features: int,
        de_df: pd.DataFrame,
        treated_samples: list[str],
        control_samples: list[str],
    ) -> None:
        de_tables[cid] = de_df
        exp_df = de_df[de_df["Expressed_Filter_Pass"]]
        n_exp = len(exp_df)
        sig_q05 = int((exp_df["q_global"] < 0.05).sum())
        sig_up = int(((exp_df["q_global"] < 0.05) & (exp_df["log2FC"] >= 0.5)).sum())
        sig_dn = int(((exp_df["q_global"] < 0.05) & (exp_df["log2FC"] <= -0.5)).sum())
        nom_p05 = int(((exp_df["p_value"] < 0.05) & (exp_df["log2FC"].abs() >= 0.5)).sum())
        contrasts.append({
            "Contrast_ID": cid,
            "GSE": gse,
            "PMID": pmid,
            "Cell_Model": model,
            "Drug_Modality": modality,
            "Comparison": arm,
            "Normalization": scale_note,
            "N_Treated": n_treat,
            "N_Control": n_ctrl,
            "Raw_Deposited_Features": raw_total_features,
            "Expressed_Genes_Tested": n_exp,
            "DEGs_qGlobal_lt_0_05": sig_q05,
            "DEGs_qGlobal_0_05_Up_ge_0_5": sig_up,
            "DEGs_qGlobal_0_05_Dn_le_neg0_5": sig_dn,
            "DEGs_p_0_05_absLFC_ge_0_5": nom_p05,
            "Samples_Used": ";".join(treated_samples + control_samples),
        })

    # --- Cohort 1: GSE281570 (KARPAS-422 xenografts, PRC2 allosteric inhibitor C36 vs Vehicle, raw counts) ---
    df281 = pd.read_csv(download_geo_if_missing("GSE281570_DEG_TH-V.csv.gz"))
    c281_cols = ["C36-TH-1", "C36-TH-2", "C36-TH-3", "C36-V-1", "C36-V-2", "C36-V-3"]
    l2_281, lin_281 = raw_counts_to_log2_cpm_and_mean_cpm(df281[c281_cols])
    m281, l281 = dedup_by_symbol(l2_281, df281["gene_symbol"], lin_281)
    register_contrast(
        "GSE281570_K422_C36_vs_Veh", "GSE281570", "42314051",
        "KARPAS-422 (EZH2-Y646N DLBCL CDX)", "Allosteric_EZH2_PRC2i_C36",
        "C36 vs Vehicle (in vivo)", "Full-library raw-count log2(CPM+1)",
        3, 3, len(df281),
        run_de_contrast(m281, l281, ["C36-TH-1", "C36-TH-2", "C36-TH-3"], ["C36-V-1", "C36-V-2", "C36-V-3"]),
        ["GSE281570:C36-TH-1", "GSE281570:C36-TH-2", "GSE281570:C36-TH-3"],
        ["GSE281570:C36-V-1", "GSE281570:C36-V-2", "GSE281570:C36-V-3"],
    )

    # --- Cohort 2: GSE286456 (KARPAS-422 genetic shEZH2 KD & delSBD vs EZH2-GOF rescue, Subread raw counts) ---
    p286 = download_geo_if_missing("GSE286456_RAW.tar")
    cols286: dict[str, pd.Series] = {}
    with tarfile.open(p286) as tf:
        for mem in sorted(tf.getmembers(), key=lambda m: m.name):
            if mem.name.endswith(".gz"):
                s = pd.read_csv(gzip.open(tf.extractfile(mem)), sep="\t", index_col=0).iloc[:, 0]
                cols286[mem.name] = s
    df286 = pd.DataFrame(cols286).fillna(0.0)
    l2_286, lin_286 = raw_counts_to_log2_cpm_and_mean_cpm(df286)
    syms286 = pd.Series([entrez2sym.get(str(x), "") for x in df286.index], index=df286.index)
    m286, l286 = dedup_by_symbol(l2_286, syms286, lin_286)
    kd_c = [c for c in df286.columns if "shEZH2" in c]
    gof_c = [c for c in df286.columns if "EZH2_GOF" in c]
    sbd_c = [c for c in df286.columns if "EZH2_SBD" in c]
    register_contrast(
        "GSE286456_K422_shEZH2_vs_GOF", "GSE286456", "41663271",
        "KARPAS-422 (EZH2-Y646N DLBCL)", "Genetic_EZH2_KD",
        "shEZH2 vs EZH2-GOF rescue (72h)", "Full-library raw-count log2(CPM+1)",
        len(kd_c), len(gof_c), len(df286),
        run_de_contrast(m286, l286, kd_c, gof_c),
        [f"GSE286456:{c}" for c in kd_c], [f"GSE286456:{c}" for c in gof_c],
    )
    register_contrast(
        "GSE286456_K422_delSBD_vs_GOF", "GSE286456", "41663271",
        "KARPAS-422 (EZH2-Y646N DLBCL)", "Genetic_EZH2_delSBD",
        "delSBD-EZH2 vs EZH2-GOF rescue (72h)", "Full-library raw-count log2(CPM+1)",
        len(sbd_c), len(gof_c), len(df286),
        run_de_contrast(m286, l286, sbd_c, gof_c),
        [f"GSE286456:{c}" for c in sbd_c], [f"GSE286456:{c}" for c in gof_c],
    )

    # --- Cohort 3: GSE232612 (WSU-DLCL2 EZH2-Y646F DLBCL, MAK683 allosteric EEDi in vitro & in vivo) ---
    df232_v = pd.read_csv(download_geo_if_missing("GSE232612_WSU-vitro-FPKM.csv.gz"))
    fpkm_v = df232_v[["NTD-1-FPKM", "NTD-2-FPKM", "NTD-3-FPKM", "NTM-1-FPKM", "NTM-2-FPKM", "NTM-3-FPKM"]].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    m232_v, l232_v = dedup_by_symbol(np.log2(fpkm_v + 1.0), df232_v["Gene_symbol"], fpkm_v.mean(axis=1))
    register_contrast(
        "GSE232612_WSUDLCL2_MAK683_vitro", "GSE232612", "38229201",
        "WSU-DLCL2 (EZH2-Y646F DLBCL)", "Allosteric_EEDi_MAK683",
        "MAK683 vs DMSO (in vitro)", "Deposited FPKM -> log2(FPKM+1)",
        3, 3, len(df232_v),
        run_de_contrast(m232_v, l232_v, ["NTM-1-FPKM", "NTM-2-FPKM", "NTM-3-FPKM"], ["NTD-1-FPKM", "NTD-2-FPKM", "NTD-3-FPKM"]),
        ["GSE232612:NTM-1", "GSE232612:NTM-2", "GSE232612:NTM-3"],
        ["GSE232612:NTD-1", "GSE232612:NTD-2", "GSE232612:NTD-3"],
    )

    df232_x = pd.read_csv(download_geo_if_missing("GSE232612_WSU-vivo-FPKM.csv.gz"))
    fpkm_x = df232_x[["NT-V-1-FPKM", "NT-V-2-FPKM", "NT-V-3-FPKM", "NT-M-1-FPKM", "NT-M-2-FPKM", "NT-M-3-FPKM"]].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    m232_x, l232_x = dedup_by_symbol(np.log2(fpkm_x + 1.0), df232_x["gene_symbol"], fpkm_x.mean(axis=1))
    register_contrast(
        "GSE232612_WSUDLCL2_MAK683_vivo", "GSE232612", "38229201",
        "WSU-DLCL2 (EZH2-Y646F DLBCL CDX)", "Allosteric_EEDi_MAK683",
        "MAK683 vs Vehicle (in vivo)", "Deposited FPKM -> log2(FPKM+1)",
        3, 3, len(df232_x),
        run_de_contrast(m232_x, l232_x, ["NT-M-1-FPKM", "NT-M-2-FPKM", "NT-M-3-FPKM"], ["NT-V-1-FPKM", "NT-V-2-FPKM", "NT-V-3-FPKM"]),
        ["GSE232612:NT-M-1", "GSE232612:NT-M-2", "GSE232612:NT-M-3"],
        ["GSE232612:NT-V-1", "GSE232612:NT-V-2", "GSE232612:NT-V-3"],
    )

    # --- Cohort 4: GSE213845 (G-401 SMARCB1-null rhabdoid, Tazemetostat safe-harbor WT vs engineered RB1-KO E1/F2) ---
    df213 = pd.read_csv(download_geo_if_missing("GSE213845_Table_DESeq2_AllNormalizedCounts_PeakNorm.txt.gz"), sep="\t", index_col=0)
    df213_num = df213.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    m213, l213 = dedup_by_symbol(np.log2(df213_num + 1.0), pd.Series(df213_num.index.astype(str), index=df213_num.index), df213_num.mean(axis=1))
    for clone, label in [
        ("WT", "G-401 WT (SMARCB1-null Rhabdoid, Safe-Harbor Ctrl, Sensitive)"),
        ("E1", "G-401 E1 (SMARCB1-null Rhabdoid, Engineered RB1-KO, TAZ-Resistant)"),
        ("F2", "G-401 F2 (SMARCB1-null Rhabdoid, Engineered RB1-KO, TAZ-Resistant)"),
    ]:
        tc = [f"{clone}_TAZ_1", f"{clone}_TAZ_2", f"{clone}_TAZ_3"]
        cc = [f"{clone}_DMSO_1", f"{clone}_DMSO_2", f"{clone}_DMSO_3"]
        register_contrast(
            f"GSE213845_G401_{clone}_TAZ_vs_DMSO", "GSE213845", "38315003",
            label, "Catalytic_EZH2i_Tazemetostat",
            f"Tazemetostat vs DMSO ({clone})", "DESeq2 peak-norm counts -> log2(norm+1)",
            3, 3, len(df213),
            run_de_contrast(m213, l213, tc, cc, min_linear_mean=10.0),
            [f"GSE213845:{c}" for c in tc], [f"GSE213845:{c}" for c in cc],
        )

    # --- Cohort 5: GSE298094 (VCaP & 22Rv1 CRPC 48h 1uM: PROTAC-6272 vs 6286-Ctrl vs EPZ-6438 vs DMSO, raw counts) ---
    for cell, fn, dmso, ctrl6286, protac6272, epz in [
        ("VCaP", "GSE298094_MR647_MR658_raw_counts.csv.gz", ["MR647", "MR648", "MR649"], ["MR650", "MR651", "MR652"], ["MR653", "MR654", "MR655"], ["MR656", "MR657", "MR658"]),
        ("22Rv1", "GSE298094_MR667_MR678_raw_counts.csv.gz", ["MR667", "MR668", "MR669"], ["MR670", "MR671", "MR672"], ["MR673", "MR674", "MR675"], ["MR676", "MR677", "MR678"]),
    ]:
        df298 = pd.read_csv(download_geo_if_missing(fn))
        l2_298, lin_298 = raw_counts_to_log2_cpm_and_mean_cpm(df298.iloc[:, 1:])
        m298, l298 = dedup_by_symbol(l2_298, df298["gene"], lin_298)
        for tag, mod, arm_txt, tcols in [
            ("PROTAC6272", "EZH2_VHL_PROTAC_6272", "PROTAC-6272 (1 uM, 48h) vs DMSO", protac6272),
            ("Ctrl6286", "VHL_Inactive_Ctrl_6286", "VHL-inactive 6286 (1 uM, 48h) vs DMSO", ctrl6286),
            ("EPZ6438", "Catalytic_EZH2i_Tazemetostat", "Tazemetostat EPZ-6438 (1 uM, 48h) vs DMSO", epz),
        ]:
            register_contrast(
                f"GSE298094_{cell}_{tag}_vs_DMSO", "GSE298094", "41501210",
                f"{cell} (CRPC Prostate Cancer)", mod, arm_txt,
                "Full-library raw-count log2(CPM+1)",
                3, 3, len(df298),
                run_de_contrast(m298, l298, tcols, dmso),
                [f"GSE298094:{c}" for c in tcols], [f"GSE298094:{c}" for c in dmso],
            )

    # --- Cohort 6: GSE270769 (T47D-TR breast cancer: CRBN PROTAC MS177 & MS177N1 [48h, 0.125% DMSO] vs separate EPZ-6438 [30h, 0.05% DMSO], contrast-specific DESeq2 VST) ---
    for tag, mod, arm_txt, fn in [
        ("MS177", "EZH2_CRBN_PROTAC_MS177", "MS177 EZH2-CRBN PROTAC (48h, 0.125% DMSO) vs matched DMSO", "GSE270769_T47DTR_MS177_vs_DMSO_DGEcount_vsdDESeq.tsv.gz"),
        ("MS177N1", "CRBN_Inactive_Ctrl_MS177N1", "MS177N1 inactive CRBN control (48h, 0.125% DMSO) vs matched DMSO", "GSE270769_T47DTR_MS177N1_vs_DMSO_DGEcount_vsdDESeq.tsv.gz"),
        ("EPZ6438", "Catalytic_EZH2i_Tazemetostat", "Tazemetostat EPZ-6438 (30h, 0.05% DMSO) vs matched DMSO", "GSE270769_T47DTR_EPZ6438_vs_DMSO_DGEcount_vsdDESeq.tsv.gz"),
    ]:
        df270 = pd.read_csv(download_geo_if_missing(fn), sep="\t")
        gcol = df270.columns[0]
        dmso_c = [c for c in df270.columns[1:] if "DMSO" in c]
        trt_c = [c for c in df270.columns[1:] if "DMSO" not in c]
        num270 = df270[dmso_c + trt_c].apply(pd.to_numeric, errors="coerce")
        # Verified contrast-specific DESeq2 VST scale (range ~7.5-17.5); differences are mean VST units, not literal raw log2FC.
        assert float(num270.max().max()) < 30.0, "Unexpected non-log scale in GSE270769"
        m270, l270 = dedup_by_symbol(num270, df270[gcol], num270.mean(axis=1))
        register_contrast(
            f"GSE270769_T47DTR_{tag}_vs_DMSO", "GSE270769", "39112519",
            "T47D-TR (Tamoxifen-Resistant Breast Cancer)", mod, arm_txt,
            "Contrast-specific DESeq2 VST (mean VST delta, not raw log2FC)",
            len(trt_c), len(dmso_c), len(df270),
            run_de_contrast(m270, l270, trt_c, dmso_c, is_vsd=True),
            [f"GSE270769:{c}" for c in trt_c], [f"GSE270769:{c}" for c in dmso_c],
        )

    # --- Cohort 7: GSE329205 (NCI-H146 SCLC, Valemetostat 2.5 uM 9d vs Vehicle, STAR-Salmon raw counts) ---
    c329 = ["Control_Rep1", "Control_Rep2", "Control_Rep3", "Val9d_Rep1", "Val9d_Rep2", "Val9d_Rep3"]
    l2_329, lin_329 = raw_counts_to_log2_cpm_and_mean_cpm(df329_raw[c329])
    m329, l329 = dedup_by_symbol(l2_329, df329_raw["gene_name"], lin_329)
    register_contrast(
        "GSE329205_H146_Valemetostat_9d", "GSE329205", "41659399",
        "NCI-H146 (Small Cell Lung Cancer)", "Dual_EZH1_2i_Valemetostat",
        "Valemetostat (2.5 uM, 9d) vs Vehicle", "Full-library raw-count log2(CPM+1)",
        3, 3, len(df329_raw),
        run_de_contrast(m329, l329, ["Val9d_Rep1", "Val9d_Rep2", "Val9d_Rep3"], ["Control_Rep1", "Control_Rep2", "Control_Rep3"]),
        ["GSE329205:Val9d_Rep1", "GSE329205:Val9d_Rep2", "GSE329205:Val9d_Rep3"],
        ["GSE329205:Control_Rep1", "GSE329205:Control_Rep2", "GSE329205:Control_Rep3"],
    )

    # --- Cohort 8: GSE270683 (Primary Human Marrow CD34+-Derived Megakaryocytes, Daiichi Sankyo, Valemetostat 1 uM 7d, paired RSEM expected counts) ---
    p270mk = download_geo_if_missing("GSE270683_RAW.tar")
    mk_cols: dict[str, pd.Series] = {}
    with tarfile.open(p270mk) as tf:
        for mem in sorted(tf.getmembers(), key=lambda m: m.name):
            if mem.name.endswith(".genes.results.gz"):
                sub = pd.read_csv(gzip.open(tf.extractfile(mem)), sep="\t", usecols=["gene_id", "expected_count"])
                mk_cols[mem.name] = sub.set_index("gene_id")["expected_count"]
    df_mk = pd.DataFrame(mk_cols).fillna(0.0)
    l2_mk, lin_mk = raw_counts_to_log2_cpm_and_mean_cpm(df_mk)
    syms_mk = pd.Series([ens2sym.get(str(x).split(".")[0], "") for x in df_mk.index], index=df_mk.index)
    m_mk, l_mk = dedup_by_symbol(l2_mk, syms_mk, lin_mk)
    # Match exact donor order dn1, dn2, dn3 for paired t-test
    val_mk = sorted([c for c in df_mk.columns if "Val-1k" in c])
    dmso_mk = sorted([c for c in df_mk.columns if "DMSO" in c])
    register_contrast(
        "GSE270683_PrimaryMK_Valemetostat_7d", "GSE270683", "Unlinked_GEO_2026Release",
        "Primary Human Marrow CD34+-Derived Megakaryocytes (n=3 Donors)", "Dual_EZH1_2i_Valemetostat",
        "Valemetostat (1 uM, 7d) vs DMSO (paired donors, Daiichi Sankyo)", "Full-library RSEM expected-count log2(CPM+1)",
        3, 3, len(df_mk),
        run_de_contrast(m_mk, l_mk, val_mk, dmso_mk, paired=True),
        [f"GSE270683:{c}" for c in val_mk], [f"GSE270683:{c}" for c in dmso_mk],
    )

    meta_df = pd.DataFrame(contrasts)
    all_unique_samples = sorted({s for row in contrasts for s in row["Samples_Used"].split(";")})
    print(f"Registered {len(contrasts)} contrasts across {meta_df['GSE'].nunique()} cohorts and {len(all_unique_samples)} unique RNA-seq profiles.")
    meta_df["Total_Unique_Profiles_Atlas"] = len(all_unique_samples)
    meta_df.to_csv(BASE_DIR / "geo_ezh2_cohort_metadata.csv", index=False)

    # Export sentinel gene summary across all 18 contrasts with explicit q_panel vs q_global
    sent_rows: list[dict[str, Any]] = []
    for cinfo in contrasts:
        cid = cinfo["Contrast_ID"]
        de = de_tables[cid]
        panel_rows: list[dict[str, Any]] = []
        for g in SENTINEL_GENES:
            if g in de.index:
                r = de.loc[g]
                panel_rows.append({
                    "Contrast_ID": cid,
                    "GSE": cinfo["GSE"],
                    "Cell_Model": cinfo["Cell_Model"],
                    "Drug_Modality": cinfo["Drug_Modality"],
                    "Gene": g,
                    "Mean_Treated_Log2": clean_zero(r["Mean_Treated_Log2"], 4),
                    "Mean_Control_Log2": clean_zero(r["Mean_Control_Log2"], 4),
                    "log2FC": clean_zero(r["log2FC"], 4),
                    "p_value": float(r["p_value"]) if pd.notna(r["p_value"]) else np.nan,
                    "q_global": float(r["q_global"]) if pd.notna(r["q_global"]) else np.nan,
                    "Expressed_Filter_Pass": bool(r["Expressed_Filter_Pass"]),
                })
        pdf = pd.DataFrame(panel_rows)
        valid = pdf["p_value"].notna()
        pdf["q_panel"] = np.nan
        if valid.sum() > 0:
            pdf.loc[valid, "q_panel"] = multipletests(pdf.loc[valid, "p_value"], method="fdr_bh")[1]
        sent_rows.extend(pdf.to_dict("records"))
    sent_df = pd.DataFrame(sent_rows)
    sent_df.to_csv(BASE_DIR / "geo_ezh2_rnaseq_summary.csv", index=False)

    # --- Verbatim CellGemma 5-Run Audit & Empirical Sign-Concordance Calibration ---
    qc_df, cg_parsed = parse_cellgemma_runs()
    qc_df.to_csv(BASE_DIR / "cellgemma_ezh2_token_qc.csv", index=False)

    # Calibrate ALL 5 CellGemma runs against matched & orthogonal human GEO contrasts
    eval_contrasts = [
        "GSE281570_K422_C36_vs_Veh",
        "GSE286456_K422_shEZH2_vs_GOF",
        "GSE286456_K422_delSBD_vs_GOF",
        "GSE232612_WSUDLCL2_MAK683_vitro",
        "GSE232612_WSUDLCL2_MAK683_vivo",
        "GSE213845_G401_WT_TAZ_vs_DMSO",
        "GSE298094_VCaP_PROTAC6272_vs_DMSO",
        "GSE298094_22Rv1_PROTAC6272_vs_DMSO",
        "GSE270769_T47DTR_MS177_vs_DMSO",
        "GSE329205_H146_Valemetostat_9d",
    ]
    matched_pairs = {
        ("tazemetostat", "GSE213845_G401_WT_TAZ_vs_DMSO"),
        ("valemetostat", "GSE329205_H146_Valemetostat_9d"),
        ("mak683_eedi", "GSE232612_WSUDLCL2_MAK683_vitro"),
        ("mak683_eedi", "GSE232612_WSUDLCL2_MAK683_vivo"),
        ("ezh2_crispr_ko", "GSE286456_K422_shEZH2_vs_GOF"),
        ("ezh2_crispr_ko", "GSE286456_K422_delSBD_vs_GOF"),
        ("ms177_ezh2_protac", "GSE270769_T47DTR_MS177_vs_DMSO"),
        ("ms177_ezh2_protac", "GSE298094_VCaP_PROTAC6272_vs_DMSO"),
        ("ms177_ezh2_protac", "GSE298094_22Rv1_PROTAC6272_vs_DMSO"),
    }
    conc_rows: list[dict[str, Any]] = []
    for rid in [r["Run_ID"] for r in qc_df.to_dict("records")]:
        for filt_name in ["raw", "noribo", "clean"]:
            pred_map = cg_parsed[rid][filt_name]
            for cid in eval_contrasts:
                de = de_tables[cid]
                exp_de = de[de["Expressed_Filter_Pass"]]
                # Empirical DEG set: q_global < 0.05 & |log2FC| >= 0.5 (fallback p < 0.05 & |log2FC| >= 0.5 if <50 q_global DEGs)
                sig_q = exp_de[(exp_de["q_global"] < 0.05) & (exp_de["log2FC"].abs() >= 0.5)]
                if len(sig_q) >= 50:
                    deg_df = sig_q
                    deg_def = "q_global<0.05_|LFC|>=0.5"
                else:
                    deg_df = exp_de[(exp_de["p_value"] < 0.05) & (exp_de["log2FC"].abs() >= 0.5)]
                    deg_def = "p<0.05_|LFC|>=0.5"

                bg_genes = set(exp_de.index.str.upper())
                deg_signs = {g.upper(): (1 if lfc > 0 else -1) for g, lfc in zip(deg_df.index, deg_df["log2FC"])}
                pred_in_bg = {g: s for g, s in pred_map.items() if g in bg_genes}
                overlap = [g for g in pred_in_bg if g in deg_signs]
                n_ov = len(overlap)
                n_conc = sum(1 for g in overlap if pred_in_bg[g] == deg_signs[g])
                n_pos_ov = sum(1 for g in overlap if pred_in_bg[g] == 1)
                n_emp_up_ov = sum(1 for g in overlap if deg_signs[g] == 1)
                tp_up = sum(1 for g in overlap if pred_in_bg[g] == 1 and deg_signs[g] == 1)
                fn_up = sum(1 for g in overlap if pred_in_bg[g] == -1 and deg_signs[g] == 1)
                fp_up = sum(1 for g in overlap if pred_in_bg[g] == 1 and deg_signs[g] == -1)
                tn_dn = sum(1 for g in overlap if pred_in_bg[g] == -1 and deg_signs[g] == -1)
                tpr_up = tp_up / (tp_up + fn_up) if (tp_up + fn_up) > 0 else np.nan
                tpr_dn = tn_dn / (tn_dn + fp_up) if (tn_dn + fp_up) > 0 else np.nan
                bal_acc = 0.5 * (tpr_up + tpr_dn) if (pd.notna(tpr_up) and pd.notna(tpr_dn)) else np.nan
                fish_p = float(fisher_exact([[tp_up, fp_up], [fn_up, tn_dn]], alternative="two-sided").pvalue) if n_ov > 0 else np.nan
                conc_rate = (n_conc / n_ov) if n_ov > 0 else np.nan
                binom_p = float(binomtest(n_conc, n_ov, 0.5).pvalue) if n_ov > 0 else np.nan
                hyp_p = float(hypergeom.sf(n_ov - 1, len(bg_genes), len(deg_signs), len(pred_in_bg))) if n_ov > 0 else 1.0
                conc_rows.append({
                    "CellGemma_Run": rid,
                    "Filter_Mode": filt_name,
                    "GEO_Contrast": cid,
                    "Is_Modality_Matched": (rid, cid) in matched_pairs,
                    "Empirical_DEG_Rule": deg_def,
                    "Background_Genes": len(bg_genes),
                    "Empirical_DEGs_N": len(deg_signs),
                    "Predicted_In_Bg_N": len(pred_in_bg),
                    "Overlap_DEGs_N": n_ov,
                    "Hypergeom_Overlap_P": hyp_p,
                    "Concordant_Sign_N": n_conc,
                    "Sign_Concordance_Pct": clean_zero(100.0 * conc_rate, 2) if pd.notna(conc_rate) else np.nan,
                    "Balanced_Accuracy_Pct": clean_zero(100.0 * bal_acc, 2) if pd.notna(bal_acc) else np.nan,
                    "Sign_Fisher_P": fish_p,
                    "Pred_Pos_In_Overlap_N": n_pos_ov,
                    "Emp_Up_In_Overlap_N": n_emp_up_ov,
                    "Emp_Up_In_Overlap_Pct": clean_zero(100.0 * n_emp_up_ov / n_ov, 2) if n_ov > 0 else np.nan,
                    "Binom_P_vs_50pct": binom_p,
                })
    conc_df = pd.DataFrame(conc_rows)
    conc_df["BH_FDR_q_Fisher_WithinMode"] = np.nan
    conc_df["BH_FDR_q_Binom_WithinMode"] = np.nan
    for fm, idx in conc_df.groupby("Filter_Mode").groups.items():
        sub_fp = conc_df.loc[idx, "Sign_Fisher_P"]
        vf = sub_fp.notna()
        if vf.any():
            conc_df.loc[sub_fp[vf].index, "BH_FDR_q_Fisher_WithinMode"] = multipletests(sub_fp[vf], method="fdr_bh")[1]
        sub_bp = conc_df.loc[idx, "Binom_P_vs_50pct"]
        vb = sub_bp.notna()
        if vb.any():
            conc_df.loc[sub_bp[vb].index, "BH_FDR_q_Binom_WithinMode"] = multipletests(sub_bp[vb], method="fdr_bh")[1]
    conc_df.to_csv(BASE_DIR / "cellgemma_ezh2_concordance_audit.csv", index=False)

    print("\n--- Cohort Metadata Summary ---")
    print(meta_df[["Contrast_ID", "N_Treated", "N_Control", "Expressed_Genes_Tested", "DEGs_qGlobal_lt_0_05", "DEGs_p_0_05_absLFC_ge_0_5"]].to_string(index=False))
    print("\n--- CellGemma 5-Run Token QC ---")
    print(qc_df[["Run_ID", "Positive_Tokens", "Negative_Tokens", "Positive_Fraction", "Top50_Positive_Ribosomal", "Unique_Positive_Ribosomal_Pct", "Source_Prompt_Echo_Tokens", "Opposing_Sign_Conflicts", "Primary_Pathology"]].to_string(index=False))
    print("\n--- Key CellGemma Concordance Highlights (Clean vs Raw) ---")
    key_pairs = [
        ("tazemetostat", "GSE213845_G401_WT_TAZ_vs_DMSO"),
        ("tazemetostat", "GSE281570_K422_C36_vs_Veh"),
        ("valemetostat", "GSE329205_H146_Valemetostat_9d"),
        ("mak683_eedi", "GSE232612_WSUDLCL2_MAK683_vitro"),
        ("mak683_eedi", "GSE232612_WSUDLCL2_MAK683_vivo"),
        ("ezh2_crispr_ko", "GSE286456_K422_delSBD_vs_GOF"),
        ("ms177_ezh2_protac", "GSE270769_T47DTR_MS177_vs_DMSO"),
        ("ms177_ezh2_protac", "GSE298094_VCaP_PROTAC6272_vs_DMSO"),
    ]
    sub_c = conc_df[conc_df.apply(lambda r: (r["CellGemma_Run"], r["GEO_Contrast"]) in key_pairs and r["Filter_Mode"] in ("raw", "clean"), axis=1)]
    print(sub_c[["CellGemma_Run", "Filter_Mode", "GEO_Contrast", "Overlap_DEGs_N", "Emp_Up_In_Overlap_Pct", "Sign_Concordance_Pct", "Balanced_Accuracy_Pct", "Sign_Fisher_P"]].to_string(index=False))


if __name__ == "__main__":
    main()
