#!/usr/bin/env python3
"""Compile EZH2_Translational_Pharmacology_Preprint.md into a publication-grade
300-DPI PDF via headless Chrome. Rewrites all relative repository links to public
GitHub HTTPS URLs and asserts ZERO local filesystem URIs remain in the PDF.
"""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "EZH2_Translational_Pharmacology_Preprint.md"
PDF_PATH = BASE_DIR / "EZH2_Translational_Pharmacology_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

GITHUB_BLOB_BASE = "https://github.com/jmbailey-bio/EZH2/blob/main/"
PAPER_TITLE = (
    "PRC2 Genetic Buffering, Multi-Cohort Perturbation Transcriptomics, "
    "FDA FAERS Pharmacovigilance, and Structure-Guided EZH2/EED Degrader Design"
)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/fig1_ezh2_depmap_architecture.png": (
        "Figure 1. Physical DepMap sgRNA Architecture, Pan-PRC2 Buffering, 3D Organoid Enrichment, and 5-Day PRISM "
        "Concordance Audit for Human EZH2 (DepMap 24Q4 N = 1,178 Models [1,129 Donors]; Open Targets 26.12 "
        "N = 1,361 Models [1,310 Clusters]). (A) GRCh38 exon map of ENST00000320356 (751 aa, Exons 2–20) showing 13/13 "
        "(100%) Avana, KY, and Humagne dual-guide protospacers cutting exons 2–11 (SBD/EBD/SAL/SRM/SANT1/MCSS/SANT2) "
        "and 0/13 cutting the CXC or catalytic SET domain (Exons 13–20), plus the Exon 8 P298→RKCNYS +5-aa shift. "
        "(B) Donor-deduplicated Chronos medians revealing monotonic pan-PRC2 buffering (EZH2 → EED → SUZ12) across "
        "WT lymphoid and SWI/SNF-mutant strata alongside a 14.6-fold essentiality surge in 3D HCM colorectal organoids "
        "(9/16 [56.25%], median −0.7124) vs. strictly verified 2D adherent colorectal lines (2/52 [3.85%], median "
        "−0.0671; MW p = 1.22 × 10⁻⁵, Fisher p = 1.02 × 10⁻⁵; excluding Dome organoid ACH-002839). (C) Null 5-day "
        "PRISM 24Q2 concordance across 13 reagent rows / 12 compounds (all q ≥ 0.26) and CRBN (0/79) vs. VHL "
        "(54/79; p = 1.15 × 10⁻¹⁴; 2D-normoxia HIF1α caveat) E3-ligase asymmetry."
    ),
    "figures/fig2_ezh2_transcriptomics_cellgemma.png": (
        "Figure 2. Eight-Cohort Human NCBI GEO Bulk RNA-Seq Atlas (19 Contrasts, 91 Unique Profiles) and Verbatim "
        "Empirical Calibration of Five Archived Zero-Shot CellGemma Runs. (A) Empirical log2FC (*mean DESeq2 VST "
        "delta for contrast-specific GSE270769 matrices) heatmap (TwoSlopeNorm vcenter = 0.0; 14 representative "
        "contrasts × 12 sentinel genes) showing 48-hour PROTAC collapse of E2F1/FOXM1/MKI67/TOP2A (PROTAC-6272 in "
        "VCaP/22Rv1 vs. matched 48h tazemetostat and 6286 controls; CRBN degrader MS177 [48h] vs. separate 30h "
        "tazemetostat in T47D-TR), MAK683 and delSBD DLBCL arrest, G-401 engineered RB1-KO resistance uncoupling "
        "(E1 preserves CIITA/HLA-B while escaping MKI67/TOP2A arrest), NCI-H146 SCLC valemetostat MHC-I reactivation "
        "(TAP1 +3.02), and primary marrow megakaryocyte CDKN2A (+3.82) induction. (B) Cleaned sign concordance vs. "
        "balanced accuracy across six shown modality-matched pairs (43.0%–51.5%; 41.7%–51.5% across all 9 matched "
        "pairs, all Fisher p ≥ 0.14) contrasted below the dotted divider against the full 50-pair clean range "
        "(21.4%–71.9%): *same-line KARPAS-422 shEZH2 concordance (MAK683 69.9%, p = 0.037) vs. †cross-lineage "
        "anti-concordance (valemetostat vs. WSU-DLCL2 in vivo 21.4%, p = 0.0031)."
    ),
    "figures/fig3_ezh2_faers_safety.png": (
        "Figure 3. 27-Quarter Primary FDA FAERS Pharmacovigilance (2020Q1–2026Q3, N = 9,779,939 Surviving Cases; "
        "60,429 DELET Purged; ROLE_COD = DN Excluded; Adjudicated Single-Lineage Strata), Co-Reporting Audits, "
        "and Pre/Post-Withdrawal Trajectory. (A) Log-scale tazemetostat ROR (95% CI; left arrow '<' marks lower CI "
        "truncated at 0.0055 on 0-event strict sarcoma neutropenia [true ROR 0.010, 95% CI 0.0006–0.16]) comparing Global PS "
        "(N = 1,471), Lymphoma/NHL (N = 734 vs. 106,366), and Strict Sarcoma (N = 341 vs. 10,635; excluding CNS "
        "AT/RT, KICS, and competing-primary sequences), separating indication-inverted 5-PT neutropenia/mortality signals from persistent fatigue, "
        "GI, dysgeusia, infection, and strict sarcoma hemorrhage (ROR 2.52, q = 0.0041). (B) Observational co-reporting "
        "ORs for lenalidomide (All PS n = 25, OR 12.93 [4.08–40.93], q = 0.0078; Lymphoma/NHL n = 24, OR 9.27 "
        "[2.82–30.43], q = 0.044; median 0.0 d start-date delta in 3/25 paired THER records), CYP3A4 inhibitors "
        "(†possible protopathic antimicrobial bias; +21.0 d drug-start delta in 5/115 reports without onset times), and statin/levothyroxine "
        "negative controls (possible healthy-user mortality bias OR 0.37). (C) Annual trajectory showing 2026 volume collapse and "
        "post-March 6, 2026 withdrawal SPM reporting surge (3/60 [5.0%] post-withdrawal vs. 4/1,411 [0.28%] pre-withdrawal)."
    ),
    "figures/fig4_ezh2_structure_protac.png": (
        "Figure 4. 16-Structure PRC2–EZH2/EED 3D Exit-Vector SASA Atlas and Offline RDKit PROTAC Blueprint Validation. "
        "(A) Top exit-atom 160-point Fibonacci Shrake–Rupley SASA across 13 small-molecule inhibitor complexes "
        "(excluding 5IJ7, 5HYN, and apo 4MI5 from the 16-structure atlas), comparing Biological Assembly 1 (Assembly 2 "
        "for 7P3C; filled circles) vs. dynamic gemmi crystal lattices (open squares; Cryo-EM 9KOH/9KOG diamonds), "
        "exposing −50.6 Å² packing occlusion on 5WUK EED226 while confirming open exits on 5WG6 GSK126 (C34 35.5 Å²; "
        "attached N33 27.3 Å²), 7QK4 MAK683 (C14 32.5 Å²), and 4W2R mevrometostat. (B) RDKit TPSA vs. Crippen cLogP "
        "across 10 clinical/literature references and 6 untested PROTAC blueprints (EZH2-DEG-1..6; 0 PAINS, 0 unassigned "
        "stereo, 18/18 automated unit tests). (C1–C4) Horizontal PCA-aligned, single-pass MolDraw2DCairo 2D depictions "
        "(useBWAtomPalette black heteroatoms over pastel Warhead blue, Linker amber, and E3 emerald halos) with "
        "verified InChIKeys and AB-MPS* (|cLogP − 3| + NAr + RotB neutral-species proxy) for EZH2-DEG-1 (tazemetostat "
        "analogue-CRBN), EZH2-DEG-2 (intact 5WG6 GSK126-CRBN), and furan-free 7QK4 MAK683 phenyl-analogue blueprints "
        "EZH2-DEG-5 (VHL, BasN = 0) and EZH2-DEG-6 (CRBN, HBD = 3, RotB = 9, BasN = 1, AB-MPS* 14.4)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    cap = cap.replace("EZH2-DEG-1..6", '<span class="ci-nowrap">EZH2&#8209;DEG&#8209;1..6</span>')
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="width:7.44in;height:auto;display:block;margin:0 auto;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>fig1_ezh2_depmap_architecture\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig1_ezh2_depmap_architecture.png", 4.75),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>fig2_ezh2_transcriptomics_cellgemma\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig2_ezh2_transcriptomics_cellgemma.png", 4.80),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>fig3_ezh2_faers_safety\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig3_ezh2_faers_safety.png", 5.15),
        ),
        (
            r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>fig4_ezh2_structure_protac\.png</a>\.\)</em></p>",
            make_figure_html("figures/fig4_ezh2_structure_protac.png", 5.80),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    return html


def rewrite_relative_links_to_github(html: str) -> str:
    def _repl(m: re.Match[str]) -> str:
        href = m.group(1).strip()
        if href.startswith(("http://", "https://", "mailto:", "#")):
            return f'href="{href}"'
        cleaned = href.lstrip("./")
        return f'href="{GITHUB_BLOB_BASE}{cleaned}"'

    return re.sub(r'href="([^"]+)"', _repl, html)


def postprocess_html(html: str) -> str:
    html = rewrite_relative_links_to_github(html)
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(\*?Note:|\*?Source:)", r'<p class="table-footnote"><em>\1', html)
    html = re.sub(r"(<h2>Data &amp; Code Availability</h2>\s*)<p>", r'\1<p class="left-p">', html, count=1)
    html = re.sub(r'(<p class="left-p">.*?</p>\s*)<ul>', r'\1<ul class="data-list">', html, count=1, flags=re.DOTALL)
    html = re.sub(r"(<h2>References</h2>\s*)<ol>", r'\1<ol class="refs-list">', html, count=1)

    idx = [0]

    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    html = re.sub(r"<table>", repl_tbl, html)

    # Non-wrapping numeric spans, units, exponents, and CIs
    html = re.sub(r"(\d)\s+(Å²|Å|Da|nM|µM|bp|h\b)", r"\1&nbsp;\2", html)
    html = re.sub(r"\b(ROR|OR)\s+(<strong>)?(\d)", r"\1&nbsp;\2\3", html)
    html = html.replace("× 10", "×&nbsp;10")
    html = re.sub(r"(\d+(?:\.\d+)?\s*×&nbsp;10[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)", r'<span class="ci-nowrap">\1</span>', html)
    html = re.sub(r"\((<em>[Nnpqr]</em>|[Nnpqr])\s*=\s*([^);]{1,20})\)", r'<span class="ci-nowrap">(\1&nbsp;=&nbsp;\2)</span>', html)
    html = re.sub(r"(≥|≤|&lt;|&gt;)\s+(\d)", r"\1&nbsp;\2", html)
    html = re.sub(r"\[(\d[\d,.]*[–-]\d[\d,.]*)\]", r'<span class="ci-nowrap">[\1]</span>', html)
    html = re.sub(r"(\d[\d,]*)\s+\((\d+\.\d+%)\)", r'<span class="ci-nowrap">\1&nbsp;(\2)</span>', html)
    html = html.replace("EZH2-DEG-", "EZH2&#8209;DEG&#8209;")
    html = html.replace("PROTAC-6272", "PROTAC&#8209;6272")
    html = html.replace("REF-", "REF&#8209;")
    return html


CSS = """
@page {
  size: letter;
  margin: 0.38in 0.44in 0.40in 0.44in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 7.75pt;
  line-height: 1.255;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 12.1pt;
  line-height: 1.21;
  color: #0f172a;
  margin: 0 0 4.6pt 0;
  padding-bottom: 3.6pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 9.7pt;
  color: #0f172a;
  margin: 6.2pt 0 2.6pt 0;
  padding-bottom: 1.5pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 8.7pt;
  color: #1e3a8a;
  margin: 5.0pt 0 2.0pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 3.3pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.31; font-size: 7.85pt; }
p.left-p { text-align: left; hyphens: none; }
p.table-title { margin: 4.8pt 0 1.8pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-footnote { font-size: 6.65pt; line-height: 1.20; color: #334155; text-align: left; hyphens: none; margin: -2.4pt 0 4.8pt 0; }
blockquote {
  margin: 4.0pt 0 4.8pt 0;
  padding: 4.2pt 7.8pt;
  background: #f8fafc;
  border-left: 2.5pt solid #1d4ed8;
  border-radius: 2pt;
  font-size: 7.3pt;
  line-height: 1.22;
  break-inside: avoid;
}
blockquote p { margin: 0 0 2.2pt 0; text-align: left; hyphens: none; }
blockquote ul { margin: 1.2pt 0 0 0; padding-left: 13pt; }
blockquote li { margin-bottom: 1.5pt; text-align: left; hyphens: none; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 4.2pt 0; }
ul, ol { margin: 1.8pt 0 3.5pt 0; padding-left: 14pt; }
li { margin-bottom: 1.4pt; text-align: justify; hyphens: auto; }
ul.data-list li { text-align: left; hyphens: none; font-size: 6.9pt; margin-bottom: 1.1pt; }
ol.refs-list {
  column-count: 2;
  column-gap: 17pt;
  font-size: 5.65pt;
  line-height: 1.13;
  margin-top: 1.8pt;
  padding-left: 13pt;
}
ol.refs-list li {
  margin-bottom: 0.7pt;
  text-align: left;
  hyphens: none;
  overflow-wrap: anywhere;
  break-inside: avoid;
  page-break-inside: avoid;
}
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 6.7pt;
  background: #f1f5f9;
  padding: 0.2pt 1.2pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
  -webkit-hyphens: none;
}
code.nowrap, span.ci-nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
  hyphens: none;
}
a { color: #1d4ed8; text-decoration: none; hyphens: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 2.6pt 0 5.4pt 0;
  font-size: 6.0pt;
  line-height: 1.20;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 2.2pt 2.1pt;
  border-top: 1.1pt solid #334155;
  border-bottom: 0.8pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl td {
  padding: 1.9pt 2.1pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }
table.tbl th[style*="right"], table.tbl td[style*="right"] { padding-right: 4.5pt; }

/* Table 1: DepMap 8 cols */
table.tbl-1 th:nth-child(1) { width: 22.5%; }
table.tbl-1 th:nth-child(2), table.tbl-1 td:nth-child(2) { width: 9.5%; text-align: center; }
table.tbl-1 th:nth-child(3), table.tbl-1 td:nth-child(3) { width: 5.0%; text-align: center; }
table.tbl-1 th:nth-child(4), table.tbl-1 td:nth-child(4) { width: 13.0%; text-align: center; }
table.tbl-1 th:nth-child(5), table.tbl-1 td:nth-child(5) { width: 10.5%; text-align: center; }
table.tbl-1 th:nth-child(6), table.tbl-1 td:nth-child(6) { width: 10.5%; text-align: center; }
table.tbl-1 th:nth-child(7), table.tbl-1 td:nth-child(7) { width: 13.5%; text-align: center; }
table.tbl-1 th:nth-child(8), table.tbl-1 td:nth-child(8) { width: 15.5%; text-align: center; }

/* Table 2: GEO 9 cols */
table.tbl-2 { font-size: 5.80pt; }
table.tbl-2 th:nth-child(1) { width: 17.5%; }
table.tbl-2 th:nth-child(2) { width: 25.5%; }
table.tbl-2 th:nth-child(3), table.tbl-2 td:nth-child(3) { width: 6.5%; text-align: center; }
table.tbl-2 th:nth-child(4), table.tbl-2 td:nth-child(4) { width: 15.5%; text-align: center; }
table.tbl-2 th:nth-child(5), table.tbl-2 td:nth-child(5) { width: 7.0%; text-align: center; }
table.tbl-2 th:nth-child(6), table.tbl-2 td:nth-child(6) { width: 7.0%; text-align: center; }
table.tbl-2 th:nth-child(7), table.tbl-2 td:nth-child(7) { width: 7.0%; text-align: center; }
table.tbl-2 th:nth-child(8), table.tbl-2 td:nth-child(8) { width: 7.0%; text-align: center; }
table.tbl-2 th:nth-child(9), table.tbl-2 td:nth-child(9) { width: 7.0%; text-align: center; }

/* Table 3: FAERS 7 cols */
table.tbl-3 { font-size: 5.85pt; }
table.tbl-3 th:nth-child(1) { width: 19.0%; }
table.tbl-3 th:nth-child(2), table.tbl-3 td:nth-child(2) { width: 7.5%; text-align: center; }
table.tbl-3 th:nth-child(3), table.tbl-3 td:nth-child(3) { width: 6.0%; text-align: center; }
table.tbl-3 th:nth-child(4), table.tbl-3 td:nth-child(4) { width: 9.5%; text-align: center; }
table.tbl-3 th:nth-child(5), table.tbl-3 td:nth-child(5) { width: 6.5%; text-align: center; }
table.tbl-3 th:nth-child(6), table.tbl-3 td:nth-child(6) { width: 6.5%; text-align: center; }
table.tbl-3 th:nth-child(7) { width: 45.0%; }

/* Table 4: H2H & DDI 7 cols */
table.tbl-4 { font-size: 5.80pt; line-height: 1.15; }
table.tbl-4 th, table.tbl-4 td { padding: 1.45pt 2.0pt; }
table.tbl-4 th:nth-child(1) { width: 18.0%; }
table.tbl-4 th:nth-child(2), table.tbl-4 td:nth-child(2) { width: 10.5%; text-align: center; }
table.tbl-4 th:nth-child(3) { width: 12.5%; }
table.tbl-4 th:nth-child(4), table.tbl-4 td:nth-child(4) { width: 10.5%; text-align: center; }
table.tbl-4 th:nth-child(5), table.tbl-4 td:nth-child(5) { width: 13.5%; text-align: center; }
table.tbl-4 th:nth-child(6), table.tbl-4 td:nth-child(6) { width: 14.0%; text-align: center; }
table.tbl-4 th:nth-child(7) { width: 21.0%; }

/* Table 5: PDB 10 cols */
table.tbl-5 { font-size: 5.65pt; }
table.tbl-5 th, table.tbl-5 td { padding: 1.7pt 1.5pt; }
table.tbl-5 th:nth-child(1) { width: 5.5%; }
table.tbl-5 th:nth-child(2) { width: 16.5%; }
table.tbl-5 th:nth-child(3), table.tbl-5 td:nth-child(3) { width: 5.5%; text-align: center; }
table.tbl-5 th:nth-child(4) { width: 13.5%; }
table.tbl-5 th:nth-child(5), table.tbl-5 td:nth-child(5) { width: 11.0%; text-align: center; }
table.tbl-5 th:nth-child(6), table.tbl-5 td:nth-child(6) { width: 8.5%; text-align: center; }
table.tbl-5 th:nth-child(7), table.tbl-5 td:nth-child(7) { width: 8.5%; text-align: center; }
table.tbl-5 th:nth-child(8), table.tbl-5 td:nth-child(8) { width: 14.0%; text-align: center; }
table.tbl-5 th:nth-child(9), table.tbl-5 td:nth-child(9) { width: 9.0%; text-align: center; }
table.tbl-5 th:nth-child(10), table.tbl-5 td:nth-child(10) { width: 8.0%; text-align: center; }

/* Table 6: RDKit 13 cols */
table.tbl-6 { font-size: 5.65pt; line-height: 1.13; }
table.tbl-6 th, table.tbl-6 td { padding: 1.15pt 1.3pt; }
table.tbl-6 th:nth-child(1) { width: 13.5%; }
table.tbl-6 th:nth-child(2) { width: 17.5%; }
table.tbl-6 th:nth-child(3), table.tbl-6 td:nth-child(3) { width: 5.5%; text-align: center; }
table.tbl-6 th:nth-child(4), table.tbl-6 td:nth-child(4) { width: 6.5%; text-align: center; }
table.tbl-6 th:nth-child(5), table.tbl-6 td:nth-child(5) { width: 5.5%; text-align: center; }
table.tbl-6 th:nth-child(6), table.tbl-6 td:nth-child(6) { width: 6.0%; text-align: center; }
table.tbl-6 th:nth-child(7), table.tbl-6 td:nth-child(7) { width: 4.5%; text-align: center; }
table.tbl-6 th:nth-child(8), table.tbl-6 td:nth-child(8) { width: 4.5%; text-align: center; }
table.tbl-6 th:nth-child(9), table.tbl-6 td:nth-child(9) { width: 4.5%; text-align: center; }
table.tbl-6 th:nth-child(10), table.tbl-6 td:nth-child(10) { width: 5.5%; text-align: center; }
table.tbl-6 th:nth-child(11), table.tbl-6 td:nth-child(11) { width: 5.5%; text-align: center; }
table.tbl-6 th:nth-child(12), table.tbl-6 td:nth-child(12) { width: 5.0%; text-align: center; }
table.tbl-6 th:nth-child(13), table.tbl-6 td:nth-child(13) { width: 16.0%; text-align: center; }

figure.pub-fig {
  margin: 2.6pt 0 3.6pt 0;
  padding: 2.5pt 3.6pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { width: 100%; max-width: 100%; height: auto; display: block; margin: 0 auto 2.5pt auto; }
figure.pub-fig figcaption { font-size: 6.60pt; line-height: 1.22; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f'<meta name="author" content="Jacob M. Bailey" />'
        f"<title>EZH2 Translational Pharmacology Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--disable-background-networking", "--disable-component-update",
        "--disable-default-apps", "--disable-sync", "--no-first-run",
        "--disable-extensions", "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)

    import pymupdf
    doc = pymupdf.open(PDF_PATH)
    bad_prefixes = ("file://", "/" + "Users/", "/" + "home/", "/.cache/")
    bad_links: list[str] = []
    total_links = 0
    for pno in range(len(doc)):
        for lnk in doc[pno].get_links():
            uri = lnk.get("uri", "")
            if uri:
                total_links += 1
                if any(bp in uri for bp in bad_prefixes):
                    bad_links.append(f"p.{pno+1}: {uri}")
    if bad_links:
        doc.close()
        raise RuntimeError(f"PDF link hygiene FAILED ({len(bad_links)} local URIs): {bad_links[:5]}")

    doc.set_metadata(
        {
            "title": PAPER_TITLE,
            "author": "Jacob M. Bailey (ORCID: 0009-0000-6433-5772)",
            "subject": "Translational Pharmacology of Oncogenic EZH2 / PRC2 (ENSG00000106462)",
            "keywords": "EZH2, EED, SUZ12, PRC2, tazemetostat, valemetostat, MAK683, DepMap, PRISM, GEO RNA-seq, FDA FAERS, PROTAC",
        }
    )
    n_pages = len(doc)
    tmp_out = PDF_PATH.with_suffix(".tmp.pdf")
    doc.save(tmp_out, deflate=True, garbage=3)
    doc.close()
    tmp_out.replace(PDF_PATH)
    print(f"Compiled {PDF_PATH.name} ({n_pages} pages, {PDF_PATH.stat().st_size:,} bytes, {total_links} public links, 0 local URIs)")


if __name__ == "__main__":
    main()
