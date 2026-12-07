# PRC2 Genetic Buffering, Multi-Cohort Perturbation Transcriptomics, FDA FAERS Pharmacovigilance, and Structure-Guided EZH2/EED Degrader Design

[![Verified Reproducible](https://github.com/jmbailey-bio/EZH2/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/EZH2/actions/workflows/verify.yml)

**Author:** Jacob M. Bailey (`Independent Researcher`, ORCID [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Preprint:** [EZH2_Translational_Pharmacology_Preprint.pdf](EZH2_Translational_Pharmacology_Preprint.pdf) ([Markdown source](EZH2_Translational_Pharmacology_Preprint.md))

---

## Study Overview

This repository contains the complete, offline-reproducible code, tracked summary CSV tables, 300-DPI publication figures, and compiled preprint for a five-pillar translational pharmacology audit of human **EZH2 / PRC2** (`ENSG00000106462`, UniProt `Q15910-1` [746 aa] / `NM_004456.5` [751 aa]):

1. **Functional Genomics & 5-Day PRISM False-Negative Audit (`depmap_ezh2_analysis.py`):**
   - Broad DepMap `24Q4` (`N = 1,178` models; `1,129` PatientID donors), Open Targets `26.12` (`N = 1,361` models; `1,310` donor clusters), and Broad PRISM `24Q2` (`12` EZH2/EED inhibitors).
   - Maps all `13/13` Avana, KY, and Humagne dual-guide protospacers to N-terminal/central exons `2–11` (`0/13` cutting CXC or catalytic SET exons `13–20`), quantifies pan-PRC2 buffering (`EZH2` `7.0%` → `EED` `15.2%` → `SUZ12` `45.2%` essential), documents an 18-fold surge in `EZH2` essentiality in 3D HCM colorectal organoids (`56.25%`) vs. 2D colorectal lines (`3.17%`, `p = 1.37e-5`), proves `0/12` 5-day PRISM concordance (`q >= 0.26`), and characterizes `CRBN` (`0/79`) vs. `VHL` (`54/79`, 2D-normoxia HIF1α caveated) E3-ligase asymmetry.
2. **Eight-Cohort Human NCBI GEO Bulk RNA-Seq Atlas & Zero-Shot CellGemma Calibration (`geo_ezh2_rnaseq_audit.py`):**
   - Uniform reanalysis of `8` human GEO cohorts (`19` contrasts, `91` unique profiles: `GSE281570`, `GSE286456`, `GSE232612`, `GSE213845`, `GSE298094`, `GSE270769`, `GSE329205`, `GSE270683`).
   - Contrasts rapid 48-hour PROTAC collapse (`PROTAC-6272`, `MS177`) against silent 48-hour tazemetostat, links primary human megakaryocyte `CDKN2A` (`+3.82 log2FC`) derepression to clinical thrombocytopenia, and calibrates all `5` verbatim archived `CellGemma` runs (`cellgemma_ezh2_predictions.json`), exposing sign-collapse and ribosomal-attractor bias (balanced accuracy `41.7%–51.5%`, all Fisher `p >= 0.14`).
3. **27-Quarter Official FDA FAERS ASCII QDE (`2020Q1–2026Q3`) & Verbatim May 2026 DailyMed SPL Audit (`faers_ezh2_analysis.py`):**
   - Purges all `27` FDA deletion lists (`60,429` removed → canonical `N = 9,779,939` unique surviving cases), excludes `ROLE_COD == 'DN'`, and enforces strict `INDI_DRUG_SEQ == PS DRUG_SEQ` linkage (`14/14` regex unit tests).
   - Evaluates tazemetostat (`N = 1,471` PS; `N = 1,582` PS+SS; Lymphoma/NHL `N = 736`; Sarcoma `N = 370`), zero-overlap active comparators (`lenalidomide`, `zanubrutinib`, `mosunetuzumab`, `PI3Ki`, `rituximab`, `pazopanib`, `trabectedin`), `SYMPHONY-1` lenalidomide neutropenia synergy (`OR 12.93`, `q = 0.0083`), CYP3A4 inhibitors (with protopathic antimicrobial caveat), statin/levothyroxine negative controls, and verbatim May 4, 2026 `TAZVERIK` SPL XML (`setId 7db07b5f-4e22-467c-9c0a-f830b08dbb1d`, version 9).
4. **16-Structure PRC2–EZH2/EED 3D Atlas & Dynamic `gemmi` Crystal-Lattice SASA (`pdb_ezh2_structure_sasa.py`):**
   - Canonical UniProt `Q15910-1` / `O75530` sequence alignment across catalytic SET/SAL (`5LS6`, `5WG6`, `5IJ7`, `5IJ8`, `4W2R`, `5HYN`, `4MI5`), 2026 quaternary allosteric `C36` (`9KOH`, `9KOG`), and EED WD40 (`7QK4`, `5GSA`, `5WUK`, `5K0M`, `7MSB`, `6W7G`, `7P3C`) structures.
   - Computes 160-point Fibonacci Shrake–Rupley SASA (`BioAsm1` vs. dynamic `gemmi` lattice; uncovering `−50.57 Å²` packing occlusion on `5WUK`) and strictly observed-`NZ` surface lysines (`43` within `10–25 Å`).
5. **Offline RDKit PROTAC Blueprint Validation (`validate_ezh2_protacs_rdkit.py`):**
   - Benchmarks `10` clinical/literature references against `6` untested computational PROTAC blueprints (`EZH2-DEG-1..6`) with authentic `C4-(S)`-lenalidomide and unmethylated `(S,2S,4R)`-VH032 (`PubChem CID 77232228`), passing `16/16` automated positive and negative-control unit tests (`0` PAINS, `0` unassigned stereo).

## Reproducing Locally

```bash
python3 depmap_ezh2_analysis.py
python3 geo_ezh2_rnaseq_audit.py
python3 faers_ezh2_analysis.py
python3 pdb_ezh2_structure_sasa.py
python3 validate_ezh2_protacs_rdkit.py
python3 make_ezh2_figures.py
python3 build_pdf.py
```

All tracked figure and PDF builders read strictly from tracked CSV files. Primary raw caches live under `.cache/` (excluded via `.gitignore`).
