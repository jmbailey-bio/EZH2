# PRC2 Genetic Buffering, Multi-Cohort Perturbation Transcriptomics, FDA FAERS Pharmacovigilance, and Structure-Guided EZH2/EED Degrader Design

Not yet passed internal AI review.

[![Verified Reproducible](https://github.com/jmbailey-bio/EZH2/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/EZH2/actions/workflows/verify.yml)

**Author:** Jacob M. Bailey (`Independent Researcher`, ORCID [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Preprint:** [EZH2_Translational_Pharmacology_Preprint.pdf](EZH2_Translational_Pharmacology_Preprint.pdf) ([Markdown source](EZH2_Translational_Pharmacology_Preprint.md))  
**Preprint DOI:** [10.5281/zenodo.24943312](https://doi.org/10.5281/zenodo.24943312)

---

## Study Overview

This repository contains the complete, offline-reproducible code, tracked summary CSV tables, 300-DPI publication figures, and compiled preprint for a five-pillar translational pharmacology audit of human **EZH2 / PRC2** (`ENSG00000106462`, UniProt `Q15910-1` [746 aa] / `NM_004456.5` [751 aa]) following the March 6–9, 2026 Ipsen-market voluntary withdrawal of tazemetostat (`TAZVERIK`, `SYMPHONY-1` `NCT04224493` `18/318 [5.7%]` vs. `0%` hematologic SPMs; Eisai March 19, 2026 Japanese discontinuation directive) and June 22, 2026 FDA withdrawal of `NDA 211723` (`91 FR 37120`):

1. **Functional Genomics & 5-Day PRISM Concordance Audit (`depmap_ezh2_analysis.py`):**
   - Broad DepMap `24Q4` (`N = 1,178` models; `1,129` PatientID donors), Open Targets `26.12` (`N = 1,361` models; `1,310` donor clusters), and Broad PRISM `24Q2` (`13` reagent rows across `12` compounds).
   - Maps all `13/13` Avana, KY, and Humagne dual-guide protospacers to N-terminal/central exons `2–11` (`0/13` cutting CXC or catalytic SET exons `13–20`), quantifies donor-level pan-PRC2 buffering (`EZH2` `7.0%` → `EED` `15.1%` → `SUZ12` `45.2%` essential; *p* ≤ `1.13e-54`), documents a 14.6-fold surge in `EZH2` essentiality in 3D HCM colorectal organoids (`9/16 [56.3%]`) vs. strictly verified 2D adherent colorectal lines (`2/52 [3.8%]`, `MW p = 1.22e-5`, `Fisher p = 1.02e-5`; excluding Dome organoid `ACH-002839`), confirms null 5-day PRISM concordance (`q >= 0.26`), and characterizes `CRBN` (`0/79`) vs. `VHL` (`54/79`, 2D-normoxia HIF1α caveated) E3-ligase asymmetry.
2. **Eight-Cohort Human NCBI GEO Bulk RNA-Seq Atlas & Zero-Shot CellGemma Calibration (`geo_ezh2_rnaseq_audit.py`):**
   - Uniform reanalysis of `8` human GEO cohorts (`19` contrasts, `91` unique profiles: `GSE281570`, `GSE286456`, `GSE232612`, `GSE213845`, `GSE298094`, `GSE270769`, `GSE329205` [`PMID: 41659399`], `GSE270683`).
   - Contrasts rapid 48-hour PROTAC collapse (`PROTAC-6272` in VCaP/22Rv1 vs. matched 48 h tazemetostat; in `GSE270769` T47D-TR VST matrices, 48 h `MS177`/vehicle and 48 h `MS177N1`/vehicle arms analyzed separately from the 30 h `EPZ-6438`/vehicle arm), confirms primary marrow megakaryocyte gene-level `CDKN2A` (`+3.82 log2FC`) induction by valemetostat, and calibrates all `5` verbatim archived `CellGemma` runs (`cellgemma_ezh2_predictions.json`), reporting both modality-matched performance (`41.7%–51.5%`, `p >= 0.14`) and the full 50-pair cleaned range (`21.4%–71.9%`, all within-mode BH-FDR `q >= 0.079`).
3. **27-Quarter Official FDA FAERS ASCII QDE (`2020Q1–2026Q3`) & DailyMed SPL v9 Discontinuation Audit (`faers_ezh2_analysis.py`):**
   - Purges all `27` FDA deletion lists (`60,429` removed → canonical `N = 9,779,939` unique surviving cases), excludes `ROLE_COD == 'DN'`, tracks `OCCP_COD` reporter mix (`51.1%` consumer CN, `37.9%` HCP), adjudicates all indication terms per surviving `PRIMARYID, PS DRUG_SEQ` (`31/31` unit tests; excluding PTLD/LPD, ALK biomarker-only, sarcoma excision, IRIS-Kaposi, and competing-primary sequences), and separates Strict Sarcoma (`N = 10,635`) from inclusive Sarcoma + Rhabdoid/CNS AT-RT (`N = 11,068`).
   - Evaluates tazemetostat (`N = 1,471` PS; `N = 1,582` PS+SS; Lymphoma/NHL `N = 734` vs. `106,366`; Strict Sarcoma `N = 341` with hemorrhage `ROR 2.52`, `q = 0.0041`), zero-overlap active comparators, observational lenalidomide neutropenia co-reporting enrichment (`All PS OR 12.93`, `q = 0.0078`; `Lymphoma/NHL OR 9.27`, `q = 0.044`; `3/25` paired THER dates), CYP3A4 inhibitors (possible protopathic antimicrobial bias), pre- vs. post-March 6, 2026 withdrawal split (`3/60 [5.0%]` vs. `4/1,411 [0.28%]`), statin/levothyroxine negative controls, and verbatim DailyMed SPL v9 (`setId 7db07b5f-4e22-467c-9c0a-f830b08dbb1d`, `marketingAct = completed`, Sec. 5.1 revised `11/2023`, Sec. 2.4 revised `08/2024`).
4. **16-Structure PRC2–EZH2/EED 3D Atlas & Dynamic `gemmi` Crystal-Lattice SASA (`pdb_ezh2_structure_sasa.py`):**
   - Canonical UniProt `Q15910-1` / `O75530` sequence alignment across catalytic SET/SAL (`5LS6`, `5WG6`, `5IJ7`, `5IJ8`, `4W2R` mevrometostat/PF-06821497, `5HYN`, `4MI5`), 2026 quaternary allosteric `C36` (`9KOH`, `9KOG`), and EED WD40 (`7QK4`, `5GSA`, `5WUK`, `5K0M`, `7MSB`, `6W7G`, `7P3C` BioAssembly 2 `51A` / alternate Chain A `L9W`) structures, plus rigid-body Kabsch superposition onto `5WG6` (modeled EED-ligand heavy-atom distances `9.04–12.92 Å` to Y111/Y661; intact PRC2 EZH2 Y661 Cα to EED Y365 Cα `20.66–22.17 Å`).
   - Computes 160-point Fibonacci Shrake–Rupley SASA (`BioAsm` vs. dynamic `gemmi` lattice; uncovering `−50.57 Å²` packing occlusion on `5WUK`) and strictly observed-`NZ` surface lysines (`43` observations / `13` unique pairs within `10–25 Å`).
5. **Offline RDKit PROTAC Blueprint Validation (`validate_ezh2_protacs_rdkit.py`):**
   - Benchmarks `10` clinical/literature references against `6` untested computational PROTAC blueprints (`EZH2-DEG-1..6`) with authentic `C4-(S)`-lenalidomide, unmethylated `(S,2S,4R)`-VH032 (`PubChem CID 77232228`), published DeGoey 2018 AB-MPS* cLogP proxy (`|cLogP − 3| + NAr + RotB`), chiral warhead vs. analogue provenance, and `18/18` automated positive and negative-control unit tests (`0` PAINS, `0` unassigned stereo).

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
